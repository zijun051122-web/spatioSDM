# Roy et al. (2017), https://doi.org/10.5285/70ee24a5-d19c-4ca8-a1ce-ca4b51e54933
# UK Centre for Ecology & Hydrology, Open Government Licence.
# Derive first-record distances, never treating a same-year cell as a source.
.ladybird_read <- function(cache) {
  if (!dir.exists(cache) && !dir.create(cache,recursive=TRUE))
    stop("Cannot create data cache: ",cache)
  archive <- file.path(cache,"lady.zip")
  member <- "data/Harmonia_axyridis_UKDistribution_2004to2016.txt"
  checksum <- "38e72ead496fe168b80ce55ebda3a096"
  path <- tempfile(tmpdir=cache)
  on.exit(unlink(path),add=TRUE)
  verify <- function(zip) {
    info <- utils::unzip(zip,list=TRUE)
    i <- which(info$Name==member)
    if (length(i)!=1L || info$Length[i]!=7319142L) stop("Unexpected EIDC archive.")
    con <- unz(zip,member,open="rb")
    bytes <- tryCatch(readBin(con,"raw",n=info$Length[i]),finally=close(con))
    writeBin(bytes,path)
    if(tools::md5sum(path)!=checksum) stop("Ladybird table checksum mismatch.")
  }
  if(!file.exists(archive)) {
    tmp <- tempfile(tmpdir=cache,fileext=".zip")
    on.exit(unlink(tmp),add=TRUE)
    old <- options(timeout=max(300,getOption("timeout")))
    on.exit(options(old),add=TRUE)
    url <- "https://data-package.ceh.ac.uk/data/70ee24a5-d19c-4ca8-a1ce-ca4b51e54933.zip"
    utils::download.file(url,tmp,mode="wb",quiet=TRUE)
    verify(tmp)
    if(!file.rename(tmp,archive)) stop("Cannot cache the verified ZIP.")
  } else verify(archive)
  types <- rep("NULL",19)
  types[c(1,2,8)] <- "character"
  types[c(4,9,10)] <- "numeric"
  z <- utils::read.delim(path,quote='"',na.strings=c("","NA"),colClasses=types,
                         stringsAsFactors=FALSE)
  stopifnot(nrow(z)==48510L,identical(names(z),c("STARTDATE","ENDDATE","PRECISION",
             "GR_1KM","LATITUDE_1KM","LONGITUDE_1KM")))
  keep <- !is.na(z$GR_1KM) & is.finite(z$LATITUDE_1KM) & is.finite(z$LONGITUDE_1KM)
  stopifnot(sum(keep)==48027L,all(keep==(z$PRECISION<=1000)))
  z <- z[keep,]
  # Date intervals are assigned to the end year. Some starts are absent.
  start <- as.Date(z$STARTDATE,"%d/%m/%Y")
  end <- as.Date(z$ENDDATE,"%d/%m/%Y")
  year <- as.integer(format(end,"%Y"))
  stopifnot(!anyNA(end),sum(is.na(start))==100L,
            all(start<=end,na.rm=TRUE),sum(start<end,na.rm=TRUE)==310L,
            sum(format(start,"%Y")!=format(end,"%Y"),na.rm=TRUE)==12L,
            all(year%in%2003:2016))
  raw <- data.frame(grid=z$GR_1KM,year=year,lat=z$LATITUDE_1KM,lon=z$LONGITUDE_1KM)
  coords <- unique(raw[c("grid","lat","lon")])
  stopifnot(!anyDuplicated(coords$grid),nrow(coords)==16101L,
            all(abs(coords$lat)<90),all(abs(coords$lon)<=180))
  raw <- raw[order(raw$year,raw$grid,method="radix"),]
  first <- raw[!duplicated(raw$grid),]
  stopifnot(identical(as.integer(table(first$year)),
      c(3L,98L,482L,1410L,2736L,1182L,1838L,1301L,1116L,551L,801L,1948L,1479L,1156L)))
  first
}

prepare_risk_ladybird <- function(cache=file.path(dirname(tempdir()),"spatioSDM-risk"),
                                  exhaustive=FALSE) {
  first <- .ladybird_read(cache)
  lat <- first$lat*pi/180
  lon <- first$lon*pi/180
  cs <- cos(lat)
  angle <- function(h) 2*asin(sqrt(pmin(1,pmax(0,h))))
  base <- first$year==2003L
  a <- mean(lat[base])
  b <- mean(lon[base])
  radial <- 6371*angle(sin((lat-a)/2)^2+cs*cos(a)*sin((lon-b)/2)^2)
  near <- rep(NA_real_,length(lat))
  # The central angle is at least the absolute latitude difference. First
  # obtain a feasible upper bound, then scan EVERY cell within that latitude
  # radius. The probe count affects speed only. Use exhaustive=TRUE to audit.
  for (yr in 2004:2016) {
    hist <- which(first$year<yr)
    i <- which(first$year==yr)
    if(!exhaustive) hist <- hist[order(lat[hist],method="radix")]
    lt <- lat[hist]
    ln <- lon[hist]
    cc <- cs[hist]
    n <- length(hist)
    stopifnot(n>0L,max(first$year[hist])<yr)
    if(exhaustive) {
      lo <- rep(1L,length(i))
      hi <- rep(n,length(i))
    } else {
      probes <- outer(findInterval(lat[i],lt),-12L:12L,"+")
      probes[probes<1L] <- 1L
      probes[probes>n] <- n
      h <- sin((lt[probes]-lat[i])/2)^2+cs[i]*cc[probes]*sin((ln[probes]-lon[i])/2)^2
      bound <- angle(apply(matrix(h,nrow=length(i)),1,min))+1e-12
      lo <- findInterval(lat[i]-bound,lt)+1L
      hi <- findInterval(lat[i]+bound,lt)
      stopifnot(all(lo<=hi))
    }
    nearest <- vapply(seq_along(i),function(k) {
      ref <- lo[k]:hi[k]
      j <- i[k]
      min(sin((lt[ref]-lat[j])/2)^2+cs[j]*cc[ref]*sin((ln[ref]-lon[j])/2)^2)
    },numeric(1))
    near[i] <- 6371*angle(nearest)
  }
  out <- data.frame(year=first$year[!base],near=near[!base],radial=radial[!base])
  stopifnot(nrow(out)==16098L,sum(out$year<2012L)==10163L,sum(out$year>=2012L)==5935L,
            all(is.finite(out$near)),all(is.finite(out$radial)),
            all(out$near>=0),all(out$radial>=0))
  out
}
