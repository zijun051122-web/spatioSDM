# New assemblies, independent study identifiers from BioTIME 2.0.
fr_plan <- data.frame(study=c(214,217,229,242,300,321,372,374,428,555,682,683,781,821),
  project=c("Cascade","Rockies","Tennessee","Croche","KelloggYear","JornadaYear","Satochi",
            "JPShoreYear","Skagerrak","Estuary","Carpathia","Transylvania","Islands","Iowa"),
  start=c(1970,1992,1988,1998,1992,1995,2005,2004,1980,1995,2014,2014,2004,1994),
  base=c(1983,1996,2001,2004,2006,2002,2010,2010,2004,2014,2017,2017,2012,2020),
  dt=c(2,2,3,1,3,2,1,2,2,3,1,1,1,1),
  km=c(10,8,1,.005,.05,.05,15,15,2,2,.25,.25,5,7))

fr_raw <- function(cache) {
  path <- file.path(cache,"data","biotime_v2_query_15April25.rds")
  stopifnot(tools::md5sum(path)=="2fed9f6c8028d4c44d80769c594be056")
  x <- readRDS(path)
  x[x$STUDY_ID%in%fr_plan$study,c("STUDY_ID","SAMPLE_DESC","DAY","MONTH","YEAR",
       "LATITUDE","LONGITUDE","resolution","ABUNDANCE","valid_name")]
}

fr_assembly <- function(z,row) {
  # Select the first archived nonempty assemblage per station and year.
  y <- row$base+(0:2)*row$dt
  z <- z[z$YEAR>=row$start & z$YEAR<=y[3] & is.finite(z$ABUNDANCE)&z$ABUNDANCE>0&
         is.finite(z$LATITUDE)&is.finite(z$LONGITUDE),]
  z$site <- paste(z$LATITUDE,z$LONGITUDE,sep="_")
  z <- z[order(z$site,z$YEAR,z$MONTH,z$DAY,z$SAMPLE_DESC,method="radix"),]
  z$key <- paste(z$site,z$YEAR)
  v <- z[!duplicated(z$key),]
  d <- data.frame(project=row$project,site=v$site,lon=v$LONGITUDE,lat=v$LATITUDE,year=v$YEAR)
  grid <- at_grid(d,y[1],row$km*1000)
  stopifnot(ncell(grid)<3e5)
  cell <- cellFromXY(grid,crds(project(vect(d,geom=c("lon","lat"),crs="EPSG:4326"),crs(grid))))
  x <- xyFromCell(grid,cell)[,1]
  cut <- unname(quantile(x[d$year==y[1]&!duplicated(data.frame(d$year,cell))],.75,type=1))
  # Composite years for trap surveys and species-specific maxima on shorebirds.
  survey <- row$study%in%c(300,321,374) | z$SAMPLE_DESC==v$SAMPLE_DESC[match(z$key,v$key)]
  z <- z[survey & !is.na(z$resolution)&
         z$resolution=="species"&grepl("^[A-Z][a-z]+ [a-z]+$",z$valid_name),]
  z <- z[!duplicated(z[c("key","valid_name")]),]
  west <- !is.na(x)&x<cut
  keys <- v$key[west & d$year==y[1] & !duplicated(data.frame(d$year,cell))]
  h <- z[z$key%in%keys,]
  counts <- table(h$valid_name)
  n <- length(keys)
  eligible <- names(counts)[counts>=max(4,.1*n)&n-counts>=max(4,.1*n)]
  hits <- abs(counts[eligible]/n-.5)
  pool <- names(hits)[order(as.numeric(hits),names(hits),method="radix")]
  data <- list()
  d$cell <- cell
  for(s in pool) {
    tmp <- d
    tmp$species <- gsub(" ","",s)
    tmp$detected <- as.integer(v$key%in%z$key[z$valid_name==s])
    w <- tmp[west & d$year<=y[1],]
    usable <- any(vapply(unique(w$year),function(t){
      f <- w[w$year==t-1,]
      f <- f[!duplicated(f$cell),]
      any(f$detected==1) && any(w$year==t & w$detected==1 & w$site%in%f$site[f$detected==0])
    },logical(1)))
    if(usable)data[[s]] <- tmp
    if(length(data)==2L)break
  }
  if(!length(data))stop("No eligible training species.")
  b <- d[d$year==y[1],]
  b <- b[!duplicated(b$cell),]
  revisit <- table(factor(d$year[d$site%in%b$site],levels=y),
                  factor((x>=cut)[d$site%in%b$site],levels=c(FALSE,TRUE)))
  cat(row$project,ncell(grid),n,as.integer(revisit),paste(names(data),collapse=", "),"\n")
  if(min(revisit[-1,])<1L) stop("A testing stratum has no revisits.")
  do.call(rbind,data)
}
