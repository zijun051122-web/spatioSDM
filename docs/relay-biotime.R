# BioTIME 2.0, fixed April 15 release. See relay-biotime.md for source details.
ry_bt_plan <- data.frame(
  study=c(67,569,634,642,676,702,784,785,846),
  project=c("CWAC","Ponderosa","Sweden","Toronto","Cusuco","Phoenix","Hertta","Hokkaido","NFPD"),
  begin=c(1992,2002,1996,2013,2006,2000,1998,1999,1997),
  base=c(2000,2014,2011,2016,2013,2015,2011,2008,2011),
  dt=c(2,3,4,2,3,4,3,2,4),km=c(16,.5,12,1,.2,1,12,5,7))

ry_bio_raw <- function(root){
  dir <- file.path(root,"data")
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  file <- "biotime_v2_query_15April25.rds"
  p <- file.path(dir,file)
  md5 <- "2fed9f6c8028d4c44d80769c594be056"
  if(!file.exists(p)){
    opts <- options(timeout=max(1200,getOption("timeout")))
    on.exit(options(opts))
    u <- paste0("https://zenodo.org/records/15222193/files/",file,"?download=1")
    tmp <- tempfile(tmpdir=dir);on.exit(unlink(tmp),add=TRUE)
    try(download.file(u,tmp,mode="wb"),silent=TRUE)
    if(!file.exists(tmp)||tools::md5sum(tmp)!=md5){
      # For servers/proxies requiring a sequence of short HTTP range requests.
      part <- tempfile(tmpdir=dir);on.exit(unlink(part),add=TRUE)
      out <- file(tmp,"wb")
      tryCatch(for(lo in seq(0,173851490,by=4194304)){
        hi <- min(lo+4194303,173851490)
        download.file(u,part,headers=c(Range=paste0("bytes=",lo,"-",hi)),mode="wb",quiet=TRUE)
        stopifnot(file.size(part)==hi-lo+1)
        writeBin(readBin(part,what="raw",n=hi-lo+1),out)
      },finally=close(out))
    }
    stopifnot(tools::md5sum(tmp)==md5,file.rename(tmp,p))
  }
  stopifnot(tools::md5sum(p)==md5)
  x <- readRDS(p)
  stopifnot(nrow(x)==11989233)
  x[x$STUDY_ID%in%ry_bt_plan$study,]
}

ry_bio_one <- function(x,z){
  g <- x[x$STUDY_ID==z$study&x$YEAR>=z$begin&x$YEAR<=z$base+2*z$dt,]
  stopifnot(all(is.finite(g$LATITUDE)),all(is.finite(g$LONGITUDE)))
  g$site <- paste(g$LATITUDE,g$LONGITUDE,sep="_")
  # Condition on a nonempty archived assemblage. No records means no visit.
  g <- g[is.finite(g$ABUNDANCE)&g$ABUNDANCE>0,]
  if(z$study==67)g <- g[g$MONTH%in%6:8,]   # southern winter counts
  if(z$study==702)g <- g[g$MONTH%in%1:3,]   # winter counts
  if(z$study==642)g$SAMPLE_DESC <- sub("^(.+)_[^_]+_([0-9]{4}_.+)$","\\1_\\2",g$SAMPLE_DESC)
  g <- g[order(g$site,g$YEAR,g$MONTH,g$DAY,g$SAMPLE_DESC,method="radix"),]
  g$key <- paste(g$site,g$YEAR)
  visits <- g[!duplicated(g$key),]
  g <- g[g$SAMPLE_DESC==visits$SAMPLE_DESC[match(g$key,visits$key)] &
           !is.na(g$resolution)&g$resolution=="species" &
           grepl("^[A-Z][a-z]+ [a-z]+$",g$valid_name),]
  g <- g[!duplicated(g[c("key","valid_name")]),]
  # Only preforecast data rank species. No validation-year detections used.
  h <- g[g$YEAR<=z$base,]
  b <- table(h$valid_name[h$YEAR==z$base])
  n <- sum(visits$YEAR==z$base)
  k <- max(5L,ceiling(.10*n))
  taxa <- names(b)[b>=k&b<=n-k]
  count <- table(h$valid_name[h$valid_name%in%taxa])
  ids <- head(names(count)[order(-as.numeric(count),names(count),method="radix")],2)
  if(!length(ids))stop(z$project," has no eligible species.")
  do.call(rbind,lapply(ids,function(s)
    data.frame(project=z$project,species=gsub(" ","",s),site=visits$site,
               year=as.integer(visits$YEAR),lon=visits$LONGITUDE,lat=visits$LATITUDE,
               detected=as.integer(visits$key%in%g$key[g$valid_name==s]))))
}
relay_biotime <- function(root){
  x <- ry_bio_raw(root)
  do.call(rbind,lapply(seq_len(nrow(ry_bt_plan)),function(i)ry_bio_one(x,ry_bt_plan[i,])))
}
