# Data preparation only. Use training visits to construct the range proxy.
library(terra)
at_cache <- function() {
  x <- Sys.getenv("ATLAS_CACHE",file.path(dirname(tempdir()),"spatioSDM-atlas"))
  dir.create(x,recursive=TRUE,showWarnings=FALSE)
  normalizePath(x,winslash="/",mustWork=TRUE)
}
at_get <- function(name, urls, md5) {
  p <- file.path(at_cache(),name)
  old <- options(timeout=max(240L,getOption("timeout")));on.exit(options(old))
  if(!file.exists(p)){
    tmp <- tempfile(tmpdir=at_cache())
    on.exit(unlink(tmp),add=TRUE)
    for(u in rep(urls,3L)){
      ok <- tryCatch(utils::download.file(u,tmp,mode="wb",quiet=TRUE)==0,error=function(e) FALSE)
      if(ok && tools::md5sum(tmp)==md5 && file.rename(tmp,p))break
    }
  }
  if(!file.exists(p)||tools::md5sum(p)!=md5)
    stop("Missing or changed input: ",name,". Check the archived version and checksum.")
  p
}
at_fish <- function() {
  read <- function(key,md5){
    f <- paste0(key,".csv")
    p <- at_get(f,c(paste0("https://zenodo.org/api/records/5095656/files/",f,"/content"),
                   paste0("https://zenodo.org/records/5095656/files/",f,"?download=1")),md5)
    read.csv(p)
  }
  a <- read("community_data","70d63e5514aa1802617e17470bc18689")
  b <- read("fishing_protocol","d8fcaec1196b8194977a9979be89e49a")
  s <- read("station_basin","33163481835b8577562477e7b3f184de")
  stopifnot(!anyDuplicated(b$opcod),!anyDuplicated(s$station),all(a$nind>0),
            !anyDuplicated(a[c("opcod","species")]))
  complete <- as.numeric(table(factor(a$opcod,levels=b$opcod)))
  b <- subset(b,protocol_type=="complete"&nb_sp==complete)
  stopifnot(nrow(b)==4815,!anyDuplicated(b[c("station","year")]),all(b$station%in%s$station))
  xy <- crds(project(vect(s,geom=c("X","Y"),crs="EPSG:2154"),"EPSG:4326"))
  j <- match(b$station,s$station)
  do.call(rbind,lapply(c("GAR","ANG","PER","CHE"),function(id)
    data.frame(project="france",species=id,site=as.character(b$station),year=b$year,
               lon=xy[j,1],lat=xy[j,2],detected=as.integer(b$opcod%in%a$opcod[a$species==id]))))
}
at_world <- function() {
  d <- Sys.getenv("ATLAS_WC","../R_runtime/worldclim/climate/wc2.1_10m")
  p <- file.path(d,paste0("wc2.1_10m_bio_",c(1,4,12,15),".tif"))
  if(!all(file.exists(p))){
    if(!requireNamespace("geodata",quietly=TRUE))stop("Install geodata or set ATLAS_WC.")
    geodata::worldclim_global("bio",res=10,path=at_cache())
    p <- file.path(at_cache(),"climate/wc2.1_10m",basename(p))
  }
  stopifnot(all(tools::md5sum(p)==c("2e6a840ca625016a2b3dc71f90cffb83",
    "1598990abb22ea975629eebfce202180","2b27c160c4f4f8ae1dd1d3f076fbcc19","a65a068d9ea233340ea28e6b4bb3265f")))
  x <- rast(p)
  names(x) <- c("temp","season","rain","variation")
  x
}
at_unpack <- function(file) {
  dest <- tempfile(fileext=paste0(".",tools::file_ext(sub("\\.gz$","",file))))
  con <- gzfile(file,"rb");on.exit(close(con))
  out <- file(dest,"wb");on.exit(close(out),add=TRUE)
  repeat{
    x <- readBin(con,"raw",1024^2)
    if(!length(x))break
    writeBin(x,out)
  }
  dest
}
at_anomaly <- function(year,region) {
  saved <- "docs/atlas-anomalies.csv"
  if(file.exists(saved)){
    a <- read.csv(saved)
    a <- a[a$year==year&a$region==region,]
    if(nrow(a))return(rast(a[c("x","y","offset")],type="xyz",crs="EPSG:4326"))
  }
  gz <- at_get("gistemp.nc.gz","https://data.giss.nasa.gov/pub/gistemp/gistemp1200_GHCNv4_ERSSTv5.nc.gz",
               "861220e7b54e12a8eada1a8b077d7868")
  f <- at_unpack(gz);on.exit(unlink(f))
  r <- rast(f); y <- as.integer(format(time(r),"%Y"))
  stopifnot(sum(y==year)==12)
  v <- values(r[[which(y==year|y%in%1970:2000)]])
  years <- y[y==year|y%in%1970:2000]
  setValues(rast(r[[1]]),rowMeans(v[,years==year])-rowMeans(v[,years%in%1970:2000]))
}
at_grid <- function(d,year,step) {
  # Projection and domain use baseline station metadata only.
  b <- unique(d[d$year==year,c("site","lon","lat")])
  cr <- sprintf("+proj=aeqd +lat_0=%.6f +lon_0=%.6f +datum=WGS84 +units=m",mean(b$lat),mean(b$lon))
  m <- crds(project(vect(b,geom=c("lon","lat"),crs="EPSG:4326"),cr))
  lo <- (floor(apply(m,2,min)/step)-2)*step
  hi <- (ceiling(apply(m,2,max)/step)+2)*step
  rast(xmin=lo[1],xmax=hi[1],ymin=lo[2],ymax=hi[2],resolution=step,crs=cr)
}
at_maps <- function(d,years,step,terrain=FALSE) {
  grid <- at_grid(d,years[1],step)
  w <- project(at_world(),grid,method="bilinear")
  if(terrain)w <- at_terrain(grid,w)
  out <- lapply(years,function(y){
    x <- w
    x[["temp"]] <- w[["temp"]]+project(at_anomaly(y,d$project[1]),grid,method="bilinear")
    names(x) <- names(w)
    keep <- complete.cases(values(x))
    x[!keep] <- NA
    x
  })
  names(out) <- c("base",paste0("t",years[-1]))
  out
}
at_panel <- function(d,env,years) {
  sites <- unique(d[c("site","lon","lat")])
  stopifnot(!anyDuplicated(sites$site),!anyDuplicated(d[c("site","species","year")]))
  pts <- project(vect(sites,geom=c("lon","lat"),crs="EPSG:4326"),crs(env))
  sites$cell <- cellFromXY(env,crds(pts))
  keep <- complete.cases(values(env))
  d$cell <- sites$cell[match(d$site,sites$site)]
  d <- d[!is.na(d$cell)&keep[d$cell],]
  # Only the same surveyed site (not a different site in its cell) can establish a change.
  build <- function(g){
    ord <- order(g$site,method="radix")
    g <- g[ord,]
    base <- g[g$year==years[1],]
    base <- base[!duplicated(base$cell),]
    stopifnot(nrow(base)>0,all(0:1%in%base$detected))
    obs <- g[g$site%in%base$site,]
    test <- obs[obs$year%in%years[-1],]
    test$start <- base$detected[match(test$site,base$site)]
    seqs <- sort(unique(g$year[g$year<=years[1]]))
    proxy <- do.call(rbind,lapply(seqs,function(y){
      if(!(y-1L)%in%seqs)return(NULL)
      a <- g[g$year==y-1,]; b <- g[g$year==y,]
      a <- a[!duplicated(a$cell),]
      u <- a$cell[a$detected==1]
      z <- b[b$detected==1&b$site%in%a$site[a$detected==0]&!b$cell%in%u,]
      z <- z[!duplicated(z$cell),]
      if(!length(u)||!nrow(z))return(NULL)
      m <- xyFromCell(env,u)
      ds <- apply(xyFromCell(env,z$cell),1,function(pt)
        sqrt(min((m[,1]-pt[1])^2+(m[,2]-pt[2])^2))/1000)
      data.frame(distance=ds,year=y,group=z$site)
    }))
    stopifnot(nrow(proxy)>0,min(proxy$distance)>0,max(proxy$year)<=years[1])
    list(base=base,test=test,proxy=proxy,
         pos=xyFromCell(env,base$cell[base$detected==1]),
         neg=xyFromCell(env,base$cell[base$detected==0]))
  }
  lapply(split(d,gsub(" ","",d$species)),build)
}
at_terrain <- function(grid,w) {
  gz <- at_get("N43W072.hgt.gz","https://s3.amazonaws.com/elevation-tiles-prod/skadi/N43/N43W072.hgt.gz",
               "f532194f7b5347de6da4d26cb741d70b")
  f <- at_unpack(gz)
  con <- file(f,"rb")
  h <- readBin(con,"integer",n=3601^2,size=2L,endian="big")
  close(con);unlink(f)
  stopifnot(length(h)==3601^2)
  h[h== -32768] <- NA
  e <- 1/7200
  r <- rast(nrows=3601,ncols=3601,xmin= -72-e,xmax= -71+e,ymin=43-e,ymax=44+e,
            crs="EPSG:4326",vals=h)
  z <- project(r,grid,method="bilinear")
  # Approximate lapse adjustment only, not measured local air temperature.
  temp <- w[["temp"]]-.0065*(z-mean(values(z),na.rm=TRUE))
  topo <- terrain(z,c("slope","aspect"),unit="radians")
  out <- c(temp,topo[[1]],cos(topo[[2]]))
  names(out) <- c("temp","slope","north")
  out
}
at_inputs <- function() {
  source("docs/atlas-data/prepare.R",encoding="UTF-8")
  d <- prepare_atlas(file.path(at_cache(),"surveys"))
  list(france=list(d=at_fish(),years=c(2006,2011,2016),step=5000),
       HubbardBrook=list(d=subset(d,project=="HubbardBrook"),years=c(2012,2015,2018),step=50,terrain=TRUE),
       NAAMP_MN=list(d=subset(d,project=="NAAMP_MN"),years=c(2011,2013,2015),step=1000))
}
at_save <- function(a,root) {
  a$env <- lapply(a$env,wrap)
  saveRDS(a,file.path(root,paste0(a$project,".rds")))
}
at_load <- function(id,root) {
  a <- readRDS(file.path(root,paste0(id,".rds")))
  a$env <- lapply(a$env,unwrap)
  a
}
at_setup <- function(d,years,step,terrain=FALSE) {
  env <- at_maps(d,years,step,terrain)
  p <- at_panel(d,env$base,years)
  list(years=years,env=env,panel=p,project=d$project[1],rate=sapply(p,function(x)mean(x$proxy$distance)),
       paths=list(static=setNames(rep("base",length(years)-1L),years[-1]),
                  replay=setNames(names(env)[-1],years[-1])))
}
