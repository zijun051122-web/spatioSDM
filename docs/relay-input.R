# Frozen baseline-only design. Run from repository root.
source("docs/atlas-model.R",encoding="UTF-8")
ry_weather <- function(root,project,base,years,save=FALSE){
  path <- file.path("docs","relay-climate",paste0(project,".csv"))
  if(!file.exists(path)||save){
    if(!save)stop("Missing regional anomalies: ",path)
    gz <- file.path(root,"data","gistemp.nc.gz")
    if(!file.exists(gz))download.file("https://data.giss.nasa.gov/pub/gistemp/gistemp1200_GHCNv4_ERSSTv5.nc.gz",
                                     gz,mode="wb")
    stopifnot(tools::md5sum(gz)=="861220e7b54e12a8eada1a8b077d7868")
    f <- at_unpack(gz);on.exit(unlink(f))
    r <- rast(f); yr <- as.integer(format(time(r),"%Y"))
    e <- ext(min(base$lon)-5,max(base$lon)+5,min(base$lat)-5,max(base$lat)+5)
    w <- crop(r[[which(yr%in%c(1970:2000,years))]],e)
    y <- yr[yr%in%c(1970:2000,years)]
    v <- values(w)
    q <- do.call(rbind,lapply(years,function(i){
      stopifnot(sum(y==i)==12)
      offset <- rowMeans(v[,y==i])-rowMeans(v[,y%in%1970:2000])
      data.frame(year=i,xyFromCell(w,seq_len(ncell(w))),offset)
    }))
    dir.create(dirname(path),showWarnings=FALSE)
    write.csv(q,path,row.names=FALSE)
  }
  q <- read.csv(path)
  stopifnot(setequal(unique(q$year),years))
  lapply(years,function(i)rast(q[q$year==i,c("x","y","offset")],type="xyz",crs="EPSG:4326"))
}

ry_setup <- function(d,years,step,root,freeze=FALSE) {
  id <- unique(d$project);stopifnot(length(id)==1)
  grid <- at_grid(d,years[1],step)
  b <- project(at_world(),grid,method="bilinear")
  w <- ry_weather(root,id,d[d$year==years[1],],years,freeze)
  env <- lapply(w,function(v) {
    x <- b
    x[["temp"]] <- b[["temp"]]+project(v,grid,method="bilinear")
    names(x) <- names(b)
    x[!complete.cases(values(x))] <- NA
    x
  })
  names(env) <- c("base",paste0("t",years[-1]))
  p <- at_panel(d,env$base,years)
  list(years=years,env=env,panel=p,project=id,rate=sapply(p,function(x)mean(x$proxy$distance)),
       paths=list(static=setNames(rep("base",length(years)-1L),years[-1]),
                  replay=setNames(names(env)[-1],years[-1])))
}
ry_prepare <- function(root,d,years,km,freeze=FALSE){
  a <- ry_setup(d,years,km*1000,root,freeze)
  print(c(project=a$project,cells=ncell(a$env$base)))
  print(sapply(a$panel,function(g)c(n=nrow(g$base),positive=nrow(g$pos),
                  proxy=nrow(g$proxy),table(g$test$year))))
  stopifnot(all(sapply(a$panel,function(g)length(unique(g$test$year))==2)))
  at_save(a,root)
  saveRDS(d,file.path(root,paste0(a$project,"-panel.rds")))
  invisible(a)
}
