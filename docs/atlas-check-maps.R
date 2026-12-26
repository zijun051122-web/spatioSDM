# Run after atlas-run.R with its work directory as the first argument.
source("docs/atlas-input.R",encoding="UTF-8")
source("docs/atlas-official.R",encoding="UTF-8")
at_java()
root <- commandArgs(TRUE)[1]
count <- 0L
for(id in c("france","HubbardBrook","NAAMP_MN")){
  a <- at_load(id,root)
  for(s in names(a$panel)){
    path <- file.path(root,id,s)
    base <- rast(file.path(path,"matched",s,paste0(a$years[1],"_binary.grd")))
    ix <- which(values(base)==1)
    stopifnot(setequal(ix,cellFromXY(a$env$base,a$panel[[s]]$pos)))
    for(h in c("occ","bg")){
      y <- read.csv(file.path(path,h,paste0(s,".csv")))
      target <- if(h=="occ")a$panel[[s]]$pos else a$panel[[s]]$neg
      stopifnot(all(y[,2:3]==target),
        all(abs(as.matrix(y[,-(1:3)])-as.matrix(extract(a$env$base,target)))<1e-8))
    }
    for(sc in names(a$paths))for(y in a$years[-1])for(v in c("native","matched")){
      for(h in c("binary","ensembled")){
        r <- at_read(path,v,s,sc,y,h)
        stopifnot(compareGeom(r,a$env$base,crs=FALSE))
        val <- values(r,mat=FALSE)
        stopifnot(any(is.finite(val)),min(val,na.rm=TRUE)>=0,max(val,na.rm=TRUE)<=1)
        if(h=="binary")stopifnot(all(val[is.finite(val)]%in%0:1))
        count <- count+1L
      }
    }
  }
}
stopifnot(count==192L)
message("Verified both inputs, initial sources and ",count," official post-dispersal maps.")
