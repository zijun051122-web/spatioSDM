# From package root: Rscript --vanilla docs/atlas-run.R <new work directory> [workers]
# The full Java benchmark is an opt-in analysis and never runs at installation.
args <- commandArgs(TRUE)
if (!length(args)) stop("Supply a fresh directory outside the repository.")
stopifnot(!dir.exists(args[1]),dir.create(args[1],recursive=TRUE))
root <- normalizePath(args[1],winslash="/",mustWork=TRUE)
workers <- if(length(args)>1L)as.integer(args[2])else 1L
stopifnot(workers>=1L)
Sys.setenv(ATLAS_CACHE=root)
source("docs/atlas-evaluation.R",encoding="UTF-8")
pkgload::load_all(".",quiet=TRUE)
at_java()
x <- at_inputs()
# Keep the small regional extracts of the changing GISTEMP archive.
if(!file.exists("docs/atlas-anomalies.csv")){
  q<-do.call(rbind,lapply(x,function(u){
    d<-u$d
    b<-d[d$year==u$years[1],]
    e<-ext(min(b$lon)-5,max(b$lon)+5,min(b$lat)-5,max(b$lat)+5)
    do.call(rbind,lapply(u$years,function(y){
      v<-crop(at_anomaly(y,b$project[1]),e)
      names(v)<-"offset"
      data.frame(region=d$project[1],year=y,as.data.frame(v,xy=T,na.rm=FALSE))
    }))
  }))
  write.csv(q,"docs/atlas-anomalies.csv",row.names=F)
}
for(j in names(x)){
  a <- do.call(at_setup,x[[j]])
  at_save(a,root)
}
at_dispatch(root,workers)
at_fit_all(root)
at_assess(root,x,workers=workers)
writeLines(capture.output(sessionInfo()),file.path(root,"versions.txt"))
