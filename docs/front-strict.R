# Sensitivity only. Preserve the primary grid and eastern cutoff exactly.
source("docs/front-evaluation.R",encoding="UTF-8")
source("docs/front-stations.R",encoding="UTF-8")
fr_strict_fit <- function(root,panels,workers=1L) {
  ids <- c("Satochi","Carpathia")
  for(id in ids){
    a <- at_load(id,root)
    d <- panels[[id]]
    stopifnot(nrow(d)>0,unique(d$project)==paste0(id,"Strict"),
              setequal(unique(d$species),names(a$panel)))
    fr_prepare(root,d,a$env$base,a$years,"strict",original_cut=a$cut)
  }
  ids <- paste0(ids,"Strict")
  at_dispatch(root,workers,ids)
  fr_strict_scores(root,ids)
}
fr_strict_scores <- function(root,ids=c("SatochiStrict","CarpathiaStrict")) {
  result <- fr_eval(root,ids)
  stopifnot(all(result=="saved"))
  jobs <- fr_jobs(root,ids)
  dat <- lapply(file.path(root,"score",jobs$project,paste0(jobs$species,".rds")),readRDS)
  out <- do.call(rbind,lapply(dat,function(x)x$scores))
  out <- out[,c("project","species","area","horizon","year","model","n","gains","mse",
                "native.gain_recall","cost.gain_recall","top20.gain_recall","top75.gain_recall")]
  write.csv(out,"docs/front-strict.csv",row.names=FALSE,na="")
}
if(sys.nframe()==0L) {
  pkgload::load_all(".",quiet=TRUE)
  args <- commandArgs(TRUE)
  root <- normalizePath(args[1],winslash="/",mustWork=TRUE)
  x <- fr_raw(args[2])
  ids <- c("Satochi","Carpathia")
  panels <- setNames(lapply(ids,function(id){
    r <- fr_plan[fr_plan$project==id,]
    fr_strict(x[x$STUDY_ID==r$study,],r)
  }),ids)
  fr_strict_fit(root,panels,if(length(args)>2L)as.integer(args[3])else 1L)
}
