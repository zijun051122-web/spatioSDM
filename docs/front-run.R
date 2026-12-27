# Rscript --vanilla docs/front-run.R NEW_ROOT RELAY_CACHE ATLAS_CACHE [workers]
front_run <- function(args=commandArgs(TRUE)) {
  if(!length(args)%in%3:4 || !all(nzchar(args)))
    stop("Use a fresh output directory and the completed relay and atlas caches.")
  workers <- if(length(args)==4L)as.numeric(args[4])else 1L
  stopifnot(is.finite(workers),workers>=1,workers==floor(workers))
  relay <- normalizePath(args[2],winslash="/",mustWork=TRUE)
  atlas <- normalizePath(args[3],winslash="/",mustWork=TRUE)
  Sys.setenv(ATLAS_CACHE=atlas,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
  if(!nzchar(Sys.getenv("_JAVA_OPTIONS")))Sys.setenv("_JAVA_OPTIONS"="-Xmx512m")
  source("docs/front-evaluation.R",encoding="UTF-8")
  pkgload::load_all(".",quiet=TRUE)
  at_java()
  if(file.exists(args[1]))stop("Supply a new directory for this experiment.")
  stopifnot(dir.create(args[1],recursive=TRUE))
  root <- normalizePath(args[1],winslash="/",mustWork=TRUE)
  fr_previous(root,relay)
  fr_bio(root,relay)
  x <- front_extra(root)
  for(i in seq_len(nrow(front_extra_plan))) {
    r <- front_extra_plan[i,]
    fr_current(root,x[x$project==r$project,],r)
  }
  stopifnot(length(fr_all)==32L,nrow(fr_jobs(root))==76L)
  at_dispatch(root,workers,fr_all)
  result <- fr_eval(root)
  stopifnot(all(result=="saved"))
  writeLines(capture.output(sessionInfo()),file.path(root,"versions.txt"))
}
if(sys.nframe()==0L)front_run()
