# Run with Rscript --vanilla docs/pivot-run.R at package root.
stopifnot(file.exists("R/pivot_kernel.R"))
run <- function(file,args=character()){
  message("Running ",file)
  rc <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",paste0("docs/",file),args))
  if(rc!=0L)stop("Failed: ",file)
}
if("--history"%in%commandArgs(TRUE)){
  run("pivot-gap.R")
  run("pivot-dev.R")
  run("pivot-evaluation.R","--old")
}
for(script in c("evaluation","inference","bands","sensitivity","numerics"))
  run(paste0("pivot-",script,".R"))
py <- Sys.which(c("python","python3"))
py <- unname(py[nzchar(py)])
if(length(py)){
  stopifnot(system2(py[1],"docs/pivot-verify.py")==0L)
}else message("Python 3 unavailable. Cross-language verification skipped.")
if(nzchar(Sys.which("pandoc")))run("render-pivot.R")else message("Pandoc unavailable. HTML rendering skipped.")
