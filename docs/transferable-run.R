# Run with Rscript --vanilla docs/transferable-run.R at package root.
stopifnot(file.exists("R/stable_kernel.R"))
run <- function(file,args=character()){
  message("Running ",file)
  rc <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",paste0("docs/",file),args))
  if(rc!=0L)stop("Failed: ",file)
}
if("--history"%in%commandArgs(TRUE)){
  run("transferable-gap.R")
  for(id in c("pilot","barrier","tune"))run(paste0("transferable-",id,".R"))
  run("transferable-evaluation.R","old")
}
for(script in c("evaluation","inference","extra","joint-null","rotation","check"))
  run(paste0("transferable-",script,".R"))
if(nzchar(Sys.which("python")))stopifnot(system2("python","docs/transferable-verify.py")==0L)
if(nzchar(Sys.which("pandoc")))run("render-transferable.R")
