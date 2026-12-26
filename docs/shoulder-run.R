# From the spatioSDM source root. Only public archives, no API key needed.
if(!file.exists("R/shoulder_kernel.R"))stop("Run from the spatioSDM package root.")
if(!requireNamespace("readxl",quietly=TRUE))stop("Install readxl.")
act <- function(s,args=character()) {
  message("Running ",s," ",paste(args,collapse=" "))
  ret <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",paste0("docs/",s),args))
  if(ret!=0L)stop(s," failed")
}
if("sha256sum"%in%getNamespaceExports("tools") &&
   toupper(tools::sha256sum("R/shoulder_kernel.R"))!="06665762F5E81BD4FE2EF3239939F71A7AFC29275ACF9D9CDBC4D0C6D8238D34")
    warning("Kernel bytes changed since design. Check source and line endings.")
# Historical datasets are slower to download. --old rechecks both archived panels.
if("--old"%in%commandArgs(TRUE)) {
  act("shoulder-gap.R")
  act("shoulder-evaluation.R","old")
}
act("shoulder-evaluation.R","fresh")
act("shoulder-evaluation.R","neon")
act("shoulder-inference.R")
act("shoulder-check.R")
if(nzchar(Sys.which("python"))) {
  for(file in c("docs/shoulder-verify.py","docs/shoulder-audit.py"))
    if(system2("python",file)!=0L)stop("Python audit failed: ",file)
}
if(nzchar(Sys.which("pandoc")))act("render-shoulder.R")
message("Done.")
