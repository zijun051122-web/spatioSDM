# Run from the repository root. Does not screen hyperparameters, rescore
# development panels, update the BBL snapshot, or install packages.
if(!file.exists("R/envelope_kernel.R"))stop("Run this script at the spatioSDM source root.")
if(!requireNamespace("readxl",quietly=TRUE))stop("Install readxl to read field archives.")
if("sha256sum"%in%getNamespaceExports("tools")) {
  sha <- unname(tools::sha256sum("R/envelope_kernel.R"))
  # Git can check out the same text with different line endings.
  if(tolower(sha)!="0fcdb71a29d28531b7e3e2b9bf611efde62dd11900f72b226c05c8185cdecd62")
    warning("Source bytes differ from cohort-design.md. Check source and line endings.")
}
cohort_process <- function(script,args=character()) {
  message("Running ",script)
  r <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",paste0("docs/",script),args))
  if(r!=0L)stop("Failed: ",script)
}
cohort_process("cohort-evaluation.R","new")
for(s in c("witness","test","symmetry","transfer","tail","check"))cohort_process(paste0("cohort-",s,".R"))
main <- subset(read.csv("docs/cohort-inference.csv"),panel=="primary")
stopifnot(nrow(main)==2L,all(main$studies==c(17,10)),all(main$J==c(16,10)),
   max(abs(main$relative-c(.004962514012875,.00500572839878006)))<5e-8,
   max(abs(main$E-c(1.35216344,1.29776753)))<1e-5,all(main$same_zero>.05))
if(nzchar(Sys.which("python"))) {
  status <- system2("python","docs/cohort-verify.py")
  if(status!=0L)stop("CSV audit failed.")
  status <- system2("python","docs/cohort-proof-check.py")
  if(status!=0L)stop("Inference audit failed.")
} else message("Python not found, skipped independent CSV check.")
if(nzchar(Sys.which("pandoc")) && file.exists("docs/cohort-study.md") &&
   file.exists("docs/render-cohort.R"))cohort_process("render-cohort.R")
message("Cohort analysis complete.")
