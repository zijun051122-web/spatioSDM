# Rscript --vanilla docs/colonisation/extend.R EXTERNAL_DIRECTORY main|other|neon
suppressPackageStartupMessages(library(data.table))
data.table::setDTthreads(1L)
pkgload::load_all(".",quiet=TRUE)
for (x in c("archive","panels","models","official","extension")) {
  source(file.path("docs/colonisation",paste0(x,".R")),encoding="UTF-8")
}
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=2L)
root <- normalizePath(args[1],winslash="/",mustWork=TRUE)
tag <- args[2]
stopifnot(tag %in% c("main","other","neon"))
f <- if(tag=="neon") "neonCases" else tag
cases <- readRDS(file.path(root,"work",paste0(f,".rds")))
if (tag!="other") cases <- cases$cases
cc_extended(cases,file.path(root,"results"),tag)
