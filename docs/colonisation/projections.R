# Rscript --vanilla docs/colonisation/projections.R EXTERNAL_DIRECTORY
# Sensitivity of an explicit population scenario to transport and dormancy.
# The original fixed receiver-pressure scenario remains in neon-scores.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
pkgload::load_all(".",quiet=TRUE)
for (x in c("archive","panels","models","official"))
  source(file.path("docs/colonisation",paste0(x,".R")),encoding="UTF-8")
root <- normalizePath(commandArgs(trailingOnly=TRUE)[1],winslash="/",mustWork=TRUE)
out <- file.path(root,"results")
cases <- readRDS(file.path(root,"work/neonCases.rds"))$cases
make <- function(i) {
  u <- cases[i:(i+1L)]
  z <- lapply(u,function(x)cc_grid(x$train))
  tests <- list(stages=cc_community(z),transport=cc_community(z,mode="transport"),
    transport_no_competition=cc_community(z,interaction=0,mode="transport"),
    transport_no_bank=cc_community(z,mode="transport",dormancy=0))
  rbindlist(lapply(1:2,function(j)cc_score(u[[j]],lapply(tests,`[[`,j))))
}
results <- rbindlist(lapply(seq(1,length(cases),2),make))
fwrite(results,file.path(out,"neon-stages.csv"))
