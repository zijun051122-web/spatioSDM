# Rscript --vanilla docs/colonisation/wood.R EXTERNAL_DIRECTORY
suppressPackageStartupMessages(library(data.table))
data.table::setDTthreads(1L)
pkgload::load_all(".",quiet=TRUE)
for (x in c("archive","panels","models","official","extension","forests"))
  source(file.path("docs/colonisation",paste0(x,".R")),encoding="UTF-8")
root <- normalizePath(commandArgs(trailingOnly=TRUE)[1],winslash="/",mustWork=TRUE)
raw <- file.path(root,"raw")
work <- file.path(root,"work")
out <- file.path(root,"results")
for (d in c(raw,work,out)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
options(timeout=max(1200,getOption("timeout")))
fetch <- function(name,url) {
  file <- file.path(raw,name)
  if (!file.exists(file)) download.file(url,file,mode="wb")
}
fetch("TreeCensus11_20.xlsx","https://zenodo.org/records/14882506/files/TreeCensus11_20.xlsx?download=1")
fetch("gazetteer.geojson","https://zenodo.org/records/3906082/files/gazetteer.geojson?download=1")
fetch("uk_0.zip","https://data-package.ceh.ac.uk/data/42c203c8-44de-40e2-a694-b1e8cbd4c8e1.zip")
fetch("uk_3.zip","https://data-package.ceh.ac.uk/data/4d93f9ac-68e3-49cf-8a41-4d02a7ead81a.zip")
for (nm in paste0("scbi.",c("stem1","stem2","stem3","spptable"),".rdata")) {
  fetch(nm,paste0("https://raw.githubusercontent.com/SCBI-ForestGEO/SCBI-ForestGEO-Data/",
                   "9c6437afed3da292741840ab5ce327a4b54eff98/tree_main_census/data/",nm))
}
fetch("scbi.stem4.csv",paste0("https://raw.githubusercontent.com/SCBI-ForestGEO/2023census/",
                             "705d5b63b2aeafd48f82b412a755492b39366053/processed_data/scbi.stem4.csv"))
if (!file.exists(file.path(work,"safe.csv")))
  stopifnot(system2(Sys.getenv("PYTHON","python"),
                   c("docs/colonisation/readsafe.py",shQuote(root)))==0)
cases <- c(cc_safe(raw,work),cc_bunce(raw,work),cc_scbi(raw))
stopifnot(length(cases)==22L)
z <- cc_forest_test(cases)
fwrite(z$scores,file.path(out,"wood-scores.csv"))
fwrite(z$mechanism,file.path(out,"stem-components.csv"))
