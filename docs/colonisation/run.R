# Rscript --vanilla docs/colonisation/run.R EXTERNAL_DIRECTORY PHASE
# Run at the matching Git revision from the repository root.
suppressPackageStartupMessages(library(data.table))
data.table::setDTthreads(1L)
pkgload::load_all(".",quiet=TRUE)
for (x in c("archive","panels","models","official")) {
  source(file.path("docs/colonisation",paste0(x,".R")),encoding="UTF-8")
}
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=2L)
dir.create(args[1],showWarnings=FALSE,recursive=TRUE)
root <- normalizePath(args[1],winslash="/",mustWork=TRUE)
phase <- args[2]
stopifnot(phase %in% c("prepare","drmr","mrangr","geo","main","first","other","neon","report","audit","tree"))
raw <- file.path(root,"raw")
work <- file.path(root,"work")
out <- file.path(root,"results")
runs <- file.path(root,"predictions")
for (d in c(raw,work,out,runs)) dir.create(d,showWarnings=FALSE,recursive=TRUE)
set.seed(20261230)
if (phase=="prepare") {
  options(timeout=max(1800,getOption("timeout")))
  cache <- Sys.getenv("BIOTIME_CACHE",file.path(root,"data"))
  if (!file.exists(file.path(cache,"biotime_v2_query_15April25.rds"))) {
    source("docs/relay-biotime.R",encoding="UTF-8")
    invisible(ry_bio_raw(root))
    cache <- file.path(root,"data")
    gc(FALSE)
  }
  bt <- cc_biotime(cache)
  for (name in c("main","first")) {
    x <- cc_archive(bt,first=name=="first")
    saveRDS(x,file.path(work,paste0(name,".rds")))
    if (name=="main") fwrite(x$manifest,file.path(out,"selection.csv"))
  }
  rm(bt,x)
  aargau <- paste0("https://www.envidat.ch/dataset/f6bfbf55-bf8d-4602-bff6-47ee277e9b7f/resource/",
      c("3c9f85f8-6c9b-4532-9038-b027927b1aac","e16a1c32-0953-44d3-bcf4-835b6ac9b0ac",
        "2bfcece3-c25b-4dd9-a059-1b60f8d1c738"),"/download/",c("covdata1","covdata2","obsdata"),".csv")
  files <- file.path(raw,c(paste0("aarg-",1:3,"-",basename(aargau)),"neon_data_bird.rda"))
  urls <- c(aargau,paste0("https://raw.githubusercontent.com/daijiang/neonDivData/",
                     "482ee8edf04d0fe9bcf91facca23062775b706e8/data/data_bird.rda"))
  for (i in seq_along(files)) {
    if (!file.exists(files[i])) download.file(urls[i],files[i],mode="wb")
  }
  saveRDS(c(cc_ahm(),cc_aargau(raw)),file.path(work,"other.rds"))
  ns <- cc_neon(cc_neon_raw(raw))
  saveRDS(ns,file.path(work,"neonCases.rds"))
  fwrite(ns$manifest,file.path(out,"neon-selection.csv"))
  capture.output(sessionInfo(),file=file.path(out,"session.txt"))
}
if (phase %in% c("drmr","mrangr","geo")) {
  ns <- readRDS(file.path(work,"neonCases.rds"))$cases
  ids <- if (length(args)>2) as.integer(args[-(1:2)]) else NULL
  cc_official(ns,runs,phase,ids)
}
if (phase %in% c("main","first","other","neon")) {
  file <- if (phase=="neon") "neonCases" else phase
  records <- readRDS(file.path(work,paste0(file,".rds")))
  cases <- if (phase=="other") records else records$cases
  if (phase=="neon") {
    ext <- cc_load_official(cases,runs)
    fwrite(ext$audit,file.path(out,"official-audit.csv"))
  }
  scores <- lapply(seq_along(cases),function(i) {
    u <- cases[[i]]
    message(i," ",u$key$project," ",u$taxon)
    a <- if (phase=="neon") cc_grid(u$train) else cc_prepare(u$train)
    p <- cc_models(a,ablate=phase!="first")
    if (phase=="neon") p <- c(p,ext$pred[[i]])
    cc_score(u,p)
  })
  fwrite(rbindlist(scores),file.path(out,paste0(phase,"-scores.csv")))
}
if (phase %in% c("report","audit","tree")) {
  source(file.path("docs/colonisation",paste0(phase,".R")),encoding="UTF-8")
}
