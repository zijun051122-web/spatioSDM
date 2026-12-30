# Matched source-coverage ablation. Fit only the training side and reuse
# the original coordinates, observation times, source mask and evaluation set.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
pkgload::load_all(".",quiet=TRUE)
for (x in c("archive","panels","models","official"))
  source(file.path("docs/colonisation",paste0(x,".R")),encoding="UTF-8")
root <- normalizePath(commandArgs(trailingOnly=TRUE)[1],winslash="/",mustWork=TRUE)
work <- file.path(root,"work")
out <- file.path(root,"results")
all_diagnostics <- list()
for (tag in c("main","neon","replication","points")) {
  message("Coverage check: ",tag)
  file <- if(tag=="neon") "neonCases" else tag
  cases <- readRDS(file.path(work,paste0(file,".rds")))
  if (tag %in% c("main","neon")) cases <- cases$cases
  scores <- lapply(cases,function(u) {
    z <- if (tag %in% c("neon","replication")) cc_grid(u$train) else cc_prepare(u$train)
    x <- z$net$diagnostics
    stopifnot(!any(z$a$hidden[z$net$from]))
    pred <- list()
    for (name in c("patch","filled","open")) {
      k <- switch(name,patch=NULL,filled=0,open=1)
      fit <- cc_fit(z,source_prior=k)
      path <- predict(fit,max(z$a$steps))
      pred[[name]] <- cc_path(fit,z)
      for (held in c(FALSE,TRUE)) {
        j <- which(z$a$hidden==held)
        all_diagnostics[[length(all_diagnostics)+1L]] <<- data.table(
          study=tag,project=u$key$project,taxon=u$taxon,model=name,
          zone=if(held)"region" else "time",coverage=mean(x$coverage[j]),
          effective=mean(x$potential_donors[j]),pressure=mean(path$pressure[j,z$a$steps]),
          habitat=mean(z$H[j]),training_rate=mean(z$a$hits,na.rm=TRUE),
          survival=sum(fit$grid$s*fit$grid$weight),dispersal=sum(fit$grid$d*fit$grid$weight))
      }
    }
    cc_score(u,pred)
  })
  fwrite(rbindlist(scores),file.path(out,paste0(tag,"-open.csv")))
}
fwrite(rbindlist(all_diagnostics),file.path(out,"open-diagnostics.csv"))
