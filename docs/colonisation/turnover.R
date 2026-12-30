# Exploratory attribution after fitting. Unmask the origin and target only
# to score. The four contributions sum to the paired Brier improvement.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
pkgload::load_all(".",quiet=TRUE)
for (x in c("archive","panels","models","official"))
  source(file.path("docs/colonisation",paste0(x,".R")),encoding="UTF-8")
root <- normalizePath(commandArgs(trailingOnly=TRUE)[1],winslash="/",mustWork=TRUE)
work <- file.path(root,"work")
out <- file.path(root,"results")
groups <- c("zero_zero","zero_one","one_zero","one_one")
fields <- c("gain","calibration","centred",groups,paste0("share_",groups),
            paste0("risk_",groups),paste0("other_",groups))
one <- function(u,fc,study) {
  keep <- intersect(c("dual","window","history","exponential","no_flow",
                      "no_survival","no_colonisation","no_abundance","open",
                      "drmr","mrangr","geo_calibrated","geo_exp_patch",
                      "geo_power_patch"),names(fc))
  scores <- list()
  for (area in c(FALSE,TRUE)) for (h in 1:2) {
    i <- which(u$train$hidden==area & u$test$visits[,h]==1)
    initial <- u$test$start[i]
    y <- u$test$hits[i,h]
    stopifnot(length(i)>0,!anyNA(initial),all(y %in% 0:1))
    key <- 1L + initial*2L + y
    p <- fc$patch$p[i,h]
    for (nm in keep) {
      r <- fc[[nm]]$p[i,h]
      a <- (p-y)^2
      b <- (r-y)^2
      gap <- mean(b-a)
      bias <- mean(r-y)^2-mean(p-y)^2
      rem <- mean((r-y-mean(r-y))^2)-mean((p-y-mean(p-y))^2)
      component <- function(v) vapply(1:4,function(j)mean(v*(key==j)),numeric(1))
      parts <- component(b-a)
      stopifnot(abs(sum(parts)-gap)<1e-10,abs(gap-bias-rem)<1e-10)
      scores[[length(scores)+1L]] <- data.frame(study=study,project=u$key$project,
        taxon=u$taxon,fold=u$fold,horizon=h,zone=if(area)"region" else "time",model=nm,
        as.list(setNames(c(gap,bias,rem,parts,component(1),component(a),component(b)),fields)))
    }
  }
  rbindlist(scores)
}
pipeline <- function(tag) {
  message(tag)
  name <- if(tag=="neon") "neonCases" else tag
  u <- readRDS(file.path(work,paste0(name,".rds")))
  if (tag %in% c("main","neon")) u <- u$cases
  other <- switch(tag,main=rep(list(list()),length(u)),
                  points=cc_load_official(u,file.path(root,"points"),"drmr")$pred,
                  neon=cc_load_official(u,file.path(root,"predictions"))$pred,
                  replication=cc_load_official(u,file.path(root,"replication"))$pred)
  rows <- lapply(seq_along(u),function(i) {
    a <- u[[i]]$train
    z <- if(tag %in% c("neon","replication"))cc_grid(a) else cc_prepare(a)
    fc <- c(cc_models(z),other[[i]])
    fc$open <- cc_path(cc_fit(z,source_prior=1),z)
    one(u[[i]],fc,tag)
  })
  rbindlist(rows)
}
x <- rbindlist(lapply(c("main","neon","points","replication"),pipeline))
avg <- function(d,k) d[,lapply(.SD,mean),by=k,.SDcols=fields]
g <- c("study","zone","model")
by_project <- function(d,g) {
  u <- avg(d,c(g,"project","taxon","fold"))
  u <- avg(u,c(g,"project","taxon"))
  avg(u,c(g,"project"))
}
projects <- by_project(x,g)
fwrite(projects,file.path(out,"turnover-by-project.csv"))
fwrite(avg(projects,g),file.path(out,"turnover.csv"))
t <- c(g,"horizon")
fwrite(avg(by_project(x,t),t),file.path(out,"turnover-by-period.csv"))
