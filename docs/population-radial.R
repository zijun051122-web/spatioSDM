# Same data, horizons and models as transfer-radial.R. Only aggregates are
# written. The US endpoints overlap, and are never pooled as replicates.
source("docs/transfer-radial.R",encoding="UTF-8")
source("R/local_kernel.R",encoding="UTF-8")

population_radial_score <- function(data,cut,mode,endpoint,power,recent) {
  x <- subset(data,year<=cut)
  y <- subset(data,year>cut)
  if(mode=="rolling") y <- subset(y,year==min(year))
  stopifnot(max(x$year)<min(y$year))
  old <- fit_transfer_kernel(x$d,x$t,year=x$year,recent=recent,power=power)
  fit <- fit_local_kernel(x$d,x$t,year=x$year,recent=recent,power=power)
  keep <- c("shape","positive","zero","power")
  stopifnot(identical(old$annual_mean,fit$annual_mean),
            identical(old$parameters[keep],fit$parameters[keep]))
  folds <- .transfer_folds(x$d,x$t,seq_len(nrow(x)),x$year,recent,power)
  vals <- transfer_score(old,y$d,y$t,.transfer_shape(folds,TRUE))
  new <- transfer_score(fit,y$d,y$t)
  stopifnot(max(abs(vals[,"gamma"]-new[,"gamma"]))<1e-10,
            max(abs(vals[,"exponential"]-new[,"exponential"]))<1e-10)
  # In transfer_score the fitted full kernel is the "transfer" column.
  # The old "local" column was the unmixed uniform component, not this fit.
  colnames(vals)[colnames(vals)=="local"] <- "old_uniform"
  vals <- cbind(vals,local=new[,"transfer"])
  ans <- lapply(split(seq_len(nrow(y)),y$year),function(j)
    data.frame(endpoint=endpoint,mode=mode,power=as.character(power),recent=recent,
      train=nrow(x),test=length(j),cut=cut,year=y$year[j[1]],
      beta=fit$parameters$power,share=old$parameters$share,
      local_share=fit$parameters$share,local_bandwidth=fit$parameters$bandwidth,
      projected=fit$annual_mean*y$t[j[1]]^fit$parameters$power,
      observed=mean(y$d[j]),as.data.frame(as.list(colMeans(vals[j,,drop=FALSE])))))
  do.call(rbind,ans)
}

population_radial <- function(path="../analysis/metrioptera/data/Roeselii_invasion_data.xlsx") {
  z <- read_lyde()
  events <- lapply(c(lyde_established="lyde_established",lyde_present="lyde_present"),
                   function(e) radial_events(z,e))
  stopifnot(nrow(events$lyde_established)==1989L,nrow(events$lyde_present)==2601L)
  jobs <- expand.grid(endpoint=names(events),cut=2021:2024,mode=c("frozen","rolling"),
       power=c("linear","estimate"),recent=c(TRUE,FALSE),stringsAsFactors=FALSE)
  jobs <- subset(jobs,mode=="rolling"|cut==2021)
  us <- do.call(rbind,lapply(seq_len(nrow(jobs)),function(i) {
    a <- jobs[i,]
    population_radial_score(events[[a$endpoint]],a$cut,a$mode,a$endpoint,
                         if(a$power=="linear") 1 else "estimate",a$recent)
  }))
  s <- as.data.frame(readxl::read_excel(path,sheet="Data for all years"))
  s <- data.frame(year=s[[1]],d=s[[3]]/1000)
  s <- subset(s,year%in%c(1989:1990,2008:2010))
  s$t <- ifelse(s$year<=1990,10,30)
  sw <- do.call(rbind,lapply(c(.5,.75,1),function(b)
    population_radial_score(s,1990,"frozen","sweden",b,FALSE)))
  out <- rbind(sw,us)
  cols <- c("endpoint","mode","power","recent")
  ana <- do.call(rbind,lapply(split(out,combo(out,cols)),function(z) {
    score <- function(nm) weighted.mean(z[[nm]],z$test)
    a <- vapply(c("projected","observed","transfer","gamma","exponential","lognormal","local"),
                score,numeric(1))
    cbind(z[1,cols],n=sum(z$test),as.data.frame(as.list(a)))
  }))
  check <- function(new,archive,keys) {
    old <- read.csv(archive,stringsAsFactors=FALSE)
    if ("local"%in%names(old)) names(old)[names(old)=="local"] <- "old_uniform"
    id <- function(v) do.call(paste,c(v[keys],sep="|"))
    stopifnot(!anyDuplicated(id(new)),!anyDuplicated(id(old)),setequal(id(new),id(old)))
    old <- old[match(id(new),id(old)),]
    errors <- vapply(setdiff(names(old),keys),function(v) max(abs(new[[v]]-old[[v]])),numeric(1))
    stopifnot(all(errors<1e-9))
    message(archive,": ",nrow(old)," rows, max discrepancy ",signif(max(errors),4))
  }
  check(out,"docs/transfer-radial.csv",c(cols,"cut","year"))
  check(ana,"docs/transfer-radial-summary.csv",cols)
  gains <- function(v) {
    v$gain_gamma <- v$gamma-v$local
    v$gain_transfer <- v$transfer-v$local
    v$pct_gamma <- 100*v$gain_gamma/v$gamma
    v$pct_transfer <- 100*v$gain_transfer/v$transfer
    v
  }
  list(years=gains(out),summary=gains(ana))
}

if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  ans <- if(length(args)) population_radial(args[1]) else population_radial()
  write.csv(ans$years,"docs/population-radial.csv",row.names=FALSE)
  write.csv(ans$summary,"docs/population-radial-summary.csv",row.names=FALSE)
  print(ans$summary,digits=7,row.names=FALSE)
}
