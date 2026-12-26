# Historical replay. The earlier split and its outcomes were already public
# to the project when the selector was written. No external tuning here.
source("docs/pivot-evaluation.R", encoding="UTF-8")
source("R/select_kernel.R", encoding="UTF-8")

atlas_models <- c("exponential","gamma","lognormal","pivot","local")
atlas_keys <- c("dataset","series","mode","fold")
atlas_metrics <- c("selector",atlas_models,"old_gamma","old_lognormal","old_local","old_stable")
atlas_old <- function(file) {
  d <- read.csv(paste0("docs/pivot-new-",file,".csv"), stringsAsFactors=FALSE)
  d[d$batch=="primary", ,drop=FALSE]
}

# Score the law in the returned spec, independent of the selector's scores.
atlas_score <- function(spec, y) {
  r <- spec$annual_mean
  switch(spec$kernel,
    transport=transport_crps(spec,y)$transport/r,
    local=transfer_score(spec,y,1)[,"transfer"]/r,
    adaptive={
      law0 <- law("lognormal",spec$parameters$bandwidth)
      p <- spec$parameters$positive
      y/r+p*law0$c0-2*law0$M(y*p/r)
    },
    stop("Unexpected fit"))
}

atlas_task <- function(xy) {
  x <- xy$x
  # Follow pv_score() exactly. Outer split already excludes entire groups
  # for fixed and joint. Two or more observed training years imply forward CV.
  g <- if (!xy$timed) x$group
  yr <- if (xy$timed) x$year
  fit <- select_dispersal_kernel(x$distance,group=g,year=yr)
  if (xy$timed) stopifnot(all(fit$folds$train_last[fit$folds$used] <
                                fit$folds$test_year[fit$folds$used]))
  else stopifnot(all(fit$folds$shared_groups==0))
  # Also fit the five candidate laws under the selector's inner-fold policy.
  candidates <- .select_candidates(x$distance,rep(1,nrow(x)),
                  if(is.null(g))seq_len(nrow(x)) else as.character(g),yr,xy$timed,1)
  chosen <- fit$selected
  stopifnot(identical(candidates[[chosen]]$parameters,fit$kernel$parameters))
  y <- xy$y
  comp <- .select_loss(candidates,y$distance,1)
  score <- atlas_score(fit$kernel,y$distance)
  stopifnot(max(abs(comp[,chosen]-score))<1e-8)
  by_year <- if(xy$mode=="fixed") rep(0,nrow(y)) else y$year
  key <- data.frame(x[1,c("dataset","series")],mode=xy$mode,fold=xy$fold,row.names=NULL)
  eval <- do.call(rbind,lapply(split(seq_len(nrow(y)),by_year),function(j)
    data.frame(key,year=by_year[j[1]],train=nrow(x),test=length(j),
      mean_km=fit$kernel$annual_mean,p=fit$kernel$parameters$positive,
      selected=chosen,fallback=fit$fallback,selector=mean(score[j]),
      as.list(colMeans(comp[j,,drop=FALSE])),row.names=NULL)))
  inner <- data.frame(key, strategy=fit$strategy, fallback=fit$fallback, reason=fit$reason,
                      fit$scores,row.names=NULL)
  list(eval=eval,inner=inner)
}

atlas_roll <- function(d, keys, weight=FALSE) {
  do.call(rbind,lapply(split(d,combo(d,keys)),function(s){
    w <- if (weight) s$test else rep(1,nrow(s))
    data.frame(s[1,keys,drop=FALSE],test=sum(s$test),
      as.list(vapply(s[atlas_metrics],weighted.mean,numeric(1),w=w)),row.names=NULL)
  }))
}

atlas_run <- function() {
  z <- pv_sources()
  z <- z[z$batch=="primary",]
  plan <- pv_plan(z)
  stopifnot(length(unique(z$dataset))==4L,length(plan$todo)==35L,
            nrow(plan$omit)==7L,sum(plan$omit$test_missing)==0)
  ans <- lapply(plan$todo,atlas_task)
  d <- do.call(rbind,lapply(ans,"[[","eval"))
  inner <- do.call(rbind,lapply(ans,"[[","inner"))
  ref <- atlas_old("folds")
  keys <- c(atlas_keys,"year")
  old <- ref[c(keys,"train","test","mean_km","p",atlas_models,"stable")]
  names(old)[!names(old)%in%keys] <- paste0("old_",names(old)[!names(old)%in%keys])
  d <- merge(d,old,by=keys)
  stopifnot(nrow(d)==nrow(ref),anyDuplicated(d[keys])==0,
      all(d$train==d$old_train),all(d$test==d$old_test),
      max(abs(d$mean_km-d$old_mean_km),abs(d$p-d$old_p),
          abs(d$exponential-d$old_exponential),abs(d$pivot-d$old_pivot))<1e-9)
  d <- d[c(keys,"train","test","mean_km","p","selected","fallback",atlas_metrics)]
  yearly <- atlas_roll(d,c("dataset","series","mode","year"),TRUE)
  series <- atlas_roll(yearly,c("dataset","series","mode"))
  studies <- atlas_roll(series,c("dataset","mode"))
  base_sum <- ave(studies$exponential,studies$mode,FUN=sum)
  fit_sum <- ave(studies$selector,studies$mode,FUN=sum)
  studies$pp <- 100*(studies$exponential-studies$selector)/base_sum
  studies$loo_pct <- 100*(1-(fit_sum-studies$selector)/(base_sum-studies$exponential))
  check <- merge(studies,atlas_old("studies"),by=c("dataset","mode"),suffixes=c("","_ref"))
  stopifnot(nrow(check)==12L,all(check$test==check$n),
     max(abs(check$exponential-check$exponential_ref),abs(check$pivot-check$pivot_ref),
         abs(check$old_gamma-check$gamma_ref),abs(check$old_local-check$local_ref),
         abs(check$old_lognormal-check$lognormal_ref),abs(check$old_stable-check$stable))<1e-9)
  summary <- do.call(rbind,lapply(split(studies,studies$mode),function(s) {
    v <- colMeans(s[atlas_metrics])
    delta <- as.matrix(s[atlas_metrics])-s$selector
    data.frame(mode=s$mode[1],studies=nrow(s),test=sum(s$test),model=names(v),
       crps=v,selector_gain=1-unname(v["selector"])/v,
       wins=colSums(delta>1e-10),ties=colSums(abs(delta)<=1e-10),
       losses=colSums(delta< -1e-10),row.names=NULL)
  }))
  save <- function(a,tag)write.csv(a,paste0("docs/atlas-selector-",tag,".csv"),row.names=FALSE)
  save(inner,"inner");save(d,"folds");save(yearly,"years")
  save(series,"series");save(studies,"studies");save(summary,"summary")
  print(summary,digits=6,row.names=FALSE)
  print(table(inner$mode[inner$selected],inner$model[inner$selected]))
  print(table(inner$mode[inner$selected],inner$fallback[inner$selected]))
  invisible(summary)
}
if(sys.nframe()==0L) atlas_run()
