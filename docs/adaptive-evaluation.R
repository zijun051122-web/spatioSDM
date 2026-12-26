# Source root. Direct distance distributions only. The earlier scripts
# define the same comparator profiles used in the legacy study.
source("docs/kernel-evaluation.R", encoding="UTF-8")
source("R/adaptive_kernel.R", encoding="UTF-8")
source("docs/new-animal/prepare.R",encoding="UTF-8")
source("docs/new-seed/prepare.R",encoding="UTF-8")
source("docs/new-fish.R",encoding="UTF-8")
new_events <- function() {
  z <- rbind(prepare_new_animal(), prepare_new_seed(), prepare_new_fish(), prepare_flicker())
  z$panel <- ifelse(z$dataset=="Brunet2019","foraging",
                    ifelse(z$dataset=="northern_flicker","extra","new"))
  stopifnot(sum(z$panel=="new")==3719,length(unique(z$dataset[z$panel=="new"]))==9,
            all(is.finite(z$distance)),all(z$distance>=0))
  z
}
# All scores below are in training mean units until the final rescaling.
adaptive_law <- function(fit,x,h=fit$parameters$bandwidth) {
  par <- fit$parameters
  c0 <- if (h==par$bandwidth) fit$fit$integral_squared/fit$annual_mean else
          unname(.adaptive_score(x,rep(1L,length(x)),h)["c0"])
  par$bandwidth <- h
  mu <- log(par$center)-h^2/2
  w <- par$weight
  list(c0=c0, M=function(y) {
      ly <- log(y)
      out <- numeric(length(y))
      for (k in seq_along(w)) {
        out <- out + w[k]*(par$center[k]*pnorm(ly,mu[k]+h^2,h)+
                            y*pnorm(ly,mu[k],h,lower.tail=FALSE))
      }
      out
    }, S=function(y) ifelse(y==0,par$positive,.adaptive_survival(y,par,1)))
}
zero_profile <- function(kind,x) {
  p <- mean(x>0)
  f <- profile_law(kind,x[x>0]*p)
  list(c0=p*f$c0, M=function(y) f$M(y*p), S=function(y) p*f$S(y*p))
}
one_split <- function(z, test, mode, fold, omit_pair=FALSE) {
  train <- !test
  if (omit_pair) train <- train & !z$group %in% z$group[test]
  stopifnot(!any(z$group[train]%in%z$group[test]),any(test),any(train))
  x0 <- z$distance[train]
  model <- fit_adaptive_kernel(x0,group=z$group[train])
  r <- model$annual_mean
  x <- x0/r
  y <- z$distance[test]/r
  th <- unname(quantile(x,.9,type=1))
  v <- model$fit$cv
  h <- model$parameters$bandwidth
  uncon <- if (model$fit$groups==1L) h else v$bandwidth[which.min(v$crps)]
  ex <- law("exponential",1)
  er <- mix_law(fit_speed_kernel(x0)$parameters)
  alg <- adaptive_law(model,x)
  fs <- list(adaptive=alg,exponential=ex,erlang=er,
    gamma=profile_law("gamma",x),lognormal=profile_law("lognormal",x),
    weibull=profile_law("weibull",x),empirical=empirical(x),
    zero_gamma=zero_profile("gamma",x),zero_lognormal=zero_profile("lognormal",x),
    fixed=adaptive_law(model,x,.32),uncapped=adaptive_law(model,x,uncon))
  loss <- t(vapply(fs,function(f) c(crps=mean(y-2*f$M(y)+f$c0)*r,
        tail=mean((f$S(th)-(y>th))^2)),numeric(2)))
  stopifnot(all(is.finite(loss)),all(loss>=-1e-12),abs(1-sum(model$parameters$weight*
    model$parameters$center))<1e-10,model$fit$deviation<=model$fit$limit+2e-12*r)
  data.frame(panel=z$panel[1],mode=mode,dataset=z$dataset[1],series=z$series[1],
    fold=fold,train=sum(train),test=sum(test),groups=model$fit$groups,
    effective=model$fit$effective_groups,zeros=model$parameters$zero,mean_km=r,
    h=h,uncapped_h=uncon,limit=model$fit$limit,deviation=model$fit$deviation,
    model=names(fs),loss,row.names=NULL)
}
run_splits <- function(z) {
  g <- match(z$group,sort(unique(z$group),method="radix"))
  f <- 1+(g-1)%%min(5,max(g))
  stopifnot(max(g)>1)
  ans <- do.call(rbind,lapply(sort(unique(f)),function(i) one_split(z,f==i,"group",i)))
  if (z$panel[1]%in%c("new","extra") && all(grepl("^[12][0-9]{3}$",z$group))) {
    ans <- rbind(ans,one_split(z,g>floor(2*max(g)/3),"later",1))
  }
  ans
}
# Exact percentile bootstrap over study means. For n=9 there are just
# choose(17,8)=24,310 possible count vectors. No Monte Carlo seed dependence.
study_interval <- function(x) {
  n <- length(x)
  if (n==1L) return(c(NA_real_,NA_real_))
  stopifnot(n>=2L,n<=9L)
  sep <- combn(2*n-1,n-1)
  count <- rbind(sep,2*n)-rbind(0,sep)-1
  stopifnot(all(colSums(count)==n),all(count>=0))
  weight <- exp(lgamma(n+1)-colSums(lgamma(count+1))-n*log(n))
  avg <- as.vector(crossprod(count,x))/n
  ord <- order(avg)
  stopifnot(abs(sum(weight)-1)<1e-10,abs(sum(weight*avg)-mean(x))<1e-10)
  avg[ord[1+findInterval(c(.025,.975),cumsum(weight[ord]))]]
}
summary_adaptive <- function(folds) {
  group <- function(z,cols) split(z,combo(z,cols))
  individual <- function(z) {
    v <- split(z,z$model)
    sc <- function(name) vapply(v,function(d) weighted.mean(d[[name]],d$test),numeric(1))
    cr <- sc("crps")
    tail <- sc("tail")
    stopifnot(all(cr>0))
    data.frame(panel=z$panel[1],mode=z$mode[1],dataset=z$dataset[1],series=z$series[1],
      test=sum(z$test[z$model=="adaptive"]),model=names(cr),crps=cr,tail=tail,
      improvement=1-cr["adaptive"]/cr,tail_delta=tail["adaptive"]-tail,row.names=NULL)
  }
  series <- do.call(rbind,lapply(group(folds,c("panel","mode","dataset","series")),individual))
  sources <- aggregate(cbind(improvement,tail_delta)~panel+mode+dataset+model,series,mean)
  stats <- do.call(rbind,lapply(group(sources,c("panel","mode","model")),function(z) {
    x <- z$improvement
    n <- length(x)
    q <- study_interval(x)
    data.frame(panel=z$panel[1],mode=z$mode[1],model=z$model[1],studies=n,
      wins=sum(x>1e-12),mean=mean(x),median=median(x),lo=q[1],hi=q[2],
      min_omit=if(n>1L)min((sum(x)-x)/(n-1)) else NA,
      max_omit=if(n>1L)max((sum(x)-x)/(n-1)) else NA,
      sign_p=if(n>1L && any(abs(x)>1e-12)) binom.test(sum(x>1e-12),sum(abs(x)>1e-12))$p.value else NA,
      tail_delta=mean(z$tail_delta),row.names=NULL)
  }))
  list(folds=folds,series=series,sources=sources,summary=stats)
}
benchmark_adaptive <- function() {
  new <- new_events()
  legacy <- subset(kernel_events(),dataset!="cork")
  old <- legacy[,c("dataset","series","group","distance")]
  old$panel <- "previous"
  fish <- prepare_new_fish(TRUE)
  fish$panel <- "fish_average"
  data <- rbind(new,old,fish)
  parts <- split(data,combo(data,c("panel","dataset","series")))
  all <- do.call(rbind,lapply(parts,run_splits))
  # Reuse the original time cutoffs and remove all linked test groups.
  legacy$panel <- "previous"
  cohorts <- do.call(rbind,lapply(split(legacy,legacy$series),function(z) {
    if (all(is.na(z$year))) return(NULL)
    yy <- sort(unique(z$year))
    test <- z$year > yy[floor(2*length(yy)/3)]
    one_split(z,test,"later",1,omit_pair=TRUE)
  }))
  stopifnot(sum(cohorts$test[cohorts$model=="adaptive"])==445)
  all <- rbind(all,cohorts)
  out <- summary_adaptive(all)
  stopifnot(sum(with(subset(all,mode=="group"&panel=="new"&model=="adaptive"),test))==3719)
  for (nm in names(out)) write.csv(out[[nm]],paste0("docs/adaptive-",nm,".csv"),row.names=FALSE)
  print(subset(out$summary,panel=="new" & mode=="group"),digits=4,row.names=FALSE)
  invisible(out)
}
if (sys.nframe()==0L) benchmark_adaptive()
