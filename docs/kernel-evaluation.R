# Direct, trajectory-level kernel benchmark. All distances refer to the same
# observed event within a series. Run from the repository root.
source("R/arrival.R", encoding="UTF-8")
source("R/kernel_spec.R", encoding="UTF-8")
source("R/speed_kernel.R", encoding="UTF-8")
source("docs/kernel-data.R", encoding="UTF-8")
basis <- .speed_basis()
# Laws on the scale of one training mean. All CRPS use
# y - 2 integral_0^y S + integral_0^Inf S^2. No histogram or density at zero.
law <- function(kind, k) {
  switch(kind,
    gamma = list(c0=1-exp(lgamma(k+.5)-lgamma(k))/(k*sqrt(pi)),
      M=function(y) .speed_integral(y,k,1),
      S=function(y) pgamma(y,k,rate=k,lower.tail=FALSE)),
    weibull = {
      sc <- exp(-lgamma(1+1/k))
      list(c0=2^(-1/k), M=function(y) pgamma((y/sc)^k,1/k),
        S=function(y) pweibull(y,k,sc,lower.tail=FALSE))
    },
    lognormal = list(c0=2*pnorm(-k/sqrt(2)),
      M=function(y) plnorm(y,k*k/2,k)+y*plnorm(y,-k*k/2,k,lower.tail=FALSE),
      S=function(y) plnorm(y,-k*k/2,k,lower.tail=FALSE)),
    shared = list(c0=(k-1)/(2*k-1), M=function(y) -expm1((1-k)*log1p(y/(k-1))),
      S=function(y) mixed_reach(y,1,1,k)),
    exponential = list(c0=k/2, M=function(y) -k*expm1(-y/k), S=function(y) exp(-y/k))
  )
}
# Profile against training CRPS. Include endpoint candidates.
profile_law <- function(kind, y) {
  if (kind=="free_exp") {
    grad <- function(k) -1.5+2*mean(exp(-y/k)*(1+y/k))
    stopifnot(grad(1e-10)<0)
    return(law("exponential",uniroot(grad,c(1e-10,4*max(y)),tol=1e-11)$root))
  }
  limits <- log(switch(kind, gamma=c(.03,200),lognormal=c(.025,5),
                       weibull=c(.12,30),shared=c(.01,1e4)))
  make <- function(z) law(kind, exp(z)+(kind=="shared"))
  fn <- function(z) {
    f <- make(z)
    f$c0 - 2*mean(f$M(y))
  }
  grid <- seq(limits[1], limits[2], length.out=21)
  j <- which.min(vapply(grid, fn, numeric(1)))
  pool <- c(grid[j],optimize(fn,grid[c(max(1,j-1),min(j+1,length(grid)))],tol=1e-7)$minimum)
  make(pool[which.min(vapply(pool,fn,numeric(1)))])
}
empirical <- function(x) {
  x <- sort(x)
  n <- length(x)
  partial <- c(0,cumsum(x))
  list(c0=sum(x*(2*(n-seq_along(x))+1))/n^2,
    M=function(y) {
      k <- findInterval(y,x)
      (partial[1+k]+y*(n-k))/n
    }, S=function(y) 1-findInterval(y,x)/n)
}
mix_law <- function(par) {
  j <- match(paste(par$shape,par$relative_mean), paste(basis$shape,basis$mu))
  w <- par$weight
  list(c0=sum(w*drop(basis$gram[j,j,drop=FALSE]%*%w)),
    M=function(y) Reduce("+", lapply(seq_along(w),function(i)
      w[i]*.speed_integral(y,par$shape[i],par$relative_mean[i]))),
    S=function(y) .speed_cdf(y,par,1,FALSE))
}
score_fold <- function(z, take, mode, fold, remove_links=FALSE) {
  keep <- !take
  if (remove_links) keep <- keep & !z$group %in% z$group[take]
  stopifnot(!any(z$group[keep] %in% z$group[take]), sum(keep)>1, sum(take)>0)
  train <- z$distance[keep]
  r <- mean(train)
  x <- train/r
  y <- z$distance[take]/r
  th <- unname(quantile(x,.9,type=1))
  m <- fit_speed_kernel(train)
  stopifnot(abs(m$annual_mean-r) < 1e-12,
    m$fit$exponential_crps-m$fit$crps+2e-9*r >= (1+2*m$fit$penalty)*m$fit$separation)
  ablate <- function(ix) mix_law(.speed_fit(train, 1/sqrt(length(train)), basis, ix)$par)
  profiles <- c("gamma","weibull","lognormal","shared","free_exp")
  fs <- c(list(exponential=law("exponential",1),speed=mix_law(m$parameters),
    empirical=empirical(x),same_speed=ablate(1:5),exp_pair=ablate(seq(1,50,5))),
    setNames(lapply(profiles,profile_law,y=x),profiles))
  val <- t(vapply(fs,function(f) c(crps=mean(y-2*f$M(y)+f$c0)*r,
    tail=mean((f$S(th)-(y>th))^2),pred90=f$S(th)),numeric(3)))
  stopifnot(abs(kernel_survival(th*r,m,1)-val["speed","pred90"]) < 1e-10)
  data.frame(mode=mode,dataset=z$dataset[1],series=z$series[1],fold=fold,
    train=sum(keep),test=sum(take),groups=length(unique(z$group[take])),
    first_test_year=if(mode=="later") min(z$year[take]) else NA_integer_,
    training_mean_km=r,threshold_km=th*r,observed_tail=mean(y>th),
    model=names(fs),val,row.names=NULL)
}
run_series <- function(z) {
  g <- match(z$group,sort(unique(z$group),method="radix"))
  f <- 1+(g-1)%%min(5,max(g))
  grouped <- do.call(rbind,lapply(sort(unique(f)),function(i)
    score_fold(z,f==i,if(z$dataset[1]=="cork") "physical" else "group",i)))
  if (all(is.na(z$year))) return(grouped)
  yy <- sort(unique(z$year))
  later <- z$year > yy[floor(2*length(yy)/3)]
  rbind(grouped,score_fold(z,later,"later",1,TRUE))
}
combo <- function(x,fields) do.call(interaction,c(x[fields],list(drop=TRUE)))
run_kernel_evaluation <- function() {
events <- kernel_events()
stopifnot(sum(events$dataset!="cork")==4028,nrow(events)==23882)
folds <- do.call(rbind,lapply(split(events,events$series),run_series))
stopifnot(all(is.finite(folds$crps)),all(folds$crps>=0))
collapse_series <- function(z) {
  weighted <- function(name) {
    v <- split(z,z$model)
    vapply(v,function(d) weighted.mean(d[[name]],d$test),numeric(1))
  }
  crps <- weighted("crps")
  tail <- weighted("tail")
  data.frame(mode=z$mode[1],dataset=z$dataset[1],series=z$series[1],model=names(crps),
    n=sum(z$test[z$model=="speed"]),crps_km=crps,brier90=tail,
    skill=1-crps/crps["exponential"],tail_delta=tail-tail["exponential"],
    relative_to_speed=1-crps["speed"]/crps,row.names=NULL)
}
tab <- do.call(rbind,lapply(split(folds,combo(folds,c("series","mode"))),collapse_series))
by_source <- aggregate(cbind(skill,tail_delta,relative_to_speed)~mode+dataset+model,tab,mean)
overall <- aggregate(cbind(skill,tail_delta,relative_to_speed)~mode+model,by_source,mean)
set.seed(8179)
intervals <- function(z) {
  x <- z$relative_to_speed
  n <- length(x)
  q <- quantile(drop(crossprod(rmultinom(10000L,n,rep(1,n)),x))/n,c(.025,.975))
  data.frame(mode=z$mode[1],vs=z$model[1],sources=n,wins=sum(x>0),mean=mean(x),
    lo=q[1],hi=q[2],worst_leave_one=min((sum(x)-x)/(n-1)),
    sign_p=if(any(x!=0)) binom.test(sum(x>0),sum(x!=0))$p.value else NA,row.names=NULL)
}
main <- subset(by_source,mode!="physical")
int <- do.call(rbind,lapply(split(main,combo(main,c("mode","model"))),intervals))
for (nm in c("folds","tab","by_source","overall","int")) {
  write.csv(get(nm),paste0("docs/kernel-",nm,".csv"),row.names=FALSE)
}
print(subset(by_source,model=="speed"),digits=5,row.names=FALSE)
print(subset(int,mode=="group"),digits=5,row.names=FALSE)
print(subset(overall,mode=="group"),digits=5,row.names=FALSE)
}
if (sys.nframe()==0L) run_kernel_evaluation()
