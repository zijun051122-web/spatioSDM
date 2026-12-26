# Supplementary checks after the main comparison. No parameters are changed.
source("docs/kernel-evaluation.R",encoding="UTF-8")
ev <- kernel_events()
ev <- ev[ev$dataset != "cork",]
main <- subset(read.csv("docs/kernel-folds.csv"),model=="speed" & mode!="physical")

# Analytic test-set infimum over all exponential means. Treat zero distance
# as an outcome, including a degenerate all-zero test set. No tuning uses it.
oracle <- function(y) {
  if (mean(y==0) >= .75) return(c(infimum=mean(y),mean=0))
  sc <- mean(y)
  z <- y/sc
  grad <- function(m) -1.5 + 2*mean((1+z/m)*exp(-z/m))
  lo <- 1e-12
  hi <- max(z)*4
  stopifnot(grad(lo)<0,grad(hi)>0)
  for (i in seq_len(65)) {
    mid <- (lo+hi)/2
    if (grad(mid)>0) hi <- mid else lo <- mid
  }
  m <- (lo+hi)/2
  stopifnot(hi-lo < 1e-10)
  c(infimum=mean(z-1.5*m+2*m*exp(-z/m))*sc,mean=m*sc)
}
audit <- function(z, test, mode, fold, omit=FALSE) {
  train <- !test & !z$group %in% z$group[test]
  x <- z$distance[train]
  y <- z$distance[test]
  if (omit) {
    x <- x[x>0]
    y <- y[y>0]
  }
  stopifnot(length(x)>1,length(y)>0)
  r <- mean(x)
  fit <- fit_speed_kernel(x)
  speed <- mix_law(fit$parameters)
  a <- oracle(y)
  crps <- mean(y - 2*r*speed$M(y/r) + r*speed$c0)
  exp_score <- mean(y-1.5*r+2*r*exp(-y/r))
  if (mode %in% c("group","later") && !omit) {
    ref <- main[main$series==z$series[1] & main$mode==mode & main$fold==fold,]
    stopifnot(nrow(ref)==1L,abs(ref$crps-crps)<1e-8*r,ref$train==sum(train))
  }
  # Negative means the mixed kernel has smaller CRPS. Verify via the exact
  # L2 identity using integration over every interval between tied distances.
  emp <- empirical(y/r)
  cuts <- sort(unique(c(0,y/r,Inf)))
  integrand <- function(u) (speed$S(u)-emp$S(u))^2-(exp(-u)-emp$S(u))^2
  d <- sum(vapply(seq_len(length(cuts)-1L),function(i) integrate(integrand,
    cuts[i],cuts[i+1L],rel.tol=1e-7,abs.tol=1e-10,subdivisions=500L)$value,numeric(1)))
  stopifnot(abs(d-(crps-exp_score)/r)<1e-6)
  data.frame(mode=mode,dataset=z$dataset[1],series=z$series[1],fold=fold,n=length(y),
    train=length(x),speed=crps,exponential=exp_score,oracle=a[[1]],oracle_mean=a[[2]],
    gap=fit$fit$gap,identity_error=abs(d-(crps-exp_score)/r))
}
allchecks <- do.call(rbind,lapply(split(ev,ev$series),function(z) {
  g <- match(z$group,sort(unique(z$group),method="radix"))
  f <- 1+(g-1)%%min(5,max(g))
  rows <- do.call(rbind,lapply(sort(unique(f)),function(j) {
    rbind(audit(z,f==j,"group",j),audit(z,f==j,"positive",j,TRUE))
  }))
  if (!all(is.na(z$year))) {
    ys <- sort(unique(z$year))
    for (cut in c(.5,2/3,.8)) {
      test <- z$year > ys[floor(length(ys)*cut)]
      rows <- rbind(rows,audit(z,test,if(cut==2/3) "later" else paste0("train",100*cut),1))
    }
  }
  rows
}))
series <- do.call(rbind,lapply(split(allchecks,combo(allchecks,c("mode","series"))),function(z) {
  s <- sum(z$speed*z$n)
  data.frame(dataset=z$dataset[1],series=z$series[1],mode=z$mode[1],n=sum(z$n),
    skill=1-s/sum(z$exponential*z$n),vs_oracle=1-s/sum(z$oracle*z$n))
}))
sources <- aggregate(cbind(skill,vs_oracle)~dataset+mode,series,mean)
print(sources,row.names=FALSE,digits=5)
print(aggregate(cbind(skill,vs_oracle)~mode,sources,mean))
print(with(sources,table(mode,skill>0)))
cat("Max normalized optimization gap",max(allchecks$gap),
    "max absolute identity error",max(allchecks$identity_error),"\n")
write.csv(allchecks,"docs/kernel-audit-folds.csv",row.names=FALSE)
write.csv(sources,"docs/kernel-sensitivity.csv",row.names=FALSE)

# An additional transfer check. Fit speeds using the first survey only.
s <- as.data.frame(readxl::read_excel("../analysis/metrioptera/data/Roeselii_invasion_data.xlsx",
  sheet="Data for all years"))
x <- s[s[[1]] %in% 1989:1990,3]/1000
y <- s[s[[1]] %in% 2008:2010,3]/1000
stopifnot(length(x)==108,length(y)==233)
sweden <- function(x,y,t0,t1) {
  fit <- fit_speed_kernel(x,t0)
  m <- fit$annual_mean*t1
  law1 <- mix_law(fit$parameters)
  stopifnot(max(abs(kernel_survival(y,fit,t1)-law1$S(y/m)))<1e-10)
  c(speed=mean(y-2*m*law1$M(y/m)+m*law1$c0),
    single=mean(y-1.5*m+2*m*exp(-y/m)))
}
print(rbind(main=sweden(x,y,10,30),by_year=sweden(x,y,9,29),positive=sweden(x[x>0],y[y>0],10,30)))
