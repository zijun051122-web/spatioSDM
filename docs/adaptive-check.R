# From the repository root. Optional argument is a local copy of the Swedish workbook.
source("docs/adaptive-evaluation.R",encoding="UTF-8")
args <- commandArgs(trailingOnly=TRUE)
path <- if (length(args)) args[1] else "../analysis/metrioptera/data/Roeselii_invasion_data.xlsx"
d <- as.data.frame(readxl::read_excel(path,sheet="Data for all years"))
idx <- d[[1]]%in%1989:1990
x <- d[idx,3]/1000
y <- d[d[[1]]%in%2008:2010,3]/1000
g <- d[idx,1]
stopifnot(length(x)==108,length(y)==233)
# Independent piecewise integration of E[(S(t)-1{y>t})^2] over the test records.
direct <- function(S,y,extra=numeric()) {
  cuts <- sort(unique(c(0,y,extra,Inf)))
  sum(vapply(seq_len(length(cuts)-1L),function(j){
    p <- mean(y>cuts[j])
    integrate(function(t) (S(t)-p)^2 + p*(1-p),cuts[j],cuts[j+1],
              rel.tol=2e-9,abs.tol=1e-11,subdivisions=500L)$value
  },numeric(1)))
}
check_one <- function(x,y,g,t0,t1,setting) {
  r <- mean(x)*t1/t0
  z <- x/mean(x)
  a <- fit_adaptive_kernel(x,t0,group=g)
  b <- fit_adaptive_kernel(x,t0)
  laws <- list(exponential=law("exponential",1),gamma=profile_law("gamma",z),
               lognormal=profile_law("lognormal",z),erlang=mix_law(fit_speed_kernel(x)$parameters),
               adaptive_year=adaptive_law(a,z),adaptive_row=adaptive_law(b,z))
  out <- do.call(rbind,lapply(names(laws),function(nm){
    f <- laws[[nm]]
    score <- function(m) mean(y-2*m*f$M(y/m)+m*f$c0)
    u <- optimize(score,range(y[y>0])*c(.0001,100),tol=1e-9)
    data.frame(setting=setting,model=nm,
      h=if (nm=="adaptive_year") a$parameters$bandwidth else
        if(nm=="adaptive_row") b$parameters$bandwidth else NA,
      train=length(x),test=length(y),projected_km=r,observed_km=mean(y),
      forecast=score(r),observed_mean_diagnostic=score(mean(y)),
      oracle_mean=u$minimum,oracle_loss=u$objective)
  }))
  if (setting=="10_to_30") {
    k <- multi_year_kernel(a,t1)
    stopifnot(abs(direct(k$survival_fn,y,x*t1/t0) - out$forecast[out$model=="adaptive_year"])<1e-7,
              abs(out$forecast[out$model=="erlang"]-17.29137)<.000006)
  }
  out
}
sw <- rbind(check_one(x,y,g,10,30,"10_to_30"),check_one(x,y,g,9,29,"9_to_29"),
            check_one(x[x>0],y[y>0],g[x>0],10,30,"10_to_30_positive"))
print(sw[,c("setting","model","h","forecast","observed_mean_diagnostic")],row.names=FALSE,digits=7)
write.csv(sw,"docs/adaptive-sweden.csv",row.names=FALSE)
# Two separated uniform components. Verify the lower bound and the upper
# bound with code tolerance. The demonstration uses no field scores.
truth <- function(d) (punif(d,.5,1,lower.tail=FALSE)+punif(d,3.5,4,lower.tail=FALSE))/2
gap <- function(t) {
  mass <- function(j) truth(t+(j-1)*1.5)-truth(t+j*1.5)
  pmax(0,pmin(mass(1),mass(3))-mass(2))^2/6
}
L <- integrate(gap,0,.5)$value
bound <- function(n) 2.25*(sqrt(1/n)+sqrt(1/(4*n)+1e-12))^2
stopifnot(abs(L-1/48)<1e-12, bound(244)<L,bound(243)>=L-1e-14)
# Validate a real outer test fold, including the point mass, independently.
a <- new_events()
a <- subset(a,dataset=="monk_parakeet")
test <- (match(a$group,sort(unique(a$group),method="radix"))-1)%%5==0
f <- fit_adaptive_kernel(a$distance[!test],group=a$group[!test])
z <- read.csv("docs/adaptive-folds.csv")
target <- subset(z,dataset=="monk_parakeet"&model=="adaptive"&mode=="group"&fold==1)
num <- direct(multi_year_kernel(f,1)$survival_fn,a$distance[test],a$distance[!test])
stopifnot(nrow(target)==1,abs(num-target$crps)<1e-8, f$parameters$zero>0)
cat("Direct CRPS integration error (km):",abs(num-target$crps),"\n")
# Sensitivities use paired changes within the same set of studies.
a <- read.csv("docs/adaptive-sources.csv")
for (m in c("gamma","lognormal","zero_gamma","zero_lognormal")) {
  u <- subset(a,panel=="new"&mode=="group"&model==m)
  v <- subset(a,panel=="fish_average"&mode=="group"&model==m)
  stopifnot(nrow(u)==9,nrow(v)==1)
  cat(m,"omit monk",mean(u$improvement[u$dataset!="monk_parakeet"]),
      "parent average",mean(c(u$improvement[u$dataset!="clarkii"],v$improvement)),"\n")
}
cat("Uniform-mixture witness:",L,"bound at 244:",bound(244),"\n")
# Diagnostic only: treat each pooled empirical distribution as a *hypothetical*
# population, and compare the error of an available parametric law with the
# general bound. The unknown population gap cannot be estimated as a lower
# bound by optimizing a model on these same data.
fresh <- subset(new_events(),panel=="new")
prev <- subset(kernel_events(),dataset!="cork",select=c("dataset","series","group","distance"))
prev$panel <- "previous"
pool <- rbind(fresh,prev)
shape <- do.call(rbind,lapply(split(pool,combo(pool,c("panel","dataset","series"))),function(z){
  x <- z$distance/mean(z$distance)
  v <- 1-empirical(x)$c0
  B <- sum((as.numeric(table(z$group))/length(x))^2)
  models <- list(exponential=law("exponential",1),gamma=profile_law("gamma",x),
                 lognormal=profile_law("lognormal",x),zero_gamma=zero_profile("gamma",x),
                 zero_lognormal=zero_profile("lognormal",x))
  delta <- vapply(models,function(f) 1-2*mean(f$M(x))+f$c0-v,numeric(1))
  stopifnot(all(delta>=-1e-10))
  data.frame(panel=z$panel[1],dataset=z$dataset[1],series=z$series[1],n=length(x),
             effective=1/B,reference=names(delta),excess=unname(delta),floor=v,
             potential=unname(delta/(delta+v)),bound=B*(sqrt(v)+.5)^2)
}))
write.csv(shape,"docs/adaptive-shape.csv",row.names=FALSE)
agg <- aggregate(potential~panel+dataset+reference,shape,mean)
print(aggregate(potential~panel+reference,agg,mean))
print(with(shape,table(panel,reference,excess<bound)))
# Hold the reference denominator fixed to isolate the effect of replacing
# the estimator from changing the set of studies.
a <- subset(read.csv("docs/adaptive-series.csv"),panel%in%c("new","previous")&mode=="group")
z <- do.call(rbind,lapply(split(a,combo(a,c("panel","dataset","series"))),function(x) {
  val <- setNames(x$crps,x$model)
  ref <- val[c("gamma","lognormal","zero_gamma","zero_lognormal")]
  data.frame(panel=x$panel[1],dataset=x$dataset[1],reference=names(ref),
             erlang=1-val["erlang"]/ref,adaptive=1-val["adaptive"]/ref,
             increment=(val["erlang"]-val["adaptive"])/ref,row.names=NULL)
}))
z <- aggregate(cbind(erlang,adaptive,increment)~panel+dataset+reference,z,mean)
out <- do.call(rbind,lapply(split(z,combo(z,c("panel","reference"))),function(x) {
  ci <- study_interval(x$increment)
  data.frame(panel=x$panel[1],reference=x$reference[1],erlang=mean(x$erlang),
             adaptive=mean(x$adaptive),increment=mean(x$increment),lo=ci[1],hi=ci[2])
}))
stopifnot(max(abs(out$increment-out$adaptive+out$erlang))<1e-12)
write.csv(out,"docs/adaptive-bridge.csv",row.names=FALSE)
print(out,digits=5,row.names=FALSE)
# Entire sources without a single zero, not selected individuals.
positive <- names(which(tapply(fresh$distance,fresh$dataset,min)>0))
rr <- subset(read.csv("docs/adaptive-robust-source.csv"),
             iteration==0 & dataset%in%positive & reference%in%c("gamma","lognormal"))
pos <- do.call(rbind,lapply(split(rr,rr$reference),function(s) {
  stopifnot(nrow(s)==6)
  q <- study_interval(s$gain)
  data.frame(reference=s$reference[1],studies=nrow(s),wins=sum(s$gain>0),
             mean=mean(s$gain),lo=q[1],hi=q[2])
}))
write.csv(pos,"docs/adaptive-positive.csv",row.names=FALSE)
print(pos,digits=5,row.names=FALSE)
