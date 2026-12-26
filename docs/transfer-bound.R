# Deterministic W1 perturbations of the complete test distributions, keeping
# fitted functions and test-fold weights fixed. Recompute the Gamma denominator.
f <- read.csv("docs/transfer-folds.csv")
x <- subset(f,model=="transfer")
g <- subset(f,model=="gamma")
stopifnot(nrow(x)==nrow(g),all(x[,1:7]==g[,1:7]),all(x$inner_gain+1e-10*x$mean_km>=x$inner_lower),
          max(abs(x$crps+x$observed_gain-g$crps)/x$mean_km)<1e-11)
x$gamma <- g$crps
group <- function(x,keys) split(x,do.call(interaction,c(x[keys],list(drop=TRUE))))
series <- do.call(rbind,lapply(group(x,c("panel","mode","dataset","series")),function(z) {
  w <- z$test/sum(z$test)
  data.frame(panel=z$panel[1],mode=z$mode[1],dataset=z$dataset[1],series=z$series[1],
    diff=sum(w*z$observed_gain),den=sum(w*z$gamma),m=sum(w*z$mean_km),
    L=sum(w*z$mean_km*z$lip),n=sum(z$test))
}))
bound <- function(v,rho) {
  num <- v$diff-v$L*rho
  den <- v$den+sign(num)*v$m*rho
  stopifnot(all(v$den>v$m*rho))
  mean(tapply(num/den,v$dataset,mean))
}
cert <- function(v) {
  cap <- .99*min(v$den/v$m)
  radius <- if(bound(v,0)<=0) 0 else if(bound(v,cap)>=0) cap else
    uniroot(function(r) bound(v,r),c(0,cap),tol=1e-12)$root
  data.frame(panel=v$panel[1],mode=v$mode[1],studies=length(unique(v$dataset)),n=sum(v$n),
             empirical=bound(v,0),rho=radius,lower_001=bound(v,.001),
             lower_005=bound(v,.005),lower_01=bound(v,.01))
}
a <- do.call(rbind,lapply(group(series,c("panel","mode")),cert))
u <- do.call(rbind,lapply(group(series,c("panel","mode","dataset")),function(v)
  data.frame(dataset=v$dataset[1],cert(v))))
summary <- subset(read.csv("docs/transfer-summary.csv"),model=="gamma")
b <- merge(a,summary,by=c("panel","mode"))
stopifnot(max(abs(b$empirical-b$mean))<1e-10)
write.csv(a,"docs/transfer-bound.csv",row.names=FALSE)
write.csv(u,"docs/transfer-bound-sources.csv",row.names=FALSE)
print(a,row.names=FALSE,digits=5)
print(subset(u,panel=="fresh"&mode=="group"),row.names=FALSE,digits=4)
tab <- do.call(rbind,lapply(group(x,c("panel","mode")),function(z){
  data.frame(panel=z$panel[1],mode=z$mode[1],folds=nrow(z), records=sum(z$test),
    corrected=sum(z$share>0),inner_positive=sum(z$inner_lower>0),
    median_inner_lower=if(any(z$inner_lower>0)) median((z$inner_lower/z$mean_km)[z$inner_lower>0]) else NA,
    wins=sum(z$observed_gain>0),ties=sum(z$share==0),losses=sum(z$observed_gain<0),
    positive_lcb=sum(z$lcb95>0))
}))
write.csv(tab,"docs/transfer-counts.csv",row.names=FALSE)
print(tab,row.names=FALSE,digits=4)
ss <- subset(read.csv("docs/transfer-series.csv"),mode=="group"&
             model%in%c("adaptive","gamma","transfer"))
vv <- reshape(ss[,c("panel","dataset","series","model","crps")],
              idvar=c("panel","dataset","series"),timevar="model",direction="wide")
vv$old <- 1-vv$crps.adaptive/vv$crps.gamma
vv$new <- 1-vv$crps.transfer/vv$crps.gamma
same <- aggregate(cbind(old,new)~panel+dataset,vv,mean)
same$change <- same$new-same$old
write.csv(same,"docs/transfer-matched.csv",row.names=FALSE)
print(aggregate(cbind(old,new,change)~panel,same,mean))
for(m in unique(u$mode)) {
  s <- subset(u,mode==m)
  w <- sum(s$empirical>1e-10)
  n <- sum(abs(s$empirical)>1e-10)
  cat(m,"positive / non-ties",w,n,"total",nrow(s),"p",binom.test(w,n)$p.value,"\n")
}
