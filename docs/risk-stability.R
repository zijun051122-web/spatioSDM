# Post hoc regularization sensitivity, with exactly the primary holdout masks.
source("docs/risk-test.R",encoding="UTF-8")
keys <- read.csv("docs/risk-test-split.csv",colClasses=c("character","character","character","character","integer"))
dat <- risk_data()
d <- merge(dat,keys,by=c("dataset","series","group"),sort=FALSE)
stopifnot(nrow(d)==nrow(dat))
v <- do.call(rbind,lapply(split(d,combo(d,c("dataset","series"))),function(u) {
  x <- subset(u,set=="train")
  y <- subset(u,set=="test")
  a <- fit_transport_kernel(x$distance,group=x$group,stabilize=TRUE)
  tab <- transport_crps(a,y$distance)/a$annual_mean
  local <- fit_local_kernel(x$distance,group=x$group)
  fixed <- .fit_transfer(x$distance,1,x$group,NULL,FALSE,1,FALSE,TRUE)
  old <- function(f) mean(transfer_score(f,y$distance,1)[,"transfer"])/f$annual_mean
  data.frame(dataset=x$dataset[1],series=x$series[1],effective=a$fit$calibration_groups,
     fallback=!is.finite(a$fit$lambda),gamma=mean(tab$gamma),transport=mean(tab$transport),
     diff=mean(tab$gain),lower=mean(tab$lower),upper=mean(tab$upper),
     local=old(local),fixed=old(fixed))
}))
x <- aggregate(cbind(gamma,transport,diff,lower,upper,local,fixed)~dataset,v,mean)
x$gain <- x$diff
a <- risk_bound(risk_weight(x,rep(1/nrow(x),nrow(x))),"study")
stopifnot(abs(a$gamma-read.csv("docs/risk-test-ans.csv")$gamma[1])<1e-10)
write.csv(v,"docs/risk-stability-series.csv",row.names=FALSE)
write.csv(x,"docs/risk-stability-study.csv",row.names=FALSE)
write.csv(a,"docs/risk-stability-summary.csv",row.names=FALSE)
print(a,digits=5)
print(1-colMeans(x[c("local","fixed")])/mean(x$gamma))
print(x[c("dataset","gain")],digits=5)
