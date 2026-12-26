# Fixed split inference for paired mean CRPS, not a sign test.
source("docs/risk-evaluation.R",encoding="UTF-8")
risk_bound <- function(d,level,alpha=.025) {
  x <- d$gain
  low <- d$lower
  high <- d$upper
  stopifnot(all(is.finite(x)),all(x>=low),all(x<=high))
  b <- max(-low)
  stopifnot(b>0)
  lam <- c(1/128,1/64,1/32,1/16,1/8,1/4,1/2,3/4,.95)/b
  loge <- function(t,v=x) {
    values <- vapply(lam,function(l) sum(log1p(l*v))-l*t,numeric(1))
    m <- max(values)
    m+log(mean(exp(values-m)))
  }
  a <- sum(low)
  h <- sum(high)
  if(loge(a)>=log(1/alpha)) {
    for(i in seq_len(80)) {
      mid <- (a+h)/2
      if(loge(mid)>=log(1/alpha)) a <- mid else h <- mid
    }
  }
  data.frame(level=level,blocks=nrow(d),positive=sum(x>0),gamma=sum(d$gamma),
     transport=sum(d$transport),gain=sum(x),relative=sum(x)/sum(d$gamma),
     range_low=sum(low),range_high=sum(high),log_e_zero=loge(0),p=min(1,exp(-loge(0))),
     lower975=a,hoeffding975=sum(x)-sqrt(log(1/alpha)*sum((high-low)^2)/2),
     best_log_e=loge(0,high))
}
risk_weight <- function(scores,w) {
  stopifnot(abs(sum(w)-1)<1e-8,all(w>0))
  scores[c("gamma","transport","gain","lower","upper")] <- lapply(
    scores[c("gamma","transport","gain","lower","upper")],function(x)x*w)
  scores
}
risk_block <- function(tab,key) {
  aggregate(tab[c("gamma","transport","gain","lower","upper")],tab[key],sum)
}
risk_raw <- function(x,name) {
  groups <- split(x,combo(x,c("dataset","series")))
  z <- do.call(rbind,lapply(groups,function(d) {
    a <- d$distance
    data.frame(dataset=d$dataset[1],series=d$series[1],n=length(a),groups=length(unique(d$group)),
      zeros=sum(a==0),min_km=min(a),median_km=median(a),mean_km=mean(a),sd_km=sd(a),
      max_km=max(a),share_max=max(a)/sum(a))
  }))
  write.csv(z,paste0("docs/risk-",name,"-raw.csv"),row.names=FALSE)
  print(z,digits=3,row.names=FALSE)
  grDevices::svg(paste0("docs/risk-",name,"-raw.svg"),width=11,height=2.3*ceiling(length(groups)/3))
  on.exit(grDevices::dev.off())
  graphics::par(mfrow=c(ceiling(length(groups)/3),3),mar=c(3.4,3,2.6,.6),mgp=c(1.7,.5,0))
  for(d in groups) graphics::hist(log10(1+1000*d$distance),breaks=22,col="#167872",border="white",
     xlab="log10(1 + metres)",ylab="N",cex.main=.86,
     main=paste0(d$dataset[1],"  (n=",nrow(d),")\n",substr(d$series[1],1,46)))
}
risk_direct_test <- function() {
  x <- risk_data()
  risk_raw(x,"direct")
  x$key <- combo(x,c("dataset","series"))
  # Shared physical field identifiers get the same split in all strata.
  x$set <- ""
  for(d in split(x,x$dataset)) {
    ids <- unique(d$key)
    overlap <- anyDuplicated(unique(d[c("key","group")])$group)>0
    for(k in ids) {
      pool <- if(overlap) d$group else d$group[d$key==k]
      ix <- x$key==k
      rk <- match(x$group[ix],sort(unique(pool),method="radix"))
      x$set[ix] <- ifelse(rk%%2==1,"train","test")
    }
  }
  stopifnot(nrow(unique(x[c("dataset","group","set")]))==nrow(unique(x[c("dataset","group")])))
  split_table <- aggregate(list(n=rep(1,nrow(x))),x[c("dataset","series","group","set")],sum)
  write.csv(split_table,"docs/risk-test-split.csv",row.names=FALSE)
  tabs <- do.call(rbind,lapply(split(x,x$key),function(z) {
    t <- subset(z,set=="train")
    y <- subset(z,set=="test")
    if(nrow(t)==0 || nrow(y)==0 || !any(t$distance>0)) {
      message("Unscorable: ",z$key[1])
      return(NULL)
    }
    f <- fit_transport_kernel(t$distance,group=t$group)
    a <- transport_crps(f,y$distance)
    g <- fit_local_kernel(t$distance,group=t$group)
    stopifnot(!any(y$group%in%t$group),max(abs(a$gamma-transfer_score(g,y$distance,1)[,"gamma"]))<1e-8*f$annual_mean)
    data.frame(y[c("dataset","series","group","key")],train=nrow(t),mean_km=f$annual_mean,
       a/f$annual_mean)
  }))
  tabs$n <- as.integer(ave(tabs$train,tabs$key,FUN=length))
  ns <- unique(tabs[c("dataset","key")])
  s <- table(ns$dataset)
  w <- 1/(length(s)*as.numeric(s[tabs$dataset])*tabs$n)
  tab <- risk_weight(tabs,w)
  study <- risk_block(tab,"dataset")
  group <- risk_block(tab,c("dataset","group"))
  ser <- risk_block(tab,c("dataset","series","train","n","mean_km"))
  study$relative <- study$gain/study$gamma
  ans <- rbind(risk_bound(study,"study"),risk_bound(group,"field_group"))
  for(k in c("study","group","ser","ans"))
    write.csv(get(k),paste0("docs/risk-test-",k,".csv"),row.names=FALSE)
  print(study,digits=5,row.names=FALSE)
  print(ans,digits=6,row.names=FALSE)
  print(colSums(ser[c("train","n")]))
  invisible(ans)
}
if(sys.nframe()==0L) risk_direct_test()
