# Exploratory complete forward evaluation. One prediction for every
# observed year except the first. No future labels enter a fit.
source("docs/block-pool.R",encoding="UTF-8")
origins <- function(z) {
  yy <- sort(unique(z$year))
  if(length(yy)<2) return(NULL)
  do.call(rbind,lapply(yy[-1],function(i) {
    x <- z[z$year<i,]
    y <- z[z$year==i,]
    if(!any(x$distance>0)) return(NULL)
    t <- length(unique(x$year))>=2
    a <- .transfer_setup(x$distance,1,if(!t) x$group,if(t) x$year,t,1)
    f <- .block_fit(a,t,t)
    score <- function(u) {
      d <- transport_crps(u,y$distance)/a$s$m
      stopifnot(min(d$lower)>=-.00020001)
      mean(d$transport)
    }
    v <- list(peak=.block_fit(a,t,t,"peak"),pool=pool_fit(a,t,t),
              static_pool=pool_fit(a,FALSE,t))
    b <- transport_crps(f,y$distance)/a$s$m
    local <- fit_local_kernel(x$distance,group=if(!t)x$group,year=if(t)x$year)
    d <- transfer_score(local,y$distance,1)
    stopifnot(max(abs(d[,"gamma"]/a$s$m-b$gamma))<1e-8)
    data.frame(z[1,c("panel","dataset","series")],year=i,n=nrow(y),train=nrow(x),
       gamma=mean(b$gamma),spectral=mean(b$transport),local=mean(d[,"transfer"])/a$s$m,
       as.list(vapply(v,score,numeric(1))))
  }))
}
run_origins <- function() {
  v <- do.call(rbind,lapply(c("field","gps"),function(p) {
    z <- block_data(p)
    do.call(rbind,lapply(split(z,z$k),origins))
  }))
  cols <- c("gamma","spectral","local","peak","pool","static_pool")
  ser <- aggregate(v[cols],v[c("panel","dataset","series")],mean)
  src <- aggregate(ser[cols],ser[c("panel","dataset")],mean)
  g <- merge(src,read.csv("docs/block-clusters.csv"))
  tab <- do.call(rbind,lapply(c("all","cluster","field","gps"),function(i) {
    d <- if(i=="all") g else if(i=="cluster")aggregate(g[cols],g["cluster"],mean) else g[g$panel==i,]
    do.call(rbind,lapply(c("spectral","peak","pool","static_pool"),function(v) {
      a <- d
      if(v!="spectral") a$peak <- a[[v]]
      x <- block_test(a,if(v=="spectral") v else "peak")
      x$model <- v
      data.frame(layer=i,x,local_gain=1-mean(d$local)/mean(d$gamma))
    }))
  }))
  write.csv(v,"docs/block-origins-years.csv",row.names=FALSE)
  write.csv(src,"docs/block-origins-study.csv",row.names=FALSE)
  write.csv(tab,"docs/block-origins-test.csv",row.names=FALSE)
  print(c(rows=sum(v$n),years=nrow(unique(v[c("dataset","year")]))))
  print(tab[c("layer","model","studies","wins","relative","log_e","lower","local_gain")],digits=4,row.names=FALSE)
}
if(sys.nframe()==0L) run_origins()
