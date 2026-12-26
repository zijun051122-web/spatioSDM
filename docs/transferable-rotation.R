# Post-hoc sensitivity only. Repeat the group assignment, not the studies.
source("docs/transferable-evaluation.R",encoding="UTF-8")
rotation_one <- function(v){
  z <- v$data
  held <- v$index
  opts <- list()
  for(f in 1:5){
    xy <- trans_split(z,"joint",f,5L)
    if(is.null(xy))next
    x <- xy$x; y <- xy$y; t <- xy$timed
    yr <- if(t)x$year;g <- if(!t)x$group
    k <- fit_stable_kernel(x$distance,year=yr,group=g)
    u <- fit_local_kernel(x$distance,year=yr,group=g)
    v <- transfer_score(u,y$distance,1)
    r <- k$annual_mean
    a <- transport_crps(k,y$distance)
    stopifnot(max(abs(a$gamma-v[,"gamma"])/r)<1e-8)
    opts[[f]] <- data.frame(year=y$year,stable=a$transport/r,gamma=a$gamma/r,
      local=v[,"transfer"]/r,exponential=v[,"exponential"]/r)
  }
  d <- do.call(rbind,opts)
  raw <- colMeans(aggregate(d[-1],d[1],mean)[-1])
  stopifnot(nrow(d)==sum(z$year>sort(unique(z$year))[floor(2*length(unique(z$year))/3)]))
  data.frame(dataset=z$dataset[1],permutation=held,n=nrow(d),as.list(raw))
}
st_rotate <- function(z=st_data(),times=40L){
  set.seed(1709,kind="Mersenne-Twister",sample.kind="Rejection")
  z <- subset(z,batch=="direct")
  tasks <- list()
  for(i in 0:times)for(d in split(z,z$k,drop=TRUE)){
    if(i)d$rank <- sample.int(max(d$rank))[d$rank]
    tasks[[length(tasks)+1L]] <- list(index=i,data=d)
  }
  cl <- parallel::makePSOCKcluster(4L)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(p){setwd(p);source("docs/transferable-rotation.R",encoding="UTF-8");TRUE},getwd())
  v <- do.call(rbind,parallel::parLapplyLB(cl,tasks,rotation_one,chunk.size=3L))
  ref <- subset(read.csv("docs/transferable-new-studies.csv"),mode=="joint"&batch=="direct")
  x <- merge(subset(v,permutation==0),ref,by="dataset")
  stopifnot(nrow(x)==3,max(abs(x$stable.x-x$stable.y),abs(x$local.x-x$local.y))<1e-9)
  write.csv(v,"docs/transferable-rotation.csv",row.names=FALSE)
  d <- subset(v,permutation>0)
  avg <- aggregate(cbind(gamma,stable,local,exponential)~permutation,d,mean)
  for(m in c("gamma","local","exponential")){
    imp <- 1-avg$stable/avg[[m]]
    print(c(ref=m,overall=1-mean(avg$stable)/mean(avg[[m]]),wins=sum(imp>0),quantile(imp)))
  }
}
if(sys.nframe()==0L)st_rotate()
