# Post-scoring sensitivity only. Regroup whole origins within a project.
source("docs/pivot-evaluation.R",encoding="UTF-8")
pv_variant <- function(task) {
  z <- task$z
  opts <- list()
  for (s in split(z,z$k,drop=TRUE)) {
    mode <- task$mode
    k <- if(mode=="joint")s$parts[1]else 2L
    l <- lapply(if(mode=="joint")seq_len(k)else 2L,function(i){
      xy <- trans_split(s,mode,i,k)
      if(is.null(xy))return(NULL)
      x <- xy$x; y <- xy$y; t <- xy$timed
      yr <- if(t)x$year;g <- if(!t)x$group
      f <- fit_pivot_kernel(x$distance,year=yr,group=g)
      q <- fit_local_kernel(x$distance,year=yr,group=g)
      u <- fit_stable_kernel(x$distance,year=yr,group=g)
      r <- f$annual_mean
      a <- pivot_crps(f,y$distance)
      b <- transport_crps(u,y$distance)
      v <- transfer_score(q,y$distance,1)
      stopifnot(max(abs(b$gamma-v[,"gamma"]),abs(a$exponential-v[,"exponential"]))/r<1e-8)
      data.frame(year=y$year,pivot=a$pivot/r,stable=b$transport/r,gamma=b$gamma/r,
                 local=v[,"transfer"]/r,exponential=v[,"exponential"]/r)
    })
    d <- do.call(rbind,l)
    stopifnot(nrow(d)==sum(s$year>sort(unique(s$year))[floor(2*length(unique(s$year))/3)]))
    opts[[length(opts)+1L]] <- c(n=nrow(d),colMeans(aggregate(d[-1],d[1],mean)[-1]))
  }
  mat <- do.call(rbind,opts)
  data.frame(dataset=z$dataset[1],mode=task$mode,permutation=task$i,
             n=sum(mat[,1]),as.list(colMeans(mat[,-1,drop=FALSE])))
}
pv_rotate <- function(times=40L) {
  get <- function(p)subset(pv_sources(p),batch=="primary")
  z <- get(FALSE); pairs <- get(TRUE)
  stopifnot(nrow(pairs)==nrow(z)-23L)
  todo <- list()
  set.seed(1709,kind="Mersenne-Twister",sample.kind="Rejection")
  for(i in -1:times) {
    a <- if(i<0)pairs else z
    for(d in split(a,a$dataset)){
      if(i>0)d$rank <- sample.int(max(d$rank))[d$rank]
      for(mode in c("joint",if(i<=0)"later"))
        todo[[length(todo)+1L]] <- list(z=d,mode=mode,i=i)
    }
  }
  cl <- parallel::makePSOCKcluster(4L,port=sample(18000:37000,1))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(p){setwd(p);source("docs/pivot-sensitivity.R",encoding="UTF-8");TRUE},getwd())
  v <- do.call(rbind,parallel::parLapplyLB(cl,todo,pv_variant,chunk.size=1L))
  ref <- subset(read.csv("docs/pivot-new-studies.csv"),batch=="primary")
  x <- merge(subset(v,permutation==0),ref,by=c("dataset","mode"))
  stopifnot(nrow(x)==8,max(abs(x$stable.x-x$stable.y),abs(x$local.x-x$local.y),
      abs(x$pivot.x-x$pivot.y),abs(x$exponential.x-x$exponential.y))<1e-9)
  write.csv(v,"docs/pivot-sensitivity.csv",row.names=FALSE)
  avg <- aggregate(cbind(pivot,gamma,stable,local,exponential)~mode+permutation,v,mean)
  for(m in c("exponential","gamma","local","stable")){
    imp <- 1-avg$pivot/avg[[m]]
    d <- imp[avg$permutation>0]
    print(c(ref=m,avg=mean(d),wins=sum(d>0),quantile(d)))
    print(cbind(subset(avg,permutation==-1),imp=imp[avg$permutation==-1]))
  }
}
if(sys.nframe()==0L)pv_rotate()
