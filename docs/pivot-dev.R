source("docs/pivot-gap.R",encoding="UTF-8")
source("R/pivot_kernel.R",encoding="UTF-8")
pv_hist <- function(){
  a <- pivot_previous()
  z <- trans_dev()
  z <- subset(z,!dataset%in%c("arctic_tern","steller_sea_lion","montagus_harrier"))
  q <- rbind(z[names(a)],a)
  q$k <- as.character(q$k)
  q
}
pv_splits <- function(z) {
  if(length(unique(na.omit(z$year)))<2L)return(list())
  l <- trans_split(z,"later")
  if(is.null(l))return(list())
  x <- list(c(l,list(mode="later",fold=1L)))
  if(z$dataset[1]=="emperor_goose")return(x)
  m <- min(max(z$rank),5L)
  for(i in seq_len(m)){
    q <- trans_split(z,"joint",i,m)
    if(!is.null(q))x[[length(x)+1L]] <- c(q,list(mode="joint",fold=i))
  }
  x
}
pv_path <- function(xy) {
  x <- xy$x; y <- xy$y
  s <- .transfer_period(x$distance,rep(1,nrow(x)),if(xy$timed)x$year,xy$timed,1)
  v <- y$distance*s$p/s$m
  ex <- y$distance/s$m+s$p/2+2*expm1(-v)
  h <- .pivot_basis()
  M <- sweep(matrix(.transport_m(v,h),nrow=length(v)),2,s$p*drop(h$H%*%h$b))
  configs <- expand.grid(reg=c(.002,.02,.1),B=c(.015,.04,.08,.2),joint=c(TRUE,FALSE))
  policy <- data.frame(cost=c(0,.5,1,2,4,.5,1,2),rule=c(rep("ratio",5),rep("positive",3)))
  t <- .pivot_signal(s,h)
  P <- lapply(seq_len(nrow(configs)),function(j){
    a <- .pivot_direction(s,h,t,configs$reg[j],configs$B[j],configs$joint[j])
    w <- a$cap*mapply(function(c,r).pivot_strength(t,c,r),policy$cost,policy$rule)
    pred <- 2*drop(M%*%a$d)
    list(delta=outer(pred,w)-rep(s$p*a$Q*w^2,each=length(v)),
       grid=data.frame(configs[j,,drop=FALSE][rep(1,nrow(policy)),],policy,row.names=NULL))
  })
  vals <- do.call(cbind,lapply(P,"[[","delta"))
  yr <- sort(unique(y$year))
  grid <- do.call(rbind,lapply(P,"[[","grid"))
  do.call(rbind,lapply(yr,function(u){
    i <- y$year==u
    data.frame(z=rep(x$dataset[1],nrow(grid)),s=x$series[1],mode=xy$mode,
      batch=x$batch[1],year=u,test=sum(i),config=seq_len(nrow(grid)),grid,exp=mean(ex[i]),
      gain=colMeans(vals[i,,drop=FALSE]),row.names=NULL)
  }))
}
pv_run <- function(z=pv_hist()){
  cl <- parallel::makePSOCKcluster(4L)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(path){setwd(path);source("docs/pivot-dev.R");TRUE},getwd())
  tasks <- do.call(c,lapply(split(z,z$k),pv_splits))
  rows <- do.call(rbind,parallel::parLapplyLB(cl,tasks,pv_path,chunk.size=2L))
  shape <- unique(rows[c("config","reg","B","joint","cost","rule")])
  a <- aggregate(cbind(gain=gain*test,exp=exp*test,test)~config+z+s+year+batch+mode,rows,sum)
  b <- aggregate(cbind(gain=gain/test,exp=exp/test)~config+z+s+batch+mode,a,mean)
  v <- aggregate(cbind(gain,exp)~config+z+batch+mode,b,mean)
  v$pool <- ifelse(v$batch=="previous","prior","early")
  v$win <- v$gain>1e-9
  d <- aggregate(cbind(gain,exp,win)~config+pool+mode,v,mean)
  d$imp <- d$gain/d$exp*100
  d$id <- paste0(d$pool,substr(d$mode,1,1))
  h <- merge(shape,reshape(d[c("config","id","imp","win")],idvar="config",timevar="id",direction="wide"))
  n <- grep("^imp",names(h))
  h$min_gain <- apply(h[n],1,min)
  h$avg <- rowMeans(h[n])
  h$balance <- (h$min_gain+h$avg)/2
  write.csv(h,"docs/pivot-development.csv",row.names=FALSE)
  print(table(unique(v[c("z","pool","mode")])[c("pool","mode")]))
  print(head(h[order(-h$balance),],8),digits=3,row.names=FALSE)
  print(head(h[order(-h$min_gain),],3),digits=3,row.names=FALSE)
}
if(sys.nframe()==0L)pv_run()
