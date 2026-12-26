source("docs/transferable-pilot.R",encoding="UTF-8")
source("R/stable_kernel.R",encoding="UTF-8")
tp_one <- function(z,mode) {
  xy <- trans_split(z,mode,2L)
  if(is.null(xy))return(NULL)
  x <- xy$x; y <- xy$y;t <- xy$timed
  a <- .transfer_setup(x$distance,1,if(!t)x$group,if(t)x$year,t,1)
  h <- .mid_setup(a);s <- a$s;r <- s$m;p <- s$p;b <- h$b
  K <- drop(h$H%*%b)
  period <- if(mode=="fixed")rep(1,nrow(y))else y$year
  wt <- 1/as.numeric(table(period)[as.character(period)])/length(unique(period))
  gamma <- sum(wt*(y$distance/r+p*.transfer_gc(a$k)-2*.speed_integral(y$distance*p/r,a$k,1)))
  M <- function(z)matrix(.transport_m(z,h),nrow=length(z))
  out <- drop(crossprod(wt,M(y$distance*p/r)))-p*K
  n <- length(s$center)
  g <- .guard_geometry(h,p)
  tm <- .guard_targets(a,h,g)
  grid <- expand.grid(stab=c(0,30,300),reg=c(.001,.05),B=c(.04,.08),alpha=c(0,1))
  d <- vapply(seq_len(nrow(grid)),function(i) {
    if(n<3)return(b*0)
    decay <- (1+n/40)^(-2*grid$alpha[i])
    .guard_solve(g,tm$T,tm$V,grid$reg[i]*sqrt(decay/n),grid$stab[i]*decay,grid$B[i])
  },numeric(length(b)))
  L <- drop(2*crossprod(d,out))
  C <- p*colSums(d*(h$H%*%d))
  A <- 2*p*drop(crossprod(d,K))-2*apply(d,2,function(v).mid_min(h,v))
  B <- grid$B
  amp <- pmin(1,2*B/pmax(1e-12,A+sqrt(A^2+4*B*pmax(C,0))))
  do.call(rbind,lapply(c(0,10,40,100),function(vv){
    w <- amp*n/(n+vv)
    data.frame(z[1,c("batch","dataset","series")],mode=mode,grid,shrink=vv,gamma=gamma,
      gain=L*w-C*w^2,harm=A*w+C*w^2,row.names=NULL)
  }))
}
tp_eval <- function(){
  z <- trans_dev()
  cl <- parallel::makePSOCKcluster(4)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(path) {setwd(path);source("docs/transferable-tune.R");TRUE},getwd())
  v <- do.call(rbind,parallel::parLapplyLB(cl,split(z,z$k),function(x)
    do.call(rbind,lapply(c("later","both","fixed"),function(m)tp_one(x,m))),chunk.size=1))
  st <- aggregate(cbind(gain,harm,gamma)~batch+dataset+mode+B+alpha+shrink+stab+reg,v,mean)

  st <- subset(st,!dataset%in%c("arctic_tern","steller_sea_lion","montagus_harrier"))
  st$win <- st$gain>1e-10
  grid <- aggregate(cbind(gain,harm,gamma,win)~mode+B+alpha+shrink+stab+reg,st,mean)
  grid$imp <- grid$gain/grid$gamma*100
  tab <- reshape(grid[c("mode","B","alpha","shrink","stab","reg","imp","win","harm")],idvar=c("B","alpha","shrink","stab","reg"),timevar="mode",direction="wide")
  tab$worst <- apply(tab[paste0("imp.",c("later","fixed","both"))],1,min)
  write.csv(tab,"docs/transferable-tune.csv",row.names=FALSE)
  for(s in split(tab,tab$B))print(head(s[order(-s$worst),],4),digits=4,row.names=FALSE)
  print(table(unique(st[c("dataset","mode")])$mode))
}
if(sys.nframe()==0L)tp_eval()
