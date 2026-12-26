source("docs/shoulder-evaluation.R",encoding="UTF-8")
# Historical data only. Re-use the split of each archived panel.
trans_dev <- function(){
  z <- rbind(shoulder_data(),cohort_data("new"),block_data("field"))
  z$batch <- ifelse(z$panel%in%c("new_animal","new_plant"),"shoulder",ifelse(z$panel=="field","block","cohort"))
  z
}
trans_split <- function(z,mode="later",fold=1L,parts=2L) {
  if(mode!="fixed")z <- z[!is.na(z$year),]
  years <- sort(unique(z$year))
  if(mode!="fixed"&&length(years)<2)return(NULL)
  train <- test <- rep(TRUE,nrow(z))
  if(mode!="fixed"){
    bound <- years[floor(length(years)*2/3)]
    train <- z$year<=bound
    test <- !train
  }
  if(mode!="later"){
    out <- z$rank%%parts==fold%%parts
    train <- train&!out
    test <- test&out
  }
  x <- z[train,]; y <- z[test,]
  if(!nrow(y)||!any(x$distance>0))return(NULL)
  if(mode!="fixed") stopifnot(max(x$year)<min(y$year))
  if(mode!="later") stopifnot(!any(y$group%in%x$group))
  timed <- mode!="fixed"&&length(unique(x$year))>1
  list(x=x,y=y,timed=timed)
}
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
  train <- drop(crossprod(s$wt,M(s$center)))-K
  mat <- do.call(rbind,lapply(a$folds,function(f)colMeans(M(f$z))-f$p*K))
  freq <- vapply(a$folds,function(f)length(f$z),numeric(1))
  V <- crossprod(scale(mat,center=TRUE,scale=FALSE))/nrow(mat)
  shift <- colMeans(mat)/max(.1,p)
  U <- tcrossprod(shift-train)+V/max(.1,p)
  grid <- expand.grid(mix=c(0,.25,.6),stab=c(0,3,30,300),reg=c(.001,.01,.05))
  d <- vapply(seq_len(nrow(grid)),function(i){
    if(n<3)return(b*0)
    H <- h; H$H <- h$H+grid$stab[i]*U
    target <- drop(H$H%*%b)+(1-grid$mix[i])*train+grid$mix[i]*shift
    .transport_opt(H,target,grid$reg[i]/sqrt(n))-b
  },numeric(length(b)))
  L <- drop(2*crossprod(d,out))
  C <- p*colSums(d*(h$H%*%d))
  A <- 2*p*drop(crossprod(d,K))-2*apply(d,2,function(v).mid_min(h,v))
  do.call(rbind,lapply(c(.002,.01,.04,.08),function(B){
    amp <- pmin(1,2*B/pmax(1e-12,A+sqrt(A^2+4*B*pmax(C,0))))
    data.frame(z[1,c("batch","dataset","series")],mode=mode,B=B,grid,gamma=gamma,
      gain=L*amp-C*amp^2,harm=A*amp+C*amp^2,row.names=NULL)
  }))
}
tp_eval <- function(){
  z <- trans_dev()
  cl <- parallel::makePSOCKcluster(4)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(path) {setwd(path);source("docs/transferable-pilot.R");TRUE},getwd())
  v <- do.call(rbind,parallel::parLapplyLB(cl,split(z,z$k),function(x)
    do.call(rbind,lapply(c("later","both","fixed"),function(m)tp_one(x,m))),chunk.size=1))
  st <- aggregate(cbind(gain,harm,gamma)~batch+dataset+mode+B+mix+stab+reg,v,mean)
  st <- subset(st,!dataset%in%c("arctic_tern","steller_sea_lion","montagus_harrier"))
  st$win <- st$gain>1e-10
  grid <- aggregate(cbind(gain,harm,gamma,win)~mode+B+mix+stab+reg,st,mean)
  grid$imp <- grid$gain/grid$gamma*100
  tab <- reshape(grid[c("mode","B","mix","stab","reg","imp","win","harm")],idvar=c("B","mix","stab","reg"),timevar="mode",direction="wide")
  tab$worst <- apply(tab[paste0("imp.",c("later","fixed","both"))],1,min)
  write.csv(tab,"docs/transferable-pilot.csv",row.names=FALSE)
  for(s in split(tab,tab$B))print(head(s[order(-s$worst),],3),digits=4,row.names=FALSE)
  print(table(unique(st[c("dataset","mode")])$mode))
}
if(sys.nframe()==0L)tp_eval()
