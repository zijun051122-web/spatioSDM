source("docs/cohort-evaluation.R",encoding="UTF-8")
source("docs/shoulder-pilot.R",encoding="UTF-8")
slab <- function(h,d,y,p) {
  # Contributions of the [.5,.9] integration region to p*d'H*d
  # and to the test projection. Both endpoints are knots.
  x <- h$q[match(.5,h$u)]; t <- h$q[match(.9,h$u)]
  ex <- function(cut) {
    b <- h$b
    idx <- which(h$q[-length(h$q)]>=cut)
    K <- h$H
    K[-idx,] <- 0
    K[,-idx] <- 0
    K[idx,idx] <- K[idx,idx]-cut
    K
  }
  H <- ex(x)-ex(t)
  m <- .transport_m(pmin(y,t),h)-.transport_m(pmin(y,x),h)
  list(H=H,m=matrix(m,nrow=length(y)))
}
grid_one <- function(z) {
  do.call(rbind,lapply(c("fixed","later"),function(mode){
    yy <- sort(unique(z$year))
    if(mode=="later"&&(anyNA(z$year)||length(yy)<2))return(NULL)
    tr <- if(mode=="fixed")z$rank%%2==1 else z$year<=yy[floor(2*length(yy)/3)]
    x <- z[tr,];y <- z[!tr,]
    if(!nrow(y)||!any(x$distance>0))return(NULL)
    t <- mode=="later"&&length(unique(x$year))>1
    a <- .transfer_setup(x$distance,1,if(!t)x$group,if(t)x$year,t,1)
    h <- .mid_setup(a)
    s <- a$s
    p <- s$p
    n <- length(s$center)
    v <- y$distance*p/s$m
    id <- if(mode=="later")y$year else rep(1,length(v))
    w <- 1/as.numeric(table(id)[as.character(id)])/length(unique(id))
    m <- drop(crossprod(w,matrix(.transport_m(v,h),nrow=length(v))))
    J <- slab(h,NULL,v,p)
    u <- h$u[-1]-h$b/2
    b <- h$b
    K <- drop(h$H%*%b)
    L <- drop(2*(m-p*K))
    L1 <- 2*(drop(crossprod(w,J$m))-p*drop(J$H%*%b))
    g <- sum(w*y$distance)/s$m+p*.transfer_gc(a$k)-2*sum(w*.speed_integral(v,a$k,1))
    do.call(rbind,lapply(c(0,.25,.65,1.5),function(width){
      tgt <- .mid_moment(h,s$center,s$wt,.mid_width(s,a$k,width))
      opts <- expand.grid(reg=c(.001,.01,.03,.1,.3),mid=c(.1,1,5))
      res <- t(vapply(seq_len(nrow(opts)),function(j){
        reg <- opts$reg[j]*(1+sqrt(a$mass))/sqrt(n)
        pen <- reg*ifelse(u>.5&u<.9,opts$mid[j],1)
        D <- .mid_solve(h,tgt,pen)-b
        lo <- 2*sum(D*K)*p-2*.mid_min(h,D)
        c(L=sum(D*L),K=p*sum(D*(h$H%*%D)),A=sum(D*L1),C=p*sum(D*(J$H%*%D)),lo=lo)
      },numeric(5)))
      data.frame(z[1,c("panel","dataset","series")],mode=mode,n=n,p=p,k=a$k,gamma=g,width=width,opts,res)
    }))
  }))
}
screen <- function() {
  z <- rbind(cohort_data("new"),cohort_data("development"))
  cl <- parallel::makePSOCKcluster(4L,port=sample(18000:38000,1))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(dir) {
    setwd(dir)
    source("docs/shoulder-screen.R",encoding="UTF-8")
    TRUE
  },getwd())
  v <- do.call(rbind,parallel::parLapplyLB(cl,split(z,z$k),grid_one,chunk.size=1L))
  write.csv(v,"docs/shoulder-pilot-series.csv",row.names=FALSE)
  print(head(v,1))
}
if(sys.nframe()==0L)screen()
