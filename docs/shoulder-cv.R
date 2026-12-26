source("docs/shoulder-screen.R",encoding="UTF-8")
cv_one <- function(z) {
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
    id <- if(mode=="later")y$year else rep(1,nrow(y))
    wt <- 1/as.numeric(table(id)[as.character(id)])/length(unique(id))
    u <- h$u[-1]-h$b/2
    K <- drop(h$H%*%h$b)
    Hj <- slab(h,NULL,1,1)$H
    Kj <- drop(Hj%*%h$b)
    widths <- c(.25,.75,1.5,2.5)
    obj <- function(s,v,w) {
      p <- s$p
      if(!p||length(s$center)<3)return(matrix(0,length(widths),5))
      m <- drop(crossprod(w,matrix(.transport_m(v,h),nrow=length(v))))
      L <- 2*(m-p*K)
      L1 <- 2*(drop(crossprod(w,slab(h,NULL,v,p)$m))-p*Kj)
      reg <- .02*(1+sqrt(a$mass))/sqrt(length(s$center))
      pen <- reg*ifelse(u>.5&u<.9,.5,1)
      t(vapply(widths,function(width){
        tgt <- .mid_moment(h,s$center,s$wt,.mid_width(s,a$k,width))
        D <- .mid_solve(h,tgt,pen)-h$b
        c(L=sum(D*L),K=p*sum(D*(h$H%*%D)),A=sum(D*L1),C=p*sum(D*(Hj%*%D)),
          lo=2*sum(D*K)*p-2*.mid_min(h,D))
      },numeric(5)))
    }
    inner <- Reduce("+",lapply(a$folds,function(f){
       if(!a$multiple || f$p==0)return(matrix(0,length(widths),5))
       obj(f,f$z,rep(1/length(f$z),length(f$z)))
    }))/length(a$folds)
    colnames(inner) <- c("Lcv","Kcv","Acv","Ccv","locv")
    outer <- obj(s,y$distance*s$p/s$m,wt)
    colnames(outer) <- c("L","K","A","C","lo")
    data.frame(z[rep(1,length(widths)),c("panel","dataset","series")],mode=mode,mass=a$mass,
         width=widths,inner,outer)
  }))
}
if(sys.nframe()==0L) {
  z <- rbind(cohort_data("new"),cohort_data("development"))
  cl <- parallel::makePSOCKcluster(4L,port=sample(18000:38000,1))
  parallel::clusterCall(cl,function(dir) {
    setwd(dir)
    source("docs/shoulder-cv.R",encoding="UTF-8")
    TRUE
  },getwd())
  v <- do.call(rbind,parallel::parLapplyLB(cl,split(z,z$k),cv_one,chunk.size=1L))
  parallel::stopCluster(cl)
  write.csv(v,"docs/shoulder-cv-series.csv",row.names=FALSE)
}
