# Fixed research weights. A cluster contains its complete training and test data.
source("docs/pivot-evaluation.R",encoding="UTF-8")
source("docs/cohort-test.R",encoding="UTF-8")
pv_null <- function(z) {
  # Mathematical counterexample, not an observed dataset. Vary one cluster.
  # Keep sample sizes, year and group labels, remove its longest early movement
  # (replace by a stay) and let all later breeders return to the same box.
  z <- subset(z,dataset=="westerholz_blue_tit")
  yrs <- sort(unique(z$year))
  post <- z$year>yrs[floor(length(yrs)*2/3)]
  z$distance[post] <- 0
  z$distance[which.max(z$distance)] <- 0
  stopifnot(nrow(z)==257,sum(post)==97)
  d <- do.call(rbind,lapply(pv_plan(z,FALSE)$todo,function(xy) {
    x <- xy$x;y <- xy$y
    f <- fit_pivot_kernel(x$distance,year=x$year)
    s <- pivot_crps(f,y$distance)
    data.frame(mode=xy$mode,fold=xy$fold,year=y$year,
      gain=s$gain/f$annual_mean,mean_km=f$annual_mean,gate=f$fit$gate)
  }))
  stopifnot(nrow(d)==194)
  write.csv(aggregate(cbind(gain,mean_km,gate)~mode+fold+year,d,mean),
            "docs/pivot-null-folds.csv",row.names=FALSE)
  yr <- aggregate(gain~mode+year,d,mean)
  aggregate(gain~mode,yr,mean)
}
pv_test <- function(z=pv_sources()) {
  all <- subset(read.csv("docs/pivot-new-studies.csv"),batch=="primary"&mode!="fixed")
  w <- out <- null <- list()
  alt <- pv_null(z)
  for(task in c("later","joint")){
    d <- subset(all,mode==task)
    delta <- d$exponential-d$pivot
    change <- d$dataset=="westerholz_blue_tit"
    counter <- delta
    counter[change] <- alt$gain[alt$mode==task]
    keep <- .25
    independent <- mean(keep*delta+(1-keep)*counter)
    stopifnot(independent<0,sum(change)==1L,length(delta)==4L)
    null[[task]] <- data.frame(mode=task,keep=keep,actual=delta[change],alternative=counter[change],
                      panel=mean(delta),panel_alt=mean(counter),expectation=independent)
    cases <- c("primary","USGS","nest","novel",paste0("drop_",d$dataset))
    for(id in cases){
      a <- d
      if(id=="nest")a <- subset(a,dataset%in%c("pinedale_songbirds","westerholz_blue_tit"))
      if(id=="novel")a <- subset(a,!dataset%in%c("pendleton_vireo","westerholz_blue_tit"))
      if(startsWith(id,"drop_"))a <- subset(a,dataset!=substring(id,6L))
      a$cluster <- a$dataset
      if(id=="USGS")a$cluster[a$dataset%in%c("pinedale_songbirds","pendleton_vireo")] <- "USGS"
      cl <- split(a,a$cluster)
      m <- vapply(cl,nrow,integer(1))
      y <- vapply(cl,function(x)mean(x$exponential-x$pivot),numeric(1))
      stopifnot(abs(weighted.mean(y,m)-mean(a$exponential-a$pivot))<1e-12)
      e <- cluster_e(y,m,.08000001)
      refs <- c("exponential","gamma","local","stable","lognormal","no_gate")
      eff <- 1-mean(a$pivot)/colMeans(a[refs])
      band <- colMeans(a[c("near","mid","far")])/mean(a$exponential)
      i <- length(w)+1L
      out[[i]] <- data.frame(mode=task,scheme=id,N=sum(m),J=length(y),n=sum(a$n),
        gain=weighted.mean(y,m),as.list(e),as.list(eff),as.list(band))
      w[[i]] <- data.frame(mode=task,scheme=id,cluster=names(m),m=m,weight=m/sum(m),y=y,row.names=NULL)
    }
  }
  write.csv(do.call(rbind,w),"docs/pivot-weights.csv",row.names=FALSE)
  write.csv(do.call(rbind,out),"docs/pivot-inference.csv",row.names=FALSE)
  write.csv(do.call(rbind,null),"docs/pivot-null.csv",row.names=FALSE)
  print(do.call(rbind,out),digits=5,row.names=FALSE)
  print(do.call(rbind,null),digits=7,row.names=FALSE)
}
if(sys.nframe()==0L)pv_test()
