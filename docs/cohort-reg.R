# All choices in this screen are retrospective. Scores from any newly
# collected sources are kept out of these calculations.
source("docs/block-evaluation.R",encoding="UTF-8")
source("docs/cohort-screen-fit.R",encoding="UTF-8")
opts <- expand.grid(budget=c(.003,.03,.08),reg=c(.003,.015,.06),
                    discount=c(0,1,4),blend=0)
cohort_grid <- function(z) {
  do.call(rbind,lapply(c("fixed","later"),function(mode) {
    yy <- sort(unique(z$year))
    if(mode=="later" && length(yy)<2) return(NULL)
    tr <- if(mode=="fixed") z$rank%%2==1 else z$year<=yy[floor(2*length(yy)/3)]
    x <- z[tr,]; y <- z[!tr,]
    t <- mode=="later" && length(unique(x$year))>1
    a <- .transfer_setup(x$distance,1,if(!t)x$group,if(t)x$year,t,1)
    id <- if(mode=="later")y$year else rep(1,nrow(y))
    wt <- 1/as.numeric(table(id)[as.character(id)])/length(unique(id))
    do.call(rbind,lapply(seq_len(nrow(opts)),function(j) {
      o <- opts[j,]
      f <- .screen_fit(a,t,t,o$budget,o$reg,o$discount,o$blend)
      r <- f$annual_mean
      sc <- transport_crps(f,y$distance)/r
      stopifnot(min(sc$lower)> -o$budget-1e-8)
      data.frame(z[1,c("dataset","series","panel")],mode=mode,j=j,
        gamma=sum(wt*sc$gamma),new=sum(wt*sc$transport),harm=f$fit$harm,ng=a$s$p*sum((f$parameters$weights-f$parameters$basis$b)*(f$parameters$basis$H%*%(f$parameters$weights-f$parameters$basis$b))),n=f$fit$calibration_n,ne=f$fit$calibration_groups)
    }))
  }))
}
run_dev <- function() {
  z <- rbind(block_data("gps"),block_data("field"))
  parts <- split(z,z$k)
  cl <- parallel::makePSOCKcluster(3L,port=sample(18000:38000,1L))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(dir) {
    setwd(dir)
    source("docs/cohort-reg.R",encoding="UTF-8")
    TRUE
  },getwd())
  v <- do.call(rbind,parallel::parLapplyLB(cl,parts,cohort_grid,chunk.size=1L))
  st <- aggregate(cbind(gamma,new,harm,ng,n,ne)~panel+dataset+mode+j,v,mean)
  st <- merge(st,read.csv("docs/block-clusters.csv"))
  st <- merge(st,read.csv("docs/block-new-studies.csv")[c("dataset","mode","local","spectral","peak","gamma")],
              by=c("mode","dataset"),suffixes=c("",".ref"))
  stopifnot(max(abs(st$gamma-st$gamma.ref))<1e-9,nrow(st)==86*nrow(opts))
  tab <- do.call(rbind,lapply(split(st,combo(st,c("mode","j"))),function(x) {
    j <- x$j[1]
    y <- x$gamma-x$new
    cl <- tapply(y,x$cluster,sum)
    B <- max(table(x$cluster))*opts$budget[j]
    data.frame(opts[j,],j=j,mode=x$mode[1],n=nrow(x),rel=100*mean(y)/mean(x$gamma),
      wins=sum(y>1e-10),vs_local=sum(x$local-x$new>1e-10),log_e=sum(log1p(.8*cl/B)),
      field=100*mean(y[x$panel=="field"])/mean(x$gamma[x$panel=="field"]),
      cost=mean(x$harm))
  }))
  write.csv(st,"docs/cohort-reg-study.csv",row.names=FALSE)
  write.csv(tab,"docs/cohort-reg.csv",row.names=FALSE)
  print(tab[order(tab$j,tab$mode),],digits=3,row.names=FALSE)
}
if(sys.nframe()==0L)run_dev()
