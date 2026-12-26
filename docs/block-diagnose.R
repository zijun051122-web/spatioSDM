source("docs/block-evaluation.R",encoding="UTF-8")
# Counterfactual score decomposition after the tests. Never used to fit.
audit_shape <- function(panel) {
  x <- block_data(panel)
  out <- do.call(rbind,lapply(split(x,x$k),function(d) {
    do.call(rbind,lapply(c("fixed","later"),function(mode) {
      u <- sort(unique(d$year))
      if(mode=="later"&&length(u)<2L) return(NULL)
      tr <- if(mode=="fixed")d$rank%%2==1L else d$year<=u[floor(length(u)*2/3)]
      w <- d[tr,]
      y <- d[!tr,]
      if(!nrow(y)||!any(w$distance>0)) return(NULL)
      tm <- mode=="later" && length(unique(w$year))>1L
      f <- fit_block_kernel(w$distance,group=if(!tm) w$group,year=if(tm) w$year)
      p <- f$parameters$positive
      r <- f$annual_mean
      v <- transport_crps(f,y$distance)
      years <- if(mode=="later")y$year else rep(0,nrow(y))
      wt <- 1/as.numeric(table(years)[as.character(years)])/length(unique(years))
      pos <- y$distance>0
      q <- sum(wt[pos])
      cond <- sum(wt*y$distance)/q
      gain <- sum(wt*v$gain)/r
      fixed <- transport_crps(f,0)$gain/r
      D <- function(z) sum(wt[pos]*transport_crps(f,z)$gain)/q/r-fixed
      # If q = 0 conditional shape is unobserved.
      if(q>0) {
        H <- D(y$distance[pos])
        H0 <- D(y$distance[pos]*r/p/cond)
        terms <- c(zeros=(q-p)*H,scale=p*(H-H0),shape=fixed+p*H0)
        stopifnot(abs(sum(terms)-gain)<1e-8)
      } else terms <- c(zeros=NA,scale=NA,shape=NA)
      data.frame(d[1,c("panel","dataset","series")],mode=mode,train=nrow(w),
         test=nrow(y),p=p,q=q,positive_mean_km=r/p,actual_positive_km=cond,
         gamma=sum(wt*v$gamma)/r,gain=gain,as.list(terms))
    }))
  }))
  old <- read.csv(paste0("docs/block-",panel,"-series.csv"))
  a <- merge(out,old,by=c("dataset","mode","series"))
  stopifnot(nrow(a)==nrow(out),max(abs(a$gamma.x-a$gamma.y))<1e-8,
     max(abs(a$gain-(a$gamma.y-a$spectral)))<1e-8)
  write.csv(out,paste0("docs/block-",panel,"-decomp.csv"),row.names=FALSE)
  print(out,digits=4,row.names=FALSE)
  invisible(out)
}
if(sys.nframe()==0L) audit_shape(commandArgs(TRUE)[1])
