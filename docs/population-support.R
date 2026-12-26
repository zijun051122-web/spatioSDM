source("docs/population-evaluation.R",encoding="UTF-8")
source("R/observed_kernel.R",encoding="UTF-8")
source("docs/population-portal/prepare.R",encoding="UTF-8")

# Use only known distances from the station map or the protocol radius.
# Keep the zero atom and the window mean fixed on the two discrete designs.
score_design <- function(x,y,fold,mode,bf) {
  id <- x$dataset[1]
  stopifnot(if(mode=="group") !any(y$group%in%x$group) else max(x$year)<min(y$year))
  yy <- if(mode=="later") x$year else NULL
  gg <- if(mode=="group") x$group else NULL
  f <- fit_local_kernel(x$distance,group=gg,year=yy)
  prev <- fit_transfer_kernel(x$distance,group=gg,year=yy)
  ref <- f
  ref$parameters$share <- 0
  upper <- if(id=="Butler2023") .001 else Inf
  batches <- if(id=="Portal") split(y,paste(y$group,y$start)) else list(y)
  raw <- transfer_score(f,y$distance,1)
  old <- transfer_score(prev,y$distance,1)
  r <- f$annual_mean
  tol <- 1e-8*r
  stopifnot(max(abs(raw[,"gamma"]-old[,"gamma"]))<=tol)
  prob <- do.call(rbind,lapply(batches,function(b) {
    support <- switch(id,Portal=portal_support(b$group[1],b$start[1]),
                     teleius_butterfly=bf,Butler2023=NULL)
    v <- b$distance
    h <- observed_kernel(ref,support,upper)
    z <- observed_kernel(prev,support,upper)
    q <- observed_kernel(f,support,upper)
    safe <- guarded_kernel(f,support,upper)
    lv <- transfer_score(f,v,1)
    lo <- transfer_score(prev,v,1)
    g <- h$crps(v)
    k <- q$crps(v)
    o <- z$crps(v)
    w <- safe$crps(v)
    err <- max(abs(c(lv[,"gamma"]-g-h$guaranteed_gain,lv[,"transfer"]-k-q$guaranteed_gain,
                    lo[,"transfer"]-o-z$guaranteed_gain)))
    stopifnot(all(h$admissible(v)),all(q$admissible(v)),err<tol,
       min(lv[,"gamma"]-w)>=safe$gamma_floor-tol,safe$gamma_floor>0,
       q$guaranteed_gain>0, h$guaranteed_gain>0,
       abs(q$zero-f$parameters$zero)<1e-10,if(is.infinite(upper)) abs(q$mean-r)<tol else TRUE)
    data.frame(g,k,o,w,delta_gamma=h$guaranteed_gain,delta_new=q$guaranteed_gain,
               bound=safe$gamma_floor,retain=safe$retained,share=safe$share,error=err)
  }))
  stopifnot(nrow(prob)==nrow(y))
  data.frame(dataset=id,series=y$series[1],mode=mode,fold=fold,train=nrow(x),test=nrow(y),
             first_test=if(mode=="later") min(y$year) else NA,designs=length(batches),
             gamma=mean(raw[,"gamma"]),new=mean(raw[,"transfer"]),transfer=mean(old[,"transfer"]),
             as.data.frame(as.list(colMeans(prob))),min_bound=min(prob$bound),min_delta=min(prob$delta_new),
             max_error=max(prob$error))
}
run_design <- function() {
  bf <- butterfly_support()
  a <- subset(prepare_population_animal(),dataset=="teleius_butterfly")
  b <- subset(prepare_population_plant(),dataset=="Butler2023")
  p <- prepare_population_portal()
  parts <- c(list(a),split(b,b$series),split(p,p$series))
  x <- do.call(rbind,lapply(parts,function(z) {
    g <- sort(unique(z$group),method="radix")
    f <- 1+(match(z$group,g)-1)%%min(5L,length(g))
    out <- lapply(seq_len(max(f)),function(i) score_design(z[f!=i,],z[f==i,],i,"group",bf))
    if(z$dataset[1]=="Portal") {
      yy <- sort(unique(z$year))
      cut <- yy[floor(2*length(yy)/3)]
      out <- c(out,list(score_design(z[z$year<=cut,],z[z$year>cut,],1L,"later",bf)))
    }
    do.call(rbind,out)
  }))
  stopifnot(sum(x$test[x$mode=="group"])==4560+589+272)
  keys <- c("dataset","series","mode","fold")
  ref <- merge(x,subset(read.csv("docs/population-folds.csv"),model=="new"),by=keys)
  stopifnot(nrow(ref)==12,max(abs(ref$new/ref$crps-1))<1e-8)
  ser <- do.call(rbind,lapply(split(x,combo(x,keys[1:3])),function(z) {
    fields <- names(z)[match("gamma",names(z)):match("share",names(z))]
    v <- vapply(z[fields],weighted.mean,numeric(1),w=z$test)
    a <- as.data.frame(as.list(v))
    cbind(z[1,keys[1:3]],n=sum(z$test),a,min_floor=min(z$min_bound),
          min_delta=min(z$min_delta),max_err=max(z$max_error),
          new_raw=1-a$new/a$gamma,old_raw=1-a$transfer/a$gamma,
          gain_gamma=1-a$g/a$gamma,gain_new=1-a$k/a$new,new_equal=1-a$k/a$g,
          new_old=1-a$k/a$o,safe_raw=1-a$w/a$gamma,safe_equal=1-a$w/a$g)
  }))
  ans <- aggregate(cbind(new_raw,old_raw,gain_gamma,gain_new,new_equal,new_old,
                 safe_raw,safe_equal,retain,share)~dataset+mode,ser,mean)
  write.csv(x,"docs/population-support-folds.csv",row.names=FALSE)
  write.csv(ser,"docs/population-support-series.csv",row.names=FALSE)
  write.csv(ans,"docs/population-support-summary.csv",row.names=FALSE)
  print(ans,digits=6,row.names=FALSE)
  print(ser[c("dataset","series","mode","n","min_floor","min_delta","max_err")],digits=6,row.names=FALSE)
}
if(sys.nframe()==0L) run_design()
