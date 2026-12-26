source("docs/pivot-dev.R",encoding="UTF-8")
pv_models <- c("exponential","pivot","gamma","local","stable","lognormal",
               "no_gate","no_center","post_cap","stable_exp","no_gate_center")
pv_stats <- c(pv_models,"observed_min","minimum","gate","near","mid","far","active")
pv_rank <- function(z) {
  z$k <- as.character(combo(z,c("dataset","series")))
  z$rank <- z$parts <- NA_integer_
  for(s in split(z,z$dataset)){
    common <- anyDuplicated(unique(s[c("series","group")])$group)>0L
    for(key in unique(s$k)){
      i <- z$k==key
      g <- if(common)s$group else z$group[i]
      g <- sort(unique(as.character(g)),method="radix")
      z$rank[i] <- match(z$group[i],g)
      z$parts[i] <- min(5L,length(g))
    }
  }
  stopifnot(!anyNA(z$rank),all(z$parts>1))
  z
}
pv_sources <- function(pairs=FALSE){
  for(id in c("america","field","other"))source(paste0("docs/pivot-",id,"/prepare.R"),encoding="UTF-8")
  z <- rbind(prepare_pivot_america(unique_pairs=pairs),prepare_pivot_field(unique_pairs=pairs),prepare_pivot_other())
  stopifnot(!anyNA(z),all(is.finite(z$distance)),min(z$distance)>=0)
  z$batch <- ifelse(z$dataset=="yamamoto_masu","supplement","primary")
  pv_rank(z)
}
pv_score <- function(xy) {
  x <- xy$x;y <- xy$y;t <- xy$timed
  group <- if(!t)x$group
  year <- if(t)x$year
  a <- .transfer_setup(x$distance,1,group,year,t,1)
  f <- .pivot_fit(a,t,t)
  public <- fit_pivot_kernel(x$distance,group=group,year=year)
  stopifnot(identical(f$parameters,public$parameters),identical(f$annual_mean,public$annual_mean),
            identical(f$fit,public$fit))
  s <- a$s; p <- s$p; r <- s$m
  v <- p*y$distance/r
  ex <- y$distance/r+p/2+2*expm1(-v)
  old <- .stable_fit(a,t,t)
  alt <- a;alt$k <- 1
  q <- fit_local_kernel(x$distance,group=group,year=year)
  ref <- transfer_score(q,y$distance,1,.transfer_shape(a$folds,TRUE))/r
  sc <- pivot_crps(f,y$distance)
  cr <- function(g)transport_crps(g,y$distance)$transport/r
  altloss <- function(...)pivot_crps(.pivot_fit(a,t,t,...),y$distance)$pivot/r
  pr <- data.frame(exponential=ex,pivot=sc$pivot/r,gamma=ref[,"gamma"],local=ref[,"transfer"],
      stable=cr(old),lognormal=ref[,"lognormal"],no_gate=altloss(cost=0),
      no_center=altloss(correct=FALSE),post_cap=altloss(joint=FALSE),
      stable_exp=cr(.stable_fit(alt,t,t)),no_gate_center=altloss(correct=FALSE,cost=0))
  d <- f$parameters$weights-f$parameters$basis$b
  h <- f$parameters$basis
  # Integrals relative to the same positive exponential for every kernel.
  H <- function(x).transport_cdf(x,f$parameters,p,FALSE)/p
  I <- function(u)drop(matrix(.transport_m(u,h),nrow=length(u))%*%d)
  band <- function(lo,hi) {
    z <- sort(unique(c(lo,h$q[h$q>lo & h$q<hi],hi)))
    base <- sum(vapply(seq_len(length(z)-1L),function(j)
       integrate(function(v)exp(-2*v)-H(v)^2,z[j],z[j+1L],abs.tol=1e-12)$value,numeric(1)))
    p*base+2*(I(pmin(hi,v))-I(pmin(lo,v)))
  }
  A <- band(0,qexp(.5));B <- band(qexp(.5),qexp(.9));C <- band(qexp(.9),Inf)
  gain <- sc$gain/r
  stopifnot(max(abs(ex-sc$exponential/r),abs(ex-ref[,"exponential"]),abs(A+B+C-gain))<1e-8,
      abs(q$annual_mean/r-1)<1e-9,abs(q$parameters$positive-p)<1e-10,
      min(gain)>=-f$fit$harm-1e-9,max(abs(gain-pr$exponential+pr$pivot))<1e-9,
      all(is.finite(as.matrix(pr))),max(abs(sc$lower/r+f$fit$harm))<1e-8)
  ids <- if(xy$mode=="fixed")rep(0,nrow(y))else y$year
  do.call(rbind,lapply(split(seq_len(nrow(y)),ids),function(j)
    data.frame(x[1,c("batch","dataset","series")],mode=xy$mode,fold=xy$fold,train=nrow(x),test=length(j),
       train_groups=length(unique(x$group)),last=if(xy$mode=="fixed")NA else max(x$year),year=ids[j[1]],
       shared=sum(y$group[j]%in%x$group),npos=sum(x$distance>0),mean_km=r,p=p,k=a$k,
       energy=f$fit$energy,noise=f$fit$noise,gate=f$fit$gate,amplitude=f$fit$trust,
       active=as.integer(f$fit$trust>0),minimum= -f$fit$harm,observed_min=min(gain[j]),
       near=mean(A[j]),mid=mean(B[j]),far=mean(C[j]),as.list(colMeans(pr[j,,drop=FALSE])),row.names=NULL)))
}
pv_reduce <- function(x,keys) {
  do.call(rbind,lapply(split(x,combo(x,keys)),function(d){
    n <- if("test"%in%names(d))d$test else d$n
    w <- if("year"%in%keys)n else rep(1,length(n))
    data.frame(d[1,keys],n=sum(n),as.list(vapply(d[pv_stats],weighted.mean,numeric(1),w=w)),row.names=NULL)
  }))
}
pv_summary <- function(ds) {
  do.call(rbind,lapply(split(ds,combo(ds,c("batch","mode"))),function(d){
    m <- colMeans(d[pv_models])
    a <- as.matrix(d[pv_models])-d$pivot
    data.frame(batch=d$batch[1],mode=d$mode[1],n=sum(d$n),studies=nrow(d),model=names(m),
      risk=m,vs_exp=1-m/m["exponential"],pivot_vs=1-m["pivot"]/m,wins=colSums(a>1e-10),
      ties=colSums(abs(a)<=1e-10),losses=colSums(a< -1e-10),row.names=NULL)
  }))
}
pv_plan <- function(z,fixed=TRUE) {
  todo <- list(); om <- list()
  for(s in split(z,z$k,drop=TRUE)){
    if(length(unique(na.omit(s$year)))<2L)next
    for(mode in c("later","joint",if(fixed)"fixed")){
      if(s$dataset[1]=="emperor_goose"&&mode!="later")next
      k <- if(mode=="joint")s$parts[1]else 2L
      for(i in if(mode=="joint")seq_len(k)else 2L){
        xy <- trans_split(s,mode,i,k)
        if(is.null(xy)){
          years <- sort(unique(na.omit(s$year)))
          test <- s$rank%%k==i%%k
          if(mode!="fixed")test <- test & s$year>years[floor(2*length(years)/3)]
          om[[length(om)+1L]] <- data.frame(s[1,c("batch","dataset","series")],mode,fold=i,
             test_missing=sum(test,na.rm=TRUE))
        }else todo[[length(todo)+1L]] <- c(xy,list(mode=mode,fold=i))
      }
    }
  }
  list(todo=todo,omit=do.call(rbind,om))
}
pv_run_scores <- function(z=pv_sources(),tag="new",workers=4L) {
  w <- function(x,id)write.csv(x,paste0("docs/pivot-",tag,"-",id,".csv"),row.names=FALSE)
  if(tag=="new")w(aggregate(list(n=z$year),z[c("batch","dataset","series","rank","parts","year")],length),"split")
  plan <- pv_plan(z,tag!="history")
  cl <- parallel::makePSOCKcluster(workers,port=sample(18000:38000,1))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(path){setwd(path);source("docs/pivot-evaluation.R",encoding="UTF-8");TRUE},getwd())
  d <- do.call(rbind,parallel::parLapplyLB(cl,plan$todo,pv_score,chunk.size=1L))
  keys <- c("batch","mode","dataset","series","year")
  yr <- pv_reduce(d,keys)
  se <- pv_reduce(yr,keys[1:4])
  st <- pv_reduce(se,keys[1:3])
  out <- pv_summary(st)
  stopifnot(all(d$shared[d$mode!="later"]==0),all(d$last[d$mode!="fixed"]<d$year[d$mode!="fixed"]),
    max(abs(st$near+st$mid+st$far-st$exponential+st$pivot))<1e-9)
  w(d,"folds");w(yr,"years");w(se,"series");w(st,"studies");w(out,"summary")
  if(nrow(as.data.frame(plan$omit))>0)w(plan$omit,"omit")
  print(subset(out,model%in%c("exponential","gamma","local","stable")),digits=5,row.names=FALSE)
  invisible(st)
}
pv_old <- function(z=pv_hist()) {
  z$parts <- ave(z$rank,z$k,FUN=function(i)min(5,max(i)))
  z$batch[z$batch!="previous"] <- "early"
  pv_run_scores(z,"history")
}
if(sys.nframe()==0L)if("--old"%in%commandArgs(TRUE))pv_old()else pv_run_scores()
