source("docs/adaptive-evaluation.R",encoding="UTF-8")
source("R/transfer_kernel.R",encoding="UTF-8")
source("docs/transfer-animal/prepare.R",encoding="UTF-8")
source("docs/transfer-plant/prepare.R",encoding="UTF-8")

# Run from source root. Use the exact percentile bootstrap for <= 9 studies.
transfer_data <- function() {
  x <- subset(kernel_events(),dataset!="cork")
  x$panel <- "first"
  b <- subset(new_events(),panel=="new")
  b$year <- as.integer(ifelse(grepl("^[12][0-9]{3}$",b$group),b$group,NA_character_))
  b$panel <- "second"
  c <- rbind(prepare_transfer_animal(),prepare_transfer_plant())
  c$panel <- "fresh"
  d <- rbind(x,b,c)
  stopifnot(sum(c$distance==0)==209,nrow(c)==5602,length(unique(c$dataset))==8,
    all(is.finite(d$distance)),!anyNA(d$group),!any(d$distance<0),
    length(unique(d$dataset))==25)
  d
}
# All these scores refer to the same train-test split and prediction scale.
# y may have many different elapsed times in the radial validation.
transfer_score <- function(fit,d,t,ln=NULL) {
  par <- fit$parameters
  k <- par$shape
  p <- par$positive
  m <- fit$annual_mean*t^par$power
  z <- d*p/m
  cm <- .transfer_gc(k)
  cg <- .speed_integral(z,k,1)
  cu <- .transfer_piece(z,par$local,TRUE)
  pool <- function(a) d + m*(p*((1-a)^2*cm+a^2*par$local$c0+2*a*(1-a)*par$cross)-
                         2*((1-a)*cg+a*cu))
  ctr <- fit$fit$cv
  j <- fit$fit$selected
  a0 <- if(fit$fit$validated && ctr$separation[j]>0)
    min(1,max(0,ctr$alignment[j]/ctr$separation[j])) else 0
  ans <- cbind(transfer=pool(par$share),gamma=pool(0),local=pool(1),
       no_shrink=pool(a0),exponential=d+m*(p/2+2*expm1(-z)))
  if(!is.null(ln)) {
    l <- law("lognormal",ln)
    ans <- cbind(ans,lognormal=d+m*(p*l$c0-2*l$M(z)))
  }
  stopifnot(all(is.finite(ans)),all(ans>=-1e-9))
  ans
}
# Deterministic bounds over all nonnegative test distances, including beyond
# the largest knot. Monotonicity suffices between knots.
transfer_constants <- function(spec) {
  par <- spec$parameters
  u <- par$local$knots
  y <- sort(unique(c(u,seq(0,max(u),length.out=1001))))
  G <- .speed_integral(y,par$shape,1)
  U <- .transfer_piece(y,par$local,TRUE)
  diff_hi <- max(0,U[-1]-G[-length(G)])
  diff_lo <- min(0,U[-length(U)]-G[-1])
  g <- pgamma(y,par$shape,rate=par$shape,lower.tail=FALSE)
  v <- .transfer_piece(y,par$local)
  deviation <- max(abs(v[-length(v)]-g[-1]),abs(g[-length(g)]-v[-1]))
  c(range=2*par$share*(diff_hi-diff_lo),lip=2*par$share*par$positive*deviation)
}
transfer_fit <- function(x,mode,method="main") {
  forward <- mode!="group" && method!="static"
  # In cohort forecasting, with recurring sites the estimand is future
  # events in those sites. Pair links in the crane data remain excluded.
  g <- if(!forward || x$dataset[1]=="whooping_crane") x$group else NULL
  years <- if(forward) x$year else NULL
  recent <- forward && method=="main"
  fit <- fit_transfer_kernel(x$distance,group=g,year=years,recent=recent)
  if(method!="main") return(fit)
  ids <- if(is.null(g)) seq_len(nrow(x)) else match(g,unique(g))
  v <- .transfer_folds(x$distance,rep(1,nrow(x)),ids,years,recent,1)
  list(fit=fit,ln=.transfer_shape(v,TRUE))
}
transfer_fold <- function(z,train,test,mode,i,quick=FALSE) {
  if (z$dataset[1]=="whooping_crane") train <- train & !(z$group%in%z$group[test])
  x <- z[train,]
  u <- z[test,]
  stopifnot(!any(train & test), nrow(x)>0, nrow(u)>0,
            if(mode=="group") !any(x$group%in%u$group) else max(x$year)<min(u$year))
  o <- transfer_fit(x,mode)
  f <- o$fit
  y <- u$distance
  sc <- transfer_score(f,y,1,o$ln)
  p <- f$parameters
  m <- f$annual_mean
  j <- f$fit$selected
  row <- f$fit$cv[j,]
  stopifnot(row$gain+1e-11*m>=row$lower)
  th <- unname(quantile(x$distance,.9,type=1))
  prob <- if(th==0) p$positive else kernel_survival(th,f,1)
  sg <- p$positive*pgamma(th*p$positive/m,p$shape,rate=p$shape,lower.tail=FALSE)
  if(!quick) {
    b <- fit_adaptive_kernel(x$distance,group=x$group)
    l <- adaptive_law(b,x$distance/b$annual_mean)
    sc <- cbind(sc,adaptive=y+b$annual_mean*(l$c0-2*l$M(y/b$annual_mean)))
  }
  if(mode!="group") {
    # Preserve identical scale on each pair of matched models.
    for(method in c("flat","static")) {
      f0 <- transfer_fit(x,mode,method)
      aux <- transfer_score(f0,y,1)[,c("transfer","gamma"),drop=FALSE]
      colnames(aux) <- paste0(method,"_",colnames(aux))
      sc <- cbind(sc,aux)
    }
  }
  const <- transfer_constants(f)
  gain <- mean(sc[,"gamma"]-sc[,"transfer"])
  test_groups <- if(mode=="group") u$group else u$year
  b2 <- sum((as.numeric(table(test_groups))/length(y))^2)
  rad <- if(const[2]>0) gain/const[2] else 0
  meta <- data.frame(panel=x$panel[1],dataset=x$dataset[1],series=x$series[1],
    mode=mode,fold=i,train=nrow(x),test=nrow(u),
    cutoff=if(mode=="group") NA_integer_ else max(x$year),
    first_test=if(mode=="group") NA_integer_ else min(u$year),
    train_groups=f$fit$groups,inner_n=f$fit$validated,
    test_groups=length(unique(test_groups)),effective_test=1/b2,mean_km=m,
    k=p$shape,share=p$share,width=p$bandwidth,p_positive=p$positive,
    inner_gain=row$gain,inner_lower=row$lower,observed_gain=gain,
    lip=const[[2]],range_km=const[[1]]*m,
    radius_km=max(0,rad),radius_relative=max(0,rad/m),
    lcb95=gain-const[[1]]*m*sqrt(b2*log(20)/2),
    brier_delta=mean((prob-(y>th))^2-(sg-(y>th))^2))
  if (abs(row$lower)>0 && p$share==0) stop("Invalid certificate")
  data.frame(meta,model=colnames(sc),crps=unname(colMeans(sc)),row.names=NULL)
}
transfer_run <- function(z,replicate_id=0L) {
  labels <- sort(unique(z$group),method="radix")
  n <- length(labels)
  stopifnot(n>1)
  if (replicate_id>0 && n>5) {
    set.seed(8371+replicate_id*1000+sum(utf8ToInt(as.character(z$series[1]))))
    labels <- sample(labels)
  }
  fold <- 1+(match(z$group,labels)-1)%%min(n,5)
  out <- lapply(seq_len(min(n,5)),function(i)
    transfer_fold(z,fold!=i,fold==i,"group",i,replicate_id>0))
  if (replicate_id==0 && all(!is.na(z$year))) {
    yy <- sort(unique(z$year))
    cut <- floor(2*length(yy)/3)
    stopifnot(cut>=1L)
    out <- c(out,list(transfer_fold(z,z$year<=yy[cut],z$year>yy[cut],"later",1L)),
       lapply(yy[-seq_len(cut)],function(y) transfer_fold(z,z$year<y,z$year==y,"rolling",y)))
  }
  do.call(rbind,out)
}
transfer_summary <- function(x) {
  group <- function(z,fields) split(z,combo(z,fields))
  series <- do.call(rbind,lapply(group(x,c("panel","dataset","series","mode")),function(a) {
    v <- split(a,a$model)
    cr <- vapply(v,function(u) weighted.mean(u$crps,u$test),numeric(1))
    ref <- v$transfer
    data.frame(panel=a$panel[1],dataset=a$dataset[1],series=a$series[1],mode=a$mode[1],
        n=sum(ref$test),model=names(cr),crps=cr,improvement=1-cr["transfer"]/cr,
        brier_delta_vs_gamma=weighted.mean(ref$brier_delta,ref$test),row.names=NULL)
  }))
  sources <- aggregate(cbind(improvement,brier_delta_vs_gamma)~panel+dataset+mode+model,series,mean)
  stats <- do.call(rbind,lapply(group(sources,c("panel","mode","model")),function(a){
    v <- a$improvement
    ci <- study_interval(v)
    w <- sum(v>1e-10)
    t <- sum(abs(v)<=1e-10)
    n <- length(v)
    data.frame(panel=a$panel[1],mode=a$mode[1],model=a$model[1],studies=n,
       wins=w,ties=t,mean=mean(v),median=median(v),lo=ci[1],hi=ci[2],
       min_omit=min((sum(v)-v)/(n-1)),max_omit=max((sum(v)-v)/(n-1)),
       sign_p=if(n>t) binom.test(w,n-t)$p.value else NA_real_,
       brier_delta_vs_gamma=mean(a$brier_delta_vs_gamma))
  }))
  list(folds=x,series=series,sources=sources,summary=stats)
}
transfer_jobs <- function(z,workers=3L) {
  if(workers==1) return(lapply(z,function(j) transfer_run(j$data,j$i)))
  pool <- NULL
  for(port in sample(18000:38000,4)) {
    pool <- tryCatch(parallel::makePSOCKcluster(workers,port=port),error=function(e) NULL)
    if (!is.null(pool)) break
  }
  if(is.null(pool)) return(lapply(z,function(j) transfer_run(j$data,j$i)))
  on.exit(parallel::stopCluster(pool))
  parallel::clusterCall(pool,function(root) {
    setwd(root)
    source("docs/transfer-evaluation.R",encoding="UTF-8")
    TRUE
  },getwd())
  parallel::parLapplyLB(pool,z,function(j) transfer_run(j$data,j$i),chunk.size=1L)
}
run_transfer <- function(workers=3L) {
  x <- transfer_data()
  d <- split(x,combo(x,c("panel","dataset","series")))
  tasks <- lapply(d,function(a) list(data=a,i=0L))
  ans <- transfer_summary(do.call(rbind,transfer_jobs(tasks,workers)))
  for(nm in names(ans)) write.csv(ans[[nm]],paste0("docs/transfer-",nm,".csv"),row.names=FALSE)
  print(subset(ans$summary,model=="gamma"),digits=5,row.names=FALSE)
  invisible(ans)
}
if(sys.nframe()==0L) run_transfer()
