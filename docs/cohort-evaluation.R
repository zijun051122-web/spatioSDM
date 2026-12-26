source("docs/block-evaluation.R",encoding="UTF-8")
source("R/envelope_kernel.R",encoding="UTF-8")
cohort_data <- function(panel="new") {
  if(panel=="development") return(rbind(block_data("gps"),block_data("field")))
  if(panel=="past") return(rbind(block_data("history"),block_data("fifth")))
  source("docs/cohort-animal/prepare.R",encoding="UTF-8")
  source("docs/cohort-plant/prepare.R",encoding="UTF-8")
  if(panel=="weaver") {
    z <- prepare_cohort_weaver()
    z$panel <- panel
  } else {
    a <- prepare_cohort_animal()
    p <- prepare_cohort_plant()
    b <- read.csv("docs/cohort-bbl/distances.csv")
    stopifnot(nrow(b)==502L,nrow(a)==469L,nrow(p)==7647L)
    z <- rbind(transform(a,panel="animal"),transform(p,panel="plant"),
               transform(b[names(a)],panel="banding"))
    source("docs/cohort-extra/prepare.R",encoding="UTF-8")
    e <- prepare_cohort_extra()
    stopifnot(nrow(e)==180L)
    z <- rbind(z,transform(e[names(a)],panel="extra"))
  }
  z$group <- as.character(z$group)
  z$k <- combo(z,c("dataset","series"))
  z$rank <- NA_integer_
  for(d in split(z,z$dataset)) {
    common <- anyDuplicated(unique(d[c("series","group")])$group)>0L
    for(key in unique(d$k)) {
      i <- z$k==key
      g <- if(common) d$group else z$group[i]
      z$rank[i] <- match(z$group[i],sort(unique(g),method="radix"))
    }
  }
  stopifnot(all(is.finite(z$distance)),all(z$distance>=0),!anyNA(z$rank))
  z
}
cohort_models <- c("gamma","envelope","spectral","local","peak","transport","exponential","lognormal")
cohort_fold <- function(x,y,mode,fold) {
  timed <- mode%in%c("later","rolling")
  if(timed) stopifnot(max(x$year)<min(y$year)) else stopifnot(!any(x$group%in%y$group))
  if(!nrow(y)||!nrow(x)||!any(x$distance>0)) return(NULL)
  t <- timed && length(unique(x$year))>1L
  yr <- if(t) x$year else NULL
  g <- if(t) NULL else x$group
  a <- .transfer_setup(x$distance,1,g,yr,t,1)
  f <- .envelope_fit(a,t,t)
  r <- f$annual_mean
  p <- f$parameters
  d <- p$weights-p$basis$b
  loss <- function(v)transport_crps(v,y$distance)
  s <- loss(f)
  b <- loss(.block_fit(a,t,t))
  pc <- loss(.block_fit(a,t,t,"peak"))
  z <- loss(.transport_fit(a,t,t))
  local <- fit_local_kernel(x$distance,group=g,year=yr)
  q <- transfer_score(local,y$distance,1,.transfer_shape(a$folds,TRUE))
  v <- data.frame(gamma=s$gamma,envelope=s$transport,spectral=b$transport,local=q[,"transfer"],
      peak=pc$transport,transport=z$transport,exponential=q[,"exponential"],lognormal=q[,"lognormal"])
  cost <- p$positive*sum(d*(p$basis$H%*%d))
  stopifnot(max(abs(v$gamma-q[,"gamma"])/r)<1e-8,
    all(s$gain>=s$lower & s$gain<=s$upper),min(s$lower/r)>=-f$fit$harm-1e-8,
    abs(p$positive-local$parameters$positive)<1e-10,abs(local$annual_mean/r-1)<1e-9,
    max(abs(s$gain-(v$gamma-v$envelope))/r)<1e-8,all(is.finite(as.matrix(v))))
  id <- if(timed)y$year else rep(0,nrow(y))
  do.call(rbind,lapply(split(seq_len(nrow(y)),id),function(i)
    data.frame(x[1,c("dataset","series","panel")],mode=mode,fold=fold,train=nrow(x),test=length(i),
     train_groups=length(unique(x$group)),train_years=length(unique(stats::na.omit(x$year))),
     last_year=if(timed)max(x$year)else NA,year=if(timed)y$year[i[1]]else NA,
     mean_km=r,observed=mean(y$distance[i]),p=p$positive,q=mean(y$distance[i]>0),
     shape=p$shape,ne=f$fit$calibration_groups,trust=f$fit$trust,cost=cost,
     linear=mean(s$gain[i])/r+cost,harm=f$fit$harm,lower=s$lower[1]/r,
     as.list(colMeans(v[i,])))))
}
cohort_one <- function(z) {
  out <- list()
  calc <- function(tr,te,mode,i=1)cohort_fold(z[tr,],z[te,],mode,i)
  out[[1]] <- calc(z$rank%%2==1,z$rank%%2==0,"fixed")
  if(!z$panel[1]%in%c("field","gps")) {
    f <- 1+(z$rank-1)%%min(5L,max(z$rank))
    for(i in sort(unique(f)))out[[length(out)+1L]] <- calc(f!=i,f==i,"group",i)
  }
  yy <- sort(unique(z$year))
  if(!anyNA(z$year)&&length(yy)>1L) {
    cut <- floor(length(yy)*2/3)
    out[[length(out)+1L]] <- calc(z$year<=yy[cut],z$year>yy[cut],"later")
    for(i in yy[-seq_len(cut)])out[[length(out)+1L]] <- calc(z$year<i,z$year==i,"rolling",i)
  }
  do.call(rbind,out)
}
cohort_summary <- function(v) {
  keys <- c("panel","dataset","series","mode")
  ser <- do.call(rbind,lapply(split(v,combo(v,keys)),function(s) {
    w <- if(s$mode[1]=="group") s$test else rep(1,nrow(s))
    d <- vapply(s[cohort_models]/s$mean_km,weighted.mean,numeric(1),w=w)
    l <- vapply(s[cohort_models],weighted.mean,numeric(1),w=s$test)
    data.frame(s[1,keys],n=sum(s$test),as.list(d),linear=weighted.mean(s$linear,w),
       cost=weighted.mean(s$cost,w),as.list(setNames(1-l/l["gamma"],paste0("cv_",names(l)))))
  }))
  src <- aggregate(ser[setdiff(names(ser),c(keys,"n"))],ser[setdiff(keys,"series")],mean)
  src <- merge(src,aggregate(n~panel+dataset+mode,ser,sum))
  stopifnot(max(abs(src$linear-src$cost-src$gamma+src$envelope))<1e-9)
  pool <- rbind(src,transform(src,panel="all"))
  sumtab <- do.call(rbind,lapply(split(pool,combo(pool,c("panel","mode"))),function(s) {
    avg <- colMeans(s[cohort_models])
    data.frame(s[1,c("panel","mode")],n=sum(s$n),studies=nrow(s),model=names(avg),avg=avg,
      gain=1-avg/avg["gamma"],wins=colSums(s$gamma-as.matrix(s[cohort_models])>1e-10),
      ties=colSums(abs(s$gamma-as.matrix(s[cohort_models]))<=1e-10),
      vs_env=1-avg["envelope"]/avg,env_wins=colSums(as.matrix(s[cohort_models])-s$envelope>1e-10),
      cv=colMeans(s[paste0("cv_",names(avg))]),row.names=NULL)
  }))
  list(folds=v,series=ser,studies=src,summary=sumtab)
}
cohort_eval <- function(panel="new",workers=3L) {
  z <- cohort_data(panel)
  keys <- c("panel","dataset","series")
  print(c(rows=nrow(z),studies=length(unique(z$dataset)),series=length(unique(z$k))))
  split_tab <- aggregate(list(n=z$rank),z[c(keys,"group","rank")],length)
  split_tab$training <- split_tab$rank%%2==1
  write.csv(split_tab,paste0("docs/cohort-",panel,"-split.csv"),row.names=FALSE)
  parts <- split(z,z$k)
  if(workers>1) {
    cl <- parallel::makePSOCKcluster(workers,port=sample(18000:38000,1))
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl,function(path) {
      setwd(path)
      source("docs/cohort-evaluation.R",encoding="UTF-8")
      TRUE
    },getwd())
    ans <- parallel::parLapplyLB(cl,parts,cohort_one,chunk.size=1L)
  } else ans <- lapply(parts,cohort_one)
  v <- do.call(rbind,ans)
  if(panel=="development") {
    ref <- rbind(read.csv("docs/block-field-folds.csv"),read.csv("docs/block-gps-folds.csv"))
    k <- merge(v,subset(ref,mode!="group"),by=c("dataset","series","mode","fold","test"))
    k <- k[is.na(k$year)&is.na(k$test_year)|k$year==k$test_year,]
    stopifnot(nrow(k)==nrow(v),max(abs(k$local.x-k$local.y)/k$mean_km.x)<1e-8,
       max(abs(k$gamma.x-k$gamma.y)/k$mean_km.x)<1e-8)
  }
  x <- cohort_summary(v)
  for(n in names(x))write.csv(x[[n]],paste0("docs/cohort-",panel,"-",n,".csv"),row.names=FALSE)
  print(subset(x$summary,panel=="all"&model%in%c("gamma","envelope","local","peak","spectral")),
        row.names=FALSE,digits=4)
  invisible(x)
}
if(sys.nframe()==0L)cohort_eval(commandArgs(TRUE)[1])
