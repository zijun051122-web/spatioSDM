source("docs/cohort-evaluation.R",encoding="UTF-8")
source("R/shoulder_kernel.R",encoding="UTF-8")
shoulder_models <- c("shoulder","flat","no_focus",cohort_models)
shoulder_data <- function(panel="fresh") {
  if(panel=="old") return(rbind(cohort_data("new"),cohort_data("development")))
  if(panel=="neon") {
    z <- transform(read.csv("docs/shoulder-neon/distances.csv"),panel="neon")
  } else {
    source("docs/shoulder-animal/prepare.R",encoding="UTF-8")
    source("docs/shoulder-plant/prepare.R",encoding="UTF-8")
    v <- prepare_shoulder_animal()
    z <- rbind(transform(v,panel="new_animal"),transform(prepare_shoulder_plant()[names(v)],panel="new_plant"))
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

# Integrate the gain only between the matched positive Gamma median and P90.
shoulder_mid <- function(m,d) {
  s <- m$parameters
  p <- s$positive
  k <- s$shape
  v <- d*p/m$annual_mean
  ends <- qgamma(c(.5,.9),k,rate=k)
  a <- ends[1]
  b <- ends[2]
  nodes <- c(a,if(m$kernel=="transport") s$basis$q else s$local$knots,b)
  nodes <- sort(unique(nodes[nodes>=a & nodes<=b]))
  G <- function(x)pgamma(x,k,rate=k,lower.tail=FALSE)
  M <- function(x).speed_integral(x,k,1)
  if(m$kernel=="transport") {
    A <- function(x).transport_cdf(x,s,p,FALSE)/p
    I <- function(x)drop(matrix(.transport_m(x,s$basis),nrow=length(x))%*%(s$weights-s$basis$b))
    val <- sum(vapply(seq_len(length(nodes)-1L),function(i)integrate(
      function(x)G(x)^2-A(x)^2,nodes[i],nodes[i+1L],abs.tol=1e-12,rel.tol=1e-9)$value,numeric(1)))
  } else {
    l <- s$local
    w <- s$share
    I <- function(x)w*(.transfer_piece(x,l,TRUE)-M(x))
    J <- function(x)((1+1/k)*pgamma(x,k+2,rate=k)+x^2*G(x))/2
    U <- .transfer_piece(nodes,l)
    left <- U[-length(U)]
    right <- U[-1L]
    slope <- l$slope[findInterval(nodes[-length(nodes)],l$knots)]
    c0 <- sum(diff(nodes)*(left^2+left*right+right^2))/3
    cross <- sum((left-nodes[-length(nodes)]*slope)*diff(M(nodes))+slope*diff(J(nodes)))
    val <- (2*w-w*w)*integrate(function(x)G(x)^2,a,b,abs.tol=1e-12)$value-w*w*c0-2*w*(1-w)*cross
  }
  p*val+2*(I(pmin(b,v))-I(pmin(a,v)))
}
shoulder_fold <- function(x,y,mode,fold) {
  timed <- mode%in%c("later","rolling","both")
  if(!nrow(y)||!nrow(x)||!any(x$distance>0))return(NULL)
  if(timed) stopifnot(max(x$year)<min(y$year)) else stopifnot(!any(x$group%in%y$group))
  t <- timed && length(unique(x$year))>1L
  yr <- if(t) x$year else NULL
  g <- if(t) NULL else x$group
  a <- .transfer_setup(x$distance,1,g,yr,t,1)
  f <- .mid_fit(a,t,t)
  flat <- .mid_fit(a,t,t,TRUE)
  neutral <- .mid_fit(a,t,t,focus=FALSE)
  old <- .envelope_fit(a,t,t)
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
  v <- data.frame(gamma=s$gamma,shoulder=s$transport,flat=loss(flat)$transport,no_focus=loss(neutral)$transport,envelope=loss(old)$transport,spectral=b$transport,local=q[,"transfer"],
      peak=pc$transport,transport=z$transport,exponential=q[,"exponential"],lognormal=q[,"lognormal"])
  cost <- p$positive*sum(d*(p$basis$H%*%d))
  stopifnot(max(abs(v$gamma-q[,"gamma"])/r)<1e-8,
    all(s$gain>=s$lower & s$gain<=s$upper),min(s$lower/r)>=-f$fit$harm-1e-8,
    abs(p$positive-local$parameters$positive)<1e-10,abs(local$annual_mean/r-1)<1e-9,
    max(abs(s$gain-(v$gamma-v$shoulder))/r)<1e-8,all(is.finite(as.matrix(v))))
  if(mode=="both") stopifnot(!any(x$group%in%y$group))
  vals <- s$gain/r
  mids <- sapply(list(shoulder=f,flat=flat,no_focus=neutral,envelope=old,spectral=.block_fit(a,t,t),local=local),
     function(model) shoulder_mid(model,y$distance))
  mids <- matrix(mids,nrow=nrow(y),dimnames=list(NULL,paste0("band_",c("shoulder","flat","no_focus","envelope","spectral","local"))))
  id <- if(timed)y$year else rep(0,nrow(y))
  do.call(rbind,lapply(split(seq_len(nrow(y)),id),function(i)
    data.frame(x[1,c("dataset","series","panel")],mode=mode,fold=fold,train=nrow(x),test=length(i),
     train_groups=length(unique(x$group)),train_years=length(unique(stats::na.omit(x$year))),
     last_year=if(timed)max(x$year)else NA,year=if(timed)y$year[i[1]]else NA,
     mean_km=r,observed=mean(y$distance[i]),p=p$positive,q=mean(y$distance[i]>0),
     shape=p$shape,ne=f$fit$effective_groups,width=f$fit$width,trust=f$fit$trust,cost=cost,
     linear=mean(s$gain[i])/r+cost,harm=f$fit$harm,lower=s$lower[1]/r,
     observed_min=min(vals[i]),shared=sum(y$group[i]%in%x$group),
     as.list(colMeans(mids[i,,drop=FALSE])),as.list(colMeans(v[i,,drop=FALSE])))))
}
shoulder_summary <- function(v) {
  keys <- c("panel","dataset","series","mode")
  ser <- do.call(rbind,lapply(split(v,combo(v,keys)),function(s) {
    w <- if(s$mode[1]=="group") s$test else rep(1,nrow(s))
    d <- vapply(s[shoulder_models]/s$mean_km,weighted.mean,numeric(1),w=w)
    l <- vapply(s[shoulder_models],weighted.mean,numeric(1),w=s$test)
    band <- vapply(s[c("observed_min",grep("^band_",names(s),value=TRUE))],weighted.mean,numeric(1),w=w)
    data.frame(s[1,keys],as.list(band),n=sum(s$test),as.list(d),linear=weighted.mean(s$linear,w),
       cost=weighted.mean(s$cost,w),as.list(setNames(1-l/l["gamma"],paste0("cv_",names(l)))))
  }))
  src <- aggregate(ser[setdiff(names(ser),c(keys,"n"))],ser[setdiff(keys,"series")],mean)
  src <- merge(src,aggregate(n~panel+dataset+mode,ser,sum))
  stopifnot(max(abs(src$linear-src$cost-src$gamma+src$shoulder))<1e-9)
  pool <- rbind(src,transform(src,panel="all"))
  sumtab <- do.call(rbind,lapply(split(pool,combo(pool,c("panel","mode"))),function(s) {
    avg <- colMeans(s[shoulder_models])
    bands <- colMeans(s[grep("^band_",names(s))])/avg["gamma"]
    names(bands) <- sub("^band_","",names(bands))
    data.frame(s[1,c("panel","mode")],mid=bands[names(avg)],n=sum(s$n),studies=nrow(s),model=names(avg),avg=avg,
      gain=1-avg/avg["gamma"],wins=colSums(s$gamma-as.matrix(s[shoulder_models])>1e-10),
      ties=colSums(abs(s$gamma-as.matrix(s[shoulder_models]))<=1e-10),
      vs_new=1-avg["shoulder"]/avg,new_wins=colSums(as.matrix(s[shoulder_models])-s$shoulder>1e-10),
      cv=colMeans(s[paste0("cv_",names(avg))]),row.names=NULL)
  }))
  list(folds=v,series=ser,studies=src,summary=sumtab)
}

shoulder_one <- function(z,old) {
  out <- list()
  calc <- function(tr,te,mode,i=1)shoulder_fold(z[tr,],z[te,],mode,i)
  out[[1L]] <- calc(z$rank%%2==1,z$rank%%2==0,"fixed")
  if(!old){
    f <- 1+(z$rank-1)%%min(5L,max(z$rank))
    for(i in sort(unique(f)))out[[length(out)+1L]] <- calc(f!=i,f==i,"group",i)
  }
  if(old && anyNA(z$year))return(do.call(rbind,out))
  z <- z[!is.na(z$year),]
  yy <- sort(unique(z$year))
  if(length(yy)>1L) {
    cut <- floor(length(yy)*2/3)
    out[[length(out)+1L]] <- calc(z$year<=yy[cut],z$year>yy[cut],"later")
    if(!old) {
      out[[length(out)+1L]] <- calc(z$year<=yy[cut]&z$rank%%2==1,z$year>yy[cut]&z$rank%%2==0,"both")
      for(i in yy[-seq_len(cut)])out[[length(out)+1L]] <- calc(z$year<i,z$year==i,"rolling",i)
    }
  }
  do.call(rbind,out)
}
shoulder_run <- function(panel="fresh",workers=4) {
  z <- shoulder_data(panel)
  base <- paste0("docs/shoulder-",panel,"-")
  cat("data",panel,nrow(z),length(unique(z$dataset)),length(unique(z$k)),"\n")
  if(panel!="old"){
    tab <- z[c("dataset","series","group","year","rank")]
    tab$year[is.na(tab$year)] <- 0
    write.csv(aggregate(list(n=z$distance),tab,length),paste0(base,"split.csv"),row.names=FALSE)
  }
  cl <- parallel::makePSOCKcluster(workers,port=sample(18000:38000,1))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(path) {
    setwd(path)
    source("docs/shoulder-evaluation.R",encoding="UTF-8")
    TRUE
  },getwd())
  ans <- parallel::parLapplyLB(cl,split(z,z$k),shoulder_one,old=panel=="old",chunk.size=1L)
  v <- do.call(rbind,ans)
  if(panel=="old"){
    v$panel <- ifelse(v$panel%in%c("gps","field"),"block","cohort")
  }
  out <- shoulder_summary(v)
  if(panel=="old") {
    old <- rbind(read.csv("docs/cohort-new-studies.csv"),read.csv("docs/cohort-development-studies.csv"))
    ck <- merge(out$studies,old,by=c("dataset","mode"))
    stopifnot(nrow(ck)==113L,max(abs(ck$gamma.x-ck$gamma.y),abs(ck$envelope.x-ck$envelope.y),
       abs(ck$local.x-ck$local.y))<1e-8)
  }
  for(n in names(out))write.csv(out[[n]],paste0(base,n,".csv"),row.names=FALSE)
  print(subset(out$summary,model%in%c("shoulder","local","flat","gamma")),row.names=FALSE,digits=5)
}
if(sys.nframe()==0L)shoulder_run(commandArgs(TRUE)[1])
