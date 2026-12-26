source("docs/risk-evaluation.R",encoding="UTF-8")
source("R/block_kernel.R",encoding="UTF-8")
block_data <- function(panel) {
  if(panel=="field" || panel=="ducks") {
    source("docs/block-animal/prepare.R",encoding="UTF-8")
    source("docs/block-plant/prepare.R",encoding="UTF-8")
    z <- if(panel=="ducks") prepare_block_ducks() else rbind(prepare_block_plant(),prepare_block_animal())
  } else if(panel=="gps") {
    z <- read.csv("docs/block-gps/steps.csv",colClasses=c(group="character"))
    # Exclude poultry-market transport and household pets (not wild animals).
    z <- z[!z$dataset%in%c("GPS49520609","GPS300222057"),]
  } else if(panel=="fifth") z <- risk_data() else z <- risk_data(FALSE)
  if(panel!="history") z$panel <- panel
  z$group <- as.character(z$group)
  stopifnot(all(is.finite(z$distance)&z$distance>=0),!anyNA(z[c("dataset","series","group")]))
  z$k <- combo(z,c("dataset","series"))
  z$rank <- NA_integer_
  for(d in split(z,z$dataset)) {
    common <- anyDuplicated(unique(d[c("series","group")])$group)>0
    for(k in unique(d$k)) {
      i <- z$k==k
      g <- if(common) d$group else z$group[i]
      z$rank[i] <- match(z$group[i],sort(unique(g),method="radix"))
    }
  }
  if(panel=="fifth") {
    q <- read.csv("docs/risk-test-split.csv",colClasses=c(group="character"))
    y <- merge(z,q,by=c("dataset","series","group"))
    stopifnot(nrow(y)==nrow(z),all((y$rank%%2==1)==(y$set=="train")))
  }
  z
}
block_models <- c("gamma","spectral","peak","transport","stabilized","local","exponential","lognormal")
block_fold <- function(x,y,mode,fold) {
  tm <- mode%in%c("later","rolling")
  if(tm) stopifnot(max(x$year)<min(y$year)) else stopifnot(!any(x$group%in%y$group))
  if(!nrow(x) || !nrow(y) || !any(x$distance>0)) {
    warning("Unscorable: ",c(x$k,y$k)[1]," ",mode," ",fold)
    return(NULL)
  }
  t <- tm && length(unique(x$year))>1L
  g <- if(!t) x$group else NULL
  yr <- if(t) x$year else NULL
  a <- .transfer_setup(x$distance,1,g,yr,t,1)
  f <- .block_fit(a,t,t)
  peak <- .block_fit(a,t,t,"peak")
  u <- .transport_fit(a,t,t)
  stable <- .transport_fit(a,t,t,TRUE)
  score <- function(v) transport_crps(v,y$distance)
  b <- score(f)
  p <- score(peak)
  old <- fit_local_kernel(x$distance,group=g,year=yr)
  v <- transfer_score(old,y$distance,1,.transfer_shape(a$folds,TRUE))
  r <- f$annual_mean
  losses <- data.frame(gamma=b$gamma,spectral=b$transport,peak=p$transport,
    transport=score(u)$transport,stabilized=score(stable)$transport,
    local=v[,"transfer"],exponential=v[,"exponential"],lognormal=v[,"lognormal"])
  stopifnot(all(is.finite(as.matrix(losses))),max(abs(v[,"gamma"]-b$gamma))<1e-8*r,
     max(abs(b$gain-b$gamma+b$transport))<1e-8*r,min(p$lower/r)> -0.00020001,
     all(b$gain>=b$lower & b$gain<=b$upper),all(p$gain>=p$lower & p$gain<=p$upper))
  ids <- if(tm) y$year else rep(0,nrow(y))
  do.call(rbind,lapply(split(seq_len(nrow(y)),ids),function(i) data.frame(
    x[1,c("dataset","panel","series")],mode=mode,fold=fold,train=nrow(x),test=length(i),
    cutoff=if(tm) max(x$year) else NA,test_year=if(tm) y$year[i[1]] else NA,
    mean_km=r,p=a$s$p,k=a$k,groups=f$fit$groups,ne=f$fit$calibration_groups,
    forward_groups=f$fit$forward_groups,trust=f$fit$trust,lower=b$lower[1]/r,
    lower_peak=p$lower[1]/r,as.list(colMeans(losses[i,])))))
}
block_run <- function(z) {
  out <- list()
  fold <- function(tr,te,mode,i) block_fold(z[tr,],z[te,],mode,i)
  f <- 1+(z$rank-1)%%min(5L,max(z$rank))
  if(z$panel[1]=="fifth" || z$panel[1]=="field" || z$panel[1]=="gps") {
    for(i in sort(unique(f))) out[[length(out)+1L]] <- fold(f!=i,f==i,"group",i)
  }
  if(z$panel[1]%in%c("fifth","gps","field","ducks")) {
    out[[length(out)+1L]] <- fold(z$rank%%2==1,z$rank%%2==0,"fixed",1L)
    yy <- sort(unique(z$year))
    if(!anyNA(z$year) && length(yy)>1 && !z$panel[1]%in%"fifth") {
      cut <- floor(2*length(yy)/3)
      out[[length(out)+1L]] <- fold(z$year<=yy[cut],z$year>yy[cut],"later",1L)
      for(y in yy[-seq_len(cut)]) out[[length(out)+1L]] <- fold(z$year<y,z$year==y,"rolling",y)
    }
  } else {
    # Preserve the previous historical CV assignment within each series.
    v <- match(z$group,sort(unique(z$group),method="radix"))
    f <- 1+(v-1)%%min(5L,max(v))
    for(i in sort(unique(f))) out[[length(out)+1L]] <- fold(f!=i,f==i,"group",i)
  }
  do.call(rbind,out)
}
block_summary <- function(v) {
  keys <- c("panel","dataset","series","mode")
  ser <- do.call(rbind,lapply(split(v,combo(v,keys)),function(s) {
    x <- vapply(s[block_models],weighted.mean,numeric(1),w=s$test)
    u <- colMeans(s[block_models]/s$mean_km)
    data.frame(s[1,keys],n=sum(s$test),years=nrow(s),as.list(u),
       as.list(setNames(1-x["spectral"]/x,paste0("vs_",names(x)))),
       as.list(setNames(1-x/x["gamma"],paste0("gain_",names(x)))))
  }))
  src <- aggregate(ser[setdiff(names(ser),c(keys,"n","years"))],ser[setdiff(keys,"series")],mean)
  src$n <- aggregate(ser["n"],ser[setdiff(keys,"series")],sum)$n
  sumtab <- do.call(rbind,lapply(split(src,combo(src,c("panel","mode"))),function(s) {
    data.frame(s[1,c("panel","mode")],n=sum(s$n),studies=nrow(s),
      model=block_models,avg=colMeans(s[block_models]),
      rel=1-colMeans(s[block_models])/mean(s$gamma),
      wins=colSums(s$gamma-as.matrix(s[block_models])>1e-10),
      ties=colSums(abs(s$gamma-as.matrix(s[block_models]))<=1e-10),
      cv=colMeans(s[paste0("gain_",block_models)]),
      cv_wins=colSums(s[paste0("gain_",block_models)]>1e-10),
      vs=colMeans(s[paste0("vs_",block_models)]),row.names=NULL)
  }))
  list(folds=v,series=ser,studies=src,summary=sumtab)
}
block_eval <- function(panel,workers=3L) {
  d <- block_data(panel)
  print(c(n=nrow(d),studies=length(unique(d$dataset)),series=length(unique(d$k))))
  cut <- unique(d[c("dataset","series","group","rank")])
  write.csv(cut,paste0("docs/block-",panel,"-split.csv"),row.names=FALSE)
  parts <- split(d,d$k)
  if(workers>1L) {
    cl <- parallel::makePSOCKcluster(workers,port=sample(18000:38000,1L))
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl,function(dir) {
      setwd(dir)
      source("docs/block-evaluation.R",encoding="UTF-8")
      TRUE
    },getwd())
    ans <- parallel::parLapplyLB(cl,parts,block_run,chunk.size=1L)
  } else ans <- lapply(parts,block_run)
  v <- do.call(rbind,ans)
  s <- block_summary(v)
  for(n in names(s)) write.csv(s[[n]],paste0("docs/block-",panel,"-",n,".csv"),row.names=FALSE)
  print(subset(s$summary,model%in%c("spectral","peak","transport","local")),digits=4,row.names=FALSE)
  invisible(s)
}
if(sys.nframe()==0L) block_eval(commandArgs(TRUE)[1])
