source("docs/transferable-pilot.R",encoding="UTF-8")
source("R/stable_kernel.R",encoding="UTF-8")
st_models <- c("gamma","stable","local","shoulder","exponential","lognormal",
  "no_stability","no_shrink","post_cap","pooled_gamma","pooled_stable")
st_stats <- c(st_models,"observed_min","minimum","band_stable","band_shoulder","band_local")
st_data <- function(old=FALSE) {
  if(old) return(trans_dev())
  for(p in c("animal","other","field"))source(paste0("docs/transferable-",p,"/prepare.R"),encoding="UTF-8")
  a <- prepare_transferable_animal()
  a <- subset(a,!is.na(year)&dataset!="meerkat_settlement")
  v <- prepare_transferable_transition()
  z <- rbind(a,v,prepare_transferable_other(),prepare_transferable_proxy(),
             if(nzchar(Sys.getenv("ST_FIELD_CACHE")))prepare_transferable_field(Sys.getenv("ST_FIELD_CACHE")) else prepare_transferable_field())
  stopifnot(!anyNA(z),all(z$distance>=0))
  z$batch <- ifelse(z$dataset%in%c("peck_ranch_lizard","DiLeo2022","LaRoque2026","Letcher2024",
                                  "amazon_hel_parent","virginia_boards"),"supplement","direct")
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
  stopifnot(!anyNA(z$rank))
  z
}
st_eval <- function(xy,mode,fold) {
  x <- xy$x; y <- xy$y; t <- xy$timed
  g <- if(!t)x$group
  yr <- if(t)x$year
  a <- .transfer_setup(x$distance,1,g,yr,t,1)
  spec <- .stable_fit(a,t,t)
  r <- spec$annual_mean
  p <- a$s$p
  local <- fit_local_kernel(x$distance,group=g,year=yr)
  q <- transfer_score(local,y$distance,1,.transfer_shape(a$folds,TRUE))/r
  old <- .mid_fit(a,t,t)
  sc <- function(m)transport_crps(m,y$distance)
  pred <- function(m)sc(m)$transport/r
  pair <- sc(spec)
  pars <- spec$parameters
  h <- pars$basis
  d <- pars$weights-h$b
  # All knot ends and interior critical points. At infinity the gain is
  # the same as at zero, so an attainable finite alternative always exists.
  u <- c(rev(cumsum(rev(d))),0)
  i <- which(u[-1]*u[-length(u)]<0)
  v <- h$u[i]+h$b[i]*u[i]/d[i]
  zz <- c(h$q[is.finite(h$q)],qgamma(pmax(0,pmin(1,v)),a$k,rate=a$k))
  zz <- zz[is.finite(zz)]
  nadir <- min(transport_crps(spec,zz*r/p)$gain/r)
  pooled <- a
  full <- a$s
  full$r <- rep(r,nrow(x));full$z <- x$distance*p/r
  pooled$k <- .transfer_shape(list(full))
  sw <- sc(.stable_fit(pooled,t,t))
  loss <- data.frame(gamma=pair$gamma/r,stable=pair$transport/r,
    local=q[,"transfer"],shoulder=pred(old),exponential=q[,"exponential"],lognormal=q[,"lognormal"],
    no_stability=pred(.stable_fit(a,t,t,stability=0)),no_shrink=pred(.stable_fit(a,t,t,shrink=0)),
    post_cap=pred(.stable_fit(a,t,t,joint=FALSE)),pooled_gamma=sw$gamma/r,pooled_stable=sw$transport/r)
  stopifnot(identical(names(loss),st_models),all(is.finite(as.matrix(loss))),
    abs(local$annual_mean/r-1)<1e-10,abs(local$parameters$shape-pars$shape)<1e-8,
    abs(p-local$parameters$positive)<1e-10,max(abs(loss$gamma-q[,"gamma"]))<1e-8,
    max(abs(loss$gamma-loss$stable-pair$gain/r))<1e-8,
    abs(nadir+spec$fit$harm)<1e-8,nadir>=-.08000001,min(pair$gain/r)>=nadir-1e-9)
  loss$band_stable <- shoulder_mid(spec,y$distance)
  loss$band_shoulder <- shoulder_mid(old,y$distance)
  loss$band_local <- shoulder_mid(local,y$distance)
  ids <- if(mode=="fixed") rep(0,nrow(y)) else y$year
  do.call(rbind,lapply(split(seq_len(nrow(y)),ids),function(j) {
    data.frame(x[1,c("batch","dataset","series")],mode=mode,fold=fold,train=nrow(x),test=length(j),
        train_groups=length(unique(x$group)),last=if(mode!="fixed")max(x$year)else NA,
        year=ids[j[1]],shared=sum(y$group[j]%in%x$group),positive=sum(x$distance>0),
        mean_km=r,observed=mean(y$distance[j]),p=p,shape=a$k,pooled_shape=pooled$k,
        trust=spec$fit$trust,penalty=spec$fit$penalty,variation=spec$fit$variation,
        observed_min=min(pair$gain[j]/r),minimum=nadir,as.list(colMeans(loss[j,,drop=FALSE])),row.names=NULL)
  }))
}
st_one <- function(z,old=FALSE) {
  score <- omit <- list()
  modes <- if(old)c("later","both","joint","fixed")else c("later","both","reverse","joint","fixed")
  for(m in modes) {
    if(m!="fixed"&&length(unique(na.omit(z$year)))<2L)next
    k <- if(m=="joint")min(max(z$rank),5L)else 2L
    folds <- if(m=="joint")seq_len(k)else if(m=="reverse")1L else 2L
    for(f in folds) {
      xy <- trans_split(z,m,f,k)
      if(is.null(xy)){
        omit[[length(omit)+1L]] <- data.frame(z[1,c("batch","dataset","series")],mode=m,fold=f)
      }else score[[length(score)+1L]] <- st_eval(xy,m,f)
    }
  }
  list(score=do.call(rbind,score),omit=do.call(rbind,omit))
}
st_reduce <- function(d,keys) {
  # First pool predictions over folds in the same target year, then give
  # each year, series and study its declared weight.
  do.call(rbind,lapply(split(d,combo(d,keys)),function(z){
    w <- if("year"%in%keys)z$test else rep(1,nrow(z))
    data.frame(z[1,keys],n=sum(if("test"%in%names(z))z$test else z$n),
      as.list(vapply(z[st_stats],weighted.mean,numeric(1),w=w)),row.names=NULL)
  }))
}
st_summary <- function(d) {
  do.call(rbind,lapply(split(d,combo(d,c("batch","mode"))),function(z){
    mu <- colMeans(z[st_models])
    data.frame(batch=z$batch[1],mode=z$mode[1],studies=nrow(z),test=sum(z$n),model=names(mu),risk=mu,
      vs_gamma=1-mu/mu[1],stable_vs=1-mu[2]/mu,stable_wins=colSums(z[st_models]-z$stable>1e-10),
      ties=colSums(abs(z[st_models]-z$stable)<=1e-10),row.names=NULL)
  }))
}
st_main <- function(old=FALSE,workers=4L,z=st_data(old)){
  prefix <- if(old)"docs/transferable-history-"else "docs/transferable-new-"
  write <- function(x,key)write.csv(x,paste0(prefix,key,".csv"),row.names=FALSE)
  if(!old) {
    split <- aggregate(list(n=z$year),z[c("batch","dataset","series","rank","year")],length)
    write(split,"split")
    print(table(z$dataset))
  }
  cl <- parallel::makePSOCKcluster(workers,port=sample(18000:38000,1))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(path){setwd(path);source("docs/transferable-evaluation.R",encoding="UTF-8");TRUE},getwd())
  ans <- parallel::parLapplyLB(cl,split(z,z$k),st_one,old=old,chunk.size=1L)
  d <- do.call(rbind,lapply(ans,"[[","score"))
  omit <- do.call(rbind,lapply(ans,"[[","omit"))
  stopifnot(all(d$shared[d$mode!="later"]==0),all(d$last[d$mode!="fixed"]<d$year[d$mode!="fixed"]))
  keys <- c("batch","mode","dataset","series","year")
  yr <- st_reduce(d,keys)
  s <- st_reduce(yr,keys[1:4])
  ds <- st_reduce(s,keys[1:3])
  out <- st_summary(ds)
  write(d,"folds");write(yr,"years");write(s,"series");write(ds,"studies");write(out,"summary")
  if(!is.null(omit))write(omit,"omit")
  if(old){
    v <- subset(read.csv("docs/shoulder-fresh-studies.csv"),mode%in%c("fixed","later","both"))
    c <- merge(v,subset(ds,batch=="shoulder"),by=c("mode","dataset"))
    stopifnot(nrow(c)==30,max(abs(c$shoulder.x-c$shoulder.y),abs(c$gamma.x-c$gamma.y),abs(c$local.x-c$local.y))<1e-8)
  }
  print(subset(out,model=="stable"),digits=5,row.names=FALSE)
  invisible(ds)
}
if(sys.nframe()==0L)st_main("old"%in%commandArgs(TRUE))
