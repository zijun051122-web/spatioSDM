# No testing labels in training. Aggregate only after alignment and all checks.
source("docs/atlas-evaluation.R",encoding="UTF-8")
source("docs/relay-model.R",encoding="UTF-8")
ry_evaluate <- function(root,id,s) {
  folder <- ry_root(id,root)
  a <- at_load(id,folder)
  d <- readRDS(file.path(root,paste0(id,"-panel.rds")))
  obj <- at_spatio(file.path(root,id),s)
  sel <- obj$selection
  yrs <- a$years
  g <- a$panel[[s]]
  path <- file.path(folder,id,s)
  stopifnot(file.exists(file.path(path,"seconds.rds")),max(g$proxy$year)<=yrs[1])
  st <- sel$state
  stopifnot(abs(st$rate_km-a$rate[s])<1e-7)
  start <- rast(file.path(path,"matched",s,paste0(yrs[1],"_binary.grd")))
  stopifnot(setequal(which(values(start)==1),st$positive))
  for(h in c("occ","bg")){
    v <- read.csv(file.path(path,h,paste0(s,".csv")))
    target <- if(h=="occ")g$pos else g$neg
    stopifnot(nrow(v)==nrow(target),all(v[,2:3]==target),
      all(abs(as.matrix(v[,-(1:3)])-as.matrix(terra::extract(a$env$base,target)))<1e-8))
  }
  mr <- read.csv(file.path(path,"models",s,"maxentResults.csv"))
  mt <- mr$Maximum.training.sensitivity.plus.specificity.Logistic.threshold
  stopifnot(length(mt)==1,is.finite(mt))
  # Reuse the same history for the (previous) distribution-CRPS selection.
  cr <- do.call(select_dispersal_kernel,c(as.list(g$proxy),list(recent=FALSE)))
  stopifnot(abs(cr$kernel$annual_mean-st$rate_km)<1e-7)
  annual <- dispersal_kernel_spec("exponential",st$rate_km)
  window <- .select_gamma(.transfer_setup(g$proxy$distance,rep(1,nrow(g$proxy)),
              g$proxy$group,g$proxy$year,FALSE,1,fit_shape=FALSE),1,"exponential")
  tr <- at_transition(d,s,yrs[1])
  old <- function(x,k,t) dispersal_series(x,yrs,source=g$pos,kernel=k,
                         threshold=t,suitability_threshold=t)
  choose <- function(k) {
    z <- sel$scores$weight[sel$scores$kernel==k]
    if (!length(z)) .5 else z
  }
  scores <- audit <- list()
  for(sc in names(a$paths)){
    r <- obj$runs[[sc]]
    x <- r$suitability
    vv <- values(x[[1]],mat=FALSE)
    thr <- .max_tss_threshold(vv[st$positive],vv[st$negative])
    off <- function(y,what="ensembled",variant="matched",spread=TRUE){
      z <- at_read(path,variant,s,sc,y,what,spread)
      stopifnot(compareGeom(z,x,crs=FALSE))
      v <- values(z,mat=FALSE)
      stopifnot(any(is.finite(v)),min(v,na.rm=TRUE)>=0,max(v,na.rm=TRUE)<=1)
      if(what=="binary")stopifnot(all(v[is.finite(v)]%in%0:1))
      setValues(rast(z),v)
    }
    base <- rast(file.path(path,"native",s,paste0(yrs[1],"_ensembled.grd")))
    z <- rast(c(list(setValues(rast(base),values(base))),
               lapply(yrs[-1],function(y)off(y,variant="native",spread=FALSE))))
    u <- values(z[[1]],mat=FALSE)
    match_t <- .max_tss_threshold(u[st$positive],u[st$negative])
    dyn <- function(...)range_dynamics_series(x,yrs,sel,...)
    models <- list(relay=r,
       no_space=dyn(weight=0),
       hard=dyn(update="binary"),
       fixed=dyn(update="fixed"),
       no_retention=dyn(persistence=FALSE),
       no_memory=dyn(memory=FALSE),
       strict=dyn(weight=1),
       window_matched=dyn(kernel="window"),
       window_tuned=dyn(kernel="window",weight=choose("window")),
       annual_tuned=dyn(kernel="annual",weight=choose("annual")),
       previous=old(x,cr$kernel,thr),
       own_annual=old(x,annual,thr),
       own_window=old(x,window,thr),
       common_annual=old(z,annual,mt),
       common_window=old(z,window,mt),
       common_relay=range_dynamics_series(z,yrs,sel),
       aligned=old(z,annual,match_t),
       relay_native=dyn(source=x[[1]]>=thr))
    for(i in 2:length(yrs)){
      y <- yrs[i]
      h <- g$test[g$test$year==y,]
      getv <- function(l) values(l,mat=FALSE)[h$cell]
      pred <- lapply(models,function(m)cbind(p=getv(m$invadable[[i-1]]),h=getv(m$binary[[i]])))
      for(v in c("matched","native")){
        nm <- if(v=="matched")"mega" else "mega_native"
        pred[[nm]] <- cbind(p=getv(off(y,variant=v)),h=getv(off(y,"binary",v)))
      }
      add <- function(x,t=.5)cbind(p=x,h=as.numeric(x>=t))
      pred$persistence <- add(h$start)
      pred$markov <- add(tr(h$start,y-yrs[1]))
      pred$site_mean <- add((st$hits[h$cell]+2*st$prevalence)/(st$visits[h$cell]+2))
      pred$free <- add(getv(x[[i]]),thr)
      pred$mega_free <- add(getv(z[[i]]),mt)
      valid <- sapply(pred,complete.cases)
      ok <- rowSums(valid)==ncol(valid)
      stopifnot(any(ok))
      meta <- data.frame(batch=if(id%in%ry_old)"legacy"else"new",project=id,
                         species=s,scenario=sc,year=y,horizon=i-1,dt=y-yrs[1])
      key <- paste(sc,y)
      scores[[key]] <- do.call(rbind,lapply(names(pred),function(n)
         data.frame(meta,model=n,available=sum(valid[,n]),
           at_score(h$detected[ok],h$start[ok],pred[[n]][ok,1],pred[[n]][ok,2]))))
      b <- pred$mega[ok,1];p <- pred$relay[ok,1]
      delta <- (b-p)*(b+p-2*h$detected[ok])
      bad <- function(n){
        x <- pred[[n]][ok,1]
        mean((x-p)*(x+p-2*(x>p)))
      }
      audit[[key]] <- data.frame(meta,possible=nrow(h),common=sum(ok),gain=mean(delta),
           bad=bad("mega"),bad_window=bad("window_tuned"),bad_no_space=bad("no_space"),
           bad_markov=bad("markov"),bad_site=bad("site_mean"),
           delta0=mean(delta*(1-h$start[ok])),delta1=mean(delta*h$start[ok]),
           annual_diff=mean(abs(pred$common_annual[ok,1]-b)),
           binary_diff=sum(pred$common_annual[ok,2]!=pred$mega[ok,2]),
           threshold_official=mt,threshold_matched=match_t,threshold_ours=thr,
           true_stay=sum(h$start[ok]==1&h$detected[ok]==1),
           stay_mega=sum(h$start[ok]==1&h$detected[ok]==1&pred$mega[ok,2]==1),
           stay_relay=sum(h$start[ok]==1&h$detected[ok]==1&pred$relay[ok,2]==1))
    }
  }
  k <- data.frame(project=id,species=s,base=yrs[1],training=nrow(g$base),
                  detected=nrow(g$pos),proxy=nrow(g$proxy),rate=st$rate_km,
                  rho=st$rho,transitions=st$transitions,old_shape=cr$selected,
                  shape=sel$selected,weight=sel$weight,fallback=sel$fallback,
                  folds=length(unique(sel$folds$origin)),skipped=length(sel$skipped))
  folds <- if(nrow(sel$folds))data.frame(project=id,species=s,sel$folds)
  list(scores=do.call(rbind,scores),audit=do.call(rbind,audit),kernels=k,folds=folds)
}
ry_task <- function(job,root) {
  id <- job$project; s <- job$species
  dir <- file.path(root,"checks",id)
  dir.create(dir,showWarnings=FALSE,recursive=TRUE)
  target <- file.path(dir,paste0(s,".rds"))
  message("Scoring ",id," ",s)
  tryCatch({
    out <- ry_evaluate(root,id,s)
    saveRDS(out,target)
    "OK"
  },error=function(e)paste(id,s,conditionMessage(e)))
}
ry_assess <- function(root,workers=1L,ids=c(ry_new,ry_old),resume=FALSE) {
  jobs <- do.call(rbind,lapply(ids,function(id)
     data.frame(project=id,species=names(at_load(id,ry_root(id,root))$panel))))
  targets <- file.path(root,"checks",jobs$project,paste0(jobs$species,".rds"))
  todo <- if(resume)which(!file.exists(targets)) else seq_len(nrow(jobs))
  if(length(todo)){
    inputs <- lapply(todo,function(i)jobs[i,])
    if(workers>1L){
      cl <- parallel::makePSOCKcluster(workers,port=sample(31500:39990,1),
                      outfile=file.path(root,"score.log"))
      on.exit(parallel::stopCluster(cl))
      parallel::clusterCall(cl,function(wd) {
        setwd(wd); source("docs/relay-evaluation.R",encoding="UTF-8")
        pkgload::load_all(".",quiet=TRUE)
        TRUE
      },getwd())
      r <- unlist(parallel::parLapplyLB(cl,inputs,ry_task,root=root,chunk.size=1L))
    } else r <- unlist(lapply(inputs,ry_task,root=root))
    print(table(r));stopifnot(all(r=="OK"))
  }
  if(length(ids)!=length(c(ry_new,ry_old)))return(invisible(NULL))
  chunks <- lapply(targets,readRDS)
  for (part in c("scores","audit","kernels","folds")){
    x <- do.call(rbind,lapply(chunks,"[[",part))
    if(part=="audit")stopifnot(nrow(x)==4*nrow(jobs))
    if(part=="scores")stopifnot(nrow(x)==25*4*nrow(jobs))
    write.csv(x,paste0("docs/relay-",part,".csv"),row.names=FALSE,na="")
  }
}
if(sys.nframe()==0L){
  pkgload::load_all(".",quiet=TRUE)
  args <- commandArgs(TRUE)
  ry_assess(args[1],if(length(args)>1L)as.integer(args[2])else 1L)
}
