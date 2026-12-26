# Scores preserved by project/species/horizon. No held-out response is used in fitting.
source("docs/atlas-model.R",encoding="UTF-8")
at_transition <- function(d,s,b) {
  x <- d[d$year<=b&gsub(" ","",d$species)==s,c("year","site","detected")]
  from <- x;from$year <- from$year+1
  y <- merge(from,x,by=c("year","site"))
  stopifnot(max(y$year)<=b)
  p01 <- mean(y$detected.y[y$detected.x==0])
  p10 <- mean(1-y$detected.y[y$detected.x==1])
  stopifnot(is.finite(p10+p01),p10+p01>0)
  function(start,dt){
    mu <- p01/(p01+p10)
    mu+(start-mu)*(1-p01-p10)^dt
  }
}
at_score <- function(y,start,p,h) {
  stopifnot(all(p>=0&p<=1),all(h%in%0:1),all(y%in%0:1),length(p)==length(y),
            length(h)==length(y))
  a <- sum(y==1); b <- sum(y==0)
  loss <- (p-y)^2
  auc <- (sum(rank(p)[y==1])-a*(a+1)/2)/(a*b)
  gain <- start==0&y==1
  gone <- start==1&y==0
  data.frame(n=length(y),n0=sum(start==0),n1=sum(start==1),
             gains=sum(gain),losses=sum(gone),mse=mean(loss),
             mse0=mean(loss[start==0]),mse1=mean(loss[start==1]),
             error=mean(h!=y),auc=auc,tss=mean(h[y==1])-mean(h[y==0]),
             gain_recall=mean(h[gain]),loss_recall=mean(1-h[gone]),
             tp=sum(h*y),tn=sum((1-h)*(1-y)),fp=sum(h*(1-y)),fn=sum((1-h)*y),
             mean_score=mean(p),detected=mean(y))
}
at_species <- function(a,s,root,d) {
  id <- a$project
  folder <- file.path(root,id); path <- file.path(folder,s)
  obj <- at_spatio(folder,s)
  g <- a$panel[[s]]; yrs <- a$years
  stopifnot(file.exists(file.path(path,"seconds.rds")),all(g$proxy$year<=yrs[1]))
  tr <- at_transition(d,s,yrs[1])
  mr <- read.csv(file.path(path,"models",s,"maxentResults.csv"))
  mt <- mr$Maximum.training.sensitivity.plus.specificity.Logistic.threshold
  stopifnot(length(mt)==1, is.finite(mt))
  annual <- dispersal_kernel_spec("exponential",a$rate[s])
  window <- .select_gamma(.transfer_setup(g$proxy$distance,rep(1,nrow(g$proxy)),
                g$proxy$group,g$proxy$year,FALSE,1,fit_shape=FALSE),1,"exponential")
  stopifnot(abs(window$annual_mean-annual$annual_mean)<1e-9)
  # Post-design diagnostic. The scale in the standalone Project raster is
  # checked against the training predictions rather than inferred from flags.
  train <- read.csv(file.path(path,"models",s,paste0(s,"_samplePredictions.csv")))
  l <- train$Logistic.prediction
  base <- rast(file.path(path,"native",s,paste0(yrs[1],"_ensembled.grd")))
  vv <- values(base,mat=FALSE)
  projected <- vv[cellFromXY(base,as.matrix(train[,c("X","Y")]))]
  em <- mean(abs(projected-l))
  ec <- mean(abs(projected+expm1(-l/(1-l))))
  matched <- .max_tss_threshold(vv[cellFromXY(base,g$pos)],vv[cellFromXY(base,g$neg)])
  stopifnot(length(l)==nrow(g$pos),is.finite(ec),is.finite(em),is.finite(matched))
  predict <- function(x,k,t,src=g$pos) dispersal_series(x,yrs,source=src,threshold=t,
                        kernel=k,suitability_threshold=t)
  scores <- list();audit <- list()
  for(sc in names(a$paths)){
    ours <- obj$runs[[sc]]
    mega <- function(y,what="ensembled",variant="matched",spread=TRUE)
      at_read(path,variant,s,sc,y,what,spread)
    z <- rast(c(list(base),
                lapply(yrs[-1],function(y)mega(y,variant="native",spread=FALSE))))
    stopifnot(compareGeom(z,ours$suitability,crs=FALSE))
    z <- setValues(rast(z),values(z))
    by <- list(ours=ours,
      ours_native=predict(ours$suitability,obj$kernel,obj$threshold,NULL),
      ours_annual=predict(ours$suitability,annual,obj$threshold),
      common_selector=predict(z,obj$kernel,mt),
      common_annual=predict(z,annual,mt),
      common_window=predict(z,window,mt),
      aligned_annual=predict(z,annual,matched),
      aligned_selector=predict(z,obj$kernel,matched),
      fixed05_ours=predict(ours$suitability,obj$kernel,0.5),
      fixed05_mega=predict(z,annual,0.5))
    for(i in 2:length(yrs)){
      y <- yrs[i]
      w <- g$test[g$test$year==y,]
      getv <- function(r) {
        stopifnot(compareGeom(r,a$env$base,crs=FALSE))
        values(r,mat=FALSE)[w$cell]
      }
      pred <- lapply(by,function(x)cbind(p=getv(x$invadable[[i-1]]),h=getv(x$binary[[i]])))
      for(v in c("matched","native")){
        nm <- if(v=="matched")"mega" else "mega_native"
        pred[[nm]] <- cbind(p=getv(mega(y,variant=v)),h=getv(mega(y,"binary",v)))
      }
      pp <- getv(ours$suitability[[i]])
      pred$ours_free <- cbind(p=pp,h=as.integer(pp>=obj$threshold))
      pred$mega_free <- cbind(p=getv(z[[i]]),h=getv(mega(y,"binary","native",FALSE)))
      pred$persistence <- cbind(p=w$start,h=w$start)
      m <- tr(w$start,y-yrs[1])
      pred$markov <- cbind(p=m,h=as.integer(m>=.5))
      valid <- sapply(pred,complete.cases)
      ok <- rowSums(valid)==ncol(valid)
      stopifnot(any(ok))
      meta <- data.frame(project=id,species=s,scenario=sc,year=y,horizon=i-1,dt=y-yrs[1])
      key <- paste(sc,y)
      scores[[key]] <- do.call(rbind,lapply(names(pred),function(n)
        data.frame(meta,model=n,available=sum(valid[,n]),
          at_score(w$detected[ok],w$start[ok],pred[[n]][ok,1],pred[[n]][ok,2]))))
      p <- pred$ours[ok,1]; b <- pred$mega[ok,1]
      gap <- (b-p)*(b+p-2*w$detected[ok])
      adverse <- (b-p)*(b+p-2*as.numeric(b>p))
      worst <- function(ref,new){
        u <- pred[[ref]][ok,1]; v <- pred[[new]][ok,1]
        mean((u-v)*(u+v-2*as.numeric(u>v)))
      }
      audit[[key]] <- data.frame(meta,possible=nrow(w),common=sum(ok),
         start0=sum(w$start[ok]==0),start1=sum(w$start[ok]==1),
         gain=mean(gap),bad=mean(adverse),
         bad_kernel=worst("common_annual","common_selector"),
         bad_aligned=worst("aligned_annual","ours"),
         bad_fixed=worst("fixed05_mega","fixed05_ours"),
         bad_window=worst("common_annual","common_window"),
         previous_official=sum(getv(mega(yrs[2],"binary"))[ok]),
         previous_ours=sum(getv(ours$binary[[2]])[ok]),
         official_first_source=sum(values(mega(yrs[2],"binary")),na.rm=TRUE),
         ours_first_source=sum(values(ours$binary[[2]]),na.rm=TRUE),
         delta0=mean(gap*(1-w$start[ok])),delta1=mean(gap*w$start[ok]),
         mean_abs_annual=mean(abs(b-pred$common_annual[ok,1])),
         binary_diff=sum(pred$mega[ok,2]!=pred$common_annual[ok,2]),
         gate_diff=sum(pred$mega_free[ok,2]!=(pred$mega_free[ok,1]>=mt)),
         changed_kernel=sum(pred$common_selector[ok,2]!=pred$common_annual[ok,2]),
         habitat_shift=mean(abs(pred$mega_free[ok,1]-pred$ours_free[ok,1])))
    }
  }
  list(scores=do.call(rbind,scores),audit=do.call(rbind,audit),
    kernels=data.frame(project=id,species=s,training=nrow(g$base),positive=nrow(g$pos),
       n_proxy=nrow(g$proxy),last=max(g$proxy$year),rate_km=unname(a$rate[s]),
       mae_logistic=em,mae_cloglog=ec,aligned_threshold=matched,
       mega_threshold=mt,ours_threshold=obj$threshold,projections=obj$projections,
       obj$selection$scores))
}
at_assess <- function(root,inputs=at_inputs(),projects=names(inputs),workers=1L) {
  chunks <- list()
  if(workers>1L){
    cl <- parallel::makePSOCKcluster(workers,port=sample(31500:40000,1))
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl,function(wd){
      setwd(wd)
      source("docs/atlas-evaluation.R",encoding="UTF-8")
      pkgload::load_all(".",quiet=TRUE)
      TRUE
    },getwd())
  }
  for(id in projects){
    a <- at_load(id,root)
    message("Scoring ",id)
    if(workers>1L){
      chunks <- c(chunks,parallel::parLapplyLB(cl,names(a$panel),at_worker,
                                              id=id,root=root,d=inputs[[id]]$d))
    } else {
      for(s in names(a$panel))chunks[[s]] <- at_species(a,s,root,inputs[[id]]$d)
    }
  }
  at_summarise(chunks,projects)
}
at_worker <- function(s,id,root,d)at_species(at_load(id,root),s,root,d)
at_summarise <- function(chunks,projects) {
  join <- function(z)do.call(rbind,lapply(chunks,"[[",z))
  scores <- join("scores"); audit <- join("audit"); kernels <- join("kernels")
  cols <- c("mse","mse0","mse1","error","auc","tss","gain_recall","loss_recall","mean_score","detected")
  group <- function(x,keys)aggregate(x[cols],x[keys],mean,na.rm=TRUE)
  sp <- group(scores,c("scenario","project","species","model"))
  project <- group(sp,c("scenario","project","model"))
  overall <- group(project,c("scenario","model"))
  print(subset(overall,scenario=="static",select=c(model,mse,error,auc,tss)))
  print(table(audit$common==audit$possible))
  if(length(projects)!=3)return(invisible(scores))
  stopifnot(nrow(scores)==768L,nrow(audit)==48L,all(audit$common>0),
            length(unique(scores$species))==12L)
  data <- list(scores=scores,audit=audit,kernels=kernels,project=project,overall=overall)
  for(n in names(data))write.csv(data[[n]],paste0("docs/atlas-",n,".csv"),row.names=FALSE)
  invisible(data)
}
if(sys.nframe()==0L){
  pkgload::load_all(".",quiet=TRUE)
  arg <- commandArgs(TRUE)
  at_assess(arg[1],projects=if(length(arg)>1L)arg[-1]else c("france","HubbardBrook","NAAMP_MN"),
            workers=as.integer(Sys.getenv("ATLAS_WORKERS","1")))
}
