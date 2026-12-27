# Report scores only after the official maps and forecasts are complete.
source("docs/front-input.R",encoding="UTF-8")
source("docs/front-extra.R",encoding="UTF-8")
fr_fresh <- c(fr_ids,front_extra_plan$project)
fr_all <- c(fr_fresh,fr_old)

fr_metrics <- function(y,start,p,action,far,east,n_planned) {
  loss <- (y-p)^2
  gain <- start==0 & y==1
  elig <- if(east)rep(TRUE,length(y)) else start==0
  measure <- function(flag) {
    flag[!elig] <- 0
    c(alarm=sum(flag),tp=sum(flag[gain]),fp=sum(flag[y==0]),
      gain_recall=mean(flag[gain]),gain_precision=sum(flag[gain])/sum(flag),
      all_tp=sum(flag*y),all_recall=mean(flag[y==1 & elig]))
  }
  rank_budget <- function(f) survey_alerts(p,ceiling(f*sum(elig)),elig)
  rules <- list(native=action,half=as.numeric(p>=.5),cost=as.numeric(p>=.2),
                top20=rank_budget(.2),top75=rank_budget(.75))
  alerts <- unlist(lapply(rules,measure))
  npos <- sum(y)
  auc <- (sum(rank(p)[y==1])-npos*(npos+1)/2)/(npos*(length(y)-npos))
  data.frame(planned=n_planned,n=length(y),eligible=sum(elig),n0=sum(1-start),
    n1=sum(start),positive=sum(y),gains=sum(gain),losses=sum(start*(1-y)),
    mse=mean(loss),mse0=mean(loss[start==0]),mse1=mean(loss[start==1]),
    far_n=sum(far),far_mse=mean(loss[far]),auc=auc,error=mean(action!=y),
    mean_score=mean(p),as.list(alerts))
}

fr_score <- function(root,id,s) {
  a <- at_load(id,root)
  path <- file.path(root,id,s)
  stopifnot(file.exists(file.path(path,"seconds.rds")))
  years <- a$years
  g <- a$panel[[s]]
  env <- a$env$base
  idx <- unique(g$test$cell)
  train <- g$history
  base <- train[train$year==years[1],]
  west <- g$base
  stopifnot(max(train$year)<=years[1],
            !any(train$cell%in%g$test$cell[g$test$east]),
            !any(train$site%in%g$test$site[g$test$east]),
            all(xyFromCell(env,train$cell)[,1]<a$cut),
            all(xyFromCell(env,g$test$cell[g$test$east])[,1]>=a$cut),
            all(west$x<a$cut))
  for(n in c("occ","bg")) {
    samples <- read.csv(file.path(path,n,paste0(s,".csv")))
    xy <- if(n=="occ")g$pos else g$neg
    stopifnot(nrow(samples)==nrow(xy),all(samples[,2:3]==xy),
              max(abs(as.matrix(samples[,-(1:3)])-as.matrix(terra::extract(env,xy))))<1e-7)
  }
  read <- function(y,what="ensembled",mode="matched",spread=TRUE) {
    z <- if(y==years[1])rast(file.path(path,mode,s,paste0(y,"_",what,".grd"))) else
        at_read(path,mode,s,"static",y,what,spread)
    stopifnot(compareGeom(z,env,crs=FALSE))
    v <- values(z,mat=FALSE)
    stopifnot(any(is.finite(v)),min(v,na.rm=TRUE)>=0,max(v,na.rm=TRUE)<=1)
    setValues(rast(env[[1]]),v)
  }
  src <- read(years[1],"binary")
  stopifnot(setequal(which(values(src,mat=FALSE)==1),west$cell[west$detected==1]))
  H <- rast(lapply(years,read,mode="native",spread=FALSE))
  B <- rast(lapply(years[-1],read))
  b <- values(B)[idx,,drop=FALSE]
  native <- values(rast(lapply(years[-1],read,mode="native")))[idx,,drop=FALSE]
  labels <- list(mega=values(rast(lapply(years[-1],read,what="binary")))[idx,,drop=FALSE],
          mega_native=values(rast(lapply(years[-1],read,what="binary",mode="native")))[idx,,drop=FALSE])
  rate <- unname(a$rate[s])
  pred <- function(k,history=base,protected=FALSE) survey_diffusion(H,years,history,
      rate,kernel=k,cells=idx,environment=env,reference=if(protected)B else NULL,
      method="maxnet",fit_args=list(classes="lq",regmult=1))
  models <- list(mega=b,mega_native=native,unrestricted=values(H)[idx,-1,drop=FALSE],
                 protected=pred("dual",protected=TRUE)$scores)
  for(k in .survey_shapes) models[[k]] <- pred(k)$scores
  stopifnot(max(abs(models$protected-.survey_limit(models$dual,b,.04)),na.rm=TRUE)<1e-10)
  for(k in c("habitat","window","nearest")) {
    models[[paste0("bounded_",k)]] <- .survey_limit(models[[k]],b,.04)
  }
  # Exact same history for the calibrated spatial comparison.
  choice <- pred("auto",train)
  models$auto <- choice$scores
  for(k in c("window","dual","habitat"))models[[paste0("past_",k)]] <- pred(k,train)$scores
  # Previous relay model and historical control using the official reach ratio.
  sel <- fit_range_dynamics(train,env,years[1],diff(years),rate_km=rate,
            method="maxnet",fit_args=list(classes="lq",regmult=1))
  st <- sel$state
  stopifnot(setequal(st$cell,west$cell),setequal(st$positive,west$cell[west$detected==1]))
  prev <- range_dynamics_series(H,years,sel)
  models$relay <- values(prev$invadable)[idx,,drop=FALSE]
  q <- free <- as.numeric(idx%in%st$positive)
  ctrl <- matrix(NA_real_,length(idx),2L)
  v <- values(H)
  for(t in 1:2) {
    r <- st$rho^diff(years)[t]
    p <- .range_propensity(st,v[,t+1],mean(v[st$cell,1]))[idx]
    h <- v[idx,t+1]
    reach <- ifelse(h>0,pmin(1,b[,t]/h),1)
    q <- r*q+(1-r)*p*(q+(1-q)*reach)
    free <- r*free+(1-r)*p
    ctrl[,t] <- free+sel$weight*(q-free)
  }
  models$mega_history <- ctrl
  # Official reach substituted for the graph, same site history and prior.
  # This isolates the gate from the habitat prior and resident counts.
  projected <- values(H)[idx,-1,drop=FALSE]
  gate <- ifelse(projected>0,pmin(1,b/projected),1)
  models$matched_gate <- models$habitat*gate
  # Forecasts above never read a withheld detection or eastern baseline label.
  xy <- .range_grid(H)
  near <- .range_nearest(xy[st$cell,,drop=FALSE],xy[idx,,drop=FALSE])
  dist <- .range_nearest(xy[st$positive,,drop=FALSE],xy[idx,,drop=FALSE])
  scores <- audit <- list()
  for(t in 1:2)for(east in c(TRUE,FALSE)) {
    test <- g$test[g$test$year==years[t+1] & g$test$east==east,]
    where <- match(test$cell,idx)
    future <- lapply(models,function(m)m[where,t])
    ok <- complete.cases(as.data.frame(future))
    stopifnot(length(where)>0L,all(ok),all(unlist(future)>=0),all(unlist(future)<=1))
    y <- test$detected
    z <- test$start
    far <- near[where]>=stats::median(near[where])
    key <- data.frame(cohort=a$cohort,project=id,species=s,area=if(east)"east"else"west",
                      horizon=t,year=years[t+1],dt=years[t+1]-years[1])
    lab <- paste(t,east)
    scores[[lab]] <- do.call(rbind,lapply(names(models),function(nm){
      action <- if(nm%in%names(labels))labels[[nm]][where,t] else as.numeric(future[[nm]]>=.5)
      stopifnot(!anyNA(action),all(action%in%0:1))
      data.frame(key,model=nm,fr_metrics(y,z,future[[nm]],action,far,east,nrow(test)))
    }))
    p <- future$protected
    o <- future$mega
    bad <- function(x,w=o)mean((w-x)*(w+x-2*(w>x)))
    penalty <- pmax(p^2-o^2,(1-p)^2-(1-o)^2)
    stopifnot(max(penalty)<=.04+1e-12)
    audit[[lab]] <- data.frame(key,n=nrow(test),gain=mean((o-y)^2-(p-y)^2),worst=bad(p),
         max_penalty=max(penalty),bad_dual=bad(future$dual),
         bad_window=bad(future$dual,future$window),
         bad_auto=bad(future$auto,future$past_window),
         bad_hist=bad(future$past_dual,future$mega_history),
         bad_simple=bad(p,future$bounded_habitat),
         clipped=mean(abs(p-future$dual)>1e-10),
         min_km=min(near[where]),median_km=median(near[where]),
         source_km=median(dist[where]),official_zero=sum(o<1e-6),
         delta00=mean(((o-y)^2-(p-y)^2)*(z==0&y==0)),
         delta01=mean(((o-y)^2-(p-y)^2)*(z==0&y==1)),
         delta10=mean(((o-y)^2-(p-y)^2)*(z==1&y==0)),
         delta11=mean(((o-y)^2-(p-y)^2)*(z==1&y==1)))
  }
  meta <- data.frame(cohort=a$cohort,project=id,species=s,base=years[1],training=nrow(west),
      positives=nrow(g$pos),proxy=nrow(g$proxy),rate=rate,threshold_x=a$cut,
      old=sel$selected,old_weight=sel$weight,old_fallback=sel$fallback,
      kernel=choice$kernel,weight=choice$weight,fallback=choice$fallback,
      origins=length(unique(choice$validation$origin)),skipped=length(choice$skipped))
  folds <- if(nrow(choice$validation))data.frame(project=id,species=s,choice$validation)
  list(scores=do.call(rbind,scores),audit=do.call(rbind,audit),models=meta,folds=folds)
}
fr_jobs <- function(root,ids=fr_all) {
  do.call(rbind,lapply(ids,function(id)data.frame(project=id,species=names(readRDS(
      file.path(root,paste0(id,".rds")))$panel))))
}
fr_task <- function(root,id,s) {
  dir <- file.path(root,"score",id)
  dir.create(dir,recursive=TRUE,showWarnings=FALSE)
  out <- file.path(dir,paste0(s,".rds"))
  if(file.exists(out))return("saved")
  if(!file.exists(file.path(root,id,s,"seconds.rds")))return("pending")
  message(id," ",s)
  tryCatch({
    res <- fr_score(root,id,s)
    saveRDS(res,out)
    "saved"
  },error=function(e)paste("error",id,s,conditionMessage(e)))
}
# Recompute ancillary summaries when assembling the cached predictions.
fr_diagnostics <- function(item,a,s) {
  # Longitude is out of range by design. Only compare environmental variables.
  env <- a$env$base
  mat <- values(env)[,!names(env)%in%c("easting","northing"),drop=FALSE]
  g <- a$panel[[s]]
  ref <- mat[g$base$cell,,drop=FALSE]
  if(ncol(mat)>0){
    outside <- rowSums(sweep(mat,2,apply(ref,2,min),"<") |
                       sweep(mat,2,apply(ref,2,max),">"))>0
  }else outside <- rep(NA,nrow(mat))
  z <- item$audit
  z$novel <- NULL
  z$novel <- vapply(seq_len(nrow(z)),function(i){
    target <- g$test$year==z$year[i] & g$test$east==(z$area[i]=="east")
    sum(outside[g$test$cell[target]])
  },numeric(1))
  item$audit <- z
  d <- item$scores
  d$far_n[d$area=="west"] <- 0
  d$far_mse[d$area=="west"] <- NA_real_
  for(rule in c("native","half","cost","top20","top75")){
    col <- function(x)paste0(rule,".",x)
    # fp counts alerts where no detection followed. Extra calls for a
    # gain-only objective also include persistent detections in the east.
    d[[col("not_gain")]] <- d[[col("alarm")]]-d[[col("tp")]]
  }
  item$scores <- d
  item
}
fr_eval <- function(root,ids=fr_all) {
  jobs <- fr_jobs(root,ids)
  result <- mapply(function(id,s)fr_task(root,id,s),jobs$project,jobs$species)
  print(table(result))
  if(any(result!="saved") || !identical(ids,fr_all))return(invisible(result))
  xx <- list()
  for (id in ids) {
    a <- at_load(id,root)
    for(s in names(a$panel)){
      x <- readRDS(file.path(root,"score",id,paste0(s,".rds")))
      xx[[length(xx)+1L]] <- fr_diagnostics(x,a,s)
    }
  }
  for(v in c("scores","audit","models","folds")){
    d <- do.call(rbind,lapply(xx,"[[",v))
    write.csv(d,paste0("docs/front-",v,".csv"),row.names=FALSE,na="")
  }
  invisible(result)
}
if(sys.nframe()==0L) {
  pkgload::load_all(".",quiet=TRUE)
  result <- fr_eval(commandArgs(TRUE)[1])
  stopifnot(all(result=="saved"))
}
