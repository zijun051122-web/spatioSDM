# Probabilistic propagation on a projected grid. A "state" is the probability
# of a future detection under the same survey regime, not a latent occupancy
# estimate with a separate observation model.
.range_shapes <- c("window", "annual", "broad", "narrow")

.range_grid <- function(x) {
  if (!inherits(x,"SpatRaster") || !nzchar(terra::crs(x)) ||
      !identical(terra::is.lonlat(x), FALSE) || !is.finite(terra::linearUnits(x)) ||
      terra::linearUnits(x) <= 0)
    stop("Use a projected raster with known linear units.")
  terra::xyFromCell(x,seq_len(terra::ncell(x))) * (terra::linearUnits(x)/1000)
}

.range_count <- function(n, label) {
  if (!is.numeric(n) || length(n)!=1L || !is.finite(n) || n<1 ||
      n!=floor(n) || n>.Machine$integer.max)
    stop(label, " must be a positive integer.")
  as.integer(n)
}

.range_archive <- function(h, b, cells) {
  keys <- c("site","cell","year","detected")
  if (!is.data.frame(h) || !all(keys %in% names(h)) || !nrow(h) ||
      anyNA(h[keys]) || !is.numeric(h$year) || !is.numeric(h$cell) ||
      !is.numeric(b) || length(b)!=1L || !is.finite(b) || b!=floor(b) ||
      any(!is.finite(h$year)) || any(h$year!=floor(h$year)) ||
      any(!is.finite(h$cell)) || any(h$cell!=floor(h$cell) | h$cell<1 | h$cell>cells) ||
      !is.numeric(h$detected) || !all(h$detected %in% 0:1) || !any(h$year==b)) stop("Invalid survey history or baseline.")
  if (any(h$year>b)) stop("Survey history contains a future year.")
  h <- h[keys]
  h$site <- as.character(h$site)
  h$detected <- as.integer(h$detected)
  if (any(!nzchar(h$site)) || anyDuplicated(h[c("site","year")]) ||
      anyDuplicated(unique(h[c("site","cell")])$site))
    stop("Sites must have fixed cells and one observation per year.")
  h <- h[order(h$site,h$year,method="radix"),]
  if (!all(0:1 %in% h$detected[h$year==b & !duplicated(h[c("year","cell")])]))
    stop("Need both detections and non-detections in distinct baseline cells.")
  h
}

.range_nearest <- function(src, target) {
  if (!nrow(target)) return(numeric())
  if (!nrow(src)) return(rep(Inf,nrow(target)))
  if (nrow(src)>1L && requireNamespace("FNN",quietly=TRUE)) {
    return(as.numeric(FNN::get.knnx(src,target,k=1L,algorithm="kd_tree")$nn.dist))
  }
  d <- rep(Inf,nrow(target))
  for (i in seq_len(nrow(src)))
    d <- pmin(d,(target[,1L]-src[i,1L])^2+(target[,2L]-src[i,2L])^2)
  sqrt(d)
}

# A common random level gives a coupled (nested) set of possible sources.
# At binary sources the quadrature is exact and needs one distance query.
.range_reach <- function(q, xy, target, dt, rate, shape, levels) {
  rank <- floor(q*levels+0.5)
  rank[!is.finite(rank)] <- 0
  out <- numeric(length(target))
  k <- if (shape=="annual") dt else switch(shape,window=1,broad=.5,narrow=2)
  before <- 0
  to <- xy[target,,drop=FALSE]
  for (j in sort(unique(rank[rank>0]))) {
    d <- .range_nearest(xy[rank>=j,,drop=FALSE],to)
    out <- out + ((j-before)/levels)*stats::pgamma(d,shape=k,rate=k/(rate*dt),
                                                  lower.tail=FALSE)
    before <- j
  }
  pmin(1,out)
}

.range_history <- function(h, b, xy, rate=NULL) {
  h <- h[h$year<=b,]
  v <- h[!duplicated(h[c("year","cell")]),]
  a <- v[v$year==b,]
  if (!all(0:1 %in% a$detected)) return(NULL)
  # Pair only the same station, never a replacement station in its cell.
  key <- paste(v$year,v$site)
  next_row <- match(paste(v$year+1,v$site),key)
  ok <- !is.na(next_row)
  prev <- v$detected[ok]
  now <- v$detected[next_row[ok]]
  n0 <- sum(prev==0); n1 <- sum(prev==1)
  gain <- (sum(now[prev==0])+.5)/(n0+1)
  loss <- (sum(1-now[prev==1])+.5)/(n1+1)
  rho <- max(0,1-gain-loss)
  if (is.null(rate)) {
    dist <- unlist(lapply(sort(unique(v$year)),function(y){
      past <- v[v$year==y-1,]
      old <- past$cell[past$detected==1]
      hit <- h$cell[h$year==y & h$detected==1 &
                     h$site %in% past$site[past$detected==0]]
      if (!length(old) || !length(hit)) return(numeric())
      .range_nearest(xy[old,,drop=FALSE],xy[unique(hit),,drop=FALSE])
    }))
    rate <- mean(dist[dist>0])
    if (!is.finite(rate) || rate<=0) return(NULL)
  }
  # History for a currently surveyed cell follows the selected station only.
  # A replacement station does not inherit the previous station's visits.
  ix <- match(v$cell,a$cell)
  keep <- !is.na(ix) & a$site[ix]==v$site
  size <- nrow(xy)
  list(cell=a$cell, positive=a$cell[a$detected==1], negative=a$cell[a$detected==0],
       visits=tabulate(v$cell[keep],nbins=size),
       hits=tabulate(v$cell[keep & v$detected==1],nbins=size),
       rho=rho, prevalence=mean(a$detected), rate_km=rate, transitions=sum(ok))
}

.range_propensity <- function(state, env, centre, memory=TRUE) {
  p <- pmin(1,pmax(0,state$prevalence + env-centre))
  if (memory) (state$hits+2*p)/(state$visits+2) else p
}

.range_path <- function(state, xy, probs, steps, shape, levels, source,
                        update="soft", persistence=TRUE, threshold=.5,
                        last=NULL) {
  q <- free <- source
  ans <- vector("list",length(steps))
  for (i in seq_along(steps)) {
    use <- if (i==length(steps) && !is.null(last)) last else seq_along(q)
    dt <- steps[i]
    s <- switch(update,soft=q,binary=as.numeric(q>=threshold),fixed=source)
    reach <- .range_reach(s,xy,use,dt,state$rate_km,shape,levels)
    p <- probs[[i]][use]
    r <- if (persistence) state$rho^dt else 0
    # Established residents can be retained even without fresh immigration.
    old <- q[use]
    q <- if (persistence) old*r+(1-r)*p*(old+(1-old)*reach) else p*reach
    free <- r*free[use]+(1-r)*p
    ans[[i]] <- list(local=q,free=free,reach=reach)
  }
  ans
}
# Use matching lags first. When too few years exist use shorter, equal lags
# within training, still forecasting the second response from predictions.
.range_plan <- function(h, b, steps, folds) {
  yrs <- sort(unique(h$year[h$year<=b]))
  options <- list(steps)
  if (length(steps)>1L && max(steps)>1L)
    options <- c(options,list(rep(1,length(steps))))
  if (length(steps)>1L) options <- c(options,list(steps[1L]))
  options <- c(options,list(1))
  result <- list()
  for (dt in unique(options)) {
    for (t in rev(yrs)) {
      future <- t+cumsum(dt)
      if (t==min(yrs) || !all(future %in% yrs) || as.character(t) %in% names(result))
        next
      past <- h[h$year==t,]
      past <- past[!duplicated(past$cell),]
      following <- lapply(future,function(y) h[h$year==y & h$site %in% past$site,])
      if (min(table(factor(past$detected,levels=0:1)))<2 || any(vapply(following,nrow,integer(1))==0L)) next
      result[[as.character(t)]] <- list(origin=t,steps=dt,following=following)
      if (length(result)>=folds) return(result)
    }
  }
  result
}

.range_fold <- function(plan,h,env,xy,method,fit_args,levels,retain) {
  st <- .range_history(h,plan$origin,xy)
  if (is.null(st)) stop("No positive historical range estimate.")
  m <- do.call(fit_sdm,c(list(occ=terra::xyFromCell(env,st$positive),
               bg=terra::xyFromCell(env,st$negative),env=env,method=method),fit_args))
  if (!identical(m$method,method)) stop("Requested fold backend unavailable.")
  s <- terra::values(stats::predict(m,env),mat=FALSE)
  if (any(!is.finite(s[st$cell]))) stop("Missing environment at survey cells.")
  g <- .range_propensity(st,s,mean(s[st$cell]))
  source <- as.numeric(seq_along(s) %in% st$positive)
  nz <- length(plan$steps)
  candidate <- function(k,keep) {
    runs <- .range_path(st,xy,rep(list(g),nz),plan$steps,k,levels,source,
                        persistence=keep,last=plan$following[[nz]]$cell)
    do.call(rbind,lapply(seq_len(nz),function(i){
      v <- plan$following[[i]]
      j <- if (i==nz) seq_len(nrow(v)) else v$cell
      a <- runs[[i]]$free[j]-v$detected
      d <- runs[[i]]$local[j]-runs[[i]]$free[j]
      if (any(!is.finite(a+d))) stop("Missing prediction at held-out cells.")
      data.frame(origin=plan$origin,year=v$year[1],step=i,kernel=k,n=nrow(v),
                 rate_km=st$rate_km,free=mean(a^2),cross=mean(a*d),square=mean(d^2),
                 constrained=mean((a+d)^2),steps=nz)
    }))
  }
  out <- lapply(retain,function(keep) {
    d <- do.call(rbind,lapply(.range_shapes,candidate,keep=keep))
    if (length(retain)>1L) d$persistence <- keep
    d
  })
  do.call(rbind,out)
}

.range_rank <- function(folds) {
  if (!nrow(folds)) return(data.frame(kernel="window",weight=.5,mse=NA_real_))
  do.call(rbind,lapply(.range_shapes,function(k){
    r <- folds[folds$kernel==k,]
    a <- stats::weighted.mean(r$free,1/r$steps)
    b <- stats::weighted.mean(r$cross,1/r$steps)
    c2 <- stats::weighted.mean(r$square,1/r$steps)
    w <- if (c2>0) min(1,max(0,-b/c2)) else 0
    data.frame(kernel=k,weight=w,mse=max(0,a+2*w*b+w^2*c2))
  }))
}

#' Select a dynamic range model with forward survey validation
#' @export
fit_range_dynamics <- function(history, env, baseline_year, steps, method = "maxnet",
                               fit_args = list(), folds = 3L, levels = 8L, rate_km = NULL,
                               retention = c("on","auto","off")) {
  xy <- .range_grid(env)
  retention <- match.arg(retention)
  retain <- switch(retention, on=TRUE, auto=c(TRUE,FALSE), off=FALSE)
  h <- .range_archive(history,baseline_year,nrow(xy))
  method <- match.arg(method,c("maxnet","glm","gam","gbm","randomForest"))
  fit_args <- .batch_options(fit_args,c("occ","bg","env","absence","method"))
  levels <- .range_count(levels,"levels")
  folds <- .range_count(folds,"folds")
  if (!is.numeric(steps) || !length(steps) || any(!is.finite(steps)) ||
      any(steps<1 | steps!=floor(steps))) stop("steps must be positive whole years.")
  if (!is.null(rate_km) && !.positive_scalar(rate_km)) stop("Invalid rate_km.")
  st <- .range_history(h,baseline_year,xy,rate_km)
  if (is.null(st)) stop("No positive range estimate. Supply an annual rate_km.")
  if (any(!stats::complete.cases(terra::extract(env,terra::xyFromCell(env,unique(h$cell))))))
    stop("Missing environment at survey cells.")
  plan <- .range_plan(h,baseline_year,steps,folds)
  runs <- lapply(plan,function(p)tryCatch(
      .range_fold(p,h,env,xy,method,fit_args,levels,retain),
      error=function(e)conditionMessage(e)))
  skipped <- vapply(runs,is.character,logical(1))
  audit <- do.call(rbind,runs[!skipped])
  if (is.null(audit)) audit <- data.frame()
  scores <- if (length(retain)==1L || !nrow(audit)) {
    .range_rank(audit)
  } else do.call(rbind,lapply(retain,function(keep) {
    x <- .range_rank(audit[audit$persistence==keep,])
    data.frame(x,persistence=keep)
  }))
  j <- if (nrow(audit)) which.min(scores$mse) else 1L
  keep <- if ("persistence" %in% names(scores)) scores$persistence[j] else retain[1L]
  grid <- list(dim=dim(env)[1:2],extent=as.vector(terra::ext(env)),crs=terra::crs(env))
  structure(list(state=st,grid=grid,baseline_year=baseline_year,steps=steps,
                 levels=levels,selected=scores$kernel[j],weight=scores$weight[j],
                 persistence=keep,retention=retention,
                 scores=scores,folds=audit,skipped=unlist(runs[skipped]),
                 fallback=!nrow(audit),method=method),class="range_dynamics")
}

#' Forecast surveyed and unsurveyed cells without reading later outcomes
#' @export
range_dynamics_series <- function(suitability, time_steps, fit, source = NULL,
                                   threshold = 0.5, kernel = fit$selected,
                                   weight = fit$weight, update = c("soft","binary","fixed"),
                                   persistence = NULL, memory = TRUE) {
  if (!inherits(fit,"range_dynamics")) stop("Invalid fitted dynamics.")
  if (is.null(persistence)) persistence <- fit$persistence %||% TRUE
  xy <- .range_grid(suitability)
  update <- match.arg(update)
  if (!identical(dim(suitability)[1:2],fit$grid$dim) ||
      !isTRUE(all.equal(as.vector(terra::ext(suitability)),fit$grid$extent)) ||
      !terra::same.crs(suitability,fit$grid$crs)) stop("Training and forecast grids differ.")
  if (!is.numeric(time_steps) || length(time_steps)!=terra::nlyr(suitability) ||
      any(!is.finite(time_steps)) || time_steps[1]!=fit$baseline_year ||
      !isTRUE(all.equal(as.numeric(diff(time_steps)),as.numeric(fit$steps))))
    stop("Use the baseline year and intervals used in fitting.")
  if (!is.character(kernel) || length(kernel)!=1L || !kernel %in% .range_shapes)
    stop("Invalid range kernel.")
  if (!is.numeric(weight) || length(weight)!=1L || !is.finite(weight) ||
      weight<0 || weight>1) stop("weight must be in [0, 1].")
  .check_habitat_threshold(threshold)
  flag <- function(x) is.logical(x) && length(x)==1 && !is.na(x)
  if (!flag(memory) || !flag(persistence)) stop("Invalid persistence or memory flags.")
  st <- fit$state
  x <- terra::values(suitability,mat=TRUE)
  if (any(!is.na(x) & (!is.finite(x) | x<0 | x>1)) ||
      any(!is.finite(x[st$cell,1])) || any(colSums(is.finite(x))==0))
    stop("Invalid forecast suitability or missing baseline survey predictions.")
  base <- suitability[[1]]
  q <- as.numeric(seq_len(nrow(x)) %in% st$positive)
  if (!is.null(source)) {
    if (!inherits(source,"SpatRaster")) {
      if (inherits(source,"SpatVector") && !terra::same.crs(source,base))
        source <- terra::project(source,terra::crs(base))
      if (anyNA(terra::cellFromXY(base,source_coords(source)))) stop("Source outside the grid.")
    }
    q <- terra::values(.as_binary_raster(source,base),mat=FALSE)
  }
  q[is.na(x[,1])] <- NA_real_
  ref <- mean(x[st$cell,1])
  probs <- lapply(seq_along(fit$steps),function(i)
    .range_propensity(st,x[,i+1L],ref,memory))
  z <- .range_path(st,xy,probs,fit$steps,kernel,fit$levels,q,update,
                   persistence,threshold)
  make <- function(v) terra::setValues(terra::rast(base),as.numeric(v))
  occ <- list(make(q))
  n <- sum(q>0,na.rm=TRUE)
  stat <- list(.range_stats(occ[[1]],occ[[1]],n,time_steps[1]))
  score <- vector("list",length(z))
  for (i in seq_along(z)) {
    p <- z[[i]]
    v <- weight*p$local+(1-weight)*p$free
    score[[i]] <- make(v)
    occ[[i+1L]] <- make(v>=threshold)
    stat[[i+1L]] <- .range_stats(occ[[i]],occ[[i+1L]],n,time_steps[i+1L])
  }
  bin <- terra::rast(occ)
  inv <- terra::rast(score)
  names(bin) <- paste0("y",time_steps)
  names(inv) <- paste0("y",time_steps[-1])
  list(binary=bin,invadable=inv,stats=do.call(rbind,stat),time_steps=time_steps,
       kernel=kernel,weight=weight)
}
