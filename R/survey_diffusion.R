# A graph of visited cells propagates both detections and surveyed non-detections.
# Other cells query that graph but never become additional sampling stations.
.survey_shapes <- c("window", "dual", "annual", "flat", "habitat", "nearest")

# Project onto the predictions with at most B excess squared error for BOTH labels.
.survey_limit <- function(x, b, B) {
  pmin(sqrt(b*b + B), pmax(1 - sqrt((1-b)^2 + B), x))
}

.survey_tail <- function(x, kernel, dt) {
  if (kernel == "window" || kernel == "nearest") return(exp(-x))
  if (kernel == "annual")
    return(stats::pgamma(x, shape = dt, rate = dt, lower.tail = FALSE))
  0.5 * (exp(-2*x) + 1 / (1 + (pi*x/3)^2))
}

# Compute over blocks of targets. Coefficients are normalized over every
# sampled site, with a single pseudo-observation at the environmental prior.
.survey_step <- function(st, xy, H, ref, q, target, dt, kernel, block_size) {
  mu <- pmin(1, pmax(0, st$prevalence + (H[target] - ref)/2))
  v <- mu
  src <- st$cell[is.finite(q) & is.finite(H[st$cell])]
  q <- q[is.finite(q) & is.finite(H[st$cell])]
  if (kernel != "habitat" && length(src)) {
    active <- which(is.finite(mu))
    # Bound work space also for very large source sets.
    size <- max(1L, min(block_size, floor(1e6/length(src))))
    for (start in seq_len(ceiling(length(active)/size))) {
      k <- active[seq.int((start-1)*size + 1L, min(start*size, length(active)))]
      i <- target[k]
      dist <- sqrt(outer(xy[i,1L], xy[src,1L], "-")^2 +
                   outer(xy[i,2L], xy[src,2L], "-")^2)
      # Baseline station information enters locally once, never as a neighbour.
      dist[dist == 0] <- Inf
      if (kernel %in% c("dual", "window", "annual"))
        dist <- dist * (1 + 2 * abs(outer(H[i], H[src], "-")))
      if (kernel == "nearest") {
        # Resolve exact ties by the fixed order of training stations.
        pick <- max.col(-dist, ties.method = "first")
        ind <- cbind(seq_along(i), pick)
        val <- dist[ind]
        dist[] <- Inf
        dist[ind] <- val
      }
      w <- .survey_tail(dist/(dt*st$rate_km), kernel, dt)
      u <- (mu[k] + as.numeric(w %*% q))/(1 + rowSums(w))
      v[k] <- (mu[k]+u)/2
    }
  }
  (st$hits[target]+2*v)/(st$visits[target]+2)
}

.survey_path <- function(st, xy, H, steps, kernel, target, block_size) {
  q <- as.numeric(st$cell %in% st$positive)
  ref <- mean(H[st$cell,1L])
  out <- matrix(NA_real_,length(target),length(steps))
  for (i in seq_along(steps)) {
    cells <- if (i < length(steps)) unique(c(target,st$cell)) else target
    y <- .survey_step(st,xy,H[,i+1L],ref,q,cells,steps[i],kernel,block_size)
    out[,i] <- y[match(target,cells)]
    if (i < length(steps)) q <- y[match(st$cell,cells)]
  }
  out
}

# One forward origin, including an interior geographic holdout. No outer
# suitability or rate is used to tune. Both zones are scored from the same fit.
.survey_fold <- function(plan, h, env, xy, method, args, block_size) {
  origin <- plan$origin
  b <- h[h$year == origin,]
  b <- b[!duplicated(b$cell),]
  cut <- unname(stats::quantile(xy[b$cell,1L], .75, type = 1))
  west <- h[xy[h$cell,1L] < cut & h$year <= origin,]
  st <- .range_history(west,origin,xy)
  if (is.null(st) || min(length(st$positive),length(st$negative)) < 2L)
    stop("Insufficient inner training cells or transitions.")
  m <- do.call(fit_sdm,c(list(occ=terra::xyFromCell(env,st$positive),
       bg=terra::xyFromCell(env,st$negative),env=env,method=method),args))
  if (!identical(m$method,method)) stop("Fold backend unavailable.")
  needed <- unique(c(st$cell,unlist(lapply(plan$following,function(z)z$cell))))
  v <- .predict_values(m,terra::extract(env,terra::xyFromCell(env,needed)))
  if (!all(is.finite(v))) stop("Missing inner predictions.")
  H <- matrix(NA_real_,nrow(xy),1L+length(plan$steps))
  H[needed,] <- v
  preds <- lapply(.survey_shapes,function(k)
    .survey_path(st,xy,H,plan$steps,k,needed,block_size))
  rows <- lapply(seq_along(plan$steps),function(t) {
    y <- plan$following[[t]]
    i <- match(y$cell,needed)
    pair <- vapply(preds,function(p)p[i,t],numeric(length(i)))
    pair <- matrix(pair,nrow=length(i))
    zone <- xy[y$cell,1L] >= cut
    if (!any(zone) || all(zone)) stop("Missing inner test zone.")
    do.call(rbind,lapply(c(TRUE,FALSE),function(east) {
      sel <- zone == east
      err <- pair[sel,1L]-y$detected[sel]
      delta <- pair[sel,,drop=FALSE] - pair[sel,1L]
      data.frame(origin=origin,year=y$year[1],step=t,steps=length(plan$steps),
                 east=east,n=sum(sel),rate=st$rate_km,cut=cut,kernel=.survey_shapes,
                 window=mean(err^2),cross=colMeans(delta*err),square=colMeans(delta^2))
    }))
  })
  do.call(rbind,rows)
}

.survey_select <- function(h, year, steps, env, xy, method, args, folds, block_size) {
  plan <- .range_plan(h,year,steps,folds)
  tests <- lapply(plan,function(p)tryCatch(
    .survey_fold(p,h,env,xy,method,args,block_size),error=function(e)conditionMessage(e)))
  failed <- vapply(tests,is.character,logical(1))
  data <- do.call(rbind,tests[!failed])
  skipped <- unlist(tests[failed])
  if (is.null(data)) return(list(kernel="window",weight=0,validation=data.frame(),
                                  candidates=data.frame(),skipped=skipped,fallback=TRUE))
  candidates <- do.call(rbind,lapply(.survey_shapes,function(k) {
    z <- data[data$kernel==k,]
    avg <- function(x)stats::weighted.mean(x,1/z$steps)
    b <- avg(z$cross)
    d <- avg(z$square)
    w <- if (d>0) max(0,min(1,-b/d)) else 0
    data.frame(kernel=k,weight=w,mse=avg(z$window)+2*w*b+w^2*d)
  }))
  best <- which.min(candidates$mse)
  list(kernel=candidates$kernel[best],weight=candidates$weight[best],
       validation=data,candidates=candidates,skipped=skipped,fallback=FALSE)
}

#' Project a survey network into unvisited cells and future years
#' @export
survey_diffusion <- function(suitability, time_steps, history, rate_km,
                             kernel = c("dual","window","annual","flat","habitat","nearest","auto"),
                             reference = NULL, max_regret = 0.04, threshold = 0.5,
                             cells = NULL, block_size = 2048L, environment = NULL,
                             method = "maxnet", fit_args = list(), folds = 3L) {
  xy <- .range_grid(suitability)
  kernel <- match.arg(kernel)
  if (!is.numeric(time_steps) || length(time_steps) < 2L ||
      length(time_steps)!=terra::nlyr(suitability) || any(!is.finite(time_steps)) ||
      any(time_steps!=floor(time_steps)) || any(diff(time_steps)<=0))
    stop("Provide increasing whole years, including the baseline and future layers.")
  if (!.positive_scalar(rate_km)) stop("Supply a positive annual rate_km.")
  block_size <- .range_count(block_size,"block_size")
  .check_habitat_threshold(threshold)
  if (!is.numeric(max_regret) || length(max_regret)!=1L || !is.finite(max_regret) ||
      max_regret<0 || max_regret>1) stop("max_regret must be in [0, 1].")
  all_cells <- seq_len(nrow(xy))
  target <- if (is.null(cells)) all_cells else cells
  if (!is.numeric(target) || !length(target) || any(!is.finite(target)) ||
      any(target<1 | target>nrow(xy) | target!=floor(target)) || anyDuplicated(target))
    stop("Supply distinct valid target cells.")
  year <- time_steps[1L]
  steps <- diff(time_steps)
  h <- .range_archive(history,year,nrow(xy))
  st <- .range_history(h,year,xy,rate_km)
  H <- terra::values(suitability,mat=TRUE)
  if (any(!is.na(H) & (!is.finite(H) | H<0 | H>1)) ||
      any(!is.finite(H[st$cell,1L])) || any(colSums(is.finite(H))==0))
    stop("Invalid suitability values or missing baseline survey predictions.")
  same <- function(x) inherits(x,"SpatRaster") &&
    terra::compareGeom(x,suitability,lyrs=FALSE,stopOnError=FALSE)
  if (!is.null(reference) && (!same(reference) || terra::nlyr(reference)!=length(steps)))
    stop("reference must have the same grid and one layer per future year.")
  choice <- list(kernel=kernel,weight=1,validation=data.frame(),candidates=data.frame(),
                 skipped=NULL,fallback=FALSE)
  if (kernel=="auto") {
    if (!same(environment)) stop("Auto selection needs training environment on the same grid.")
    method <- match.arg(method,c("maxnet","glm","gam","gbm","randomForest"))
    args <- .batch_options(fit_args,c("occ","bg","env","absence","method"))
    choice <- .survey_select(h,year,steps,environment,xy,method,args,
                             .range_count(folds,"folds"),block_size)
  }
  predict_one <- function(k) .survey_path(st,xy,H,steps,k,target,block_size)
  p <- predict_one(choice$kernel)
  if (choice$kernel!="window" && choice$weight<1)
    p <- choice$weight*p+(1-choice$weight)*predict_one("window")
  if (!is.null(reference)) {
    b <- terra::values(reference,mat=TRUE)[target,,drop=FALSE]
    if (any(is.finite(p) & !is.finite(b)) || any(b<0 | b>1,na.rm=TRUE))
      stop("Invalid or missing reference scores.")
    p <- if (max_regret==0) b + 0*p else .survey_limit(p,b,max_regret)
  }
  colnames(p) <- paste0("y",time_steps[-1L])
  if (!is.null(cells)) return(c(choice,list(cells=target,scores=p,time_steps=time_steps)))
  b <- as.numeric(all_cells %in% st$positive)
  b[is.na(H[,1L])] <- NA_real_
  binary <- terra::setValues(terra::rast(suitability),cbind(b,p>=threshold))
  names(binary) <- paste0("y",time_steps)
  pred <- terra::setValues(terra::rast(suitability[[seq_along(steps)+1L]]),p)
  names(pred) <- colnames(p)
  c(choice,list(invadable=pred,binary=binary,time_steps=time_steps))
}

#' Allocate a fixed number of survey visits with fractional ties
#' @export
survey_alerts <- function(score, budget, eligible = NULL) {
  if (!is.numeric(score) || !length(score) || !is.null(dim(score)) ||
      any(!is.na(score) & (!is.finite(score) | score<0 | score>1)))
    stop("Supply a vector of scores in [0, 1] or NA.")
  if (is.null(eligible)) eligible <- rep(TRUE,length(score))
  if (!is.logical(eligible) || !is.null(dim(eligible)) ||
      length(eligible)!=length(score) || anyNA(eligible))
    stop("eligible must be a logical vector matching score.")
  use <- eligible & is.finite(score)
  if (!is.numeric(budget) || length(budget)!=1L || !is.finite(budget) ||
      budget<0 || budget!=floor(budget) || budget>sum(use))
    stop("budget must be a whole number up to the number of eligible scored sites.")
  out <- numeric(length(score))
  if (budget>0) {
    cut <- sort(score[use],decreasing=TRUE)[budget]
    out[use & score>cut] <- 1
    tie <- use & score==cut
    out[tie] <- (budget-sum(out))/sum(tie)
  }
  out
}
