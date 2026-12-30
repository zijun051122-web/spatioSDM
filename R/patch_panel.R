# Predict observable survey outcomes. The calibration stage is optional,
# separate from the biological filter and never uses the evaluation period.

.panel_inputs <- function(hits, visits, count, xy, covariates, scale, steps) {
  n <- nrow(hits)
  known <- rowSums(visits) > 0
  if (is.null(xy)) {
    network <- patch_network(links=matrix(0,n,n))
  } else {
    if (is.null(scale)) {
      # Estimate spacing from reference nodes only, in bounded row blocks.
      sites <- xy[known,,drop=FALSE]
      if (nrow(sites)<2) stop("Need at least two reference sites to estimate scale.")
      blocks <- split(seq_len(nrow(sites)),ceiling(seq_len(nrow(sites))/128))
      nearest <- unlist(lapply(blocks,function(i) {
        d <- sqrt(outer(sites[i,1],sites[,1],"-")^2 + outer(sites[i,2],sites[,2],"-")^2)
        d[d==0] <- Inf
        apply(d,1,min)
      }))
      scale <- stats::median(nearest)*2
      if (!.positive_scalar(scale)) stop("Use a scale for coincident reference sites.")
    }
    network <- patch_network(xy,scale,donors=known,max_distance=8*scale)
  }
  prior <- patch_habitat(hits,visits,network,covariates)
  model <- fit_patch_dynamics(hits,network,visits,count,prior$habitat,
                               dispersal=if (is.null(xy)) 0 else c(0,.35,.7))
  process <- predict(model,steps)
  # Historical per-survey means with two pseudo-observations.
  base <- prior$habitat*prior$detection
  days <- rowSums(visits)
  p <- (rowSums(hits,na.rm=TRUE)+2*base)/(days+2)
  repeat_steps <- function(x) matrix(x,n,steps)
  combine <- function(x,y,z=NULL) {
    a <- list(process=x,history=y)
    if (!is.null(z)) a$renewal <- z
    a
  }
  m <- renewal <- NULL
  if (!is.null(count)) {
    amount <- ifelse(is.na(hits),NA_real_,ifelse(hits>0,count,0))*hits
    raw <- amount/visits
    raw[visits==0] <- NA_real_
    renewal <- forecast_patch_counts(raw,network,steps,visits)
    forecast <- process$expected_count
    if (is.null(forecast)) forecast <- process$detection
    h <- (rowSums(amount,na.rm=TRUE)+2*base*model$state$reference_count)/(days+2)
    m <- combine(forecast,repeat_steps(h),renewal$expected_count)
  }
  probability <- combine(process$detection,repeat_steps(p),renewal$occupancy)
  event <- combine(process$new_detection,repeat_steps(p*(1-p)),renewal$new_since_start)
  # Known positives are ineligible. For known negatives the endpoint event
  # reduces to detection. Unknown origins require the JOINT probability.
  last <- hits[,ncol(hits)]
  negative <- which(last==0)
  for (key in names(event)) {
    event[[key]][which(last>0),] <- 0
    event[[key]][negative,] <- probability[[key]][negative,,drop=FALSE]
  }
  list(detection=probability,expected_count=m,new_detection=event)
}

.panel_weights <- function(samples, names, penalty) {
  k <- length(names)
  prior <- rep(1/k,k)
  if (!length(samples)) return(setNames(prior,names))
  dat <- do.call(rbind,samples)
  p <- as.matrix(dat[,-1,drop=FALSE])
  y <- dat[,1]
  # Effective regularization is in units of validation loss. A small lower
  # bound keeps the solution defined even when every candidate is perfect.
  eta <- penalty*max(1e-10,mean((p-y)^2))
  X <- sweep(p[,-k,drop=FALSE],1,p[,k])
  I <- diag(k-1L)
  A <- crossprod(X)+eta*(I+1)
  b <- drop(crossprod(X,y-p[,k]))+eta
  u <- if (k==2) min(1,max(0,b/A[1,1])) else .patch_triangle(A,b)
  setNames(c(u,max(0,1-sum(u))),names)
}

#' Calibrate detection, new detection and count forecasts by forward validation
#' @export
forecast_patch_panel <- function(hits, xy = NULL, steps = 1L, visits = NULL,
                                 count = NULL, covariates = NULL, scale = NULL,
                                 region = NULL, origins = 3L, penalty = 2) {
  d <- .patch_data(hits,visits,count)
  v <- d$visits
  if (!is.null(count) && any(is.na(count) & d$hits>0))
    stop("Supply a positive mean count for every positive hits cell.")
  steps <- .range_count(steps,"steps")
  origins <- .range_count(origins,"origins")
  if (!.positive_scalar(penalty)) stop("penalty must be positive.")
  n <- nrow(hits)
  known <- rowSums(v)>0
  if (!is.null(covariates)) {
    covariates <- as.matrix(covariates)
    .patch_check(covariates,"covariates",lo=-Inf)
    if (nrow(covariates)!=n) stop("One covariate row is required per site.")
  }
  if (!is.null(xy)) {
    xy <- as.matrix(xy)
    .patch_check(xy,"xy",lo=-Inf)
    if (nrow(xy)!=n || ncol(xy)!=2L) stop("xy must have two columns and one row per site.")
  } else if (!is.null(scale)) stop("Supply xy with scale.")
  if (is.null(region)) {
    region <- rep(FALSE,n)
    if (!is.null(xy) && sum(known)>=5) {
      axis <- which.max(apply(xy[known,,drop=FALSE],2,function(x)
        diff(stats::quantile(x,c(.1,.9)))))
      region <- known & xy[,axis]>=stats::quantile(xy[known,axis],.75,type=1)
    }
  }
  if (!is.logical(region) || !is.null(dim(region)) || length(region)!=n || anyNA(region))
    stop("region must be a logical site vector.")
  all_pred <- .panel_inputs(hits,v,count,xy,covariates,scale,steps)
  keys <- names(all_pred)[!vapply(all_pred,is.null,logical(1))]
  fields <- setNames(lapply(keys,function(key)
    matrix(0,n,steps,dimnames=list(rownames(hits),paste0("t+",seq_len(steps))))), keys)
  use <- which(colSums(v)>0)
  times <- use[use>=2L & use<ncol(hits)]
  times <- utils::tail(times,origins)
  diagnostics <- list()
  for (zone in c("time","region")) {
    target <- if (zone=="region") !known else known
    if (!any(target)) next
    # Hold out the regional calibration block at every historical date.
    omit <- if (zone=="region") region else rep(FALSE,n)
    records <- setNames(vector("list",length(keys)),keys)
    if (zone=="time" || any(omit)) for (t in times) {
      future <- use[use>t & use<=t+steps]
      if (!length(future)) next
      train <- seq_len(t)
      h <- hits[,train,drop=FALSE]
      e <- v[,train,drop=FALSE]
      m <- if (!is.null(count)) count[,train,drop=FALSE]
      h[omit,] <- NA_real_
      if (!is.null(m)) m[omit,] <- NA_real_
      e[omit,] <- 0
      sampled <- rowSums(e)>0
      if (sum(sampled)<2L || (!is.null(xy) && is.null(scale) &&
          nrow(unique(xy[sampled,,drop=FALSE]))<2L)) next
      pred <- .panel_inputs(h,e,m,xy,covariates,scale,max(future)-t)
      for (j in future) {
        evaluate <- v[,j]>0 & if (zone=="time") sampled else omit
        if (!any(evaluate)) next
        for (key in keys) {
          ix <- which(evaluate)
          if (key=="new_detection") {
            ix <- ix[v[ix,t]==1 & v[ix,j]==1]
            if (zone=="time") ix <- ix[hits[ix,t]==0]
          }
          if (!length(ix)) next
          p <- do.call(cbind,lapply(pred[[key]],function(x)x[ix,j-t]))
          y <- hits[ix,j]/v[ix,j]
          if (key=="new_detection") y <- y*(hits[ix,t]==0)
          if (key=="expected_count") y <- y*ifelse(y>0,count[ix,j],0)
          records[[key]][[length(records[[key]])+1L]] <- cbind(y,p)
        }
      }
    }
    for (key in keys) {
      p <- all_pred[[key]]
      notes <- records[[key]]
      w <- .panel_weights(notes,names(p),penalty)
      value <- Reduce(`+`,Map(`*`,p,w))
      fields[[key]][target,] <- value[target,,drop=FALSE]
      diagnostics[[length(diagnostics)+1L]] <- data.frame(
        zone=zone,outcome=key,pairs=sum(vapply(notes,nrow,integer(1))),
        component=names(w),weight=unname(w))
    }
  }
  # The score of an event contained in detection cannot exceed its marginal.
  fields$new_detection <- pmin(fields$detection,fields$new_detection)
  list(forecast=fields,weights=do.call(rbind,diagnostics),components=all_pred)
}
