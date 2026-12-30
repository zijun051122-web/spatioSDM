# Count model for repeated censuses. Expected propagule input depends on
# the donor means, not on a simulated neighbouring count conditional on
# shared randomness. This distinction makes the conditional PGF exact.

.patch_stock <- function(y, e, network) {
  exposure <- rowSums(e)
  amount <- rowSums(y*e, na.rm = TRUE)
  ok <- exposure > 0
  if (!any(ok)) stop("At least one census is required.")
  mu <- (sum(amount) + .5)/(sum(exposure) + 1)
  raw <- amount[ok]/exposure[ok]
  # Between-site variability after removing a Poisson sampling term.
  tau <- if (length(raw)>1L) max(0, stats::var(raw)-mu*mean(1/exposure[ok])) else 0
  strength <- if (tau > 0) min(8, max(.25, mu/tau)) else 8
  rate <- (amount + mu)/(exposure + 1)
  coverage <- network$diagnostics$incoming
  target <- .8*drop(patch_pressure(network, rate)) + (1 - .8*coverage)*mu
  k <- (amount + strength*target)/(exposure + strength)
  if (any(!is.finite(k)) || any(k <= 0)) stop("Invalid stock reference.")
  k
}

.patch_reproduction <- function(mean, k, network) {
  # Beverton-Holt source with B(k)=k and B(infinity)=2k.
  drop(patch_pressure(network, 2*k*(mean/(mean+k))))
}

.patch_triangle <- function(A, b) {
  # Exact minimizer of u' A u - 2 b' u on the closed 2-simplex
  # (two free coefficients, local input = 1 - sum(u)).
  clip <- function(x) min(1, max(0, x))
  h <- c(1,-1)
  x <- clip(sum(h*(b - A[,2]))/drop(crossprod(h,A %*% h)))
  candidates <- rbind(c(clip(b[1]/A[1,1]),0),c(0,clip(b[2]/A[2,2])),c(x,1-x))
  interior <- drop(solve(A,b))
  if (all(interior >= 0) && sum(interior) <= 1)
    candidates <- rbind(candidates,interior)
  objective <- rowSums((candidates %*% A)*candidates) - 2*drop(candidates %*% b)
  unname(candidates[which.min(objective),])
}

.patch_train_counts <- function(y, e, network, penalty, survivors) {
  # Historical one-step forecasts. All scale, stock and abundance inputs
  # for a pair end at the earlier survey, including the regional scale.
  A <- diag(penalty, 2)
  b <- penalty*c(.25,.15)
  pairs <- 0L
  for (t in seq_len(ncol(y)-1L)) {
    use <- which(e[,t]>0 & e[,t+1]>0)
    if (!length(use)) next
    k <- .patch_stock(y[,seq_len(t),drop=FALSE],e[,seq_len(t),drop=FALSE],network)
    initial <- ifelse(e[,t]>0, y[,t], k)
    inflow <- .patch_reproduction(initial,k,network)
    size <- sqrt(1 + k[use])
    X <- cbind(initial-k, inflow-k)[use,,drop=FALSE]/size
    target <- (y[use,t+1] - k[use])/size
    A <- A + crossprod(X)
    b <- b + drop(crossprod(X,target))
    pairs <- pairs + length(use)
  }
  if (is.null(survivors)) return(list(coef=.patch_triangle(A,b),pairs=pairs))
  # With individually linked histories, estimate retention from matches
  # rather than inferring it from lagged counts. Half a success and a failure
  # are the two shape parameters of a Jeffreys beta prior.
  use <- is.finite(survivors)
  at_risk <- sum(y[,-ncol(y),drop=FALSE][use])
  if (at_risk<=0) stop("No individuals at risk in the linked censuses.")
  s <- (sum(survivors[use])+.5)/(at_risk+1)
  inflow <- min(1-s, max(0, (b[2]-A[2,1]*s)/A[2,2]))
  list(coef=c(s,inflow),pairs=pairs,at_risk=at_risk)
}

#' Predict counts with thinning, recruitment and density-dependent dispersal
#' @export
forecast_patch_counts <- function(counts, network, steps = 1L, effort = NULL,
                                  coefficients = NULL, penalty = 2,
                                  establishment = 1, external = 1,
                                  survival_factor = 1, survivors = NULL) {
  if (!is.numeric(counts) || !is.matrix(counts) || !length(counts) ||
      all(is.na(counts)) || any(is.nan(counts)) ||
      any(!is.na(counts) & (!is.finite(counts) | counts < 0)))
    stop("Supply a site-by-step matrix of non-negative counts with NA gaps.")
  n <- nrow(counts)
  .patch_net(network,n)
  steps <- .range_count(steps,"steps")
  if (is.null(effort)) effort <- 1*(!is.na(counts))
  .patch_check(effort,"effort")
  if (!identical(dim(effort),dim(counts)) || any(effort != floor(effort)) ||
      any(is.na(counts) != (effort == 0)))
    stop("effort must match counts with zero for unsurveyed intervals.")
  if (any(abs(counts*effort-round(counts*effort))>1e-7,na.rm=TRUE))
    stop("counts times effort must be integer observations.")
  if (!.positive_scalar(penalty)) stop("Require positive penalty.")
  E <- .patch_field(establishment,n,steps,"establishment")
  S <- .patch_field(survival_factor,n,steps,"survival_factor")
  X <- .patch_field(external,n,steps,"external",Inf)
  if (!is.null(survivors)) {
    if (!is.null(coefficients)) stop("Use either survivors or coefficients.")
    if (!is.numeric(survivors) || !is.matrix(survivors) || any(is.nan(survivors)) ||
        nrow(survivors)!=n || ncol(survivors)!=ncol(counts)-1L)
      stop("survivors needs one column per consecutive pair of censuses.")
    j <- seq_len(ncol(survivors))
    limit <- pmin(counts[,j,drop=FALSE],counts[,j+1L,drop=FALSE])
    eligible <- effort[,j,drop=FALSE]==1 & effort[,j+1L,drop=FALSE]==1
    if (any(!is.na(survivors) & (!is.finite(survivors) | survivors<0 |
          survivors!=floor(survivors) | !eligible | survivors>limit)))
      stop("survivors must be valid matches between two single censuses.")
  }
  pairs <- NA_integer_
  at_risk <- NULL
  if (is.null(coefficients)) {
    fit <- .patch_train_counts(counts,effort,network,penalty,survivors)
    at_risk <- fit$at_risk
    coefficients <- fit$coef
    pairs <- fit$pairs
  }
  .patch_check(coefficients,"coefficients",1)
  if (length(coefficients)!=2L || !is.null(dim(coefficients)) || sum(coefficients)>1)
    stop("Use two non-negative coefficients summing to at most one.")
  a <- coefficients[1]
  b <- coefficients[2]
  local <- max(0,1-a-b)
  k <- .patch_stock(counts,effort,network)
  # State is Binomial(size, prob) plus an independent Poisson(lambda).
  size <- prob <- numeric(n)
  lambda <- k
  input <- function(external) {
    stock <- size*prob + lambda
    local*k*external + b*.patch_reproduction(stock,k,network)
  }
  empty <- function() (1-prob)^size * exp(-lambda)
  for (t in seq_len(ncol(counts))) {
    if (t > 1L) {
      lambda <- a*lambda + input(1)
      prob <- a*prob
    }
    exact <- effort[,t]==1
    average <- effort[,t]>1
    size[exact] <- counts[exact,t]
    prob[exact] <- 1
    lambda[exact] <- 0
    # Repeated visits report an index. Do not treat their sum as a census.
    size[average] <- prob[average] <- 0
    lambda[average] <- counts[average,t]
  }
  keys <- c("expected_count","variance","occupancy","recruitment","colonisation",
            "persistence","new_since_start")
  out <- setNames(lapply(keys,function(x)
    matrix(0,n,steps,dimnames=list(rownames(counts),paste0("t+",seq_len(steps))))),keys)
  empty_start <- empty()
  after <- numeric(n)
  for (t in seq_len(steps)) {
    zero <- empty()
    r <- E[,t]*input(X[,t])
    if (any(!is.finite(r))) stop("Non-finite recruitment.")
    s <- a*S[,t]
    prob <- prob*s
    lambda <- s*lambda+r
    after <- s*after+r
    q <- 1-empty()
    c <- -expm1(-r)
    out$expected_count[,t] <- size*prob+lambda
    out$variance[,t] <- size*prob*(1-prob)+lambda
    out$occupancy[,t] <- q
    out$recruitment[,t] <- r
    out$colonisation[,t] <- c
    out$persistence[,t] <- ifelse(zero<1,pmin(1,pmax(0,(q-zero*c)/(1-zero))),NA_real_)
    out$new_since_start[,t] <- empty_start*(-expm1(-after))
  }
  out$coefficients <- setNames(c(a,b,local),c("retention","inflow","local"))
  out$training_pairs <- pairs
  out$matched_at_risk <- at_risk
  out$reference <- k
  out
}
