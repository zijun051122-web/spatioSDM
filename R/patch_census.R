# Linked censuses with irregular durations. Existing records undergo
# exponential survival. Individuals or groups of new records enter at a
# site-specific Poisson rate and experience the same hazard.

.census_years <- function(x,n,k,label) {
  .patch_check(x,label)
  if (any(x<=0)) stop("All durations in ",label," must be positive.")
  if (is.null(dim(x)) && length(x) %in% c(1L,k))
    return(matrix(rep(x,each=n),n,k))
  if (!is.matrix(x) || nrow(x)!=n || ncol(x)!=k)
    stop("Supply one ",label," duration per interval or per site and interval.")
  x
}

.census_hazard <- function(y,s,d) {
  # Maximise in dimensionless hazard units. A single reference interval
  # with half a success and half a loss gives a finite interior solution.
  if (sum(y)<=0) stop("No records at risk in the historical links.")
  ref <- stats::median(d)
  gap <- c(d/ref,1)
  retained <- c(s,.5)
  lost <- c(y-s,.5)
  score <- function(rate) {
    u <- rate*gap
    sum(gap*(lost*(exp(-u)/(-expm1(-u)))-retained))
  }
  hi <- 1
  while (score(hi)>0 && hi<1e10) hi <- hi*2
  stats::uniroot(score,c(1e-14,hi),tol=1e-12)$root/ref
}

.census_signal <- function(y,scale,network) {
  local <- 2*(y/(y+scale))
  flow <- drop(patch_pressure(network,local)) + 1-network$diagnostics$incoming
  cbind(local=local,inflow=pmax(0,flow))
}

# Log empty-mass exponent per expected entry, after independent thinning.
# keep is survival over the entry interval, later is survival from its
# end to the forecast date. Conditional on the site multiplier, events
# form a Poisson process and each adds a positive geometric group.
.census_fraction <- function(keep,group_size,later=1) {
  if (group_size==1) return(1)
  r <- (group_size-1)*later
  width <- r*(1-keep)
  base <- 1+r*keep
  f <- 1/base
  k <- width>0
  f[k] <- log1p(width[k]/base[k])/width[k]
  f
}

.census_group_size <- function(mu,keep,added,precision) {
  positive <- sum(added>0)
  if (!positive) return(1)
  residual <- function(m) {
    z <- mu*.census_fraction(keep,m)
    sum(-expm1(-precision*log1p(z/precision)))-positive
  }
  if (residual(1)<=0) return(1)
  hi <- 2
  while (residual(hi)>0) {
    hi <- hi*2
    if (!is.finite(hi)) stop("Could not bracket group size.")
  }
  stats::uniroot(residual,c(1,hi),tol=1e-10)$root
}

# Advance each cohort's zero probability and second factorial cumulant.
# Initial equilibrium represents a constant-rate interval from -Inf.
# The singleton model requires only a running first moment.
.census_batches <- function(group_size) {
  cohorts <- list()
  extra <- 0
  function(input,keep) {
    z <- 0
    for (k in seq_along(cohorts)) {
      a <- cohorts[[k]]
      a$later <- a$later*keep
      z <- z+a$mean*a$later*.census_fraction(a$keep,group_size,a$later)
      cohorts[[k]] <<- a
    }
    cohorts[[length(cohorts)+1L]] <<- list(mean=input,keep=keep,later=1)
    entry <- input*.census_fraction(keep,group_size)
    extra <<- extra*keep^2+(group_size-1)*input*(1+keep)
    list(entry=entry,zero=z+entry,extra=extra)
  }
}

#' Forecast irregular linked censuses with separate retention and arrivals
#' @export
forecast_linked_census <- function(counts, survivors, network, elapsed = 1,
                                   intervals = 1, weights = NULL, precision = 3,
                                   penalty = 2, establishment = 1, mortality = 1,
                                   initial = c("equilibrium", "empirical"),
                                   proximity = .5, group_size = 1) {
  initial <- match.arg(initial)
  .patch_check(proximity,"proximity",1)
  if (length(proximity)!=1L) stop("Use a single proximity fraction.")
  estimate <- identical(group_size,"estimate")
  if (!estimate && (!.positive_scalar(group_size) || group_size<1 ||
                    !is.null(dim(group_size))))
    stop("group_size must be at least one or 'estimate'.")
  if (!is.matrix(counts) || !is.numeric(counts) || any(is.nan(counts)) ||
      !nrow(counts) || ncol(counts)<2L || all(is.na(counts)))
    stop("Use a count matrix with at least two censuses.")
  n <- nrow(counts)
  k <- ncol(counts)-1L
  .patch_net(network,n)
  known <- rowSums(!is.na(counts))>0
  transfer <- initial=="empirical" && any(!known)
  if (transfer && any(!known[network$from]))
    stop("For empirical initial states, mask unsurveyed donors in patch_network().")
  check <- function(x) all(is.finite(x) & x>=0 & x==floor(x))
  if (!check(counts[known,])) stop("Use complete integer censuses or fully masked rows.")
  if (!is.matrix(survivors) || !is.numeric(survivors) || any(is.nan(survivors)) ||
      nrow(survivors)!=n || ncol(survivors)!=k ||
      any(!is.na(survivors[!known,])) || !check(survivors[known,]))
    stop("survivors must match the observed rows and consecutive pairs.")
  if (!.positive_scalar(precision) || !.positive_scalar(penalty))
    stop("Use positive precision and penalty.")
  elapsed <- .census_years(elapsed,n,k,"elapsed")
  steps <- if (is.matrix(intervals)) ncol(intervals) else length(intervals)
  intervals <- .census_years(intervals,n,steps,"intervals")
  E <- .patch_field(establishment,n,steps,"establishment")
  M <- .patch_field(mortality,n,steps,"mortality",Inf)
  previous <- counts[known,seq_len(k),drop=FALSE]
  next_y <- counts[known,seq_len(k)+1L,drop=FALSE]
  s <- survivors[known,,drop=FALSE]
  if (any(s>pmin(previous,next_y))) stop("More survivors than observed records.")
  additions <- next_y-s
  gaps <- elapsed[known,,drop=FALSE]
  hazard <- .census_hazard(previous,s,gaps)
  exposure <- -expm1(-hazard*gaps)/hazard
  # The pseudo-count and pseudo-exposure keep a finite baseline in
  # assemblages with no arrivals during training.
  base <- (sum(additions)+.5)/(sum(exposure)+stats::median(exposure))
  scale <- (sum(previous)+.5)/(length(previous)+1)
  stocks <- counts
  stocks[!known,] <- scale
  signals <- lapply(seq_len(k),function(j)
    .census_signal(stocks[,j],scale,network)[known,,drop=FALSE])
  X <- do.call(rbind,signals)
  if (is.null(weights)) {
    # Penalised least squares for additions per unit exposure.
    denom <- sqrt(as.vector(exposure))
    Z <- (X-1)*denom*base
    y <- as.vector(additions)/denom-base*denom
    reg <- penalty*base
    A <- crossprod(Z)+diag(reg,2)
    b <- drop(crossprod(Z,y))+reg*c(1/3,1/3)
    # A zero baseline would give impossible positive arrivals at a site
    # without resident or neighbouring sources. Reserve half a record
    # relative to the historical number of entrants. Re-solve on the
    # smaller triangle, rather than clipping after optimisation.
    limit <- 1-.5/(sum(additions)+1)
    u <- limit*.patch_triangle(A*limit^2,b*limit)
    weights <- c(max(0,1-sum(u)),u)
  }
  .patch_check(weights,"weights",1)
  if (length(weights)!=3 || !is.null(dim(weights)) || abs(sum(weights)-1)>1e-10)
    stop("weights must give three non-negative fractions summing to one.")
  weights <- setNames(as.numeric(weights),c("background","local","inflow"))
  rate <- function(x) base*(weights[1]+drop(x %*% weights[2:3]))
  mu <- matrix(rate(X),sum(known))*exposure
  if (any(additions>0 & mu==0)) stop("Zero intensity for known additions.")
  if (estimate)
    group_size <- .census_group_size(mu,exp(-hazard*gaps),additions,precision)
  grouped <- group_size>1
  alpha <- beta <- rep(precision,n)
  alpha[known] <- precision+rowSums(additions)
  beta[known] <- precision+rowSums(mu)
  # The Gamma(alpha,beta) law is exact for the working singleton history,
  # conditional on fitted rates. At larger group sizes we keep those same
  # historical weights. Incoming rates depend only on predicted means.
  mean_effect <- alpha/beta
  size <- ifelse(known,counts[,k+1L],0)
  prob <- as.numeric(known)
  pool <- numeric(n)
  pool[!known] <- rate(.census_signal(stocks[,k+1L],scale,network))[!known]/hazard
  zero <- pool*.census_fraction(0,group_size)
  if (grouped) batches <- .census_batches(group_size)
  zero_log <- function() {
    keep <- size>0
    logp <- -alpha*log1p(zero/beta)
    logp[keep] <- logp[keep]+size[keep]*log1p(-prob[keep])
    logp
  }
  origin_zero <- zero_log()
  origin_pool <- pool
  origin_mass <- zero
  origin_keep <- 1
  after <- numeric(n)
  keys <- c("retained","recruitment","expected_count","variance","occupancy",
            "colonisation","persistence","new_since_start")
  result <- setNames(lapply(keys,function(key) matrix(0,n,steps,
        dimnames=list(rownames(counts),paste0("t+",seq_len(steps))))),keys)
  flow <- matrix(0,n,steps)
  duration_keep <- matrix(0,n,steps)
  for (j in seq_len(steps)) {
    y0 <- size*prob+pool*mean_effect
    empty <- zero_log()
    h <- hazard*M[,j]
    keep <- exp(-h*intervals[,j])
    duration <- intervals[,j]
    pos <- h>0
    duration[pos] <- -expm1(-h[pos]*duration[pos])/h[pos]
    signal <- .census_signal(y0,scale,network)
    flow[,j] <- signal[,2]
    duration_keep[,j] <- keep
    input <- duration*E[,j]*rate(signal)
    old_zero <- zero
    prob <- prob*keep
    pool <- pool*keep+input
    if (grouped) {
      b <- batches(input,keep)
      origin_keep <- origin_keep*keep
      after <- b$zero
      zero <- after+origin_pool*origin_keep*.census_fraction(0,group_size,origin_keep)
      extra <- b$extra+(group_size-1)*origin_pool*origin_keep^2
      entry <- b$entry
    } else {
      zero <- pool
      after <- after*keep+input
      extra <- 0
      entry <- input
    }
    colonise <- -expm1(-alpha*log1p(entry/(beta+old_zero)))
    q <- -expm1(zero_log())
    previous_q <- -expm1(empty)
    if (any(!is.finite(pool+q+alpha+beta))) stop("Non-finite linked projection.")
    result$retained[,j] <- y0*keep
    result$recruitment[,j] <- input*mean_effect
    result$expected_count[,j] <- size*prob+pool*mean_effect
    result$variance[,j] <- size*prob*(1-prob)+pool*mean_effect*(1+pool/beta)+extra*mean_effect
    if (any(!is.finite(result$variance[,j]))) stop("Non-finite linked variance.")
    result$occupancy[,j] <- q
    result$colonisation[,j] <- colonise
    result$persistence[,j] <- ifelse(previous_q>0,
      pmax(0,pmin(1,(q-exp(empty)*colonise)/previous_q)),NA_real_)
    result$new_since_start[,j] <- exp(origin_zero)*(-expm1(-alpha*log1p(
      after/(beta+origin_mass))))
  }
  if (transfer) {
    # Preserve the empirical atom at zero, the size of each resident
    # cohort, and the associated posterior site effect. Each possible
    # starting state is advanced on the target's calendar. Graph inflow
    # comes only from surveyed donors, so their paths are unchanged.
    result <- .census_transfer(result,network,known,size,alpha,beta,
      intervals,E,M,scale,weights,base,hazard,flow,duration_keep,proximity,group_size)
  }
  result$initial <- initial
  result$group_size <- group_size
  result$hazard <- hazard
  result$baseline_rate <- base
  result$weights <- weights
  if (transfer) alpha[!known] <- beta[!known] <- NA_real_
  result$effect <- data.frame(shape=alpha,rate=beta)
  result
}


.census_transfer <- function(result,network,known,size,alpha,beta,intervals,
                             E,M,scale,weights,base,hazard,flow,retention,proximity,
                             group_size) {
  values <- size[known]
  shape <- alpha[known]
  rate <- beta[known]
  multiplier <- shape/rate
  m <- length(values)
  map <- cumsum(known)
  edges <- split(seq_along(network$to),network$to)
  for (i in which(!known)) {
    edge <- edges[[as.character(i)]]
    w <- rep((1-proximity*network$diagnostics$incoming[i])/m,m)
    donor <- map[network$from[edge]]
    w[donor] <- w[donor]+proximity*network$weight[edge]
    w <- pmax(0,w)/sum(pmax(0,w))
    avg <- function(x) sum(w*x)
    prob <- 1
    pool <- zero <- extra <- 0
    if (group_size>1) batches <- .census_batches(group_size)
    q <- as.numeric(values>0)
    stock <- values
    for (t in seq_len(ncol(intervals))) {
      h <- hazard*M[i,t]
      keep <- retention[i,t]
      dt <- intervals[i,t]
      duration <- if (h>0) -expm1(-h*dt)/h else dt
      local <- 2*(stock/(stock+scale))
      input <- base*duration*E[i,t]*(weights[1]+weights[2]*local+
                                      weights[3]*flow[i,t])
      result$retained[i,t] <- avg(stock)*keep
      result$recruitment[i,t] <- avg(input*multiplier)
      old_zero <- zero
      pool <- pool*keep+input
      if (group_size>1) {
        b <- batches(input,keep)
        z <- b$entry
        zero <- b$zero
        extra <- b$extra
      } else {
        z <- input
        zero <- pool
      }
      entry <- -expm1(-shape*log1p(z/(rate+old_zero)))
      absent <- avg(1-q)
      old <- avg(q)
      gain <- avg((1-q)*entry)
      prob <- prob*keep
      log_empty <- -shape*log1p(zero/rate)
      present <- values>0
      log_empty[present] <- log_empty[present]+values[present]*log1p(-prob)
      q <- -expm1(log_empty)
      stock <- values*prob+multiplier*pool
      variance <- values*prob*(1-prob)+multiplier*pool*(1+pool/rate)+multiplier*extra
      if (any(!is.finite(variance+stock+q))) stop("Non-finite empirical projection.")
      result$expected_count[i,t] <- avg(stock)
      result$variance[i,t] <- avg(variance+(stock-avg(stock))^2)
      result$occupancy[i,t] <- avg(q)
      result$colonisation[i,t] <- if (absent>0) gain/absent else avg(entry)
      result$persistence[i,t] <- if (old>0) min(1,max(0,(avg(q)-gain)/old)) else NA_real_
      result$new_since_start[i,t] <- avg((values==0)*q)
    }
  }
  result
}
