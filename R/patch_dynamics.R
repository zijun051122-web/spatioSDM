# A finite mixture of observation-driven occupancy filters. Each component
# advances its own probability and abundance fields for the entire series.
.patch_grid <- function(detection, survival, dispersal, repeated) {
  if (is.null(detection))
    detection <- if (repeated) c(.05, .15, .3, .5, .7, .85, .95, 1) else 1
  for (v in list(detection, survival, dispersal)) {
    .patch_check(v, "parameter grid", 1)
    if (!is.null(dim(v)) || anyDuplicated(v)) stop("Use unique vectors for grid axes.")
  }
  if (any(detection == 0) || any(survival == 1))
    stop("detection must be positive and survival must be below one.")
  expand.grid(p = detection, s = survival, d = dispersal, KEEP.OUT.ATTRS = FALSE)
}

.patch_data <- function(hits, visits, count) {
  if (!is.numeric(hits) || !is.matrix(hits) || !length(hits) || all(is.na(hits)) ||
      any(is.nan(hits))) stop("Supply a numeric site-by-step hits matrix with observations.")
  if (is.null(visits)) visits <- ifelse(is.na(hits), 0L, 1L)
  if (!is.numeric(visits) || !identical(dim(visits), dim(hits)) || any(is.nan(visits)))
    stop("visits must be a numeric matrix matching hits.")
  visits[is.na(visits)] <- 0L
  if (any((visits == 0) != is.na(hits))) stop("Unsurveyed cells need NA hits and zero or NA visits.")
  hits[is.na(hits)] <- 0
  .patch_check(visits, "visits")
  .patch_check(hits, "hits")
  if (any(visits != floor(visits) | hits != floor(hits) | hits > visits))
    stop("Use integer counts with hits no greater than visits.")
  if (!is.null(count)) {
    if (!is.numeric(count) || !identical(dim(count), dim(hits)) || any(is.nan(count)) ||
        any(!is.na(count) & (!is.finite(count) | count < 1 | hits == 0)))
      stop("count must be NA except for positive counts of at least one at detections.")
  }
  list(hits = hits, visits = visits)
}

.patch_prior <- function(state, habitat) {
  # Smoothed probability of occupancy from *previous* surveyed intervals.
  # Retain a small open interval to avoid certainty at a habitat endpoint.
  pi <- (state$strength * habitat + state$positive)/(state$strength + state$effort)
  pmin(pmax(pi, 1e-7), 1 - 1e-7)
}

.patch_open <- function(network, source_prior) {
  if (is.null(source_prior)) return(NULL)
  .patch_check(source_prior,"source_prior")
  if (length(source_prior)!=1L || !is.null(dim(source_prior)))
    stop("source_prior must be a single non-negative number.")
  d <- network$diagnostics
  if (is.null(d$coverage) || is.null(d$potential_donors))
    stop("Rebuild the patch_network to use source_prior.")
  n <- d$potential_donors
  trust <- ifelse(n>0,n/(n+source_prior),0)
  list(trust=trust,reference=(1-d$coverage)+(1-trust)*d$incoming)
}

.patch_advance <- function(state, habitat, establishment, external, survival_factor, capacity) {
  pi <- .patch_prior(state, habitat)
  s <- state$s * survival_factor
  old <- state$q * s
  flux <- if (any(state$d > 0)) {
    patch_pressure(state$network, state$q * (state$m/state$reference_count))
  } else 0
  if (is.null(state$open)) {
    pressure <- (1 - state$d) * external + state$d * flux/state$reference_occupancy
  } else {
    signal <- state$open$trust*flux/state$reference_occupancy+
      state$open$reference*external
    pressure <- (1-state$d)*external+state$d*signal
  }
  # Equilibrium at the fitted survival. A mortality intervention must
  # not change the same-step probability of establishment on an empty site.
  rate <- log1p((1 - state$s) * pi/(1 - pi)) * establishment
  colonise <- -expm1(-pressure * rate)
  q <- old + (1 - old) * colonise
  out <- list(pressure = pressure, colonisation = colonise,
              persistence = s + (1 - s) * colonise,
              gain = (1 - state$q) * colonise,
              loss = state$q * (1 - s) * (1 - colonise), q = q)
  # Conditional positive index, separate resident and founder cohorts.
  k <- state$excess * capacity
  growth <- state$growth
  x <- state$m - 1
  adult <- 1 + growth * x/(1 + (growth - 1) * x/pmax(k, 1e-10))
  adult[k == 0, ] <- 1
  recruit <- 1 + state$founder * k
  share <- ifelse(q > 0, old/q, 0)
  out$m <- 1 + share * (adult - 1) + (1 - share) * (recruit - 1)
  if (any(!is.finite(q)) || any(!is.finite(out$m))) stop("Non-finite population projection.")
  out
}

.patch_observe <- function(state, hits, visits, count) {
  q <- state$q
  pos <- hits > 0
  sampled <- visits > 0
  # Work on the log scale. A zero has two possible origins.
  ll <- matrix(stats::dbinom(hits, visits, state$p, log = TRUE), nrow(q)) + log(q)
  z <- !pos
  if (any(z)) {
    a <- ll[z, , drop = FALSE]
    b <- log1p(-q[z, , drop = FALSE])
    u <- pmax(a, b)
    good <- is.finite(u)
    u[good] <- u[good] + log(exp(a[good] - u[good]) + exp(b[good] - u[good]))
    ll[z, ] <- u
    a[good] <- exp(a[good] - u[good])
    a[!good] <- 0 # undefined only for zero-weight components
    q[z, ] <- a
  }
  ll[!sampled, ] <- 0
  q[!sampled, ] <- state$q[!sampled, , drop = FALSE]
  q[pos, ] <- 1
  state$log_score <- state$log_score + colSums(ll)
  if (!any(is.finite(state$log_score)))
    stop("Observation incompatible with all parameter combinations.")
  state$q <- q
  state$positive <- state$positive + q * sampled
  state$effort <- state$effort + sampled
  if (!is.null(count)) {
    i <- !is.na(count)
    if (any(i)) state$m[i, ] <- (state$m[i, , drop = FALSE] + count[i])/2
  }
  state
}

#' Estimate site occupancy, local survival, establishment and conditional counts
#' @export
fit_patch_dynamics <- function(hits, network, visits = NULL, count = NULL,
                               habitat = 0.5, establishment = 1, external = 1,
                               detection = NULL, survival = c(0, .25, .55, .8, .95),
                               dispersal = c(0, .35, .7), strength = 3,
                               growth = 1.5, founder = .5, source_prior = NULL) {
  data <- .patch_data(hits, visits, count)
  h <- data$hits
  v <- data$visits
  n <- nrow(h)
  times <- ncol(h)
  .patch_net(network, n)
  H <- .patch_field(habitat, n, times, "habitat")
  E <- .patch_field(establishment, n, times, "establishment")
  X <- .patch_field(external, n, times, "external", Inf)
  if (!.positive_scalar(strength) || !.positive_scalar(growth) || growth < 1 ||
      !is.numeric(founder) || length(founder) != 1L || !is.finite(founder) ||
      founder < 0 || founder > 1)
    stop("Require positive strength, growth >= 1 and founder in [0,1].")
  grid <- .patch_grid(detection, survival, dispersal, any(v > 1))
  g <- nrow(grid)
  expand <- function(x) matrix(rep(x, each = n), n, g)
  # Empirical scales use only available training observations. These are
  # plug-in scales, not posterior samples of abundance or absolute fecundity.
  baseline <- (sum(h > 0) + .5)/
    (1 + vapply(grid$p, function(p) sum(1 - (1 - p)^v), numeric(1)))
  ref <- 1
  excess <- numeric(n)
  counts <- any(!is.na(count))
  if (counts) {
    ref <- mean(count, na.rm = TRUE)
    excess <- (rowSums(count - 1, na.rm = TRUE) + strength * (ref - 1))/
      (rowSums(!is.na(count)) + strength)
  }
  state <- list(network = network, p = expand(grid$p), s = expand(grid$s),
                d = expand(grid$d), log_score = numeric(g),
                reference_occupancy = expand(pmin(1, baseline)), reference_count = ref,
                positive = matrix(0, n, g), effort = numeric(n), strength = strength,
                growth = growth, founder = founder, excess = excess,
                open = .patch_open(network,source_prior), source_prior = source_prior,
                m = matrix(1 + excess, n, g))
  state$q <- .patch_prior(state, H[, 1])
  for (t in seq_len(times)) {
    if (t > 1L) {
      a <- .patch_advance(state, H[, t], E[, t], X[, t], 1, 1)
      state$q <- a$q
      state$m <- a$m
    }
    state <- .patch_observe(state, h[, t], v[, t], if (!is.null(count)) count[, t])
  }
  weight <- exp(state$log_score - max(state$log_score))
  grid$weight <- weight/sum(weight)
  structure(list(state = state, grid = grid, habitat = H[, times], external = X[, times],
                 establishment = E[, times], occupancy = drop(state$q %*% grid$weight),
                 counts = counts, site = rownames(hits),
                 observation = if (all(grid$p == 1)) "apparent" else
                   if (!any(v > 1)) "assumed detection" else "repeat visits"),
            class = "spatioSDM_patch")
}

#' Forecast without feeding future survey labels into the filter
#' @export
predict.spatioSDM_patch <- function(object, steps = 1L, habitat = object$habitat,
                                    visits = 1, establishment = object$establishment,
                                    external = object$external, survival_factor = 1,
                                    capacity = 1, reference_visits = 1, ...) {
  if (length(list(...))) stop("Unused prediction arguments.")
  steps <- .range_count(steps, "steps")
  state <- object$state
  n <- nrow(state$q)
  field <- function(x, label, hi = 1, lo = 0) .patch_field(x, n, steps, label, hi, lo)
  H <- field(habitat, "habitat")
  E <- field(establishment, "establishment")
  X <- field(external, "external", Inf)
  S <- field(survival_factor, "survival_factor")
  K <- field(capacity, "capacity", Inf)
  V <- field(visits, "visits", Inf, 1)
  R <- .patch_field(reference_visits, n, 1, "reference_visits", Inf, 1)[, 1]
  if (any(V != floor(V)) || any(R != floor(R)))
    stop("visits and reference_visits must be positive integers.")
  w <- object$grid$weight
  average <- function(x) drop(x %*% w)
  keys <- c("occupancy", "detection", "colonisation", "persistence", "gain", "loss",
            "new_since_start", "new_detection", "pressure", "occupancy_sd")
  if (object$counts) keys <- c(keys, "abundance_index", "expected_count")
  out <- setNames(lapply(keys, function(x)
    matrix(0, n, steps, dimnames = list(object$site, paste0("t+", seq_len(steps))))), keys)
  empty_start <- 1 - state$q
  # Joint event for a hypothetical independent survey at the origin and
  # a survey at the target. For an observed baseline use detection conditional
  # on the actual history and exclude all known positive sites instead.
  missed <- state$q * (1 - state$p)^R
  negative <- empty_start + missed
  new <- empty_start * 0
  for (i in seq_len(steps)) {
    a <- .patch_advance(state, H[, i], E[, i], X[, i], S[, i], K[, i])
    prev <- average(state$q)
    absent <- average(1 - state$q)
    new <- empty_start * a$colonisation + new * state$s * S[, i] * (1 - a$colonisation)
    out$new_since_start[, i] <- average(new)
    out$pressure[, i] <- average(a$pressure)
    out$gain[, i] <- average(a$gain)
    out$loss[, i] <- average(a$loss)
    # Condition the mixture on the previous state. If the conditioning
    # event is impossible, report the mean intervention probability.
    out$colonisation[, i] <- ifelse(absent > 0, out$gain[, i]/absent, average(a$colonisation))
    out$persistence[, i] <- ifelse(prev > 0, 1 - out$loss[, i]/prev, average(a$persistence))
    state$q <- a$q
    state$m <- a$m
    q <- average(a$q)
    out$occupancy[, i] <- q
    survey <- 1 - (1 - state$p)^V[, i]
    out$detection[, i] <- average(a$q * survey)
    missed <- negative * a$colonisation + missed * state$s * S[, i] * (1 - a$colonisation)
    out$new_detection[, i] <- average(missed * survey)
    out$occupancy_sd[, i] <- sqrt(average((a$q - q)^2))
    if (object$counts) {
      out$abundance_index[, i] <- average(a$q * a$m)
      out$expected_count[, i] <- average(a$q * a$m * state$p)
    }
  }
  out
}
