# Run from repository root. Fixed examples only. No study data are loaded.
local({
  for (name in c("arrival", "speed_kernel", "transfer_kernel", "transport_kernel", "block_kernel"))
    sys.source(file.path("R", paste0(name, ".R")), envir = environment())

  x <- c(0, .014, .07, .3, .42, .45, 2.7, 0, .09, .1, .14, .2, .21, 4.3,
         0, .1, .3, .32, .32, .55, 1.7, 0, .01, .16, .3, .32, .5, 2.2)
  year <- rep(2011:2014, each = 7)
  grp <- rep(1:8, length.out = length(x))
  tt <- rep(1:4, length.out = length(x))
  # Fixed design knots. Integrate actual tail functions without using H, M, or Gamma CRPS.
  u <- sort(c((0:32) / 32, .99, .998))
  b <- diff(u)
  integrate_parts <- function(f, cuts) {
    vapply(seq_len(length(cuts) - 1L), function(i) {
      integrate(f, cuts[i], cuts[i + 1L], abs.tol = 2e-12, rel.tol = 1e-10,
                subdivisions = 400L)$value
    }, numeric(1))
  }
  area <- function(f, cuts) sum(integrate_parts(f, cuts))
  tails <- function(shape, w) {
    q <- qgamma(u, shape, scale = 1 / shape)
    base <- function(z) pgamma(z, shape, scale = 1 / shape, lower.tail = FALSE)
    # Linear combination of conditional Gamma tails, including signed coefficients.
    tail_for <- function(a) {
      map <- approxfun(rev(1 - u), c(0, cumsum(rev(a))), rule = 2)
      function(z) map(base(z))
    }
    list(q = q, base = base, fit = tail_for(w), tail_for = tail_for)
  }
  obs_weights <- function(yr, n) {
    if (is.null(yr)) return(rep(1 / n, n))
    age <- length(unique(yr)) - match(yr, sort(unique(yr)))
    a <- exp(-log(2) * age / max(2, sqrt(length(unique(yr)))))
    (a / sum(a) + 1 / n) / 2
  }
  compare <- function(spec, train, yr = NULL) {
    pa <- spec$parameters
    p <- pa$positive
    wt <- obs_weights(yr, length(train))
    r <- sum(wt * train)
    f <- tails(pa$shape, pa$weights)
    CDF <- attr(spec, "annual_cdf")
    Q <- attr(spec, "annual_q")
    stopifnot(identical(pa$basis$u, u), min(pa$weights / b) >= .01 - 1e-9,
              abs(f$fit(0) - 1) < 1e-12, abs(f$fit(Inf)) < 1e-12,
              abs(sum(pa$weights) - 1) < 1e-10, abs(sum(wt[train > 0]) - p) < 1e-12,
              abs(r - spec$annual_mean) < 1e-12, abs(CDF(0) + p - 1) < 1e-12,
              CDF(0, FALSE) == 1, Q(p, FALSE) == 0)
    probs <- p * c(1e-6, .05, .6, .99)
    stopifnot(max(abs(CDF(Q(probs, FALSE), FALSE) - probs)) < 1e-9)
    conditional <- area(f$fit, f$q) * r / p
    mean_error <- abs(conditional - sum(wt * train) / sum(wt[train > 0]))
    # Integrate the squared CDF below an observation and squared survivor above it.
    times <- c(1, 4, 2, 1, 3, 1)
    y <- c(0, .001, .2, .4, 2, 25)
    window <- r * times^pa$power
    score <- transport_crps(spec, y, times)
    direct <- function(S) vapply(seq_along(y), function(i) {
      z <- y[i] * p / window[i]
      cuts <- sort(unique(c(f$q, z)))
      loss <- function(v) ifelse(v < z, (1 - p * S(v))^2, (p * S(v))^2)
      area(loss, cuts) * window[i] / p
    }, numeric(1))
    raw <- direct(f$base)
    fitted <- direct(f$fit)
    score_error <- max(abs(c(raw - score$gamma, fitted - score$transport,
                             raw - fitted - score$gain)))
    # Within a cell the difference of the two survivors has at most one sign change.
    # Locate roots numerically on the probability axis and integrate up to each extremum.
    ds <- function(z) f$fit(z) - f$base(z)
    a <- function(t) ds(qgamma(t, pa$shape, scale = 1 / pa$shape))
    roots <- numeric()
    for (i in seq_along(b)) {
      pair <- u[i + 0:1]
      if (prod(a(pair)) < 0)
        roots <- c(roots, uniroot(a, pair, tol = 1e-14)$root)
    }
    cuts <- sort(unique(c(f$q, qgamma(roots, pa$shape, scale = 1 / pa$shape))))
    start <- -p * area(function(z) ds(z) * (f$fit(z) + f$base(z)), f$q)
    gain <- start + 2 * c(0, cumsum(integrate_parts(ds, cuts)))
    bound_error <- max(abs(c(score$lower / window - min(gain),
                             score$upper / window - max(gain))))
    budget <- if (spec$fit$method == "peak") spec$fit$budget else .08
    stopifnot(mean_error < 1e-8, score_error < 1e-8, bound_error < 1e-8,
              min(gain) >= -budget - 1e-8)
    if (spec$fit$method == "peak")
      stopifnot(abs(start - min(gain)) < 1e-9, abs(start - tail(gain, 1)) < 1e-9)
    c(mean_error = mean_error, score_error = score_error, bound_error = bound_error,
      least_gain = min(gain), best_gain = max(gain))
  }

  static <- fit_block_kernel(x * tt^.75, tt, group = grp, power = .75)
  timed <- fit_block_kernel(x, year = year)
  peak <- fit_block_kernel(x, method = "peak")
  peak_small <- fit_block_kernel(x, method = "peak", budget = 1e-8)
  stress <- rep(c(rep(.001, 11), 10), 5)
  cap <- fit_block_kernel(stress)
  skew <- x
  skew[2:5] <- 0
  skew[22] <- .01
  skew_fit <- fit_block_kernel(skew, year = year)
  tight <- fit_block_kernel(rep(1, 40))
  stopifnot(static$parameters$power == .75,
            abs(skew_fit$parameters$positive - mean(skew > 0)) > .01,
            abs(tight$parameters$shape - 200) < 1e-6)
  report <- rbind(static = compare(static, x), timed = compare(timed, x, year),
                  peak = compare(peak, x), peak_small = compare(peak_small, x),
                  unequal_zero = compare(skew_fit, skew, year),
                  tight = compare(tight, rep(1, 40)),
                  spectral_cap = compare(cap, stress))
  stopifnot(abs(report["peak", "least_gain"] + .0002) < 1e-9,
            abs(report["peak_small", "least_gain"] + 1e-8) < 1e-10,
            report["spectral_cap", "least_gain"] < -.079)
  print(report, digits = 8)

  # One valid forward calibration fold: verify the moments and their group dispersion
  # directly from the full set of positive observations, using numerical integration.
  short <- 1:14
  s <- .transfer_setup(x[short], 1, NULL, year[short], TRUE, 1)
  one <- fit_block_kernel(x[short], year = year[short])
  h <- one$parameters$basis
  m <- .block_moments(s, TRUE, TRUE, h)
  wt <- obs_weights(year[short], length(short))
  keep <- x[short] > 0
  wt <- wt[keep] / sum(wt[keep])
  z <- x[short][keep] / sum(wt * x[short][keep])
  id <- year[short][keep]
  f <- tails(h$shape, b)
  empirical <- vapply(seq_along(b), function(i) {
    S <- f$tail_for(as.numeric(seq_along(b) == i))
    vapply(z, function(v) area(S, c(f$q[f$q < v], v)), numeric(1))
  }, numeric(length(z)))
  center <- colSums(wt * empirical)
  blocks <- split(seq_along(z), id)
  mass <- vapply(blocks, function(i) sum(wt[i]), numeric(1))
  error <- t(vapply(blocks, function(i) {
    colSums(wt[i] * sweep(empirical[i, , drop = FALSE], 2, center))
  }, numeric(length(b)))) / sqrt(1 - sum(mass^2))
  fallback_error <- max(abs(c(center - m$t, error - m$e, mass - m$g)))
  flat <- fit_block_kernel(x[1:7], year = year[1:7])
  grouped <- fit_block_kernel(x[1:7], group = 1:7)
  stopifnot(m$nf == 1L, m$n == 12L, fallback_error < 1e-8,
            one$fit$forward, length(one$fit$shrink) == 31L,
            max(abs(flat$parameters$weights - b)) < 1e-12,
            max(abs(grouped$parameters$weights - b)) > 1e-6,
            timed$fit$forward_groups == 3L, timed$fit$calibration_n == 18L)

  # Finite log-scale perturbation of Gamma bin masses. This is a tangent of the
  # binned reference. The final optimizer imposes just total mass and first moment.
  i <- 1:21
  sp <- fit_block_kernel(x[i], year = year[i])
  h <- sp$parameters$basis
  k <- h$shape
  f <- tails(k, sp$parameters$weights)
  pmass <- function(t) diff(pgamma(f$q, k, scale = exp(t) / k))
  eps <- 1e-5
  tangent <- (pmass(eps) - pmass(-eps)) / (2 * eps)
  tangent_error <- max(abs(tangent - diff(-dgamma(f$q, k + 1, rate = k))))
  Sd <- f$tail_for(tangent)
  delta <- function(z) f$fit(z) - f$base(z)
  cos_after <- area(function(z) delta(z) * Sd(z), f$q) /
    sqrt(area(function(z) delta(z)^2, f$q) * area(function(z) Sd(z)^2, f$q))
  # Probe the actual response to a pure scale perturbation without replicating the QR step.
  test_target <- function(eps) {
    S <- f$tail_for(b + eps * tangent)
    vapply(seq_along(b), function(j) {
      Sj <- f$tail_for(as.numeric(seq_along(b) == j))
      area(function(z) S(z) * Sj(z), f$q)
    }, numeric(1))
  }
  probe <- function(forward) {
    obj <- list(t = test_target(.01), e = matrix(0, 1, length(b)), ne = 5, n = 20)
    max(abs(.block_spectral(h, obj, forward)$w - b))
  }
  response <- c(timed = probe(TRUE), static = probe(FALSE))
  stopifnot(tangent_error < 1e-8, response["timed"] < 1e-8,
            response["static"] > 1e-7, is.finite(cos_after))
  print(c(fallback_error = fallback_error, tangent_error = tangent_error,
          response, final_cosine = cos_after), digits = 8)
})
