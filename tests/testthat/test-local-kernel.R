# Build individual component tails independently of the package knot tables.
lk_width <- function(x, multiplier) {
  ord <- sort(x)
  n <- length(ord)
  span <- ceiling(sqrt(n))
  vapply(x, function(value) {
    ranks <- which(ord == value)
    mid <- mean(range(ranks))
    lo <- max(1, floor(mid - span))
    hi <- min(n, ceiling(mid + span))
    min(.9, max(.02, multiplier * (ord[hi] - ord[lo]) / (2 * value)))
  }, numeric(1))
}

lk_components <- function(center, weight, bandwidth, shape) {
  lo <- center * (1 - bandwidth)
  hi <- center * (1 + bandwidth)
  p <- sum(weight)
  mu <- sum(center * weight) / p
  list(knots = c(lo, hi),
       uniform = function(y) Reduce(`+`, lapply(seq_along(center), function(i) {
         weight[i] * stats::punif(y, lo[i], hi[i], lower.tail = FALSE)
       })),
       gamma = function(y) p * stats::pgamma(y, shape, scale = mu / shape, lower.tail = FALSE))
}

lk_integrate <- function(fun, knots, upper = Inf) {
  breaks <- sort(unique(c(0, knots[knots > 0 & knots < upper], upper)))
  sum(vapply(seq_len(length(breaks) - 1L), function(i) {
    stats::integrate(fun, breaks[i], breaks[i + 1L],
                     rel.tol = 1e-9, abs.tol = 1e-11)$value
  }, numeric(1)))
}

test_that("local widths use midranks, adapt to both tails and preserve ties", {
  x <- c(.015, 2, .2, 1, 1, 1, .3, 9, 10, 11, .2, 3, 7, 4, 6, 8, 5)
  for (b in c(.5, 1, 2)) {
    ref <- lk_width(x, b)
    expect_equal(.local_width(x, b), ref)
    expect_equal(.local_width(x * 1e-6, b), ref)
    expect_equal(.local_width(rev(x), b), rev(ref))
    expect_equal(length(unique(ref[x == .2])), 1L)
    expect_equal(ref[1], .9)
  }
  expect_equal(.local_width(2, .5), .02)
  expect_equal(.local_width(rep(2, 8), 2), rep(.02, 8))
  expect_equal(.local_width(seq(1, 1.001, length.out = 9), 1), rep(.02, 9))
})

test_that("crossing intervals and coincident endpoints integrate to the direct mixture", {
  w <- c(.06, .23, .21, .12, .16, .22)
  x <- c(.5, 2, 1, 1, .5, 1.4)
  x <- x / sum(w * x)
  h <- c(.1, .8, .55, .08, .1, .9)
  expect_true(is.unsorted((x * (1 - h))[order(x)]))
  f <- lk_components(x, w, h, .75)
  tab <- .transfer_local(x, w, h)
  expect_true(all(diff(tab$knots) > 0))
  expect_true(all(diff(tab$survival) <= 0))
  y <- sort(c(0, f$knots, .1, 1, 3, Inf))
  expect_equal(.transfer_piece(y, tab), f$uniform(y), tolerance = 1e-11)
  area <- vapply(y, function(z) lk_integrate(f$uniform, f$knots, z), numeric(1))
  expect_equal(.transfer_piece(y, tab, TRUE), area, tolerance = 1e-10)
  expect_equal(tail(area, 1), 1)
  expect_equal(tab$c0, lk_integrate(function(z) f$uniform(z)^2, f$knots))
  expect_equal(tab$second, lk_integrate(function(z) 2 * z * f$uniform(z), f$knots))
  expect_equal(.transfer_cross(x, w, h, .75),
               lk_integrate(function(z) f$uniform(z) * f$gamma(z), f$knots))
  # The original scalar-width path and a vector of equal widths agree.
  legacy <- .transfer_local(x, w, .4)
  equal <- .transfer_local(x, w, rep(.4, length(x)))
  expect_equal(.transfer_piece(y, legacy), .transfer_piece(y, equal), tolerance = 1e-10)
  expect_equal(legacy$c0, equal$c0)
  expect_equal(legacy$second, equal$second)
})

# Evaluate the actual, unstandardized loss. Every held-out observation has
# equal weight even when fold sizes or the observation durations differ.
lk_loss <- function(train_speed, w, observed, scale, k, multiplier, a) {
  pos <- train_speed > 0
  if (!any(pos)) return(rep(observed, 4))
  center <- train_speed[pos] * scale
  f <- lk_components(center, w[pos], lk_width(center, multiplier), k)
  vapply(c(0, 1, .5, a), function(share) {
    lk_integrate(function(z) {
      ((1 - share) * f$gamma(z) + share * f$uniform(z) - (z < observed))^2
    }, c(f$knots, observed))
  }, numeric(1))
}

lk_check_cv <- function(s, d, duration, groups, trains, tests, weights) {
  cv <- s$fit$cv
  p <- s$parameters
  count <- sum(lengths(tests))
  lambda <- sqrt(sum(tapply(weights(seq_along(d)), groups, sum)^2))
  expect_equal(s$fit$validated, count)
  expect_equal(s$fit$penalty, lambda)
  expect_equal(s$fit$effective_groups, 1 / lambda^2)
  expect_equal(cv$width, c(.5, 1, 2))
  for (j in seq_len(nrow(cv))) {
    score <- Reduce(`+`, lapply(seq_along(tests), function(b) {
      tr <- trains[[b]]
      speeds <- d[tr] / duration[tr]^p$power
      rowSums(vapply(tests[[b]], function(i) {
        lk_loss(speeds, weights(tr), d[i], duration[i]^p$power,
                p$shape, cv$width[j], cv$share[j])
      }, numeric(4)))
    })) / count
    # Infer the quadratic from three numerical CRPS evaluations.
    C <- 2 * (score[1] + score[2] - 2 * score[3])
    B <- (score[1] - score[2] + C) / 2
    share <- (min(1, max(0, B / C)) + lambda / 2) / (1 + lambda)
    bound <- (1 + 2 * lambda) * C * (share - .5)^2
    expect_equal(cv$separation[j], C, tolerance = 1e-7)
    expect_equal(cv$alignment[j], B, tolerance = 1e-7)
    expect_equal(cv$share[j], share, tolerance = 1e-7)
    expect_equal(cv$lower[j], bound, tolerance = 1e-7)
    expect_equal(cv$gain[j], score[3] - score[4], tolerance = 1e-7)
    expect_gte(score[3] - score[4] + 1e-9, bound)
    expect_equal(cv$objective[j], score[1] - score[4] - lambda * C * (share - .5)^2,
                 tolerance = 1e-7)
  }
  expect_equal(s$fit$selected, which.max(cv$objective))
  expect_equal(p$bandwidth, cv$width[s$fit$selected])
  expect_equal(p$share, cv$share[s$fit$selected])
}

test_that("grouped CV compares each width to its own equal mixture", {
  speed <- c(.5, 1, 1, 4, 0, 1, 4, .5, 1, 4)
  duration <- rep(c(1, 4), 5)
  d <- speed * sqrt(duration)
  g <- rep(letters[1:3], c(4, 3, 3))
  s <- fit_local_kernel(d, duration, g, power = .5)
  expect_identical(s$kernel, "local")
  expect_s3_class(s, "dispersal_kernel_spec")
  expect_false(s$fit$forward)
  lk_check_cv(s, d, duration, g, list(5:10, c(1:4, 8:10), 1:7),
              list(1:4, 5:7, 8:10), function(i) rep(1 / length(i), length(i)))
  original <- fit_transfer_kernel(d, duration, g, power = .5)
  expect_identical(original$kernel, "transfer")
  expect_equal(original$parameters$shape, s$parameters$shape)
  expect_equal(original$annual_mean, s$annual_mean)
  expect_equal(original$parameters$positive, s$parameters$positive)
  expect_equal(original$fit$cv$width, c(.1, .3, .6, .9))
  scaled <- fit_local_kernel(d * 1000, duration, g, power = .5)
  expect_equal(scaled$fit$cv$share, s$fit$cv$share, tolerance = 1e-6)
  expect_equal(scaled$fit$cv$gain / 1000, s$fit$cv$gain, tolerance = 1e-6)
  expect_equal(kernel_survival(1000 * d, scaled, 3), kernel_survival(d, s, 3),
               tolerance = 1e-6)
})

test_that("forward CV recomputes ranks and recency only on unlinked earlier data", {
  years <- c(2001, 2001, 2004, 2006, 2006, 2010, 2011, 2020)
  group <- c(1, 2, 3, 2, 4, 5, 1, 6)
  duration <- c(2, 3, 1, 4, 1, 2, 3, 4)
  d <- c(.7, 0, .5, .8, 1, 0, .6, 1.6) * duration
  s <- fit_local_kernel(d, duration, group, years)
  weights <- function(id) {
    labels <- sort(unique(years[id]), decreasing = TRUE)
    age <- match(years[id], labels) - 1L
    factor <- .5^(age / max(2, sqrt(length(labels))))
    (.5 / length(id)) + .5 * factor / sum(factor)
  }
  w <- weights(1:8)
  expect_true(s$fit$forward && s$fit$recent)
  expect_equal(s$parameters$zero, sum(w[d == 0]))
  expect_equal(s$parameters$positive, sum(w[d > 0]))
  expect_equal(s$annual_mean, sum(w * d / duration))
  lk_check_cv(s, d, duration, years, list(c(1, 3), 1:5, 2:6, 1:7),
              list(4:5, 6, 7, 8), weights)
  ordinary <- fit_local_kernel(d, duration, group, years, recent = FALSE)
  expect_true(ordinary$fit$forward && !ordinary$fit$recent)
  expect_equal(ordinary$annual_mean, mean(d / duration))
  expect_equal(ordinary$parameters$zero, .25)
  expect_equal(ordinary$fit$validated, s$fit$validated)
  # Forecast interval is separate from the chronology of data collection.
  pos <- d > 0
  mu <- d[pos] / duration[pos]
  h <- lk_width(mu, s$parameters$bandwidth)
  expect_equal(s$parameters$relative_width, range(h))
  law <- lk_components(mu, w[pos], h, s$parameters$shape)
  a <- s$parameters$share
  surv <- function(y) a * law$uniform(y) + (1 - a) * law$gamma(y)
  expect_equal(lk_integrate(surv, law$knots), s$annual_mean)
  expect_equal(lk_integrate(function(y) 2 * y * surv(y), law$knots),
               s$annual$sd^2 + s$annual_mean^2, tolerance = 1e-8)
  y <- c(.01, .05, .9, 1.4, 6, 20)
  expect_equal(kernel_survival(4 * y, s, 4), surv(y), tolerance = 1e-10)
})

test_that("one group uses a neutral fallback while genuine zero folds stay in CV", {
  for (s in list(fit_local_kernel(7),
                 fit_local_kernel(c(0, 2, 2), group = rep("only", 3)),
                 fit_local_kernel(c(.1, .9, 1), year = rep(2021, 3)))) {
    expect_equal(s$fit$groups, 1)
    expect_equal(s$fit$validated, 0)
    expect_equal(s$parameters$share, .5)
    expect_equal(s$parameters$bandwidth, 1)
    expect_true(all(is.na(s$fit$cv[c("gain", "lower", "objective")])))
  }
  all_zero <- fit_local_kernel(c(0, 0, 2, 4), year = c(2, 2, 6, 6))
  expect_equal(all_zero$fit$validated, 2)
  expect_equal(all_zero$fit$cv$share, rep(.5, 3))
  expect_equal(all_zero$fit$cv$separation, rep(0, 3))
  expect_equal(all_zero$fit$cv$gain, rep(0, 3))
  expect_equal(all_zero$fit$cv$lower, rep(0, 3))
  expect_equal(all_zero$parameters$shape, 1)
  some_zero <- fit_local_kernel(c(0, 0, 3), group = c("a", "a", "b"))
  expect_equal(some_zero$fit$validated, 3)
  expect_equal(some_zero$parameters$relative_width, c(.02, .02))
  expect_true(all(is.finite(as.matrix(some_zero$fit$cv))))
  skipped <- fit_local_kernel(1:4, group = c(1, 1, 2, 2), year = c(1, 2, 3, 3))
  expect_equal(skipped$fit$validated, 2)
  expect_error(fit_local_kernel(1:4, group = rep("same", 4), year = 1:4), "earlier|linked")
})

test_that("both clipping limits shrink towards one half and can bind strictly", {
  high <- fit_local_kernel(rep(3, 6))
  low <- fit_local_kernel(c(.2, .7, 1, 2, 5, 4))
  expect_true(all(high$fit$cv$alignment > high$fit$cv$separation))
  expect_true(all(low$fit$cv$alignment < 0))
  for (s in list(low, high)) {
    cv <- s$fit$cv
    margin <- s$fit$penalty / (2 * (1 + s$fit$penalty))
    expect_equal(abs(cv$share - .5), rep(.5 - margin, 3))
    expect_true(all(cv$gain > cv$lower))
    expect_true(all(cv$lower > 0))
  }
  # The certificate compares with a fixed equal mixture, not pure Gamma.
  expect_true(all(2 * low$fit$cv$alignment -
                    low$fit$cv$share * low$fit$cv$separation < 0))
})

test_that("quantiles handle the jump at zero, small tails and nonlinear windows", {
  x <- c(rep(0, 6), .25, .7, 1, 3)
  s <- fit_local_kernel(x, power = .5)
  expect_equal(s$parameters$positive, .4)
  expect_equal(s$parameters$zero, .6)
  expect_equal(s$annual$median, 0)
  expect_equal(.spec_cdf(s)(c(-2, 0, Inf, NA)), c(0, .6, 1, NA))
  expect_equal(.spec_q(s)(c(0, .4, .6, 1)), c(0, 0, 0, Inf))
  k <- multi_year_kernel(s, 9)
  expect_identical(k$method, "exact")
  expect_error(multi_year_kernel(s, 9, method = "fft"), "FFT")
  expect_equal(k$quantile(c(1, .8, .4, 0, NA)), c(0, 0, 0, Inf, NA))
  expect_true(all(is.nan(k$quantile(c(-1, 2)))))
  q <- c(.399, .32, .2, .1, .01, 1e-8, 1e-30)
  z <- k$quantile(q)
  expect_true(all(diff(z) > 0) && all(z > 0))
  expect_equal(k$survival_fn(z) / q, rep(1, length(q)), tolerance = 1e-8)
  expect_equal(z[1:5], 3 * .spec_q(s)(1 - q[1:5]), tolerance = 1e-8)
  expect_equal(z[4:5], 3 * c(s$annual$q90, s$annual$q99))
  y <- c(0, 1e-7, .7, 1, 30, 100, NA, Inf)
  ref <- k$survival_fn(y)
  expect_equal(ref[c(1, 7, 8)], c(1, NA, 0))
  expect_equal(k$survival_fn(matrix(y, 2)), matrix(ref, 2))
  expect_equal(k$survival_bounds(y), cbind(lower = ref, upper = ref))
  expect_true(all(diff(ref[1:6]) < 0))
})

test_that("raster occupancy respects local quantiles and zero reach at the atom", {
  s <- fit_local_kernel(c(rep(0, 6), .25, .7, 1, 3), power = .5)
  grid <- terra::rast(nrows = 1, ncols = 7, xmin = 0, xmax = 7000,
                      ymin = 0, ymax = 1000, crs = "EPSG:3857", vals = 1)
  origin <- terra::setValues(grid, c(1, rep(0, 6)))
  for (gate in c(.4, .1)) {
    expected <- as.numeric(kernel_survival(0:6, s, 9) >= gate)
    if (gate == .4) expect_equal(expected, c(1, rep(0, 6)))
    if (gate == .1) expect_equal(expected, c(rep(1, 5), 0, 0))
    for (mode in c("binary", "continuous")) {
      sim <- dispersal_series(c(grid, grid), c(0, 9), origin, kernel = s,
                              binary_threshold = gate, suitability_mode = mode)
      expect_equal(as.vector(sim$binary[[2]]), expected)
    }
    frontier <- dispersal_frontier(c(grid, grid), c(0, 9), origin, kernel = s,
                                    reach_threshold = gate)
    expect_equal(as.vector(frontier$occupancy_probability), expected)
    if (gate == .4) expect_equal(as.vector(frontier$critical_rate), c(0, rep(Inf, 6)))
    dist <- dispersal_diagnostics(origin, grid, spec = s, elapsed_years = 9,
                                  reach_probabilities = gate)
    expect_equal(dist$reach_distance[[1]], multi_year_kernel(s, 9)$quantile(gate))
  }
})

test_that("shared validation rejects invalid values and handles bounded exponents", {
  for (f in list(fit_transfer_kernel, fit_local_kernel)) {
    for (bad in list(NULL, numeric(), c(0, 0), c(NA, 1), c(1, Inf), -1, matrix(1:3)))
      expect_error(f(bad), "distance")
    for (bad in list(0, c(1, 2), 1.5, Inf, NA_real_, matrix(1)))
      expect_error(f(1:3, elapsed_years = bad), "elapsed_years")
    for (bad in list(c("a", "", "b"), c(1, NA, 3), 1:2, matrix(1:3)))
      expect_error(f(1:3, group = bad), "group")
    for (bad in list(NA_real_, c(1, 2, Inf), letters[1:3], matrix(1:3)))
      expect_error(f(1:3, year = bad), "year")
    expect_error(f(1:3, recent = TRUE), "recent|year")
    expect_error(f(1:3, year = 1:3, recent = NA), "recent")
    for (bad in list(-.1, 2.1, Inf, NA_real_, "auto", c(1, 2)))
      expect_error(f(1:3, power = bad), "power")
    expect_error(f(c(1e-310, 2, 3)), "numerical range")
    expect_equal(f(c(1, 1e6), c(1, 10), power = "estimate")$parameters$power, 2)
    expect_equal(f(c(1e6, 1), c(1, 10), power = "estimate")$parameters$power, 0)
    expect_equal(f(1:3, 2, power = "estimate")$parameters$power, .75)
  }
})
