# Use individual observations, including repeated speeds, to reconstruct the
# smoothed tail independently of how the package stores mixture components.
adaptive_tail_oracle <- function(speed, h) {
  centers <- speed[speed > 0]
  function(x) {
    z <- outer(log(pmax(0, x)), log(centers) - h^2 / 2, "-") / h
    p <- rowSums(stats::pnorm(z, lower.tail = FALSE)) / length(speed)
    p[which(x <= 0)] <- 1
    p
  }
}

# Quadrature for a training sample's curve evaluated against a held-out
# empirical distribution. Split at each jump and each positive component.
adaptive_integrals <- function(train, test, h) {
  s <- adaptive_tail_oracle(train, h)
  breaks <- sort(unique(c(0, train, test, Inf)))
  left <- head(breaks, -1)
  right <- tail(breaks, -1)
  sq <- vapply(seq_along(left), function(i) {
    q <- mean(test > left[i])
    stats::integrate(function(x) (s(x) - q)^2, left[i], right[i],
                     rel.tol = 1e-8, abs.tol = 1e-10)$value
  }, numeric(1))
  # Mean Brier loss = squared deviation from empirical survival + q(1-q).
  q <- vapply(left[is.finite(right)], function(v) mean(test > v), numeric(1))
  inherent <- sum(diff(breaks)[is.finite(right)] * q * (1 - q))
  c(crps = sum(sq) + inherent, deviation = sum(sq))
}

test_that("the adaptive kernel preserves individual weights, zero mass and mean speed", {
  v <- c(0, 0, 0.2, 0.3, 0.3, 0.7, 1.4, 2, 2.5, 3)
  years <- rep(c(1, 3, 2, 5, 4), 2)
  s <- fit_adaptive_kernel(v * years, elapsed_years = years)
  expect_s3_class(s, "dispersal_kernel_spec")
  expect_identical(s$kernel, "adaptive")
  expect_equal(s$fit$n, length(v))
  expect_equal(s$annual_mean, mean(v))
  expect_equal(s$annual$mean, mean(v))
  p <- s$parameters
  expect_true(is.finite(p$bandwidth) && p$bandwidth > 0)
  expect_equal(p$zero, mean(v == 0))
  expect_true(all(p$weight >= 0) && all(p$center > 0))
  expect_equal(sum(p$weight) + p$zero, 1)
  expect_equal(sum(p$weight * p$center), 1)
  expect_equal(s$annual$sd^2, mean(v^2) * exp(p$bandwidth^2) - mean(v)^2)
  x <- c(0, 1e-12, 0.1, 0.3, 1, 2, 5, 30, Inf, NA_real_)
  tail <- adaptive_tail_oracle(v, p$bandwidth)
  expect_equal(kernel_survival(x, s, 1), tail(x), tolerance = 1e-12)
  k <- multi_year_kernel(s, 4, method = "exact")
  expect_equal(k$survival_fn(x), tail(x / 4), tolerance = 1e-12)
  expect_equal(k$survival_bounds(x), cbind(lower = tail(x / 4), upper = tail(x / 4)))
  expect_equal(k$survival_fn(c(0, 1e-12)), c(1, 0.8))
  expect_error(multi_year_kernel(s, 4, method = "fft"), "FFT|fft")
})

test_that("adaptive quantiles handle the jump at zero and scale with window length", {
  v <- c(rep(0, 6), 0.5, 1, 2, 5)
  s <- fit_adaptive_kernel(v)
  q <- multi_year_kernel(s, 1)$quantile
  expect_equal(q(c(0, 0.4, 0.6, 1, NA_real_)), c(Inf, 0, 0, 0, NA_real_))
  expect_equal(s$annual$median, 0)
  expect_equal(s$annual$q10, 0)
  p <- c(0.39, 0.2, 0.1, 0.01, 1e-6)
  x <- q(p)
  expect_true(all(x > 0) && all(diff(x) > 0))
  tail <- adaptive_tail_oracle(v, s$parameters$bandwidth)
  expect_equal(tail(x), p, tolerance = 1e-8)
  expect_equal(multi_year_kernel(s, 5)$quantile(p), 5 * x, tolerance = 1e-8)
  expect_equal(c(s$annual$q90, s$annual$q99), q(c(0.1, 0.01)), tolerance = 1e-8)
})

test_that("group CV holds out every group and weights each validation individual equally", {
  v <- c(0, 0.4, 0.4, 1.1, 1.4, 2.8, 3.4, 4.5, 6)
  group <- c("a", "b", "a", "c", "c", "a", "b", "a", "a")
  s <- fit_adaptive_kernel(v, group = group)
  cv <- s$fit$cv
  expect_true(all(c("bandwidth", "crps", "deviation", "eligible") %in% names(cv)))
  expect_true(any(cv$eligible))
  train <- vapply(cv$bandwidth, function(h) adaptive_integrals(v, v, h), numeric(2))
  heldout <- vapply(cv$bandwidth, function(h) {
    sum(vapply(unique(group), function(g) {
      test <- group == g
      sum(test) * adaptive_integrals(v[!test], v[test], h)[["crps"]]
    }, numeric(1))) / length(v)
  }, numeric(1))
  expect_equal(cv$crps, heldout, tolerance = 1e-7)
  expect_equal(cv$deviation, unname(train[2, ]), tolerance = 1e-7)
  j <- match(s$parameters$bandwidth, cv$bandwidth)
  expect_true(cv$eligible[j])
  expect_equal(cv$crps[j], min(cv$crps[cv$eligible]), tolerance = 1e-8)
  expect_equal(unname(s$fit$crps), unname(train[1, j]), tolerance = 1e-7)
  expect_equal(s$fit$deviation, unname(train[2, j]), tolerance = 1e-7)
  mass <- sum((table(group) / length(v))^2)
  expect_equal(s$fit$effective_groups, 1 / mass)
  expect_equal(s$fit$limit, mean(v) * mass / 4)
  expect_lte(s$fit$deviation, s$fit$limit + 1e-9)
})

test_that("one group uses the minimum bandwidth and has no out-of-group score", {
  s <- fit_adaptive_kernel(c(0, 0, 2, 2), group = rep("one", 4))
  expect_equal(s$parameters$bandwidth, min(s$fit$cv$bandwidth))
  expect_true(all(is.na(s$fit$cv$crps)))
  expect_true(is.finite(s$fit$crps))
  # If only one group contains positive speeds, one training fold is all zero.
  z <- fit_adaptive_kernel(c(0, 0, 2, 2), group = c("a", "a", "b", "b"))
  expect_true(all(is.finite(z$fit$cv$crps)))
  held <- adaptive_integrals(c(2, 2), c(0, 0), z$parameters$bandwidth)[["crps"]]
  expect_equal(z$fit$cv$crps[z$fit$selected], (held + 2) / 2, tolerance = 1e-7)
})

test_that("at the moving fraction, raster, diagnostics and frontier retain only the source", {
  grid <- terra::rast(nrows = 1, ncols = 3, xmin = 0, xmax = 3000,
                      ymin = 0, ymax = 1000, crs = "EPSG:3857", vals = 1)
  source <- terra::setValues(grid, c(1, 0, 0))
  # 1 - 0.7 can exceed 0.3 by a floating point unit. An upper tail may
  # also round to the full moving fraction on nearby, positive-distance cells.
  for (m in c(5L, 3L)) {
    s <- fit_adaptive_kernel(c(rep(0, 10 - m), rep(2, m)))
    gate <- m / 10
    expect_equal(multi_year_kernel(s, 1)$quantile(gate), 0)
    diag <- dispersal_diagnostics(source, grid, spec = s, elapsed_years = 1,
                                  reach_probabilities = gate)
    expect_equal(diag$reach_distance[[1]], 0)
    expect_equal(diag$fraction_reachable[[1]], 0)
    for (mode in c("binary", "continuous")) {
      sim <- dispersal_series(c(grid, grid), 0:1, source, kernel = s,
                              binary_threshold = gate, suitability_mode = mode)
      expect_equal(as.vector(sim$binary[[2]]), c(1, 0, 0))
    }
    f <- dispersal_frontier(c(grid, grid), 0:1, source, kernel = s, reach_threshold = gate)
    expect_equal(as.vector(f$occupancy_probability), c(1, 0, 0))
    expect_equal(as.vector(f$critical_rate), c(0, Inf, Inf))
    expect_equal(f$stats$occupied_at_rate, 1)
  }
})

test_that("changing units preserves bandwidth and scales losses linearly", {
  v <- c(0, 0.1, 0.3, 1, 1, 2, 2.5, 3.4, 5)
  g <- rep(1:3, each = 3)
  a <- fit_adaptive_kernel(v, group = g)
  b <- fit_adaptive_kernel(v * 4000, elapsed_years = 4, group = g)
  expect_equal(b$parameters, a$parameters, tolerance = 1e-8)
  expect_equal(b$fit$crps, 1000 * a$fit$crps, tolerance = 1e-8)
  expect_equal(b$fit$deviation, 1000 * a$fit$deviation, tolerance = 1e-8)
  expect_equal(b$fit$limit, 1000 * a$fit$limit, tolerance = 1e-8)
  expect_equal(kernel_survival(1000 * v, b, 5), kernel_survival(v, a, 5), tolerance = 1e-8)
})

test_that("invalid adaptive distances, windows and groups are rejected", {
  v <- 1:10
  for (x in list(numeric(), rep(0, 10), c(v, NA), c(v, Inf), c(v, -1), matrix(v))) {
    expect_error(fit_adaptive_kernel(x), "distance")
  }
  for (t in list(0, -1, 1.5, Inf, NA_real_, 1:3, matrix(v))) {
    expect_error(fit_adaptive_kernel(v, elapsed_years = t), "elapsed_years")
  }
  for (g in list(1:2, c(1:9, NA), matrix(v))) {
    expect_error(fit_adaptive_kernel(v, group = g), "group")
  }
})
