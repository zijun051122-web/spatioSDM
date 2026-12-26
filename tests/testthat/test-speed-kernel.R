# Independent oracles for a speed V drawn once per trajectory: D(t) = t V.
speed_tail_oracle <- function(d, spec, years = 1) {
  p <- spec$parameters
  scale <- years * spec$annual_mean * p$relative_mean / p$shape
  vapply(d, function(x) {
    sum(p$weight * stats::pgamma(x, p$shape, scale = scale, lower.tail = FALSE))
  }, numeric(1))
}

# Integrate both sides of each observation separately. The jump in the
# empirical CDF is then an endpoint rather than an interior discontinuity.
speed_crps_integral <- function(y, survival) {
  integrate_loss <- function(f, lo, hi) {
    if (lo == hi) return(0)
    stats::integrate(f, lo, hi, rel.tol = 1e-9, abs.tol = 1e-10)$value
  }
  mean(vapply(y, function(z) {
    integrate_loss(function(x) (1 - survival(x))^2, 0, z) +
      integrate_loss(function(x) survival(x)^2, z, Inf)
  }, numeric(1)))
}

test_that("the fitted mixture preserves mean speed including zero observations", {
  v <- c(0, 0.1, 0.2, 0.5, 1, 1.1, 1.2, 1.3, 2.7, 7)
  years <- rep(c(1, 4, 2, 7, 3), 2)
  spec <- fit_speed_kernel(v * years, elapsed_years = years)
  expect_s3_class(spec, "dispersal_kernel_spec")
  expect_identical(spec$kernel, "speed-mixture")
  expect_equal(spec$fit$n, length(v))
  expect_equal(spec$annual_mean, mean(v), tolerance = 1e-12)
  expect_equal(spec$annual$mean, mean(v), tolerance = 1e-12)
  p <- spec$parameters
  expect_length(p$relative_mean, length(p$weight))
  expect_length(p$shape, length(p$weight))
  expect_true(all(is.finite(p$shape) & p$shape > 0))
  expect_true(all(is.finite(p$relative_mean) & p$relative_mean > 0))
  expect_true(all(is.finite(p$weight) & p$weight >= 0))
  expect_equal(sum(p$weight), 1, tolerance = 1e-10)
  expect_equal(sum(p$weight * p$relative_mean), 1, tolerance = 1e-10)
  second <- sum(p$weight * (mean(v) * p$relative_mean)^2 * (1 + 1 / p$shape))
  expect_equal(spec$annual$sd^2, second - mean(v)^2, tolerance = 1e-9)
  k <- multi_year_kernel(spec, 7)
  expect_equal(stats::integrate(k$survival_fn, 0, Inf, rel.tol = 1e-8)$value,
               7 * mean(v), tolerance = 1e-7)
  expect_equal(spec$fit$crps, speed_crps_integral(v, function(x) speed_tail_oracle(x, spec)),
               tolerance = 1e-8)
})

test_that("persistent speeds scale total distance without an IID convolution", {
  spec <- fit_speed_kernel(c(0, 0.2, 0.5, 1, 1, 1.2, 1.5, 1.6, 2, 2.1, 4, 20))
  d <- c(0, 0.1, 1, 5, 40, 300, Inf, NA_real_)
  ref <- speed_tail_oracle(d, spec, 5)
  k <- multi_year_kernel(spec, 5, method = "exact")
  expect_identical(k$method, "exact")
  expect_equal(kernel_survival(d, spec, 5), ref, tolerance = 1e-12)
  expect_equal(k$survival_fn(d), kernel_survival(d / 5, spec, 1), tolerance = 1e-12)
  expect_equal(k$survival_bounds(d), cbind(lower = ref, upper = ref), tolerance = 1e-12)
  expect_error(multi_year_kernel(spec, 5, method = "fft"), "FFT|fft")
})

test_that("quantiles invert the upper tail and use the annual reporting convention", {
  spec <- fit_speed_kernel(c(0.1, 0.2, 0.4, 0.9, 1.2, 1.7, 1.7, 2, 4, 8))
  q <- multi_year_kernel(spec, 1)$quantile
  p <- c(0.99, 0.9, 0.5, 0.1, 0.01, 1e-6)
  x <- q(p)
  expect_true(all(diff(x) > 0))
  expect_equal(speed_tail_oracle(x, spec), p, tolerance = 1e-8)
  expect_equal(q(c(1, 0, NA_real_)), c(0, Inf, NA_real_))
  expect_equal(multi_year_kernel(spec, 8)$quantile(p), 8 * x, tolerance = 1e-8)
  a <- spec$annual
  expect_equal(c(a$q10, a$median, a$q50, a$q90, a$q99), q(c(0.9, 0.5, 0.5, 0.1, 0.01)),
               tolerance = 1e-8)
})

test_that("integrated training CRPS does not exceed the equal-mean exponential", {
  cases <- list(c(0, 0, 0.1, 0.2, 0.2, 0.4, 0.9, 1.1, 3.6, 8),
                rep(2, 12), stats::qexp((1:12 - 0.5) / 12))
  for (y in cases) {
    spec <- fit_speed_kernel(y)
    mix <- function(x) speed_tail_oracle(x, spec)
    fitted <- speed_crps_integral(y, mix)
    mu <- mean(y)
    base <- speed_crps_integral(y, function(x) exp(-x / mu))
    separation <- stats::integrate(function(x) (mix(x) - exp(-x / mu))^2, 0, Inf,
                                   rel.tol = 1e-9, abs.tol = 1e-10)$value
    fit <- spec$fit
    expect_equal(fit$penalty, 1 / sqrt(length(y)))
    expect_equal(fit$crps, fitted, tolerance = 1e-8)
    expect_equal(fit$exponential_crps, base, tolerance = 1e-8)
    expect_equal(fit$separation, separation, tolerance = 1e-8)
    expect_equal(base, mean(y - 1.5 * mu + 2 * mu * exp(-y / mu)), tolerance = 1e-8)
    expect_lte(fitted, base + 1e-7 * mu)
    expect_true(is.finite(fit$gap) && fit$gap >= 0 && fit$gap <= 1e-9)
    # The simplex certificate uses the normalized penalized objective.
    # Restore km before comparing with the integrated score improvement.
    bound <- (1 + 2 * fit$penalty) * separation - mu * (1 + fit$penalty) * fit$gap
    expect_gte(base - fitted, bound - 1e-8 * mu)
  }
})

test_that("increasing the penalty shrinks the distance to the reference curve", {
  y <- c(0, 0, 0.1, 0.2, 0.4, 1, 1.2, 1.4, 20, 35)
  path <- lapply(c(0, 0.25, 1, 4), function(p) fit_speed_kernel(y, penalty = p)$fit)
  divergence <- vapply(path, function(x) x$separation, numeric(1))
  score <- vapply(path, function(x) x$crps, numeric(1))
  expect_true(all(diff(divergence) <= 1e-8))
  expect_true(all(diff(score) >= -1e-8))
  expect_gt(divergence[1], divergence[4])
})

test_that("distance units and observation windows leave the fitted shape unchanged", {
  v <- c(0, 1, 2, 3, 4, 5, 6, 12, 15, 18, 20, 45)
  a <- fit_speed_kernel(v)
  b <- fit_speed_kernel(1000 * v)
  c4 <- fit_speed_kernel(4 * v, elapsed_years = 4)
  expect_equal(b$annual_mean, 1000 * a$annual_mean)
  expect_equal(b$parameters, a$parameters, tolerance = 1e-7)
  expect_equal(c4$parameters, a$parameters, tolerance = 1e-7)
  expect_equal(b$fit$crps, 1000 * a$fit$crps, tolerance = 1e-7)
  expect_equal(b$fit$separation, 1000 * a$fit$separation, tolerance = 1e-7)
  expect_equal(kernel_survival(1000 * v, b, 3), kernel_survival(v, a, 3),
               tolerance = 1e-7)
})

test_that("speed kernel fitting rejects invalid observations and controls", {
  y <- 1:10
  for (d in list(numeric(), rep(0, 10), c(y, -1), c(y, NA), c(y, Inf), "1", matrix(y))) {
    expect_error(fit_speed_kernel(d), "distance")
  }
  for (t in list(0, -1, 1.2, NA_real_, Inf, 1:3, matrix(y))) {
    expect_error(fit_speed_kernel(y, elapsed_years = t), "elapsed_years")
  }
  for (pen in list(-1, NA_real_, Inf, c(0.1, 0.2))) {
    expect_error(fit_speed_kernel(y, penalty = pen), "penalty")
  }
})

test_that("fitted speeds use the same threshold in raster projections and frontiers", {
  h <- terra::rast(nrows = 1, ncols = 7, xmin = 0, xmax = 7000,
                   ymin = 0, ymax = 1000, crs = "EPSG:3857", vals = 1)
  src <- terra::setValues(h, c(1, rep(0, 6)))
  spec <- fit_speed_kernel(c(.3, .7, .9, 1, 1.2, 2, 3))
  p <- kernel_survival(0:6, spec, 3)
  out <- dispersal_frontier(c(h,h), c(0,3), src, spec)
  projected <- dispersal_series(c(h,h), c(0,3), src, kernel = spec)
  expect_equal(as.numeric(terra::values(out$occupancy_probability[[1]])), as.numeric(p >= .5))
  expect_equal(projected$stats$NumberCells[2], sum(p >= .5))
  expect_equal(dispersal_diagnostics(src,h,spec = spec, elapsed_years = 3)$binary_saturation,
               all(p >= .5))
})
