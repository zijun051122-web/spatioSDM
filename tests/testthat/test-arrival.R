arrival_fixture <- function() {
  data.frame(distance = c(12, 24, 48, 96, 7, 28, 81, 22, 123, 78, 66, 30),
             time = c(1, 2, 5, 6, 3, 1, 3, 4, 7, 2, 5, 4),
             event = c(1, 1, 0, 0, 1, 0, 1, 1, 0, 0, 0, 1),
             species = factor(rep(c("A", "B", "C"), each = 4)),
             wood = rep(c(2, 7, 3), 4))
}

test_that("mixed reach agrees with the integrated Poisson count and one-year law", {
  # Given lambda, crossing d at step n means N(d) < n for a Poisson process.
  # Mixing its rate gives a negative binomial count with mean k*d/b.
  d <- c(0, 0.01, 1, 15, 30, 120, 1e6)
  n <- c(1, 3, 1, 2, 4, 12, 25)
  k <- 2.5
  b <- (k - 1) * 10
  ref <- stats::pnbinom(n - 1, size = k, mu = k * d / b)
  expect_equal(mixed_reach(d, n, 10, k), ref, tolerance = 1e-12)
  expect_equal(mixed_reach(d, 1, 10, k), (1 + d / b)^(-k), tolerance = 1e-12)
  expect_equal(mixed_reach(c(0, NA, Inf), 2, 10, k), c(1, NA, 0))
  expect_equal(log(mixed_reach(1e50, 1, 10, k)), -k * log1p(1e50 / b))
  expect_true(all(diff(mixed_reach(d, 3, 10, k)) <= 0))
  expect_true(all(diff(mixed_reach(rep(50, 20), 1:20, 10, k)) >= 0))
  # Concentrating the mixing distribution recovers the fixed-rate Gamma law.
  j <- d <= 120
  expect_equal(mixed_reach(d[j], n[j], 10, 1e8),
               stats::pgamma(d[j], n[j], scale = 10, lower.tail = FALSE),
               tolerance = 1e-6)
})

test_that("conditional detection loss has a stable analytic gradient", {
  eta <- c(-25, -7, 0, 1, log(55), -3, -0.1, 2)
  hits <- 1:5
  loss <- function(z) .arrival_loss(z, hits)$loss
  fd <- vapply(seq_along(eta), function(i) {
    h <- 1e-5 * (seq_along(eta) == i)
    (loss(eta + h) - loss(eta - h)) / 2e-5
  }, numeric(1))
  expect_equal(.arrival_loss(eta, hits)$score, fd, tolerance = 1e-7)
  extreme <- .arrival_loss(c(-1000, 1000, -1000), 1:2)
  expect_equal(extreme$loss, 1000)
  expect_equal(extreme$score, c(-1, 0, 0))
  expect_equal(.arrival_loss(log(38), 1)$loss / exp(-38), 1, tolerance = 1e-12)
  expect_equal(.arrival_loss(eta, integer())$loss, sum(exp(eta)))
})

# Reconstruct the likelihood from cumulative probabilities, without expanding
# the rows into risk years. A censoring at t contributes P(T > t), not P(T >= t).
arrival_objective <- function(fit, d) {
  f <- cbind(0, predict(fit, d, seq_len(max(d$time))))
  i <- seq_len(nrow(d))
  by_t <- f[cbind(i, 1 + d$time)]
  before_t <- f[cbind(i, d$time)]
  prob <- ifelse(d$event == 1, by_t - before_t, 1 - by_t)
  beta <- fit$coefficients
  w <- ifelse(startsWith(names(beta), "species."), fit$species_penalty, fit$penalty)
  w[names(beta) == "intercept"] <- 0
  -sum(log(prob)) + sum(w * beta^2) / 2
}

test_that("the fitted objective accounts for censoring and both penalties", {
  d <- arrival_fixture()
  fit <- fit_arrival(d, "wood", penalty = 0.65, species_penalty = 1.8)
  expect_s3_class(fit, "spatioSDM_arrival")
  expect_equal(fit$events, sum(d$event))
  expect_equal(fit$objective, arrival_objective(fit, d), tolerance = 1e-9)
  # Check stationarity, projecting the gradient at active lower bounds.
  b <- fit$coefficients
  value <- function(beta) {
    fit$coefficients <- beta
    arrival_objective(fit, d)
  }
  gradient <- vapply(seq_along(b), function(i) {
    h <- 1e-5 * (seq_along(b) == i)
    (value(b + h) - value(b - h)) / 2e-5
  }, numeric(1))
  bound <- startsWith(names(b), "reach.") & b < 1e-7
  gradient[bound] <- pmin(0, gradient[bound])
  expect_lt(max(abs(gradient)), 1e-4)
})

test_that("nested distance terms cannot worsen the fitted penalized objective", {
  d <- arrival_fixture()
  models <- c("none", "exponential", "static", "mixed")
  obj <- vapply(models, function(m) fit_arrival(d, "wood", model = m)$objective,
                numeric(1))
  expect_true(all(diff(obj) <= 1e-7))
  # When all detections occur farther away, the constrained slope is zero.
  reverse <- data.frame(distance = 1:6, time = 1, event = rep(0:1, each = 3))
  flat <- fit_arrival(reverse, model = "exponential")
  expect_equal(unname(flat$coefficients["reach.linear"]), 0, tolerance = 1e-7)
  expect_equal(flat$objective, 6 * log(2), tolerance = 1e-7)
})

test_that("all models preserve distance and horizon order at fixed covariates", {
  d <- arrival_fixture()
  grid <- data.frame(distance = c(0, 15, 50, 120, 1e4), species = "A", wood = 2)
  for (m in c("none", "power", "exponential", "static", "annual", "mixed")) {
    fit <- fit_arrival(d, "wood", model = m)
    p <- predict(fit, grid, c(10, 1, 3))
    expect_equal(colnames(p), c("year_10", "year_1", "year_3"))
    expect_true(all(is.finite(p) & p >= 0 & p <= 1))
    expect_true(all(p[, 2] <= p[, 3] & p[, 3] <= p[, 1]))
    expect_true(all(apply(p, 2, diff) <= 1e-12))
    expect_equal(p[1, 2], predict(fit, grid[1, ], 1)[1, 1])
  }
})

test_that("a new species receives zero offset and predictors retain training scaling", {
  d <- arrival_fixture()
  fit <- fit_arrival(d, "wood")
  grid <- data.frame(distance = 30, species = c("A", "unseen"), wood = 3)
  p <- predict(fit, grid, 1)
  eta <- log(-log1p(-p[, 1]))
  expect_equal(unname(eta[1] - eta[2]), unname(fit$coefficients["species.A"]))
  expect_equal(p[2, 1], predict(fit, grid[2, ], 1)[1, 1])
  expect_error(predict(fit, grid["distance"], 1), "covariates")
  expect_error(predict(fit, grid[c("distance", "wood")], 1), "species")
  expect_error(predict(fit, transform(grid, species = NA), 1), "species")
  expect_error(predict(fit, transform(grid, wood = NA_real_), 1), "covariates")
})

test_that("one-year and tied exposures admit the expected simple solutions", {
  d <- data.frame(distance = 7, time = 1, event = c(TRUE, FALSE, FALSE))
  fit <- fit_arrival(d, model = "none")
  expect_equal(as.numeric(predict(fit, d[1, ], 1:3)), 1 - (2 / 3)^(1:3),
               tolerance = 1e-6)
  # All rows may eventually detect if there are preceding non-detection years.
  delayed <- transform(d, time = 2, event = TRUE)
  expect_true(is.finite(fit_arrival(delayed)$objective))
})

test_that("invalid monitoring histories, predictors and controls fail early", {
  d <- arrival_fixture()
  expect_error(mixed_reach(-1, 1, 2, 3), "distance")
  expect_error(mixed_reach(1:3, 1:2, 2, 3), "elapsed_years")
  expect_error(mixed_reach(1, 1.5, 2, 3), "elapsed_years")
  expect_error(mixed_reach(1, 1, 0, 3), "annual_mean")
  expect_error(mixed_reach(1, 1, 2, 1), "shape")
  expect_error(mixed_reach(1, 1, 1e308, 10), "scale")
  expect_error(fit_arrival(transform(d, distance = Inf)), "distance")
  expect_error(fit_arrival(transform(d, time = 1.5)), "time")
  expect_error(fit_arrival(transform(d, time = NA_real_)), "time")
  expect_error(fit_arrival(transform(d, event = NA)), "event")
  expect_error(fit_arrival(transform(d, event = 2)), "event")
  expect_error(fit_arrival(transform(d, event = 0)), "event")
  expect_error(fit_arrival(transform(d, event = 1, time = 1)), "event")
  expect_error(fit_arrival(transform(d, species = "")), "species")
  expect_error(fit_arrival(d, "event"), "covariates")
  expect_error(fit_arrival(d, c("wood", "wood")), "covariates")
  expect_error(fit_arrival(d, penalty = 0), "penalties")
  expect_error(fit_arrival(d, species_penalty = Inf), "penalties")
  expect_error(fit_arrival(d, model = "annual", annual_mean = 1e-311), "scale")
  fit <- fit_arrival(d)
  for (h in list(0, 2.5, NA_real_, numeric(), c(2, 2), Inf)) {
    expect_error(predict(fit, d, h), "horizon")
  }
})

test_that("shared-rate kernels invert both tails and preserve dependence within a window", {
  expect_error(dispersal_kernel_spec("shared-rate", 3), "shape")
  expect_error(dispersal_kernel_spec("shared-rate", 3, 1), "shape")
  expect_equal(dispersal_kernel_spec("shared-rate", 3, 2)$annual$sd, Inf)
  k <- dispersal_kernel_spec("shared-rate", 3, 4)
  expect_equal(k$annual$sd, 3 * sqrt(2))
  expect_equal(k$annual$q90, 9 * expm1(log(10) / 4))
  expect_error(multi_year_kernel(k, 5, "fft"), "shared rate")
  for (n in c(1, 2, 20)) {
    f <- multi_year_kernel(k, n)
    expect_equal(f$method, "exact")
    p <- c(1e-20, 1e-8, .2, .5, .9, 1-1e-12)
    expect_equal(f$survival_fn(f$quantile(p)) / p, rep(1, length(p)), tolerance = 1e-9)
    expect_equal(f$quantile(c(0, 1)), c(Inf, 0))
    expect_equal(kernel_survival(c(0, 3, 7, Inf, NA), k, n),
                 mixed_reach(c(0, 3, 7, Inf, NA), n, 3, 4))
    expect_equal(f$survival_fn(c(-1, 0)), c(1, 1))
  }
})

test_that("shared-rate reach gives the raster threshold in series and frontier", {
  r <- terra::rast(nrows = 1, ncols = 8, xmin = 0, xmax = 8000,
                   ymin = 0, ymax = 1000, crs = "EPSG:3857", vals = 1)
  src <- terra::setValues(r, c(1, rep(0, 7)))
  k <- dispersal_kernel_spec("shared-rate", 1.6, 3)
  h <- c(r, r)
  p <- mixed_reach(0:7, 3, 1.6, 3)
  f <- dispersal_frontier(h, c(0, 3), src, k)
  s <- dispersal_series(h, c(0, 3), src, kernel = k)
  expect_equal(as.vector(f$occupancy_probability[[1]]), as.numeric(p >= .5))
  expect_equal(s$stats$NumberCells[2], sum(p >= .5))
  expect_equal(f$stats$occupied_at_rate, sum(p >= .5))
})
