# Independent quadrature in distance units. Each probability interval receives
# its own conditional Gamma survival function, including the infinite tail.
transport_reference <- function(spec, window = 1, baseline = FALSE) {
  a <- spec$parameters
  mu <- spec$annual_mean * window^a$power / a$positive
  cuts <- a$basis$u
  b <- diff(cuts)
  edges <- stats::qgamma(cuts, a$shape, scale = mu / a$shape)
  tail <- function(x) {
    v <- stats::pgamma(x, a$shape, scale = mu / a$shape, lower.tail = FALSE)
    if (baseline) return(a$positive * v)
    pieces <- lapply(seq_along(b), function(i) {
      prob <- pmax(0, pmin(1, (v - (1 - cuts[i + 1L])) / b[i]))
      a$weights[i] * prob
    })
    a$positive * Reduce("+", pieces)
  }
  area <- function(fn, split = numeric()) {
    k <- sort(unique(c(edges, split)))
    sum(vapply(seq_len(length(k) - 1L), function(i) {
      stats::integrate(fn, k[i], k[i + 1L], abs.tol = 2e-11, rel.tol = 1e-9)$value
    }, numeric(1)))
  }
  loss <- function(y) {
    vapply(y, function(z) area(function(x) (tail(x) - (x < z))^2, z), numeric(1))
  }
  list(tail = tail, loss = loss, area = area, edges = edges)
}

test_that("transport preserves both constraints and matches integrated moments", {
  for (x in list(c(0, 0, .3, .7, 1, 2, 4, 8), rep(1, 12))) {
    spec <- fit_transport_kernel(x, power = .5)
    par <- spec$parameters
    h <- par$basis
    w <- par$weights
    expect_equal(sum(w), 1, tolerance = 1e-11)
    expect_equal(sum(w * h$mu), 1, tolerance = 1e-10)
    expect_true(all(w >= .01 * h$b - 1e-12))
    expect_equal(par$positive, mean(x > 0))
    expect_equal(par$zero, mean(x == 0))
    expect_equal(spec$annual_mean, mean(x))
    law <- transport_reference(spec)
    expect_equal(law$area(law$tail), mean(x), tolerance = 1e-8)
    second <- law$area(function(y) 2 * y * law$tail(y))
    expect_equal(second, spec$annual$sd^2 + mean(x)^2, tolerance = 1e-8)
    expect_equal(.spec_cdf(spec)(law$edges), par$zero + par$positive * c(0, cumsum(w)),
                 tolerance = 1e-10)
    expect_equal(.spec_q(spec)(par$zero + par$positive * head(cumsum(w), -1L)),
                 law$edges[2:length(w)], tolerance = 1e-8)
  }
})

test_that("paired CRPS uses the same positive mass, shape and exposure scale", {
  v <- c(0, .2, .5, 1, 3, 0, 1.5, 2, 8, .7)
  years <- rep(c(1, 4), 5)
  spec <- fit_transport_kernel(v * sqrt(years), years, power = .5)
  matched <- fit_transfer_kernel(v * sqrt(years), years, power = .5)
  for (name in c("positive", "zero", "shape", "power"))
    expect_equal(spec$parameters[[name]], matched$parameters[[name]])
  expect_equal(spec$annual_mean, matched$annual_mean)
  y <- c(0, .13, .85, 2, 7, 30)
  for (window in c(1, 9)) {
    scores <- transport_crps(spec, y, window)
    ref <- transport_reference(spec, window)
    gam <- transport_reference(spec, window, TRUE)
    expect_equal(scores$transport, ref$loss(y), tolerance = 1e-8)
    expect_equal(scores$gamma, gam$loss(y), tolerance = 1e-8)
    expect_equal(scores$gain, scores$gamma - scores$transport, tolerance = 1e-9)
    expect_true(all(scores$gain >= scores$lower & scores$gain <= scores$upper))
  }
  times <- c(1, 4, 1, 9, 16, 25)
  rescaled <- transport_crps(spec, y * sqrt(times), times)
  expect_equal(as.matrix(rescaled), as.matrix(transport_crps(spec, y)) * sqrt(times),
               tolerance = 1e-9)
})

test_that("training gain and lower certificate agree with direct CDF integrals", {
  # Highly separated modes force some active lower bounds.
  x <- rep(c(.09, .1, 1.89, 1.9, 10), 20)
  spec <- fit_transport_kernel(x)
  par <- spec$parameters
  fit <- spec$fit
  a <- transport_reference(spec)
  g <- transport_reference(spec, baseline = TRUE)
  z <- unique(x)
  gain <- mean(g$loss(z) - a$loss(z)) / mean(x)
  separation <- a$area(function(d) (g$tail(d) - a$tail(d))^2) / mean(x)
  b <- diff(par$basis$u)
  penalty <- sum((par$weights - b)^2 / b)
  expect_equal(min(par$weights / b), .01, tolerance = 1e-9)
  expect_equal(fit$training_gain, gain, tolerance = 1e-8)
  expect_equal(fit$training_lower, separation + 2 * fit$lambda * penalty, tolerance = 1e-8)
  expect_gte(gain + 1e-10, fit$training_lower)
  expect_gt(fit$training_lower, 0)
})

test_that("outcome bounds include and approach both extrema for arbitrary distances", {
  x <- c(rep(0, 6), .3, 1, 1, 8)
  spec <- fit_transport_kernel(x)
  # Search all probability intervals independently on a dense grid, with
  # endpoints at zero and well into the tail. No analytic roots are reused.
  h <- spec$parameters$basis
  u <- unlist(lapply(seq_along(h$b), function(i) {
    seq(h$u[i], h$u[i + 1L], length.out = 401L)
  }))
  y <- stats::qgamma(pmin(u, 1 - 1e-14), h$shape, scale = mean(x[x > 0]) / h$shape)
  sc <- transport_crps(spec, y)
  expect_length(unique(sc$lower), 1L)
  expect_length(unique(sc$upper), 1L)
  expect_true(all(sc$gain >= sc$lower & sc$gain <= sc$upper))
  expect_lt(min(sc$gain - sc$lower), 1e-5 * mean(x))
  expect_lt(min(sc$upper - sc$gain), 1e-5 * mean(x))
  expect_lt(sc$lower[1], 0)
  expect_gt(sc$upper[1], 0)
  # Large terms cancel when subtracting the two CRPS values directly.
  expect_equal(transport_crps(spec, 1e16)$gain, sc$gain[length(y)], tolerance = 1e-9)
})

test_that("zero mass, inverse survival and extreme tails retain precision", {
  s <- fit_transport_kernel(c(rep(0, 6), .3, 1, 1, 8), power = .5)
  k <- multi_year_kernel(s, 9, method = "exact")
  expect_equal(.spec_cdf(s)(c(-1, 0, Inf, NA)), c(0, .6, 1, NA))
  expect_equal(.spec_q(s)(c(0, .6, 1, NA)), c(0, 0, Inf, NA))
  expect_equal(k$quantile(c(1, .4, 0, NA)), c(0, 0, Inf, NA))
  expect_equal(k$survival_fn(c(-1, 0, Inf, NA)), c(1, 1, 0, NA))
  prob <- c(.39, .2, .1, .01, 1e-7, 1e-20, 1e-100, 1e-250)
  q <- k$quantile(prob)
  expect_true(all(diff(q) > 0) && all(is.finite(q)))
  expect_equal(k$survival_fn(q) / prob, rep(1, length(q)), tolerance = 1e-9)
  expect_equal(k$survival_fn(matrix(q, 2)), matrix(prob, 2), tolerance = 1e-10)
  expect_equal(q[1:4], 3 * .spec_q(s)(1 - prob[1:4]), tolerance = 1e-8)
  expect_error(multi_year_kernel(s, 3, method = "fft"), "FFT|fft")
})

test_that("forward calibration uses earlier unlinked records and period recency", {
  y <- c(1, 3, 2, 2, 1, 4, 0, 2, 5, 7)
  t <- c(1, 4, 1, 4, 1, 4, 1, 4, 1, 4)
  year <- c(2010, 2010, 2012, 2012, 2013, 2013, 2017, 2017, 2019, 2020)
  group <- c(1, 2, 3, 4, 1, 5, 6, 2, 5, 7)
  fit <- fit_transport_kernel(y, t, group, year, power = .5)
  # Explicit sets after excluding all previous occurrences of a test group.
  train <- list(c(2, 3, 4), c(1, 3:6), c(1:5, 7, 8), 1:9)
  test <- list(5:6, 7:8, 9, 10)
  wt <- function(time) {
    level <- match(time, sort(unique(time)))
    w <- .5^((max(level) - level) / max(2, sqrt(max(level))))
    .5 / length(time) + .5 * w / sum(w)
  }
  z <- lapply(seq_along(test), function(i) {
    a <- train[[i]]
    b <- test[[i]]
    w <- wt(year[a])
    mean_pos <- sum(w * y[a] / sqrt(t[a])) / sum(w[y[a] > 0])
    x <- y[b] / sqrt(t[b]) / mean_pos
    x[x > 0]
  })
  expect_true(fit$fit$forward && fit$fit$recent)
  expect_equal(fit$fit$calibration_n, 5)
  expect_equal(fit$annual_mean, sum(wt(year) * y / sqrt(t)))
  expect_equal(fit$parameters$positive, sum(wt(year)[y > 0]))
  # Rebuild the normalized positive distribution to check training CRPS.
  ref <- fit
  ref$annual_mean <- 1
  ref$parameters$positive <- 1
  ref$parameters$zero <- 0
  g <- transport_reference(ref, baseline = TRUE)
  a <- transport_reference(ref)
  w <- wt(rep(seq_along(z), lengths(z)))
  gain <- sum(w * (g$loss(unlist(z)) - a$loss(unlist(z))))
  expect_equal(fit$fit$training_gain, gain, tolerance = 1e-8)
  j <- c(4, 2, 10, 9, 6, 5, 7, 1, 3, 8)
  shuffled <- fit_transport_kernel(y[j], t[j], group[j], year[j], power = .5)
  expect_equal(shuffled$parameters$weights, fit$parameters$weights, tolerance = 1e-7)
  empty <- fit_transport_kernel(c(0, 0, 1, 2), year = c(1, 1, 2, 2))
  expect_equal(empty$fit$calibration_n, 0L)
  expect_equal(empty$parameters$weights, empty$parameters$basis$b)
  expect_equal(transport_crps(empty, 0:2)$gain, rep(0, 3), tolerance = 1e-9)
})

test_that("invalid transport inputs are rejected before scoring", {
  expect_error(fit_transport_kernel(1:5, stabilize = NA), "stabilize")
  expect_error(fit_transport_kernel(rep(0, 4)), "positive")
  expect_error(fit_transport_kernel(c(1, -1)), "distance")
  expect_error(fit_transport_kernel(1:4, group = 1:3), "group")
  expect_error(fit_transport_kernel(1:4, year = 1:4, group = rep(1, 4)), "earlier|linked")
  expect_error(transport_crps(fit_transfer_kernel(1:3), 1), "transport")
  s <- fit_transport_kernel(1:3)
  for (x in list(c(0, NA), Inf, numeric(), matrix(1:2), -1))
    expect_error(transport_crps(s, x), "distance")
  for (t in list(1.5, 0, c(1, 2, 3), matrix(1:2)))
    expect_error(transport_crps(s, 1:2, t), "elapsed_years")
})

test_that("optional regularization counts groups of positive targets", {
  x <- c(0, 1, 2, 3, 8)
  a <- fit_transport_kernel(x, group = c(1, 2, 2, 2, 2), stabilize = TRUE)
  expect_equal(a$fit$calibration_groups, 1)
  expect_equal(a$parameters$weights, a$parameters$basis$b)
  b <- fit_transport_kernel(x, stabilize = TRUE)
  expect_equal(b$fit$calibration_groups, 4)
  expect_equal(b$fit$lambda, fit_transport_kernel(x)$fit$lambda * (1 + 11/3))
  expect_true(b$fit$training_gain + 1e-9 >= b$fit$training_lower)
})
