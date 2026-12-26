# A direct mixture of uniform survivors in the original measurement units.
# The weights may sum to less than 1 when observations include zeros.
transfer_uniform_tail <- function(centers, w, h) {
  function(x) {
    tail <- outer(x, centers, function(y, mu) {
      stats::punif(y, mu * (1 - h), mu * (1 + h), lower.tail = FALSE)
    })
    drop(tail %*% w)
  }
}

# Split at every uniform endpoint and at the scoring observation so that
# quadrature never needs to find a kink or a jump.
transfer_quadrature <- function(fn, edges, upper = Inf) {
  if (upper == 0) return(0)
  breaks <- sort(unique(c(0, edges[edges > 0 & edges < upper], upper)))
  sum(vapply(seq_len(length(breaks) - 1L), function(j) {
    stats::integrate(fn, breaks[j], breaks[j + 1L],
                     abs.tol = 1e-11, rel.tol = 1e-9)$value
  }, numeric(1)))
}

test_that("uniform mixture integrals include repeated centers and overlapping intervals", {
  wt <- c(.15, .05, .3, .4, .1)
  mu <- c(1.9, .08, .7, .7, 3.1)
  mu <- mu / sum(wt * mu)
  for (h in c(.1, .6, .9)) {
    surv <- transfer_uniform_tail(mu, wt, h)
    ends <- c(mu * (1 - h), mu * (1 + h))
    y <- c(0, sort(ends), .14, .52, 1, 1.8, 9, Inf)
    local <- .transfer_local(mu, wt, h)
    area <- vapply(y, function(z) transfer_quadrature(surv, ends, z), numeric(1))
    expect_equal(.transfer_piece(y, local), surv(y), tolerance = 1e-10)
    expect_equal(.transfer_piece(y, local, TRUE), area, tolerance = 1e-10)
    expect_equal(local$c0, transfer_quadrature(function(z) surv(z)^2, ends))
    expect_equal(local$second, transfer_quadrature(function(z) 2 * z * surv(z), ends))
    expect_equal(area[length(y)], 1)
    for (k in c(.4, 1, 4.3)) {
      gamma <- function(z) stats::pgamma(z, shape = k, rate = k, lower.tail = FALSE)
      expect_equal(.transfer_gc(k), transfer_quadrature(function(z) gamma(z)^2, ends),
                   tolerance = 1e-8)
      product <- transfer_quadrature(function(z) gamma(z) * surv(z), ends)
      expect_equal(.transfer_cross(mu, wt, h, k), product, tolerance = 1e-8)
    }
  }
})

# Reference fold score from the integral of squared error at every distance.
# No package formula for CRPS, alignment, or separation is used here.
transfer_fold_loss <- function(train, y, duration, k, h, share) {
  centers <- train[train > 0] * sqrt(duration)
  w <- rep(1 / length(train), length(centers))
  u <- transfer_uniform_tail(centers, w, h)
  g <- function(z) {
    sum(w) * stats::pgamma(z, k, scale = mean(centers) / k, lower.tail = FALSE)
  }
  endpoints <- c(centers * (1 - h), centers * (1 + h), y)
  integral <- function(fn) transfer_quadrature(fn, endpoints)
  score <- function(a) integral(function(z) ((1 - a) * g(z) + a * u(z) - (z < y))^2)
  base <- score(0)
  c(separation = integral(function(z) (g(z) - u(z))^2),
    gain = base - score(share), full_gain = base - score(1))
}

test_that("held-out CRPS gains and Gamma shrinkage bounds match direct integration", {
  speed <- c(0, .5, .5, 2, 2, 0, .5, .5, 2, 2, 0, .5, .5, 2)
  years <- rep(c(1, 4), 7)
  d <- speed * sqrt(years)
  group <- rep(c("a", "b", "c"), c(5, 5, 4))
  spec <- fit_transfer_kernel(d, years, group, power = .5)
  cv <- spec$fit$cv
  expect_equal(spec$fit$validated, length(speed))
  expect_false(spec$fit$forward)
  penalty <- sqrt(sum((as.numeric(table(group)) / length(group))^2))
  expect_equal(spec$fit$penalty, penalty)
  expect_equal(spec$fit$effective_groups, 1 / penalty^2)
  expect_equal(spec$parameters$positive, mean(speed > 0))
  expect_equal(spec$annual_mean, mean(speed))
  expect_gt(spec$parameters$share, 0)
  for (j in seq_len(nrow(cv))) {
    ref <- rowMeans(vapply(seq_along(speed), function(i) {
      train <- speed[group != group[i]]
      transfer_fold_loss(train, d[i], years[i], spec$parameters$shape, cv$width[j], cv$share[j])
    }, numeric(3)))
    sep <- ref[["separation"]]
    align <- (ref[["full_gain"]] + sep) / 2
    a <- max(0, min(1, align / sep)) / (1 + penalty)
    expect_equal(cv$alignment[j], align, tolerance = 1e-7)
    expect_equal(cv$separation[j], sep, tolerance = 1e-7)
    expect_equal(cv$share[j], a, tolerance = 1e-7)
    expect_equal(cv$gain[j], ref[["gain"]], tolerance = 1e-7)
    expect_equal(cv$lower[j], (1 + 2 * penalty) * a^2 * sep, tolerance = 1e-7)
    expect_gte(ref[["gain"]] + 1e-9, cv$lower[j])
    expect_equal(cv$objective[j], ref[["gain"]] - penalty * sep * a^2, tolerance = 1e-7)
  }
  expect_equal(spec$fit$selected, which.max(cv$objective))
  expect_equal(spec$parameters$bandwidth, cv$width[spec$fit$selected])
  expect_equal(spec$parameters$share, cv$share[spec$fit$selected])
  # The penalty is dimensionless, while the integrated scores scale as distance.
  scaled <- fit_transfer_kernel(1000 * d, years, group, power = .5)
  expect_equal(scaled$parameters$shape, spec$parameters$shape, tolerance = 1e-7)
  expect_equal(scaled$fit$cv$share, cv$share, tolerance = 1e-7)
  expect_equal(scaled$fit$cv$gain, 1000 * cv$gain, tolerance = 1e-7)
  expect_equal(kernel_survival(1000 * d, scaled, 3), kernel_survival(d, spec, 3),
               tolerance = 1e-7)
})

test_that("rolling validation excludes linked groups, later years and the held-out year", {
  year <- c(2010, 2010, 2012, 2012, 2013, 2013, 2017, 2017, 2019, 2020)
  group <- c(1, 2, 3, 4, 1, 5, 6, 2, 5, 7)
  t <- c(2, 1, 1, 2, 3, 4, 4, 2, 7, 8)
  y <- c(1, 0, 1, 3, 1, 4, 2, 5, 7, 8)
  folds <- .transfer_folds(y, t, group, year, TRUE, "estimate")
  expect_length(folds, 4L)
  split_train <- list(c(2, 3, 4), c(1, 3:6), c(1:5, 7, 8), 1:9)
  split_test <- list(5:6, 7:8, 9, 10)
  for (i in seq_along(folds)) {
    train <- split_train[[i]]
    test <- split_test[[i]]
    fit <- folds[[i]]
    # Independent ridge slope via least squares on centered log means,
    # including one extra observation for the slope penalty.
    times <- sort(unique(t[train]))
    means <- vapply(times, function(u) mean(y[train][t[train] == u]), numeric(1))
    lx <- log(times[means > 0])
    ly <- log(means[means > 0])
    beta <- stats::coef(stats::lm(c(ly - mean(ly), .75) ~ 0 + c(lx - mean(lx), 1)))[[1]]
    beta <- max(0, min(2, beta))
    labels <- sort(unique(year[train]))
    age <- length(labels) - match(year[train], labels)
    recency <- .5^(age / max(2, sqrt(length(labels))))
    wt <- .5 / length(train) + .5 * recency / sum(recency)
    mu <- sum(wt * y[train] / t[train]^beta)
    expect_equal(fit$b, beta, tolerance = 1e-10)
    expect_equal(fit$w, wt, tolerance = 1e-12)
    expect_equal(fit$p, sum(wt[y[train] > 0]))
    expect_equal(fit$y, y[test])
    expect_equal(fit$r, mu * t[test]^beta)
  }
  spec <- fit_transfer_kernel(y, t, group, year, power = "estimate")
  expect_true(spec$fit$forward && spec$fit$recent)
  expect_equal(spec$fit$groups, 6)
  expect_equal(spec$fit$validated, 6)
  plain <- fit_transfer_kernel(y, t, group, year, recent = FALSE, power = .5)
  expect_equal(plain$annual_mean, mean(y / sqrt(t)))
  expect_equal(plain$parameters$positive, mean(y > 0))
  # Permuting the archive must not change chronological ordering of the folds.
  ix <- c(8, 1, 10, 9, 2, 5, 6, 4, 3, 7)
  perm <- fit_transfer_kernel(y[ix], t[ix], group[ix], year[ix], power = "estimate")
  expect_equal(perm$annual_mean, spec$annual_mean)
  expect_equal(perm$fit$cv, spec$fit$cv, tolerance = 1e-7)
  expect_identical(perm$parameters$shape, spec$parameters$shape)
  expect_identical(perm$fit$cv, spec$fit$cv)
  expect_equal(.transfer_period(c(1, 1e6), c(1, 10), NULL, FALSE, "estimate")$b, 2)
  expect_equal(.transfer_period(c(1e6, 1), c(1, 10), NULL, FALSE, "estimate")$b, 0)
})

test_that("single groups, zero training samples and absent earlier records are explicit", {
  one <- fit_transfer_kernel(c(0, 1, 2), group = rep("single", 3), power = "estimate")
  expect_equal(one$parameters$share, 0)
  expect_equal(one$parameters$power, .75)
  expect_equal(one$fit$validated, 0)
  z <- fit_transfer_kernel(c(0, 0, 1, 2), year = c(1, 1, 2, 2))
  expect_equal(z$parameters$share, 0)
  expect_equal(z$fit$cv$gain, rep(0, nrow(z$fit$cv)))
  expect_equal(z$fit$validated, 2)
  skip <- fit_transfer_kernel(1:4, group = c("a", "a", "c", "d"), year = c(1, 2, 3, 3))
  expect_equal(skip$fit$validated, 2)
  expect_error(fit_transfer_kernel(1:4, group = rep(1, 4), year = 1:4), "earlier|linked")
})

test_that("the atom at zero and power-scaled quantiles agree with the fitted survivor", {
  x <- c(rep(0, 6), .3, 1, 1, 8)
  s <- fit_transfer_kernel(x, power = .5)
  expect_s3_class(s, "dispersal_kernel_spec")
  expect_identical(s$kernel, "transfer")
  p <- s$parameters
  expect_equal(p$zero, .6)
  expect_equal(p$positive, .4)
  expect_equal(s$annual$median, 0)
  expect_equal(.spec_cdf(s)(c(-1, 0, Inf)), c(0, .6, 1))
  expect_equal(.spec_q(s)(c(0, .6, 1)), c(0, 0, Inf))
  k <- multi_year_kernel(s, 9, method = "exact")
  expect_error(multi_year_kernel(s, 2, method = "fft"), "FFT|fft")
  expect_equal(k$quantile(c(1, .4, 0, NA)), c(0, 0, Inf, NA))
  prob <- c(.39, .2, .1, .01, 1e-7)
  q <- k$quantile(prob)
  expect_true(all(diff(q) > 0) && all(q > 0))
  expect_equal(k$survival_fn(q), prob, tolerance = 1e-8)
  expect_equal(q, 3 * .spec_q(s)(1 - prob), tolerance = 1e-8)
  expect_equal(c(s$annual$q90, s$annual$q99), q[3:4] / 3, tolerance = 1e-8)
  v <- x[x > 0]
  u <- transfer_uniform_tail(3 * v, rep(.1, length(v)), p$bandwidth)
  d <- c(0, .02, .8, 2, 4, 8, 30, Inf, NA)
  g <- stats::pgamma(d, p$shape, scale = 3 * mean(v) / p$shape, lower.tail = FALSE)
  ref <- (1 - p$share) * .4 * g + p$share * u(d)
  ref[1] <- 1
  expect_equal(k$survival_fn(d), ref, tolerance = 1e-10)
  expect_equal(k$survival_bounds(d), cbind(lower = ref, upper = ref))
  expect_equal(k$survival_fn(matrix(d, 3)), matrix(ref, 3))
  second <- (1 - p$share) * .4 * mean(v)^2 * (1 + 1 / p$shape) +
    p$share * mean(x^2) * (1 + p$bandwidth^2 / 3)
  expect_equal(s$annual$sd^2, second - mean(x)^2)
})

test_that("gridded thresholds honor the zero atom and nonlinear elapsed time", {
  grid <- terra::rast(nrows = 1, ncols = 5, xmin = 0, xmax = 5000,
                      ymin = 0, ymax = 1000, crs = "EPSG:3857", vals = 1)
  source <- terra::setValues(grid, c(1, 0, 0, 0, 0))
  s <- fit_transfer_kernel(c(rep(0, 7), 1, 1, 2), power = .5)
  for (gate in c(.3, .14)) {
    expected <- as.numeric(kernel_survival(0:4, s, 4) >= gate)
    if (gate == .3) expect_equal(expected, c(1, 0, 0, 0, 0))
    for (mode in c("binary", "continuous")) {
      sim <- dispersal_series(c(grid, grid), c(0, 4), source, kernel = s,
                              binary_threshold = gate, suitability_mode = mode)
      expect_equal(as.vector(sim$binary[[2]]), expected)
    }
    f <- dispersal_frontier(c(grid, grid), c(0, 4), source, kernel = s,
                            reach_threshold = gate)
    expect_equal(as.vector(f$occupancy_probability), expected)
    if (gate == .3) expect_equal(as.vector(f$critical_rate), c(0, rep(Inf, 4)))
    diag <- dispersal_diagnostics(source, grid, spec = s, elapsed_years = 4,
                                  reach_probabilities = gate)
    expect_equal(diag$reach_distance[[1]], multi_year_kernel(s, 4)$quantile(gate))
  }
})

test_that("transfer fitting validates observations, IDs, times and tuning controls", {
  d <- 1:4
  for (x in list(numeric(), rep(0, 4), c(1, -1), c(1, NA), Inf, matrix(d), "1"))
    expect_error(fit_transfer_kernel(x), "distance")
  for (t in list(0, 1.5, 1:2, NA_real_, Inf, matrix(d)))
    expect_error(fit_transfer_kernel(d, elapsed_years = t), "elapsed_years")
  for (g in list(1:3, c(1:3, NA), c("a", "", "c", "d"), matrix(d), as.list(d)))
    expect_error(fit_transfer_kernel(d, group = g), "group")
  for (time in list(1:3, c(1:3, Inf), as.character(d), matrix(d)))
    expect_error(fit_transfer_kernel(d, year = time), "year")
  for (recent in list(TRUE, 1, NA, c(TRUE, FALSE), matrix(FALSE)))
    expect_error(fit_transfer_kernel(d, recent = recent), "recent|year")
  for (b in list(-.1, 2.1, "auto", NA_real_, Inf, c(.5, 1), matrix(1)))
    expect_error(fit_transfer_kernel(d, power = b), "power")
})
