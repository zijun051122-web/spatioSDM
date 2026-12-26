# Numerical reference in the original distance units. Keep all jumps, knots
# and the observed distance at integration boundaries.
obs_quad <- function(fun, split) {
  u <- sort(unique(c(0, split, Inf)))
  sum(vapply(seq_len(length(u) - 1L), function(i) {
    # A rescaled knot can differ from a design point by one ulp. The
    # integrands here are bounded by one, so omit such intervals safely.
    if (u[i + 1L] - u[i] < 1e-13) return(0)
    stats::integrate(fun, u[i], u[i + 1L], rel.tol = 1e-9, abs.tol = 1e-11)$value
  }, numeric(1)))
}

obs_loss <- function(survival, y, split) {
  vapply(y, function(z) {
    obs_quad(function(q) (survival(q) - (q < z))^2, c(split, z))
  }, numeric(1))
}

test_that("a complete finite observation grid produces the correct point masses", {
  s <- dispersal_kernel_spec("exponential", 2)
  o <- observed_kernel(s, c(4, 1, 0, 1), upper = 4)
  expect_s3_class(o, "observed_distance_kernel")
  expect_equal(o$support, c(0, 1, 4))
  v <- c(2 * (1 - exp(-.5)), 2 * (exp(-.5) - exp(-2)) / 3)
  mass <- c(1 - v[1], v[1] - v[2], v[2])
  expect_equal(o$interval_survival, v)
  expect_equal(o$zero, mass[1])
  expect_equal(o$mean, sum(mass * o$support))
  expect_equal(o$integral_squared, sum(v^2 * c(1, 3)))
  expect_equal(o$guaranteed_gain, 1 - o$integral_squared)
  y <- c(-1, 0, 1, 2, 4, 5, Inf, NA)
  expect_equal(o$survival_fn(y), c(1, 1, v[1], v[2], v[2], 0, 0, NA))
  expect_equal(o$survival_fn(y, strict = TRUE), c(1, v[1], v[2], v[2], 0, 0, 0, NA))
  expect_equal(o$survival_fn(matrix(y, 2)), matrix(o$survival_fn(y), 2))
  expect_equal(o$admissible(y), c(FALSE, TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE))
  # The energy representation scores observations even outside the design.
  d <- c(0, .35, 1, 2.2, 4, 5, 20)
  half <- sum(outer(mass, mass) * abs(outer(o$support, o$support, "-"))) / 2
  expected <- drop(abs(outer(d, o$support, "-")) %*% mass) - half
  expect_equal(o$crps(d), expected)
  gain <- d + 4 * exp(-d / 2) - 3 - expected
  expect_equal(gain[o$admissible(d)], rep(o$guaranteed_gain, 3))
  expect_lt(gain[length(gain)], 0)
})

test_that("a cap alone moves the tail onto its endpoint", {
  r <- 2.7
  upper <- 1.2
  o <- observed_kernel(dispersal_kernel_spec("exponential", r), upper = upper)
  expect_null(o$support)
  expect_length(o$interval_survival, 0L)
  expect_equal(o$mean, r * (1 - exp(-upper / r)))
  expect_equal(o$guaranteed_gain, r / 2 * exp(-2 * upper / r))
  expect_equal(o$survival_fn(upper), exp(-upper / r))
  expect_equal(o$survival_fn(upper, TRUE), 0)
  expect_equal(o$crps(upper + 2), o$crps(upper) + 2)
  expect_equal(o$admissible(c(0, upper, upper + 1)), c(TRUE, TRUE, FALSE))
})

test_that("gap and cap integrals agree with pointwise quadrature for all base kernels", {
  z <- rep(c(0, .5, .5, 2, 2), 3)
  fits <- list(dispersal_kernel_spec("exponential", .4),
               dispersal_kernel_spec("gamma", .4, shape = .35),
               fit_transfer_kernel(z, group = rep(1:3, each = 5), power = .5),
               fit_local_kernel(c(0, 0, .2, .7, 1, 2, 5, 4), power = .5))
  support <- c(.2, .8, 1.5)
  upper <- 3.2
  y <- c(0, .1, .2, .5, .8, 1.5, 2.1, upper, 4)
  for (s in fits) {
    o <- observed_kernel(s, support, upper, elapsed_years = 4)
    raw <- multi_year_kernel(s, 4)$survival_fn
    p <- s$parameters
    split <- c(support, upper)
    if (!is.null(p$local)) {
      split <- c(split, p$local$knots * s$annual_mean * 4^p$power / p$positive)
      expect_equal(o$zero, p$zero)
    }
    avg <- vapply(seq_len(2), function(i) {
      left <- support[i]
      right <- support[i + 1L]
      obs_quad(function(t) raw(t) * (t > left & t < right), split) / (right - left)
    }, numeric(1))
    expect_equal(o$interval_survival, avg, tolerance = 1e-8)
    projected <- function(t) {
      v <- raw(t)
      for (i in 1:2) v[t > support[i] & t <= support[i + 1L]] <- avg[i]
      v[t > upper] <- 0
      v
    }
    expect_equal(o$survival_fn(y), projected(y), tolerance = 1e-8)
    expect_equal(o$mean, obs_quad(projected, split), tolerance = 1e-8)
    expect_equal(o$integral_squared, obs_quad(function(t) projected(t)^2, split), tolerance = 1e-8)
    expect_equal(o$guaranteed_gain, obs_quad(function(t) (raw(t) - projected(t))^2, split),
                 tolerance = 1e-8)
    score <- obs_loss(projected, y, split)
    expect_equal(o$crps(y), score, tolerance = 1e-8)
    ok <- c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, TRUE, FALSE)
    expect_equal(o$admissible(y), ok)
    expect_equal(obs_loss(raw, y[ok], split) - score[ok], rep(o$guaranteed_gain, sum(ok)),
                 tolerance = 1e-8)
  }
})

test_that("the guard covers admissible distances against the unprojected matched Gamma", {
  d <- c(0, 0, .2, .7, 1, 2, 5, 4)
  f <- fit_local_kernel(d, power = .5)
  p <- f$parameters
  r <- 2 * f$annual_mean
  g <- function(t) p$positive * stats::pgamma(t, p$shape,
      rate = p$shape * p$positive / r, lower.tail = FALSE)
  for (cap in c(Inf, 3.2)) {
    u <- c(.2, .8, 1.5)
    ans <- guarded_kernel(f, u, cap, 4)
    local <- observed_kernel(f, u, cap, 4)
    gamma <- f
    gamma$parameters$share <- 0
    projected <- observed_kernel(gamma, u, cap, 4)
    expect_gt(ans$gamma_floor, 0)
    expect_equal(ans$gamma_projection_gain, projected$guaranteed_gain)
    expect_lte(ans$gamma_floor + ans$retained * ans$adverse_bound,
               ans$gamma_projection_gain + 1e-10)
    expect_equal(ans$share, p$share * ans$retained)
    expect_gt(ans$retained, 0)
    if (is.finite(cap)) expect_equal(ans$retained, 1) else expect_lt(ans$retained, 1)
    y <- sort(unique(c(0, .1, u, 2.3, 3.2, 6, 30, 80)))
    y <- y[y <= cap]
    expect_true(all(ans$admissible(y)))
    for (strict in c(TRUE, FALSE)) {
      points <- c(y, .45, .92)
      pool <- ans$retained * local$survival_fn(points, strict) +
        (1 - ans$retained) * projected$survival_fn(points, strict)
      expect_equal(ans$survival_fn(points, strict), pool, tolerance = 1e-9)
    }
    split <- c(u, cap, p$local$knots * r / p$positive)
    baseline <- obs_loss(g, y, split)
    expect_equal(baseline - projected$crps(y), rep(ans$gamma_projection_gain, length(y)),
                 tolerance = 1e-8)
    expect_true(all(local$crps(y) - projected$crps(y) <= ans$adverse_bound + 1e-9))
    expect_true(all(baseline - ans$crps(y) >= ans$gamma_floor - 1e-9))
  }
  expect_identical(f$parameters, p)
})

test_that("the guard handles a pure Gamma fit and refuses an unresolved certificate", {
  f <- fit_transfer_kernel(c(0, 0, .2, .7, 1, 2, 5, 4))
  expect_equal(f$parameters$share, 0)
  a <- guarded_kernel(f, upper = 1.5)
  expect_equal(a$adverse_bound, 0)
  expect_equal(a$retained, 1)
  expect_equal(a$share, 0)
  expect_gt(a$gamma_floor, 0)
  expect_error(guarded_kernel(f, upper = 1e6), "positive bound")
  expect_error(guarded_kernel(f, c(1e4, 2e4)), "positive bound")
})

test_that("short gaps avoid subtraction loss and invalid designs are rejected", {
  f <- dispersal_kernel_spec("exponential", 1)
  delta <- 1e-10
  o <- observed_kernel(f, c(1, 1 + delta, 2))
  expect_equal(o$interval_survival[1], exp(-1) * (-expm1(-delta)) / delta, tolerance = 1e-11)
  expect_equal(o$mean, 1)
  expect_lte(o$survival_fn(1, TRUE), o$survival_fn(1))
  expect_error(observed_kernel(f), "support|upper")
  for (bad in list(-1, 0, NA_real_, NaN, 1:2, matrix(1), "1"))
    expect_error(observed_kernel(f, upper = bad), "upper")
  for (bad in list(numeric(), c(1, 1), c(0, -1), c(0, Inf), c(0, NA), c(0, 4), matrix(1:2)))
    expect_error(observed_kernel(f, bad, upper = 3), "support")
  for (bad in list(0, 1:2, NA_real_, Inf, 1.5, matrix(1)))
    expect_error(observed_kernel(f, upper = 1, elapsed_years = bad), "elapsed_years")
  for (bad in list(-1, NA_real_, Inf, "bad")) expect_error(o$crps(bad), "finite")
  expect_error(observed_kernel(dispersal_kernel_spec("weibull", 1, shape = 2), upper = 1), "spec")
  expect_error(guarded_kernel(f, upper = 1), "local|transfer")
})
test_that("a tiny upper limit has a non-negative score", {
  fit <- fit_local_kernel(c(1, 2, 3))
  obs <- observed_kernel(fit, upper = 1e-15)
  expect_gte(obs$crps(1e-15), 0)
})
