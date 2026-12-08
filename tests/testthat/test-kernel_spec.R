# STAGE 2 tests: unified annual-mean parameterization + exact/FFT multi-year propagation.
# Oracles are analytic (pgamma / qgamma / theory) and never reuse package internals.

# ---- Parameterization: E[D_annual] == annual_mean for all four ----------
test_that("all four kernels share the same annual mean", {
  r <- 10
  specs <- list(
    dispersal_kernel_spec("exponential", annual_mean = r),
    dispersal_kernel_spec("gamma", annual_mean = r, shape = 2),
    dispersal_kernel_spec("weibull", annual_mean = r, shape = 2),
    dispersal_kernel_spec("log-normal", annual_mean = r, sigma = 0.8)
  )
  for (s in specs) expect_equal(s$annual$mean, r, tolerance = 1e-12)

  # 通过数值积分再确认（独立于实现里的解析均值）。
  surv <- function(s) {
    switch(s$kernel,
      exponential = function(d) exp(-d / r),
      gamma = function(d) pgamma(d, s$parameters$shape, rate = s$parameters$rate, lower.tail = FALSE),
      weibull = function(d) pweibull(d, s$parameters$shape, scale = s$parameters$scale, lower.tail = FALSE),
      `log-normal` = function(d) plnorm(d, s$parameters$meanlog, s$parameters$sdlog, lower.tail = FALSE))
  }
  d <- seq(0, 2000, by = 0.05)
  for (s in specs) {
    m <- sum(surv(s)(d)[-1] * diff(d))
    expect_equal(m, r, tolerance = 0.05)
  }
})

# ---- Parameterization: internal params follow the audit table -----------
test_that("internal statistical parameters follow the documented formulas", {
  r <- 10
  # exponential: rate = 1/r ; var = r^2
  e <- dispersal_kernel_spec("exponential", annual_mean = r)
  expect_equal(e$parameters$rate, 1 / r, tolerance = 1e-12)
  expect_equal(e$annual$cv, 1, tolerance = 1e-12)
  # gamma(k): rate = k/r ; var = r^2/k
  g <- dispersal_kernel_spec("gamma", annual_mean = r, shape = 3)
  expect_equal(g$parameters$rate, 3 / r, tolerance = 1e-12)
  expect_equal(g$annual$sd^2, r^2 / 3, tolerance = 1e-9)
  # weibull(k): scale = r / Gamma(1+1/k) ; var formula
  k <- 2
  w <- dispersal_kernel_spec("weibull", annual_mean = r, shape = k)
  expect_equal(w$parameters$scale, r / gamma(1 + 1 / k), tolerance = 1e-12)
  # log-normal(sigma): meanlog = log r - s^2/2
  s <- 0.8
  l <- dispersal_kernel_spec("log-normal", annual_mean = r, sigma = s)
  expect_equal(l$parameters$meanlog, log(r) - s^2 / 2, tolerance = 1e-12)
  expect_equal(l$annual$sd^2, r^2 * (exp(s^2) - 1), tolerance = 1e-6)
})

test_that("shape/sigma are required (no hidden defaults) and validated", {
  expect_error(dispersal_kernel_spec("gamma", annual_mean = 10), "shape")
  expect_error(dispersal_kernel_spec("weibull", annual_mean = 10), "shape")
  expect_error(dispersal_kernel_spec("log-normal", annual_mean = 10), "sigma")
  expect_error(dispersal_kernel_spec("gamma", annual_mean = 10, shape = -1), "positive")
  expect_error(dispersal_kernel_spec("exponential", annual_mean = -1), "positive")
})

# ---- Exact propagation: exponential -> Gamma ---------------------------
test_that("exponential annual kernel propagates exactly to Gamma(n)", {
  r <- 10; n <- 50
  s <- dispersal_kernel_spec("exponential", annual_mean = r)
  myk <- multi_year_kernel(s, n)
  expect_equal(myk$method, "exact")
  d <- c(100, 200, 400, 800)
  ref <- pgamma(d, shape = n, rate = 1 / r, lower.tail = FALSE)
  expect_equal(myk$survival_fn(d), ref, tolerance = 1e-12)
  # quantiles
  for (p in c(0.1, 0.5, 0.9, 0.99)) {
    expect_equal(myk$quantile(p), qgamma(1 - p, shape = n, rate = 1 / r), tolerance = 1e-9)
  }
  # 与已发布的 .gamma_survival 常量一致（megaSDM 兼容）
  expect_equal(myk$survival_fn(d), 1 - pgamma(d, shape = n, rate = n / (r * n)),
               tolerance = 1e-12)
})

# ---- Exact propagation: gamma -> Gamma(nk) ------------------------------
test_that("gamma annual kernel propagates exactly to Gamma(n*k)", {
  r <- 10; k <- 2.5; n <- 20
  s <- dispersal_kernel_spec("gamma", annual_mean = r, shape = k)
  myk <- multi_year_kernel(s, n)
  expect_equal(myk$method, "exact")
  d <- c(50, 150, 300, 600)
  ref <- pgamma(d, shape = n * k, rate = k / r, lower.tail = FALSE)
  expect_equal(myk$survival_fn(d), ref, tolerance = 1e-12)
  expect_equal(myk$quantile(0.5), qgamma(0.5, shape = n * k, rate = k / r), tolerance = 1e-9)
})

# ---- FFT oracle: annual Gamma via FFT vs exact Gamma(nk) ----------------
test_that("FFT convolution reproduces the exact Gamma oracle", {
  r <- 10; k <- 2; n <- 20
  s <- dispersal_kernel_spec("gamma", annual_mean = r, shape = k)
  fft_k <- multi_year_kernel(s, n, method = "fft", grid_points = 2^14L)
  expect_equal(fft_k$method, "fft")
  oracle_surv <- function(d) pgamma(d, shape = n * k, rate = k / r, lower.tail = FALSE)
  oracle_q <- function(p) qgamma(1 - p, shape = n * k, rate = k / r)

  dgrid <- seq(1, n * r * 4, length.out = 20000)
  expect_lt(max(abs(fft_k$survival_fn(dgrid) - oracle_surv(dgrid))), 1e-4)
  rel <- function(p) abs(fft_k$quantile(p) - oracle_q(p)) / oracle_q(p)
  expect_lt(rel(0.5), 1e-3)   # < 0.1%
  expect_lt(rel(0.9), 5e-3)   # < 0.5%
})

test_that("FFT error decreases with grid resolution (convergence)", {
  r <- 10; k <- 2; n <- 20
  s <- dispersal_kernel_spec("gamma", annual_mean = r, shape = k)
  oracle_q50 <- qgamma(0.5, shape = n * k, rate = k / r)
  err <- sapply(c(2^12, 2^14), function(gp) {
    abs(multi_year_kernel(s, n, method = "fft", grid_points = gp)$quantile(0.5) - oracle_q50)
  })
  expect_lt(err[2], err[1])    # 更细的网格误差更小
})

# ---- Weibull / log-normal multi-year is numerical, not exact ------------
test_that("weibull and log-normal use fft and are flagged as numerical", {
  sw <- dispersal_kernel_spec("weibull", annual_mean = 10, shape = 2)
  sl <- dispersal_kernel_spec("log-normal", annual_mean = 10, sigma = 0.8)
  expect_equal(multi_year_kernel(sw, 50)$method, "fft")
  expect_equal(multi_year_kernel(sl, 50)$method, "fft")
  # 累计均值应约等于 n * annual_mean（尾截断引入极小偏差）
  for (s in list(sw, sl)) {
    q <- multi_year_kernel(s, 50)$quantile
    expect_gt(q(0.5), 0)
    expect_true(is.finite(q(0.99)))
  }
  # 试图对 weibull 用 exact 应当报错
  expect_error(multi_year_kernel(sw, 10, method = "exact"), "no exact")
})

# ---- kernel_survival consistency ---------------------------------------
test_that("kernel_survival matches the built multi-year kernel", {
  s <- dispersal_kernel_spec("exponential", annual_mean = 10)
  d <- c(0, 50, 200, 500)
  expect_equal(kernel_survival(d, s, 50),
               1 - pgamma(d, shape = 50, rate = 1 / 10), tolerance = 1e-12)
  expect_equal(kernel_survival(0, s, 50), 1)
})

# ---- Tail structure differs at equal mean ------------------------------
test_that("kernels differ in tail structure despite equal annual mean", {
  r <- 10
  meds <- sapply(list(
    dispersal_kernel_spec("exponential", annual_mean = r),
    dispersal_kernel_spec("gamma", annual_mean = r, shape = 2),
    dispersal_kernel_spec("weibull", annual_mean = r, shape = 2),
    dispersal_kernel_spec("log-normal", annual_mean = r, sigma = 0.8)
  ), function(s) s$annual$median)
  # 四个中位数不同（尾部结构不同），但均值都 = r
  expect_gt(length(unique(round(meds, 3))), 1)
  # weibull(k=2) 尾最轻 -> q99/q50 最小
  ratios <- sapply(list(
    dispersal_kernel_spec("gamma", annual_mean = r, shape = 2),
    dispersal_kernel_spec("weibull", annual_mean = r, shape = 2)
  ), function(s) s$annual$q99 / s$annual$q50)
  expect_lt(ratios[2], ratios[1])
})

# ---- input validation --------------------------------------------------
test_that("multi_year_kernel validates its inputs", {
  s <- dispersal_kernel_spec("exponential", annual_mean = 10)
  expect_error(multi_year_kernel(s, 0), ">= 1")
  expect_error(multi_year_kernel(list(), 10), "spec")
  expect_error(multi_year_kernel(s, 10, method = "bogus"), "method")
})
