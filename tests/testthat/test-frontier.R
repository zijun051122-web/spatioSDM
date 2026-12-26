# Direct reference via dispersal_series, plus independent distance and
# finite-distribution oracles. All maps below have 1 km spacing unless noted.
frontier_grid <- function(n = 3L) {
  terra::rast(nrows = 1, ncols = n, xmin = 0, xmax = 1000 * n,
              ymin = 0, ymax = 1000, crs = "EPSG:3857", vals = 1)
}

test_that("a relay halves the critical rate, with exact ties and dependent counts", {
  r <- frontier_grid()
  src <- terra::setValues(r, c(1, 0, 0))
  k <- dispersal_kernel_spec("exponential", 1.6)
  b <- 1 / log(2)
  rates <- c(1, b, b, 3)
  u <- dispersal_uncertainty_spec("samples", values = rates)
  f <- dispersal_frontier(c(r, r, r), 0:2, src, k, u)
  expect_equal(unname(terra::values(f$critical_rate)), b * cbind(c(0, 1, 2), c(0, 1, 1)))
  expect_equal(f$stats$saturation_probability, c(.25, .75))
  expect_equal(f$stats$occupied_at_rate, c(2, 3))
  expect_equal(f$stats$expected_gap, c(1, .5))
  expect_equal(f$stats$sd_occupied, sqrt(c(.5, .75)))
  expect_equal(as.vector(f$colonization_probability[[2]]), c(0, 0, .5))
  expect_equal(as.vector(f$loss_probability[[2]]), c(0, 0, 0))
  expect_equal(as.vector(f$occupancy_probability[[2]]), c(1, .75, .75))
  expect_equal(.frontier_sd(c(.5, .5)), 1)
})

test_that("all four entry points include the same rate at the binary boundary", {
  r <- frontier_grid(6)
  src <- terra::setValues(r, c(1, rep(0, 5)))
  for (n in c(1, 2)) {
    rate <- 5 / if (n == 1) log(2) else stats::qgamma(.5, n)
    k <- dispersal_kernel_spec("exponential", rate)
    u <- dispersal_uncertainty_spec("fixed", annual_mean = rate)
    f <- dispersal_frontier(c(r, r), c(0, n), src, k)
    s <- dispersal_series(c(r, r), c(0, n), src, kernel = k)
    d <- dispersal_diagnostics(src, r, spec = k, elapsed_years = n)
    mc <- dispersal_uncertainty(src, r, u, n, n_sim = 2)
    expect_equal(f$stats$saturation_probability, 1)
    expect_equal(s$stats$NumberCells[2], 6)
    expect_true(d$binary_saturation)
    expect_equal(mc$saturation_probability, 1)
  }
})

test_that("age, habitat loss and unequal intervals match complete enumeration", {
  r <- frontier_grid(5)
  src <- terra::setValues(r, c(1, 0, 0, 0, 0))
  mid <- terra::setValues(r, c(0, .3, .3, .3, 0))
  gap <- terra::setValues(r, c(0, .3, 0, .3, 1))
  habitat <- c(r, mid, mid, gap, r, r)
  years <- c(0, 1, 3, 4, 5, 7)
  rates <- c(.6, 1.6, 2.1, 3, 3, 5)
  u <- dispersal_uncertainty_spec("samples", values = rates)
  for (m in c(0, 2, 2.5)) {
    k <- dispersal_kernel_spec("gamma", 1.6, shape = 2)
    f <- dispersal_frontier(habitat, years, src, k, u, .25, .45, m)
    binary <- lapply(rates, function(rate) {
      run <- suppressWarnings(dispersal_series(habitat, years, src,
        kernel = dispersal_kernel_spec("gamma", rate, shape = 2),
        binary_threshold = .45, suitability_threshold = .25, maturity_years = m))
      unname(terra::values(run$binary))
    })
    counts <- vapply(binary, function(x) colSums(x[, -1]), numeric(5))
    expect_equal(f$stats$expected_occupied, rowMeans(counts))
    expect_equal(f$stats$sd_occupied, sqrt(rowMeans((counts - rowMeans(counts))^2)))
    for (j in seq_along(rates)) {
      expect_equal(unname(terra::values(f$critical_rate)) <= rates[j], binary[[j]][, -1] > 0)
    }
    delta <- lapply(binary, function(x) x[, -1] - x[, -ncol(x)])
    for (sign in c(1, -1)) {
      truth <- Reduce(`+`, lapply(delta, function(x) (x == sign) * 1)) / length(rates)
      actual <- if (sign == 1) f$colonization_probability else f$loss_probability
      expect_equal(unname(terra::values(actual)), truth)
    }
  }
})

test_that("continuous rate laws and kernel scale agree for both numerical and exact kernels", {
  r <- frontier_grid(4)
  src <- terra::setValues(r, c(1, 0, 0, 0))
  u <- dispersal_uncertainty_spec("lognormal", median = 2, q95 = 4)
  for (k in list(dispersal_kernel_spec("weibull", 1.7, shape = 1.4),
                 dispersal_kernel_spec("log-normal", 1.7, sigma = .6),
                 dispersal_kernel_spec("exponential", 1.7))) {
    z <- dispersal_frontier(c(r, r, r), c(0, 2, 4), src, k, u, reach_threshold = .75)
    b <- as.vector(z$critical_rate[[1]])
    expect_equal(kernel_survival((1:3) * 1.7 / b[-1], k, 2), rep(.75, 3), tolerance = 1e-7)
    expect_equal(as.vector(z$occupancy_probability[[1]]),
                 plnorm(b, log(2), log(2) / qnorm(.95), lower.tail = FALSE))
    series <- suppressWarnings(dispersal_series(c(r, r, r), c(0, 2, 4), src, kernel = k,
                               suitability_threshold = .5, binary_threshold = .75))
    expect_equal(z$stats$occupied_at_rate, series$stats$NumberCells[-1])
    d <- dispersal_diagnostics(src, r, spec = k, elapsed_years = 2)
    bounds <- d$fraction_reachable_bounds
    expect_true(all(bounds$lower <= unlist(d$fraction_reachable)))
    expect_true(all(bounds$upper >= unlist(d$fraction_reachable)))
  }
})

test_that("maturity is reset, missing cells break residence and extinction is absorbing", {
  r <- frontier_grid()
  src <- terra::setValues(r, c(1, 0, 0))
  missing <- terra::setValues(r, c(1, NA, 0))
  k <- dispersal_kernel_spec("exponential", 1.6)
  f <- dispersal_frontier(c(r, r, missing, r, r, r, r), 0:6, src, k, maturity_years = 2)
  expect_true(is.na(as.vector(f$critical_rate[[2]])[2]))
  expect_equal(f$stats$occupied_at_rate, c(2, 1, 2, 2, 2, 3))
  z <- dispersal_frontier(c(r, r * 0, r), 0:2, src, k)
  expect_equal(z$stats$saturation_rate, c(NA, Inf))
  expect_equal(z$stats$saturation_probability, c(NA, 0))
  expect_true(all(is.infinite(terra::values(z$critical_rate))))
  d <- dispersal_diagnostics(src * 0, r, spec = k, elapsed_years = 1)
  expect_equal(d$candidate_reach_probabilities, rep(0, 3))
  expect_equal(d$fraction_reachable_bounds$unresolved, integer(3))
})

test_that("blocked distances preserve physical scale across coordinates", {
  for (cr in c("EPSG:3857", "EPSG:2263", "EPSG:4326")) {
    ll <- cr == "EPSG:4326"
    width <- if (ll) .01 else 1000
    r <- terra::rast(nrows = 1, ncols = 4, xmin = 0, xmax = 4 * width,
                     ymin = -width / 2, ymax = width / 2, crs = cr, vals = 1)
    src <- terra::setValues(r, c(1, 0, 0, 0))
    b <- dispersal_frontier(c(r, r, r), 0:2, src)$critical_rate
    km <- if (ll) 6378.137 * pi / 180 * width else terra::linearUnits(r)
    expect_equal(as.vector(b[[2]]), km * c(0, 1, 1, 2) / log(2), tolerance = 1e-6)
  }
})

test_that("invalid gates and intervals fail before computing distances", {
  r <- frontier_grid()
  h <- c(r, r)
  expect_error(dispersal_frontier(h, 0:1, r, reach_threshold = 1), "reach_threshold")
  expect_error(dispersal_frontier(h, 0:1, r, suitability_threshold = NA_real_), "suitability_threshold")
  expect_error(dispersal_frontier(h, c(0, .5), r), "whole-year")
  expect_error(dispersal_frontier(h, 0:1, r, maturity_years = -1), "maturity_years")
  expect_error(dispersal_frontier(h, 0:1, r, "gamma"), "kernel")
  expect_error(dispersal_frontier(h, 0:1, r, uncertainty = 2), "uncertainty")
  expect_error(dispersal_frontier(c(r, 2 * r), 0:1, r), "Suitability")
  expect_error(dispersal_series(h, 0:1, r, 1, suitability_mode = "continuous",
                                suitability_threshold = .2), "binary")
})
