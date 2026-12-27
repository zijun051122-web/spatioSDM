# One row of kilometre-wide cells keeps the reference distances analytic.
rd_grid <- function(n = 5L, crs = "EPSG:3857") {
  r <- terra::rast(nrows = 1, ncols = n, xmin = 0, xmax = n * 1000,
                   ymin = 0, ymax = 1000, crs = crs, vals = seq_len(n) / n)
  names(r) <- "gradient"
  r
}

rd_history <- function(...) {
  x <- cbind(...)
  data.frame(site = LETTERS[as.vector(row(x))], cell = as.vector(row(x)),
             year = 1999 + as.vector(col(x)), detected = as.vector(x))
}

test_that("survey transitions, history and distance follow the same station", {
  h <- rd_history(c(1, 0, 0, 0), c(1, 0, 1, 1))
  h$site[8] <- "E"  # The two records in cell 4 are from different stations.
  h <- rbind(h, data.frame(site = "Z", cell = 2, year = 2001, detected = 1))
  fit <- fit_range_dynamics(h, rd_grid(), 2001, 1, "glm")
  expect_s3_class(fit, "range_dynamics")
  expect_equal(fit$state$positive, c(1, 3, 4))
  expect_equal(fit$state$transitions, 3)
  expect_equal(fit$state$rate_km, 2)
  expect_equal(fit$state$visits, c(2, 2, 2, 1, 0))
  expect_equal(fit$state$hits, c(2, 0, 1, 1, 0))
  expect_equal(fit$state$rho, 1 - 1.5 / 3 - .5 / 2)
  expect_true(fit$fallback)
  expect_equal(fit$selected, "window")
  expect_equal(fit$weight, .5)
  expect_true(is.na(fit$scores$mse))
  rev_fit <- fit_range_dynamics(h[nrow(h):1, ], rd_grid(), 2001, 1, "glm")
  expect_equal(rev_fit$state, fit$state)
  feet <- fit_range_dynamics(h, rd_grid(crs = "EPSG:2263"), 2001, 1, "glm")
  expect_equal(feet$state$rate_km, 2 * 1200 / 3937)
})

test_that("two-year retention and station memory match hand calculations", {
  h <- rd_history(c(1, 1, 0, 0), c(1, 1, 1, 0))
  g <- rd_grid()
  fit <- fit_range_dynamics(h, g, 2001, 2, "glm")
  s <- c(g * 0 + .5, g * 0 + .5)
  out <- range_dynamics_series(s, c(2001, 2003), fit)
  base <- c(1, 1, 1, 0, 0)
  p <- (c(2, 2, 1, 0, 0) + 2 * .75) / c(4, 4, 4, 4, 2)
  r <- (1 - 1.5 / 3 - .5 / 3)^2
  free <- base * r + (1 - r) * p
  local <- free * exp(-c(0, 0, 0, 1, 2) / 2)
  expected <- (local + free) / 2
  expect_equal(terra::values(out$invadable, mat = FALSE), expected)
  expect_equal(unname(terra::values(out$binary)), unname(cbind(base, expected >= .5)))
  expect_equal(names(out$invadable), "y2003")
  expect_equal(names(out$binary), c("y2001", "y2003"))
  expect_equal(out$stats$NumberCells, c(3, sum(expected >= .5)))
  expect_equal(out$stats$year, c(2001, 2003))
})

test_that("binary sources give exact Gamma tails for all four shapes", {
  g <- rd_grid()
  fit <- fit_range_dynamics(rd_history(c(1, 0)), g, 2000, 3, "glm", rate_km = 1)
  s <- c(g * 0 + .5, g * 0 + .5)
  d <- 0:4
  ref <- list(window = exp(-d / 3), annual = exp(-d) * (1 + d + d^2 / 2),
              broad = 2 * stats::pnorm(-sqrt(d / 3)),
              narrow = exp(-2 * d / 3) * (1 + 2 * d / 3))
  for (k in names(ref)) {
    out <- range_dynamics_series(s, c(2000, 2003), fit, weight = 1, kernel = k,
                                 persistence = FALSE, memory = FALSE)
    expect_equal(terra::values(out$invadable, mat = FALSE), .5 * ref[[k]])
    expect_equal(out$stats$NumberCells, c(1, 1))  # Includes exactly .5.
  }
  empty <- range_dynamics_series(s, c(2000, 2003), fit, source = g * 0, weight = 1)
  expect_equal(terra::values(empty$invadable, mat = FALSE), rep(0, 5))
})

test_that("soft propagation matches direct midpoint integration over nested sources", {
  g <- rd_grid()
  fit <- fit_range_dynamics(rd_history(c(1, 0)), g, 2000, c(1, 1), "glm",
                            levels = 8, rate_km = 2)
  s <- g * 0 + .5
  forecast <- function(update, weight = 1) {
    out <- range_dynamics_series(c(s, s, s), 2000:2002, fit, weight = weight,
                                 update = update, threshold = .3,
                                 persistence = FALSE, memory = FALSE)
    unname(terra::values(out$invadable))
  }
  q <- .5 * exp(-(0:4) / 2)
  direct <- function(u) {
    src <- which(q >= u)
    if (!length(src)) return(rep(0, 5))
    vapply(1:5, function(i) .5 * exp(-min(abs(src - i)) / 2), numeric(1))
  }
  soft <- cbind(q, rowMeans(vapply((1:8 - .5) / 8, direct, numeric(5))))
  expect_equal(forecast("soft"), unname(soft))
  expect_equal(forecast("binary"), unname(cbind(q, direct(.3))))
  expect_equal(forecast("fixed"), unname(cbind(q, q)))
  expect_equal(forecast("soft", .25), unname(.25 * soft + .75 * .5))
})

test_that("forward validation respects cutoffs and minimizes equal-origin loss", {
  a <- c(1, 0, 0, 1, 1, 0, 0, 1)
  b <- c(0, 1, 0, 1, 1, 0, 1, 0)
  h <- rd_history(a, b, b, b, b, a, a)
  run <- function(x) fit_range_dynamics(x, rd_grid(8), 2006, c(1, 1), "glm",
                                        folds = 5, rate_km = 17)
  fit <- run(h)
  expect_equal(fit$state$rate_km, 17)  # Only the final forecast can use this rate.
  expect_false(fit$fallback)
  expect_length(fit$skipped, 0)
  f <- fit$folds
  expect_setequal(f$origin, 2001:2005)
  expect_equal(f$year, f$origin + f$step)
  expect_equal(nrow(f), 4 * (4 * 2 + 1))
  expect_true(all(f$year <= 2006 & f$n == 8 & f$rate_km == 1))
  expect_equal(f$constrained, f$free + 2 * f$cross + f$square)
  for (k in unique(f$kernel)) {
    x <- f[f$kernel == k, ]
    score <- fit$scores[fit$scores$kernel == k, ]
    loss <- function(w) {
      errors <- x$free + 2 * w * x$cross + w^2 * x$square
      mean(tapply(errors, x$origin, mean))
    }
    best <- stats::optimize(loss, c(0, 1), tol = 1e-10)
    expect_equal(score$mse, min(loss(0), loss(1), best$objective), tolerance = 1e-9)
    expect_equal(loss(score$weight), score$mse)
    expect_true(score$weight > 0 && score$weight < 1)
    expect_equal(score$weight, best$minimum, tolerance = 1e-6)
  }
  expect_equal(fit$selected, fit$scores$kernel[which.min(fit$scores$mse)])
  expect_equal(fit$weight, fit$scores$weight[fit$scores$kernel == fit$selected])
  # Changing the first held-out response changes its score, but cannot supply
  # the sources or history for the second step from that same origin.
  h$detected[h$year == 2005] <- 1 - a
  altered <- run(h)$folds
  unchanged <- f$year < 2005 | (f$origin == 2004 & f$year == 2006)
  expect_equal(altered[unchanged, ], f[unchanged, ])
  expect_false(isTRUE(all.equal(altered$free[f$year == 2005], f$free[f$year == 2005])))
})

test_that("automatic retention compares both paths on exactly the same origins", {
  a <- c(1, 0, 0, 1, 1, 0, 0, 1)
  b <- c(0, 1, 0, 1, 1, 0, 1, 0)
  h <- rd_history(a, b, b, b, b, a, a)
  e <- rd_grid(8)
  run <- function(mode) fit_range_dynamics(h, e, 2006, c(1, 1), "glm", retention = mode)
  s <- run("auto")
  expect_equal(nrow(s$scores), 8)
  expect_equal(s$folds$year[s$folds$persistence], s$folds$year[!s$folds$persistence])
  for (mode in c("on", "off")) {
    fixed <- run(mode)
    sc <- s$scores[s$scores$persistence == fixed$persistence, ]
    expect_identical(fixed$persistence, mode == "on")
    expect_equal(sc$mse, fixed$scores$mse)
    expect_equal(sc$weight, fixed$scores$weight)
    x <- c(e, e, e)
    automatic <- range_dynamics_series(x, 2006:2008, fixed)
    manual <- range_dynamics_series(x, 2006:2008, fixed, persistence = mode == "on")
    expect_equal(terra::values(automatic$invadable), terra::values(manual$invadable))
  }
  expect_identical(s$persistence, s$scores$persistence[which.min(s$scores$mse)])
  expect_error(run("sometimes"))
})

test_that("origins without historical gains are audited, never fit on future gains", {
  a <- c(1, 0, 0, 1)
  h <- rd_history(a, a, a, c(1, 1, 0, 1))
  fit <- fit_range_dynamics(h, rd_grid(), 2003, 1, "glm")
  expect_equal(fit$state$rate_km, 1)
  expect_setequal(names(fit$skipped), c("2001", "2002"))
  expect_true(fit$fallback)
  expect_equal(nrow(fit$folds), 0)
})

test_that("incomplete surveys and incompatible grids or forecasts fail early", {
  h <- rd_history(c(1, 0), c(1, 0))
  g <- rd_grid()
  run <- function(x = h, env = g, ...) fit_range_dynamics(x, env, 2001, 1, "glm", ...)
  expect_error(run(), "rate_km")
  expect_error(run(rbind(h, h[1, ])), "one observation")
  expect_error(run(transform(h, cell = c(2, 2, 1, 2))), "fixed cells")
  expect_error(run(transform(h, detected = 1)), "distinct baseline")
  expect_error(run(transform(h, detected = .1)), "Invalid survey")
  expect_error(run(rbind(h, transform(h[1, ], year = 2002))), "future year")
  expect_error(run(env = terra::rast(crs = "EPSG:4326")), "projected")
  expect_error(run(env = g * NA_real_, rate_km = 1), "Missing environment")
  expect_error(run(rate_km = -1), "rate_km")
  expect_error(run(levels = 1.5), "positive integer")
  fit <- run(rate_km = 1)
  s <- c(g, g)
  predict_range <- function(x = s, years = 2001:2002, ...)
    range_dynamics_series(x, years, fit, ...)
  expect_error(predict_range(years = c(2001, 2003)), "intervals")
  expect_error(predict_range(terra::shift(s, dx = 1)), "grids differ")
  expect_error(predict_range(s * 2), "Invalid forecast")
  expect_error(predict_range(memory = NA), "flags")
  expect_error(predict_range(weight = 1.1), "weight")
  expect_error(predict_range(kernel = "unknown"), "kernel")
  expect_error(predict_range(source = cbind(-5, -5)), "outside")
})
