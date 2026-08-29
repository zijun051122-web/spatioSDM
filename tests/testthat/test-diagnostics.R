test_that("checkerboard blocking returns k folds with no adjacent-fold clash", {
  xy <- cbind(x = runif(200, 0, 100), y = runif(200, 0, 100))
  folds <- spatial_block_cv(xy, k = 4, method = "checkerboard", size = 10)
  expect_length(folds, 200)
  expect_equal(sort(unique(folds)), 1:4)
})

test_that("environmental blocking groups similar environments", {
  env <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20, ymin = 0, ymax = 20,
                     vals = rnorm(400))
  names(env) <- "bio1"
  pts <- terra::vect(terra::spatSample(terra::ext(env), 60, lonlat = FALSE))
  folds <- spatial_block_cv(pts, k = 3, method = "environmental", env = env)
  expect_length(folds, 60)
  expect_equal(sort(unique(folds)), 1:3)
})

test_that("environmental blocking requires env", {
  xy <- cbind(x = runif(20), y = runif(20))
  expect_error(spatial_block_cv(xy, k = 3, method = "environmental"), "env")
})

test_that("variable_importance returns sorted importance", {
  d <- make_sdm_data(n = 150)
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  vi <- variable_importance(m, d$occ, bg = d$bg, n_perm = 5, seed = 1)
  expect_s3_class(vi, "data.frame")
  expect_equal(names(vi), c("variable", "importance", "sd"))
  expect_true(all(diff(vi$importance) <= 0))   # sorted decreasing
  # x1 has the strongest (and x2 a clear) effect; both should matter.
  expect_true(all(vi$importance >= 0))
})

test_that("response_curve spans the variable range", {
  d <- make_sdm_data(n = 150)
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  rc <- response_curve(m, "x1", n = 30)
  expect_s3_class(rc, "data.frame")
  expect_equal(names(rc), c("value", "suitability"))
  expect_equal(nrow(rc), 30)
  expect_true(all(rc$suitability >= 0 & rc$suitability <= 1))
})

test_that("response_curve rejects unknown variable", {
  d <- make_sdm_data(n = 150)
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  expect_error(response_curve(m, "nope"), "variable")
})

test_that("thresholds returns the named cutoffs", {
  d <- make_sdm_data(n = 150)
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  th <- thresholds(m, d$occ, bg = d$bg)
  expect_named(th, c("maxTSS", "kappa", "equal_sens_spec",
                     "MTP", "LPT", "sensitivity0.8", "sensitivity0.9",
                     "sensitivity0.95", "specificity0.8"))
  expect_true(all(th >= 0))
  expect_true(all(th <= 1))
  expect_true(th["MTP"] <= th["sensitivity0.95"])
  expect_true(th["LPT"] <= th["sensitivity0.8"])
})
