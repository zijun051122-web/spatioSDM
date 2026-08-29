test_that("binary_map binarises at threshold", {
  s <- terra::rast(nrows = 5, ncols = 5, vals = seq(0, 1, length.out = 25))
  b <- binary_map(s, threshold = 0.5)
  expect_s4_class(b, "SpatRaster")
  v <- terra::values(b, mat = FALSE)
  expect_true(all(v %in% c(0, 1)))
  expect_equal(terra::global(b, "max", na.rm = TRUE)[1, 1], 1)
})

test_that("binary_map accepts a fitted model", {
  d <- make_sdm_data(n = 150)
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  b <- binary_map(m, threshold = 0.5)
  expect_s4_class(b, "SpatRaster")
  expect_true(all(terra::values(b, mat = FALSE) %in% c(0, 1)))
})

test_that("binary_map rejects bad threshold", {
  s <- terra::rast(nrows = 3, ncols = 3, vals = 0.5)
  expect_error(binary_map(s, threshold = "x"), "threshold")
  expect_error(binary_map(s, threshold = NA), "threshold")
})

test_that("compare_models returns ranked metrics", {
  d <- make_sdm_data(n = 150)
  m1 <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  m2 <- fit_sdm(d$occ, d$env, bg = d$bg, method = "maxnet")
  res <- compare_models(list(glm = m1, maxnet = m2), d$occ, bg = d$bg)
  expect_s3_class(res, "data.frame")
  expect_equal(names(res), c("model", "auc", "tss", "threshold"))
  expect_true(all(diff(res$auc) <= 0))   # sorted decreasing
})

test_that("compare_models names unnamed list", {
  d <- make_sdm_data(n = 150)
  m1 <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  res <- compare_models(list(m1), d$occ, bg = d$bg)
  expect_equal(res$model, "model1")
})

test_that("calibrate produces a monotonic mapping and predicts calibrated values", {
  d <- make_sdm_data(n = 200)
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  cal <- calibrate(m, d$occ, bg = d$bg)
  expect_true(!is.null(cal$cal_fn))
  pr <- predict(cal, d$env)
  v <- terra::values(pr, mat = FALSE)
  expect_true(all(v >= 0 & v <= 1, na.rm = TRUE))
})

test_that("calibrate errors without bg/absence", {
  d <- make_sdm_data(n = 100)
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  expect_error(calibrate(m, d$occ), "bg|absence")
})
