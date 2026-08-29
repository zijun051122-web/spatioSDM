test_that("fit_ensemble builds a model per method", {
  d <- make_sdm_data(n = 150)
  ens <- fit_ensemble(d$occ, d$env, bg = d$bg,
                      methods = c("glm", "gbm", "maxnet"), nrep = 1)
  expect_s3_class(ens, "spatioSDM_ensemble")
  expect_length(ens, 3)
})

test_that("fit_ensemble creates replicates when nrep > 1", {
  d <- make_sdm_data(n = 150)
  ens <- fit_ensemble(d$occ, d$env, bg = d$bg,
                      methods = c("glm", "gbm"), nrep = 2, seed = 1)
  expect_length(ens, 4)
  expect_true("glm_rep1" %in% names(ens))
  expect_true("gbm_rep2" %in% names(ens))
})

test_that("ensemble_project aggregates to raster with uncertainty layers", {
  d <- make_sdm_data(n = 150)
  ens <- fit_ensemble(d$occ, d$env, bg = d$bg,
                      methods = c("glm", "gbm", "maxnet"), nrep = 1)
  out <- ensemble_project(ens, d$env, metrics = c("median", "mean", "sd", "cv"))
  expect_s4_class(out, "SpatRaster")
  expect_equal(terra::nlyr(out), 4)
  expect_equal(names(out), c("median", "mean", "sd", "cv"))

  v <- terra::values(out, mat = TRUE)
  # median/mean in [0,1], sd >= 0, cv >= 0
  expect_true(all(v[, "median"] >= 0 & v[, "median"] <= 1, na.rm = TRUE))
  expect_true(all(v[, "sd"] >= 0, na.rm = TRUE))
  expect_true(all(v[, "cv"] >= 0, na.rm = TRUE))
})

test_that("ensemble_project returns data.frame for tabular input", {
  d <- make_sdm_data(n = 150)
  ens <- fit_ensemble(d$occ, d$env, bg = d$bg, methods = c("glm", "gbm"), nrep = 1)
  vals <- terra::values(d$env, mat = TRUE)
  vals <- vals[stats::complete.cases(vals), , drop = FALSE][1:20, , drop = FALSE]
  out <- ensemble_project(ens, vals, metrics = c("median", "mean", "sd"))
  expect_s3_class(out, "data.frame")
  expect_equal(names(out), c("median", "mean", "sd"))
  expect_true(all(out$median >= 0 & out$median <= 1))
})

test_that("ensemble_project accepts a plain list of fits", {
  d <- make_sdm_data(n = 150)
  m1 <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  m2 <- fit_sdm(d$occ, d$env, bg = d$bg, method = "gbm")
  out <- ensemble_project(list(m1, m2), d$env, metrics = c("median", "sd"))
  expect_s4_class(out, "SpatRaster")
  expect_equal(terra::nlyr(out), 2)
})

test_that("predict method dispatches to ensemble_project", {
  d <- make_sdm_data(n = 150)
  ens <- fit_ensemble(d$occ, d$env, bg = d$bg, methods = c("glm", "gbm"), nrep = 1)
  out <- predict(ens, d$env, metrics = c("mean", "sd"))
  expect_s4_class(out, "SpatRaster")
  expect_equal(names(out), c("mean", "sd"))
})
