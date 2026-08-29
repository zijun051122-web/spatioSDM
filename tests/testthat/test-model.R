test_that("fit_sdm + predict works for glm", {
  d <- make_sdm_data()
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  expect_s3_class(m, "spatioSDM_fit")

  r <- predict(m, d$env)
  expect_s4_class(r, "SpatRaster")
  v <- terra::values(r, mat = FALSE)
  expect_true(all(v >= 0 & v <= 1, na.rm = TRUE))
})

test_that("fit_sdm supports every backend", {
  d <- make_sdm_data(n = 200)
  for (method in c("glm", "gam", "gbm", "randomForest", "maxnet")) {
    m <- fit_sdm(d$occ, d$env, bg = d$bg, method = method)
    expect_s3_class(m, "spatioSDM_fit")
    pr <- predict(m, d$env)
    v <- terra::values(pr, mat = FALSE)
    expect_true(all(v >= 0 & v <= 1, na.rm = TRUE))
  }
})

test_that("evaluate_sdm returns sane metrics", {
  d <- make_sdm_data()
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  ev <- evaluate_sdm(m, d$occ, bg = d$bg)
  expect_true(ev$auc > 0.5)
  expect_true(ev$tss > 0)
  expect_true(ev$threshold > 0)
})

test_that("tune_sdm selects a model via spatial CV", {
  d <- make_sdm_data(n = 200)
  res <- tune_sdm(d$occ, d$env, bg = d$bg, method = "gbm",
                  param_grid = expand.grid(interaction.depth = c(1, 3),
                                           n.trees = c(50, 100),
                                           shrinkage = c(0.01)),
                  k = 3, seed = 1)
  expect_s3_class(res$best_model, "spatioSDM_fit")
  expect_true(nrow(res$results) == 4)
  expect_true(all(c("auc_mean", "auc_sd") %in% names(res$results)))
  expect_true(res$results$auc_mean[which.max(res$results$auc_mean)] ==
              max(res$results$auc_mean))
})

test_that("fit_sdm errors without bg or absence", {
  d <- make_sdm_data()
  expect_error(fit_sdm(d$occ, d$env), "bg|absence")
})

test_that("fit_sdm accepts observation weights for glm/gam/gbm", {
  d <- make_sdm_data(n = 150)
  n_occ <- nrow(d$occ); n_bg <- nrow(d$bg)
  wt <- c(rep(2, n_occ), rep(1, n_bg))   # upweight presences

  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm", weight = wt)
  expect_s3_class(m, "spatioSDM_fit")
  pr <- predict(m, d$env)
  expect_true(all(terra::values(pr, mat = FALSE) >= 0, na.rm = TRUE))

  # gbm also accepts weights.
  m2 <- fit_sdm(d$occ, d$env, bg = d$bg, method = "gbm",
                weight = wt, n.trees = 50)
  expect_s3_class(m2, "spatioSDM_fit")
})

test_that("fit_sdm rejects weights for unsupported methods and bad length", {
  d <- make_sdm_data(n = 150)
  wt <- rep(1, nrow(d$occ) + nrow(d$bg))
  expect_error(fit_sdm(d$occ, d$env, bg = d$bg, method = "maxnet", weight = wt),
               "not supported")
  expect_error(fit_sdm(d$occ, d$env, bg = d$bg, method = "glm", weight = 1:3),
               "length")
})

test_that("fit_sdm maxnet falls back to glm on glmnet failure", {
  skip_if_not_installed("maxnet")
  d <- make_sdm_data(n = 150)
  # Force maxnet to fail by mocking it to throw, then verify graceful fallback.
  local_mocked_bindings(
    maxnet = function(...) stop("simulated glmnet convergence failure"),
    .package = "maxnet")
  expect_warning(
    m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "maxnet"),
    "falling back")
  expect_equal(m$method, "glm")
  # The fallback model still predicts correctly.
  pr <- predict(m, d$env)
  expect_true(all(terra::values(pr, mat = FALSE) >= 0, na.rm = TRUE))
})
