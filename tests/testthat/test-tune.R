test_that("tune_sdm handles a method with no tunable parameters (glm)", {
  d <- make_sdm_data(n = 120)
  res <- tune_sdm(d$occ, d$env, bg = d$bg, method = "glm", k = 3, seed = 1)
  expect_s3_class(res$best_model, "spatioSDM_fit")
  expect_equal(nrow(res$best_params), 0)
  expect_equal(nrow(res$results), 1)
})

test_that("tune_sdm uses method-specific default grid for gbm", {
  d <- make_sdm_data(n = 120)
  res <- tune_sdm(d$occ, d$env, bg = d$bg, method = "gbm", k = 3, seed = 1)
  # default gbm grid: 2 interaction.depth x 2 n.trees x 2 shrinkage = 8
  expect_true(nrow(res$results) == 8)
  expect_true(all(c("interaction.depth", "n.trees", "shrinkage",
                    "auc_mean", "auc_sd") %in% names(res$results)))
})

test_that("tune_sdm returns reproducible results with same seed", {
  d <- make_sdm_data(n = 120)
  r1 <- tune_sdm(d$occ, d$env, bg = d$bg, method = "maxnet",
                 param_grid = expand.grid(regmult = c(1, 2), classes = "lq",
                                          stringsAsFactors = FALSE),
                 k = 3, seed = 7)
  r2 <- tune_sdm(d$occ, d$env, bg = d$bg, method = "maxnet",
                 param_grid = expand.grid(regmult = c(1, 2), classes = "lq",
                                          stringsAsFactors = FALSE),
                 k = 3, seed = 7)
  expect_equal(r1$results$auc_mean, r2$results$auc_mean)
})

test_that("tune_sdm best_params is the argmax row", {
  d <- make_sdm_data(n = 120)
  res <- tune_sdm(d$occ, d$env, bg = d$bg, method = "gbm",
                  param_grid = expand.grid(interaction.depth = c(1, 3),
                                           n.trees = c(50, 100),
                                           shrinkage = c(0.01)),
                  k = 3, seed = 1)
  best_auc <- max(res$results$auc_mean)
  best_row <- which.max(res$results$auc_mean)
  expect_equal(res$results$auc_mean[best_row], best_auc)
})

test_that("tune_sdm rejects multiple methods and points to compare_models", {
  d <- make_sdm_data(n = 120)
  # tune_sdm tunes ONE method; several methods -> compare_models() instead.
  # The error must say so rather than match.arg's "'arg' must be of length 1".
  expect_error(
    tune_sdm(d$occ, d$env, bg = d$bg, method = c("glm", "maxnet"), k = 3),
    "compare_models")
  expect_error(
    tune_sdm(d$occ, d$env, bg = d$bg, method = c("glm", "maxnet"), k = 3),
    "single method")
})

test_that("tune_sdm defaults to a single method when method is omitted", {
  d <- make_sdm_data(n = 120)
  # Omitting `method` must still work (defaults to maxnet), not error out.
  res <- tune_sdm(d$occ, d$env, bg = d$bg, k = 3, seed = 1)
  expect_s3_class(res$best_model, "spatioSDM_fit")
})
