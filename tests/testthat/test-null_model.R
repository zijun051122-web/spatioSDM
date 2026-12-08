test_that("null_auc returns the expected structure", {
  d <- make_sdm_data(n = 120)
  res <- null_auc(d$occ, d$env, bg = d$bg, method = "glm",
                  replicates = 5, seed = 1)
  expect_type(res$real_auc, "double")
  expect_length(res$null_aucs, 5)
  expect_true(res$p_value >= 0 && res$p_value <= 1)
  expect_true(res$percentile >= 0 && res$percentile <= 1)
  expect_equal(res$percentile, 1 - res$p_value + mean(res$null_aucs == res$real_auc))
})

test_that("null_auc real model clearly beats the null distribution on a strong gradient", {
  # make_sdm_data() builds occurrences from a strong, clean environmental
  # gradient (logistic in x1, x2), so the real model should trounce models
  # fit on randomly relocated points.
  d <- make_sdm_data(n = 120)
  res <- null_auc(d$occ, d$env, bg = d$bg, method = "glm",
                  replicates = 20, seed = 1)
  expect_true(res$real_auc > mean(res$null_aucs))
  expect_true(res$p_value < 0.1)
})

test_that("null_auc is reproducible with the same seed", {
  d <- make_sdm_data(n = 120)
  r1 <- null_auc(d$occ, d$env, bg = d$bg, method = "glm", replicates = 5, seed = 3)
  r2 <- null_auc(d$occ, d$env, bg = d$bg, method = "glm", replicates = 5, seed = 3)
  expect_equal(r1$null_aucs, r2$null_aucs)
  expect_equal(r1$real_auc, r2$real_auc)
})

test_that("null_auc requires bg or absence", {
  d <- make_sdm_data(n = 120)
  expect_error(
    null_auc(d$occ, d$env, method = "glm", replicates = 5),
    "bg.*absence"
  )
})

test_that("null_auc rejects non-positive replicates", {
  d <- make_sdm_data(n = 120)
  expect_error(
    null_auc(d$occ, d$env, bg = d$bg, method = "glm", replicates = 0),
    "replicates"
  )
})

test_that("null_auc works with method-specific extra args passed through", {
  d <- make_sdm_data(n = 120)
  res <- null_auc(d$occ, d$env, bg = d$bg, method = "randomForest",
                  replicates = 5, seed = 1, mtry = 1)
  expect_type(res$real_auc, "double")
  expect_length(res$null_aucs, 5)
})
