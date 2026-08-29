# Helper to build abundance data with a clear environmental gradient.
make_adm_data <- function(n = 200) {
  set.seed(7)
  env <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30, ymin = 0, ymax = 30)
  x <- terra::init(env, "col") / 30; names(x) <- "x1"
  y <- terra::init(env, "row") / 30; names(y) <- "x2"
  env <- c(x, y)
  v <- terra::values(env, mat = TRUE)
  v <- v[stats::complete.cases(v), , drop = FALSE]
  valid <- which(stats::complete.cases(terra::values(env, mat = TRUE)))
  # abundance increases with x1, decreases with x2
  lambda <- exp(1 + 3 * v[, "x1"] - 3 * v[, "x2"])
  cells <- sample(valid, size = n, prob = lambda)
  crd <- terra::xyFromCell(env, cells)
  abund <- rpois(n, lambda = exp(1 + 3 * crd[, 1] / 30 - 3 * crd[, 2] / 30))
  occ <- terra::vect(crd, crs = terra::crs(env))
  occ$abund <- abund
  list(env = env, occ = occ)
}

test_that("fit_adm poisson fits and predicts abundance", {
  d <- make_adm_data()
  m <- fit_adm(d$occ, d$env, field = "abund", method = "poisson")
  expect_s3_class(m, "spatioSDM_adm_fit")
  r <- predict(m, d$env)
  expect_s4_class(r, "SpatRaster")
  v <- terra::values(r, mat = FALSE)
  expect_true(all(v >= 0, na.rm = TRUE))
})

test_that("fit_adm supports negbin and gam_poisson", {
  d <- make_adm_data()
  for (method in c("negbin", "gam_poisson")) {
    # glm.nb may emit a non-fatal "iteration limit reached" theta message on
    # small data; the fit still succeeds.
    m <- suppressWarnings(fit_adm(d$occ, d$env, field = "abund", method = method))
    expect_s3_class(m, "spatioSDM_adm_fit")
    pr <- predict(m, d$env)
    expect_true(all(terra::values(pr, mat = FALSE) >= 0, na.rm = TRUE))
  }
})

test_that("fit_adm validates field and abundance", {
  d <- make_adm_data()
  expect_error(fit_adm(d$occ, d$env, field = "nope"), "field")
  bad <- d$occ; bad$abund[1] <- -1
  expect_error(fit_adm(bad, d$env, field = "abund"), "non-negative")
})

test_that("fit_nested_sdm runs two stages and augments predictors", {
  d <- make_sdm_data(n = 150)
  m <- fit_nested_sdm(d$occ, d$env, bg = d$bg, method = "glm", coarse_fact = 3)
  expect_s3_class(m, "spatioSDM_fit")
  expect_true(".coarse_pred" %in% m$varnames)
  # The nested model's stored env includes the coarse-prediction layer.
  pr <- predict(m, m$env)
  expect_s4_class(pr, "SpatRaster")
  v <- terra::values(pr, mat = FALSE)
  expect_true(all(v >= 0 & v <= 1, na.rm = TRUE))
})

test_that("fit_nested_sdm rejects bad coarse_fact", {
  d <- make_sdm_data(n = 150)
  expect_error(fit_nested_sdm(d$occ, d$env, bg = d$bg, coarse_fact = 1),
               "coarse_fact")
})
