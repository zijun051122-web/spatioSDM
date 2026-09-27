# Supplementary tests targeting uncovered branches (coverage gap-filling).

test_that("dispersal kernels with explicit shape parameters", {
  # weibull with explicit shape
  kw <- dispersal_kernel("weibull", rate = 10, shape = 1.2)
  expect_equal(kw(0), 1)
  # normal with explicit shape (sd)
  kn <- dispersal_kernel("normal", rate = 10, shape = 5)
  expect_equal(kn(0), 1)
  # gamma with explicit shape
  kg <- dispersal_kernel("gamma", rate = 10, shape = 2)
  expect_equal(kg(0), 1)
})

test_that("dispersal kernel composite rejects invalid mix_frac", {
  expect_error(dispersal_kernel("composite", rate = 10, mix_frac = 1.5),
               "mix_frac")
})

test_that("constrain_dispersal warns and rescales out-of-range suitability", {
  s <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 0, ymax = 10,
                   crs = "EPSG:3857")
  terra::values(s) <- seq(0, 2, length.out = 100)   # > 1
  src <- terra::rast(s); terra::values(src) <- 0; src[1, 1] <- 1
  expect_warning(inv <- constrain_dispersal(s, src, rate = 5), "rescaled")
  expect_true(all(terra::values(inv, na.rm = TRUE) >= 0, na.rm = TRUE))
})

test_that("constrain_dispersal rejects resistance + anisotropy", {
  s <- terra::rast(nrows = 10, ncols = 10, vals = 0.5)
  src <- terra::rast(s); terra::values(src) <- 0; src[1, 1] <- 1
  expect_error(constrain_dispersal(s, src, rate = 5, resistance = s,
                                   direction = 0, anisotropy = 2),
               "resistance")
})

test_that("fit_ensemble parallel path (wrap/unwrap) works", {
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")
  d <- make_sdm_data(n = 120)
  ens <- fit_ensemble(d$occ, d$env, bg = d$bg, methods = c("glm", "gbm"),
                      nrep = 1, parallel = TRUE, workers = 2)
  expect_s3_class(ens, "spatioSDM_ensemble")
  expect_length(ens, 2)
})

test_that("tune_sdm parallel path works", {
  skip_if_not_installed("future")
  skip_if_not_installed("future.apply")
  d <- make_sdm_data(n = 120)
  res <- tune_sdm(d$occ, d$env, bg = d$bg, method = "glm", k = 3,
                  param_grid = NULL, parallel = TRUE, workers = 2)
  expect_s3_class(res$best_model, "spatioSDM_fit")
})

test_that("ensemble_project rejects non-fit input", {
  expect_error(ensemble_project(list(1, 2, 3), terra::rast(nrows = 3, ncols = 3)),
               "spatioSDM")
})

test_that("fit_ensemble bootstrap resamples absence", {
  d <- make_sdm_data(n = 120)
  absence <- terra::vect(terra::spatSample(terra::ext(d$env), 100, lonlat = FALSE))
  ens <- fit_ensemble(d$occ, d$env, absence = absence,
                      methods = c("glm"), nrep = 2, seed = 1)
  expect_s3_class(ens, "spatioSDM_ensemble")
  expect_length(ens, 2)
})

test_that("get_occurrences downloads multiple species", {
  skip_if_not_installed("rgbif")
  fake <- function(scientificName, hasCoordinate, limit, ...) {
    list(data = data.frame(decimalLongitude = c(10.123, 20.234),
                           decimalLatitude = c(40.456, 50.567),
                           coordinateUncertaintyInMeters = c(100, 100)))
  }
  local_mocked_bindings(occ_search = fake, .package = "rgbif")
  out <- get_occurrences(c("spA", "spB"), limit = 10, drop_rounded = FALSE)
  expect_type(out, "list")
  expect_equal(names(out), c("spA", "spB"))
  expect_s4_class(out$spA, "SpatVector")
})

test_that("get_occurrences errors on empty result", {
  skip_if_not_installed("rgbif")
  local_mocked_bindings(
    occ_search = function(...) list(data = data.frame()),
    .package = "rgbif")
  expect_error(get_occurrences("nope"), "No occurrence records")
})
