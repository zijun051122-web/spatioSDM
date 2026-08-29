test_that("clean_occurrences drops bad records and deduplicates", {
  lon <- c(10.12, 20.34, 0, NA, 10.12, 30.5)
  lat <- c(40.12, 50.34, 0, 40, 40.12, 60.5)
  unc <- c(100, 200, 100, 100, 100, 100)

  out <- .clean_occurrences(lon, lat, uncertainty = unc,
                            max_uncertainty = 100000, drop_rounded = FALSE)

  expect_s4_class(out, "SpatVector")
  # (0,0) removed, NA removed, duplicate (10.12,40.12) collapsed.
  expect_equal(nrow(out), 3)   # (10.12,40.12), (20.34,50.34), (30.5,60.5)
})

test_that("clean_occurrences removes rounded coordinates", {
  lon <- c(10.123, 20.3, 40.0)
  lat <- c(40.123, 50.4, 60.0)
  out <- .clean_occurrences(lon, lat, drop_rounded = TRUE)
  # 20.3 and 50.4 are one-decimal (rounded); 40.0/60.0 are whole degrees (kept).
  crd <- terra::crds(out)
  expect_true(any(crd[, 1] == 10.123))
  expect_false(any(crd[, 1] == 20.3))
})

test_that("clean_occurrences clips to extent", {
  lon <- c(10, 20, 30, 40)
  lat <- c(10, 20, 30, 40)
  ext <- terra::ext(5, 25, 5, 25)
  out <- .clean_occurrences(lon, lat, extent = ext, drop_rounded = FALSE)
  crd <- terra::crds(out)
  expect_equal(nrow(out), 2)   # only (10,10) and (20,20) inside
})

test_that("clean_occurrences errors when nothing survives", {
  expect_error(.clean_occurrences(c(0, 0), c(0, 0), drop_rounded = FALSE),
               "No occurrence")
})

test_that("clean_occurrences drops high uncertainty", {
  lon <- c(10, 20, 30)
  lat <- c(40, 50, 60)
  unc <- c(100, 999999, 50)   # 20,50 has huge uncertainty
  out <- .clean_occurrences(lon, lat, uncertainty = unc,
                            max_uncertainty = 100000, drop_rounded = FALSE)
  crd <- terra::crds(out)
  expect_equal(nrow(out), 2)   # (20,50) dropped
  expect_false(any(crd[, 1] == 20))
})
