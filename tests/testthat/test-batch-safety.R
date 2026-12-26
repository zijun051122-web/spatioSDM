test_that("a whole missing surface and off-grid sources are not extinctions", {
  set.seed(34)
  r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10000,
                   ymin = 0, ymax = 10000, crs = "EPSG:32612", vals = stats::rnorm(100))
  xy <- terra::xyFromCell(r, 1:50)
  j <- list(occ = xy[1:20, ], absence = xy[21:50, ], rate_km = 5,
            source = matrix(c(1e6, 1e6), nrow = 1))
  run <- function(s, z, output = NULL) {
    run_sdm_batch(list(A = s), list(base = r, future = z), list(test = c("2022" = "future")),
                  2020, method = "glm", threshold = 0.3, output = output)
  }
  expect_error(run(j, r), "No source points")
  j$source <- j$occ
  na <- terra::setValues(r, NA_real_)
  expect_error(run(j, na), "No complete")
  expect_error(run(j, na, tempfile()), "No complete")
})

test_that("projected k-d tree matches cell-to-point distances", {
  skip_if_not_installed("FNN")
  set.seed(49)
  r <- terra::rast(nrows = 46, ncols = 50, xmin = 0, xmax = 50000,
                   ymin = 0, ymax = 46000, crs = "EPSG:32612", vals = 0.7)
  xy <- terra::xyFromCell(r, sample(terra::ncell(r), 150))
  xy[, 2] <- xy[, 2] + 75
  v <- terra::vect(xy, crs = terra::crs(r))
  d <- terra::values(terra::distance(r, v), mat = FALSE) / 1000
  k <- dispersal_kernel_spec("exponential", 2)
  out <- .project_dispersal(r, v, rate = NULL, kernel = k, elapsed_years = 2, gate = 0.5)
  p <- stats::pgamma(d, shape = 2, rate = 0.5, lower.tail = FALSE)
  expect_equal(terra::values(out$probability, mat = FALSE), p, tolerance = 1e-10)
  expect_equal(terra::values(out$reached, mat = FALSE), as.numeric(p >= 0.5))
})
