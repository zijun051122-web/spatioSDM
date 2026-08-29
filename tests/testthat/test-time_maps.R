test_that("time maps encode binary presence patterns", {
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  m1 <- r; terra::values(m1) <- c(1, 1, 0, 0, 0, rep(0, 20))
  m2 <- r; terra::values(m2) <- c(1, 0, 1, 0, 0, rep(0, 20))
  m3 <- r; terra::values(m3) <- c(1, 1, 1, 0, 0, rep(0, 20))

  tm <- create_time_maps(c(m1, m2, m3), codes = "integer")

  # 111 -> 7, 101 -> 5, 011 -> 3
  expect_equal(tm[1, 1][1, 1], 7)
  expect_equal(tm[1, 2][1, 1], 5)
  expect_equal(tm[1, 3][1, 1], 3)
})

test_that("time maps need at least two periods", {
  r <- terra::rast(nrows = 3, ncols = 3)
  expect_error(create_time_maps(r), "two time periods")
})

test_that("factor output attaches readable labels", {
  r <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3, ymin = 0, ymax = 3)
  m1 <- r; terra::values(m1) <- c(1, 1, 0, 0, 0, 0, 0, 0, 0)
  m2 <- r; terra::values(m2) <- c(1, 0, 1, 0, 0, 0, 0, 0, 0)
  tm <- create_time_maps(c(m1, m2), codes = "factor")
  cats <- terra::cats(tm)[[1]]
  expect_true("label" %in% names(cats))
})
