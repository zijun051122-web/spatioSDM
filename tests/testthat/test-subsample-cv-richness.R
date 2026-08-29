test_that("spatial_block_cv returns k contiguous folds", {
  xy <- cbind(x = runif(60, 0, 100), y = runif(60, 0, 100))
  folds <- spatial_block_cv(xy, k = 5, seed = 1)
  expect_length(folds, 60)
  expect_equal(length(unique(folds)), 5)
  expect_true(all(folds %in% 1:5))
})

test_that("spatial_block_cv rejects bad k", {
  xy <- cbind(x = runif(5), y = runif(5))
  expect_error(spatial_block_cv(xy, k = 10))
})

test_that("env_subsample removes duplicates in environmental space", {
  er <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10,
                    ymin = 0, ymax = 10, vals = rnorm(100))
  pts <- terra::vect(terra::spatSample(terra::ext(er), 40, lonlat = FALSE))
  sub <- env_subsample(pts, er, nbins = 5)
  expect_s4_class(sub, "SpatVector")
  expect_lt(nrow(sub), 40)
  expect_true(".bin" %in% names(sub))
})

test_that("stack_richness sums species", {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  s1 <- r; terra::values(s1) <- c(1, 1, 0, 0, rep(0, 12))
  s2 <- r; terra::values(s2) <- c(1, 0, 1, 0, rep(0, 12))
  s3 <- r; terra::values(s3) <- c(1, 1, 1, 0, rep(0, 12))
  rich <- stack_richness(c(s1, s2, s3))
  expect_equal(rich[1, 1][1, 1], 3)
  expect_equal(rich[1, 2][1, 1], 2)
  expect_equal(rich[1, 3][1, 1], 2)
})

test_that("richness_diff subtracts maps", {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  a <- r; terra::values(a) <- 2
  b <- r; terra::values(b) <- 1
  d <- richness_diff(a, b)
  expect_equal(d[2, 2][1, 1], 1)
})

test_that("stack_richness supports group factor", {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  s1 <- r; terra::values(s1) <- c(1, 1, 0, 0, rep(0, 12))
  s2 <- r; terra::values(s2) <- c(1, 0, 1, 0, rep(0, 12))
  s3 <- r; terra::values(s3) <- c(1, 1, 1, 0, rep(0, 12))
  rich <- stack_richness(c(s1, s2, s3), group = c("A", "A", "B"))
  expect_equal(terra::nlyr(rich), 3)   # A, B, total
  expect_equal(names(rich), c("A", "B", "total"))
  # Group A = s1 + s2, so cell1 = 2; total cell1 = 3
  expect_equal(rich$A[1, 1][1, 1], 2)
  expect_equal(rich$total[1, 1][1, 1], 3)
})

test_that("stack_richness errors on mismatched group length", {
  r <- terra::rast(nrows = 3, ncols = 3, vals = 1)
  expect_error(stack_richness(c(r, r), group = c("A")), "group")
})

test_that("env_subsample handles missing environmental values", {
  er <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10,
                    ymin = 0, ymax = 10, vals = rnorm(100))
  er[1:10] <- NA                       # some cells have NA env
  pts <- terra::vect(terra::spatSample(terra::ext(er), 40, lonlat = FALSE))
  sub <- env_subsample(pts, er, nbins = 5)
  expect_s4_class(sub, "SpatVector")
  expect_true(nrow(sub) > 0)
})

test_that("spatial_block_cv checkerboard and environmental return valid folds", {
  xy <- cbind(x = runif(80, 0, 100), y = runif(80, 0, 100))
  cb <- spatial_block_cv(xy, k = 4, method = "checkerboard", size = 20)
  expect_equal(sort(unique(cb)), 1:4)

  env <- terra::rast(nrows = 15, ncols = 15, vals = rnorm(225))
  names(env) <- "bio1"
  pts <- terra::vect(terra::spatSample(terra::ext(env), 50, lonlat = FALSE))
  env_folds <- spatial_block_cv(pts, k = 3, method = "environmental", env = env)
  expect_equal(sort(unique(env_folds)), 1:3)
})
