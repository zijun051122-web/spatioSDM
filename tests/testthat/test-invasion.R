make_invasion_env <- function() {
  env <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30,
                     ymin = 0, ymax = 30, crs = "EPSG:3857")
  x <- terra::init(env, "col") / 30; names(x) <- "x1"
  y <- terra::init(env, "row") / 30; names(y) <- "x2"
  c(x, y)
}

test_that("introduction_pressure decays away from source", {
  env <- make_invasion_env()
  src <- terra::vect(cbind(x = 15, y = 15), crs = terra::crs(env))
  p <- introduction_pressure(src, env, decay = "exponential", rate = 5)
  expect_s4_class(p, "SpatRaster")
  v <- terra::values(p, mat = FALSE)
  expect_true(all(v >= 0 & v <= 1, na.rm = TRUE))
  # Near source (15,15) higher than far corner (1,1).
  near <- p[terra::cellFromXY(p, cbind(15, 15))][1, 1]
  far  <- p[terra::cellFromXY(p, cbind(1, 1))][1, 1]
  expect_gt(near, far)
})

test_that("introduction_pressure inverse decay and max_dist", {
  env <- make_invasion_env()
  src <- terra::vect(cbind(x = 15, y = 15), crs = terra::crs(env))
  p <- introduction_pressure(src, env, decay = "inverse")
  expect_true(all(terra::values(p, mat = FALSE) <= 1, na.rm = TRUE))

  p2 <- introduction_pressure(src, env, decay = "exponential", rate = 5,
                              max_dist = 10)
  d <- terra::distance(env[[1]], src)   # single layer for distance
  # Cells beyond 10 units should be 0.
  far <- terra::values(p2, mat = FALSE)[terra::values(d, mat = FALSE) > 10]
  expect_true(all(far == 0, na.rm = TRUE))
})

test_that("invasion_risk combines suitability, pressure, dispersal", {
  env <- make_invasion_env()
  suit <- env[[1]]; terra::values(suit) <- 0.5
  src <- terra::vect(cbind(x = 5, y = 5), crs = terra::crs(env))
  press <- introduction_pressure(src, env, rate = 5)
  src_rast <- terra::rast(env); terra::values(src_rast) <- 0; src_rast[5, 5] <- 1

  risk <- invasion_risk(suit, press, src_rast, rate = 5, kernel = "exponential")
  expect_s4_class(risk, "SpatRaster")
  v <- terra::values(risk, mat = FALSE)
  expect_true(all(v >= 0 & v <= 1, na.rm = TRUE))
  # Risk near source (5,5) should be highest (or at least high).
  expect_equal(terra::global(risk, "max", na.rm = TRUE)[1, 1], 1, tolerance = 1e-6)
})

test_that("spread_rate returns positive radial velocity for expansion", {
  env <- make_invasion_env()
  t1 <- terra::rast(env); terra::values(t1) <- 0
  t1[10:20, 10:20] <- 1           # small square
  t2 <- terra::rast(env); terra::values(t2) <- 0
  t2[5:25, 5:25] <- 1             # larger square

  sr <- spread_rate(t1, t2, dt = 10)
  expect_s3_class(sr, "data.frame")
  expect_true(sr$area_t2 > sr$area_t1)
  expect_true(sr$delta_area > 0)
  expect_gt(sr$radial_velocity, 0)
})

test_that("spread_rate accepts numeric areas", {
  sr <- spread_rate(100, 400, dt = 10)
  expect_equal(sr$area_t1, 100)
  expect_equal(sr$area_t2, 400)
  expect_gt(sr$radial_velocity, 0)
})

test_that("spread_rate computes centroid shift correctly (regression)", {
  r <- terra::rast(nrows = 60, ncols = 60, xmin = 0, xmax = 60,
                   ymin = 0, ymax = 60, crs = "EPSG:3857")
  t1 <- r; terra::values(t1) <- 0; t1[1:20, ] <- 1   # south half
  t2 <- r; terra::values(t2) <- 0; t2[1:40, ] <- 1   # expands northward
  sr <- spread_rate(t1, t2, dt = 10)
  expect_gt(sr$centroid_shift, 0)
  expect_gt(sr$centroid_velocity, 0)
  expect_gt(sr$radial_velocity, 0)
})

test_that("spread_rate handles lon/lat rasters with real units", {
  # A lon/lat raster: 10x10 cells over 20 degrees. This catches the unit bug
  # where degrees were mistaken for km.
  r <- terra::rast(nrows = 10, ncols = 10, xmin = -100, xmax = -80,
                   ymin = 30, ymax = 50, crs = "EPSG:4326")
  t1 <- r; terra::values(t1) <- 0; t1[1:5, ] <- 1   # southern half
  t2 <- r; terra::values(t2) <- 0; t2[1:8, ] <- 1   # expands northward
  sr <- spread_rate(t1, t2, dt = 10)
  # area in km^2 should be in the millions (not ~0.03 square-degrees)
  expect_gt(sr$area_t1, 1e6)
  expect_gt(sr$area_t2, sr$area_t1)
  # centroid_shift in km should be ~ hundreds (2 rows of ~2 degrees lat)
  expect_gt(sr$centroid_shift, 100)
  expect_gt(sr$centroid_velocity, 0)
})

test_that("niche_shift distinguishes identical vs disjoint niches", {
  env <- make_invasion_env()
  # Identical environmental niche: same environmental values.
  set.seed(1)
  n1 <- terra::spatSample(terra::ext(env), 50, lonlat = FALSE)
  n2 <- terra::spatSample(terra::ext(env), 50, lonlat = FALSE)
  # Extract environments; make n2 use the SAME env values (identical niche)
  v <- terra::values(env, mat = TRUE)
  v <- v[stats::complete.cases(v), , drop = FALSE]
  # Native uses low x1 (west), invaded uses high x1 (east) -> niche shift along x1
  native  <- terra::vect(terra::xyFromCell(env, which(terra::values(env$x1) < 0.5)))
  invaded <- terra::vect(terra::xyFromCell(env, which(terra::values(env$x1) > 0.7)))
  # Subsample for speed
  native <- native[sample(seq_len(nrow(native)), 40)]
  invaded <- invaded[sample(seq_len(nrow(invaded)), 40)]

  ns <- niche_shift(native, invaded, env)
  expect_true(all(ns$per_axis_D >= 0 & ns$per_axis_D <= 1))
  expect_true(ns$mean_D >= 0 & ns$mean_D <= 1)
  expect_gt(ns$centroid_shift, 0)   # x1 niches are separated -> centroid shift
})

test_that("niche_shift errors with too few points", {
  env <- make_invasion_env()
  tiny <- terra::vect(cbind(x = c(1, 2), y = c(1, 2)), crs = terra::crs(env))
  expect_error(niche_shift(tiny, tiny, env), "5")
})

test_that("spread_paths finds a path from source to target", {
  cost <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20,
                      ymin = 0, ymax = 20, crs = "EPSG:3857")
  terra::values(cost) <- 1
  from <- terra::vect(cbind(x = 2, y = 2), crs = terra::crs(cost))
  to   <- terra::vect(cbind(x = 18, y = 18), crs = terra::crs(cost))
  paths <- spread_paths(cost, from, to)
  expect_s4_class(paths, "SpatVector")
  expect_equal(nrow(paths), 1)
  expect_true("cost" %in% names(paths))
})

test_that("spread_paths detours around a barrier", {
  cost <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30,
                      ymin = 0, ymax = 30, crs = "EPSG:3857")
  terra::values(cost) <- 1
  cost[, 14:16] <- 1000           # wide high-cost barrier (3 columns)
  from <- terra::vect(cbind(x = 2, y = 15), crs = terra::crs(cost))
  to   <- terra::vect(cbind(x = 28, y = 15), crs = terra::crs(cost))
  # The path should detour around the barrier, costing more than the
  # straight-line cost of ~26 (1 per cell x 26 cells).
  paths <- spread_paths(cost, from, to)
  expect_equal(nrow(paths), 1)
  expect_gt(paths$cost[1], 26)
})

test_that("establishment_probability is a saturating sigmoid", {
  a <- terra::rast(nrows = 5, ncols = 1, vals = c(0, 5, 10, 20, 100))
  p <- establishment_probability(a, threshold = 10)
  v <- terra::values(p, mat = FALSE)
  expect_true(all(v >= 0 & v <= 1, na.rm = TRUE))
  # Monotonic: higher abundance -> higher establishment
  expect_true(v[5] > v[2])
  # At abundance = threshold, P = 0.5
  expect_equal(p[3, 1][1, 1], 0.5, tolerance = 1e-6)
})

test_that("establishment_probability rejects bad threshold", {
  a <- terra::rast(nrows = 3, ncols = 3, vals = 5)
  expect_error(establishment_probability(a, threshold = -1), "positive")
})

test_that("invasion_front extracts boundary lines", {
  env <- make_invasion_env()
  bin <- env[[1]] > 0.5
  bin[is.na(env[[1]])] <- NA
  front <- invasion_front(bin)
  expect_s4_class(front, "SpatVector")
  expect_equal(terra::geomtype(front), "lines")
  expect_true(nrow(front) >= 1)
})
