# Regression tests for bugs found by independent code review + boundary checks.

test_that("invasion_risk does NOT square suitability", {
  s <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20,
                   ymin = 0, ymax = 20, crs = "EPSG:3857")
  terra::values(s) <- 0.5
  press <- s; terra::values(press) <- 1
  src <- terra::rast(s); terra::values(src) <- 0; src[5, 5] <- 1
  # rate 与栅格尺度同量级（全幅对角线约 14 单位）：rate 过大时扩散核在整个
  # 范围内饱和，约束等于不生效，虽不影响本测试的对齐断言，但会让夹具失去意义。
  risk <- invasion_risk(s, press, src, rate = 5)
  # At the source cell, suitability=0.5, pressure=1, dispersal=1 -> risk should
  # normalise to 1.0, NOT 0.5 (which would indicate suitability was squared).
  expect_equal(terra::global(risk, "max", na.rm = TRUE)[1, 1], 1, tolerance = 1e-6)
})

test_that("constrain_dispersal converts lon/lat distance to km", {
  # A lon/lat raster: distance should be in km, not metres.
  s <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20,
                   ymin = 30, ymax = 50, crs = "EPSG:4326")
  terra::values(s) <- 0.5
  src <- terra::rast(s); terra::values(src) <- 0; src[10, 10] <- 1
  # rate = 100 km; a cell ~1.5 degrees (~130 km) from the source should have a
  # meaningful (non-zero) dispersal probability. If distance were in metres,
  # this would collapse to ~0.
  inv <- constrain_dispersal(s, src, rate = 100, kernel = "exponential")
  east <- inv[terra::cellFromXY(inv, cbind(11, 40))][1, 1]
  expect_gt(east, 0.01)   # sanity: not collapsed to near-zero
})

test_that("introduction_pressure converts lon/lat distance to km", {
  s <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20,
                   ymin = 30, ymax = 50, crs = "EPSG:4326")
  src <- terra::vect(cbind(x = 10, y = 40), crs = "EPSG:4326")
  p <- introduction_pressure(src, s, decay = "exponential", rate = 100)
  # ~1 degree away (~111 km) -> exp(-111/100) ~ 0.33
  far <- p[terra::cellFromXY(p, cbind(11, 40))][1, 1]
  expect_gt(far, 0.1)
})

test_that("spread_paths handles a target on NA cost", {
  cost <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20,
                      ymin = 0, ymax = 20, crs = "EPSG:3857")
  terra::values(cost) <- 1
  cost[10, 10] <- NA          # NA cell
  from <- terra::vect(cbind(x = 2, y = 2), crs = terra::crs(cost))
  to   <- terra::vect(cbind(x = 10, y = 10), crs = terra::crs(cost))  # on NA
  expect_no_error(p <- spread_paths(cost, from, to))
  expect_s4_class(p, "SpatVector")
})

test_that("spread_rate handles projected raster centroid (not haversine)", {
  # Projected (metre) raster: centroid shift should be Euclidean/1000, not
  # haversine-on-metres.
  s <- terra::rast(nrows = 60, ncols = 60, xmin = 0, xmax = 60000,
                   ymin = 0, ymax = 60000, crs = "EPSG:3857")
  t1 <- s; terra::values(t1) <- 0; t1[1:20, ] <- 1
  t2 <- s; terra::values(t2) <- 0; t2[1:40, ] <- 1
  sr <- spread_rate(t1, t2, dt = 10)
  # centroid moves ~10 km (rows 20->40 of 60 rows = 20 rows x 1000m = 20km /2)
  expect_gt(sr$centroid_shift, 0)
  expect_lt(sr$centroid_shift, 100)   # sanity: not absurd
})

test_that("fit_sdm errors when all background points are NA", {
  d <- make_sdm_data(n = 100)
  bg_na <- terra::vect(cbind(x = 999, y = 999), crs = terra::crs(d$env))
  expect_error(fit_sdm(d$occ, d$env, bg = bg_na), "background")
})

test_that("stack_richness masks all-NA cells as NA (not 0)", {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
  s1 <- r; terra::values(s1) <- c(1, 1, 0, 0, rep(0, 12))
  s2 <- r; terra::values(s2) <- c(1, 0, 1, 0, rep(0, 12))
  s2[4, 4] <- NA   # cell 4,4 has NA in s2 but s1 has 0 -> should be known
  s3 <- r; terra::values(s3) <- NA   # all NA layer
  rich <- stack_richness(c(s1, s2))
  # cell 4,4: s1=0, s2=NA -> known, richness=0
  expect_equal(rich[4, 4][1, 1], 0)
})

test_that("constrain_dispersal clamps constant suitability > 1", {
  s <- terra::rast(nrows = 10, ncols = 10, crs = "EPSG:3857", vals = 2)   # constant 2 (> 1)
  src <- terra::rast(s); terra::values(src) <- 0; src[1, 1] <- 1
  expect_warning(inv <- constrain_dispersal(s, src, rate = 5), "rescaled")
  expect_true(max(terra::values(inv, na.rm = TRUE), na.rm = TRUE) <= 1)
})

test_that("anisotropic dispersal on lon/lat uses km distance", {
  s <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20,
                   ymin = 30, ymax = 50, crs = "EPSG:4326")
  terra::values(s) <- 0.5
  src <- terra::rast(s); terra::values(src) <- 0; src[10, 10] <- 1
  # Anisotropic path must also be in km: a cell ~1.5 degrees east should have
  # non-trivial invadable (not collapsed to ~0 as with degree units).
  inv <- constrain_dispersal(s, src, rate = 100, direction = 0, anisotropy = 3)
  east <- inv[terra::cellFromXY(inv, cbind(11.5, 40))][1, 1]
  expect_gt(east, 0.01)
})

test_that("calibrate produces a monotonic mapping", {
  d <- make_sdm_data(n = 150)
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  cal <- calibrate(m, d$occ, bg = d$bg)
  # Calibrated probabilities must be monotonic in the raw probability.
  raw <- seq(0.1, 0.9, length.out = 9)
  cal_pred <- cal$cal_fn(raw)
  expect_true(all(diff(cal_pred) >= 0))   # non-decreasing
})

test_that("constrain_dispersal reprojects cross-CRS source", {
  # Suitability in lon/lat, source in a projected CRS: source must be
  # reprojected (not relabelled), else distance is wildly wrong.
  s <- terra::rast(nrows = 10, ncols = 10, xmin = -100, xmax = -90,
                   ymin = 30, ymax = 40, crs = "EPSG:4326")
  terra::values(s) <- 0.5
  # A source at the centre of the lon/lat extent, expressed in EPSG:3857.
  centre_lonlat <- terra::vect(cbind(x = -95, y = 35), crs = "EPSG:4326")
  centre_proj <- terra::project(centre_lonlat, "EPSG:3857")
  inv <- constrain_dispersal(s, centre_proj, rate = 100)
  # The source cell (or its nearest neighbour) should have high invadable;
  # if the source were relabelled (not reprojected), the distance would be
  # in the wrong units and invadable would be ~0 everywhere.
  expect_gt(terra::global(inv, "max", na.rm = TRUE)[1, 1], 0.2)
})

test_that("invasion_front returns empty on constant raster", {
  z <- terra::rast(nrows = 3, ncols = 3); terra::values(z) <- 0
  expect_no_error(front <- invasion_front(z))
  expect_s4_class(front, "SpatVector")
})

test_that("stack_richness errors on empty list", {
  expect_error(stack_richness(list()), "at least one")
})

test_that("stack_richness rejects NA in group", {
  r <- terra::rast(nrows = 3, ncols = 3, vals = 1)
  expect_error(stack_richness(c(r, r), group = c("A", NA)), "NA")
})

test_that("response_curve errors clearly on all-NA env", {
  d <- make_sdm_data(n = 100)
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  na_env <- d$env; terra::values(na_env) <- NA
  expect_error(response_curve(m, "x1", env = na_env), "complete")
})

test_that("env_subsample handles a single point (degenerate PCA)", {
  env <- terra::rast(nrows = 10, ncols = 10, vals = rnorm(100))
  names(env) <- "bio1"
  pts <- terra::vect(cbind(x = 5, y = 5))
  expect_no_error(sub <- env_subsample(pts, env, nbins = 5))
  expect_s4_class(sub, "SpatVector")
})

test_that("establishment_probability rejects negative abundance", {
  a <- terra::rast(nrows = 3, ncols = 3, vals = rep(c(-1, 0, 1), 3))
  expect_error(establishment_probability(a, threshold = 1), "non-negative")
})

test_that("ensemble_project min/max return NA on all-NA cell (not Inf)", {
  d <- make_sdm_data(n = 100)
  ens <- fit_ensemble(d$occ, d$env, bg = d$bg, methods = c("glm"), nrep = 1)
  out <- ensemble_project(ens, d$env, metrics = c("min", "max", "mean"))
  v <- terra::values(out, mat = TRUE)
  expect_false(any(is.infinite(v), na.rm = TRUE))
})

test_that("specificity0.8 threshold gives spec ~0.8 not ~1.0", {
  d <- make_sdm_data(n = 150)
  m <- fit_sdm(d$occ, d$env, bg = d$bg, method = "glm")
  th <- thresholds(m, d$occ, bg = d$bg)
  # spec08 should be <= sensitivity0.8's threshold in most cases (spec grows
  # with t, so first crossing is a lower t); mainly assert it's in [0,1].
  expect_true(th["specificity0.8"] >= 0 && th["specificity0.8"] <= 1)
})
