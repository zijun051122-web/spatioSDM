test_that("exponential kernel is a proper survival tail", {
  k <- dispersal_kernel("exponential", rate = 10)
  expect_equal(k(0), 1)
  expect_gt(k(1), k(10))
  expect_gt(k(10), k(100))
  expect_true(all(k(c(0, 1, 5, 50)) >= 0))
  expect_true(all(k(c(0, 1, 5, 50)) <= 1))
})

test_that("heavy-tailed kernels allow long-distance dispersal", {
  # With a heavy tail (shape = sdlog = 1), the log-normal kernel puts far more
  # probability on long-distance dispersal than the exponential at large
  # distances (at 100 km: ~2.5e-3 vs ~4.5e-5).
  exp_tail <- dispersal_kernel("exponential", rate = 10)(100)
  ln_tail <- dispersal_kernel("log-normal", rate = 10, shape = 1)(100)
  expect_gt(ln_tail, exp_tail)
})

test_that("composite kernel mixes components", {
  k <- dispersal_kernel("composite", rate = 10, mix_frac = 0.9, long_scale = 5)
  expect_equal(k(0), 1)
  expect_true(all(k(c(0, 1, 50)) >= 0))
})

test_that("invalid inputs error", {
  expect_error(dispersal_kernel("exponential", rate = -1))
  expect_error(dispersal_kernel("bogus", rate = 1))
  expect_error(dispersal_kernel("composite", rate = 10, mix_frac = 1.5))
})

test_that("constrain_dispersal produces invadable suitability", {
  # 显式 CRS：无 CRS 的栅格会被 terra::is.lonlat() 判为经纬度，像元 1 单位即
  # 被当作 1 度（约 111 km），使 rate 与像元尺度差 5 个数量级而静默退化。
  s <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20,
                   ymin = 0, ymax = 20, crs = "EPSG:3857", vals = 0.5)
  src <- terra::rast(s)
  terra::values(src) <- 0
  src[1, 1] <- 1

  inv <- constrain_dispersal(s, src, rate = 5, kernel = "exponential")

  expect_s4_class(inv, "SpatRaster")
  expect_equal(terra::global(inv, "max", na.rm = TRUE)[1, 1], 0.5, tolerance = 1e-6)
  expect_lt(inv[20, 20][1, 1], inv[1, 1][1, 1])
})
