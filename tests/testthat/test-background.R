bg_grid <- function(nr = 10, nc = 10, step = 1000, crs = "EPSG:3857") {
  terra::rast(ncols = nc, nrows = nr, xmin = 0, xmax = nc * step, ymin = 0,
              ymax = nr * step, crs = crs, vals = seq_len(nr * nc))
}

test_that("background uses complete training cells, distinct points and aligned masks", {
  r <- bg_grid()
  occ <- terra::xyFromCell(r, c(1, 1, 2))
  cover <- r <= 40
  predictor <- r
  predictor[3] <- NA_real_
  predictor[4] <- Inf
  bias <- r / 100
  bias[5] <- 0
  bias[6] <- NA_real_
  env <- c(r, predictor)
  pts <- sample_background(env, occ, 34, accessible = cover, bias = bias)
  expect_setequal(pts$cell, 7:40)
  expect_equal(terra::cellFromXY(r, as.matrix(pts[,1:2])), pts$cell)
  expect_equal(attr(pts, "diagnostics")$excluded_occ, 2)
  expect_equal(attr(pts, "diagnostics")$zones$eligible, 34)
  expect_equal(nrow(.extract_at(env, pts)), 34)
  expect_error(sample_background(env, occ, 35, accessible = cover, bias = bias), "eligible")
  expect_setequal(sample_background(r, occ, 2, accessible = r <= 2, exclude_occ = FALSE)$cell, 1:2)
  poly <- terra::as.polygons(terra::ext(0, 2000, 0, 10000), crs = terra::crs(r))
  sel <- sample_background(r, terra::vect(occ, crs = terra::crs(r)), 18, accessible = poly)
  expect_true(all(sel$x < 2000))
})

test_that("environmental draws fill each occupied bin before taking a second cell", {
  r <- bg_grid()
  r[] <- c(rep(0,90), rep(1,6), rep(2,4))
  occ <- terra::xyFromCell(r, 1)
  for (env in list(r, c(r, r * 0 + 7), terra::as.factor(r))) {
    pts <- sample_background(env, occ, 12, "environment", nbins = 3)
    expect_equal(as.integer(table(terra::values(r)[pts$cell])), c(4L,4L,4L))
    expect_equal(attr(pts,"diagnostics")$zones$sampled_bins, 3L)
  }
  mask <- bg_grid() <= 96
  a <- sample_background(r, occ, 6, "environment", accessible = mask, nbins = 4)
  r[97:100] <- 1e7
  expect_identical(a, sample_background(r, occ, 6, "environment", accessible = mask, nbins = 4))
  expect_equal(as.integer(table(terra::values(r)[a$cell])), c(3L,3L))
})

test_that("the two independent draws are identical across blocks and do not leak RNG", {
  r <- bg_grid(23, 31)
  occ <- terra::xyFromCell(r, c(8, 401))
  env <- c(r %% 9, (r %% 5) * (r %% 13))
  bias <- (r %% 7) ^ 2
  set.seed(811)
  state <- .Random.seed
  for (method in c("random", "environment", "hybrid")) {
    draw <- function(block, seed = 42) sample_background(env, occ, 73, method, 5.1, .4,
      bias = bias, nbins = 4L, seed = seed, block_cells = block)
    a <- draw(31)
    expect_identical(a, draw(10000))
    expect_false(identical(a$cell, draw(110, 22)$cell))
    expect_equal(anyDuplicated(a$cell), 0L)
    expect_equal(attr(a, "diagnostics")$zones$sampled, c(29,44))
    if (method == "hybrid") expect_equal(sum(attr(a,"diagnostics")$zones$environment), 37)
  }
  expect_identical(.Random.seed, state)
  expect_error(sample_background(r, occ, 1000), "eligible")
  expect_identical(.Random.seed, state)
  # An initially absent state must not be created by sampling either.
  on.exit(assign(".Random.seed", state, envir = globalenv()))
  rm(".Random.seed", envir = globalenv())
  invisible(sample_background(r, occ, 10))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("buffer uses cell centres, actual occurrence positions and kilometres", {
  for (r in list(bg_grid(1, 4), bg_grid(1, 4, step = 1, crs = "EPSG:4326"),
                 bg_grid(1, 4, crs = "EPSG:2263"))) {
    occ <- terra::xyFromCell(r, 1)
    limit <- if (terra::is.lonlat(r)) 120 else 1.1 * terra::linearUnits(r)
    expect_equal(sample_background(r, occ, 1, buffer_km = limit)$cell, 2)
    expect_setequal(sample_background(r, occ, 2, buffer_km = limit, buffer_fraction = 0)$cell, 3:4)
    expect_error(sample_background(r, occ, 2, buffer_km = limit), "inside")
  }
  r <- bg_grid(1, 4)
  xy <- matrix(c(990,500), nrow = 1)
  expect_equal(sample_background(r, xy, 1, buffer_km = .52)$cell, 2)
  expect_error(sample_background(r, xy, 1, buffer_km = .50), "inside")
  terra::crs(r) <- ""
  expect_error(sample_background(r, xy, 1, buffer_km = 2), "CRS")
})

test_that("extreme effort ratios remain well defined and scalar rescaling is immaterial", {
  r <- bg_grid()
  occ <- terra::xyFromCell(r, 1)
  bias <- r * 0 + 1e-300
  bias[80] <- 1e300
  expect_equal(sample_background(r, occ, 1, bias = bias)$cell, 80)
  expect_identical(sample_background(r, occ, 20, bias = r),
                   sample_background(r, occ, 20, bias = r * 11))
  pts <- sample_background(r, occ, 99, "hybrid", bias = r)
  expect_setequal(pts$cell, 2:100)
})

test_that("file-backed rasters match an independent full-grid weighted draw", {
  r <- bg_grid(120, 100)
  occ <- terra::xyFromCell(r, 1)
  bias <- (r %% 7) + 1
  path <- tempfile(fileext = ".tif")
  on.exit(unlink(path))
  disk <- terra::writeRaster(r, path)
  a <- sample_background(disk, occ, 40, bias = bias, block_cells = 599, seed = 77)
  set.seed(77)
  ids <- 2:12000
  clock <- -log(matrix(runif(2 * length(ids)), nrow = 2)[2,]) / ((ids %% 7) + 1)
  expect_equal(a$cell, ids[order(clock)[1:40]])
  b <- sample_background(disk, occ, 40, method = "hybrid", bias = bias, block_cells = 599)
  expect_identical(b, sample_background(r, occ, 40, method = "hybrid", bias = bias))
})

test_that("invalid dimensions, coordinates, effort, geometry and options fail clearly", {
  r <- bg_grid()
  occ <- terra::xyFromCell(r, 1)
  f <- function(...) sample_background(r, occ, 2, ...)
  expect_error(sample_background(r, occ, 2.5), "n must")
  expect_error(f(seed = NA_real_), "seed")
  expect_error(f(nbins = 1), "nbins")
  expect_error(f(block_cells = 0), "block_cells")
  expect_error(f(buffer_fraction = 0.5), "buffer_km")
  expect_error(f(buffer_km = Inf), "buffer_km")
  expect_error(f(hybrid_fraction = 2), "hybrid_fraction")
  expect_error(f(exclude_occ = 1), "exclude_occ")
  expect_error(f(accessible = r < 1), "training domain")
  expect_error(f(accessible = bg_grid(9)), "aligned")
  expect_error(f(bias = c(r,r)), "single layer")
  expect_error(f(bias = -r), "bias")
  expect_error(f(bias = r * 0), "eligible")
  expect_error(sample_background(r, matrix(c(1, NA), nrow = 1), 3), "finite")
  expect_error(sample_background(r, matrix(c(1,-2), nrow = 1), 3), "outside")
  bad <- terra::vect(matrix(c(1,2), nrow = 1), crs = "EPSG:4326")
  expect_error(sample_background(r, bad, 3), "CRS")
})
