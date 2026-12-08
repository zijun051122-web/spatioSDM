test_that("align_env with no study returns train as study, trimmed", {
  train <- make_geo_rasters()
  res <- align_env(train)
  expect_s4_class(res$training, "SpatRaster")
  expect_s4_class(res$study, "SpatRaster")
  expect_true(terra::same.crs(res$training, res$study))
})

test_that("align_env reprojects study raster with a different CRS to train's CRS", {
  train <- make_geo_rasters()
  study <- make_geo_rasters()
  study <- terra::project(study, "EPSG:3857")
  res <- align_env(train, study)
  expect_true(terra::same.crs(res$study, res$training))
})

test_that("align_env clips training and study to the requested extents", {
  train <- make_geo_rasters(xmin = 100, xmax = 110, ymin = 20, ymax = 30)
  res <- align_env(train, clip_train = c(102, 106, 22, 26))
  te <- as.vector(terra::ext(res$training))
  expect_true(te["xmin"] >= 102 - 1e-6 && te["xmax"] <= 106 + 1e-6)
  expect_true(te["ymin"] >= 22 - 1e-6 && te["ymax"] <= 26 + 1e-6)
})

test_that("align_env reprojects both stacks to an explicit target CRS", {
  train <- make_geo_rasters()
  res <- align_env(train, crs = "EPSG:3857")
  expect_equal(as.character(terra::crs(res$training)),
              as.character(terra::crs(res$study)))
  expect_true(grepl("3857", as.character(terra::crs(res$training))))
})

test_that("align_env errors when study is coarser than train, unless allow_coarsen = TRUE", {
  train <- make_geo_rasters(res_deg = 0.05)
  study <- make_geo_rasters(res_deg = 0.5)
  expect_error(align_env(train, study), "coarser")
  res <- align_env(train, study, allow_coarsen = TRUE)
  expect_s4_class(res$study, "SpatRaster")
})

test_that("align_env rejects rasters without a defined CRS", {
  # terra::rast() 不传 crs 时默认给 WGS84，不是空 CRS——必须显式传 crs = ""
  # 才能构造出真正无 CRS 的栅格来测这条路径。
  no_crs <- terra::rast(nrows = 5, ncols = 5, crs = "")
  terra::values(no_crs) <- rnorm(25)
  expect_error(align_env(no_crs), "CRS")
})

test_that("align_scenario aligns each scenario layer to the study grid", {
  study <- make_geo_rasters(res_deg = 0.1)
  fut1 <- make_geo_rasters(res_deg = 0.1)
  fut2 <- make_geo_rasters(res_deg = 0.1)
  out <- align_scenario(study, list(fut1, fut2), labels = c("2050", "2070"))
  expect_named(out, c("2050", "2070"))
  expect_true(all(vapply(out, function(r) terra::same.crs(r, study), logical(1))))
})

test_that("align_scenario errors when labels length doesn't match scenario_layers", {
  study <- make_geo_rasters()
  fut1 <- make_geo_rasters()
  expect_error(align_scenario(study, list(fut1), labels = c("2050", "2070")),
              "labels")
})

test_that("align_scenario errors on coarser scenario rasters unless allow_coarsen = TRUE", {
  study <- make_geo_rasters(res_deg = 0.05)
  fut_coarse <- make_geo_rasters(res_deg = 0.5)
  expect_error(align_scenario(study, list(fut_coarse), labels = "2050"), "coarser")
  out <- align_scenario(study, list(fut_coarse), labels = "2050", allow_coarsen = TRUE)
  expect_s4_class(out[["2050"]], "SpatRaster")
})

test_that("align_scenario warns when scenario layer names don't match study", {
  study <- make_geo_rasters()
  names(study) <- "bio1"
  fut <- make_geo_rasters()
  names(fut) <- "bio99"
  expect_warning(align_scenario(study, list(fut), labels = "2050"), "layer names")
})

test_that("align_scenario reprojects a scenario raster in a different CRS", {
  study <- make_geo_rasters()
  fut <- make_geo_rasters()
  fut <- terra::project(fut, "EPSG:3857")
  out <- align_scenario(study, list(fut), labels = "2050")
  expect_true(terra::same.crs(out[["2050"]], study))
})
