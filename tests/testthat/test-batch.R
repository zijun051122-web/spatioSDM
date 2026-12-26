# Two species, three shared surfaces, six predictions without reuse.
.batch_fixture <- function() {
  set.seed(102)
  e <- terra::rast(nrows = 10, ncols = 12, nlyrs = 2, xmin = 0, xmax = 12000,
                   ymin = 0, ymax = 10000, crs = "EPSG:32612")
  terra::values(e) <- cbind(stats::rnorm(120), stats::rnorm(120))
  names(e) <- c("temp", "rain")
  xy <- terra::xyFromCell(e, sample(1:118, 84))
  warm <- e + 0.1
  cold <- e - 0.2
  cold[120] <- NA_real_
  jobs <- list(
    A = list(occ = terra::vect(xy[1:20, ], crs = terra::crs(e)),
             absence = xy[24:65, ], source = e[[1]] > 0, rate_km = 2),
    B = list(occ = xy[30:53, ], background = list(n = 45),
             kernel = dispersal_kernel_spec("exponential", 1)))
  list(jobs = jobs, env = list(base = e, hot = warm[[2:1]], cool = cold),
       scenarios = list(change = c("2022" = "hot", "2023" = "cool"),
                        repeat_hot = c("2022" = "hot", "2023" = "hot")),
       baseline_year = 2020, method = "glm", threshold = 0.32,
       workers = 1L, seed = 2L)
}

test_that("species reuse suitability surfaces without sharing trajectory state", {
  args <- .batch_fixture()
  a <- do.call(run_sdm_batch, args)
  args$reuse <- FALSE
  b <- do.call(run_sdm_batch, args)
  expect_named(a$species, c("A", "B"))
  expect_named(a$richness, names(args$scenarios))
  expect_equal(nrow(a$failures), 0L)
  expect_null(a$output)
  expect_equal(a$manifest, b$manifest)
  expect_equal(nrow(a$manifest), 12L)
  expect_equal(a$manifest$year, rep(c(2020, 2022, 2023), 4))
  expect_equal(a$species$A$n_contrast, 42L)
  expect_equal(a$species$B$background$n, 45)
  expect_equal(a$species$B$background$seed, 3L)

  for (id in names(a$species)) {
    expect_equal(a$species[[id]]$projections, 3L)
    expect_equal(b$species[[id]]$projections, 6L)
    for (sc in names(a$scenarios)) {
      x <- a$species[[id]]$runs[[sc]]
      y <- b$species[[id]]$runs[[sc]]
      expect_equal(terra::nlyr(x$invadable), 2L)
      for (key in c("binary", "suitability", "invadable")) {
        expect_equal(terra::values(x[[key]]), terra::values(y[[key]]))
      }
    }
  }
  # Independent fit checks that reordered predictors are selected by name.
  fit <- fit_sdm(args$jobs$A$occ, args$env$base, absence = args$jobs$A$absence,
                 method = "glm")
  expected <- stats::predict(fit, args$env$base + 0.1)
  expect_equal(terra::values(a$species$A$runs$change$suitability[[2]], mat = FALSE),
               terra::values(expected, mat = FALSE))
  for (sc in names(a$scenarios)) {
    total <- terra::values(a$species$A$runs[[sc]]$binary) +
      terra::values(a$species$B$runs[[sc]]$binary)
    expect_equal(terra::values(a$richness[[sc]]), total)
  }
  expect_true(is.na(terra::values(a$richness$change)[120, 3]))
  expect_false(is.na(terra::values(a$richness$repeat_hot)[120, 3]))
})

test_that("disk output retains map values and gives stable file IDs", {
  args <- .batch_fixture()
  args$jobs <- args$jobs["A"]
  a <- do.call(run_sdm_batch, args)
  out <- tempfile("sdm-batch-")
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  args$output <- out
  b <- do.call(run_sdm_batch, args)
  expect_equal(b$manifest, a$manifest)
  expect_true(file.exists(file.path(out, "failures.csv")))
  manifest <- utils::read.csv(file.path(out, "manifest.csv"))
  expect_equal(manifest$scenario_id, rep(1:2, each = 3))
  expect_equal(manifest$species_id, rep(1, 6))
  expect_equal(manifest$NumberCells, a$manifest$NumberCells)
  for (i in 1:2) {
    for (k in c("binary", "suitability", "invadable")) {
      path <- file.path(out, "species-1", sprintf("scenario-%d-%s.tif", i, k))
      expect_true(file.exists(path))
      expect_equal(terra::values(terra::rast(path)),
                   terra::values(a$species$A$runs[[i]][[k]]), tolerance = 1e-10)
    }
    richness <- terra::rast(file.path(out, sprintf("richness-%d.tif", i)))
    expect_equal(terra::values(richness), terra::values(a$richness[[i]]))
  }
  expect_error(do.call(run_sdm_batch, args), "output")
})

test_that("a failed species is named and partial richness is withheld", {
  args <- .batch_fixture()
  args$jobs$A$kernel <- dispersal_kernel_spec("exponential", 1)
  expect_error(do.call(run_sdm_batch, args), "A: .*exactly one")
  args$on_error <- "record"
  x <- do.call(run_sdm_batch, args)
  expect_named(x$species, "B")
  expect_identical(x$failures$species, "A")
  expect_match(x$failures$error, "exactly one")
  expect_true(all(x$manifest$species_id == 2L))
  expect_length(x$richness, 0)
  args$jobs$B$kernel <- NULL
  args$jobs$B$distances <- data.frame(distance = 1:5, year = 2017:2021)
  y <- do.call(run_sdm_batch, args)
  expect_identical(y$failures$species, c("A", "B"))
  expect_match(y$failures$error[2], "future year")
  expect_length(y$species, 0)
  expect_equal(nrow(y$manifest), 0L)
  expect_length(y$richness, 0)
})

test_that("catalogue and year errors are caught before fitting", {
  args <- .batch_fixture()
  args$on_error <- "record"
  bad <- args
  bad$scenarios$change <- c("2022" = "hot", "2021" = "cool")
  expect_error(do.call(run_sdm_batch, bad), "increasing")
  bad$scenarios$change <- c("2022" = "unknown")
  expect_error(do.call(run_sdm_batch, bad), "catalogue")
  bad <- args
  bad$env$cool <- args$env$cool[[1]]
  expect_error(do.call(run_sdm_batch, bad), "predictor names")
  args$fit_args <- list(method = "glm")
  expect_error(do.call(run_sdm_batch, args), "Reserved")
})

test_that("serial sampling restores the caller's RNG on success and error", {
  args <- .batch_fixture()
  args$jobs <- args$jobs["B"]
  saved <- .Random.seed
  kind <- RNGkind()
  x <- do.call(run_sdm_batch, args)
  expect_identical(.Random.seed, saved)
  expect_identical(RNGkind(), kind)
  args$jobs$B$rate_km <- 2
  expect_error(do.call(run_sdm_batch, args), "B:")
  expect_identical(.Random.seed, saved)
  expect_identical(RNGkind(), kind)
  expect_equal(x$species$B$background$seed, 2L)
})
