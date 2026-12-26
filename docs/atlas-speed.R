# From package root: Rscript --vanilla docs/atlas-speed.R
# Single-process kernel timings on fixed in-memory grids. No model fitting or I/O
# is timed. The previous functions below are frozen so that Git is not required.
source("R/dispersal.R", encoding = "UTF-8")
legacy_range_stats <- function(prev, cur, base_n, year) {
  pv <- terra::values(prev, mat = FALSE)
  cv <- terra::values(cur, mat = FALSE)
  p1 <- !is.na(pv) & pv > 0
  c1 <- !is.na(cv) & cv > 0
  n_cur <- sum(c1)
  xy <- if (n_cur) terra::xyFromCell(cur, which(c1))
  data.frame(
    year = year,
    NumberCells = n_cur,
    CellChange = n_cur - base_n,
    T1notT2 = sum(p1 & !c1),
    T2notT1 = sum(!p1 & c1),
    Overlap = sum(p1 & c1),
    CentroidX = if (n_cur) mean(xy[, 1]) else NA_real_,
    CentroidY = if (n_cur) mean(xy[, 2]) else NA_real_
  )
}
legacy_effective_distance <- function(suitability, source, direction, anisotropy, drift) {
  XY <- terra::xyFromCell(suitability, seq_len(terra::ncell(suitability)))
  srcXY <- source_coords(source)
  lonlat <- terra::is.lonlat(suitability)
  drift_dx <- 0; drift_dy <- 0
  if (!is.null(drift)) {
    if (!inherits(drift, "SpatRaster") || terra::nlyr(drift) < 2) {
      stop("`drift` must be a two-layer SpatRaster (eastward, northward).")
    }
    if (!terra::compareGeom(drift, suitability, stopOnError = FALSE, res = TRUE)) {
      drift <- terra::resample(drift, suitability)
    }
    dv <- terra::values(drift, mat = TRUE)
    drift_dx <- dv[, 1]; drift_dy <- dv[, 2]
    drift_dx[is.na(drift_dx)] <- 0; drift_dy[is.na(drift_dy)] <- 0
  }
  if (!is.null(direction) && anisotropy > 1) {
    th <- direction * pi / 180
    cth <- cos(th); sth <- sin(th)
    inv_a <- 1 / anisotropy
  } else {
    th <- 0; cth <- 1; sth <- 0; inv_a <- 1
  }
  n <- nrow(XY)
  d <- rep(Inf, n)
  for (j in seq_len(nrow(srcXY))) {
    dx <- XY[, 1] - srcXY[j, 1] - drift_dx
    dy <- XY[, 2] - srcXY[j, 2] - drift_dy
    if (lonlat) {
      mid_lat <- (XY[, 2] - drift_dy + srcXY[j, 2]) / 2
      dx <- ((dx + 180) %% 360 - 180) * 111.32 * cos(mid_lat * pi / 180)
      dy <- dy * 111.32
    }
    s <- dx * cth + dy * sth
    t <- -dx * sth + dy * cth
    d <- pmin(d, sqrt((s * inv_a)^2 + t^2))
  }
  d
}

compare <- function(task, grid, sources, old, new, loops, repeats = 6L) {
  same <- identical(old(), new(), num.eq = FALSE)
  if (!same) stop("Outputs differ for ", task)
  timing <- matrix(NA_real_, repeats, 2L)
  fun <- list(old,new)
  for (r in seq_len(repeats)) {
    for (i in if (r %% 2L) 1:2 else 2:1) {
      f <- fun[[i]]
      invisible(gc())
      t <- proc.time()[["elapsed"]]
      for (j in seq_len(loops)) invisible(f())
      timing[r,i] <- (proc.time()[["elapsed"]] - t) / loops
    }
  }
  a <- median(timing[,1L])
  b <- median(timing[,2L])
  data.frame(task, cells = terra::ncell(grid), sources, repeats, loops,
             old_median_seconds = signif(a,5), new_median_seconds = signif(b,5),
             speedup = signif(a / b,4), identical = same,
             R = as.character(getRversion()), terra = as.character(packageVersion("terra")))
}

r <- terra::rast(ncols=1000, nrows=1000, xmin=0, xmax=1000, ymin=0, ymax=1000,
                 crs="EPSG:3857")
set.seed(62713)
prev <- terra::setValues(r, sample(c(NA,0,1), terra::ncell(r), TRUE, c(.1,.6,.3)))
sparse <- terra::setValues(r, sample(c(NA,0,1), terra::ncell(r), TRUE, c(.1,.88,.02)))
dense <- terra::setValues(r, sample(c(NA,0,1), terra::ncell(r), TRUE, c(.1,.2,.7)))
benchmark_range <- function(tag,cur) {
  compare(tag, cur, NA_integer_, function() legacy_range_stats(prev,cur,300000L,2025),
          function() .range_stats(prev,cur,300000L,2025), 3L)
}
benchmark_distance <- function(tag, ll) {
  grid <- terra::rast(ncols=320, nrows=250, xmin=0, xmax=3.2, ymin=0, ymax=2.5,
                      crs=if (ll) "EPSG:4326" else "EPSG:3857")
  pts <- terra::xyFromCell(grid, seq(1L, 80000L, length.out=40L) %/% 1)
  compare(tag, grid, nrow(pts),
          function() legacy_effective_distance(grid,pts,37,2.7,NULL),
          function() .effective_distance(grid,pts,37,2.7,NULL), 1L)
}
result <- rbind(benchmark_range("range_baseline", prev),
                benchmark_range("range_sparse", sparse),
                benchmark_range("range_dense", dense),
                benchmark_distance("direction_projected", FALSE),
                benchmark_distance("direction_geographic", TRUE))
print(result)
write.csv(result, "docs/atlas-speed.csv", row.names=FALSE)
