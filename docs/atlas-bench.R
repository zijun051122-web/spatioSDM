# Rscript --vanilla docs/atlas-bench.R  (from the package root, offline)
# Synthetic, serial, in-memory workload. Requires terra and maxnet.
# The cache comparisons time the entire run_sdm_batch call, including fitting,
# maxTSS, prediction, recursive dispersal and richness. Only reuse changes.
# The last rows time the threshold search alone on fixed prediction vectors.
for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) {
  sys.source(f, envir = globalenv())
}

# Frozen .max_tss_threshold from git show be5c121f:R/evaluate.R.
scan_threshold <- function(pres_pred, bg_pred) {
  cand <- sort(unique(c(pres_pred, bg_pred)))
  best <- -Inf; best_thr <- NA_real_
  for (t in cand) {
    sens <- mean(pres_pred >= t)
    spec <- mean(bg_pred < t)
    tss <- sens + spec - 1
    if (tss > best) {
      best <- tss
      best_thr <- t
    }
  }
  best_thr
}

# Check every pair of nonempty length 1..3 vectors on the three-score grid,
# including all ties, identical groups, reversed ranks and pure separation.
short <- do.call(c, lapply(1:3, function(k) {
  candidates <- expand.grid(rep(list(c(0, 0.5, 1)), k))
  lapply(seq_len(nrow(candidates)), function(i) as.numeric(candidates[i, ]))
}))
for (a in short) for (b in short) {
  stopifnot(identical(scan_threshold(a, b), .max_tss_threshold(a, b), num.eq = FALSE))
}
message("Exact cutoff matches on ", length(short)^2, " exhaustive short-vector pairs.")

# Warm up both implementations, alternate their order, exclude the explicit
# collection before each trial, and report the per-call elapsed median.
compare <- function(task, old, new, check, loops = c(1L, 1L), repeats = 4L,
                    species = NA, cells = NA, scenarios = NA, layers = NA,
                    old_predictions = NA, new_predictions = NA,
                    presences = NA, background = NA, cutoffs = NA) {
  message(task)
  check(old(), new())
  elapsed <- matrix(NA_real_, repeats, 2L)
  fun <- list(old, new)
  for (i in seq_len(repeats)) {
    for (j in if (i %% 2L) 1:2 else 2:1) {
      f <- fun[[j]]
      invisible(gc())
      start <- proc.time()[["elapsed"]]
      for (k in seq_len(loops[j])) invisible(f())
      elapsed[i, j] <- (proc.time()[["elapsed"]] - start) / loops[j]
    }
  }
  times <- apply(elapsed, 2, median)
  stopifnot(all(times > 0))
  data.frame(task, species, cells, scenarios, layers, old_predictions, new_predictions,
             presences, background, cutoffs, repeats, old_loops = loops[1],
             new_loops = loops[2], old_median_seconds = signif(times[1], 6),
             new_median_seconds = signif(times[2], 6), speedup = signif(times[1] / times[2], 4),
             identical = TRUE, R = as.character(getRversion()),
             terra = as.character(packageVersion("terra")),
             maxnet = as.character(packageVersion("maxnet")))
}

set.seed(76391)
grid <- terra::rast(nrows = 100, ncols = 150, xmin = 0, xmax = 300000,
                    ymin = 0, ymax = 200000, crs = "EPSG:3857")
xy <- terra::xyFromCell(grid, seq_len(terra::ncell(grid)))
x <- xy[, 1] / 300000
y <- xy[, 2] / 200000
z <- cbind(temp = 2*x - y + 0.1*cos(10*y), rain = sin(9*x + 5*y),
           season = 2*y + 0.1*x*x, variation = cos(4*x - 10*y))
catalogue <- lapply(c(base = 0, early = 0.15, cool = -0.1, mild = 0.25, warm = 0.5),
                    function(delta) {
  v <- z
  v[, "temp"] <- v[, "temp"] + delta
  v[, "rain"] <- v[, "rain"] - 0.4*delta*y
  v[x + y < 0.3, ] <- NA
  r <- terra::setValues(terra::rast(grid, nlyrs = ncol(v)), v)
  names(r) <- colnames(v)
  r
})
make_job <- function(effect, rate) {
  ok <- which(x + y >= 0.3)
  idx <- sample(ok, 80, prob = plogis(effect[ok]))
  list(occ = xy[idx, ], bg = xy[sample(setdiff(ok, idx), 420), ],
       source = xy[idx, ], rate_km = rate)
}
jobs <- list(A = make_job(z[, 1] + z[, 3] - z[, 4], 0.5),
             B = make_job(-z[, 1] + z[, 2] - z[, 3], 0.6))
paths <- list(static = c("2030" = "base", "2035" = "base"),
              warming = c("2030" = "early", "2035" = "warm"),
              mild = c("2030" = "early", "2035" = "mild"),
              cooling = c("2030" = "early", "2035" = "cool"))

same_raster <- function(a, b) {
  stopifnot(isTRUE(terra::compareGeom(a, b, lyrs = TRUE, res = TRUE, crs = TRUE)),
            identical(names(a), names(b)),
            identical(terra::values(a), terra::values(b), num.eq = FALSE))
}

cache_case <- function(routes) {
  keys <- unique(c("base", unlist(routes, use.names = FALSE)))
  run <- function(reuse) {
    run_sdm_batch(jobs, catalogue[keys], routes, 2025, method = "maxnet",
                  fit_args = list(classes = "lq", regmult = 1), reuse = reuse,
                  workers = 1, seed = 471L)
  }
  requests <- sum(lengths(routes) + 1L)
  check <- function(a, b) {
    stopifnot(!nrow(a$failures), !nrow(b$failures),
              identical(a$manifest, b$manifest, num.eq = FALSE),
              identical(names(a$species), names(jobs)), identical(names(b$species), names(jobs)),
              identical(names(a$richness), names(routes)), identical(names(b$richness), names(routes)),
              all(a$manifest$method == "maxnet"), all(a$manifest$NumberCells > 0))
    for (id in names(jobs)) {
      u <- a$species[[id]]
      v <- b$species[[id]]
      stopifnot(u$projections == requests, v$projections == length(keys),
                identical(u$threshold, v$threshold, num.eq = FALSE))
      for (path in names(routes)) {
        p <- u$runs[[path]]
        q <- v$runs[[path]]
        stopifnot(identical(p$stats, q$stats, num.eq = FALSE),
                  identical(p$time_steps, q$time_steps))
        for (layer in c("suitability", "binary", "invadable")) {
          same_raster(p[[layer]], q[[layer]])
        }
      }
    }
    for (path in names(routes)) same_raster(a$richness[[path]], b$richness[[path]])
  }
  compare(paste0("reuse_off_vs_on_", length(routes), "_paths"),
          function() run(FALSE), function() run(TRUE), check,
          species = length(jobs), cells = terra::ncell(grid), scenarios = length(routes),
          layers = 1L + length(routes[[1]]), old_predictions = requests * length(jobs),
          new_predictions = length(keys) * length(jobs), presences = 80L, background = 420L)
}

threshold_case <- function(n, tied, loops) {
  a <- rbeta(n / 10L, 3, 2)
  b <- rbeta(n - length(a), 2, 4)
  if (tied) {
    a <- round(a, 2)
    b <- round(b, 2)
  }
  check <- function(s, t) stopifnot(identical(s, t, num.eq = FALSE))
  compare(paste0("maxTSS_scan_vs_sort_", n, if (tied) "_rounded" else "_continuous"),
          function() scan_threshold(a, b), function() .max_tss_threshold(a, b),
          check, loops, presences = length(a), background = length(b),
          cutoffs = length(unique(c(a, b))))
}

result <- rbind(cache_case(paths[1:2]), cache_case(paths),
                threshold_case(500L, FALSE, c(30L, 2000L)),
                threshold_case(5000L, FALSE, c(1L, 300L)),
                threshold_case(5000L, TRUE, c(40L, 500L)))
print(result, row.names = FALSE)
write.csv(result, "docs/atlas-bench.csv", row.names = FALSE)
