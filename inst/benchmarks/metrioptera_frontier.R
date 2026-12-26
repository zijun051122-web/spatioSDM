# Reproduce the Swedish scenario in docs/validation.md from the project cache.
# Run from the package source root. Optional first argument: analysis/metrioptera.
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[1] else "../analysis/metrioptera"
suit <- file.path(root, "sdm", "data", "suit")
if (!file.exists(file.path(suit, "_threshold.txt"))) {
  stop("Supply the project analysis/metrioptera directory with its SDM and bootstrap caches.")
}
if (file.exists("R/frontier.R")) {
  for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f, encoding = "UTF-8")
} else library(spatioSDM)

src <- terra::rast(file.path(suit, "occ_source.tif"))
future <- terra::rast(file.path(suit, "suit_fut.tif"))
thr <- as.numeric(readLines(file.path(suit, "_threshold.txt")))
boot <- read.csv(file.path(root, "bootstrap", "metrioptera_E1_gamma_bootstrap.csv"))
r <- boot$rate_km_year[boot$valid]
stopifnot(length(r) == 10000, all(is.finite(r)), all(r > 0))
k <- dispersal_kernel_spec("exponential", 2.9674)
u <- dispersal_uncertainty_spec("samples", values = r, evidence = "A")
years <- c(1985, 2050)
n <- diff(years)
land <- c(src, future)
f <- dispersal_frontier(land, years, src, k, u, suitability_threshold = thr)
fixed <- dispersal_series(land, years, src, kernel = k, suitability_threshold = thr)
d <- dispersal_diagnostics(src, future, spec = k, elapsed_years = n, suitability_threshold = thr)
cat("Threshold", thr, "  Occupied sources", d$n_current, "  Candidates", d$n_colonization_candidates, "\n")
print(f$stats, digits = 9)
id <- which(as.vector(src) == 0 & as.vector(future) >= thr)
stay <- sum(as.vector(src) > 0 & as.vector(future) >= thr, na.rm = TRUE)
p <- as.vector(f$occupancy_probability)[id]
stopifnot(length(id) == length(d$candidate_distances_km),
          all(as.vector(fixed$binary[[2]]) == (as.vector(f$critical_rate) <= k$annual_mean),
              na.rm = TRUE))
# Independent integer-shape survival via P(Poisson(d/r) <= n-1).
# Enumerate every empirical rate, no resampling and no critical-rate quantile.
# Accumulate in batches to avoid storing all ~20 million cell / rate pairs.
totals <- numeric(length(r))
hits <- numeric(length(id))
for (i in seq(1L, length(r), by = 100L)) {
  j <- i:min(i + 99L, length(r))
  ratio <- outer(d$candidate_distances_km, r[j], "/")
  reached <- matrix(stats::ppois(n - 1L, as.vector(ratio)), nrow = length(id)) >= .5
  totals[j] <- colSums(reached)
  hits <- hits + rowSums(reached)
}
err <- max(abs(hits / length(r) - p))
sd_exact <- sqrt(mean((totals - mean(totals))^2))
stopifnot(err < 1e-12, abs(f$stats$expected_occupied - stay - mean(totals)) < 1e-10,
          abs(f$stats$sd_occupied - sd_exact) < 1e-10,
          f$stats$saturation_probability == mean(totals == length(id)))
cat("Retained", stay, "  New at reference", f$stats$occupied_at_rate - stay,
    "  Expected new", mean(totals), "  Max absolute probability error", err, "\n")
print(quantile(totals, c(.025, .5, .975), type = 1))
# Monte Carlo baseline: whole trajectories share one rate. Compare estimator
# errors across 500 independent sets of 100 draws from the empirical law.
set.seed(2050)
m <- 100L
reps <- 500L
trials <- replicate(reps, sample.int(length(r), m, replace = TRUE))
mc_means <- colMeans(matrix(totals[trials], nrow = m))
idx <- which.min(abs(p - .5))
cell_hits <- stats::ppois(n - 1L, d$candidate_distances_km[idx] / r) >= .5
mc_cell <- colMeans(matrix(cell_hits[trials], nrow = m))
cat("Cell nearest 0.5: P =", p[idx], "  Uncertain cells =", sum(p > 0 & p < 1), "\n")
print(data.frame(target = c("expected_new", "cell_probability"),
  theoretical_MC_RMSE = c(sd_exact, sqrt(p[idx] * (1 - p[idx]))) / sqrt(m),
  observed_MC_RMSE = c(sqrt(mean((mc_means - mean(totals))^2)),
                       sqrt(mean((mc_cell - p[idx])^2))),
  frontier_abs_error = c(abs(f$stats$expected_occupied - stay - mean(totals)), err)))
# Hold observations and habitat fixed. Vary horizon and kernel, not the species.
for (spec in list(k, dispersal_kernel_spec("gamma", 2.9674, shape = .2),
                 dispersal_kernel_spec("gamma", 2.9674, shape = 2))) {
  for (h in c(50, 65)) {
    a <- dispersal_frontier(land, c(2050 - h, 2050), src, spec, u, thr)
    cat(spec$kernel, "shape", if (spec$kernel == "gamma") spec$parameters$shape else 1,
        "years", h, "expected new", a$stats$expected_occupied - stay,
        "gap", a$stats$expected_gap, "saturation rate", a$stats$saturation_rate, "\n")
  }
}
