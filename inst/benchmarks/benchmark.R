# Performance benchmark for spatioSDM.
#
# Run from the package root:
#   Rscript inst/benchmarks/benchmark.R
#
# Measures wall-clock time of the main modelling paths on synthetic data of two
# sizes, to identify bottlenecks and compare algorithms / dispersal kernels.

library(spatioSDM)
library(terra)

# --- synthetic data generator -------------------------------------------------
make_bench_data <- function(ncells = 60, n_occ = 400, n_bg = 2000) {
  set.seed(42)
  env <- rast(nrows = ncells, ncols = ncells,
              xmin = 0, xmax = ncells, ymin = 0, ymax = ncells,
              crs = "EPSG:3857")
  x <- init(env, "col") / ncells; names(x) <- "x1"
  y <- init(env, "row") / ncells; names(y) <- "x2"
  env <- c(x, y)
  v <- values(env, mat = TRUE)
  v <- v[complete.cases(v), , drop = FALSE]
  valid <- which(complete.cases(values(env, mat = TRUE)))
  prob <- plogis(2 * v[, "x1"] - 2 * v[, "x2"])
  occ <- vect(xyFromCell(env, sample(valid, n_occ, prob = prob)))
  bg <- vect(xyFromCell(env, sample(valid, n_bg)))
  list(env = env, occ = occ, bg = bg)
}

time_it <- function(expr) {
  t <- system.time(force(expr))
  unname(t["elapsed"])
}

benchmark_algorithms <- function(d) {
  cat("== fit + predict by algorithm ==\n")
  for (method in c("glm", "maxnet", "gam", "gbm", "randomForest")) {
    t_fit <- time_it(m <- fit_sdm(d$occ, d$env, bg = d$bg, method = method,
                                  n.trees = 100))
    t_pred <- time_it(predict(m, d$env))
    cat(sprintf("  %-13s fit=%6.2fs  predict=%6.2fs\n", method, t_fit, t_pred))
  }
}

benchmark_dispersal <- function(d) {
  cat("== constrain_dispersal by kernel ==\n")
  suit <- predict(fit_sdm(d$occ, d$env, bg = d$bg, method = "glm"), d$env)
  thr <- evaluate_sdm(fit_sdm(d$occ, d$env, bg = d$bg, method = "glm"),
                      d$occ, bg = d$bg)$threshold
  src <- suit >= thr
  for (k in c("exponential", "log-normal", "weibull", "cauchy", "composite")) {
    t <- time_it(constrain_dispersal(suit, src, rate = 10, kernel = k))
    cat(sprintf("  %-13s %6.2fs\n", k, t))
  }
}

benchmark_dispersal_modes <- function(d) {
  cat("== constrain_dispersal by mode ==\n")
  suit <- predict(fit_sdm(d$occ, d$env, bg = d$bg, method = "glm"), d$env)
  thr <- evaluate_sdm(fit_sdm(d$occ, d$env, bg = d$bg, method = "glm"),
                      d$occ, bg = d$bg)$threshold
  src <- suit >= thr
  t_iso   <- time_it(constrain_dispersal(suit, src, rate = 10))
  t_aniso <- time_it(constrain_dispersal(suit, src, rate = 10, direction = 0,
                                         anisotropy = 3))
  t_resist <- time_it(constrain_dispersal(suit, src, rate = 10,
                                          resistance = 1 / (suit + 0.01)))
  cat(sprintf("  %-16s %6.2fs\n", "isotropic", t_iso))
  cat(sprintf("  %-16s %6.2fs\n", "anisotropic", t_aniso))
  cat(sprintf("  %-16s %6.2fs\n", "resistance", t_resist))
}

cat("########## small grid (60x60) ##########\n")
d <- make_bench_data(60)
benchmark_algorithms(d)
benchmark_dispersal(d)
benchmark_dispersal_modes(d)

cat("\n########## large grid (150x150) ##########\n")
d2 <- make_bench_data(150)
benchmark_algorithms(d2)
benchmark_dispersal(d2)
benchmark_dispersal_modes(d2)
