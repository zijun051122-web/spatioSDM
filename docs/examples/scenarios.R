# Simulated data. Hold out the east for evaluation, then use the full baseline
# for a separate two-species scenario projection.
library(spatioSDM)
library(terra)
set.seed(42)

grid <- rast(nrows = 15, ncols = 20, xmin = 400000, xmax = 420000,
             ymin = 5000000, ymax = 5015000, crs = "EPSG:32632")
east <- init(grid, "col")
north <- 16 - init(grid, "row")
env <- c(8 + east / 4, 400 + north * 20)
names(env) <- c("temp", "rain")
gradient <- -1 + (east - 10) / 5 + (north - 8) / 3
weight <- plogis(values(gradient, mat = FALSE))
ids <- sample.int(ncell(grid), 55, prob = weight)
occ <- xyFromCell(env, ids)

# Test habitat ranking in the eastern five columns.
train <- values(east, mat = FALSE)[ids] <= 15
occ_train <- occ[train, , drop = FALSE]
occ_test <- occ[!train, , drop = FALSE]
bg_train <- sample_background(env, occ_train, n = 100,
                              accessible = east <= 15, seed = 1)
bg_test <- sample_background(env, occ_test, n = 30,
                             accessible = east > 15, seed = 2)

fit <- fit_sdm(occ_train, env, bg = bg_train, method = "glm")
suit <- predict(fit, env)
score <- evaluate_sdm(fit, occ_test, bg = bg_test)
print(round(score$auc, 3))

# Refit on all baseline cells for the scenario exercise.
other <- xyFromCell(env, sample.int(ncell(env), 40))
jobs <- list(
  A = list(occ = occ, source = occ, rate_km = 1.6),
  B = list(occ = other, source = other, rate_km = 1.8, maturity_years = 2)
)
warm <- env
warm[["temp"]] <- env[["temp"]] + 2
scenarios <- list(
  unchanged = c("2021" = "base", "2022" = "base"),
  warming = c("2021" = "warm", "2022" = "warm")
)

batch <- run_sdm_batch(
  jobs, env = list(base = env, warm = warm), scenarios = scenarios,
  baseline_year = 2020, method = "glm", threshold = 0.25,
  background = list(n = 100, method = "hybrid"), seed = 3
)
print(batch$manifest[, c("species", "scenario", "year", "NumberCells")])
print(batch$richness$warming)
stopifnot(is.finite(score$auc), nrow(batch$manifest) == 12L,
          nlyr(batch$richness$warming) == 3L)
