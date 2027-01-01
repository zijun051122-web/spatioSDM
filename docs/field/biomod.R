# Optional integration demonstration. From the repository root:
# Rscript --vanilla docs/field/biomod.R NEW_OUTPUT_DIR
# Requires biomod2, randomForest, terra, spatioSDM and WorldClim 2.1.
# Source records and reuse terms: docs/field/README.md.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || file.exists(args[1])) {
  stop("Provide one new output directory after docs/field/biomod.R")
}
library(spatioSDM)
library(terra)
library(biomod2)
# Serial execution, no parallel backend required.
foreach::registerDoSEQ()
source("docs/atlas-input.R", encoding = "UTF-8")
cells <- read.csv("docs/field/rockies-cells.csv")
rates <- read.csv("docs/field/rockies-rates.csv")
grid <- rast(xmin = -280000, xmax = 768000, ymin = -272000, ymax = 256000,
             resolution = 8000,
             crs = "+proj=aeqd +lat_0=46.977066 +lon_0=-113.599682 +datum=WGS84 +units=m")
# Static BIO1, BIO4, BIO12, BIO15 and the two geographic gradients used in front-input.R.
climate <- terra::project(at_world(), grid, method = "bilinear")
env <- c(climate, init(grid, "x") / 1000, init(grid, "y") / 1000)
names(env) <- c("temp", "season", "rain", "variation", "easting", "northing")
stopifnot(all(is.finite(values(env))))
root <- tempfile("biomod-rockies-")
dir.create(root)
seed <- 42L
project_bird <- function(id) {
  d <- cells[cells$species == id, ]
  train <- subset(d, west == 1)
  test <- d$cell[d$west == 0]
  stopifnot(!any(train$cell %in% test), all(is.na(d$baseline[d$west == 0])))
  xy <- xyFromCell(grid, train$cell)
  input <- BIOMOD_FormatingData(resp.name = id, resp.var = train$baseline,
                                resp.xy = xy, expl.var = env, dir.name = root,
                                data.type = "binary", seed.val = seed)
  # A random split is requested by the 4.3-4-6 API. Only models refitted
  # to all western training records (allRun) enter the ensemble.
  models <- BIOMOD_Modeling(
    bm.format = input, modeling.id = "west1996", models = c("GLM", "RF"),
    CV.strategy = "random", CV.nb.rep = 1, CV.perc = 0.8, CV.do.full.models = TRUE,
    OPT.strategy = "default", metric.eval = "AUCroc", seed.val = seed,
    nb.cpu = 1, do.progress = FALSE
  )
  members <- get_built_models(models)
  members <- members[grepl("_allRun_", members, fixed = TRUE)]
  stopifnot(length(members) == 2L, any(endsWith(members, "GLM")),
            any(endsWith(members, "RF")))
  # Keep both full-data models with equal weights. The zero AUC threshold
  # does not choose either member on its in-sample score.
  ensemble <- BIOMOD_EnsembleModeling(
    bm.mod = models, models.chosen = members, em.by = "all", em.algo = "EMmean",
    metric.select = "AUCroc", metric.select.thresh = 0,
    metric.select.dataset = "calibration", metric.eval = "AUCroc", seed.val = seed,
    nb.cpu = 1, do.progress = FALSE
  )
  forecast <- BIOMOD_EnsembleForecasting(
    bm.em = ensemble, new.env = env, proj.name = "baseline",
    on_0_1000 = FALSE, digits = 6, nb.cpu = 1
  )
  h <- get_predictions(forecast)
  stopifnot(inherits(h, "SpatRaster"), nlyr(h) == 1L, compareGeom(grid, h))
  h0 <- values(h, mat = FALSE)
  stopifnot(all(is.finite(h0)), min(h0) >= 0, max(h0) <= 1)
  history <- data.frame(site = train$cell, cell = train$cell,
                        year = 1996L, detected = train$baseline)
  # Only the spatial branches read the proxy rate from earlier western surveys.
  step <- function(k) {
    a <- survey_diffusion(rep(h, 3), c(1996, 1998, 2000), history,
                          rate_km = rates$rate_km[rates$species == id],
                          kernel = k, cells = test)
    as.vector(a$scores)
  }
  data.frame(species = id, cell = rep(test, 2), year = rep(c(1998L, 2000L), each = length(test)),
             ensemble = rep(h0[test], 2), habitat = step("habitat"),
             dual = step("dual"), window = step("window"))
}
pred <- do.call(rbind, lapply(rates$species, project_bird))
observations <- read.csv("docs/field/rockies-visits.csv")
key <- c("species", "year", "cell")
stopifnot(!anyDuplicated(observations[key]), !anyDuplicated(pred[key]))
test <- merge(observations[c(key, "detected")], pred, by = key, all.x = TRUE)
stopifnot(nrow(test) == 360L, all(complete.cases(test)))
arms <- c("ensemble", "habitat", "dual", "window")
errors <- do.call(rbind, lapply(split(test, test[c("species", "year")]), function(d) {
  mse <- vapply(d[arms], function(p) mean((p - d$detected)^2), 0)
  data.frame(species = d$species[1], year = d$year[1], n = nrow(d), t(mse))
}))
rownames(errors) <- NULL
print(errors)
print(colMeans(errors[arms]))
# Write only to a fresh output directory. The repository keeps a frozen copy.
stopifnot(dir.create(args[1], recursive = TRUE))
write.csv(test[c(key, arms)], file.path(args[1], "biomod-scores.csv"), row.names = FALSE)
write.csv(errors, file.path(args[1], "biomod-errors.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(args[1], "session.txt"))
