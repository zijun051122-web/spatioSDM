# Run from the repository root with spatioSDM and terra installed.
# Data: US Forest Service, UMT-LBMP, BioTIME 2.0 study 217 (CC BY).
# See docs/field/README.md for the data transformations and software versions.
library(spatioSDM)
library(terra)

read_field <- function(part) {
  read.csv(file.path("docs/field", paste0("rockies-", part, ".csv")))
}
cells <- read_field("cells")
rates <- read_field("rates")
years <- c(1996, 1998, 2000)

forecast_bird <- function(id) {
  d <- cells[cells$species == id, ]
  rate <- rates$rate_km[rates$species == id]
  train <- subset(d, west == 1)
  east <- d$cell[d$west == 0]
  stopifnot(nrow(train) == 439L, length(east) == 93L, !anyDuplicated(d$cell),
            all(is.na(d$baseline[d$west == 0])), all(train$baseline %in% 0:1),
            length(rate) == 1, all(is.finite(d$suitability)))

  # Shift the origin of the 8 km metric grid. Only differences are used.
  # This local frame is for distance calculations, never geographic overlays.
  h <- rast(nrows = 66, ncols = 131, xmin = 0, xmax = 131 * 8000,
            ymin = 0, ymax = 66 * 8000,
            crs = "+proj=aeqd +lat_0=0 +lon_0=0 +datum=WGS84 +units=m")
  values(h) <- NA_real_
  h[d$cell] <- d$suitability
  history <- data.frame(site = train$cell, cell = train$cell,
                        year = 1996L, detected = train$baseline)

  # Hold suitability and the time scale fixed when changing the kernel.
  predict_east <- function(k) {
    out <- survey_diffusion(rep(h, 3), years, history, rate_km = rate,
                            kernel = k, cells = east)
    stopifnot(identical(as.integer(out$cells), as.integer(east)))
    as.vector(out$scores)
  }
  data.frame(species = id, cell = rep(east, 2),
             year = rep(years[-1], each = length(east)),
             dual = predict_east("dual"), window = predict_east("window"),
             habitat = predict_east("habitat"))
}
predictions <- do.call(rbind, lapply(rates$species, forecast_bird))

# Only now read future detections and the two archived official forecasts.
observed <- read_field("visits")
key <- c("species", "year", "cell")
stopifnot(!anyDuplicated(observed[key]), !anyDuplicated(predictions[key]))
field <- merge(observed, predictions, by = key, all.x = TRUE)
stopifnot(nrow(field) == 360L, all(complete.cases(field)))
methods_scored <- c("mega", "mega_native", "dual", "window", "habitat")
field_summary <- do.call(rbind, lapply(split(field, field[c("species", "year")]),
  function(d) {
    mse <- vapply(d[methods_scored], function(p) mean((p - d$detected)^2), 0)
    data.frame(species = d$species[1], year = d$year[1], visits = nrow(d),
               detections = sum(d$detected), t(mse))
  }))
rownames(field_summary) <- NULL
print(field_summary, digits = 5)
# Each period and each species has equal weight.
print(round(colMeans(field_summary[methods_scored]), 6))
