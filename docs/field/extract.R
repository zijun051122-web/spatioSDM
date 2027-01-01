# Recreate derived cell data from a completed docs/front-run.R cache.
# From the repository root: Rscript --vanilla docs/field/extract.R FRONT_CACHE
# Raw site names, coordinates and east baseline outcomes stay outside the export.
# US Forest Service, UMT-LBMP (CC BY), via BioTIME 2.0 study 217.
# Data credits, selection rule and reuse terms are in docs/field/README.md.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
source("docs/atlas-input.R", encoding = "UTF-8")
source("docs/atlas-official.R", encoding = "UTF-8")
cache <- normalizePath(args[1], mustWork = TRUE)
survey <- at_load("Rockies", cache)
env <- survey$env$base
years <- survey$years
stopifnot(all(years == c(1996, 1998, 2000)), all(res(env) == 8000),
          nrow(env) == 66, ncol(env) == 131)
extract_species <- function(id) {
  panel <- survey$panel[[id]]
  train <- panel$base
  test <- subset(panel$test, east)
  stopifnot(!anyDuplicated(train$cell), !anyDuplicated(test[c("cell", "year")]),
            all(train$year == years[1]), max(panel$proxy$year) <= years[1],
            all(train$x < survey$cut), all(test$x >= survey$cut),
            !any(panel$history$cell %in% test$cell))
  path <- file.path(cache, "Rockies", id)
  cells <- sort(unique(c(train$cell, test$cell)))
  from <- function(x, idx = cells) {
    stopifnot(compareGeom(x, env, crs = FALSE))
    v <- values(x, mat = FALSE)[idx]
    stopifnot(all(is.finite(v)), all(v >= 0 & v <= 1))
    v
  }
  t0 <- function(mode, layer) {
    rast(file.path(path, mode, id, paste0(years[1], "_", layer, ".grd")))
  }
  matched <- which(values(t0("matched", "binary"), mat = FALSE) == 1)
  stopifnot(setequal(matched, train$cell[train$detected == 1]))
  design <- data.frame(species = id, cell = cells,
                       west = as.integer(cells %in% train$cell),
                       baseline = train$detected[match(cells, train$cell)],
                       suitability = from(t0("native", "ensembled")))
  truth <- lapply(years[-1], function(y) {
    z <- test[test$year == y, ]
    score <- function(mode) from(at_read(path, mode, id, "static", y), z$cell)
    data.frame(species = id, year = y, cell = z$cell, detected = z$detected,
               mega = score("matched"), mega_native = score("native"))
  })
  for (y in years[-1]) {
    h <- from(at_read(path, "native", id, "static", y, spread = FALSE))
    stopifnot(max(abs(h - design$suitability)) < 1e-10)
  }
  scale <- data.frame(species = id, events = nrow(panel$proxy),
                      rate_km = mean(panel$proxy$distance))
  stopifnot(abs(scale$rate_km - survey$rate[id]) < 1e-10)
  list(cells = design, visits = do.call(rbind, truth), rates = scale)
}
result <- lapply(c("Juncohyemalis", "Spinuspinus"), extract_species)
for (item in c("cells", "visits", "rates")) {
  d <- do.call(rbind, lapply(result, "[[", item))
  d <- d[do.call(order, d[intersect(c("species", "year", "cell"), names(d))]), ]
  write.csv(d, file.path("docs/field", paste0("rockies-", item, ".csv")),
            row.names = FALSE, na = "")
}
