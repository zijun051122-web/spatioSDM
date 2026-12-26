# From the repository root:
# Rscript docs/atlas-background.R ../full_runs/spatio-atlas-v3 --varela
# Omit --varela to skip the slower, approximate-size official design.
# This is a quota and cell-validity check only. No fitting or future records.
source("docs/atlas-input.R")
pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(TRUE)
root <- args[1L]
stopifnot(dir.exists(root), as.character(packageVersion("megaSDM")) == "2.0.0")
ref <- file.path(Sys.getenv("ATLAS_MEGA", "../reference_packages/megaSDM"),
                 "R", "BackgroundPoints.R")
if (file.exists(ref)) {
  upstream <- new.env()
  source(ref, local = upstream)
  stopifnot(identical(body(upstream$BackgroundPoints), body(megaSDM::BackgroundPoints),
                      ignore.srcref = TRUE))
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
designs <- c("megaSDM_random", "random", "environment", "hybrid")
if ("--varela" %in% args) designs <- c(designs, "megaSDM_Varela")

official <- function(s, masked, n, method) {
  f <- tempfile("atlas-bg-")
  stopifnot(dir.create(f))
  on.exit(unlink(f, recursive = TRUE))
  megaSDM::BackgroundPoints(s, masked, f, nbg = n, method = method, ncores = 1)
  d <- read.csv(file.path(f, paste0(s, "_background.csv")), check.names = FALSE)
  # These are raster x/y in projected metres even when labelled Longitude/Latitude.
  cols <- if (method == "random") c("Longitude", "Latitude") else c("x", "y")
  stopifnot(all(d$Species == s), all(c(cols, names(masked)) %in% names(d)))
  # terra 1.9.46 can give 'out,x,y,...' for an empty xy sample. Renaming
  # columns 1:2 upstream then gives 'Longitude,Latitude,y,...' with no rows.
  xy <- if (nrow(d)) as.matrix(d[cols]) else matrix(numeric(), 0L, 2L)
  list(xy = xy, fields = paste(names(d), collapse = "|"), env = as.matrix(d[names(masked)]))
}

check_draw <- function(s, g, e, v, masked, train, candidates, occupied, n, seed, method) {
  warnings <- messages <- character()
  err <- ""
  clean <- function(x) paste(unique(trimws(gsub("[\r\n]+", " ", x))), collapse = " | ")
  set.seed(seed)
  out <- tryCatch(withCallingHandlers({
    if (startsWith(method, "megaSDM_")) {
      official(s, masked, n, sub("^megaSDM_", "", method))
    } else {
      z <- sample_background(train, g$pos, n = n, method = method,
                             seed = seed, exclude_occ = TRUE)
      stopifnot(attr(z, "diagnostics")$zones$eligible == length(candidates))
      list(xy = as.matrix(z[c("x", "y")]), fields = "", cell = z$cell)
    }
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }, message = function(m) {
    messages <<- c(messages, conditionMessage(m))
    invokeRestart("muffleMessage")
  }), error = function(e) {
    err <<- clean(conditionMessage(e))
    NULL
  })
  returned <- valid <- unique_valid <- overlap <- NA_integer_
  if (!is.null(out)) {
    returned <- nrow(out$xy)
    cell <- if (returned) terra::cellFromXY(e, out$xy) else numeric()
    ok <- cell %in% candidates
    valid <- sum(ok)
    unique_valid <- length(unique(cell[ok]))
    overlap <- sum(cell %in% occupied)
    if (valid) {
      # Verify cell centres, reported IDs and all official CSV predictors.
      stopifnot(max(abs(out$xy[ok, , drop = FALSE] - terra::xyFromCell(e, cell[ok]))) < 1e-7)
      if (!is.null(out$cell)) stopifnot(all(cell[ok] == out$cell[ok]))
      if (!is.null(out$env)) {
        expected <- v[cell[ok], , drop = FALSE]
        stopifnot(all(abs(out$env[ok, , drop = FALSE] - expected) <=
                        1e-10 * pmax(1, abs(expected))))
      }
    }
  }
  data.frame(seed, method, requested = n, eligible = length(candidates), returned, valid,
             unique_valid, invalid = returned - valid, duplicates = valid - unique_valid,
             occupied_overlap = overlap, exact_quota = !is.null(out) && returned == n,
             complete = !is.null(out) && returned == n && unique_valid == n,
             csv_fields = if (is.null(out)) "" else out$fields,
             warning = clean(warnings), message = clean(messages), error = err)
}

run_project <- function(id) {
  a <- at_load(id, root)
  e <- a$env$base
  v <- terra::values(e, mat = TRUE)
  finite <- which(rowSums(!is.finite(v)) == 0L)
  mask_cells <- function(keep) {
    x <- v
    x[-keep, ] <- NA_real_
    terra::setValues(terra::rast(e), x)
  }
  rows <- list()
  for (s in names(a$panel)) {
    g <- a$panel[[s]]
    pos <- terra::cellFromXY(e, g$pos)
    neg <- terra::cellFromXY(e, g$neg)
    n <- min(100L, nrow(g$neg) %/% 2L)
    stopifnot(n > 0L, !anyDuplicated(c(pos, neg)), all(c(pos, neg) %in% finite))
    for (domain in c("full", "surveyed_negative")) {
      candidates <- if (domain == "full") setdiff(finite, pos) else neg
      stopifnot(length(candidates) >= n)
      # megaSDM has no occ argument. For sample_background the occupied
      # cells must be present for validation but are excluded before any
      # sampling or binning. Both designs thus have the same candidate IDs.
      masked <- mask_cells(candidates)
      train <- mask_cells(c(candidates, pos))
      for (seed in 1:3) for (method in designs) {
        res <- check_draw(s, g, e, v, masked, train, candidates, pos, n, seed, method)
        # Independent replay of terra 1.9.46's non-exhaustive projected
        # branch. The count before truncation is hypergeometric with
        # mean 5*n*length(candidates)/ncell(e). No returned cell is added.
        if (method == "megaSDM_random" && !nzchar(res$error) &&
            as.character(packageVersion("terra")) == "1.9.46" &&
            !terra::is.lonlat(e) && ncell(e) > 250 * n) {
          set.seed(seed)
          draws <- sample.int(ncell(e), 5L * n)
          stopifnot(res$returned == min(n, sum(draws %in% candidates)))
        }
        rows[[length(rows) + 1L]] <- data.frame(project = id, species = s,
          year = a$years[1L], domain, raster_cells = ncell(e), res)
      }
    }
    message(id, " ", s, " done")
  }
  do.call(rbind, rows)
}

results <- do.call(rbind, lapply(c("france", "HubbardBrook", "NAAMP_MN"), run_project))
results$terra_version <- as.character(packageVersion("terra"))
results$megaSDM_version <- as.character(packageVersion("megaSDM"))
stopifnot(nrow(results) == 72L * length(designs))
write.csv(results, "docs/atlas-background.csv", row.names = FALSE, fileEncoding = "UTF-8")
print(aggregate(cbind(complete, requested, returned, unique_valid) ~ domain + method,
                results, sum, na.action = na.pass))
if (any(nzchar(results$error))) print(table(results$error[nzchar(results$error)]))
