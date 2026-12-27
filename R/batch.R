# All input rasters live in one catalogue. A key denotes an environmental
# surface, NOT a time step: the same surface may occur on several trajectories.
.batch_names <- function(x, label) {
  if (!is.list(x) || !length(x) || is.null(names(x)) || anyNA(names(x)) ||
      any(!nzchar(trimws(names(x)))) || anyDuplicated(names(x))) {
    stop(label, " must be a non-empty list with unique, non-blank names.")
  }
}

.batch_pack <- function(x, read = FALSE) {
  if (!read && inherits(x, "SpatRaster")) {
    # A worker's temporary files can disappear before the parent reads them.
    paths <- terra::sources(x)
    backed <- length(paths) && all(nzchar(paths)) && all(file.exists(paths))
    if (backed) {
      tmp <- normalizePath(tempdir(), winslash = "/")
      backed <- !any(startsWith(normalizePath(paths, winslash = "/"), paste0(tmp, "/")))
    }
    return(terra::wrap(x, proxy = backed))
  }
  if (!read && inherits(x, "SpatVector")) return(terra::wrap(x))
  if (read && inherits(x, c("PackedSpatRaster", "PackedSpatVector"))) return(terra::unwrap(x))
  if (is.list(x) && !is.object(x)) return(lapply(x, .batch_pack, read = read))
  x
}

.batch_options <- function(x, reserved) {
  if (is.null(x) || identical(x, list())) return(list())
  .batch_names(x, "options")
  if (any(names(x) %in% reserved)) stop("Reserved argument in options.")
  x
}

.batch_predict <- function(model, data) {
  result <- rep(NA_real_, nrow(data))
  ok <- stats::complete.cases(data)
  if (any(ok)) result[ok] <- .predict_values(model, data[ok, , drop = FALSE])
  result
}

.batch_one <- function(job, env, paths, base_year, opt, folder) {
  allowed <- c("occ", "bg", "absence", "background", "variables", "source",
               "rate_km", "kernel", "distances", "threshold", "maturity_years", "history",
               "retention")
  .batch_names(job, "species job")
  if (!"occ" %in% names(job) || !all(names(job) %in% allowed))
    stop("Each species needs occ and only documented job fields.")
  dynamic <- "history" %in% names(job)
  if (!dynamic && "retention" %in% names(job)) stop("retention requires history.")
  if (dynamic && any(c("kernel","distances","maturity_years") %in% names(job)))
    stop("history cannot be combined with kernel, distances or maturity_years.")
  if (!dynamic && sum(c("rate_km", "kernel", "distances") %in% names(job)) != 1L)
    stop("Choose exactly one of rate_km, kernel or distances.")
  if (sum(c("bg", "absence", "background") %in% names(job)) > 1L)
    stop("Choose one of bg, absence and background.")
  vars <- job$variables %||% names(env$base)
  if (!is.character(vars) || !length(vars) || anyDuplicated(vars) ||
      !all(vars %in% names(env$base))) stop("Invalid variables.")
  e <- env$base[[vars]]
  points <- function(z) {
    if (is.null(z)) return(NULL)
    if (inherits(z, "SpatVector") && !terra::same.crs(z, e)) stop("Point CRS mismatch.")
    xy <- .coords(z)
    if (!is.numeric(xy) || !nrow(xy) || any(!is.finite(xy)) ||
        anyNA(terra::cellFromXY(e, xy))) stop("Invalid training coordinates.")
    if (nrow(.extract_at(e, xy)) != nrow(xy)) stop("Missing environment at training points.")
    xy
  }
  pos <- points(job$occ)
  if (!is.null(job$source) && !inherits(job$source, "SpatRaster")) {
    src <- job$source
    if (inherits(src, "SpatVector") && !terra::same.crs(src, e)) src <- terra::project(src, e)
    xy <- source_coords(src)
    keep <- !is.na(terra::cellFromXY(e, xy))
    if (!any(keep)) stop("No source points inside the grid.")
    if (any(!keep)) warning(sum(!keep), " source points outside the grid were dropped.")
    job$source <- xy[keep, , drop = FALSE]
  }
  bg <- points(job$bg)
  neg <- points(job$absence)
  diagnostic <- NULL
  if (is.null(bg) && is.null(neg)) {
    if (dynamic) stop("history requires surveyed contrast points.")
    options <- .batch_options(job$background %||% opt$background, c("occ","env","seed"))
    sampled <- do.call(sample_background, c(list(env = e, occ = pos, seed = opt$seed), options))
    bg <- .coords(sampled)
    diagnostic <- attr(sampled, "diagnostics")
  }
  selected <- NULL
  if (dynamic) {
    steps <- lapply(paths, function(s) diff(c(base_year, as.numeric(names(s)))))
    if (!all(vapply(steps, function(x) identical(x, steps[[1]]), logical(1))))
      stop("history requires matching time steps across scenarios.")
    selected <- fit_range_dynamics(job$history, e, base_year, steps[[1]],
                  method = opt$method, fit_args = opt$fit_args, rate_km = job$rate_km,
                  retention = job$retention %||% "on")
    if (!setequal(terra::cellFromXY(e, pos), selected$state$positive) ||
        !setequal(terra::cellFromXY(e, bg %||% neg), selected$state$negative))
      stop("history must agree with baseline survey points.")
    spec <- list(kernel = selected$selected, annual_mean = selected$state$rate_km)
  } else if ("distances" %in% names(job)) {
    dist <- job$distances
    if (is.data.frame(dist)) dist <- as.list(dist)
    .batch_names(dist, "distances")
    if (!"distance" %in% names(dist)) stop("distances must include distance.")
    if (!is.null(dist$year) && any(dist$year > base_year))
      stop("Training distances include a future year.")
    selected <- do.call(select_dispersal_kernel, dist)
    spec <- selected$kernel
  } else if ("kernel" %in% names(job)) {
    spec <- job$kernel
    if (!inherits(spec, "dispersal_kernel_spec")) stop("Invalid kernel specification.")
  } else {
    spec <- dispersal_kernel_spec("exponential", job$rate_km)
  }
  model <- do.call(fit_sdm, c(list(occ = pos, bg = bg, absence = neg, env = e,
                                   method = opt$method), opt$fit_args))
  thr <- job$threshold %||% opt$threshold
  if (dynamic && identical(thr, "maxTSS")) thr <- 0.5
  if (identical(thr, "maxTSS"))
    thr <- evaluate_sdm(model, pos, bg = bg, absence = neg, env = e)$threshold
  .check_habitat_threshold(thr)
  cache <- new.env(parent = emptyenv())
  calls <- 0L
  predict_key <- function(key) {
    if (opt$reuse && exists(key, cache, inherits = FALSE)) return(cache[[key]])
    calls <<- calls + 1L
    data <- env[[key]][[vars]]
    if (terra::global(sum(is.na(data)) == 0, "sum", na.rm = TRUE)[1, 1] == 0)
      stop("No complete predictor cells in environment ", key, ".")
    if (is.null(folder)) {
      p <- stats::predict(model, data)
    } else {
      p <- terra::predict(data, model, fun = .batch_predict, na.rm = FALSE,
                          filename = file.path(folder, paste0("environment-", calls, ".tif")),
                          wopt = list(datatype = "FLT8S"))
    }
    if (opt$reuse) cache[[key]] <- p
    p
  }
  runs <- lapply(seq_along(paths), function(i) {
    route <- paths[[i]]
    yrs <- c(base_year, as.numeric(names(route)))
    suit <- terra::rast(lapply(c("base", unname(route)), predict_key))
    names(suit) <- paste0("y", yrs)
    p <- if (dynamic) {
      range_dynamics_series(suit, yrs, selected, source = job$source, threshold = thr)
    } else dispersal_series(suit, yrs, source = job$source, threshold = thr, kernel = spec,
                          suitability_threshold = thr, binary_threshold = opt$reach,
                          maturity_years = job$maturity_years %||% 0)
    p$suitability <- suit
    if (!is.null(folder)) {
      for (k in c("suitability","binary","invadable")) {
        path <- file.path(folder, paste0("scenario-", i, "-", k, ".tif"))
        p[[k]] <- terra::writeRaster(p[[k]], path, datatype = "FLT8S")
      }
    }
    p
  })
  names(runs) <- names(paths)
  label <- if (!is.null(selected)) selected$selected else spec$kernel
  list(runs = runs, method = model$method, kernel = spec, selected = label,
       selection = selected, threshold = thr, n_occ = nrow(pos),
       n_contrast = nrow(bg %||% neg), background = diagnostic, projections = calls)
}

.batch_worker <- function(i, jobs, env, paths, base_year, opt, folder, packed) {
  if (packed) {
    env <- .batch_pack(env, TRUE)
    job <- .batch_pack(jobs[[i]], TRUE)
    opt <- .batch_pack(opt, TRUE)
  } else job <- jobs[[i]]
  opt$seed <- as.integer((as.double(opt$seed) + i - 1) %% .Machine$integer.max)
  set.seed(opt$seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  out <- if (!is.null(folder)) file.path(folder, paste0("species-", i))
  if (!is.null(out) && !dir.create(out)) stop("Cannot create species directory.")
  result <- tryCatch(.batch_one(job, env, paths, base_year, opt, out),
                     error = function(e) {
                       if (opt$on_error == "stop") stop(names(jobs)[i], ": ", conditionMessage(e))
                       list(error = conditionMessage(e))
                     })
  if (packed) .batch_pack(result) else result
}

#' Run a catalogue of time-dependent projections across species
#' @export
run_sdm_batch <- function(jobs, env, scenarios, baseline_year, method = "maxnet",
                          fit_args = list(), background = list(), threshold = "maxTSS",
                          reach = 0.5, seed = 1L, workers = 1L, output = NULL,
                          reuse = TRUE, on_error = c("stop", "record")) {
  .batch_names(jobs, "jobs")
  .batch_names(env, "env")
  .batch_names(scenarios, "scenarios")
  whole <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x == floor(x)
  if (!whole(baseline_year) || !whole(workers) || workers < 1 ||
      !whole(seed) || seed < 0 || seed >= .Machine$integer.max)
    stop("Invalid baseline_year, workers or seed.")
  if (!is.logical(reuse) || length(reuse) != 1L || is.na(reuse)) stop("Invalid reuse.")
  if (!"base" %in% names(env)) stop("Environmental catalogue needs a base entry.")
  base <- env$base
  if (!inherits(base, "SpatRaster") || !nzchar(terra::crs(base)) ||
      anyDuplicated(names(base)) || any(!nzchar(names(base)))) stop("Invalid base raster.")
  for (x in env) {
    if (!inherits(x, "SpatRaster") || !setequal(names(x), names(base)) ||
        anyDuplicated(names(x)) ||
        !isTRUE(terra::compareGeom(base, x, stopOnError = FALSE, res = TRUE, crs = TRUE)))
      stop("Catalogue grids, CRS and predictor names must match base.")
  }
  for (s in scenarios) {
    y <- suppressWarnings(as.numeric(names(s)))
    if (!is.character(s) || !length(s) || length(y) != length(s) ||
        any(!is.finite(y)) || any(y != floor(y)) || any(diff(c(baseline_year, y)) <= 0) ||
        !all(s %in% names(env))) stop("Use increasing future years named on valid catalogue keys.")
  }
  opt <- list(seed = seed, method = match.arg(method,c("maxnet","glm","gam","gbm","randomForest")),
              fit_args = .batch_options(fit_args, c("occ","bg","absence","env","method")),
              background = background, threshold = threshold, reach = reach,
              reuse = reuse, on_error = match.arg(on_error))
  if (!is.null(output)) {
    if (!is.character(output) || length(output) != 1L || !nzchar(output) ||
        file.exists(output) || !dir.create(output, recursive = TRUE))
      stop("output must be a new writable directory.")
    output <- normalizePath(output, winslash = "/")
  }
  # Both serial and parallel jobs use the same RNG and species-specific seed.
  rng <- RNGkind()
  saved <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(rng))
    if (is.null(saved)) {
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(".Random.seed", envir = globalenv())
    } else assign(".Random.seed", saved, envir = globalenv())
  }, add = TRUE)
  if (workers > 1L) {
    if (!requireNamespace("future", quietly = TRUE) ||
        !requireNamespace("future.apply", quietly = TRUE)) stop("Install future and future.apply.")
    old <- future::plan("list")
    on.exit(future::plan(old), add = TRUE)
    future::plan(future::multisession, workers = min(workers, length(jobs)))
    ans <- future.apply::future_lapply(seq_along(jobs), .batch_worker,
      jobs = .batch_pack(jobs), env = .batch_pack(env), paths = scenarios,
      base_year = baseline_year, opt = .batch_pack(opt), folder = output, packed = TRUE,
      future.seed = TRUE)
    ans <- lapply(ans, .batch_pack, read = TRUE)
  } else {
    ans <- lapply(seq_along(jobs), .batch_worker, jobs = jobs, env = env, paths = scenarios,
                  base_year = baseline_year, opt = opt, folder = output, packed = FALSE)
  }
  names(ans) <- names(jobs)
  bad <- vapply(ans, function(x) !is.null(x$error), logical(1))
  failures <- data.frame(species = names(ans)[bad], error = unname(vapply(ans[bad],
                         function(x) x$error, character(1))))
  good <- ans[!bad]
  manifest <- data.frame()
  richness <- list()
  if (length(good)) {
    manifest <- do.call(rbind, lapply(names(good), function(nm) {
      m <- good[[nm]]
      do.call(rbind, lapply(names(scenarios), function(sc)
        data.frame(species = nm, species_id = match(nm, names(jobs)), scenario = sc,
                   scenario_id = match(sc, names(scenarios)), method = m$method,
                   kernel = m$selected, annual_km = m$kernel$annual_mean,
                   spatial_weight = if (inherits(m$selection,"range_dynamics"))
                     m$selection$weight else NA_real_,
                   persistence = if (inherits(m$selection,"range_dynamics"))
                     m$selection$persistence else NA,
                   threshold = m$threshold, n_occ = m$n_occ, n_contrast = m$n_contrast,
                   m$runs[[sc]]$stats, row.names = NULL)))
    }))
    # NA means incomplete coverage. A partial set of species is never silently
    # presented as the full assemblage.
    if (!any(bad)) {
      richness <- lapply(seq_along(scenarios), function(j) {
        v <- Reduce("+", lapply(good, function(m) m$runs[[j]]$binary))
        if (!is.null(output)) v <- terra::writeRaster(v, file.path(output,
          paste0("richness-", j, ".tif")), datatype = "INT4S")
        v
      })
      names(richness) <- names(scenarios)
    }
  }
  if (!is.null(output)) {
    utils::write.csv(manifest, file.path(output, "manifest.csv"), row.names = FALSE)
    utils::write.csv(failures, file.path(output, "failures.csv"), row.names = FALSE)
  }
  list(species = good, manifest = manifest, failures = failures, richness = richness,
       scenarios = scenarios, output = output)
}
