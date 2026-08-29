# Multi-model ensemble projection with pixel-wise uncertainty.
#
# megaSDM ensembles *replicates* of a single MaxEnt model by taking the pixel
# median; biomod2 generalises this to multi-algorithm ensembles and reports
# variability across models. This module combines both: fit several algorithms
# (optionally with bootstrapped replicates), then project and aggregate them
# into a consensus map plus uncertainty layers (sd, coefficient of variation,
# 95% CI width).

#' Fit a multi-model ensemble
#'
#' Fits several modelling methods (optionally with multiple bootstrapped
#' replicates per method) on the same data, returning a `spatioSDM_ensemble`
#' object that [ensemble_project()] can aggregate.
#'
#' @param occ Occurrence points (SpatVector or 2-column matrix/data.frame).
#' @param env SpatRaster of predictors.
#' @param bg Background points, or `absence` for true absences.
#' @param absence Optional true-absence points.
#' @param methods Character vector of methods passed to [fit_sdm()].
#' @param nrep Integer >= 1. Number of bootstrapped replicates per method.
#'   When `> 1`, background (or absence) points are resampled with replacement
#'   per replicate to generate model diversity.
#' @param seed Integer seed for reproducible replicate sampling.
#' @param parallel Logical. If `TRUE`, the method x replicate fits are run in
#'   parallel via `future.apply::future_lapply()`, using the plan configured by
#'   the caller.
#' @param workers Optional integer. When `parallel = TRUE` and `workers` is
#'   given, a `multisession` plan with that many workers is set up for this call
#'   and reset to `sequential` afterwards.
#' @param ... Further arguments passed through to [fit_sdm()].
#'
#' @return A `spatioSDM_ensemble` object (a named list of `spatioSDM_fit`
#'   objects, one per method x replicate).
#' @export
fit_ensemble <- function(occ, env, bg = NULL, absence = NULL,
                         methods = c("glm", "gbm", "maxnet", "randomForest"),
                         nrep = 1, seed = 1, parallel = FALSE, workers = NULL,
                         ...) {
  # Enumerate (method, replicate) combinations in column-major order so that
  # each element maps back to a stable name.
  combos <- expand.grid(rep = seq_len(nrep), method = methods,
                        stringsAsFactors = FALSE)

  # terra objects are external C++ pointers that do not survive future's
  # process serialisation; wrap() turns them into portable R data.
  if (parallel) {
    env_w <- terra::wrap(env)
    occ_w <- terra::wrap(occ)
    bg_w <- if (is.null(bg)) NULL else terra::wrap(bg)
    absence_w <- if (is.null(absence)) NULL else terra::wrap(absence)
  }

  model_list <- .lapply_indexed(seq_len(nrow(combos)), function(i) {
    if (parallel) {
      env <- terra::unwrap(env_w)
      occ <- terra::unwrap(occ_w)
      bg <- if (is.null(bg_w)) NULL else terra::unwrap(bg_w)
      absence <- if (is.null(absence_w)) NULL else terra::unwrap(absence_w)
    }

    m <- combos$method[i]
    r <- combos$rep[i]
    nm <- if (nrep > 1) paste0(m, "_rep", r) else m

    bg_r <- bg; absence_r <- absence
    if (nrep > 1) {
      if (!is.null(bg)) {
        bg_r <- .resample_points(bg, seed + i)
      } else if (!is.null(absence)) {
        absence_r <- .resample_points(absence, seed + i)
      }
    }

    mod <- fit_sdm(occ, env, bg = bg_r, absence = absence_r,
                   method = m, ...)
    # Wrap the embedded env raster so the fit object survives process transfer.
    if (parallel) mod$env <- terra::wrap(mod$env)
    list(name = nm, model = mod)
  }, parallel = parallel, workers = workers)

  models <- lapply(model_list, `[[`, "model")
  names(models) <- vapply(model_list, `[[`, character(1), "name")
  # Unwrap env rasters back to SpatRaster in the parent process.
  if (parallel) {
    models <- lapply(models, function(m) {
      m$env <- terra::unwrap(m$env)
      m
    })
  }
  structure(models, class = "spatioSDM_ensemble")
}

#' Project and aggregate a model ensemble
#'
#' Predicts every model in an ensemble onto new data and aggregates the
#' predictions into a consensus map plus uncertainty layers.
#'
#' @param object A `spatioSDM_ensemble`, a `spatioSDM_fit`, or a list of
#'   `spatioSDM_fit` objects.
#' @param newdata A SpatRaster of predictors (returns a SpatRaster) or a
#'   data.frame/matrix of predictor values (returns a data.frame).
#' @param metrics Character vector naming which statistics to return. Any of
#'   `"median"`, `"mean"`, `"sd"`, `"cv"` (coefficient of variation),
#'   `"ci95"` (95% interval width), `"min"`, `"max"`.
#'
#' @return A SpatRaster with one layer per metric, or a data.frame with one
#'   column per metric.
#' @export
#' @examples
#' # see tests/testthat/test-ensemble.R
ensemble_project <- function(object, newdata,
                             metrics = c("median", "mean", "sd")) {
  models <- .as_model_list(object)

  if (inherits(newdata, "SpatRaster")) {
    preds <- terra::rast(lapply(models, function(m) predict(m, newdata)))
    return(.aggregate_raster(preds, metrics))
  }

  # data.frame / matrix input
  preds <- do.call(cbind, lapply(models, function(m) predict(m, newdata)))
  .aggregate_matrix(preds, metrics)
}

#' Predict from a fitted ensemble
#'
#' @param object A `spatioSDM_ensemble` object from [fit_ensemble()].
#' @param newdata A SpatRaster of predictors, or a data.frame/matrix of
#'   predictor values.
#' @param ... Arguments passed to [ensemble_project()] (e.g. `metrics`).
#'
#' @return See [ensemble_project()].
#' @export
predict.spatioSDM_ensemble <- function(object, newdata, ...) {
  ensemble_project(object, newdata, ...)
}

# --- internal helpers ---------------------------------------------------------

.as_model_list <- function(object) {
  if (inherits(object, "spatioSDM_fit")) return(list(object))
  if (inherits(object, "spatioSDM_ensemble")) return(unclass(object))
  if (is.list(object) &&
      all(vapply(object, inherits, logical(1), "spatioSDM_fit"))) {
    return(object)
  }
  stop("`object` must be a spatioSDM_fit, spatioSDM_ensemble, or list of spatioSDM_fit objects.")
}

.resample_points <- function(x, seed) {
  set.seed(seed)
  if (inherits(x, "SpatVector")) {
    n <- nrow(x)
    return(x[sample.int(n, n, replace = TRUE), ])
  }
  m <- as.matrix(x)
  n <- nrow(m)
  m[sample.int(n, n, replace = TRUE), , drop = FALSE]
}

# One aggregator per metric, applied to a numeric vector (a pixel's predictions).
# Each guards against all-NA input (min/max/mean would otherwise return
# Inf/-Inf/NaN and silently corrupt the raster).
.metric_fun <- function(metric) {
  guard <- function(v, f) if (all(is.na(v))) NA_real_ else f(v)
  switch(metric,
    median = function(v) guard(v, function(v) stats::median(v, na.rm = TRUE)),
    mean   = function(v) guard(v, function(v) mean(v, na.rm = TRUE)),
    sd     = function(v) guard(v, function(v) stats::sd(v, na.rm = TRUE)),
    cv     = function(v) guard(v, function(v) {
      m <- mean(v, na.rm = TRUE)
      if (is.na(m) || m == 0) {
        NA_real_
      } else {
        stats::sd(v, na.rm = TRUE) / m
      }
    }),
    ci95   = function(v) guard(v, function(v) {
      q <- stats::quantile(v, c(0.025, 0.975), na.rm = TRUE)
      as.numeric(q[2] - q[1])
    }),
    min    = function(v) guard(v, function(v) min(v, na.rm = TRUE)),
    max    = function(v) guard(v, function(v) max(v, na.rm = TRUE)),
    stop("Unknown metric: ", metric)
  )
}

.aggregate_raster <- function(stack, metrics) {
  # terra::app fails on single-layer rasters (fun receives a scalar, not a
  # vector). Handle the single-layer case directly.
  if (terra::nlyr(stack) == 1) {
    single <- stack[[1]]
    na_layer <- function() {
      out <- single
      terra::values(out) <- NA_real_
      out
    }
    layers <- lapply(metrics, function(met) {
      lyr <- switch(met,
        median = single,
        mean   = single,
        min    = single,
        max    = single,
        sd     = na_layer(),
        cv     = na_layer(),
        ci95   = na_layer(),
        stop("Unknown metric: ", met)
      )
      names(lyr) <- met
      lyr
    })
    return(terra::rast(layers))
  }

  layers <- lapply(metrics, function(met) {
    lyr <- terra::app(stack, .metric_fun(met))
    names(lyr) <- met
    lyr
  })
  terra::rast(layers)
}

.aggregate_matrix <- function(mat, metrics) {
  out <- lapply(metrics, function(met) {
    f <- .metric_fun(met)
    vapply(seq_len(nrow(mat)), function(i) f(mat[i, ]), numeric(1))
  })
  names(out) <- metrics
  as.data.frame(out)
}
