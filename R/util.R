# Utility functions that round out the modelling workflow: binarising a
# suitability map, comparing fitted models side-by-side, and probability
# calibration.

#' Binarise a suitability map
#'
#' Converts a continuous suitability raster into a binary presence/absence map
#' by applying a threshold (cells `>= threshold` become 1, else 0). This is the
#' standard operation needed before dispersal-constrained projection,
#' time-step maps and richness stacking.
#'
#' @param suitability A SpatRaster of continuous suitability in `[0, 1]`, or a
#'   `"spatioSDM_fit"` object (whose prediction is used).
#' @param threshold Numeric. Binarisation threshold (see [thresholds()]).
#' @param ... For `"spatioSDM_fit"` input, arguments passed to `predict()`.
#'
#' @return A single-layer SpatRaster with values 0/1 (named "presence").
#' @export
#' @examples
#' s <- terra::rast(nrows = 5, ncols = 5, vals = seq(0, 1, length.out = 25))
#' binary_map(s, threshold = 0.5)
binary_map <- function(suitability, threshold, ...) {
  if (inherits(suitability, "spatioSDM_fit")) {
    suitability <- predict(suitability, suitability$env, ...)
  }
  if (!inherits(suitability, "SpatRaster")) {
    stop("`suitability` must be a SpatRaster or spatioSDM_fit object.")
  }
  if (!is.numeric(threshold) || length(threshold) != 1 || is.na(threshold)) {
    stop("`threshold` must be a single number.")
  }
  out <- suitability >= threshold
  names(out) <- "presence"
  out
}

#' Compare fitted SDMs side-by-side
#'
#' Evaluates each model on the same occurrence/background (or absence) points
#' and returns a data.frame of metrics (AUC, TSS, maxTSS threshold) ranked by
#' AUC. Useful for model selection.
#'
#' @param models A named list of `"spatioSDM_fit"` objects, or a
#'   `"spatioSDM_ensemble"`.
#' @param occ Occurrence points to evaluate on.
#' @param bg Background points, or `absence` for true absences.
#' @param absence Optional true-absence points.
#' @param env SpatRaster of predictors (defaults to the first model's).
#'
#' @return A data.frame with one row per model, sorted by decreasing AUC, with
#'   columns `model`, `auc`, `tss` and `threshold`.
#' @export
compare_models <- function(models, occ, bg = NULL, absence = NULL, env = NULL) {
  if (inherits(models, "spatioSDM_ensemble")) models <- unclass(models)
  if (!is.list(models) || length(models) == 0) {
    stop("`models` must be a non-empty named list of spatioSDM_fit objects.")
  }
  if (is.null(names(models)) || any(names(models) == "")) {
    names(models) <- paste0("model", seq_along(models))
  }
  env <- env %||% models[[1]]$env

  res <- lapply(seq_along(models), function(i) {
    m <- models[[i]]
    ev <- evaluate_sdm(m, occ, bg = bg, absence = absence, env = env)
    data.frame(model = names(models)[i], auc = ev$auc, tss = ev$tss,
               threshold = ev$threshold, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, res)
  out <- out[order(out$auc, decreasing = TRUE), ]
  rownames(out) <- NULL
  out
}

#' Probability calibration
#'
#' Applies isotonic (monotonic) regression to map a model's raw predicted
#' probabilities to observed occurrence frequencies, correcting systematic
#' over- or under-confidence. Returns a calibrated model object that is
#' otherwise used identically via `predict()`.
#'
#' @param object A `"spatioSDM_fit"` object from [fit_sdm()].
#' @param occ Calibration occurrence points (ideally held-out, or a subset).
#' @param bg Background points, or `absence` for true absences.
#' @param absence Optional true-absence points.
#' @param env SpatRaster of predictors (defaults to the training raster).
#'
#' @return A `"spatioSDM_fit"` object with an attached calibration map; its
#'   `predict()` method returns calibrated probabilities.
#' @export
calibrate <- function(object, occ, bg = NULL, absence = NULL, env = object$env) {
  p <- .predict_values(object, .extract_at(env, occ))
  if (!is.null(bg)) {
    b <- .predict_values(object, .extract_at(env, bg))
  } else if (!is.null(absence)) {
    b <- .predict_values(object, .extract_at(env, absence))
  } else {
    stop("Provide `bg` or `absence` for calibration.")
  }

  raw <- c(p, b)
  y <- c(rep(1, length(p)), rep(0, length(b)))

  # Isotonic regression: monotonic mapping raw -> fitted frequencies.
  iso <- stats::isoreg(raw, y)

  # Build a step-function lookup on the *sorted, deduplicated* knot points.
  # iso$x[iso$ord] is sorted x; iso$yf is already aligned to that sorted x
  # (isoreg returns yf in sorted-x order). Do NOT re-index yf with ord.
  # When the input is already sorted, iso$ord is NULL and iso$x is already
  # in sorted order.
  xs <- if (is.null(iso$ord)) iso$x else iso$x[iso$ord]
  yf <- iso$yf
  keep <- c(TRUE, diff(xs) > 0)
  knot_x <- xs[keep]
  knot_y <- yf[keep]

  cal_fn <- function(newx) {
    idx <- findInterval(newx, knot_x)
    idx <- pmax(1, idx)
    knot_y[idx]
  }

  out <- object
  out$cal_fn <- cal_fn
  out
}
