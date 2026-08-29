# Model diagnostics inspired by the `dismo` package (Hijmans et al. 2017):
# permutation variable importance, response (partial dependence) curves, and a
# set of common binary thresholds. Unlike dismo, these operate on any
# `spatioSDM_fit` object through its `predict()` method, so they work for every
# modelling backend in this package.

#' Permutation variable importance
#'
#' Quantifies the contribution of each predictor by permuting its values and
#' measuring the resulting drop in AUC (mean over `n_perm` random permutations).
#' A larger value indicates a more important variable.
#'
#' @param object A `"spatioSDM_fit"` object from [fit_sdm()].
#' @param occ Occurrence points (held-out or training).
#' @param bg Background points (or `absence` for true absences).
#' @param absence Optional true-absence points.
#' @param n_perm Integer. Number of random permutations per variable. Default 20.
#' @param seed Integer seed for reproducible permutations.
#' @param env SpatRaster of predictors (defaults to the training raster).
#'
#' @details
#' **Choice of algorithm matters for interpretability.** In empirical testing
#' (fire ant, ragweed, purple loosestrife, Asian tiger mosquito), `maxnet`
#' produced much sharper, more interpretable importance rankings than
#' `randomForest`, which spreads importance thinly across correlated predictors.
#' The `maxnet` L1-regularisation suppresses redundant variables and concentrates
#' importance on the true drivers. Prefer a `maxnet`-fitted model for variable
#' importance; use other backends only when a strong a priori reason exists.
#'
#' @return A data.frame with columns `variable`, `importance` (mean AUC drop)
#'   and `sd` (across permutations), sorted by decreasing importance.
#' @export
#' @examples
#' env <- terra::rast(list(x1 = terra::rast(nrows = 8, ncols = 8, vals = rnorm(64)),
#'                         x2 = terra::rast(nrows = 8, ncols = 8, vals = rnorm(64))))
#' occ <- terra::vect(cbind(x = c(1, 2, 3), y = c(1, 2, 1)))
#' bg <- terra::spatSample(terra::ext(env), 30, lonlat = FALSE)
#' # Prefer maxnet for interpretable importance (see Details).
#' m <- fit_sdm(occ, env, bg = bg, method = "maxnet")
#' variable_importance(m, occ, bg = bg, n_perm = 5, seed = 1)
variable_importance <- function(object, occ, bg = NULL, absence = NULL,
                                n_perm = 20, seed = 1, env = object$env) {
  occ_ex <- .extract_at(env, occ)
  if (!is.null(bg)) {
    bg_ex <- .extract_at(env, bg)
  } else if (!is.null(absence)) {
    bg_ex <- .extract_at(env, absence)
  } else {
    stop("Provide `bg` or `absence`.")
  }

  base_auc <- .auc(.predict_values(object, occ_ex), .predict_values(object, bg_ex))
  vn <- object$varnames
  set.seed(seed)

  imp <- lapply(vn, function(v) {
    drops <- replicate(n_perm, {
      combined <- c(occ_ex[[v]], bg_ex[[v]])
      perm <- sample(combined)
      occ_p <- occ_ex; bg_p <- bg_ex
      occ_p[[v]] <- perm[seq_len(nrow(occ_p))]
      bg_p[[v]] <- perm[(nrow(occ_p) + 1):length(perm)]
      auc_p <- .auc(.predict_values(object, occ_p), .predict_values(object, bg_p))
      base_auc - auc_p
    })
    c(importance = mean(drops), sd = stats::sd(drops))
  })

  out <- data.frame(variable = vn,
                    importance = vapply(imp, `[`, numeric(1), "importance"),
                    sd = vapply(imp, `[`, numeric(1), "sd"))
  out <- out[order(out$importance, decreasing = TRUE), ]
  rownames(out) <- NULL
  out
}

#' Response (partial dependence) curve
#'
#' Computes the predicted suitability along the range of one variable while
#' holding all other predictors at their median (a partial-dependence curve).
#' This is the analogue of `dismo::response()` for any `spatioSDM_fit` model.
#'
#' @param object A `"spatioSDM_fit"` object from [fit_sdm()].
#' @param variable Character. Name of the predictor to vary.
#' @param env SpatRaster of predictors (defaults to the training raster).
#' @param n Integer. Number of points along the variable's range. Default 50.
#'
#' @return A data.frame with columns `value` and `suitability`.
#' @export
response_curve <- function(object, variable, env = object$env, n = 50) {
  if (!variable %in% object$varnames) {
    stop(sprintf("`variable` must be one of: %s",
                 paste(object$varnames, collapse = ", ")))
  }
  v <- terra::values(env, mat = TRUE)
  v <- v[stats::complete.cases(v), , drop = FALSE]
  if (nrow(v) == 0) stop("No complete environmental cells to compute a response curve.")
  med <- apply(v, 2, stats::median)

  rng <- range(v[, variable], na.rm = TRUE)
  if (!all(is.finite(rng))) stop("Environmental variable has no finite values.")
  grid_val <- seq(rng[1], rng[2], length.out = n)

  mat <- matrix(rep(med, n), ncol = length(med), byrow = TRUE)
  colnames(mat) <- colnames(v)
  mat[, variable] <- grid_val

  data.frame(value = grid_val,
             suitability = .predict_values(object, as.data.frame(mat)))
}

#' Common presence/absence thresholds
#'
#' Computes several widely used thresholds for converting a continuous
#' suitability prediction into a binary map (following `dismo::threshold()` and
#' the methods surveyed in Liu et al. 2025, Divers. Distrib., doi:10.1111/ddi.70019).
#'
#' @param object A `"spatioSDM_fit"` object from [fit_sdm()].
#' @param occ Occurrence points.
#' @param bg Background points (or `absence` for true absences).
#' @param absence Optional true-absence points.
#' @param env SpatRaster of predictors (defaults to the training raster).
#'
#' @return A named numeric vector with thresholds: `maxTSS` (maximise
#'   sensitivity + specificity - 1), `kappa` (maximise Cohen's kappa),
#'   `equal_sens_spec` (sensitivity = specificity), `MTP` (minimum training
#'   presence; the minimum predicted value at a presence), `LPT` (lowest
#'   presence threshold, the 10th percentile of presence predictions),
#'   `sensitivity0.8` / `sensitivity0.9` / `sensitivity0.95` (thresholds giving
#'   those sensitivities) and `specificity0.8` (threshold giving 0.8
#'   specificity).
#' @export
thresholds <- function(object, occ, bg = NULL, absence = NULL, env = object$env) {
  p <- .predict_values(object, .extract_at(env, occ))
  if (!is.null(bg)) {
    b <- .predict_values(object, .extract_at(env, bg))
  } else if (!is.null(absence)) {
    b <- .predict_values(object, .extract_at(env, absence))
  } else {
    stop("Provide `bg` or `absence`.")
  }

  cand <- sort(unique(c(p, b)))

  # Scalar statistics over a threshold.
  max_tss <- -Inf; tss_t <- NA_real_
  max_kappa <- -Inf; kappa_t <- NA_real_
  eq_t <- NA_real_; eq_best <- Inf
  mtp_t <- min(p)                       # minimum training presence (MTP)
  lpt_t <- stats::quantile(p, 0.10, names = FALSE)   # lowest presence threshold
  sens08_t <- NA_real_; sens09_t <- NA_real_; sens095_t <- NA_real_
  spec08_t <- NA_real_

  n_p <- length(p); n_b <- length(b); N <- n_p + n_b

  for (t in cand) {
    tp <- sum(p >= t); fn <- n_p - tp
    fp <- sum(b >= t); tn <- n_b - fp
    sens <- tp / n_p; spec <- tn / n_b

    tss <- sens + spec - 1
    if (tss > max_tss) {
      max_tss <- tss
      tss_t <- t
    }

    # Cohen's kappa.
    p_obs <- (tp + tn) / N
    p_exp <- ((tp + fn) * (tp + fp) + (tn + fp) * (tn + fn)) / (N * N)
    kappa <- (p_obs - p_exp) / (1 - p_exp)
    if (kappa > max_kappa) {
      max_kappa <- kappa
      kappa_t <- t
    }

    if (abs(sens - spec) < eq_best) {
      eq_best <- abs(sens - spec)
      eq_t <- t
    }

    if (sens >= 0.80) sens08_t <- t
    if (sens >= 0.90) sens09_t <- t
    if (sens >= 0.95) sens095_t <- t
    # specificity increases with t (unlike sensitivity), so record the FIRST
    # threshold where spec reaches 0.80 (i.e. the smallest such t), not the
    # largest.
    if (spec >= 0.80 && is.na(spec08_t)) spec08_t <- t
  }

  c(maxTSS = tss_t, kappa = kappa_t, equal_sens_spec = eq_t,
    MTP = mtp_t, LPT = lpt_t,
    sensitivity0.8 = sens08_t, sensitivity0.9 = sens09_t,
    sensitivity0.95 = sens095_t, specificity0.8 = spec08_t)
}
