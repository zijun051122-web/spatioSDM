# Model evaluation: AUC and TSS, dependency-free (rank-based AUC, threshold-
# based TSS). Used by tune_sdm() for cross-validated selection and available
# standalone via evaluate_sdm().

# Area under the ROC curve by the Mann-Whitney U / rank formula.
.auc <- function(pres_pred, bg_pred) {
  n1 <- length(pres_pred); n0 <- length(bg_pred)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(c(pres_pred, bg_pred))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Threshold maximising sensitivity + specificity - 1 (maxTSS).
.max_tss_threshold <- function(pres_pred, bg_pred) {
  cand <- sort(unique(c(pres_pred, bg_pred)))
  best <- -Inf; best_thr <- NA_real_
  for (t in cand) {
    sens <- mean(pres_pred >= t)
    spec <- mean(bg_pred < t)
    tss <- sens + spec - 1
    if (tss > best) {
      best <- tss
      best_thr <- t
    }
  }
  best_thr
}

#' Evaluate a fitted SDM on held-out points
#'
#' Computes the area under the ROC curve (AUC) and the true skill statistic
#' (TSS, at the maxTSS threshold) of a fitted model on a set of occurrence and
#' background/absence points.
#'
#' @param object A `"spatioSDM_fit"` object from [fit_sdm()].
#' @param occ Occurrence points to evaluate (typically held-out).
#' @param bg Background points, or `absence` for true absences.
#' @param absence Optional true-absence points.
#' @param env SpatRaster of predictors (defaults to the training raster).
#'
#' @return A named list with `auc`, `tss`, `threshold` (maxTSS cutoff),
#'   `n_pres` and `n_bg`.
#' @export
evaluate_sdm <- function(object, occ, bg = NULL, absence = NULL, env = object$env) {
  occ_pred <- .predict_points(object, occ, env)
  if (!is.null(bg)) {
    bg_pred <- .predict_points(object, bg, env)
  } else if (!is.null(absence)) {
    bg_pred <- .predict_points(object, absence, env)
  } else {
    stop("Provide `bg` or `absence` to evaluate against.")
  }

  auc_val <- .auc(occ_pred, bg_pred)
  thr <- .max_tss_threshold(occ_pred, bg_pred)
  sens <- mean(occ_pred >= thr)
  spec <- mean(bg_pred < thr)

  list(auc = auc_val, tss = sens + spec - 1, threshold = thr,
       n_pres = length(occ_pred), n_bg = length(bg_pred))
}
