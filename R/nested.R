# Spatially nested species distribution models (NSDM).
#
# Inspired by the `sabinaNSDM` R package (Jiménez-Valverde et al., Methods Ecol.
# Evol. 2024, doi:10.1111/2041-210x.14417). A coarse-scale model captures the
# broad niche from a large extent; its prediction is then supplied as an
# additional covariate to a fine-scale model that resolves local detail. This is
# a pragmatic, non-Bayesian approximation of the hierarchical NSDM idea.

#' Fit a spatially nested species distribution model
#'
#' Fits a two-stage model in the spirit of `sabinaNSDM`: (1) a coarse-scale
#' model on aggregated environmental layers, and (2) a fine-scale model whose
#' predictors include the coarse model's prediction (resampled to fine
#' resolution) alongside the original fine-scale layers.
#'
#' @param occ Occurrence points (SpatVector or 2-column matrix/data.frame).
#' @param env_fine SpatRaster of fine-resolution predictors.
#' @param bg Background points (or `absence` for true absences).
#' @param absence Optional true-absence points.
#' @param method Modelling method passed to both stages (see [fit_sdm()]).
#' @param coarse_fact Integer >= 2. Aggregation factor for the coarse stage.
#' @param ... Further arguments passed to [fit_sdm()] for both stages.
#'
#' @return A `"spatioSDM_fit"` object (the fine-stage model). Its `env` field
#'   includes an extra `.coarse_pred` layer, so it can be `predict()`ed
#'   directly.
#' @export
#' @examples
#' \dontrun{
#' m <- fit_nested_sdm(occ, env_fine, bg = bg, method = "glm", coarse_fact = 4)
#' suit <- predict(m, env_fine)
#' }
fit_nested_sdm <- function(occ, env_fine, bg = NULL, absence = NULL,
                           method = c("glm", "maxnet", "gbm", "gam", "randomForest"),
                           coarse_fact = 4, ...) {
  method <- match.arg(method)
  if (!inherits(env_fine, "SpatRaster")) stop("`env_fine` must be a SpatRaster.")
  if (!is.numeric(coarse_fact) || coarse_fact < 2) {
    stop("`coarse_fact` must be an integer >= 2.")
  }

  # Stage 1: coarse model on aggregated layers.
  env_coarse <- terra::aggregate(env_fine, fact = coarse_fact, fun = "mean")
  coarse <- fit_sdm(occ, env_coarse, bg = bg, absence = absence, method = method, ...)
  coarse_pred <- predict(coarse, env_coarse)

  # Resample the coarse prediction to fine resolution and add it as a covariate.
  coarse_pred_fine <- terra::resample(coarse_pred, env_fine)
  names(coarse_pred_fine) <- ".coarse_pred"
  env_aug <- c(env_fine, coarse_pred_fine)

  # Stage 2: fine model on original layers + coarse prediction.
  fine <- fit_sdm(occ, env_aug, bg = bg, absence = absence, method = method, ...)
  # Store the augmented environment so `predict(m)` works without re-supplying
  # the coarse prediction; it already contains `.coarse_pred`.
  fine$env <- env_aug
  fine
}
