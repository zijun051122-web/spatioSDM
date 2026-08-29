# Hyper-parameter tuning by spatial block cross-validation.
#
# megaSDM lets the user set MaxEnt parameters by hand but provides no automated
# tuning; kuenm provides tuning but is tightly coupled to the MaxEnt Java
# program. Here we do a generic grid search whose evaluation metric (AUC) is
# computed on spatially blocked folds, so the selection is honest under spatial
# autocorrelation.

#' Tune an SDM by spatial block cross-validation
#'
#' Grid-searches the hyper-parameters of a modelling method, evaluating each
#' combination by the mean cross-validated AUC computed on spatially contiguous
#' folds (via [spatial_block_cv()]), then refits the best model on all data.
#'
#' @param occ Occurrence points (SpatVector or 2-column matrix/data.frame).
#' @param env SpatRaster of predictors.
#' @param bg Background points (or `absence` for true absences).
#' @param absence Optional true-absence points.
#' @param method Modelling method passed to [fit_sdm()].
#' @param k Integer >= 2. Number of spatial folds.
#' @param seed Integer seed for fold assignment.
#' @param param_grid Optional data.frame of hyper-parameter combinations (one
#'   row per combination, columns named after [fit_sdm()] arguments). If
#'   `NULL`, a method-specific default grid is used.
#' @param parallel Logical. If `TRUE`, the (parameter x fold) evaluations are
#'   run in parallel via `future.apply::future_lapply()`, using the plan
#'   configured by the caller (e.g. `future::plan(future::multisession)`).
#' @param workers Optional integer. When `parallel = TRUE` and `workers` is
#'   given, a `multisession` plan with that many workers is set up for this call
#'   and reset to `sequential` afterwards.
#' @param ... Additional arguments passed through to [fit_sdm()].
#'
#' @return A list with `best_params` (data.frame), `best_model`
#'   (`"spatioSDM_fit"`, refit on all data) and `results` (data.frame of the
#'   grid plus `auc_mean` and `auc_sd`).
#' @export
tune_sdm <- function(occ, env, bg = NULL, absence = NULL,
                     method = c("maxnet", "glm", "gam", "gbm", "randomForest"),
                     k = 5, seed = 1, param_grid = NULL,
                     parallel = FALSE, workers = NULL, ...) {
  method <- match.arg(method)
  if (is.null(param_grid)) param_grid <- .default_grid(method)

  # No tunable hyper-parameters: fit once and return.
  if (is.null(param_grid) || nrow(param_grid) == 0) {
    m <- fit_sdm(occ, env, bg = bg, absence = absence, method = method, ...)
    return(list(best_params = data.frame(), best_model = m,
                results = data.frame(auc_mean = NA_real_, auc_sd = NA_real_)))
  }

  occ_v <- if (inherits(occ, "SpatVector")) occ else terra::vect(as.matrix(occ))
  folds <- spatial_block_cv(occ_v, k = k, seed = seed)
  npar <- nrow(param_grid)

  # Wrap terra objects for process-safe transfer when parallel.
  if (parallel) {
    env_w <- terra::wrap(env)
    occ_w <- terra::wrap(occ_v)
    bg_w <- if (is.null(bg)) NULL else terra::wrap(bg)
    absence_w <- if (is.null(absence)) NULL else terra::wrap(absence)
  }

  # One cross-validated AUC per (parameter, fold) pair. Returns the AUC only
  # (a scalar), so no terra object crosses back out of the worker.
  eval_pair <- function(i, fold) {
    if (parallel) {
      env <- terra::unwrap(env_w)
      occ_v <- terra::unwrap(occ_w)
      bg <- if (is.null(bg_w)) NULL else terra::unwrap(bg_w)
      absence <- if (is.null(absence_w)) NULL else terra::unwrap(absence_w)
    }
    params <- as.list(param_grid[i, , drop = FALSE])
    tr_occ <- occ_v[folds != fold, ]
    te_occ <- occ_v[folds == fold, ]
    m <- do.call(fit_sdm, c(list(occ = tr_occ, env = env, bg = bg,
                                 absence = absence, method = method), params))
    evaluate_sdm(m, te_occ, bg = bg, absence = absence)$auc
  }

  pairs <- expand.grid(i = seq_len(npar), fold = seq_len(k))

  aucs <- .lapply_indexed(seq_len(nrow(pairs)),
                          function(idx) eval_pair(pairs$i[idx], pairs$fold[idx]),
                          parallel = parallel, workers = workers)

  # Column-major: column j holds fold j's AUC for every parameter row.
  auc_mat <- matrix(unlist(aucs), nrow = npar, ncol = k)
  results <- param_grid
  results$auc_mean <- rowMeans(auc_mat, na.rm = TRUE)
  results$auc_sd <- apply(auc_mat, 1, stats::sd, na.rm = TRUE)

  if (all(is.na(results$auc_mean))) {
    stop("All cross-validation folds produced NA AUC; check that ",
         "occurrence/background points fall on valid environmental cells.")
  }
  best_idx <- which.max(results$auc_mean)
  best_params <- param_grid[best_idx, , drop = FALSE]
  best_model <- do.call(fit_sdm, c(list(occ = occ, env = env, bg = bg,
                                        absence = absence, method = method),
                                   as.list(best_params)))

  list(best_params = best_params, best_model = best_model, results = results)
}

# Internal: lapply over an index sequence, optionally in parallel via future.
# Defined once and shared by tune_sdm() and fit_ensemble(). When parallel, the
# RNG is seeded with L'Ecuyer-CMRG (future.seed = TRUE) so results are
# reproducible across workers.
.lapply_indexed <- function(x, FUN, parallel = FALSE, workers = NULL) {
  if (!parallel) return(lapply(x, FUN))

  if (!requireNamespace("future.apply", quietly = TRUE)) {
    stop("Package 'future.apply' is required when `parallel = TRUE`.")
  }
  if (!requireNamespace("future", quietly = TRUE)) {
    stop("Package 'future' is required when `parallel = TRUE`.")
  }

  if (!is.null(workers)) {
    future::plan(future::multisession, workers = workers)
    on.exit(future::plan(future::sequential), add = TRUE)
  }

  future.apply::future_lapply(x, FUN, future.seed = TRUE)
}

# Method-specific default hyper-parameter grids.
.default_grid <- function(method) {
  switch(method,
    maxnet = expand.grid(regmult = c(0.5, 1, 2, 4),
                         classes = c("l", "lq", "lqp", "lqph"),
                         stringsAsFactors = FALSE),
    glm = NULL,
    gam = expand.grid(gam_k = c(4, 8, 16)),
    gbm = expand.grid(interaction.depth = c(1, 3),
                      n.trees = c(100, 500),
                      shrinkage = c(0.01, 0.001)),
    randomForest = expand.grid(mtry = c(2, 4, 8)),
    NULL
  )
}
