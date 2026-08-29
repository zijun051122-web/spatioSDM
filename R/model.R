# Unified species-distribution modelling backend.
#
# `fit_sdm()` fits presence/background (or presence/absence) SDMs with one of
# several algorithms behind a single interface, returning a `spatioSDM_fit`
# object that can be `predict()`ed onto a SpatRaster or a data.frame of
# environmental values. This is the modelling layer that megaSDM delegates to
# the external MaxEnt Java program; here it is done natively in R, with several
# interchangeable algorithms.

#' Fit a species distribution model
#'
#' Fits a presence/background (or presence/absence) SDM using one of several
#' algorithms: MaxEnt-like elastic-net (`"maxnet"`), logistic regression
#' (`"glm"`), generalised additive model (`"gam"`), gradient boosting (`"gbm"`)
#' or random forest (`"randomForest"`).
#'
#' @param occ Occurrence points: a SpatVector or 2-column matrix/data.frame of
#'   (x, y) coordinates.
#' @param env SpatRaster of environmental predictors. Layer names become the
#'   model's variable names and must be present (in any order) when predicting.
#' @param bg Background (pseudo-absence) points, same accepted formats as `occ`.
#'   For presence-only modelling; background records are treated as the
#'   contrast to presence. Provide `bg` *or* `absence`, not both.
#' @param absence Optional true-absence points (presence/absence modelling).
#' @param method Character. One of `"maxnet"`, `"glm"`, `"gam"`, `"gbm"`,
#'   `"randomForest"`.
#' @param classes Character. Feature classes for `"maxnet"` (passed to
#'   `maxnet.formula`), e.g. `"l"`, `"lq"`, `"lqp"`, `"lqph"`, `"lqpht"`.
#' @param regmult Numeric. Regularisation multiplier for `"maxnet"`.
#' @param gam_k Numeric. Basis dimension `k` for the smooth terms of `"gam"`
#'   (`-1` leaves the default).
#' @param interaction.depth,n.trees,shrinkage Numeric. `"gbm"` hyper-parameters.
#' @param mtry Integer or `NULL`. `"randomForest"` `mtry` (NULL = default).
#' @param weight Optional numeric vector of observation weights, one per
#'   occurrence and (if supplied) background/absence row, in that order. This
#'   enables integrating different data types (e.g. abundance or sampling
#'   effort as weights; see `intSDM`, McQuillan et al. 2025). Supported by
#'   `"glm"`, `"gam"` and `"gbm"`; other methods error if weights are given.
#' @param ... Further arguments passed to the underlying model function.
#'
#' @return An object of class `"spatioSDM_fit"` with `model`, `method`,
#'   `varnames` and `env` components, and a `predict()` method.
#' @export
#' @examples
#' env <- terra::rast(list(x1 = terra::rast(nrows = 8, ncols = 8, vals = rnorm(64)),
#'                         x2 = terra::rast(nrows = 8, ncols = 8, vals = rnorm(64))))
#' occ <- terra::vect(cbind(x = c(1, 2, 3), y = c(1, 2, 1)))
#' bg <- terra::spatSample(terra::ext(env), 50, lonlat = FALSE)
#' m <- fit_sdm(occ, env, bg = bg, method = "glm")
fit_sdm <- function(occ, env, bg = NULL, absence = NULL,
                    method = c("maxnet", "glm", "gam", "gbm", "randomForest"),
                    classes = "lqph", regmult = 1, gam_k = -1,
                    interaction.depth = 1, n.trees = 500, shrinkage = 0.01,
                    mtry = NULL, weight = NULL, ...) {
  method <- match.arg(method)
  if (!inherits(env, "SpatRaster")) stop("`env` must be a SpatRaster.")

  if (!is.null(weight) && method %in% c("maxnet", "randomForest")) {
    stop(sprintf("`weight` is not supported by method = \"%s\".", method))
  }

  prep <- .prepare_data(occ, env, bg, absence, weight)
  dat <- prep$dat
  pres <- prep$pres
  wt <- prep$weight
  fdat <- data.frame(dat, pres = pres)
  varnames <- names(dat)

  actual_method <- method   # may change if maxnet falls back to glm
  model <- switch(method,
    maxnet = {
      if (!requireNamespace("maxnet", quietly = TRUE)) {
        stop("Package 'maxnet' is required for method = \"maxnet\".")
      }
      f <- maxnet::maxnet.formula(pres, dat, classes = classes)
      # glmnet's regularisation path can fail to converge for near-separable
      # (e.g. generalist-species) data. Fall back to logistic GLM instead of
      # crashing, so the workflow degrades gracefully.
      tryCatch(
        maxnet::maxnet(pres, dat, f = f, regmult = regmult, ...),
        error = function(e) {
          warning("maxnet failed (", conditionMessage(e),
                  "); falling back to logistic GLM.")
          actual_method <<- "glm"   # super-assign so the enclosing local updates
          stats::glm(pres ~ ., data = fdat, family = stats::binomial(),
                     weights = wt)
        }
      )
    },
    glm = stats::glm(pres ~ ., data = fdat, family = stats::binomial(),
                     weights = wt, ...),
    gam = {
      if (!requireNamespace("mgcv", quietly = TRUE)) {
        stop("Package 'mgcv' is required for method = \"gam\".")
      }
      rhs <- paste0("s(", varnames, ", k = ", gam_k, ")", collapse = " + ")
      f <- stats::as.formula(paste("pres ~", rhs))
      mgcv::gam(f, data = fdat, family = stats::binomial(), weights = wt, ...)
    },
    gbm = {
      if (!requireNamespace("gbm", quietly = TRUE)) {
        stop("Package 'gbm' is required for method = \"gbm\".")
      }
      gbm::gbm(pres ~ ., data = fdat, distribution = "bernoulli",
               weights = wt, interaction.depth = interaction.depth,
               n.trees = n.trees, shrinkage = shrinkage, verbose = FALSE, ...)
    },
    randomForest = {
      if (!requireNamespace("randomForest", quietly = TRUE)) {
        stop("Package 'randomForest' is required for method = \"randomForest\".")
      }
      if (is.null(mtry)) {
        randomForest::randomForest(as.factor(pres) ~ ., data = fdat, ...)
      } else {
        randomForest::randomForest(as.factor(pres) ~ ., data = fdat,
                                   mtry = mtry, ...)
      }
    }
  )

  structure(list(model = model, method = actual_method, varnames = varnames,
                 env = env),
            class = "spatioSDM_fit")
}

#' Predict from a fitted SDM
#'
#' @param object A `"spatioSDM_fit"` object from [fit_sdm()].
#' @param newdata A SpatRaster of the environmental predictors, or a data.frame
#'   / matrix of predictor values. When a raster, returns a suitability raster
#'   in `[0, 1]`; when a data.frame, a numeric vector.
#' @param ... Ignored.
#' @return A SpatRaster (single layer, named "suitability") or a numeric vector.
#' @export
predict.spatioSDM_fit <- function(object, newdata, ...) {
  pred <- if (inherits(newdata, "SpatRaster")) {
    .predict_raster(object, newdata)
  } else {
    .predict_values(object, newdata)
  }
  # Apply probability calibration if the model was calibrated with calibrate().
  if (!is.null(object$cal_fn)) {
    if (inherits(pred, "SpatRaster")) {
      terra::values(pred) <- object$cal_fn(terra::values(pred, na.rm = FALSE))
    } else {
      pred <- object$cal_fn(pred)
    }
  }
  pred
}

# --- internal helpers ---------------------------------------------------------

# Extract (x, y) coordinates from any accepted point input.
.coords <- function(x) {
  if (inherits(x, "SpatVector")) return(terra::crds(x))
  m <- as.matrix(x)
  if (ncol(m) < 2) stop("Point input needs at least two columns (x, y).")
  m[, 1:2, drop = FALSE]
}

# Extract environmental values at a set of points, as a data.frame of complete
# cases. Coerces any point input to a SpatVector (terra::extract rejects the
# `ID` argument for raw matrices).
.extract_at <- function(env, pts) {
  pts <- if (inherits(pts, "SpatVector")) pts else terra::vect(.coords(pts),
                                                               crs = terra::crs(env))
  ex <- terra::extract(env, pts, ID = FALSE)
  ex <- ex[stats::complete.cases(ex), , drop = FALSE]
  as.data.frame(ex)
}

# Build the model matrix and presence vector.
.prepare_data <- function(occ, env, bg, absence, weight = NULL) {
  occ_env <- .extract_at(env, occ)

  if (!is.null(bg)) {
    bg_env <- .extract_at(env, bg)
    dat <- rbind(occ_env, bg_env)
    pres <- c(rep(1L, nrow(occ_env)), rep(0L, nrow(bg_env)))
  } else if (!is.null(absence)) {
    abs_env <- .extract_at(env, absence)
    dat <- rbind(occ_env, abs_env)
    pres <- c(rep(1L, nrow(occ_env)), rep(0L, nrow(abs_env)))
  } else {
    stop("Provide `bg` (background) or `absence` (true absences).")
  }

  if (nrow(occ_env) == 0) stop("No occurrences with complete environmental data.")
  if (!is.null(bg) && nrow(bg_env) == 0) {
    stop("No background points with complete environmental data remain.")
  }
  if (!is.null(absence) && nrow(abs_env) == 0) {
    stop("No absence points with complete environmental data remain.")
  }

  # Observation weights: one per row of `dat` (occ first, then bg/absence).
  wt <- NULL
  if (!is.null(weight)) {
    if (length(weight) != nrow(dat)) {
      stop(sprintf("`weight` has length %d but %d rows of data were prepared.",
                   length(weight), nrow(dat)))
    }
    if (any(!is.finite(weight)) || any(weight < 0)) {
      stop("`weight` must be finite and non-negative.")
    }
    wt <- weight
  }

  list(dat = as.data.frame(dat), pres = pres, weight = wt)
}

# Predict numeric suitability from a data.frame/matrix of predictor values.
.predict_values <- function(object, newdata) {
  if (is.matrix(newdata)) {
    newdata <- as.data.frame(newdata)
    if (is.null(colnames(newdata)) || all(colnames(newdata) == "")) {
      colnames(newdata) <- object$varnames
    }
  } else if (!is.data.frame(newdata)) {
    newdata <- as.data.frame(newdata)
  }
  newdata <- newdata[, object$varnames, drop = FALSE]

  m <- object$model
  switch(object$method,
    maxnet = as.numeric(stats::predict(m, newdata, type = "cloglog")),
    glm    = as.numeric(stats::predict(m, newdata, type = "response")),
    gam    = as.numeric(stats::predict(m, newdata, type = "response")),
    gbm    = as.numeric(stats::predict(m, newdata, n.trees = m$n.trees,
                                       type = "response")),
    randomForest = {
      pr <- stats::predict(m, newdata, type = "prob")
      as.numeric(pr[, "1"])
    }
  )
}

# Predict onto a full raster (extract values, predict, write back).
.predict_raster <- function(object, r) {
  v <- terra::values(r, mat = TRUE)
  if (!is.matrix(v)) v <- matrix(v, ncol = 1)
  ok <- stats::complete.cases(v)
  pred <- rep(NA_real_, nrow(v))
  pred[ok] <- .predict_values(object, v[ok, , drop = FALSE])
  out <- r[[1]]
  terra::values(out) <- pred
  names(out) <- "suitability"
  out
}

# Predicted suitability at a set of point locations (used by evaluation).
.predict_points <- function(object, pts, env) {
  ex <- .extract_at(env, pts)
  .predict_values(object, ex)
}
