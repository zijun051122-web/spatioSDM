# Abundance-based species distribution modelling (ADM).
#
# Inspired by the `adm` R package (Gagné & Guisan, Methods Ecol. Evol. 2025,
# doi:10.1111/2041-210x.70074). Whereas `fit_sdm()` models presence/absence (or
# presence/background), `fit_adm()` models *abundance* (counts) directly. The
# modelling backends here are limited to count distributions (Poisson,
# negative-binomial, and a Poisson GAM) to keep the dependency footprint small.

#' Fit an abundance-based species distribution model
#'
#' Models species abundance (counts) against environmental predictors using a
#' count regression. This is the analogue of `fit_sdm()` for abundance data,
#' following the approach of the `adm` package (Gagné & Guisan 2025).
#'
#' @param occ A SpatVector with an attribute column holding abundance counts, or
#'   a 3-column matrix/data.frame `(x, y, abundance)`.
#' @param field Character. Name of the SpatVector attribute column containing
#'   abundance. Ignored when `occ` is a matrix/data.frame (third column is
#'   used).
#' @param env SpatRaster of environmental predictors.
#' @param method Character. `"poisson"`, `"negbin"` (negative-binomial via
#'   `MASS::glm.nb()`) or `"gam_poisson"` (Poisson GAM via `mgcv::gam()`).
#' @param gam_k Numeric. Basis dimension for smooth terms (only `"gam_poisson"`).
#' @param ... Further arguments passed to the underlying model function.
#'
#' @return An object of class `"spatioSDM_adm_fit"` with a `predict()` method.
#' @export
#' @examples
#' env <- terra::rast(list(x1 = terra::rast(nrows = 8, ncols = 8, vals = rnorm(64))))
#' occ <- terra::vect(cbind(x = c(1, 2, 3), y = c(1, 2, 1)))
#' occ$abund <- c(2, 5, 1)
#' m <- fit_adm(occ, env, field = "abund", method = "poisson")
fit_adm <- function(occ, env, field = "abund", method = c("poisson", "negbin",
                                                          "gam_poisson"),
                    gam_k = 4, ...) {
  method <- match.arg(method)
  if (!inherits(env, "SpatRaster")) stop("`env` must be a SpatRaster.")

  prep <- .prepare_adm_data(occ, env, field)
  dat <- prep$dat
  y <- prep$abund
  fdat <- data.frame(dat, abund = y)
  varnames <- names(dat)

  model <- switch(method,
    poisson = stats::glm(abund ~ ., data = fdat, family = stats::poisson(), ...),
    negbin = {
      if (!requireNamespace("MASS", quietly = TRUE)) {
        stop("Package 'MASS' is required for method = \"negbin\".")
      }
      MASS::glm.nb(abund ~ ., data = fdat, ...)
    },
    gam_poisson = {
      if (!requireNamespace("mgcv", quietly = TRUE)) {
        stop("Package 'mgcv' is required for method = \"gam_poisson\".")
      }
      rhs <- paste0("s(", varnames, ", k = ", gam_k, ")", collapse = " + ")
      f <- stats::as.formula(paste("abund ~", rhs))
      mgcv::gam(f, data = fdat, family = stats::poisson(), ...)
    }
  )

  structure(list(model = model, method = method, varnames = varnames, env = env),
            class = "spatioSDM_adm_fit")
}

#' Predict from a fitted abundance model
#'
#' @param object A `"spatioSDM_adm_fit"` object from [fit_adm()].
#' @param newdata A SpatRaster of predictors (returns a SpatRaster of predicted
#'   abundance) or a data.frame/matrix of predictor values (numeric vector).
#' @param ... Ignored.
#' @return A SpatRaster (named "abundance") or a numeric vector of non-negative
#'   predicted abundances (on the response scale, i.e. counts).
#' @export
predict.spatioSDM_adm_fit <- function(object, newdata, ...) {
  if (inherits(newdata, "SpatRaster")) {
    return(.predict_adm_raster(object, newdata))
  }
  .predict_adm_values(object, newdata)
}

# --- internal helpers ---------------------------------------------------------

# Extract (x, y, abundance) from SpatVector or 3-col matrix/data.frame.
.prepare_adm_data <- function(occ, env, field) {
  if (inherits(occ, "SpatVector")) {
    if (!field %in% names(occ)) {
      stop(sprintf("`field` \"%s\" not found in occurrence SpatVector.", field))
    }
    crd <- terra::crds(occ)
    abund <- as.numeric(terra::values(occ)[, field])
    xy <- crd
  } else {
    m <- as.matrix(occ)
    if (ncol(m) < 3) stop("Matrix/data.frame input needs (x, y, abundance) columns.")
    xy <- m[, 1:2, drop = FALSE]
    abund <- as.numeric(m[, 3])
  }

  if (any(!is.finite(abund)) || any(abund < 0)) {
    stop("Abundance must be finite and non-negative.")
  }

  env_ex <- .extract_at(env, xy)
  keep <- seq_len(nrow(env_ex))
  # .extract_at drops NA-env rows; subset abundance to match.
  pts <- terra::vect(xy, crs = terra::crs(env))
  ex <- terra::extract(env, pts, ID = FALSE)
  ok <- stats::complete.cases(ex)
  abund <- abund[ok]
  if (length(abund) == 0) stop("No occurrences with complete environmental data.")

  list(dat = env_ex, abund = abund)
}

.predict_adm_values <- function(object, newdata) {
  if (is.matrix(newdata)) {
    newdata <- as.data.frame(newdata)
    if (is.null(colnames(newdata)) || all(colnames(newdata) == "")) {
      colnames(newdata) <- object$varnames
    }
  } else if (!is.data.frame(newdata)) {
    newdata <- as.data.frame(newdata)
  }
  newdata <- newdata[, object$varnames, drop = FALSE]

  as.numeric(stats::predict(object$model, newdata, type = "response"))
}

.predict_adm_raster <- function(object, r) {
  v <- terra::values(r, mat = TRUE)
  if (!is.matrix(v)) v <- matrix(v, ncol = 1)
  ok <- stats::complete.cases(v)
  pred <- rep(NA_real_, nrow(v))
  pred[ok] <- .predict_adm_values(object, v[ok, , drop = FALSE])
  out <- r[[1]]
  terra::values(out) <- pred
  names(out) <- "abundance"
  out
}
