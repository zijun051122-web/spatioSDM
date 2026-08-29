# spatioSDM: pluggable dispersal kernels and dispersal-constrained projection
#
# The core upgrade over megaSDM. megaSDM models the probability of dispersal
# over distance with a single exponential distribution (dispersalRate.R).
# Here we provide a family of user-selectable kernels, including the heavy-tailed
# kernels (log-normal, Weibull) that are needed to represent rare long-distance
# dispersal events, plus a composite kernel that mixes a short- and a long-distance
# component. `constrain_dispersal()` then applies a kernel to a continuous
# suitability raster to produce "invadable suitability" (Shipley et al. 2022).

#' Build a dispersal kernel
#'
#' Returns a function of distance that gives the probability of dispersing *at
#' least* that far per unit time (the tail / survival function of the dispersal
#' distribution), normalised so that the kernel evaluates to 1 at distance 0.
#'
#' @param kernel Character. One of `"exponential"`, `"log-normal"`, `"weibull"`,
#'   `"normal"`, `"gaussian"` (alias of `"normal"`) or `"composite"`.
#' @param rate Numeric. Mean dispersal distance per time step, in map units
#'   (e.g. km). For the exponential kernel, `1/rate` is the rate parameter; for
#'   the others it parametrises the scale. Positive.
#' @param shape Numeric. Shape parameter for `"weibull"` (default 2) or the
#'   standard deviation (on the log scale) for `"log-normal"` (default 0.5).
#'   For `"normal"`, the standard deviation in map units (default `rate/3`).
#' @param mix_frac Numeric in (0, 1). For `"composite"`, the weight of the
#'   short-distance (exponential) component. The long-distance component has
#'   scale `long_scale * rate`. Default 0.9.
#' @param long_scale Numeric > 1. For `"composite"`, the long-distance component
#'   scale as a multiple of `rate`. Default 5.
#'
#' @return A function `f(d)` returning numeric values in `[0, 1]`. The returned
#'   function is vectorised over `d`.
#' @export
#' @examples
#' k <- dispersal_kernel("exponential", rate = 1.23)
#' k(c(0, 1, 10))
dispersal_kernel <- function(kernel = c("exponential", "log-normal", "weibull",
                                        "normal", "composite"),
                             rate, shape = NULL, mix_frac = 0.9, long_scale = 5) {
  kernel <- match.arg(kernel)
  if (!is.numeric(rate) || length(rate) != 1 || rate <= 0) {
    stop("`rate` must be a single positive number (mean dispersal distance).")
  }

  switch(kernel,
    exponential = function(d) exp(-d / rate),

    "log-normal" = {
      sigma <- if (is.null(shape)) 0.5 else shape
      # Mean of a log-normal is exp(mu + sigma^2/2); solve for mu so the mean
      # equals `rate` exactly.
      mu <- log(rate) - sigma^2 / 2
      function(d) {
        # P(D >= d) = 1 - P(D < d); D = 0 contributes nothing to the tail.
        out <- 1 - stats::plnorm(d, meanlog = mu, sdlog = sigma)
        out[d <= 0] <- 1
        out
      }
    },

    weibull = {
      k <- if (is.null(shape)) 2 else shape
      # Weibull mean = lambda * Gamma(1 + 1/k); solve lambda from `rate`.
      lambda <- rate / gamma(1 + 1 / k)
      function(d) {
        out <- 1 - stats::pweibull(d, shape = k, scale = lambda)
        out[d <= 0] <- 1
        out
      }
    },

    normal = {
      sd <- if (is.null(shape)) rate / 3 else shape
      function(d) {
        out <- 1 - stats::pnorm(d, mean = rate, sd = sd)
        out[d <= 0] <- 1
        out
      }
    },

    composite = {
      if (!is.numeric(mix_frac) || mix_frac <= 0 || mix_frac >= 1) {
        stop("`mix_frac` must be in (0, 1).")
      }
      function(d) {
        short <- exp(-d / rate)
        long <- exp(-d / (long_scale * rate))
        mix_frac * short + (1 - mix_frac) * long
      }
    }
  )
}

#' Probability of dispersing at least a given distance
#'
#' Thin convenience wrapper around `dispersal_kernel()`: evaluates a kernel at
#' one or more distances. Provided mainly for readability in downstream code.
#'
#' @param d Numeric vector of distances (same units as `rate`).
#' @param ... Arguments passed to [dispersal_kernel()].
#' @return Numeric vector of probabilities in `[0, 1]`.
#' @export
#' @examples
#' p_dispersal(c(0, 1, 5, 50), "exponential", rate = 10)
p_dispersal <- function(d, ...) {
  f <- dispersal_kernel(...)
  f(d)
}

#' Constrain a suitability raster by dispersal (invadable suitability)
#'
#' Multiplies a continuous habitat-suitability raster by the probability of
#' dispersing from an occupied source area, giving the "invadable suitability"
#' of Shipley et al. (2022). This is the continuous, kernel-based generalisation
#' of megaSDM's `dispersalRate()`: instead of a fixed exponential, any kernel
#' from [dispersal_kernel()] may be used, and a landscape resistance layer can
#' be passed so that effective distance follows cost distance rather than
#' straight-line (Euclidean) distance.
#'
#' @param suitability A SpatRaster of continuous habitat suitability in `[0, 1]`.
#' @param source A SpatRaster, SpatVector or a 2-column matrix/data.frame of
#'   coordinates from which dispersal starts. If a raster, cells with values > 0
#'   are treated as occupied sources.
#' @param rate Numeric. Mean dispersal distance per time step (map units).
#' @param kernel Character passed to [dispersal_kernel()]. Default `"exponential"`.
#' @param resistance Optional SpatRaster of positive resistance/cost values.
#'   When supplied, distance is accumulated cost ("least-cost" in the sense of a
#'   distance transform over the cost surface), otherwise Euclidean distance.
#' @param ... Further arguments to [dispersal_kernel()] (e.g. `shape`).
#'
#' @return A SpatRaster of invadable suitability in `[0, 1]` (product of
#'   suitability and dispersal probability).
#' @export
#' @examples
#' s <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20, ymin = 0, ymax = 20)
#' terra::values(s) <- 0.5
#' src <- terra::rast(s); terra::values(src) <- 0
#' src[1, 1] <- 1
#' inv <- constrain_dispersal(s, src, rate = 5, kernel = "exponential")
#' terra::global(inv, "max", na.rm = TRUE)
constrain_dispersal <- function(suitability, source, rate,
                                kernel = "exponential", resistance = NULL, ...) {
  if (!inherits(suitability, "SpatRaster")) {
    stop("`suitability` must be a SpatRaster.")
  }
  if (missing(rate) || !is.numeric(rate) || rate <= 0) {
    stop("`rate` must be a positive number.")
  }

  # Normalise suitability to [0, 1] defensively (like megaSDM's assumption).
  v <- terra::values(suitability, mat = FALSE)
  if (!is.null(v) && any(!is.na(v)) && (min(v, na.rm = TRUE) < 0 || max(v, na.rm = TRUE) > 1)) {
    warning("Suitability values outside [0, 1] were rescaled.")
    suitability <- (suitability - terra::global(suitability, "min", na.rm = TRUE)[1, 1]) /
      diff(terra::global(suitability, "range", na.rm = TRUE)[1, ])
  }

  # Distance (or cost) surface from every cell to the nearest source cell.
  pts <- terra::vect(source_coords(source), crs = terra::crs(suitability))
  if (is.null(resistance)) {
    dist <- terra::distance(suitability, pts)
  } else {
    dist <- terra::gridDist(resistance, target = pts)
  }

  # Apply the dispersal kernel element-wise and multiply by suitability.
  k <- dispersal_kernel(kernel, rate = rate, ...)
  dvals <- terra::values(dist, mat = FALSE)
  p <- k(dvals)
  p_rast <- dist
  terra::values(p_rast) <- p

  invadable <- suitability * p_rast
  names(invadable) <- "invadable_suitability"
  invadable
}

# Internal: extract source coordinates (2-column matrix) from any accepted input.
source_coords <- function(source) {
  if (inherits(source, "SpatRaster")) {
    # Cells with a value > 0 are occupied sources; all else is background.
    v <- terra::values(source, mat = FALSE)
    idx <- which(!is.na(v) & v > 0)
    if (length(idx) == 0) stop("`source` raster contains no occupied (>0) cells.")
    return(terra::xyFromCell(source, idx))
  }
  if (inherits(source, "SpatVector")) {
    return(terra::crds(source))
  }
  if (is.matrix(source) || is.data.frame(source)) {
    m <- as.matrix(source)
    if (ncol(m) < 2) stop("`source` matrix needs at least two columns (x, y).")
    return(m[, 1:2, drop = FALSE])
  }
  stop("`source` must be a SpatRaster, SpatVector, or 2-column matrix/data.frame.")
}
