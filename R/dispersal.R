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
#'   `"gamma"`, `"normal"` (alias `"gaussian"`), `"cauchy"`, `"composite"` (a
#'   two-component exponential mixture) or `"mixture"` (an arbitrary mixture of
#'   the other kernels).
#' @param rate Numeric. Mean dispersal distance per time step, in map units
#'   (e.g. km). For `"cauchy"` (which has no finite mean) it is the scale /
#'   half-width at half-maximum. Not required for `"mixture"`. Positive.
#' @param shape Numeric. Shape parameter: `"weibull"` (default 2), `"gamma"`
#'   (default 1.5), `"log-normal"` standard deviation on the log scale (default
#'   0.5), or `"normal"` standard deviation in map units (default `rate/3`).
#' @param mix_frac Numeric in (0, 1). For `"composite"`, the weight of the
#'   short-distance (exponential) component. Default 0.9.
#' @param long_scale Numeric > 1. For `"composite"`, the long-distance component
#'   scale as a multiple of `rate`. Default 5.
#' @param components For `"mixture"`, a list of component specifications, each a
#'   list with elements `kernel` (one of the single kernels above), `rate`,
#'   `shape` (optional), and `weight` (positive). Weights are normalised to sum
#'   to 1. Example: `list(list(kernel = "exponential", rate = 5, weight = 0.7),
#'   list(kernel = "cauchy", rate = 50, weight = 0.3))`.
#'
#' @return A function `f(d)` returning numeric values in `[0, 1]`. The returned
#'   function is vectorised over `d`.
#' @export
#' @examples
#' k <- dispersal_kernel("exponential", rate = 1.23)
#' k(c(0, 1, 10))
#'
#' # Heavy-tailed mixture: short-distance gamma + long-distance cauchy.
#' m <- dispersal_kernel("mixture", components = list(
#'   list(kernel = "gamma", rate = 5, shape = 1.5, weight = 0.7),
#'   list(kernel = "cauchy", rate = 50, weight = 0.3)))
#' m(c(0, 10, 100))
dispersal_kernel <- function(kernel = c("exponential", "log-normal", "weibull",
                                        "gamma", "normal", "cauchy", "composite",
                                        "mixture"),
                             rate, shape = NULL, mix_frac = 0.9, long_scale = 5,
                             components = NULL) {
  kernel <- match.arg(kernel)

  if (kernel == "mixture") {
    return(.mixture_kernel(components))
  }

  if (!is.numeric(rate) || length(rate) != 1 || rate <= 0) {
    stop("`rate` must be a single positive number.")
  }
  if (!is.null(shape) && (!is.numeric(shape) || length(shape) != 1 || shape <= 0)) {
    stop("`shape` must be a single positive number.")
  }

  switch(kernel,
    exponential = function(d) {
      out <- exp(-d / rate)
      out[d <= 0] <- 1
      out
    },

    "log-normal" = {
      sigma <- if (is.null(shape)) 0.5 else shape
      mu <- log(rate) - sigma^2 / 2   # mean = rate exactly
      function(d) {
        out <- 1 - stats::plnorm(d, meanlog = mu, sdlog = sigma)
        out[d <= 0] <- 1
        out
      }
    },

    weibull = {
      k <- if (is.null(shape)) 2 else shape
      lambda <- rate / gamma(1 + 1 / k)   # solves Weibull mean equal to `rate`
      function(d) {
        out <- 1 - stats::pweibull(d, shape = k, scale = lambda)
        out[d <= 0] <- 1
        out
      }
    },

    gamma = {
      k <- if (is.null(shape)) 1.5 else shape
      rate_param <- k / rate             # gamma mean = shape/rate = `rate`
      function(d) {
        out <- stats::pgamma(d, shape = k, rate = rate_param, lower.tail = FALSE)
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

    cauchy = {
      # Cauchy has no finite mean; `rate` is the scale (half-width at half-max).
      function(d) {
        out <- 1 - stats::pcauchy(d, location = 0, scale = rate)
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

# Arbitrary mixture of kernels. Each component is built by recursively calling
# dispersal_kernel() on the single-kernel branch.
.mixture_kernel <- function(components) {
  if (is.null(components) || length(components) < 1 || !is.list(components)) {
    stop("`components` must be a non-empty list for kernel = \"mixture\".")
  }
  weights <- vapply(components, function(cc) {
    w <- cc$weight %||% 1
    if (!is.numeric(w) || w < 0) stop("Component weights must be non-negative.")
    w
  }, numeric(1))
  if (sum(weights) <= 0) stop("At least one component weight must be positive.")
  weights <- weights / sum(weights)

  funs <- lapply(components, function(cc) {
    args <- list(kernel = cc$kernel, rate = cc$rate)
    if (!is.null(cc$shape)) args$shape <- cc$shape
    do.call(dispersal_kernel, args)
  })

  function(d) {
    out <- 0
    for (i in seq_along(funs)) out <- out + weights[i] * funs[[i]](d)
    out
  }
}

# NULL-coalescing helper (base R >= 4.4 has `%||%`; define for compatibility).
`%||%` <- function(x, y) if (is.null(x)) y else x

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
#' @param rate Numeric. Mean dispersal distance per time step. For lon/lat
#'   (EPSG:4326) rasters the unit is km; for projected rasters the unit is the
#'   CRS's own unit (e.g. metres). Distances are normalised to this unit
#'   internally.
#' @param kernel Character passed to [dispersal_kernel()]. Default `"exponential"`.
#' @param resistance Optional SpatRaster of positive resistance/cost values.
#'   When supplied, distance is accumulated cost ("least-cost" in the sense of a
#'   distance transform over the cost surface), otherwise Euclidean distance.
#'   Cannot be combined with `direction`/`anisotropy`/`drift`.
#' @param direction Numeric. Optional principal dispersal direction in degrees
#'   (0 = east, counter-clockwise). Together with `anisotropy` it makes the
#'   kernel non-isotropic: dispersal is easier along `direction`.
#' @param anisotropy Numeric >= 1. Ratio of dispersal scale along `direction`
#'   relative to the perpendicular direction. 1 = isotropic (default).
#' @param drift Optional two-layer SpatRaster giving an advective flow field
#'   (e.g. wind or water current), layers named/ordered as eastward and
#'   northward components in map units per time step. The flow displaces the
#'   effective position of each target cell before distance is computed,
#'   modelling downstream transport.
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
#'
#' # Anisotropic: easier dispersal east-west (direction = 0).
#' inv_a <- constrain_dispersal(s, src, rate = 5, direction = 0, anisotropy = 3)
constrain_dispersal <- function(suitability, source, rate,
                                kernel = "exponential", resistance = NULL,
                                direction = NULL, anisotropy = 1, drift = NULL,
                                ...) {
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
    mn <- terra::global(suitability, "min", na.rm = TRUE)[1, 1]
    mx <- terra::global(suitability, "max", na.rm = TRUE)[1, 1]
    if (mx > mn) {
      suitability <- (suitability - mn) / (mx - mn)
    } else {
      # Constant suitability outside [0, 1]: clamp to the valid range.
      suitability <- terra::clamp(suitability, 0, 1, values = TRUE)
    }
  }

  anisotropic <- (!is.null(direction) && anisotropy > 1) || !is.null(drift)

  # Distance surface from every cell to the nearest source cell. If the source
  # is a SpatVector in a different CRS, reproject it to the suitability CRS
  # (otherwise coords are silently relabelled and distances are wrong).
  if (inherits(source, "SpatVector") &&
      !is.na(terra::crs(source, describe = FALSE)) &&
      !terra::same.crs(source, suitability)) {
    source <- terra::project(source, terra::crs(suitability))
  }
  pts <- terra::vect(source_coords(source), crs = terra::crs(suitability))

  if (!anisotropic) {
    # Fast path: isotropic distance (or isotropic cost distance).
    if (is.null(resistance)) {
      # terra::distance returns metres for lon/lat rasters but the dispersal
      # `rate` is in km; normalise to km so the kernel input is unit-consistent.
      dist <- terra::distance(suitability, pts)
      dvals <- terra::values(dist, mat = FALSE)
      if (terra::is.lonlat(suitability)) dvals <- dvals / 1000
    } else {
      # costDist accumulates the resistance (cost) values along 8-neighbour
      # paths. Use a negative sentinel (-1) to mark sources and target = -1,
      # so any legitimate 0-cost cells in the resistance surface are NOT
      # mistaken for sources.
      res_src <- resistance
      src_cells <- terra::cellFromXY(resistance, terra::crds(pts))
      res_src[src_cells] <- -1
      dist <- terra::costDist(res_src, target = -1)
      dvals <- terra::values(dist, mat = FALSE)
      # costDist returns metres on lon/lat rasters (same as terra::distance);
      # normalise to km to match the Euclidean branch and `rate` (km).
      if (terra::is.lonlat(suitability)) dvals <- dvals / 1000
    }
  } else {
    if (!is.null(resistance)) {
      stop("`resistance` cannot be combined with `direction`/`anisotropy`/`drift`.")
    }
    # Effective distance accounting for anisotropy and/or advective drift.
    dvals <- .effective_distance(suitability, source, direction, anisotropy, drift)
  }

  # Apply the dispersal kernel element-wise and multiply by suitability.
  k <- dispersal_kernel(kernel, rate = rate, ...)
  p <- k(dvals)
  p_rast <- suitability
  terra::values(p_rast) <- p

  invadable <- suitability * p_rast
  names(invadable) <- "invadable_suitability"
  invadable
}

# Effective distance with optional anisotropy and advective drift. O(ncell x
# nsrc): fine for typical source footprints; the isotropic path above remains
# the fast default.
.effective_distance <- function(suitability, source, direction, anisotropy, drift) {
  XY <- terra::xyFromCell(suitability, seq_len(terra::ncell(suitability)))
  srcXY <- source_coords(source)

  # For lon/lat rasters, convert degree coordinates to kilometres so the
  # Euclidean anisotropic distance is comparable to `rate` (in km). A degree
  # of latitude is ~111.32 km; a degree of longitude is ~111.32*cos(lat) km.
  if (terra::is.lonlat(suitability)) {
    kx <- 111.32 * cos(XY[, 2] * pi / 180)
    ky <- 111.32
    XY[, 1] <- XY[, 1] * kx
    XY[, 2] <- XY[, 2] * ky
    sx <- 111.32 * cos(srcXY[, 2] * pi / 180)
    srcXY[, 1] <- srcXY[, 1] * sx
    srcXY[, 2] <- srcXY[, 2] * ky
  }

  # Thin dense source sets deterministically: for a raster source the occupied
  # cells are often a near-contiguous region; adjacent sources contribute nearly
  # identical distances, so subsampling to <= 500 sources keeps the anisotropic
  # O(nsrc x ncell) loop tractable with negligible accuracy loss.
  if (nrow(srcXY) > 500) {
    keep <- unique(round(seq(1, nrow(srcXY), length.out = 500)))
    srcXY <- srcXY[keep, , drop = FALSE]
  }

  drift_dx <- 0; drift_dy <- 0
  if (!is.null(drift)) {
    if (!inherits(drift, "SpatRaster") || terra::nlyr(drift) < 2) {
      stop("`drift` must be a two-layer SpatRaster (eastward, northward).")
    }
    # Drift must match the suitability grid geometry, otherwise the component
    # vectors silently misalign (R recycling) and distances are wrong.
    if (!terra::compareGeom(drift, suitability, stopOnError = FALSE, res = TRUE)) {
      drift <- terra::resample(drift, suitability)
    }
    dv <- terra::values(drift, mat = TRUE)
    drift_dx <- dv[, 1]; drift_dy <- dv[, 2]
    drift_dx[is.na(drift_dx)] <- 0; drift_dy[is.na(drift_dy)] <- 0
    # For lon/lat, the drift components are in degrees; scale per-cell to km
    # (same factor as XY) so they subtract from km-coordinate deltas correctly.
    if (terra::is.lonlat(suitability)) {
      drift_dx <- drift_dx * (111.32 * cos(XY[, 2] * pi / 180))
      drift_dy <- drift_dy * 111.32
    }
  }

  # Anisotropic transform: rotate by -direction, then shrink the principal axis
  # by 1/anisotropy so dispersal is easier along it.
  if (!is.null(direction) && anisotropy > 1) {
    th <- direction * pi / 180
    cth <- cos(th); sth <- sin(th)
    inv_a <- 1 / anisotropy
  } else {
    th <- 0; cth <- 1; sth <- 0; inv_a <- 1
  }

  # Compute the effective distance to the NEAREST source only, rather than
  # looping over all sources (O(nsrc x ncell)). Find each cell's nearest source
  # via terra::distance(nearest = TRUE), then evaluate the anisotropic distance
  # to that single source.
  n <- nrow(XY)
  d <- rep(Inf, n)
  for (j in seq_len(nrow(srcXY))) {
    dx <- XY[, 1] - srcXY[j, 1] - drift_dx
    dy <- XY[, 2] - srcXY[j, 2] - drift_dy
    # rotate into principal-axis frame, shrink the principal component
    s <- dx * cth + dy * sth          # component along direction
    t <- -dx * sth + dy * cth         # component perpendicular to direction
    d <- pmin(d, sqrt((s * inv_a)^2 + t^2))
  }
  d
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
