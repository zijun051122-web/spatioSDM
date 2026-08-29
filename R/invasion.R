# Species-invasion modelling utilities.
#
# Invasive species differ from equilibrium SDMs in three ways: they are in
# non-equilibrium spread, they depend on introduction pressure (ports, roads,
# urban areas), and their native->invaded range transferability must be
# assessed (niche shift). This module adds the tools that follow from those
# differences, built on terra + base stats only (no new dependencies):
#
#   introduction_pressure()     — distance-decay surface from introduction sources
#   invasion_risk()             — suitability x pressure x dispersal reachability
#   spread_rate()           — Skellam radial velocity + centroid velocity
#   niche_shift()           — Schoener's D and centroid shift (transferability)
#   spread_paths()          — least-cost paths from sources to sensitive sites
#   establishment_probability() — Allee-effect establishment (population size)
#   invasion_front()        — invasion-front boundary extraction

#' Introduction pressure surface
#'
#' Builds a 0–1 introduction-pressure raster as a distance-decay function away
#' from introduction sources (e.g. ports, roads, urban areas): high near
#' sources, decaying toward 0 with distance.
#'
#' @param source A SpatVector or 2-column matrix/data.frame of source
#'   coordinates, or a SpatRaster (cells > 0 are sources).
#' @param template SpatRaster defining extent/resolution for the output.
#' @param decay Character. `"exponential"` (default) or `"inverse"` (1/d).
#' @param rate Numeric. Decay scale for `"exponential"` (pressure = exp(-d/rate)).
#'   Positive. Ignored for `"inverse"`.
#' @param max_dist Optional numeric. Cap pressure to 0 beyond this distance.
#'
#' @return A SpatRaster in `[0, 1]`, named "pressure".
#' @export
introduction_pressure <- function(source, template, decay = c("exponential", "inverse"),
                                  rate = NULL, max_dist = NULL) {
  decay <- match.arg(decay)
  if (!inherits(template, "SpatRaster")) stop("`template` must be a SpatRaster.")
  template <- template[[1]]   # distance is computed per-layer; use a single layer

  pts <- if (inherits(source, "SpatRaster")) {
    terra::vect(source_coords(source), crs = terra::crs(template))
  } else if (inherits(source, "SpatVector")) {
    source
  } else {
    terra::vect(as.matrix(source), crs = terra::crs(template))
  }

  d <- terra::distance(template, pts)
  # terra::distance returns metres for lon/lat rasters but `rate`/`max_dist`
  # are in km; normalise so the decay is unit-consistent.
  if (terra::is.lonlat(template)) d <- d / 1000

  p <- switch(decay,
    exponential = {
      if (is.null(rate) || rate <= 0) stop("`rate` must be positive for exponential decay.")
      exp(-d / rate)
    },
    inverse = {
      out <- 1 / (1 + d)
      out
    }
  )

  if (!is.null(max_dist)) {
    p <- terra::ifel(d > max_dist, 0, p)
  }
  names(p) <- "pressure"
  p
}

#' Invasive-species risk map
#'
#' Combines habitat suitability, introduction pressure, and dispersal
#' reachability into a single 0–1 risk surface. Risk is the product of
#' suitability, introduction pressure, and the probability of dispersing from
#' an occupied source (the "invadable suitability" of [constrain_dispersal()]),
#' normalised to `[0, 1]` by its maximum.
#'
#' @param suitability SpatRaster of continuous habitat suitability in `[0, 1]`.
#' @param pressure SpatRaster of introduction pressure in `[0, 1]` (from
#'   [introduction_pressure()]).
#' @param source A SpatRaster, SpatVector or coordinate matrix of currently
#'   occupied cells from which dispersal proceeds.
#' @param rate Numeric. Dispersal rate (map units per time step).
#' @param kernel Character passed to [dispersal_kernel()].
#' @param ... Further arguments to [constrain_dispersal()] / [dispersal_kernel()].
#'
#' @return A SpatRaster in `[0, 1]`, named "invasion_risk".
#' @export
invasion_risk <- function(suitability, pressure, source, rate,
                          kernel = "exponential", ...) {
  if (!inherits(suitability, "SpatRaster") || !inherits(pressure, "SpatRaster")) {
    stop("`suitability` and `pressure` must both be SpatRasters.")
  }
  # Dispersal reachability from occupied source. constrain_dispersal() already
  # returns suitability x dispersal-probability ("invadable suitability"), so
  # multiplying by suitability again would square it — only multiply by the
  # introduction pressure here.
  invadable <- constrain_dispersal(suitability, source, rate = rate,
                                   kernel = kernel, ...)
  # Align pressure to the suitability grid.
  pressure <- terra::resample(pressure, suitability)

  risk <- invadable * pressure
  # Normalise by the max observed value so output lies in [0, 1].
  mx <- terra::global(risk, "max", na.rm = TRUE)[1, 1]
  if (!is.na(mx) && mx > 0) risk <- risk / mx
  names(risk) <- "invasion_risk"
  risk
}

#' Invasive spread rate
#'
#' Estimates invasion speed from two binary distribution maps at different
#' times, using the Skellam (circular-area) radial velocity and the centroid
#' displacement velocity.
#'
#' @param t1,t2 SpatRaster binary presence maps at time 1 and time 2 (values
#'   `> 0` = occupied). Alternatively, numeric area values (in map units^2).
#' @param dt Numeric. Time interval between the two maps (in years, or the
#'   units of `rate`).
#'
#' @return A data.frame with columns `area_t1`, `area_t2`, `delta_area`,
#'   `centroid_shift`, `radial_velocity` and `centroid_velocity`.
#' @export
spread_rate <- function(t1, t2, dt) {
  if (!is.numeric(dt) || dt <= 0) stop("`dt` must be positive.")

  area_of <- function(x) {
    if (inherits(x, "SpatRaster")) {
      # Real occupied area: sum per-cell areas (cellSize handles lon/lat
      # curvature) over occupied cells only.
      cs <- terra::cellSize(x[[1]], unit = "km")
      occ <- !is.na(terra::values(x, na.rm = FALSE)) &
             terra::values(x, na.rm = FALSE) > 0
      sum(terra::values(cs, na.rm = FALSE)[occ], na.rm = TRUE)
    } else {
      x
    }
  }
  centroid_of <- function(x) {
    if (!inherits(x, "SpatRaster")) return(c(NA, NA))
    v <- terra::values(x, na.rm = FALSE)
    cells_occ <- which(!is.na(v) & v > 0)
    if (length(cells_occ) == 0) return(c(NA, NA))
    xy <- terra::xyFromCell(x, cells_occ)
    colMeans(xy)
  }

  a1 <- area_of(t1); a2 <- area_of(t2)
  c1 <- centroid_of(t1); c2 <- centroid_of(t2)

  radial <- (sqrt(a2 / pi) - sqrt(a1 / pi)) / dt
  # Centroid displacement: use haversine (km) for lon/lat rasters, plain
  # Euclidean distance for projected (metre) rasters (then convert to km).
  if (anyNA(c(c1, c2))) {
    centroid_shift <- NA_real_
  } else if (inherits(t1, "SpatRaster") && terra::is.lonlat(t1)) {
    centroid_shift <- .haversine(c1[1], c1[2], c2[1], c2[2])
  } else {
    centroid_shift <- sqrt(sum((c2 - c1)^2)) / 1000
  }
  centroid_vel <- centroid_shift / dt

  data.frame(area_t1 = a1, area_t2 = a2, delta_area = a2 - a1,
             centroid_shift = centroid_shift,
             radial_velocity = radial,
             centroid_velocity = centroid_vel)
}

# Great-circle distance (km) between two lon/lat points.
.haversine <- function(lon1, lat1, lon2, lat2) {
  R <- 6371
  rad <- function(d) d * pi / 180
  dlon <- rad(lon2 - lon1); dlat <- rad(lat2 - lat1)
  a <- sin(dlat / 2)^2 + cos(rad(lat1)) * cos(rad(lat2)) * sin(dlon / 2)^2
  2 * R * asin(sqrt(a))
}

#' Niche shift / transferability between native and invaded ranges
#'
#' Quantifies niche overlap (Schoener's D) and niche-centroid shift between two
#' sets of occurrences (e.g. native vs invaded range) in shared environmental
#' space. High D (~1) and small centroid shift indicate the niche is conserved
#' and the model is transferable; low D with large shift indicates niche shift.
#'
#' @param native,invaded SpatVector or 2-column matrix of occurrence points.
#' @param env SpatRaster of shared environmental predictors.
#' @param nbins Integer. Number of histogram bins for density estimation.
#'
#' @return A list with `per_axis_D` (Schoener's D per PCA axis), `mean_D`
#'   (mean across axes) and `centroid_shift` (Euclidean distance between the
#'   two niche centroids in PCA space).
#' @export
niche_shift <- function(native, invaded, env, nbins = 50) {
  n_env <- .extract_at(env, native)
  i_env <- .extract_at(env, invaded)
  if (nrow(n_env) < 5 || nrow(i_env) < 5) {
    stop("Need at least 5 complete occurrences per range.")
  }

  # Shared PCA on the pooled environment. Drop zero-variance columns first
  # (prcomp(scale=TRUE) fails on them).
  pooled <- rbind(n_env, i_env)
  varcol <- apply(pooled, 2, stats::var)
  keep_cols <- is.finite(varcol) & varcol > 0
  if (!any(keep_cols)) {
    stop("All environmental variables are constant; cannot compute niche shift.")
  }
  pooled <- pooled[, keep_cols, drop = FALSE]
  pc <- stats::prcomp(pooled, scale = TRUE, center = TRUE)
  varex <- cumsum(pc$sdev^2 / sum(pc$sdev^2))
  nax <- max(1, which(varex >= 0.95)[1])
  n_scores <- stats::predict(pc, n_env[, keep_cols, drop = FALSE])[, seq_len(nax), drop = FALSE]
  i_scores <- stats::predict(pc, i_env[, keep_cols, drop = FALSE])[, seq_len(nax), drop = FALSE]

  # Schoener's D per axis (histogram-based density overlap).
  per_axis_D <- vapply(seq_len(nax), function(j) {
    rng <- range(c(n_scores[, j], i_scores[, j]))
    br <- seq(rng[1], rng[2], length.out = nbins + 1)
    dn <- graphics::hist(n_scores[, j], breaks = br, plot = FALSE)$density
    di <- graphics::hist(i_scores[, j], breaks = br, plot = FALSE)$density
    1 - 0.5 * sum(abs(dn - di)) * (br[2] - br[1])
  }, numeric(1))

  # Niche centroids in PCA space.
  cn <- colMeans(n_scores); ci <- colMeans(i_scores)
  centroid_shift <- sqrt(sum((cn - ci)^2))

  list(per_axis_D = per_axis_D, mean_D = mean(per_axis_D),
       centroid_shift = centroid_shift)
}

#' Least-cost spread paths (corridors)
#'
#' Computes least-cost paths from introduction sources to sensitive sites over a
#' resistance surface, using cumulative cost distance plus gradient back-tracing
#' (an 8-neighbour approximation of a raster least-cost path; zero dependencies).
#'
#' @param cost SpatRaster of resistance/cost (higher = harder to traverse).
#' @param from Introduction source points (SpatVector or coordinate matrix).
#' @param to Sensitive target points (SpatVector or coordinate matrix).
#' @param max_iter Integer. Maximum back-trace steps per path.
#'
#' @return A SpatVector of line geometries, one per target, with attributes
#'   `from` (source index; always 1 — paths are traced to the nearest source
#'   but the specific source is not recorded for multi-source inputs), `to`
#'   (target index) and `cost` (cumulative cost).
#' @export
spread_paths <- function(cost, from, to, max_iter = 100000) {
  if (!inherits(cost, "SpatRaster")) stop("`cost` must be a SpatRaster.")

  from_v <- if (inherits(from, "SpatVector")) from else
    terra::vect(as.matrix(from), crs = terra::crs(cost))
  to_v   <- if (inherits(to, "SpatVector")) to else
    terra::vect(as.matrix(to), crs = terra::crs(cost))

  # Cumulative cost distance from sources. Use a negative sentinel (-1) to mark
  # sources so legitimate 0-cost cells are NOT mistaken for sources.
  cost_with_src <- cost
  from_cells <- terra::cellFromXY(cost, terra::crds(from_v))
  cost_with_src[from_cells] <- -1
  cum <- terra::costDist(cost_with_src, target = -1)

  # 8-neighbour offsets.
  off <- expand.grid(dx = c(-1, 0, 1), dy = c(-1, 0, 1))
  off <- off[!(off$dx == 0 & off$dy == 0), ]
  nrow_c <- terra::nrow(cost); ncol_c <- terra::ncol(cost)

  to_cells <- terra::cellFromXY(cost, terra::crds(to_v))
  cum_v <- terra::values(cum, na.rm = FALSE)

  # Back-trace each target to its nearest source.
  lines <- lapply(seq_along(to_cells), function(k) {
    cell <- to_cells[k]
    # Target on NA/out-of-range: return an empty line.
    if (is.na(cell) || cell < 1 || cell > length(cum_v) || is.na(cum_v[cell])) {
      return(terra::vect(cbind(NA, NA), type = "lines", crs = terra::crs(cost)))
    }
    path_cells <- cell
    for (iter in seq_len(max_iter)) {
      if (cum_v[cell] <= 0) break              # reached a source
      rc <- terra::rowColFromCell(cost, cell)
      nb <- cbind(rc[1] + off$dy, rc[2] + off$dx)
      ok <- nb[, 1] >= 1 & nb[, 1] <= nrow_c & nb[, 2] >= 1 & nb[, 2] <= ncol_c
      nb <- nb[ok, , drop = FALSE]
      nb_cells <- terra::cellFromRowCol(cost, nb[, 1], nb[, 2])
      nb_vals <- cum_v[nb_cells]
      nb_valid <- which(!is.na(nb_vals))
      if (length(nb_valid) == 0) break          # no valid neighbour (all NA)
      nb_cells <- nb_cells[nb_valid]
      nb_vals <- nb_vals[nb_valid]
      best <- nb_cells[which.min(nb_vals)]
      if (length(best) == 0 || is.na(best) || best == cell) break
      if (cum_v[best] >= cum_v[cell]) break     # no descent (plateau guard)
      cell <- best
      path_cells <- c(path_cells, cell)
    }
    xy <- terra::xyFromCell(cost, path_cells)
    terra::vect(cbind(xy[, 1], xy[, 2]), type = "lines",
                crs = terra::crs(cost))
  })

  out <- do.call(rbind, lines)
  out$from <- 1L
  out$to <- seq_along(to_cells)
  out$cost <- cum_v[to_cells]
  out
}

#' Establishment probability (Allee effect)
#'
#' Models the probability that a founding population establishes, incorporating
#' the Allee effect: small populations below a critical density often fail to
#' establish (a key spread-modulating process highlighted by Gippet et al.
#' 2025, Biological Reviews). Establishment is modelled as a saturating
#' (sigmoidal) function of the local propagule/abundance input.
#'
#' @param abundance SpatRaster of expected propagule pressure or founding
#'   population size (>= 0).
#' @param threshold Numeric. The Allee threshold: abundance at which
#'   establishment probability reaches 50%. Positive.
#' @param shape Numeric. Steepness of the sigmoid (higher = sharper threshold).
#'
#' @return A SpatRaster in `[0, 1]`, named "establishment".
#' @export
establishment_probability <- function(abundance, threshold, shape = 1) {
  if (!inherits(abundance, "SpatRaster")) {
    stop("`abundance` must be a SpatRaster.")
  }
  if (!is.numeric(threshold) || threshold <= 0) {
    stop("`threshold` must be positive.")
  }
  if (any(terra::values(abundance, na.rm = TRUE) < 0, na.rm = TRUE)) {
    stop("`abundance` must be non-negative.")
  }
  # Sigmoidal Allee response: P(establish) = a^s / (a^s + threshold^s).
  p <- abundance^shape / (abundance^shape + threshold^shape)
  names(p) <- "establishment"
  p
}

#' Invasion front boundary
#'
#' Extracts the boundary between occupied and unoccupied cells (the invasion
#' front) from a binary distribution map, as a SpatVector of lines.
#'
#' @param binary SpatRaster binary presence map (values > 0 = occupied).
#'
#' @return A SpatVector of line geometries along the invasion front.
#' @export
invasion_front <- function(binary) {
  if (!inherits(binary, "SpatRaster")) stop("`binary` must be a SpatRaster.")
  occ <- binary > 0
  # If there is no occupied cell (or all cells occupied), there is no front;
  # as.contour would error on a constant raster. Return an empty line vector.
  vals <- terra::values(occ, na.rm = FALSE)
  if (all(is.na(vals)) || length(unique(vals[!is.na(vals)])) < 2) {
    return(terra::vect(cbind(NA, NA), type = "lines", crs = terra::crs(binary)))
  }
  # The front is the 0/1 boundary, extracted as contour line(s) at 0.5.
  terra::as.contour(occ, levels = 0.5)
}
