# GBIF occurrence download and cleaning.
#
# megaSDM's OccurrenceCollection() wraps rgbif::occ_search() and adds quality
# filtering (deduplication, removing rounded/zero coordinates, dropping
# low-precision records). This module provides the same capability in a
# self-contained way: `get_occurrences()` downloads from GBIF and cleans,
# and the cleaning logic is exposed as `.clean_occurrences()` so it is testable
# offline and re-usable on user-supplied data.

#' Download and clean species occurrences from GBIF
#'
#' Wraps `rgbif::occ_search()` to fetch geo-referenced occurrence records for one
#' or more species, then cleans them: removes records without coordinates,
#' duplicate coordinates, the (0, 0) coordinate, and records whose coordinate
#' uncertainty exceeds `max_uncertainty`. Optionally restricts to a spatial
#' extent and removes records with rounded (imprecise) coordinates.
#'
#' @param scientific_name Character. Scientific name(s) to search GBIF for. A
#'   vector of length > 1 downloads each species and returns a named list (one
#'   SpatVector per species); a single name returns a SpatVector directly.
#' @param limit Integer. Maximum number of records to request per species.
#'   Default 500.
#' @param extent Optional SpatExtent to which coordinates are clipped.
#' @param max_uncertainty Numeric. Drop records with coordinate uncertainty
#'   (metres) above this. Default 100000. Use `Inf` to keep all.
#' @param drop_rounded Logical. Drop records whose longitude/latitude appear
#'   rounded to a coarse grid (e.g. 0.1 degrees). Default TRUE.
#' @param ... Further arguments passed to `rgbif::occ_search()`.
#'
#' @return A SpatVector of cleaned occurrence points (CRS: WGS84 / lon-lat), or
#'   a named list of such SpatVectors when multiple species are requested.
#' @export
#' @examples
#' \dontrun{
#' occ <- get_occurrences("Poliocitellus franklinii", limit = 100)
#' occs <- get_occurrences(c("Poliocitellus franklinii", "Sciurus niger"),
#'                         limit = 100)
#' }
get_occurrences <- function(scientific_name, limit = 500, extent = NULL,
                            max_uncertainty = 100000, drop_rounded = TRUE, ...) {
  if (length(scientific_name) > 1) {
    out <- lapply(scientific_name, function(sp) {
      get_occurrences(sp, limit = limit, extent = extent,
                      max_uncertainty = max_uncertainty,
                      drop_rounded = drop_rounded, ...)
    })
    names(out) <- scientific_name
    return(out)
  }

  if (!requireNamespace("rgbif", quietly = TRUE)) {
    stop("Package 'rgbif' is required; install it with install.packages(\"rgbif\").")
  }

  res <- rgbif::occ_search(scientificName = scientific_name,
                           hasCoordinate = TRUE, limit = limit, ...)
  if (is.null(res$data) || nrow(res$data) == 0) {
    stop(sprintf("No occurrence records returned for '%s'.", scientific_name))
  }
  dat <- res$data
  lon <- dat$decimalLongitude
  lat <- dat$decimalLatitude
  unc <- dat$coordinateUncertaintyInMeters

  .clean_occurrences(lon = lon, lat = lat, uncertainty = unc, extent = extent,
                     max_uncertainty = max_uncertainty, drop_rounded = drop_rounded)
}

#' Clean raw occurrence coordinates
#'
#' Internal helper (exposed for offline testing and re-use) that applies the
#' same filtering as [get_occurrences()] to raw coordinate vectors.
#'
#' @param lon,lat Numeric vectors of coordinates.
#' @param uncertainty Optional numeric vector of coordinate uncertainties (m).
#' @param extent Optional SpatExtent to clip to.
#' @param max_uncertainty Numeric; drop records above this uncertainty.
#' @param drop_rounded Logical; drop records with rounded coordinates.
#'
#' @return A SpatVector of the retained points (WGS84).
.clean_occurrences <- function(lon, lat, uncertainty = NULL, extent = NULL,
                               max_uncertainty = 100000, drop_rounded = TRUE) {
  keep <- !is.na(lon) & !is.na(lat)
  lon <- lon[keep]; lat <- lat[keep]
  if (!is.null(uncertainty)) uncertainty <- uncertainty[keep]

  # Drop the (0, 0) sentinel coordinate (an obvious error unless extent is at 0).
  zero <- lon == 0 & lat == 0
  keep <- !zero
  lon <- lon[keep]; lat <- lat[keep]
  if (!is.null(uncertainty)) uncertainty <- uncertainty[keep]

  # Drop records with excessive coordinate uncertainty.
  if (!is.null(uncertainty) && is.finite(max_uncertainty)) {
    ok_unc <- !is.na(uncertainty) & uncertainty <= max_uncertainty
    # Keep records with missing uncertainty (cannot judge), drop known-bad.
    keep <- is.na(uncertainty) | ok_unc
    lon <- lon[keep]; lat <- lat[keep]
  }

  # Drop rounded (coarse) coordinates.
  if (drop_rounded) {
    keep <- !.is_rounded(lon) & !.is_rounded(lat)
    lon <- lon[keep]; lat <- lat[keep]
  }

  # Clip to extent if provided.
  if (!is.null(extent)) {
    keep <- lon >= extent[1] & lon <= extent[2] & lat >= extent[3] & lat <= extent[4]
    lon <- lon[keep]; lat <- lat[keep]
  }

  # Deduplicate coordinates.
  dups <- duplicated(cbind(round(lon, 6), round(lat, 6)))
  lon <- lon[!dups]; lat <- lat[!dups]

  if (length(lon) == 0) {
    stop("No occurrence records remain after cleaning.")
  }
  terra::vect(cbind(lon, lat), crs = "EPSG:4326", atts = data.frame(id = seq_along(lon)))
}

# A coordinate is "rounded" if it sits on a coarse grid (e.g. 0.1-degree
# rounding: one decimal place). We flag values with exactly one non-zero decimal
# digit after scaling, a common artifact of imprecise digitisation.
.is_rounded <- function(x) {
  x_scaled <- abs(x) * 10
  near_integer <- abs(x_scaled - round(x_scaled)) < 1e-9
  # Keep genuine whole degrees (e.g. exactly 34) but flag values like 34.1 that
  # indicate rounding to one decimal. Simple heuristic: flag if scaled value is
  # integer but the raw value is not itself an integer degree.
  near_integer & (abs(x - round(x)) > 1e-9)
}
