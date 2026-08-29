# Species-richness stacking (megaSDM's createRichnessMaps()).
#
# Richness maps are produced by summing thresholded binary SDMs. megaSDM also
# compares dispersal-constrained vs. unconstrained richness; here we provide
# that difference as a first-class function (`richness_diff`) and let the
# stacker accept a SpatRaster collection or a directory of rasters.

#' Stack binary SDMs into a species-richness map
#'
#' Sums binary presence/absence rasters across species (and, if a `group`
#' factor is supplied, within each group) to give per-pixel species richness.
#'
#' @param maps A SpatRaster whose layers are species (values 0/1, `> 0` counts
#'   as presence), or a list of single-layer SpatRasters.
#' @param group Optional factor/vector of length `nlyr(maps)` giving a grouping
#'   (e.g. taxon) for which separate richness maps are also computed.
#'
#' @return If `group` is `NULL`, a single-layer SpatRaster of richness. If
#'   `group` is supplied, a SpatRaster with one layer per group plus a
#'   `"total"` layer.
#' @export
#' @examples
#' r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
#' s1 <- r; terra::values(s1) <- c(1, 1, 0, 0, rep(0, 12))
#' s2 <- r; terra::values(s2) <- c(1, 0, 1, 0, rep(0, 12))
#' s3 <- r; terra::values(s3) <- c(1, 1, 1, 0, rep(0, 12))
#' stack_richness(c(s1, s2, s3))
stack_richness <- function(maps, group = NULL) {
  if (is.list(maps) && length(maps) == 0) {
    stop("`maps` must contain at least one raster.")
  }
  r <- if (inherits(maps, "SpatRaster")) maps else terra::rast(maps)
  pres <- r > 0
  # Cells where every species layer is NA are "unknown", not "0 species";
  # sum(..., na.rm=TRUE) would silently turn them into 0. Mask them back to NA.
  known <- sum(!is.na(pres)) > 0   # at least one layer has a value

  if (is.null(group)) {
    out <- sum(pres, na.rm = TRUE)
    out[!known] <- NA
    names(out) <- "richness"
    return(out)
  }

  if (length(group) != terra::nlyr(r)) {
    stop("`group` must have one element per layer in `maps`.")
  }
  if (anyNA(group)) stop("`group` must not contain NA values.")
  groups <- unique(as.character(group))
  layers <- lapply(groups, function(g) {
    idx <- which(as.character(group) == g)
    s <- sum(pres[[idx]], na.rm = TRUE)
    s[!known] <- NA
    names(s) <- g
    s
  })
  total <- sum(pres, na.rm = TRUE)
  total[!known] <- NA
  names(total) <- "total"
  terra::rast(c(layers, list(total)))
}

#' Difference between two richness maps
#'
#' Computes the dispersal-constrained minus unconstrained (or, generally, two
#' stacked richness) difference, as in megaSDM's `createRichnessMaps()` Fig. 5d.
#'
#' @param constrained SpatRaster of richness with dispersal constraints applied.
#' @param unconstrained SpatRaster of richness without dispersal constraints.
#' @return A SpatRaster of differences (`constrained - unconstrained`).
#' @export
richness_diff <- function(constrained, unconstrained) {
  out <- constrained - unconstrained
  names(out) <- "richness_diff"
  out
}
