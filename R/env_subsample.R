# Environmental subsampling (Varela et al. 2014; Castellanos et al. 2019),
# implemented on top of `terra`. This generalises megaSDM's
# OccurrenceManagement() by returning the selected points as a SpatVector and
# exposing the binning statistic, so the subsampling is transparent and
# re-usable outside the full modelling workflow.

#' Environmentally stratified subsampling of occurrences
#'
#' Bins occurrence points in environmental space and keeps one point per bin,
#' removing clustered / oversampled records while preserving the environmental
#' range. This is the technique of Varela et al. (2014) and Castellanos et al.
#' (2019), first made broadly available by megaSDM's `OccurrenceManagement()`.
#'
#' @param occ A SpatVector of occurrence points, or a data.frame/matrix whose
#'   first two columns are x and y coordinates.
#' @param env A SpatRaster (single- or multi-layer) of the environmental
#'   variables to stratify by. Values are extracted at each occurrence.
#' @param nbins Integer. Number of bins per variable. The total number of bins
#'   is `nbins^nvars` (many will be empty). Default 25.
#' @param pca Logical or numeric. If `TRUE` (default), a scaled PCA is computed
#'   and binning proceeds on PC axes explaining >= 95% of the variance; if a
#'   number, exactly that many PC axes are used; if `FALSE`, binning is on the
#'   raw variables. Categorical layers force raw binning (megaSDM behaviour).
#'
#' @return A `SpatVector` of the retained occurrences, with an added attribute
#'   column `.bin` giving the environmental bin id of each point.
#' @export
#' @examples
#' r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 0, ymax = 10,
#'                  vals = rnorm(100))
#' pts <- terra::spatSample(terra::ext(r), 50, lonlat = FALSE)
#' pts <- terra::vect(pts)
#' sub <- env_subsample(pts, r, nbins = 5)
#' nrow(sub)
env_subsample <- function(occ, env, nbins = 25, pca = TRUE) {
  if (!inherits(env, "SpatRaster")) {
    stop("`env` must be a SpatRaster.")
  }

  # Coerce occurrences to a SpatVector and extract environment at each point.
  occ_v <- if (inherits(occ, "SpatVector")) occ else terra::vect(as.matrix(occ))
  ex <- terra::extract(env, occ_v, ID = FALSE)

  # Drop points with any missing environmental value.
  keep <- stats::complete.cases(ex)
  if (any(!keep)) {
    message(sprintf("Dropping %d occurrence(s) with missing environmental data.",
                    sum(!keep)))
    occ_v <- occ_v[keep, ]
    ex <- ex[keep, , drop = FALSE]
  }
  if (nrow(ex) == 0) {
    stop("No occurrences with complete environmental data remain.")
  }

  # Categorical layers -> raw binning (PCA invalid for factors).
  has_cat <- any(terra::is.factor(env))
  use_pca <- pca && !has_cat

  if (use_pca) {
    # prcomp(scale=TRUE) fails on a single point or a zero-variance column;
    # fall back to raw binning in those degenerate cases.
    varcol <- apply(ex, 2, stats::var)
    degenerate <- nrow(ex) < 2 || any(!is.finite(varcol) | varcol == 0)
    if (degenerate) {
      message("Degenerate environmental data (single point or zero-variance ",
              "column); using raw binning.")
      X <- as.matrix(ex)
    } else {
      pc <- stats::prcomp(ex, scale = TRUE, center = TRUE)
      # Choose number of axes: explicit number, else enough to explain >= 95%.
      if (is.numeric(pca) && length(pca) == 1) {
        nax <- min(max(as.integer(pca), 1), ncol(pc$x))
      } else {
        varex <- cumsum(pc$sdev^2 / sum(pc$sdev^2))
        nax <- max(1, which(varex >= 0.95)[1])
      }
      X <- pc$x[, seq_len(nax), drop = FALSE]
    }
  } else {
    X <- as.matrix(ex)
  }

  # Bin each variable into nbins equal-width intervals (min/max per column).
  bin_ids <- vapply(seq_len(ncol(X)), function(j) {
    rng <- range(X[, j], na.rm = TRUE)
    if (rng[2] == rng[1]) return(rep(1L, nrow(X)))
    as.integer(cut(X[, j], breaks = nbins, labels = FALSE, include.lowest = TRUE))
  }, integer(nrow(X)))
  # bin_ids may be a vector (single column) or matrix (multiple columns).
  if (is.null(dim(bin_ids))) bin_ids <- matrix(bin_ids, ncol = 1)

  # Encode the multivariate bin as a single id (base-nbins).
  bin <- vapply(seq_len(nrow(bin_ids)), function(i) {
    sum((bin_ids[i, ] - 1L) * nbins^(seq_len(ncol(bin_ids)) - 1L)) + 1L
  }, numeric(1))

  occ_v$.bin <- as.integer(bin)
  # Keep the first point in each bin.
  occ_v <- occ_v[!duplicated(bin), ]
  occ_v
}
