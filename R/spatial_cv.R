# Spatial (and environmental) block cross-validation.
#
# megaSDM relies on random data-holdout or a user-supplied validation set, but
# does not provide spatial blocking. Random splits leak information through
# spatial autocorrelation and inflate apparent model performance. This module
# provides three blocking schemes inspired by the `blockCV` package (Valavi
# et al. 2019): k-means coordinate blocking, checkerboard blocking, and
# environmental (k-means on predictors) blocking.

#' Assign points to spatial or environmental blocks for cross-validation
#'
#' Partitions occurrence points into `k` folds using one of three blocking
#' strategies (Valavi et al. 2019):
#'
#' - `"kmeans"`: k-means on coordinates (fast, dependency-free approximation
#'   to contiguous spatial blocks).
#' - `"checkerboard"`: overlays a regular grid and assigns adjacent cells to
#'   different folds, so no two neighbouring blocks share a fold.
#' - `"environmental"`: k-means on standardised environmental values, grouping
#'   points with similar environments (environmental blocking, not spatial).
#'
#' @param occ A SpatVector or 2-column matrix/data.frame of (x, y) coordinates.
#' @param k Integer >= 2. Number of folds/blocks.
#' @param seed Integer seed for reproducibility.
#' @param method Character. Blocking strategy (see Details).
#' @param env SpatRaster of predictors. Required when `method = "environmental"`.
#' @param size Numeric. Block size (edge length) in map units for
#'   `"checkerboard"`. If `NULL` (default), it is derived from the point extent
#'   so the grid has roughly `4 * k` occupied blocks.
#'
#' @return An integer vector of fold assignments (1..k), one per point.
#' @export
#' @examples
#' xy <- cbind(x = runif(100, 0, 100), y = runif(100, 0, 100))
#' spatial_block_cv(xy, k = 5, method = "kmeans")
#' spatial_block_cv(xy, k = 4, method = "checkerboard")
spatial_block_cv <- function(occ, k = 5, seed = 1,
                             method = c("kmeans", "checkerboard", "environmental"),
                             env = NULL, size = NULL) {
  method <- match.arg(method)
  if (k < 2) stop("`k` must be >= 2.")

  crd <- if (inherits(occ, "SpatVector")) terra::crds(occ) else as.matrix(occ)
  if (ncol(crd) < 2) stop("Coordinates need at least two columns (x, y).")
  crd <- crd[, 1:2, drop = FALSE]

  if (nrow(crd) < k) stop("Fewer points than requested folds; reduce `k`.")

  switch(method,
    kmeans = {
      set.seed(seed)
      km <- stats::kmeans(crd, centers = k, iter.max = 100, nstart = 5)
      as.integer(km$cluster)
    },
    checkerboard = .checkerboard_folds(crd, k, size),
    environmental = .environmental_folds(occ, env, k, seed)
  )
}

# Checkerboard blocking (Valavi et al. 2019): a regular grid over the extent,
# with fold id = (row + col) mod k so adjacent cells land in different folds.
.checkerboard_folds <- function(crd, k, size) {
  if (is.null(size)) {
    ext <- apply(crd, 2, function(z) diff(range(z)))
    if (any(ext <= 0)) stop("Points are degenerate (zero extent); use method = \"kmeans\".")
    n_side <- ceiling(sqrt(k * 4))
    size <- max(ext) / n_side
  }
  xmin <- min(crd[, 1]); ymin <- min(crd[, 2])
  col <- floor((crd[, 1] - xmin) / size) + 1
  row <- floor((crd[, 2] - ymin) / size) + 1
  as.integer(((row + col) %% k) + 1L)
}

# Environmental blocking (Valavi et al. 2019): k-means on standardised env values.
.environmental_folds <- function(occ, env, k, seed) {
  if (is.null(env) || !inherits(env, "SpatRaster")) {
    stop("`env` (SpatRaster) is required for method = \"environmental\".")
  }
  pts <- if (inherits(occ, "SpatVector")) occ else terra::vect(as.matrix(occ),
                                                               crs = terra::crs(env))
  ex <- terra::extract(env, pts, ID = FALSE)
  ok <- stats::complete.cases(ex)
  if (sum(ok) < k) stop("Too few points with complete environmental data.")
  set.seed(seed)
  km <- stats::kmeans(scale(as.matrix(ex[ok, , drop = FALSE])),
                      centers = k, iter.max = 100, nstart = 5)
  # Map back to original point order; points with missing env get fold NA.
  full <- rep(NA_integer_, nrow(pts))
  full[ok] <- as.integer(km$cluster)
  full
}
