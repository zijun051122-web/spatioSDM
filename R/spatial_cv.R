# Spatial block cross-validation.
#
# megaSDM relies on random data-holdout or a user-supplied validation set, but
# does not provide spatial blocking. Random splits leak information through
# spatial autocorrelation and inflate apparent model performance. This module
# provides a simple k-means-based spatial blocking scheme as a practical,
# dependency-free default.

#' Assign occurrence points to spatial blocks for cross-validation
#'
#' Partitions points into `k` contiguous spatial blocks using k-means on the
#' coordinates (a fast approximation to true spatial blocking). Folds can then
#' be used in turn for training/validation, avoiding the optimistic bias of
#' random splits in the presence of spatial autocorrelation.
#'
#' @param occ A SpatVector or 2-column matrix/data.frame of coordinates.
#' @param k Integer >= 2. Number of folds/blocks.
#' @param seed Integer seed for reproducibility.
#'
#' @return An integer vector, of the same length as the number of points,
#'   giving each point's fold (1..k). The folds are spatially contiguous
#'   clusters in coordinate space.
#' @export
#' @examples
#' xy <- cbind(x = runif(100, 0, 100), y = runif(100, 0, 100))
#' folds <- spatial_block_cv(xy, k = 5, seed = 1)
#' table(folds)
spatial_block_cv <- function(occ, k = 5, seed = 1) {
  if (k < 2) stop("`k` must be >= 2.")

  crd <- if (inherits(occ, "SpatVector")) terra::crds(occ) else as.matrix(occ)
  if (ncol(crd) < 2) stop("Coordinates need at least two columns (x, y).")
  crd <- crd[, 1:2, drop = FALSE]

  if (nrow(crd) < k) {
    stop("Fewer points than requested folds; reduce `k`.")
  }

  set.seed(seed)
  km <- stats::kmeans(crd, centers = k, iter.max = 100, nstart = 5)
  as.integer(km$cluster)
}
