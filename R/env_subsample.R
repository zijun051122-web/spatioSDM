# 环境子采样（Varela et al. 2014; Castellanos et al. 2019），基于 `terra` 实现。
# 这泛化 megaSDM 的 OccurrenceManagement()：把选中点作为 SpatVector 返回并暴露
# 分箱统计量，使子采样透明、且可在完整建模工作流之外复用。

#' 分布点的环境分层子采样
#'
#' 在环境空间里给分布点分箱，每箱保留一个点，去除聚集/过采样记录，同时保留环境
#' 范围。这是 Varela et al. (2014) 与 Castellanos et al. (2019) 的技术，由 megaSDM
#' 的 `OccurrenceManagement()` 首次广泛提供。
#'
#' @param occ 分布点的 SpatVector，或前两列为 x 与 y 坐标的数据框/矩阵。
#' @param env 用于分层的环境变量的 SpatRaster（单层或多层）。在每个分布点处提取值。
#' @param nbins 整数。每变量的箱数。总箱数为 `nbins^nvars`（许多为空）。默认 25。
#' @param pca 逻辑值或数值。若 `TRUE`（默认），计算尺度化 PCA 并在解释 >= 95% 方差
#'   的 PC 轴上分箱；若是数值，用恰好那么多 PC 轴；若 `FALSE`，在原始变量上分箱。
#'   分类图层强制原值分箱（megaSDM 行为）。
#'
#' @return 保留分布点的 `SpatVector`，带一个额外属性列 `.bin`，给出每点的环境箱 id。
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

  # 把分布点强转为 SpatVector 并在每点提取环境。
  occ_v <- if (inherits(occ, "SpatVector")) occ else terra::vect(as.matrix(occ))
  ex <- terra::extract(env, occ_v, ID = FALSE)

  # 丢弃任一环境值缺失的点。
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

  # 分类图层 -> 原值分箱（PCA 对因子无效）。
  has_cat <- any(terra::is.factor(env))
  use_pca <- pca && !has_cat

  if (use_pca) {
    # prcomp(scale=TRUE) 对单点或零方差列会失败；在这些退化情况下回退原值分箱。
    varcol <- apply(ex, 2, stats::var)
    degenerate <- nrow(ex) < 2 || any(!is.finite(varcol) | varcol == 0)
    if (degenerate) {
      message("Degenerate environmental data (single point or zero-variance ",
              "column); using raw binning.")
      X <- as.matrix(ex)
    } else {
      pc <- stats::prcomp(ex, scale = TRUE, center = TRUE)
      # 选择轴数：显式数字，否则取解释 >= 95% 方差的足够多轴。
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

  # 把每变量分 nbins 个等宽区间（每列 min/max）。
  bin_ids <- vapply(seq_len(ncol(X)), function(j) {
    rng <- range(X[, j], na.rm = TRUE)
    if (rng[2] == rng[1]) return(rep(1L, nrow(X)))
    as.integer(cut(X[, j], breaks = nbins, labels = FALSE, include.lowest = TRUE))
  }, integer(nrow(X)))
  # bin_ids 可能是向量（单列）或矩阵（多列）。
  if (is.null(dim(bin_ids))) bin_ids <- matrix(bin_ids, ncol = 1)

  # 把多变量箱编码为单 id（base-nbins）。
  bin <- vapply(seq_len(nrow(bin_ids)), function(i) {
    sum((bin_ids[i, ] - 1L) * nbins^(seq_len(ncol(bin_ids)) - 1L)) + 1L
  }, numeric(1))

  occ_v$.bin <- as.integer(bin)
  # 每箱保留第一个点。
  occ_v <- occ_v[!duplicated(bin), ]
  occ_v
}
