# 空间（与环境）分块交叉验证。
#
# megaSDM 依赖随机数据留出或用户提供的验证集，但不提供空间分块。随机划分会通过
# 空间自相关泄露信息、抬高表观模型性能。本模块提供受 `blockCV` 包（Valavi et al.
# 2019）启发的三种分块方案：k-means 坐标分块、棋盘格分块、环境（预测变量上 k-means）
# 分块。

#' 为交叉验证把点分配到空间或环境分块
#'
#' 用三种分块策略之一（Valavi et al. 2019）把分布点划分成 `k` 折：
#'
#' - `"kmeans"`：坐标上 k-means（快速、零依赖的连续空间分块近似）。
#' - `"checkerboard"`：叠加规则网格，相邻单元分到不同折，使任意两个相邻块不同折。
#' - `"environmental"`：标准化环境值上的 k-means，把环境相似的点归一组（环境分块，
#'   非空间）。
#'
#' @param occ (x, y) 坐标的 SpatVector 或 2 列矩阵/数据框。
#' @param k 整数 >= 2。折/块数。
#' @param seed 可复现的种子。
#' @param method 字符串。分块策略（见 Details）。
#' @param env 预测变量的 SpatRaster。`method = "environmental"` 时必需。
#' @param size 数值。`"checkerboard"` 的块尺寸（边长，地图单位）。若 `NULL`
#'   （默认），从点范围推导，使网格约有 `4 * k` 个被占据块。
#'
#' @return 折分配的整数向量（1..k），每点一个。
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

# 棋盘格分块（Valavi et al. 2019）：范围上的规则网格，折 id = (行 + 列) mod k，
# 使相邻单元落入不同折。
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

# 环境分块（Valavi et al. 2019）：标准化环境值上的 k-means。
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
  # 映射回原点顺序；环境缺失的点折为 NA。
  full <- rep(NA_integer_, nrow(pts))
  full[ok] <- as.integer(km$cluster)
  full
}
