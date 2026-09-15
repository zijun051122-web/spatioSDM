# 物种入侵建模工具。
#
# 入侵物种与均衡 SDM 有三点不同：它们处于非均衡扩散中，它们依赖引入压力（港口、
# 道路、城市区域），且必须评估其原生→入侵分布区的可转移性（生态位转移）。本模块
# 补充由这些差异而来的工具，只基于 terra + base stats（无新依赖）：
#
#   introduction_pressure()      —— 从引入源出发的距离衰减面
#   invasion_risk()              —— 适宜度 x 压力 x 扩散可达性
#   spread_rate()                —— Skellam 径向速度 + 质心速度
#   niche_shift()                —— Schoener's D 和质心偏移（可转移性）
#   spread_paths()               —— 从源到敏感位点的最小代价路径
#   establishment_probability()  —— Allee 效应的建立概率（种群规模）
#   invasion_front()             —— 入侵前沿边界提取

#' 引入压力面
#'
#' 构建 0–1 的引入压力栅格，作为距引入源（如港口、道路、城市区域）的距离衰减函数：
#' 源附近高，随距离衰减到 0。
#'
#' @param source 源坐标的 SpatVector 或 2 列矩阵/数据框，或 SpatRaster（值 > 0 的
#'   单元为源）。
#' @param template 定义输出范围/分辨率的 SpatRaster。
#' @param decay 字符串。`"exponential"`（默认）或 `"inverse"`（1/d）。
#' @param rate 数值。`"exponential"` 的衰减尺度（压力 = exp(-d/rate)）。正值。
#'   `"inverse"` 忽略。
#' @param max_dist 可选数值。超过此距离把压力截为 0。
#'
#' @return `[0, 1]` 内的 SpatRaster，名为 "pressure"。
#' @export
introduction_pressure <- function(source, template, decay = c("exponential", "inverse"),
                                  rate = NULL, max_dist = NULL) {
  decay <- match.arg(decay)
  if (!inherits(template, "SpatRaster")) stop("`template` must be a SpatRaster.")
  template <- template[[1]]   # 距离逐层计算；只用单层

  pts <- if (inherits(source, "SpatRaster")) {
    terra::vect(source_coords(source), crs = terra::crs(template))
  } else if (inherits(source, "SpatVector")) {
    source
  } else {
    terra::vect(as.matrix(source), crs = terra::crs(template))
  }

  d <- terra::distance(template, pts)
  # terra::distance 对经纬度栅格返回米，但 `rate`/`max_dist` 是 km；归一化使衰减
  # 单位一致。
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

#' 入侵物种风险地图
#'
#' 把栖息地适宜度、引入压力和扩散可达性组合成单一 0–1 风险面。风险是适宜度、引入
#' 压力、以及从被占据源扩散过来的概率（即 [constrain_dispersal()] 的"可侵入适宜
#' 度"）的乘积，按其最大值归一化到 `[0, 1]`。
#'
#' @param suitability `[0, 1]` 内连续栖息地适宜度的 SpatRaster。
#' @param pressure `[0, 1]` 内引入压力的 SpatRaster（来自
#'   [introduction_pressure()]）。
#' @param source 扩散所依据的当前被占据单元的 SpatRaster、SpatVector 或坐标矩阵。
#' @param rate 数值。扩散率（每个时间步的地图单位）。
#' @param kernel 传给 [dispersal_kernel()] 的字符串。
#' @param ... 传给 [constrain_dispersal()] / [dispersal_kernel()] 的额外参数。
#'
#' @return `[0, 1]` 内的 SpatRaster，名为 "invasion_risk"。
#' @export
invasion_risk <- function(suitability, pressure, source, rate,
                          kernel = "exponential", ...) {
  if (!inherits(suitability, "SpatRaster") || !inherits(pressure, "SpatRaster")) {
    stop("`suitability` and `pressure` must both be SpatRasters.")
  }
  # 从被占据源出发的扩散可达性。constrain_dispersal() 已返回 适宜度 x 扩散概率
  # （"可侵入适宜度"），所以这里再乘适宜度会平方——只乘引入压力。
  invadable <- constrain_dispersal(suitability, source, rate = rate,
                                   kernel = kernel, ...)
  # 把 pressure 对齐到适宜度网格。
  pressure <- terra::resample(pressure, suitability)

  risk <- invadable * pressure
  # 按观测最大值归一化，使输出落在 [0, 1]。
  mx <- terra::global(risk, "max", na.rm = TRUE)[1, 1]
  if (!is.na(mx) && mx > 0) risk <- risk / mx
  names(risk) <- "invasion_risk"
  risk
}

#' 入侵传播速度
#'
#' 从两个不同时刻的二值分布图估算入侵速度，用 Skellam（圆面积）径向速度和质心
#' 位移速度。
#'
#' @param t1,t2 时刻 1 与时刻 2 的二值存在图 SpatRaster（值 `> 0` = 被占据）。
#'   或数值面积值（地图单位^2）。
#' @param dt 数值。两图之间的时间间隔（年，或 `rate` 的单位）。
#'
#' @return 一个数据框，含 `area_t1`、`area_t2`、`delta_area`、`centroid_shift`、
#'   `radial_velocity` 与 `centroid_velocity`。
#' @export
spread_rate <- function(t1, t2, dt) {
  if (!is.numeric(dt) || dt <= 0) stop("`dt` must be positive.")

  area_of <- function(x) {
    if (inherits(x, "SpatRaster")) {
      # 真实占据面积：只对被占据单元求和逐单元面积（cellSize 处理经纬度曲率）。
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
  # 质心位移：经纬度栅格用 haversine（km），投影（米）栅格用普通欧氏距离（再转 km）。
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

# 两个经纬度点之间的大圆距离（km）。
.haversine <- function(lon1, lat1, lon2, lat2) {
  R <- 6371
  rad <- function(d) d * pi / 180
  dlon <- rad(lon2 - lon1); dlat <- rad(lat2 - lat1)
  a <- sin(dlat / 2)^2 + cos(rad(lat1)) * cos(rad(lat2)) * sin(dlon / 2)^2
  2 * R * asin(sqrt(a))
}

#' 原生与入侵分布区之间的生态位转移 / 可转移性
#'
#' 在共享环境空间里量化两组分布点（如原生 vs 入侵分布区）的生态位重叠（Schoener's
#' D）和生态位质心偏移。高 D（~1）和小质心偏移表明生态位保守、模型可转移；低 D 加
#' 大偏移表明生态位转移。
#'
#' @param native,invaded 分布点的 SpatVector 或 2 列矩阵。
#' @param env 共享环境预测变量的 SpatRaster。
#' @param nbins 整数。密度估计的直方图箱数。
#'
#' @return 一个列表，含 `per_axis_D`（每个 PCA 轴的 Schoener's D）、`mean_D`（跨轴
#'   均值）和 `centroid_shift`（两生态位质心在 PCA 空间里的欧氏距离）。
#' @export
niche_shift <- function(native, invaded, env, nbins = 50) {
  n_env <- .extract_at(env, native)
  i_env <- .extract_at(env, invaded)
  if (nrow(n_env) < 5 || nrow(i_env) < 5) {
    stop("Need at least 5 complete occurrences per range.")
  }

  # 在合并环境上做共享 PCA。先丢零方差列（prcomp(scale=TRUE) 对它们会失败）。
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

  # 每轴的 Schoener's D（基于直方图的密度重叠）。
  per_axis_D <- vapply(seq_len(nax), function(j) {
    rng <- range(c(n_scores[, j], i_scores[, j]))
    br <- seq(rng[1], rng[2], length.out = nbins + 1)
    dn <- graphics::hist(n_scores[, j], breaks = br, plot = FALSE)$density
    di <- graphics::hist(i_scores[, j], breaks = br, plot = FALSE)$density
    1 - 0.5 * sum(abs(dn - di)) * (br[2] - br[1])
  }, numeric(1))

  # PCA 空间里的生态位质心。
  cn <- colMeans(n_scores); ci <- colMeans(i_scores)
  centroid_shift <- sqrt(sum((cn - ci)^2))

  list(per_axis_D = per_axis_D, mean_D = mean(per_axis_D),
       centroid_shift = centroid_shift)
}

#' 最小代价传播路径（廊道）
#'
#' 在阻力面上计算从引入源到敏感位点的最小代价路径，用累积代价距离加梯度回溯（栅格
#' 最小代价路径的 8 邻域近似；零依赖）。
#'
#' @param cost 阻力/代价的 SpatRaster（越高越难穿越）。
#' @param from 引入源点（SpatVector 或坐标矩阵）。
#' @param to 敏感目标点（SpatVector 或坐标矩阵）。
#' @param max_iter 整数。每条路径的最大回溯步数。
#'
#' @return 线几何的 SpatVector，每个目标一条，属性含 `from`（源索引；恒为 1——路径
#'   回溯到最近源，但对多源输入不记录具体哪个源）、`to`（目标索引）和 `cost`（累积
#'   代价）。
#' @export
spread_paths <- function(cost, from, to, max_iter = 100000) {
  if (!inherits(cost, "SpatRaster")) stop("`cost` must be a SpatRaster.")

  from_v <- if (inherits(from, "SpatVector")) from else
    terra::vect(as.matrix(from), crs = terra::crs(cost))
  to_v   <- if (inherits(to, "SpatVector")) to else
    terra::vect(as.matrix(to), crs = terra::crs(cost))

  # 从源出发的累积代价距离。用负哨兵（-1）标记源，使合法 0 代价单元【不会】被误判
  # 为源。
  cost_with_src <- cost
  from_cells <- terra::cellFromXY(cost, terra::crds(from_v))
  cost_with_src[from_cells] <- -1
  cum <- terra::costDist(cost_with_src, target = -1)

  # 8 邻域偏移。
  off <- expand.grid(dx = c(-1, 0, 1), dy = c(-1, 0, 1))
  off <- off[!(off$dx == 0 & off$dy == 0), ]
  nrow_c <- terra::nrow(cost); ncol_c <- terra::ncol(cost)

  to_cells <- terra::cellFromXY(cost, terra::crds(to_v))
  cum_v <- terra::values(cum, na.rm = FALSE)

  # 把每个目标回溯到其最近源。
  lines <- lapply(seq_along(to_cells), function(k) {
    cell <- to_cells[k]
    # 目标在 NA/越界：返回空线。
    if (is.na(cell) || cell < 1 || cell > length(cum_v) || is.na(cum_v[cell])) {
      return(terra::vect(cbind(NA, NA), type = "lines", crs = terra::crs(cost)))
    }
    path_cells <- cell
    for (iter in seq_len(max_iter)) {
      if (cum_v[cell] <= 0) break              # 到达源
      rc <- terra::rowColFromCell(cost, cell)
      nb <- cbind(rc[1] + off$dy, rc[2] + off$dx)
      ok <- nb[, 1] >= 1 & nb[, 1] <= nrow_c & nb[, 2] >= 1 & nb[, 2] <= ncol_c
      nb <- nb[ok, , drop = FALSE]
      nb_cells <- terra::cellFromRowCol(cost, nb[, 1], nb[, 2])
      nb_vals <- cum_v[nb_cells]
      nb_valid <- which(!is.na(nb_vals))
      if (length(nb_valid) == 0) break          # 无有效邻域（全 NA）
      nb_cells <- nb_cells[nb_valid]
      nb_vals <- nb_vals[nb_valid]
      best <- nb_cells[which.min(nb_vals)]
      if (length(best) == 0 || is.na(best) || best == cell) break
      if (cum_v[best] >= cum_v[cell]) break     # 无下降（平台防护）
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

#' 建立概率（Allee 效应）
#'
#' 建模一个创始种群建立的概率，纳入 Allee 效应：低于临界密度的小种群往往无法建立
#' （Gippet et al. 2025, Biological Reviews 强调的关键扩散调制过程）。建立被建模为
#' 局部繁殖体/丰度输入的饱和（sigmoid）函数。
#'
#' @param abundance 期望繁殖体压力或创始种群规模（>= 0）的 SpatRaster。
#' @param threshold 数值。Allee 阈值：建立概率达 50% 处的丰度。正值。
#' @param shape 数值。sigmoid 的陡度（越高阈值越锐利）。
#'
#' @return `[0, 1]` 内的 SpatRaster，名为 "establishment"。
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
  # Sigmoid Allee 响应：P(建立) = a^s / (a^s + threshold^s)。
  p <- abundance^shape / (abundance^shape + threshold^shape)
  names(p) <- "establishment"
  p
}

#' 入侵前沿边界
#'
#' 从二值分布图提取被占据与未被占据单元之间的边界（入侵前沿），作为线的 SpatVector。
#'
#' @param binary 二值存在图 SpatRaster（值 > 0 = 被占据）。
#'
#' @return 沿入侵前沿的线几何 SpatVector。
#' @export
invasion_front <- function(binary) {
  if (!inherits(binary, "SpatRaster")) stop("`binary` must be a SpatRaster.")
  occ <- binary > 0
  # 若没有占据单元（或全部占据），就没有前沿；as.contour 对恒定栅格会报错。返回
  # 空线向量。
  vals <- terra::values(occ, na.rm = FALSE)
  if (all(is.na(vals)) || length(unique(vals[!is.na(vals)])) < 2) {
    return(terra::vect(cbind(NA, NA), type = "lines", crs = terra::crs(binary)))
  }
  # 前沿是 0/1 边界，提取 0.5 处等值线。
  terra::as.contour(occ, levels = 0.5)
}
