# 尺度感知的扩散饱和诊断（Stage 1）。
#
# 动机：在动态 SDM 中，同一个扩散率（rate）是否真正产生空间约束，取决于
# `rate × elapsed` 与「未来新增定殖候选的空间结构」之间的尺度关系。红火蚁案例中
# 12 与 26.5 km/年 得到几乎相同的二值分布，正是因为两者的可达尺度都远超候选到源
# 的距离；只有 2 km/年 真正起约束。本模块把这一「案例观察」形式化为可复现的诊断。
#
# 统一用公里比较栅格上的距离与年度核。
.distance_km_raster <- function(template, occupied_bin) {
  v <- terra::values(occupied_bin, mat = FALSE)
  cells <- which(v > 0)
  if (!length(cells)) return(terra::setValues(terra::rast(template), Inf))
  pts <- terra::vect(terra::xyFromCell(occupied_bin, cells), crs = terra::crs(template))
  terra::distance(template, pts, unit = "km", method = "haversine")
}

# 基于 F50 的透明分类（阈值是【临时】的，需经合成实验校准，见本文件末尾说明）。
.classify_limitation <- function(F50) {
  if (is.na(F50)) return(NA_character_)
  if (F50 >= 1)    return("binary saturated")
  if (F50 >= 0.95) return("near saturation")
  if (F50 >= 0.75) return("weakly limited")
  if (F50 >= 0.25) return("partially limited")
  "strongly limited"
}

#' 尺度感知的扩散饱和诊断
#'
#' 量化「当前扩散率在给定空间结构下是否真的构成约束」。诊断只针对**真正需要新定殖的
#' 候选像元**：未来适生、但当前尚未占据的区域
#' `C = S_future \ O_current`。对每个候选像元计算到最近当前占据像元的距离（km），
#' 以及按 megaSDM 兼容扩散模型的到达概率 `P(D >= d)`，据此给出饱和指标。
#'
#' 与「直接跑多个扩散率做敏感性分析」的区别：本函数把结果压缩成**尺度比值**与
#' **可达比例**两个不依赖具体研究区大小的量，可直接跨物种、跨区域、跨时间尺度比较，
#' 并区分 **binary saturation**（二值结果不再变化）与 **probability saturation**
#' （二值相同但概率面仍有差异）。
#'
#' 支持 exponential / gamma / weibull / log-normal / shared-rate（通过
#' [dispersal_kernel_spec()] 与 [kernel_survival()] 统一查询）。`kernel = "exponential"`
#' 时与 megaSDM 官方多年 Gamma 累计严格一致。
#'
#' @param current 当前时间已占据（或可达）区域的 SpatRaster（值 > 0 即占据），或
#'   SpatVector / 2 列坐标矩阵。会与 `future` 对齐到同一网格。
#' @param future 下一时间点**连续**栖息地适宜度的 SpatRaster（单层或首层）。
#' @param rate 数值。**年均**扩散距离 `E[D_annual]`（km/年）。与地图尺度一致。
#'   传入 `spec` 时可省略。
#' @param elapsed_years 数值。从 `current` 到 `future` 的间隔年数（>= 1）。
#' @param kernel 字符串。`"exponential"` / `"gamma"` / `"weibull"` / `"log-normal"` / `"shared-rate"`。
#'   非 exponential 核需相应给出 `shape`（gamma/weibull/shared-rate）或 `sigma`（log-normal）。
#' @param suitability_threshold 数值。把 `future` 二值化的阈值：`future >= 该值`
#'   视为适生。默认 0.5。
#' @param reach_probabilities 数值向量。需要报告的到达概率档位，默认
#'   `c(0.1, 0.5, 0.9)`，对应输出 `d10`（仅 10% 可达的远分位）、`d50`、`d90`
#'   （90% 可达的近分位）。注意方向：`d10 > d50 > d90`。
#' @param classify 逻辑值。是否返回基于 `F50` 的解释性标签（阈值临时，见
#'   [dispersal_diagnostics()] 说明）。默认 `TRUE`。
#' @param spec 可选的 [dispersal_kernel_spec()] 对象。给定后忽略 `rate`/`kernel`/`shape`/`sigma`。
#' @param shape,sigma 传给 [dispersal_kernel_spec()] 的尾部形状参数
#'   （gamma/weibull/shared-rate 用 `shape`，log-normal 用 `sigma`）。
#'
#' @return 一个列表，含：
#'   \itemize{
#'     \item `rate`、`elapsed_years`、`kernel`：输入回显。
#'     \item `n_current`、`n_future_suitable`、`n_colonization_candidates`：像元计数。
#'     \item `candidate_distance`：候选距离（km）的 `min/q25/median/q75/q90/q95/q99/max`。
#'     \item `reach_distance`：默认 `d10/d50/d90`，满足 `P(D >= d_p) = p`。
#'     \item `candidate_reach_probability`：候选到达概率的分布
#'       `min/q25/median/q75/q90/q95/max`。
#'     \item `fraction_reachable`：默认 `p10/p50/p90`，即 `P_i >= p` 的候选占比。
#'     \item `saturation_index_q95` = `d50 / Q95(d)`；`saturation_index_max` = `d50 / max(d)`。
#'     \item `binary_saturation`：`F50 == 1` 时为 `TRUE`（固定其他条件，年率继续升高不改变二值结果）。
#'     \item `fraction_reachable_bounds`：各判定阈值下候选可达比例的数值上下界。
#'     \item `classification`：基于 `F50` 的标签（`classify = TRUE` 时）。
#'     \item `candidate_distances_km`：候选距离向量。
#'     \item `candidate_reach_probabilities`：逐候选到达概率向量。
#'     \item `candidate_distance_raster`：候选处为距离、其余 NA 的 SpatRaster。
#'   }
#' @export
#' @examples
#' # 中心一个源，前方 4 个候选像元（不同距离），尺度足够大 -> 饱和。
#' r <- terra::rast(nrows = 41, ncols = 41, xmin = 0, xmax = 410000,
#'                  ymin = 0, ymax = 410000, crs = "EPSG:3857")
#' cur <- r; terra::values(cur) <- 0
#' cur[terra::cellFromXY(cur, cbind(205000, 205000))] <- 1
#' fut <- r; terra::values(fut) <- 0
#' for (dx in c(3, 6, 12, 24)) {
#'   fut[terra::cellFromXY(fut, cbind(205000 + dx * 10000, 205000))] <- 1
#' }
#' d <- dispersal_diagnostics(cur, fut, rate = 5, elapsed_years = 50)
#' d$binary_saturation
dispersal_diagnostics <- function(current, future, rate = NULL, elapsed_years,
                                  kernel = "exponential",
                                  suitability_threshold = 0.5,
                                  reach_probabilities = c(0.1, 0.5, 0.9),
                                  classify = TRUE, spec = NULL,
                                  shape = NULL, sigma = NULL) {
  if (!inherits(future, "SpatRaster")) {
    future <- terra::rast(future)
  }
  # 统一走 kernel spec：给定 spec 直接用它；否则用 rate(=annual_mean) + kernel 构造。
  if (is.null(spec)) {
    if (is.null(rate)) stop("Provide `rate` (= annual mean distance) or a `spec`.")
    spec <- dispersal_kernel_spec(kernel, annual_mean = rate, shape = shape, sigma = sigma)
  } else {
    if (!inherits(spec, "dispersal_kernel_spec")) {
      stop("`spec` must come from dispersal_kernel_spec().")
    }
  }
  rate <- spec$annual_mean
  if (!is.numeric(elapsed_years) || length(elapsed_years) != 1 ||
      !is.finite(elapsed_years) || elapsed_years <= 0) {
    stop("`elapsed_years` must be a single positive number.")
  }
  .check_habitat_threshold(suitability_threshold)
  if (!is.numeric(reach_probabilities) || !length(reach_probabilities) ||
      any(!is.finite(reach_probabilities)) || any(reach_probabilities <= 0) ||
      any(reach_probabilities >= 1)) {
    stop("`reach_probabilities` must be numbers in (0, 1).")
  }

  future <- future[[1]]
  occ_bin <- .as_binary_raster(current, future)         # 0/1，对齐到 future 网格
  is_occ  <- terra::values(occ_bin, mat = FALSE) %in% TRUE
  is_suit <- terra::values(future, mat = FALSE) >= suitability_threshold
  is_cand <- is_suit & !is_occ
  is_cand[is.na(is_cand)] <- FALSE

  n_current <- sum(is_occ, na.rm = TRUE)
  n_future  <- sum(is_suit, na.rm = TRUE)
  n_cand    <- sum(is_cand)

  # 距离栅格（km，全网格）
  dist_km <- .distance_km_raster(future, occ_bin)

  # 候选距离与到达概率（统一走 kernel_survival，不再在这里判断分布公式）。
  dv <- terra::values(dist_km, mat = FALSE)[is_cand]
  cand_rast <- dist_km
  vv <- terra::values(dist_km, mat = FALSE); vv[!is_cand] <- NA
  terra::values(cand_rast) <- vv
  names(cand_rast) <- "candidate_distance_km"

  myk <- multi_year_kernel(.unit_kernel(spec), elapsed_years)
  empty <- n_cand == 0
  if (empty) {
    warning("No colonization candidates (future-suitable cells outside the current range).",
            call. = FALSE)
    dv <- numeric(0); Pi <- numeric(0)
  } else {
    Pi <- myk$survival_fn(dv / rate)
  }

  q <- function(x, p) if (length(x)) stats::quantile(x, p, names = FALSE) else NA_real_
  # d_p：满足 P(S_n >= d_p) = p 的距离，取自多年累计分布（exact 或 fft）。
  dq <- function(p) rate * myk$quantile(p)
  fraction <- function(p) {
    if (empty) return(NA_real_)
    cutoff <- myk$quantile(p)
    if (cutoff == 0) mean(dv == 0) else mean(dv / cutoff <= rate)
  }

  rp <- reach_probabilities
  reach_distance <- stats::setNames(lapply(rp, dq), paste0("d", rp * 100))
  Fp <- stats::setNames(lapply(rp, fraction), paste0("p", rp * 100))
  # A cell whose interval straddles the gate cannot be certified at this grid size.
  limits <- if (empty || myk$method == "exact") NULL else myk$survival_bounds(dv / rate)
  fraction_bounds <- do.call(rbind, lapply(rp, function(p) {
    if (is.null(limits)) {
      f <- fraction(p)
      return(data.frame(threshold = p, lower = f, upper = f, unresolved = 0L))
    }
    data.frame(threshold = p, lower = mean(limits[, 1] >= p), upper = mean(limits[, 2] >= p),
               unresolved = sum(limits[, 1] < p & limits[, 2] >= p))
  }))

  d50 <- dq(0.5)
  si95 <- if (empty) NA_real_ else d50 / q(dv, 0.95)
  simax <- if (empty) NA_real_ else d50 / max(dv)
  F50 <- fraction(0.5)

  out <- list(
    rate = rate,
    elapsed_years = elapsed_years,
    kernel = spec$kernel,
    spec = spec,
    multi_year_method = myk$method,

    n_current = n_current,
    n_future_suitable = n_future,
    n_colonization_candidates = n_cand,

    candidate_distance = list(
      min = q(dv, 0), q25 = q(dv, 0.25), median = q(dv, 0.5), q75 = q(dv, 0.75),
      q90 = q(dv, 0.90), q95 = q(dv, 0.95), q99 = q(dv, 0.99), max = if (empty) NA_real_ else max(dv)
    ),
    reach_distance = reach_distance,
    candidate_reach_probability = list(
      min = q(Pi, 0), q25 = q(Pi, 0.25), median = q(Pi, 0.5), q75 = q(Pi, 0.75),
      q90 = q(Pi, 0.90), q95 = q(Pi, 0.95), max = if (empty) NA_real_ else max(Pi)
    ),
    fraction_reachable = Fp,
    fraction_reachable_bounds = fraction_bounds,

    saturation_index_q95 = si95,
    saturation_index_max = simax,

    binary_saturation = if (empty) NA else (F50 == 1),
    classification = if (classify) .classify_limitation(F50) else NA_character_,

    candidate_distances_km = dv,
    candidate_reach_probabilities = Pi,
    candidate_distance_raster = cand_rast
  )
  out
}
