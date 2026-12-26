# spatioSDM：可插拔扩散核与扩散约束投影
#
# 对 megaSDM 的核心升级。megaSDM 用单一指数分布（dispersalRate.R）建模扩散概率
# 随距离的变化。这里提供一族用户可选的核，包括表示罕见长距离扩散事件所需的厚尾
# 核（对数正态、Weibull），以及混合短距离与长距离分量的复合核。
# `constrain_dispersal()` 随后把核应用于连续适宜度栅格，产生"可侵入适宜度"
# （Shipley et al. 2022）。

#' 构造一个扩散核
#'
#' 返回一个距离的函数，给出每个时间单位"至少扩散这么远"的概率（扩散分布的尾 /
#' 生存函数），并归一化使核在距离 0 处取值为 1。
#'
#' @param kernel 字符串。取 `"exponential"`、`"log-normal"`、`"weibull"`、
#'   `"gamma"`、`"normal"`（别名 `"gaussian"`）、`"cauchy"`、`"composite"`（双分量
#'   指数混合）或 `"mixture"`（其他核的任意混合）之一。
#' @param rate 数值。每个时间步的平均扩散距离，单位与地图一致（如 km）。对
#'   `"cauchy"`（没有有限均值）它是尺度 / 半峰半宽。`"mixture"` 不需要。正值。
#' @param shape 数值。形状参数：`"weibull"`（默认 2）、`"gamma"`（默认 1.5）、
#'   `"log-normal"` 的对数尺度标准差（默认 0.5），或 `"normal"` 的地图单位标准差
#'   （默认 `rate/3`）。
#' @param mix_frac 数值，在 (0, 1) 内。对 `"composite"`，是短距离（指数）分量的
#'   权重。默认 0.9。
#' @param long_scale 数值 > 1。对 `"composite"`，长距离分量尺度是 `rate` 的倍数。
#'   默认 5。
#' @param components 对 `"mixture"`，分量规格的列表，每个是一个含 `kernel`（上述
#'   单核之一）、`rate`、`shape`（可选）和 `weight`（正）元素的列表。权重归一化到
#'   和为 1。例：`list(list(kernel = "exponential", rate = 5, weight = 0.7),
#'   list(kernel = "cauchy", rate = 50, weight = 0.3))`。
#'
#' @return 一个函数 `f(d)`，返回 `[0, 1]` 内的数值。返回的函数对 `d` 向量化。
#' @export
#' @examples
#' k <- dispersal_kernel("exponential", rate = 1.23)
#' k(c(0, 1, 10))
#'
#' # 厚尾混合：短距离 gamma + 长距离 cauchy。
#' m <- dispersal_kernel("mixture", components = list(
#'   list(kernel = "gamma", rate = 5, shape = 1.5, weight = 0.7),
#'   list(kernel = "cauchy", rate = 50, weight = 0.3)))
#' m(c(0, 10, 100))
dispersal_kernel <- function(kernel = c("exponential", "log-normal", "weibull",
                                        "gamma", "normal", "cauchy", "composite",
                                        "mixture"),
                             rate, shape = NULL, mix_frac = 0.9, long_scale = 5,
                             components = NULL) {
  kernel <- match.arg(kernel)

  if (kernel == "mixture") {
    return(.mixture_kernel(components))
  }

  if (!is.numeric(rate) || length(rate) != 1 || rate <= 0) {
    stop("`rate` must be a single positive number.")
  }
  if (!is.null(shape) && (!is.numeric(shape) || length(shape) != 1 || shape <= 0)) {
    stop("`shape` must be a single positive number.")
  }

  switch(kernel,
    exponential = function(d) {
      out <- exp(-d / rate)
      out[d <= 0] <- 1
      out
    },

    "log-normal" = {
      sigma <- if (is.null(shape)) 0.5 else shape
      mu <- log(rate) - sigma^2 / 2   # 均值恰为 rate
      function(d) {
        out <- stats::plnorm(d, meanlog = mu, sdlog = sigma, lower.tail = FALSE)
        out[d <= 0] <- 1
        out
      }
    },

    weibull = {
      k <- if (is.null(shape)) 2 else shape
      lambda <- rate / gamma(1 + 1 / k)   # 解 Weibull 均值等于 `rate`
      function(d) {
        out <- stats::pweibull(d, shape = k, scale = lambda, lower.tail = FALSE)
        out[d <= 0] <- 1
        out
      }
    },

    gamma = {
      k <- if (is.null(shape)) 1.5 else shape
      rate_param <- k / rate             # gamma 均值 = shape/rate = `rate`
      function(d) {
        out <- stats::pgamma(d, shape = k, rate = rate_param, lower.tail = FALSE)
        out[d <= 0] <- 1
        out
      }
    },

    normal = {
      sd <- if (is.null(shape)) rate / 3 else shape
      function(d) {
        out <- stats::pnorm(d, mean = rate, sd = sd, lower.tail = FALSE)
        out[d <= 0] <- 1
        out
      }
    },

    cauchy = {
      # Cauchy 没有有限均值；`rate` 是尺度（半峰半宽）。
      function(d) {
        out <- stats::pcauchy(d, location = 0, scale = rate, lower.tail = FALSE)
        out[d <= 0] <- 1
        out
      }
    },

    composite = {
      if (!is.numeric(mix_frac) || mix_frac <= 0 || mix_frac >= 1) {
        stop("`mix_frac` must be in (0, 1).")
      }
      function(d) {
        short <- exp(-d / rate)
        long <- exp(-d / (long_scale * rate))
        mix_frac * short + (1 - mix_frac) * long
      }
    }
  )
}

# 核的任意混合。每个分量通过递归调用 dispersal_kernel() 的单核分支构造。
.mixture_kernel <- function(components) {
  if (is.null(components) || length(components) < 1 || !is.list(components)) {
    stop("`components` must be a non-empty list for kernel = \"mixture\".")
  }
  weights <- vapply(components, function(cc) {
    w <- cc$weight %||% 1
    if (!is.numeric(w) || w < 0) stop("Component weights must be non-negative.")
    w
  }, numeric(1))
  if (sum(weights) <= 0) stop("At least one component weight must be positive.")
  weights <- weights / sum(weights)

  funs <- lapply(components, function(cc) {
    args <- list(kernel = cc$kernel, rate = cc$rate)
    if (!is.null(cc$shape)) args$shape <- cc$shape
    do.call(dispersal_kernel, args)
  })

  function(d) {
    out <- 0
    for (i in seq_along(funs)) out <- out + weights[i] * funs[[i]](d)
    out
  }
}

# NULL 合并辅助函数（base R >= 4.4 有 `%||%`；这里定义以兼容）。
`%||%` <- function(x, y) if (is.null(x)) y else x

#' 至少扩散给定距离的概率
#'
#' `dispersal_kernel()` 的薄便捷封装：在一个或多个距离处评估核。主要为下游代码
#' 的可读性提供。
#'
#' @param d 距离的数值向量（单位同 `rate`）。
#' @param ... 传给 [dispersal_kernel()] 的参数。
#' @return `[0, 1]` 内概率的数值向量。
#' @export
#' @examples
#' p_dispersal(c(0, 1, 5, 50), "exponential", rate = 10)
p_dispersal <- function(d, ...) {
  f <- dispersal_kernel(...)
  f(d)
}

# 多年「指数增量卷积」的生存函数 —— megaSDM 官方累计扩散语义的单一定义。
#
#   每年扩散距离独立同分布，均值 = rate_window / elapsed；elapsed 年的累计位移是
#   这些增量的卷积，指数增量的卷积为 Gamma，故
#       P(D >= d) = 1 - pgamma(d, shape = elapsed, rate = elapsed / rate_window)
#   其中 rate_window 是【整个窗口】的平均扩散距离（= 年率 × 年数）。
#   elapsed = 1 时退化为纯指数 exp(-d / rate_window)。
#
# constrain_dispersal() 与 dispersal_diagnostics() 都调用此函数，保证两处公式一致。
.gamma_survival <- function(d, rate_window, elapsed) {
  out <- stats::pgamma(d, shape = elapsed, rate = elapsed / rate_window,
                       lower.tail = FALSE)
  out[d <= 0] <- 1
  out
}

# 按 constrain_dispersal() 的工作单位返回相邻像元的距离（用于判断"能否迈出
# 一格"）。经纬度栅格按源所在纬度折算为公里，与 terra::distance 在该路径上
# 除以 1000 的做法一致。
.cell_size <- function(suitability, src_xy) {
  rs <- terra::res(suitability)
  if (terra::is.lonlat(suitability)) {
    # 经度的公里数随纬度收缩；纬度取源的平均纬度。
    kmx <- 111.32 * cos(mean(src_xy[, 2]) * pi / 180)
    kmy <- 111.32
    min(rs[1] * kmx, rs[2] * kmy)
  } else {
    # 投影栅格：terra::distance 返回 CRS 的线性单位，与 res() 同单位。
    min(rs[1], rs[2])
  }
}

# 约束的有效性：总适宜度中【被扩散削减掉】的占比。
#
#   efficacy = 1 - sum(suit * p) / sum(suit)      （非源区像元）
#
# 含义是"扩散约束把多少适宜栖息地变成了不可达"。它同时用上了实际的距离场与
# 适宜度分布，故不受"研究区多大"影响——这是它优于按栅格范围判断的地方：
#
#   efficacy ≈ 0  → 核太宽，几乎没削减任何栖息地，约束形同虚设
#   efficacy ≈ 1  → 核太窄，几乎全部栖息地被阻断，结果只剩源区
#   中间取值      → 约束在真正起作用
#
# 低适宜度像元在加权和中权重自然很小，故【无需人为设定"目标生境"阈值】——这
# 正是按"源到目标生境的实际距离"判断，却不必遍历目标像元的做法。
.efficacy <- function(suit_vals, p_vals, source_idx) {
  keep <- !is.na(suit_vals) & !is.na(p_vals)
  if (length(source_idx)) keep[source_idx] <- FALSE
  if (!any(keep)) return(NA_real_)
  s <- suit_vals[keep]; p <- p_vals[keep]
  tot <- sum(s)
  if (!is.finite(tot) || tot <= 0) return(NA_real_)
  1 - sum(s * p) / tot
}

# 扩散核与栅格尺度的匹配诊断。
#
# 扩散核是尺度族：只要 rate 与距离同单位，取值就正确。但 rate 与像元尺寸相差
# 数个数量级时，约束会【静默】失效——过大则核在研究区内饱和，过小则连相邻像元
# 都到不了。两种情形都不报错，只是让结果失去意义，故显式提示。
#
# 「过窄」按最朴素的判据：到达相邻像元的概率 < 0.01（连一格都迈不出去）。
# 「形同虚设」不用栅格范围作探针，而用 .efficacy() 的适宜度加权削减率：
# 以栅格范围（无论对角线还是半程）作尺度基准都不稳妥——研究区越大越不敏感，
# 且"目标生境"如何定义会直接决定结论（实测同一份数据在 76–1369 km 间摆动）。
# 而真正要回答的是"约束有没有削减掉实际的栖息地"。
#
# 实测（合成栅格 40x40、每格 10 km、单点源、适宜度全 0.5，kernel = exponential）
# 的削减率随核尺度的变化：
#
#   rate     0.5格    3格    10格    30格   100格   1000格
#   efficacy 0.9994  0.9654 0.7443  0.3888 0.1406  0.0152
#
# 单调且跨越两个数量级，可作为连续指标；低于 0.01 时约束实质上已不改变结果。
# 注意口径：本函数对 kernel = "exponential" 用的是【单步】指数核 exp(-d/rate)，
# 与 megaSDM 按年累加得到的 gamma 核（shape = 间隔年数）不是同一模型，故同一
# rate 数值下两者的约束强度不可直接比较。
.check_kernel_scale <- function(kernel_fn, cell_dist, unit_label = "map units",
                                efficacy = NA_real_) {
  # 过窄：连相邻像元都到不了。此判据最直接，优先给出。
  if (is.finite(cell_dist) && cell_dist > 0) {
    k_near <- kernel_fn(cell_dist)
    if (k_near < 0.01) {
      warning(sprintf(
        paste0("Dispersal kernel is too narrow for this grid: the probability of ",
               "reaching the nearest neighbouring cell (~%s %s) is %.3g, so the ",
               "constraint collapses to the source cells. Increase `rate` or use a ",
               "finer grid (see ?constrain_dispersal)."),
        signif(cell_dist, 3), unit_label, k_near), call. = FALSE)
      return(invisible(NULL))
    }
  }
  # 饱和：约束削减掉的栖息地太少，形同虚设。按实际适宜度与距离场判断，
  # 与栅格范围无关，故研究区大小不影响灵敏度。
  if (is.finite(efficacy) && efficacy < 0.01) {
    warning(sprintf(
      paste0("Dispersal constraint has almost no effect: it removes only %.2f%% of ",
             "the total suitability-weighted habitat, so the result is barely ",
             "constrained. `rate` is likely too large for the distances involved, or ",
             "not in the grid's units (see ?constrain_dispersal)."),
      100 * efficacy), call. = FALSE)
  }
  invisible(NULL)
}

#' 用扩散约束适宜度栅格（可侵入适宜度）
#'
#' 把连续栖息地适宜度栅格乘以从被占据源区扩散过来的概率，得到 Shipley et al.
#' (2022) 的"可侵入适宜度"。这是 megaSDM 的 `dispersalRate()` 的连续、基于核的
#' 推广：不再用固定指数，任何 [dispersal_kernel()] 的核都可使用，且可传入景观阻力
#' 层使有效距离遵循代价距离而非直线（欧氏）距离。
#'
#' @param suitability `[0, 1]` 内连续栖息地适宜度的 SpatRaster。
#' @param source 扩散起点的 SpatRaster、SpatVector 或 2 列坐标矩阵/数据框。
#'   若为栅格，值 > 0 的单元视为被占据的源。
#' @param rate 数值。每个时间步的平均扩散距离。对经纬度（EPSG:4326）栅格单位是
#'   km；对投影栅格单位是该 CRS 自身的单位（如米）。距离内部会归一化到此单位。
#'
#'   **`rate` 必须与栅格的像元尺寸处于同一量级**，否则扩散约束会静默失效：
#'   远大于像元则该核铺满整个分析范围（等于不约束），远小于像元则连相邻像元都
#'   到不了（等于只剩源区）。两种情形都不产生错误，只是结果失去意义。
#'   [constrain_dispersal()] 会在检测到这两种情形时给出警告。
#'
#'   注意本参数的粒度是**每个时间步**的平均距离，与 megaSDM 的 km/年不同：
#'   若要套用某物种的 km/年扩散率，应先乘上时间步的间隔年数。
#' @param kernel 核名称（默认指数核），或 [dispersal_kernel_spec()] 年度核规格。规格内的年均距离单位固定为 km/年，使用规格时省略速率参数。
#' @param resistance 可选的正阻力/代价值的 SpatRaster。提供时，距离是累积代价
#'   （在代价面上的"最小代价"意义下的距离变换），否则是欧氏距离。不能与
#'   `direction`/`anisotropy`/`drift` 组合。
#' @param direction 数值。可选的主扩散方向（度，0 = 东，逆时针）。与 `anisotropy`
#'   一起使核非各向同性：沿 `direction` 扩散更容易。
#' @param anisotropy 数值 >= 1。沿 `direction` 相对垂直方向的扩散尺度比。1 = 各向
#'   同性（默认）。
#' @param drift 可选的两层 SpatRaster，给出平流流场（如风或水流），图层命名为/按
#'   顺序为东向与北向分量，单位是每个时间步的地图单位。流场在计算距离前先位移
#'   每个目标单元的有效位置，以建模下游输运。
#' @param elapsed_years 扩散窗口的长度，默认一年。使用年度核规格时须为正整数。
#' @param return_probability 逻辑值。`TRUE` 时返回**原始扩散概率**栅格
#'   （`kernel(距离)`），不乘以适宜度。默认 `FALSE`，返回可侵入适宜度。
#' @param ... 传给 [dispersal_kernel()] 的额外参数（如 `shape`）。当
#'   `kernel = "exponential"` 且 `elapsed_years > 1` 时核由 Gamma 公式直接构造，
#'   故这些参数不参与该情形。
#'
#' @details
#' 年度核规格将独立、同分布的年度扩散距离相加。指数和 Gamma 核采用精确 Gamma 分布，Weibull 和对数正态核采用 FFT 数值卷积。距离和表示向外推进的距离预算。核尾概率衡量从最近源到目标的可达性，不能单独估计繁殖体落入特定像元并成功定殖的概率。字符串接口沿用原时间窗定义：指数核在多年窗口使用 Gamma 累计，其余字符串核直接采用窗口尺度。
#'
#' @return 默认 `[0, 1]` 内可侵入适宜度的 SpatRaster（适宜度与扩散概率的乘积）；
#'   `return_probability = TRUE` 时返回 `[0, 1]` 内原始扩散概率栅格。
#' @export
#' @examples
#' # 显式 CRS：无 CRS 的栅格会被 terra::is.lonlat() 判为经纬度，像元 1 单位即
#' # 被当作 1 度（约 111 km），使 rate 与像元尺度差 5 个数量级。
#' s <- terra::rast(nrows = 20, ncols = 20, xmin = 0, xmax = 20, ymin = 0, ymax = 20,
#'                  crs = "EPSG:3857")
#' terra::values(s) <- 0.5
#' src <- terra::rast(s); terra::values(src) <- 0
#' src[1, 1] <- 1
#' inv <- constrain_dispersal(s, src, rate = 5, kernel = "exponential")
#' terra::global(inv, "max", na.rm = TRUE)
#'
#' # 各向异性：东西向（direction = 0）扩散更容易。
#' inv_a <- constrain_dispersal(s, src, rate = 5, direction = 0, anisotropy = 3)
constrain_dispersal <- function(suitability, source, rate = NULL,
                                kernel = "exponential", resistance = NULL,
                                direction = NULL, anisotropy = 1, drift = NULL,
                                elapsed_years = 1, return_probability = FALSE,
                                ...) {
  step <- .project_dispersal(suitability, source, rate, kernel, resistance, direction,
                             anisotropy, drift, elapsed_years, ...)
  if (return_probability) return(step$probability)
  invadable <- step$suitability * step$probability
  names(invadable) <- "invadable_suitability"
  invadable
}

.project_dispersal <- function(suitability, source, rate, kernel, resistance = NULL,
                               direction = NULL, anisotropy = 1, drift = NULL,
                               elapsed_years = 1, ..., gate = NULL) {
  if (!inherits(suitability, "SpatRaster")) {
    stop("`suitability` must be a SpatRaster.")
  }
  use_spec <- inherits(kernel, "dispersal_kernel_spec")
  if (use_spec && (!is.null(rate) || length(list(...)))) {
    stop("The kernel specification supplies its own rate and shape; omit rate and kernel parameters.")
  }
  if (!use_spec && (!is.numeric(rate) || length(rate) != 1L || !is.finite(rate) || rate <= 0)) {
    stop("`rate` must be a single positive finite number.")
  }
  if (!is.numeric(elapsed_years) || length(elapsed_years) != 1L ||
      !is.finite(elapsed_years) || elapsed_years <= 0) {
    stop("`elapsed_years` must be a single positive finite number.")
  }
  lonlat <- terra::is.lonlat(suitability)
  km_per_unit <- if (isTRUE(lonlat)) 1 else terra::linearUnits(suitability) / 1000
  if (!is.finite(km_per_unit) || km_per_unit <= 0) stop("A grid with a known CRS is required.")

  # 防御性地把适宜度归一化到 [0, 1]（如同 megaSDM 的假设）。
  v <- terra::values(suitability, mat = FALSE)
  if (!is.null(v) && any(!is.na(v)) && (min(v, na.rm = TRUE) < 0 || max(v, na.rm = TRUE) > 1)) {
    warning("Suitability values outside [0, 1] were rescaled.")
    mn <- terra::global(suitability, "min", na.rm = TRUE)[1, 1]
    mx <- terra::global(suitability, "max", na.rm = TRUE)[1, 1]
    if (mx > mn) {
      suitability <- (suitability - mn) / (mx - mn)
    } else {
      # 恒定且超出 [0, 1] 的适宜度：钳制到有效范围。
      suitability <- terra::clamp(suitability, 0, 1, values = TRUE)
    }
  }

  anisotropic <- (!is.null(direction) && anisotropy > 1) || !is.null(drift)

  # 从每个单元到最近源单元的距离面。若源是不同 CRS 的 SpatVector，先重投影到
  # 适宜度 CRS（否则坐标会被静默重贴标签，距离出错）。
  if (inherits(source, "SpatVector") &&
      !is.na(terra::crs(source, describe = FALSE)) &&
      !terra::same.crs(source, suitability)) {
    source <- terra::project(source, terra::crs(suitability))
  }
  pts <- terra::vect(source_coords(source), crs = terra::crs(suitability))
  if (inherits(source, "SpatRaster") && !terra::same.crs(source, suitability)) {
    terra::crs(pts) <- terra::crs(source)
    pts <- terra::project(pts, terra::crs(suitability))
  }

  if (!anisotropic) {
    # 快路径：各向同性距离（或各向同性代价距离）。
    if (is.null(resistance)) {
      # terra::distance 对经纬度栅格返回米，但扩散 `rate` 是 km；归一化到 km 使
      # 核输入单位一致。
      if (identical(lonlat, FALSE) && km_per_unit == 0.001 &&
          nrow(pts) >= 128L && terra::ncell(suitability) >= 2048L &&
          requireNamespace("FNN", quietly = TRUE)) {
        # Exact Euclidean nearest neighbours in metre-based projections.
        # Keep the geodesic, cost-distance and non-metre paths unchanged.
        xy <- terra::xyFromCell(suitability, seq_len(terra::ncell(suitability)))
        dvals <- as.numeric(FNN::get.knnx(terra::crds(pts), xy, k = 1L,
                                           algorithm = "kd_tree")$nn.dist)
      } else {
        dist <- terra::distance(suitability, pts)
        dvals <- terra::values(dist, mat = FALSE)
        dvals <- dvals / (1000 * km_per_unit)
      }
    } else {
      # costDist 沿 8 邻域路径累加阻力（代价）值。用负哨兵（-1）标记源、target=-1，
      # 使阻力面上任何合法的 0 代价单元都【不会】被误判为源。
      res_src <- resistance
      src_cells <- terra::cellFromXY(resistance, terra::crds(pts))
      res_src[src_cells] <- -1
      dist <- terra::costDist(res_src, target = -1)
      dvals <- terra::values(dist, mat = FALSE)
      # costDist 在经纬度栅格上返回米（同 terra::distance）；归一化到 km 以匹配
      # 欧氏分支和 `rate`（km）。
      dvals <- dvals / (1000 * km_per_unit)
    }
  } else {
    if (!is.null(resistance)) {
      stop("`resistance` cannot be combined with `direction`/`anisotropy`/`drift`.")
    }
    # 计入各向异性和/或平流漂移的有效距离。
    dvals <- .effective_distance(suitability, pts, direction, anisotropy, drift)
  }

  reached <- NULL
  if (use_spec) {
    annual_sum <- multi_year_kernel(.unit_kernel(kernel), elapsed_years)
    k <- function(d) annual_sum$survival_fn(d * km_per_unit / kernel$annual_mean)
    if (!is.null(gate)) {
      # Comparing probabilities after a quantile round trip can lose ties.
      km <- dvals * km_per_unit
      cutoff <- if (gate == 1) 0 else annual_sum$quantile(gate)
      hit <- if (cutoff == 0) km == 0 else km / cutoff <= kernel$annual_mean
      reached <- terra::setValues(terra::rast(suitability), as.numeric(hit))
    }
  } else if (identical(kernel, "exponential") && elapsed_years > 1) {
    k <- function(d) .gamma_survival(d, rate, elapsed_years)
  } else {
    k <- dispersal_kernel(kernel, rate = rate, ...)
  }
  p <- k(dvals)

  # 尺度诊断：核相对栅格过窄、或约束削减掉的栖息地太少时，都会静默失效。
  # 后者按实际适宜度与距离场计算（.efficacy），与栅格范围无关。
  cell_sz <- .cell_size(suitability, terra::crds(pts))
  src_cells_idx <- terra::cellFromXY(suitability, terra::crds(pts))
  eff <- .efficacy(terra::values(suitability, mat = FALSE), p,
                   src_cells_idx[!is.na(src_cells_idx)])
  .check_kernel_scale(k, cell_sz,
                      if (terra::is.lonlat(suitability)) "km" else "map units",
                      efficacy = eff)

  p_rast <- suitability
  terra::values(p_rast) <- p

  names(p_rast) <- "dispersal_probability"
  list(probability = p_rast, suitability = suitability, reached = reached)
}

# 带可选各向异性和平流漂移的有效距离。O(ncell x nsrc)：对典型源足迹足够；
# 上面的各向同性路径仍是快默认。
.effective_distance <- function(suitability, source, direction, anisotropy, drift) {
  XY <- terra::xyFromCell(suitability, seq_len(terra::ncell(suitability)))
  srcXY <- source_coords(source)

  lonlat <- terra::is.lonlat(suitability)
  drift_dx <- 0; drift_dy <- 0
  if (!is.null(drift)) {
    if (!inherits(drift, "SpatRaster") || terra::nlyr(drift) < 2) {
      stop("`drift` must be a two-layer SpatRaster (eastward, northward).")
    }
    # drift 必须匹配适宜度栅格几何，否则分量向量静默错位（R 回收）导致距离出错。
    if (!terra::compareGeom(drift, suitability, stopOnError = FALSE, res = TRUE)) {
      drift <- terra::resample(drift, suitability)
    }
    dv <- terra::values(drift, mat = TRUE)
    drift_dx <- dv[, 1]; drift_dy <- dv[, 2]
    drift_dx[is.na(drift_dx)] <- 0; drift_dy[is.na(drift_dy)] <- 0

  }

  # 各向异性变换：旋转 -direction，再把主轴缩小 1/anisotropy 使沿它扩散更容易。
  if (!is.null(direction) && anisotropy > 1) {
    th <- direction * pi / 180
    cth <- cos(th); sth <- sin(th)
    inv_a <- 1 / anisotropy
  } else {
    th <- 0; cth <- 1; sth <- 0; inv_a <- 1
  }

  # 最近的欧氏源未必是最近的方向性源。仍比较所有源，复用坐标列与
  # 中点纬度的公共项，且只在选出最小平方距离后开方一次。
  x <- XY[, 1]
  y <- XY[, 2]
  if (lonlat) latitude <- y - drift_dy
  d2 <- rep(Inf, length(x))
  for (j in seq_len(nrow(srcXY))) {
    dx <- x - srcXY[j, 1]
    dy <- y - srcXY[j, 2]
    if (!is.null(drift)) {
      dx <- dx - drift_dx
      dy <- dy - drift_dy
    }
    # 旋转到主轴系，缩小主分量
    if (lonlat) {
      # Local tangent-plane approximation for directional movement, in km.
      mid_lat <- (latitude + srcXY[j, 2]) / 2
      dx <- ((dx + 180) %% 360 - 180) * 111.32 * cos(mid_lat * pi / 180)
      dy <- dy * 111.32
    }
    s <- dx * cth + dy * sth          # 沿 direction 的分量
    t <- -dx * sth + dy * cth         # 垂直 direction 的分量
    d2 <- pmin.int(d2, (s * inv_a)^2 + t^2)
  }
  sqrt(d2)
}

# 内部：从任意可接受输入提取源坐标（2 列矩阵）。
source_coords <- function(source) {
  if (inherits(source, "SpatRaster")) {
    # 值 > 0 的单元是被占据源；其余是背景。
    v <- terra::values(source, mat = FALSE)
    idx <- which(!is.na(v) & v > 0)
    if (length(idx) == 0) stop("`source` raster contains no occupied (>0) cells.")
    return(terra::xyFromCell(source, idx))
  }
  if (inherits(source, "SpatVector")) {
    return(terra::crds(source))
  }
  if (is.matrix(source) || is.data.frame(source)) {
    m <- as.matrix(source)
    if (ncol(m) < 2) stop("`source` matrix needs at least two columns (x, y).")
    return(m[, 1:2, drop = FALSE])
  }
  stop("`source` must be a SpatRaster, SpatVector, or 2-column matrix/data.frame.")
}

# 把任意受支持的源输入统一成与模板同几何的 0/1 栅格（基准年分布）。
# 矢量/矩阵按模板网格栅格化；栅格源几何不一致时 resample。
.as_binary_raster <- function(source, template) {
  template <- template[[1]]
  if (inherits(source, "SpatRaster")) {
    out <- source[[1]]
    aligned <- isTRUE(terra::compareGeom(out, template, stopOnError = FALSE,
                                         res = TRUE, crs = TRUE)) &&
      terra::ncell(out) == terra::ncell(template)
    if (!terra::same.crs(out, template)) {
      out <- terra::project(out, template, method = "near")
    } else if (!aligned) {
      out <- terra::resample(out, template, method = "near")
    }
    out <- out > 0
    names(out) <- "presence"
    return(out)
  }
  if (inherits(source, "SpatVector") &&
      !is.na(terra::crs(source, describe = FALSE)) &&
      !terra::same.crs(source, template)) {
    source <- terra::project(source, terra::crs(template))
  }
  pts <- source_coords(source)
  cells <- terra::cellFromXY(template, pts)
  cells <- cells[!is.na(cells)]
  out <- template * 0
  v <- rep(0, terra::ncell(template))
  if (length(cells)) v[unique(cells)] <- 1
  terra::values(out) <- v
  names(out) <- "presence"
  out
}

# 逐时间步的分布动态统计（对应 megaSDM 的 Results_Dispersal.csv）。
# T1notT2 = 上一步有、这一步没有（收缩）；T2notT1 = 扩张；Overlap = 保留。
.range_stats <- function(prev, cur, base_n, year) {
  # which() excludes NA/NaN; keep the old centroid order and arithmetic.
  idx <- which(terra::values(cur, mat = FALSE) > 0)
  n_cur <- length(idx)
  if (identical(prev, cur)) {
    n_prev <- overlap <- n_cur
  } else {
    occupied <- terra::values(prev, mat = FALSE) > 0
    n_prev <- sum(occupied, na.rm = TRUE)
    overlap <- sum(occupied[idx], na.rm = TRUE)
  }
  xy <- if (n_cur) terra::xyFromCell(cur, idx)
  data.frame(
    year = year,
    NumberCells = n_cur,
    CellChange = n_cur - base_n,
    T1notT2 = n_prev - overlap,
    T2notT1 = n_cur - overlap,
    Overlap = overlap,
    CentroidX = if (n_cur) mean(xy[, 1]) else NA_real_,
    CentroidY = if (n_cur) mean(xy[, 2]) else NA_real_
  )
}

#' 多时间步扩散推进（逐代传播）
#'
#' 把 [constrain_dispersal()] 的单步约束串成逐时间步推进：每一步用上一步扩散后的
#' 分布当源，按相邻时间步的间隔缩放扩散率，逐代向前投影。这是 megaSDM
#' `dispersalRate()` 的核心自动化流程（本包默认不提供——[constrain_dispersal()]
#' 只处理单步），本函数把它补上，同时保留可插拔核、景观阻力、各向异性与尺度自检。
#'
#' 与 megaSDM 的两点语义对应：
#' \itemize{
#'   \item **源逐步更新**：第一步用初始被占据区当源，之后每一步改用上一步扩散后的
#'     二值分布当源（不是固定锚点）。
#'   \item **核按相邻间隔累计**：每一步把 `rate_per_year` 与具体年增量累计到该步的
#'     间隔上。`kernel = "exponential"` 时按 megaSDM 的官方语义——**逐年指数增量
#'     卷积为 Gamma**：`1 - pgamma(d, shape = Δt, rate = Δt / (rate_per_year × Δt))`。
#'     注意这不是「指数核的 scale × Δt」（`exp(-d/(r·Δt))`），后者在 Δt > 1 时与
#'     Gamma 卷积不等价，会高估长距离可达性。
#' }
#'
#' **与 megaSDM 的兼容性**：`kernel = "exponential"` 且 `suitability_mode = "binary"`
#' 时，本函数复现 megaSDM 官方语义（逐年指数 → Gamma 累计；二值门 = 概率 × 二值适宜度
#' 于 0.5）。年度核规格按相邻时间步的实际年数调用 [multi_year_kernel()]。
#'
#' 本函数只做向前投影；回溯预测（hindcast）不在范围内，因为分布收缩与局地灭绝不受
#' 扩散限制（megaSDM 的 `dispersalRate()` NOTE 同此）。
#'
#' @param suitability SpatRaster，每个时间步一层连续栖息地适宜度（`[0, 1]`），层序与
#'   `time_steps` 对应。第一层是建模基准年。
#' @param time_steps 数值向量，`suitability` 各层对应的年份，长度等于层数，需严格递增。
#' @param source 可选。初始被占据区，等价于 megaSDM 的基准年二值图。接受 SpatRaster
#'   （值 > 0 即被占据）、SpatVector 或 2 列坐标矩阵/数据框。为 `NULL` 时用 `threshold`
#'   把 `suitability` 第一层二值化得到。
#' @param rate_per_year 数值。扩散率，单位与地图一致（经纬度栅格为 km）每年。
#'   每一步该窗内的**平均扩散距离** = `rate_per_year ×` 该步与上一步的间隔年数。
#'   **这与 [constrain_dispersal()] 的 `rate`（单步平均距离）不同**：本函数按年给率、
#'   按间隔自动累计。直接把 km/年填进 [constrain_dispersal()] 而不乘间隔，会得到不同
#'   的核宽度。**投影栅格（如 EPSG:3857）的 `rate` 以 CRS 单位计**，若按 km/年 给值，
#'   需先 ×1000 换算成米（经纬度栅格则直接用 km）。
#' @param kernel 核名称（默认指数核），或 [dispersal_kernel_spec()] 年度核规格。规格内的年均距离单位固定为 km/年，使用规格时省略速率参数。
#' @param threshold 数值。`source = NULL` 时用于把第一层适宜度二值化的阈值（见
#'   [thresholds()]）。
#' @param binary_threshold 数值。每一步把「扩散概率 × 适宜度」二值化的阈值，取值在 (0, 1]。默认 0.5，
#'   与 megaSDM 的硬编码一致（megaSDM 用 `>= 0.5`）。注意 megaSDM 里适宜度本身是用
#'   maxTSS 阈值二值化的，与这里的适宜度口径需由调用方对齐。
#' @param suitability_mode 字符串。取 `"binary"`（默认）或 `"continuous"`：
#'   \itemize{
#'     \item `"binary"`：输出二值门 = `(概率 × 该步适宜度的二值化图) >= binary_threshold`，
#'       与 megaSDM `dispersalRate()` 官方语义一致（`p × 二值适宜度 >= 0.5`）。
#'     \item `"continuous"`：**本包扩展，不等于 megaSDM 官方算法**。用
#'       `(概率 × 连续适宜度) >= binary_threshold` 得到更严格的二值图。
#'   }
#' @param maturity_years 新占据像元成为扩散源所需的年数，默认 0。初始种群视为已成熟。仅在每个给定时间步的起点检查成熟条件。等待期间适生像元可维持占据，局地消失后重新定殖会重新计时。若需要逐年更新，请提供逐年的适宜度图层。
#' @param suitability_threshold 二值模式下基准年之后的适宜度阈值，默认与
#'   `binary_threshold` 相同。可单独设为训练期估计的值。
#' @param ... 传给 [constrain_dispersal()] / [dispersal_kernel()] 的额外参数（如
#'   `resistance`、`direction`、`anisotropy`、`drift`、`shape`）。
#'
#' @return 一个列表，含：
#'   \item{binary}{SpatRaster，每时间步一层的二值分布（第一层为基准源）。}
#'   \item{invadable}{SpatRaster，每时间步一层的可侵入适宜度（不含基准年）。}
#'   \item{stats}{数据框，逐时间步的 `year`、`NumberCells`、`CellChange`、
#'     `T1notT2`（收缩）、`T2notT1`（扩张）、`Overlap`、`CentroidX`、`CentroidY`。}
#'   \item{time_steps}{输入的时间步向量。}
#' @export
#' @examples
#' r <- terra::rast(nrows = 30, ncols = 30, xmin = 0, xmax = 30, ymin = 0, ymax = 30,
#'                  crs = "EPSG:3857")
#' suit <- c(r, r, r)
#' terra::values(suit) <- 0.6
#' src <- r; terra::values(src) <- 0; src[15, 15] <- 1
#' out <- dispersal_series(suit, time_steps = c(2000, 2050, 2070),
#'                         source = src, rate_per_year = 0.1)
#' out$stats
dispersal_series <- function(suitability, time_steps, source = NULL, rate_per_year = NULL,
                             kernel = "exponential", threshold = NULL,
                             binary_threshold = 0.5,
                             suitability_mode = c("binary", "continuous"), ...,
                             maturity_years = 0, suitability_threshold = binary_threshold) {
  suitability_mode <- match.arg(suitability_mode)
  if (!missing(suitability_threshold) && suitability_mode != "binary") {
    stop("Use 'suitability_threshold' only in binary mode.")
  }
  if (!inherits(suitability, "SpatRaster")) {
    suitability <- terra::rast(suitability)
  }
  n <- terra::nlyr(suitability)
  if (n < 2) stop("`suitability` must have at least two time-step layers.")
  if (!is.numeric(time_steps) || length(time_steps) != n || any(!is.finite(time_steps))) {
    stop("`time_steps` must be numeric with one non-NA value per layer of `suitability`.")
  }
  if (any(diff(time_steps) <= 0)) {
    stop("`time_steps` must be strictly increasing (this function only projects forward).")
  }
  if (inherits(kernel, "dispersal_kernel_spec")) {
    if (!is.null(rate_per_year)) stop("Omit `rate_per_year` when using a kernel specification.")
    if (any(diff(time_steps) != floor(diff(time_steps)))) {
      stop("Annual kernel specifications require whole-year intervals.")
    }
  } else if (!is.numeric(rate_per_year) || length(rate_per_year) != 1L ||
             !is.finite(rate_per_year) || rate_per_year <= 0) {
    stop("`rate_per_year` must be a single positive finite number.")
  }
  if (!is.numeric(maturity_years) || length(maturity_years) != 1L ||
      !is.finite(maturity_years) || maturity_years < 0) {
    stop("`maturity_years` must be a single non-negative finite number.")
  }
  if (!is.numeric(binary_threshold) || length(binary_threshold) != 1L ||
      !is.finite(binary_threshold) || binary_threshold <= 0 || binary_threshold > 1) {
    stop("`binary_threshold` must be in (0, 1].")
  }
  if (suitability_mode == "binary") .check_habitat_threshold(suitability_threshold)

  # 基准源：显式给定则用它，否则用阈值把第一层适宜度二值化。
  if (is.null(source)) {
    if (is.null(threshold)) {
      stop("Provide `source`, or `threshold` to binarise the first suitability layer.")
    }
    base_bin <- binary_map(suitability[[1]], threshold) > 0
  } else {
    base_bin <- .as_binary_raster(source, suitability[[1]])
  }
  names(base_bin) <- "presence"
  base_n <- .range_stats(base_bin, base_bin, 0, time_steps[1])$NumberCells

  inv_layers <- vector("list", n - 1)
  bin_layers <- vector("list", n)
  bin_layers[[1]] <- base_bin
  stats <- .range_stats(base_bin, base_bin, base_n, time_steps[1])

  prev_bin <- base_bin
  collapsed <- base_n == 0
  if (maturity_years > 0) {
    # Baseline populations are mature. Losing a cell clears its establishment date.
    established <- ifelse(terra::values(base_bin, mat = FALSE) %in% TRUE,
                          time_steps[1] - maturity_years, NA_real_)
  }
  for (i in 2:n) {
    # 该步的间隔年数。它同时是核的累计年数（elapsed_years），窗内均值扩散距离 =
    # rate_per_year × dt。注意「指数核 scale × dt」是错误做法：指数增量逐年卷积后
    # 是 Gamma，不是放大的指数——后者在 dt > 1 时会高估长距离可达性。
    dt <- time_steps[i] - time_steps[i - 1]

    if (collapsed) {
      # 上一步已无占据像元：后续时间步不可达，填无占据并记录。
      empt <- suitability[[i]] * 0
      inv_layers[[i - 1]] <- empt
      bin_layers[[i]] <- empt
      stats <- rbind(stats, .range_stats(prev_bin, empt, base_n, time_steps[i]))
      prev_bin <- empt
      next
    }

    # 概率栅格：elapsed_years = dt 让指数核走 Gamma 累计（与 megaSDM 一致）。
    sources <- prev_bin
    have_sources <- TRUE
    if (maturity_years > 0) {
      mature <- !is.na(established) & time_steps[i - 1] - established >= maturity_years
      terra::values(sources) <- as.integer(mature)
      have_sources <- any(mature)
    }

    reached <- NULL
    if (have_sources) {
      window_rate <- if (is.null(rate_per_year)) NULL else rate_per_year * dt
      step <- .project_dispersal(suitability[[i]], sources, rate = window_rate,
                                 kernel = kernel, elapsed_years = dt, ...,
                                 gate = if (suitability_mode == "binary") binary_threshold)
      prob <- step$probability
      reached <- step$reached
    } else {
      prob <- suitability[[i]] * 0
    }
    if (maturity_years > 0) {
      # A resident population can persist without immigration.
      prob[which(!is.na(established))] <- 1
      if (!is.null(reached)) reached[which(!is.na(established))] <- 1
    }
    gate_suit <- if (suitability_mode == "binary") {
      (suitability[[i]] >= suitability_threshold) * 1
    } else {
      suitability[[i]]
    }
    bin <- if (is.null(reached)) ((prob * gate_suit) >= binary_threshold) * 1 else reached * gate_suit
    # invadable 层保留连续的「适宜度 × 概率」，供查看扩散梯度。
    if (maturity_years > 0) {
      occupied <- terra::values(bin, mat = FALSE) %in% TRUE
      established[!occupied] <- NA_real_
      established[occupied & is.na(established)] <- time_steps[i]
    }
    inv <- suitability[[i]] * prob
    inv_layers[[i - 1]] <- inv
    bin_layers[[i]] <- bin
    stats <- rbind(stats, .range_stats(prev_bin, bin, base_n, time_steps[i]))

    if (stats$NumberCells[nrow(stats)] == 0) {
      warning(sprintf(
        paste0("Dispersal collapsed at time step %s: no occupied cells remain, ",
               "so later steps cannot be reached."),
        time_steps[i]), call. = FALSE)
      collapsed <- TRUE
    }
    prev_bin <- bin
  }

  layer_names <- if (!is.null(names(suitability))) names(suitability) else
    as.character(time_steps)
  names(bin_layers) <- layer_names
  names(inv_layers) <- layer_names[-1]

  list(
    binary = terra::rast(bin_layers),
    invadable = terra::rast(inv_layers),
    stats = stats,
    time_steps = time_steps
  )
}
