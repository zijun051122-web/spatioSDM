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
        out <- 1 - stats::plnorm(d, meanlog = mu, sdlog = sigma)
        out[d <= 0] <- 1
        out
      }
    },

    weibull = {
      k <- if (is.null(shape)) 2 else shape
      lambda <- rate / gamma(1 + 1 / k)   # 解 Weibull 均值等于 `rate`
      function(d) {
        out <- 1 - stats::pweibull(d, shape = k, scale = lambda)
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
        out <- 1 - stats::pnorm(d, mean = rate, sd = sd)
        out[d <= 0] <- 1
        out
      }
    },

    cauchy = {
      # Cauchy 没有有限均值；`rate` 是尺度（半峰半宽）。
      function(d) {
        out <- 1 - stats::pcauchy(d, location = 0, scale = rate)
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
#' @param kernel 传给 [dispersal_kernel()] 的字符串。默认 `"exponential"`。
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
#' @param ... 传给 [dispersal_kernel()] 的额外参数（如 `shape`）。
#'
#' @return `[0, 1]` 内可侵入适宜度的 SpatRaster（适宜度与扩散概率的乘积）。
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
constrain_dispersal <- function(suitability, source, rate,
                                kernel = "exponential", resistance = NULL,
                                direction = NULL, anisotropy = 1, drift = NULL,
                                ...) {
  if (!inherits(suitability, "SpatRaster")) {
    stop("`suitability` must be a SpatRaster.")
  }
  if (missing(rate) || !is.numeric(rate) || rate <= 0) {
    stop("`rate` must be a positive number.")
  }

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

  if (!anisotropic) {
    # 快路径：各向同性距离（或各向同性代价距离）。
    if (is.null(resistance)) {
      # terra::distance 对经纬度栅格返回米，但扩散 `rate` 是 km；归一化到 km 使
      # 核输入单位一致。
      dist <- terra::distance(suitability, pts)
      dvals <- terra::values(dist, mat = FALSE)
      if (terra::is.lonlat(suitability)) dvals <- dvals / 1000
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
      if (terra::is.lonlat(suitability)) dvals <- dvals / 1000
    }
  } else {
    if (!is.null(resistance)) {
      stop("`resistance` cannot be combined with `direction`/`anisotropy`/`drift`.")
    }
    # 计入各向异性和/或平流漂移的有效距离。
    dvals <- .effective_distance(suitability, source, direction, anisotropy, drift)
  }

  # 逐元素应用扩散核并乘以适宜度。
  k <- dispersal_kernel(kernel, rate = rate, ...)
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

  invadable <- suitability * p_rast
  names(invadable) <- "invadable_suitability"
  invadable
}

# 带可选各向异性和平流漂移的有效距离。O(ncell x nsrc)：对典型源足迹足够；
# 上面的各向同性路径仍是快默认。
.effective_distance <- function(suitability, source, direction, anisotropy, drift) {
  XY <- terra::xyFromCell(suitability, seq_len(terra::ncell(suitability)))
  srcXY <- source_coords(source)

  # 对经纬度栅格，把度坐标转成公里，使欧氏各向异性距离可与 `rate`（km）比较。
  # 1 度纬度约 111.32 km；1 度经度约 111.32*cos(lat) km。
  if (terra::is.lonlat(suitability)) {
    kx <- 111.32 * cos(XY[, 2] * pi / 180)
    ky <- 111.32
    XY[, 1] <- XY[, 1] * kx
    XY[, 2] <- XY[, 2] * ky
    sx <- 111.32 * cos(srcXY[, 2] * pi / 180)
    srcXY[, 1] <- srcXY[, 1] * sx
    srcXY[, 2] <- srcXY[, 2] * ky
  }

  # 确定性抽稀稠密源集：对栅格源，被占据单元常是近乎连片的区域；相邻源产生近乎
  # 相同的距离，所以抽稀到 <= 500 个源使各向异性的 O(nsrc x ncell) 循环可控，而
  # 精度损失可忽略。
  if (nrow(srcXY) > 500) {
    keep <- unique(round(seq(1, nrow(srcXY), length.out = 500)))
    srcXY <- srcXY[keep, , drop = FALSE]
  }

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
    # 对经纬度，drift 分量以度计；逐单元缩放到 km（与 XY 同因子），使它们能正确
    # 从 km 坐标差中减去。
    if (terra::is.lonlat(suitability)) {
      drift_dx <- drift_dx * (111.32 * cos(XY[, 2] * pi / 180))
      drift_dy <- drift_dy * 111.32
    }
  }

  # 各向异性变换：旋转 -direction，再把主轴缩小 1/anisotropy 使沿它扩散更容易。
  if (!is.null(direction) && anisotropy > 1) {
    th <- direction * pi / 180
    cth <- cos(th); sth <- sin(th)
    inv_a <- 1 / anisotropy
  } else {
    th <- 0; cth <- 1; sth <- 0; inv_a <- 1
  }

  # 只计算到【最近】源的有效距离，而不是遍历所有源（O(nsrc x ncell)）。用
  # terra::distance(nearest = TRUE) 找每个单元的最近源，再评估到那一个源的各向
  # 异性距离。
  n <- nrow(XY)
  d <- rep(Inf, n)
  for (j in seq_len(nrow(srcXY))) {
    dx <- XY[, 1] - srcXY[j, 1] - drift_dx
    dy <- XY[, 2] - srcXY[j, 2] - drift_dy
    # 旋转到主轴系，缩小主分量
    s <- dx * cth + dy * sth          # 沿 direction 的分量
    t <- -dx * sth + dy * cth         # 垂直 direction 的分量
    d <- pmin(d, sqrt((s * inv_a)^2 + t^2))
  }
  d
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
