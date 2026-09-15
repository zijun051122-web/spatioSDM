# 补全建模工作流的工具函数：适宜度地图二值化、并排比较拟合模型、概率校准。

#' 二值化适宜度地图
#'
#' 通过应用阈值把连续适宜度栅格转成二值存在/缺失地图（单元 `>= threshold` 变 1，
#' 否则 0）。这是扩散约束投影、时间步图和丰富度堆叠之前所需的标准操作。
#'
#' @param suitability `[0, 1]` 内连续适宜度的 SpatRaster，或 `"spatioSDM_fit"` 对象
#'   （用其预测）。
#' @param threshold 数值。二值化阈值（见 [thresholds()]）。
#' @param ... 对 `"spatioSDM_fit"` 输入，传给 `predict()` 的参数。
#'
#' @return 值 0/1 的单层 SpatRaster（名为 "presence"）。
#' @export
#' @examples
#' s <- terra::rast(nrows = 5, ncols = 5, vals = seq(0, 1, length.out = 25))
#' binary_map(s, threshold = 0.5)
binary_map <- function(suitability, threshold, ...) {
  if (inherits(suitability, "spatioSDM_fit")) {
    suitability <- predict(suitability, suitability$env, ...)
  }
  if (!inherits(suitability, "SpatRaster")) {
    stop("`suitability` must be a SpatRaster or spatioSDM_fit object.")
  }
  if (!is.numeric(threshold) || length(threshold) != 1 || is.na(threshold)) {
    stop("`threshold` must be a single number.")
  }
  out <- suitability >= threshold
  names(out) <- "presence"
  out
}

#' 并排比较拟合的 SDM
#'
#' 在相同存在/背景（或缺失）点上评估每个模型，返回按 AUC 排序的指标数据框（AUC、
#' TSS、maxTSS 阈值）。用于模型选择。
#'
#' @param models `"spatioSDM_fit"` 对象的命名列表，或 `"spatioSDM_ensemble"`。
#' @param occ 用于评估的分布点。
#' @param bg 背景点，或 `absence` 表示真实缺失。
#' @param absence 可选的真实缺失点。
#' @param env 预测变量的 SpatRaster（默认用第一个模型的）。
#'
#' @return 每模型一行、按 AUC 降序的数据框，含 `model`、`auc`、`tss`、`threshold`
#'   列。
#' @export
compare_models <- function(models, occ, bg = NULL, absence = NULL, env = NULL) {
  if (inherits(models, "spatioSDM_ensemble")) models <- unclass(models)
  if (!is.list(models) || length(models) == 0) {
    stop("`models` must be a non-empty named list of spatioSDM_fit objects.")
  }
  if (is.null(names(models)) || any(names(models) == "")) {
    names(models) <- paste0("model", seq_along(models))
  }
  env <- env %||% models[[1]]$env

  res <- lapply(seq_along(models), function(i) {
    m <- models[[i]]
    ev <- evaluate_sdm(m, occ, bg = bg, absence = absence, env = env)
    data.frame(model = names(models)[i], auc = ev$auc, tss = ev$tss,
               threshold = ev$threshold, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, res)
  out <- out[order(out$auc, decreasing = TRUE), ]
  rownames(out) <- NULL
  out
}

#' 概率校准
#'
#' 应用等渗（单调）回归把模型原始预测概率映射到观测出现频率，纠正系统性的过度或
#' 不足自信。返回一个校准后的模型对象，其余用法经 `predict()` 与原来相同。
#'
#' @param object 来自 [fit_sdm()] 的 `"spatioSDM_fit"` 对象。
#' @param occ 校准分布点（理想上留出，或子集）。
#' @param bg 背景点，或 `absence` 表示真实缺失。
#' @param absence 可选的真实缺失点。
#' @param env 预测变量的 SpatRaster（默认用训练栅格）。
#'
#' @return 带附加校准映射的 `"spatioSDM_fit"` 对象；其 `predict()` 方法返回校准后的
#'   概率。
#' @export
calibrate <- function(object, occ, bg = NULL, absence = NULL, env = object$env) {
  p <- .predict_values(object, .extract_at(env, occ))
  if (!is.null(bg)) {
    b <- .predict_values(object, .extract_at(env, bg))
  } else if (!is.null(absence)) {
    b <- .predict_values(object, .extract_at(env, absence))
  } else {
    stop("Provide `bg` or `absence` for calibration.")
  }

  raw <- c(p, b)
  y <- c(rep(1, length(p)), rep(0, length(b)))

  # 等渗回归：单调映射 raw -> 拟合频率。
  iso <- stats::isoreg(raw, y)

  # 在 *排序、去重* 的节点上构建阶跃函数查找。iso$x[iso$ord] 是排序 x；iso$yf 已
  # 对齐到该排序 x（isoreg 以排序 x 顺序返回 yf）。不要再用 ord 重新索引 yf。当输入
  # 已排序时，iso$ord 为 NULL 且 iso$x 已按排序顺序。
  xs <- if (is.null(iso$ord)) iso$x else iso$x[iso$ord]
  yf <- iso$yf
  keep <- c(TRUE, diff(xs) > 0)
  knot_x <- xs[keep]
  knot_y <- yf[keep]

  cal_fn <- function(newx) {
    idx <- findInterval(newx, knot_x)
    idx <- pmax(1, idx)
    knot_y[idx]
  }

  out <- object
  out$cal_fn <- cal_fn
  out
}
