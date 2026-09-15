# 空间嵌套物种分布模型（NSDM）。
#
# 借鉴 `sabinaNSDM` R 包（Jiménez-Valverde et al., Methods Ecol. Evol. 2024,
# doi:10.1111/2041-210x.14417）。粗尺度模型从大范围捕捉广域生态位；其预测随后作为
# 额外协变量提供给解析局部细节的细尺度模型。这是层级 NSDM 思想的一种务实的、
# 非贝叶斯近似。

#' 拟合一个空间嵌套物种分布模型
#'
#' 按 `sabinaNSDM` 的精神拟合两阶段模型：(1) 在聚合环境层上的粗尺度模型，和
#' (2) 一个细尺度模型，其预测变量除原细尺度层外，还包含粗模型预测（重采样到细
#' 分辨率）。
#'
#' @param occ 分布点（SpatVector 或 2 列矩阵/数据框）。
#' @param env_fine 细分辨率预测变量的 SpatRaster。
#' @param bg 背景点（或 `absence` 表示真实缺失）。
#' @param absence 可选的真实缺失点。
#' @param method 传给两个阶段的建模方法（见 [fit_sdm()]）。
#' @param coarse_fact 整数 >= 2。粗阶段的聚合因子。
#' @param ... 传给两阶段 [fit_sdm()] 的额外参数。
#'
#' @return 一个 `"spatioSDM_fit"` 对象（细阶段模型）。其 `env` 字段含额外的
#'   `.coarse_pred` 层，所以可直接 `predict()`。
#' @export
#' @examples
#' \dontrun{
#' m <- fit_nested_sdm(occ, env_fine, bg = bg, method = "glm", coarse_fact = 4)
#' suit <- predict(m, env_fine)
#' }
fit_nested_sdm <- function(occ, env_fine, bg = NULL, absence = NULL,
                           method = c("glm", "maxnet", "gbm", "gam", "randomForest"),
                           coarse_fact = 4, ...) {
  method <- match.arg(method)
  if (!inherits(env_fine, "SpatRaster")) stop("`env_fine` must be a SpatRaster.")
  if (!is.numeric(coarse_fact) || coarse_fact < 2) {
    stop("`coarse_fact` must be an integer >= 2.")
  }

  # 阶段 1：在聚合层上的粗模型。
  env_coarse <- terra::aggregate(env_fine, fact = coarse_fact, fun = "mean")
  coarse <- fit_sdm(occ, env_coarse, bg = bg, absence = absence, method = method, ...)
  coarse_pred <- predict(coarse, env_coarse)

  # 把粗预测重采样到细分辨率并作为协变量加入。
  coarse_pred_fine <- terra::resample(coarse_pred, env_fine)
  names(coarse_pred_fine) <- ".coarse_pred"
  env_aug <- c(env_fine, coarse_pred_fine)

  # 阶段 2：在原层 + 粗预测上的细模型。
  fine <- fit_sdm(occ, env_aug, bg = bg, absence = absence, method = method, ...)
  # 存储增广环境，使 `predict(m)` 无需重新提供粗预测即可工作；它已含 `.coarse_pred`。
  fine$env <- env_aug
  fine
}
