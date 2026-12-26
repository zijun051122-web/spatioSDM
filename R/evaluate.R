# 模型评估：AUC 与 TSS，零依赖（基于秩的 AUC，基于阈值的 TSS）。供 tune_sdm()
# 做交叉验证选择使用，也可通过 evaluate_sdm() 独立使用。

# 用 Mann-Whitney U / 秩公式计算 ROC 曲线下面积。
.auc <- function(pres_pred, bg_pred) {
  n1 <- length(pres_pred); n0 <- length(bg_pred)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  r <- rank(c(pres_pred, bg_pred))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# 最大化 灵敏度 + 特异度 - 1（maxTSS）的阈值。
.max_tss_threshold <- function(pres_pred, bg_pred) {
  n <- length(pres_pred)
  m <- length(bg_pred)
  if (!n || !m) return(NA_real_)
  x <- c(pres_pred, bg_pred)
  if (anyNA(x)) stop("Missing prediction in threshold search.")
  i <- order(x, method = "radix")
  # Use counts strictly below each distinct score. Ascending order and
  # which.max keep the original smallest-cutoff tie break, including ties at 0.
  below <- which(!duplicated(x[i])) - 1L
  pos <- c(0, cumsum(i <= n))[below + 1L]
  score <- (n - pos) / n + (below - pos) / m - 1
  unname(x[i[below[which.max(score)] + 1L]])
}

#' 在留出点上评估拟合的 SDM
#'
#' 计算拟合模型在一组存在与背景/缺失点上的 ROC 曲线下面积（AUC）和真实技巧
#' 统计量（TSS，在 maxTSS 阈值处）。
#'
#' @param object 来自 [fit_sdm()] 的 `"spatioSDM_fit"` 对象。
#' @param occ 要评估的存在点（通常是留出点）。
#' @param bg 背景点，或 `absence` 表示真实缺失。
#' @param absence 可选的真实缺失点。
#' @param env 预测变量的 SpatRaster（默认用训练栅格）。
#'
#' @return 一个命名列表，含 `auc`、`tss`、`threshold`（maxTSS 阈值）、
#'   `n_pres` 与 `n_bg`。
#' @export
evaluate_sdm <- function(object, occ, bg = NULL, absence = NULL, env = object$env) {
  occ_pred <- .predict_points(object, occ, env)
  if (!is.null(bg)) {
    bg_pred <- .predict_points(object, bg, env)
  } else if (!is.null(absence)) {
    bg_pred <- .predict_points(object, absence, env)
  } else {
    stop("Provide `bg` or `absence` to evaluate against.")
  }

  auc_val <- .auc(occ_pred, bg_pred)
  thr <- .max_tss_threshold(occ_pred, bg_pred)
  sens <- mean(occ_pred >= thr)
  spec <- mean(bg_pred < thr)

  list(auc = auc_val, tss = sens + spec - 1, threshold = thr,
       n_pres = length(occ_pred), n_bg = length(bg_pred))
}
