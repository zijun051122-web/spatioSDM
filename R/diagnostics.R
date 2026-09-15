# 受 `dismo` 包（Hijmans et al. 2017）启发的模型诊断：置换变量重要性、响应（部分
# 依赖）曲线、以及一组常见二值化阈值。与 dismo 不同，这些作用于任意 `spatioSDM_fit`
# 对象（通过其 `predict()` 方法），所以对本包每个建模后端都有效。

#' 置换变量重要性
#'
#' 通过置换每个预测变量的值并测量由此产生的 AUC 下降（`n_perm` 次随机置换的均值）来
#' 量化其贡献。值越大表示变量越重要。
#'
#' @param object 来自 [fit_sdm()] 的 `"spatioSDM_fit"` 对象。
#' @param occ 分布点（留出或训练）。
#' @param bg 背景点（或 `absence` 表示真实缺失）。
#' @param absence 可选的真实缺失点。
#' @param n_perm 整数。每变量的随机置换次数。默认 20。
#' @param seed 可复现置换的整数种子。
#' @param env 预测变量的 SpatRaster（默认用训练栅格）。
#'
#' @details
#' **算法选择对可解释性很重要。** 经验测试（红火蚁、豚草、千屈菜、白纹伊蚊）中，
#' `maxnet` 产生的重要性排序比 `randomForest` 清晰得多——后者会把重要性摊薄到强相关
#' 的预测变量上。`maxnet` 的 L1 正则化抑制冗余变量、把重要性集中到真正主导者。
#' 变量重要性分析优先用 `maxnet` 拟合的模型；仅在存在强先验理由时才用其他后端。
#'
#' @return 一个数据框，含 `variable`、`importance`（AUC 下降均值）与 `sd`（跨置换），
#'   按重要性降序排序。
#' @export
#' @examples
#' env <- terra::rast(list(x1 = terra::rast(nrows = 8, ncols = 8, vals = rnorm(64)),
#'                         x2 = terra::rast(nrows = 8, ncols = 8, vals = rnorm(64))))
#' occ <- terra::vect(cbind(x = c(1, 2, 3), y = c(1, 2, 1)))
#' bg <- terra::spatSample(terra::ext(env), 30, lonlat = FALSE)
#' # 为可解释的重要性优先用 maxnet（见 Details）。
#' m <- fit_sdm(occ, env, bg = bg, method = "maxnet")
#' variable_importance(m, occ, bg = bg, n_perm = 5, seed = 1)
variable_importance <- function(object, occ, bg = NULL, absence = NULL,
                                n_perm = 20, seed = 1, env = object$env) {
  occ_ex <- .extract_at(env, occ)
  if (!is.null(bg)) {
    bg_ex <- .extract_at(env, bg)
  } else if (!is.null(absence)) {
    bg_ex <- .extract_at(env, absence)
  } else {
    stop("Provide `bg` or `absence`.")
  }

  base_auc <- .auc(.predict_values(object, occ_ex), .predict_values(object, bg_ex))
  vn <- object$varnames
  set.seed(seed)

  imp <- lapply(vn, function(v) {
    drops <- replicate(n_perm, {
      combined <- c(occ_ex[[v]], bg_ex[[v]])
      perm <- sample(combined)
      occ_p <- occ_ex; bg_p <- bg_ex
      occ_p[[v]] <- perm[seq_len(nrow(occ_p))]
      bg_p[[v]] <- perm[(nrow(occ_p) + 1):length(perm)]
      auc_p <- .auc(.predict_values(object, occ_p), .predict_values(object, bg_p))
      base_auc - auc_p
    })
    c(importance = mean(drops), sd = stats::sd(drops))
  })

  out <- data.frame(variable = vn,
                    importance = vapply(imp, `[`, numeric(1), "importance"),
                    sd = vapply(imp, `[`, numeric(1), "sd"))
  out <- out[order(out$importance, decreasing = TRUE), ]
  rownames(out) <- NULL
  out
}

#' 响应（部分依赖）曲线
#'
#' 在一个变量范围内、其他预测变量固定在中位数处，计算预测适宜度（部分依赖曲线）。
#' 这是任意 `spatioSDM_fit` 模型的 `dismo::response()` 对应物。
#'
#' @param object 来自 [fit_sdm()] 的 `"spatioSDM_fit"` 对象。
#' @param variable 字符串。要变化的预测变量名。
#' @param env 预测变量的 SpatRaster（默认用训练栅格）。
#' @param n 整数。沿变量范围的点数。默认 50。
#'
#' @return 一个数据框，含 `value` 与 `suitability` 列。
#' @export
response_curve <- function(object, variable, env = object$env, n = 50) {
  if (!variable %in% object$varnames) {
    stop(sprintf("`variable` must be one of: %s",
                 paste(object$varnames, collapse = ", ")))
  }
  v <- terra::values(env, mat = TRUE)
  v <- v[stats::complete.cases(v), , drop = FALSE]
  if (nrow(v) == 0) stop("No complete environmental cells to compute a response curve.")
  med <- apply(v, 2, stats::median)

  rng <- range(v[, variable], na.rm = TRUE)
  if (!all(is.finite(rng))) stop("Environmental variable has no finite values.")
  grid_val <- seq(rng[1], rng[2], length.out = n)

  mat <- matrix(rep(med, n), ncol = length(med), byrow = TRUE)
  colnames(mat) <- colnames(v)
  mat[, variable] <- grid_val

  data.frame(value = grid_val,
             suitability = .predict_values(object, as.data.frame(mat)))
}

#' 常见存在/缺失阈值
#'
#' 计算几个广泛使用的、把连续适宜度预测转成二值地图的阈值（遵循 `dismo::threshold()`
#' 和 Liu et al. 2025, Divers. Distrib., doi:10.1111/ddi.70019 综述的方法）。
#'
#' @param object 来自 [fit_sdm()] 的 `"spatioSDM_fit"` 对象。
#' @param occ 分布点。
#' @param bg 背景点（或 `absence` 表示真实缺失）。
#' @param absence 可选的真实缺失点。
#' @param env 预测变量的 SpatRaster（默认用训练栅格）。
#'
#' @return 含阈值的命名数值向量：`maxTSS`（最大化 灵敏度 + 特异度 - 1）、`kappa`
#'   （最大化 Cohen's kappa）、`equal_sens_spec`（灵敏度 = 特异度）、`MTP`（最小训练
#'   存在；存在点处的最小预测值）、`LPT`（最低存在阈值，存在预测的第 10 百分位）、
#'   `sensitivity0.8` / `sensitivity0.9` / `sensitivity0.95`（给出那些灵敏度的阈值）
#'   和 `specificity0.8`（给出 0.8 特异度的阈值）。
#' @export
thresholds <- function(object, occ, bg = NULL, absence = NULL, env = object$env) {
  p <- .predict_values(object, .extract_at(env, occ))
  if (!is.null(bg)) {
    b <- .predict_values(object, .extract_at(env, bg))
  } else if (!is.null(absence)) {
    b <- .predict_values(object, .extract_at(env, absence))
  } else {
    stop("Provide `bg` or `absence`.")
  }

  cand <- sort(unique(c(p, b)))

  # 阈值上的标量统计量。
  max_tss <- -Inf; tss_t <- NA_real_
  max_kappa <- -Inf; kappa_t <- NA_real_
  eq_t <- NA_real_; eq_best <- Inf
  mtp_t <- min(p)                       # 最小训练存在（MTP）
  lpt_t <- stats::quantile(p, 0.10, names = FALSE)   # 最低存在阈值
  sens08_t <- NA_real_; sens09_t <- NA_real_; sens095_t <- NA_real_
  spec08_t <- NA_real_

  n_p <- length(p); n_b <- length(b); N <- n_p + n_b

  for (t in cand) {
    tp <- sum(p >= t); fn <- n_p - tp
    fp <- sum(b >= t); tn <- n_b - fp
    sens <- tp / n_p; spec <- tn / n_b

    tss <- sens + spec - 1
    if (tss > max_tss) {
      max_tss <- tss
      tss_t <- t
    }

    # Cohen's kappa。
    p_obs <- (tp + tn) / N
    p_exp <- ((tp + fn) * (tp + fp) + (tn + fp) * (tn + fn)) / (N * N)
    kappa <- (p_obs - p_exp) / (1 - p_exp)
    if (kappa > max_kappa) {
      max_kappa <- kappa
      kappa_t <- t
    }

    if (abs(sens - spec) < eq_best) {
      eq_best <- abs(sens - spec)
      eq_t <- t
    }

    if (sens >= 0.80) sens08_t <- t
    if (sens >= 0.90) sens09_t <- t
    if (sens >= 0.95) sens095_t <- t
    # 特异度随 t 增加（与灵敏度不同），所以记录 spec 首次达 0.80 的阈值（即最小的
    # 这样的 t），而不是最大的。
    if (spec >= 0.80 && is.na(spec08_t)) spec08_t <- t
  }

  c(maxTSS = tss_t, kappa = kappa_t, equal_sens_spec = eq_t,
    MTP = mtp_t, LPT = lpt_t,
    sensitivity0.8 = sens08_t, sensitivity0.9 = sens09_t,
    sensitivity0.95 = sens095_t, specificity0.8 = spec08_t)
}
