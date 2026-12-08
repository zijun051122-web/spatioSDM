# 零模型显著性检验（对应 megaSDM 的 nullAUC，Bohl et al. 2019）。
#
# megaSDM 的 nullAUC() 只产出 50 次重复的零分布 AUC 值（写成 CSV），把真实
# AUC 与该分布的比较留给用户自己做。这里把比较这一步也做完：直接返回
# p 值和百分位，同时复用 fit_sdm()/evaluate_sdm()（不重新实现建模或评估），
# 并复用 tune.R 里的 .lapply_indexed() 做可选并行（同样走 Suggests +
# requireNamespace 守卫，不升级依赖）。

#' 零模型 AUC 显著性检验
#'
#' 用随机重定位的"分布点"重复拟合同一模型（Bohl et al. 2019 方法），得到一个
#' 零分布下的 AUC 值集合，并检验真实分布点训练出的模型的 AUC 是否显著高于
#' 随机水平。presence-only 方法（如 MaxEnt/maxnet）的原始 AUC 同时依赖真实
#' 遗漏率与虚假的"背景错分率"，跨模型、跨物种直接比较原始 AUC 并不可靠
#' （Jimenez-Valverde 2012）；零模型提供了一个物种和研究区专属的比较基准。
#'
#' @param occ 真实分布点（SpatVector 或 2 列 (x, y) 坐标的矩阵/数据框）。
#' @param env 预测变量的 SpatRaster。零模型的随机点在其非缺失范围内均匀抽取。
#' @param bg 背景点（或 `absence` 表示真实缺失），传给 [fit_sdm()] 和
#'   [evaluate_sdm()]。真实模型与每次零模型重复都用同一组 `bg`/`absence`。
#' @param absence 可选的真实缺失点。
#' @param method 传给 [fit_sdm()] 的建模方法（单值）。
#' @param replicates 整数。零模型重复次数。默认 50，与 megaSDM `nullAUC()`
#'   一致。
#' @param seed 可选整数种子，用于随机点抽取的可重复性。
#' @param parallel 逻辑值。若 `TRUE`，各重复通过
#'   `future.apply::future_lapply()` 并行运行，使用调用者配置的计划。
#' @param workers 可选整数。当 `parallel = TRUE` 且给了 `workers` 时，为此调用
#'   设置具有该数量的 `multisession` 计划，之后重置为 `sequential`。
#' @param ... 传给 [fit_sdm()] 的额外参数（须与真实模型一致才能有效比较）。
#'
#' @return 一个列表，含：
#'   * `real_auc`：真实分布点训练出的模型，在 `occ`/`bg` 上的 AUC。
#'   * `null_aucs`：长度为 `replicates` 的数值向量，零模型每次重复的 AUC。
#'   * `p_value`：单侧 p 值，`mean(null_aucs >= real_auc)`——真实 AUC 有多大
#'     概率只是随机水平的偶然结果。越小越说明模型捕捉到了真实的环境信号。
#'   * `percentile`：真实 AUC 在零分布中的百分位（0-1）。
#'
#' @details 随机点抽取方式为在 `env` 的非缺失像元范围内均匀抽样，抽取数量与
#'   `occ` 相同，这与 megaSDM `nullAUC()`（无缓冲区时的分支）一致。
#'   若研究区远大于物种真实活动范围，零分布的离散度会被稀释、显著性检验会
#'   偏保守（更难显著）——这是 Bohl et al. 2019 方法本身的已知局限，不是本
#'   实现的 bug；如需更严格的零模型，应把 `env` 限制在与真实建模一致的
#'   研究区范围。
#' @export
#' @examples
#' set.seed(1)
#' env <- terra::rast(matrix(rnorm(400), 20, 20))
#' names(env) <- "x1"
#' occ <- terra::spatSample(env, 15, na.rm = TRUE, xy = TRUE, values = FALSE)
#' occ <- terra::vect(occ)
#' bg <- terra::spatSample(env, 100, na.rm = TRUE, xy = TRUE, values = FALSE)
#' bg <- terra::vect(bg)
#' res <- null_auc(occ, env, bg = bg, method = "glm", replicates = 5, seed = 1)
#' res$p_value
null_auc <- function(occ, env, bg = NULL, absence = NULL,
                     method = c("maxnet", "glm", "gam", "gbm", "randomForest"),
                     replicates = 50, seed = NULL,
                     parallel = FALSE, workers = NULL, ...) {
  method <- match.arg(method)
  if (!inherits(env, "SpatRaster")) stop("`env` must be a SpatRaster.")
  if (is.null(bg) && is.null(absence)) {
    stop("Provide `bg` (background) or `absence` (true absences).")
  }
  if (!is.numeric(replicates) || length(replicates) != 1L || replicates < 1) {
    stop("`replicates` must be a single positive integer.")
  }
  replicates <- as.integer(replicates)

  occ_v <- if (inherits(occ, "SpatVector")) occ else terra::vect(as.matrix(occ))
  n_occ <- nrow(occ_v)

  real_model <- fit_sdm(occ_v, env, bg = bg, absence = absence, method = method, ...)
  real_auc <- evaluate_sdm(real_model, occ_v, bg = bg, absence = absence)$auc

  # 并行时 wrap terra 对象以便进程安全传输（与 tune_sdm() 一致）。
  if (parallel) {
    env_w <- terra::wrap(env)
    bg_w <- if (is.null(bg)) NULL else terra::wrap(bg)
    absence_w <- if (is.null(absence)) NULL else terra::wrap(absence)
  }

  # 每次重复：在 env 非缺失范围内随机抽取与 occ 同样多的点，拟合并评估 AUC。
  # 用显式的每重复种子（而非在此函数体内一次性 set.seed）保证并行 worker
  # 之间不会重复用同一随机流；串行时行为等价于依次调用 set.seed(seed + i)。
  run_one <- function(i) {
    if (parallel) {
      env <- terra::unwrap(env_w)
      bg <- if (is.null(bg_w)) NULL else terra::unwrap(bg_w)
      absence <- if (is.null(absence_w)) NULL else terra::unwrap(absence_w)
    }
    if (!is.null(seed)) set.seed(seed + i)
    rand_pts <- terra::spatSample(env, size = n_occ, na.rm = TRUE, xy = TRUE,
                                  values = FALSE)
    rand_v <- terra::vect(rand_pts, crs = terra::crs(env))
    m <- tryCatch(
      fit_sdm(rand_v, env, bg = bg, absence = absence, method = method, ...),
      error = function(e) NULL
    )
    if (is.null(m)) return(NA_real_)
    evaluate_sdm(m, rand_v, bg = bg, absence = absence)$auc
  }

  null_aucs <- unlist(.lapply_indexed(seq_len(replicates), run_one,
                                      parallel = parallel, workers = workers))

  if (all(is.na(null_aucs))) {
    stop("All null-model replicates failed to fit; check that `env` has ",
         "enough non-missing cells for `replicates` random resamples.")
  }

  p_value <- mean(null_aucs >= real_auc, na.rm = TRUE)
  percentile <- mean(null_aucs < real_auc, na.rm = TRUE)

  list(real_auc = real_auc, null_aucs = null_aucs,
       p_value = p_value, percentile = percentile)
}
