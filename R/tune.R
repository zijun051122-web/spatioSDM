# 基于空间分块交叉验证的超参数调优。
#
# megaSDM 让用户手动设置 MaxEnt 参数但没有自动化调优；kuenm 提供调优但紧耦合
# MaxEnt Java 程序。这里做一个通用的网格搜索，其评估指标（AUC）在空间分块折叠
# 上计算，使选择在空间自相关下诚实。

#' 用空间分块交叉验证调优 SDM
#'
#' 网格搜索**单个**建模方法的超参数，每个组合用（通过 [spatial_block_cv()] 得到的）
#' 空间连续折叠上的交叉验证 AUC 均值评估，然后在全部数据上重拟合最优模型。
#'
#' 若要**比较多个方法**并选优，请用 [compare_models()]：本函数只接受单个
#' `method`，传入多个会报错。
#'
#' @param occ 分布点（SpatVector 或 2 列矩阵/数据框）。
#' @param env 预测变量的 SpatRaster。
#' @param bg 背景点（或 `absence` 表示真实缺失）。
#' @param absence 可选的真实缺失点。
#' @param method 传给 [fit_sdm()] 的建模方法。**单值**——调优只针对一个方法；
#'   比较多个方法请用 [compare_models()]。
#' @param k 整数 >= 2。空间折叠数。
#' @param seed 折分配的种子。
#' @param param_grid 可选的超参数组合数据框（每行一个组合，列名与 [fit_sdm()]
#'   参数同名）。若为 `NULL`，使用方法专属的默认网格。
#' @param parallel 逻辑值。若 `TRUE`，(参数 x 折叠) 的评估通过
#'   `future.apply::future_lapply()` 并行运行，使用调用者配置的计划
#'   （如 `future::plan(future::multisession)`）。
#' @param workers 可选整数。当 `parallel = TRUE` 且给了 `workers` 时，为此调用
#'   设置具有该数量的 `multisession` 计划，之后重置为 `sequential`。
#' @param ... 传给 [fit_sdm()] 的额外参数。
#'
#' @return 一个列表，含 `best_params`（数据框）、`best_model`（`"spatioSDM_fit"`，
#'   在全部数据上重拟合）与 `results`（网格加上 `auc_mean` 与 `auc_sd` 的数据框）。
#' @export
tune_sdm <- function(occ, env, bg = NULL, absence = NULL,
                     method = c("maxnet", "glm", "gam", "gbm", "randomForest"),
                     k = 5, seed = 1, param_grid = NULL,
                     parallel = FALSE, workers = NULL, ...) {
  # 本函数调优【单个】方法的超参数。传多个方法时 match.arg() 只会给出
  # "'arg' must be of length 1"，看不出该怎么做，故换成明确的提示并指向
  # 正确的函数。对其它 match.arg 错误原样抛出；不传 method 时仍按原语义
  # 取默认（"maxnet"）。
  method <- tryCatch(match.arg(method), error = function(e) {
    if (length(method) > 1L) {
      stop("`tune_sdm()` tunes the hyper-parameters of a single method, but ",
           "`method` has length ", length(method), ".\n",
           "  - To tune one method, pass a single value, e.g. method = \"maxnet\".\n",
           "  - To compare several methods, use `compare_models()` instead.",
           call. = FALSE)
    }
    stop(e)
  })
  if (is.null(param_grid)) param_grid <- .default_grid(method)

  # 无可调超参数：拟合一次并返回。
  if (is.null(param_grid) || nrow(param_grid) == 0) {
    m <- fit_sdm(occ, env, bg = bg, absence = absence, method = method, ...)
    return(list(best_params = data.frame(), best_model = m,
                results = data.frame(auc_mean = NA_real_, auc_sd = NA_real_)))
  }

  occ_v <- if (inherits(occ, "SpatVector")) occ else terra::vect(as.matrix(occ))
  folds <- spatial_block_cv(occ_v, k = k, seed = seed)
  npar <- nrow(param_grid)

  # 并行时 wrap terra 对象以便进程安全传输。
  if (parallel) {
    env_w <- terra::wrap(env)
    occ_w <- terra::wrap(occ_v)
    bg_w <- if (is.null(bg)) NULL else terra::wrap(bg)
    absence_w <- if (is.null(absence)) NULL else terra::wrap(absence)
  }

  # 每个 (参数, 折叠) 对一个交叉验证 AUC。只返回 AUC（标量），
  # 所以没有 terra 对象从 worker 中传出。
  eval_pair <- function(i, fold) {
    if (parallel) {
      env <- terra::unwrap(env_w)
      occ_v <- terra::unwrap(occ_w)
      bg <- if (is.null(bg_w)) NULL else terra::unwrap(bg_w)
      absence <- if (is.null(absence_w)) NULL else terra::unwrap(absence_w)
    }
    params <- as.list(param_grid[i, , drop = FALSE])
    tr_occ <- occ_v[folds != fold, ]
    te_occ <- occ_v[folds == fold, ]
    m <- do.call(fit_sdm, c(list(occ = tr_occ, env = env, bg = bg,
                                 absence = absence, method = method), params))
    evaluate_sdm(m, te_occ, bg = bg, absence = absence)$auc
  }

  pairs <- expand.grid(i = seq_len(npar), fold = seq_len(k))

  aucs <- .lapply_indexed(seq_len(nrow(pairs)),
                          function(idx) eval_pair(pairs$i[idx], pairs$fold[idx]),
                          parallel = parallel, workers = workers)

  # 列主序：第 j 列存放每个参数行在第 j 折上的 AUC。
  auc_mat <- matrix(unlist(aucs), nrow = npar, ncol = k)
  results <- param_grid
  results$auc_mean <- rowMeans(auc_mat, na.rm = TRUE)
  results$auc_sd <- apply(auc_mat, 1, stats::sd, na.rm = TRUE)

  if (all(is.na(results$auc_mean))) {
    stop("All cross-validation folds produced NA AUC; check that ",
         "occurrence/background points fall on valid environmental cells.")
  }
  best_idx <- which.max(results$auc_mean)
  best_params <- param_grid[best_idx, , drop = FALSE]
  best_model <- do.call(fit_sdm, c(list(occ = occ, env = env, bg = bg,
                                        absence = absence, method = method),
                                   as.list(best_params)))

  list(best_params = best_params, best_model = best_model, results = results)
}

# 内部：对索引序列做 lapply，可选通过 future 并行。定义一次，供 tune_sdm() 和
# fit_ensemble() 共享。并行时用 L'Ecuyer-CMRG（future.seed = TRUE）给 RNG 播种，
# 使结果跨 worker 可复现。
.lapply_indexed <- function(x, FUN, parallel = FALSE, workers = NULL) {
  if (!parallel) return(lapply(x, FUN))

  if (!requireNamespace("future.apply", quietly = TRUE)) {
    stop("Package 'future.apply' is required when `parallel = TRUE`.")
  }
  if (!requireNamespace("future", quietly = TRUE)) {
    stop("Package 'future' is required when `parallel = TRUE`.")
  }

  if (!is.null(workers)) {
    future::plan(future::multisession, workers = workers)
    on.exit(future::plan(future::sequential), add = TRUE)
  }

  future.apply::future_lapply(x, FUN, future.seed = TRUE)
}

# 方法专属的默认超参数网格。
.default_grid <- function(method) {
  switch(method,
    maxnet = expand.grid(regmult = c(0.5, 1, 2, 4),
                         classes = c("l", "lq", "lqp", "lqph"),
                         stringsAsFactors = FALSE),
    glm = NULL,
    gam = expand.grid(gam_k = c(4, 8, 16)),
    gbm = expand.grid(interaction.depth = c(1, 3),
                      n.trees = c(100, 500),
                      shrinkage = c(0.01, 0.001)),
    randomForest = expand.grid(mtry = c(2, 4, 8)),
    NULL
  )
}
