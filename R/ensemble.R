# 多模型集成投影与逐像元不确定性。
#
# megaSDM 对单一 MaxEnt 模型的重复做集成，取像元中位数；biomod2 将其泛化到多算法
# 集成并报告跨模型变异。本模块两者兼备：拟合多个算法（可选 bootstrap 重复），
# 然后投影并聚合为共识图加上不确定性层（sd、变异系数、95% 置信区间宽度）。

#' 拟合一个多模型集成
#'
#' 在相同数据上拟合多个建模方法（可选每个方法多个 bootstrap 重复），返回一个
#' 可由 [ensemble_project()] 聚合的 `spatioSDM_ensemble` 对象。
#'
#' @param occ 分布点（SpatVector 或 2 列矩阵/数据框）。
#' @param env 预测变量的 SpatRaster。
#' @param bg 背景点，或 `absence` 表示真实缺失。
#' @param absence 可选的真实缺失点。
#' @param methods 传给 [fit_sdm()] 的方法的字符向量。
#' @param nrep 整数 >= 1。每个方法的 bootstrap 重复数。当 `> 1` 时，每个重复对
#'   背景（或缺失）点有放回重采样，以产生模型多样性。
#' @param seed 可复现重复采样的整数种子。
#' @param parallel 逻辑值。若 `TRUE`，方法 x 重复的拟合通过
#'   `future.apply::future_lapply()` 并行运行，使用调用者配置的计划。
#' @param workers 可选整数。当 `parallel = TRUE` 且给了 `workers` 时，为此调用
#'   设置具有该数量的 `multisession` 计划，之后重置为 `sequential`。
#' @param ... 传给 [fit_sdm()] 的额外参数。
#'
#' @return 一个 `spatioSDM_ensemble` 对象（`spatioSDM_fit` 对象的命名列表，
#'   每个方法 x 重复一个）。
#' @export
fit_ensemble <- function(occ, env, bg = NULL, absence = NULL,
                         methods = c("glm", "gbm", "maxnet", "randomForest"),
                         nrep = 1, seed = 1, parallel = FALSE, workers = NULL,
                         ...) {
  # 以列主序枚举 (方法, 重复) 组合，使每个元素映射回稳定名字。
  combos <- expand.grid(rep = seq_len(nrep), method = methods,
                        stringsAsFactors = FALSE)

  # terra 对象是外部 C++ 指针，无法经受 future 的进程序列化；wrap() 将它们
  # 变成可移植的 R 数据。
  if (parallel) {
    env_w <- terra::wrap(env)
    occ_w <- terra::wrap(occ)
    bg_w <- if (is.null(bg)) NULL else terra::wrap(bg)
    absence_w <- if (is.null(absence)) NULL else terra::wrap(absence)
  }

  model_list <- .lapply_indexed(seq_len(nrow(combos)), function(i) {
    if (parallel) {
      env <- terra::unwrap(env_w)
      occ <- terra::unwrap(occ_w)
      bg <- if (is.null(bg_w)) NULL else terra::unwrap(bg_w)
      absence <- if (is.null(absence_w)) NULL else terra::unwrap(absence_w)
    }

    m <- combos$method[i]
    r <- combos$rep[i]
    nm <- if (nrep > 1) paste0(m, "_rep", r) else m

    bg_r <- bg; absence_r <- absence
    if (nrep > 1) {
      if (!is.null(bg)) {
        bg_r <- .resample_points(bg, seed + i)
      } else if (!is.null(absence)) {
        absence_r <- .resample_points(absence, seed + i)
      }
    }

    mod <- fit_sdm(occ, env, bg = bg_r, absence = absence_r,
                   method = m, ...)
    # wrap 内嵌的 env 栅格，使 fit 对象能经受进程传输。
    if (parallel) mod$env <- terra::wrap(mod$env)
    list(name = nm, model = mod)
  }, parallel = parallel, workers = workers)

  models <- lapply(model_list, `[[`, "model")
  names(models) <- vapply(model_list, `[[`, character(1), "name")
  # 在父进程中把 env 栅格 unwrap 回 SpatRaster。
  if (parallel) {
    models <- lapply(models, function(m) {
      m$env <- terra::unwrap(m$env)
      m
    })
  }
  structure(models, class = "spatioSDM_ensemble")
}

#' 投影并聚合模型集成
#'
#' 把集成里的每个模型预测到新数据上，并将预测聚合为共识图加上不确定性层。
#'
#' @param object 一个 `spatioSDM_ensemble`、一个 `spatioSDM_fit`，或
#'   `spatioSDM_fit` 对象的列表。
#' @param newdata 预测变量的 SpatRaster（返回 SpatRaster）或预测变量值的
#'   数据框/矩阵（返回数据框）。
#' @param metrics 命名要返回哪些统计量的字符向量。可取 `"median"`、`"mean"`、
#'   `"sd"`、`"cv"`（变异系数）、`"ci95"`（95% 区间宽度）、`"min"`、`"max"`。
#'
#' @return 每个指标一层的 SpatRaster，或每个指标一列的数据框。
#' @export
#' @examples
#' # 见 tests/testthat/test-ensemble.R
ensemble_project <- function(object, newdata,
                             metrics = c("median", "mean", "sd")) {
  models <- .as_model_list(object)

  if (inherits(newdata, "SpatRaster")) {
    preds <- terra::rast(lapply(models, function(m) predict(m, newdata)))
    return(.aggregate_raster(preds, metrics))
  }

  # data.frame / matrix 输入
  preds <- do.call(cbind, lapply(models, function(m) predict(m, newdata)))
  .aggregate_matrix(preds, metrics)
}

#' 从拟合的集成预测
#'
#' @param object 来自 [fit_ensemble()] 的 `spatioSDM_ensemble` 对象。
#' @param newdata 预测变量的 SpatRaster，或预测变量值的数据框/矩阵。
#' @param ... 传给 [ensemble_project()] 的参数（如 `metrics`）。
#'
#' @return 见 [ensemble_project()]。
#' @export
predict.spatioSDM_ensemble <- function(object, newdata, ...) {
  ensemble_project(object, newdata, ...)
}

# --- 内部辅助函数 ---------------------------------------------------------

.as_model_list <- function(object) {
  if (inherits(object, "spatioSDM_fit")) return(list(object))
  if (inherits(object, "spatioSDM_ensemble")) return(unclass(object))
  if (is.list(object) &&
      all(vapply(object, inherits, logical(1), "spatioSDM_fit"))) {
    return(object)
  }
  stop("`object` must be a spatioSDM_fit, spatioSDM_ensemble, or list of spatioSDM_fit objects.")
}

.resample_points <- function(x, seed) {
  set.seed(seed)
  if (inherits(x, "SpatVector")) {
    n <- nrow(x)
    return(x[sample.int(n, n, replace = TRUE), ])
  }
  m <- as.matrix(x)
  n <- nrow(m)
  m[sample.int(n, n, replace = TRUE), , drop = FALSE]
}

# 每个指标一个聚合器，作用于数值向量（一个像元的预测）。每个都对全 NA 输入做
# 防护（否则 min/max/mean 会返回 Inf/-Inf/NaN 并静默污染栅格）。
.metric_fun <- function(metric) {
  guard <- function(v, f) if (all(is.na(v))) NA_real_ else f(v)
  switch(metric,
    median = function(v) guard(v, function(v) stats::median(v, na.rm = TRUE)),
    mean   = function(v) guard(v, function(v) mean(v, na.rm = TRUE)),
    sd     = function(v) guard(v, function(v) stats::sd(v, na.rm = TRUE)),
    cv     = function(v) guard(v, function(v) {
      m <- mean(v, na.rm = TRUE)
      if (is.na(m) || m == 0) {
        NA_real_
      } else {
        stats::sd(v, na.rm = TRUE) / m
      }
    }),
    ci95   = function(v) guard(v, function(v) {
      q <- stats::quantile(v, c(0.025, 0.975), na.rm = TRUE)
      as.numeric(q[2] - q[1])
    }),
    min    = function(v) guard(v, function(v) min(v, na.rm = TRUE)),
    max    = function(v) guard(v, function(v) max(v, na.rm = TRUE)),
    stop("Unknown metric: ", metric)
  )
}

.aggregate_raster <- function(stack, metrics) {
  # terra::app 对单层栅格会失败（fun 收到标量而非向量）。直接处理单层情形。
  if (terra::nlyr(stack) == 1) {
    single <- stack[[1]]
    na_layer <- function() {
      out <- single
      terra::values(out) <- NA_real_
      out
    }
    layers <- lapply(metrics, function(met) {
      lyr <- switch(met,
        median = single,
        mean   = single,
        min    = single,
        max    = single,
        sd     = na_layer(),
        cv     = na_layer(),
        ci95   = na_layer(),
        stop("Unknown metric: ", met)
      )
      names(lyr) <- met
      lyr
    })
    return(terra::rast(layers))
  }

  layers <- lapply(metrics, function(met) {
    lyr <- terra::app(stack, .metric_fun(met))
    names(lyr) <- met
    lyr
  })
  terra::rast(layers)
}

.aggregate_matrix <- function(mat, metrics) {
  out <- lapply(metrics, function(met) {
    f <- .metric_fun(met)
    vapply(seq_len(nrow(mat)), function(i) f(mat[i, ]), numeric(1))
  })
  names(out) <- metrics
  as.data.frame(out)
}
