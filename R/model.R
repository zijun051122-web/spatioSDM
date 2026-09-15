# 统一物种分布建模后端。
#
# `fit_sdm()` 用几种算法之一、在单一接口后面拟合存在/背景（或存在/缺失）SDM，
# 返回一个 `spatioSDM_fit` 对象，可以 `predict()` 到 SpatRaster 或环境值数据框上。
# 这一层在 megaSDM 里被委托给了外部 MaxEnt Java 程序；这里改为 R 原生实现，
# 提供若干可互换的算法。

#' 拟合一个物种分布模型
#'
#' 用以下几种算法之一拟合存在/背景（或存在/缺失）SDM：类 MaxEnt 弹性网络
#' （`"maxnet"`）、逻辑回归（`"glm"`）、广义加性模型（`"gam"`）、梯度提升
#' （`"gbm"`）或随机森林（`"randomForest"`）。
#'
#' @param occ 分布点：SpatVector 或 2 列 (x, y) 坐标的矩阵/数据框。
#' @param env 环境预测变量的 SpatRaster。图层名成为模型变量名，预测时必须存在
#'   （顺序不限）。
#' @param bg 背景（伪缺失）点，可接受格式同 `occ`。用于仅存在型建模；背景记录
#'   作为与存在的对照。提供 `bg` *或* `absence`，不要同时提供。
#' @param absence 可选的真实缺失点（存在/缺失建模）。
#' @param method 字符串，取 `"maxnet"`、`"glm"`、`"gam"`、`"gbm"`、
#'   `"randomForest"` 之一。
#' @param classes 字符串。`"maxnet"` 的特征类（传给 `maxnet.formula`），
#'   如 `"l"`、`"lq"`、`"lqp"`、`"lqph"`、`"lqpht"`。
#' @param regmult 数值。`"maxnet"` 的正则化乘子。
#' @param gam_k 数值。`"gam"` 平滑项的基维数 `k`（`-1` 表示用默认值）。
#' @param interaction.depth,n.trees,shrinkage 数值。`"gbm"` 超参数。
#' @param mtry 整数或 `NULL`。`"randomForest"` 的 `mtry`（NULL = 默认）。
#' @param weight 可选的观测权重数值向量，每个存在点一条，其后（若提供）每个
#'   背景/缺失点一条，按此顺序。这可用于整合不同数据类型（如以丰度或采样
#'   努力度作为权重；见 `intSDM`，McQuillan et al. 2025）。`"glm"`、`"gam"`、
#'   `"gbm"` 支持；其他方法若给权重则报错。
#' @param ... 传给底层模型函数的额外参数。
#'
#' @return 一个 `"spatioSDM_fit"` 类对象，含 `model`、`method`、`varnames`、
#'   `env` 组件，并带 `predict()` 方法。
#' @export
#' @examples
#' env <- terra::rast(list(x1 = terra::rast(nrows = 8, ncols = 8, vals = rnorm(64)),
#'                         x2 = terra::rast(nrows = 8, ncols = 8, vals = rnorm(64))))
#' occ <- terra::vect(cbind(x = c(1, 2, 3), y = c(1, 2, 1)))
#' bg <- terra::spatSample(terra::ext(env), 50, lonlat = FALSE)
#' m <- fit_sdm(occ, env, bg = bg, method = "glm")
fit_sdm <- function(occ, env, bg = NULL, absence = NULL,
                    method = c("maxnet", "glm", "gam", "gbm", "randomForest"),
                    classes = "lqph", regmult = 1, gam_k = -1,
                    interaction.depth = 1, n.trees = 500, shrinkage = 0.01,
                    mtry = NULL, weight = NULL, ...) {
  method <- match.arg(method)
  if (!inherits(env, "SpatRaster")) stop("`env` must be a SpatRaster.")

  if (!is.null(weight) && method %in% c("maxnet", "randomForest")) {
    stop(sprintf("`weight` is not supported by method = \"%s\".", method))
  }

  prep <- .prepare_data(occ, env, bg, absence, weight)
  dat <- prep$dat
  pres <- prep$pres
  wt <- prep$weight
  fdat <- data.frame(dat, pres = pres)
  varnames <- names(dat)

  actual_method <- method   # 若 maxnet 回退到 glm 则可能变化
  model <- switch(method,
    maxnet = {
      if (!requireNamespace("maxnet", quietly = TRUE)) {
        stop("Package 'maxnet' is required for method = \"maxnet\".")
      }
      f <- maxnet::maxnet.formula(pres, dat, classes = classes)
      # glmnet 的正则化路径对近线性可分（如广布种）数据可能不收敛。这里回退到
      # 逻辑 GLM 而不是崩溃，使工作流优雅降级。
      tryCatch(
        maxnet::maxnet(pres, dat, f = f, regmult = regmult, ...),
        error = function(e) {
          warning("maxnet failed (", conditionMessage(e),
                  "); falling back to logistic GLM.")
          actual_method <<- "glm"   # 超赋值，使外层局部变量更新
          stats::glm(pres ~ ., data = fdat, family = stats::binomial(),
                     weights = wt)
        }
      )
    },
    glm = stats::glm(pres ~ ., data = fdat, family = stats::binomial(),
                     weights = wt, ...),
    gam = {
      if (!requireNamespace("mgcv", quietly = TRUE)) {
        stop("Package 'mgcv' is required for method = \"gam\".")
      }
      rhs <- paste0("s(", varnames, ", k = ", gam_k, ")", collapse = " + ")
      f <- stats::as.formula(paste("pres ~", rhs))
      mgcv::gam(f, data = fdat, family = stats::binomial(), weights = wt, ...)
    },
    gbm = {
      if (!requireNamespace("gbm", quietly = TRUE)) {
        stop("Package 'gbm' is required for method = \"gbm\".")
      }
      gbm::gbm(pres ~ ., data = fdat, distribution = "bernoulli",
               weights = wt, interaction.depth = interaction.depth,
               n.trees = n.trees, shrinkage = shrinkage, verbose = FALSE, ...)
    },
    randomForest = {
      if (!requireNamespace("randomForest", quietly = TRUE)) {
        stop("Package 'randomForest' is required for method = \"randomForest\".")
      }
      if (is.null(mtry)) {
        randomForest::randomForest(as.factor(pres) ~ ., data = fdat, ...)
      } else {
        randomForest::randomForest(as.factor(pres) ~ ., data = fdat,
                                   mtry = mtry, ...)
      }
    }
  )

  structure(list(model = model, method = actual_method, varnames = varnames,
                 env = env),
            class = "spatioSDM_fit")
}

#' 从拟合的 SDM 预测
#'
#' @param object 来自 [fit_sdm()] 的 `"spatioSDM_fit"` 对象。
#' @param newdata 环境预测变量的 SpatRaster，或预测变量值的数据框/矩阵。
#'   栅格时返回 `[0, 1]` 内的适宜度栅格；数据框时返回数值向量。
#' @param ... 忽略。
#' @return 一个 SpatRaster（单层，名为 "suitability"）或数值向量。
#' @export
predict.spatioSDM_fit <- function(object, newdata, ...) {
  pred <- if (inherits(newdata, "SpatRaster")) {
    .predict_raster(object, newdata)
  } else {
    .predict_values(object, newdata)
  }
  # 若模型曾用 calibrate() 校准过，则应用概率校准。
  if (!is.null(object$cal_fn)) {
    if (inherits(pred, "SpatRaster")) {
      terra::values(pred) <- object$cal_fn(terra::values(pred, na.rm = FALSE))
    } else {
      pred <- object$cal_fn(pred)
    }
  }
  pred
}

# --- 内部辅助函数 ---------------------------------------------------------

# 从任意可接受的点输入提取 (x, y) 坐标。
.coords <- function(x) {
  if (inherits(x, "SpatVector")) return(terra::crds(x))
  m <- as.matrix(x)
  if (ncol(m) < 2) stop("Point input needs at least two columns (x, y).")
  m[, 1:2, drop = FALSE]
}

# 提取一组点处的环境值，返回完整案例数据框。将任意点输入强制转为 SpatVector
# （terra::extract 对裸矩阵会拒绝 `ID` 参数）。
.extract_at <- function(env, pts) {
  pts <- if (inherits(pts, "SpatVector")) pts else terra::vect(.coords(pts),
                                                               crs = terra::crs(env))
  ex <- terra::extract(env, pts, ID = FALSE)
  ex <- ex[stats::complete.cases(ex), , drop = FALSE]
  as.data.frame(ex)
}

# 构造模型矩阵与存在向量。
.prepare_data <- function(occ, env, bg, absence, weight = NULL) {
  occ_env <- .extract_at(env, occ)

  if (!is.null(bg)) {
    bg_env <- .extract_at(env, bg)
    dat <- rbind(occ_env, bg_env)
    pres <- c(rep(1L, nrow(occ_env)), rep(0L, nrow(bg_env)))
  } else if (!is.null(absence)) {
    abs_env <- .extract_at(env, absence)
    dat <- rbind(occ_env, abs_env)
    pres <- c(rep(1L, nrow(occ_env)), rep(0L, nrow(abs_env)))
  } else {
    stop("Provide `bg` (background) or `absence` (true absences).")
  }

  if (nrow(occ_env) == 0) stop("No occurrences with complete environmental data.")
  if (!is.null(bg) && nrow(bg_env) == 0) {
    stop("No background points with complete environmental data remain.")
  }
  if (!is.null(absence) && nrow(abs_env) == 0) {
    stop("No absence points with complete environmental data remain.")
  }

  # 观测权重：每个 `dat` 行一条（先 occ，后 bg/absence）。
  wt <- NULL
  if (!is.null(weight)) {
    if (length(weight) != nrow(dat)) {
      stop(sprintf("`weight` has length %d but %d rows of data were prepared.",
                   length(weight), nrow(dat)))
    }
    if (any(!is.finite(weight)) || any(weight < 0)) {
      stop("`weight` must be finite and non-negative.")
    }
    wt <- weight
  }

  list(dat = as.data.frame(dat), pres = pres, weight = wt)
}

# 从预测变量值的数据框/矩阵预测数值适宜度。
.predict_values <- function(object, newdata) {
  if (is.matrix(newdata)) {
    newdata <- as.data.frame(newdata)
    if (is.null(colnames(newdata)) || all(colnames(newdata) == "")) {
      colnames(newdata) <- object$varnames
    }
  } else if (!is.data.frame(newdata)) {
    newdata <- as.data.frame(newdata)
  }
  newdata <- newdata[, object$varnames, drop = FALSE]

  m <- object$model
  switch(object$method,
    maxnet = as.numeric(stats::predict(m, newdata, type = "cloglog")),
    glm    = as.numeric(stats::predict(m, newdata, type = "response")),
    gam    = as.numeric(stats::predict(m, newdata, type = "response")),
    gbm    = as.numeric(stats::predict(m, newdata, n.trees = m$n.trees,
                                       type = "response")),
    randomForest = {
      pr <- stats::predict(m, newdata, type = "prob")
      as.numeric(pr[, "1"])
    }
  )
}

# 预测到整个栅格（取值、预测、写回）。
.predict_raster <- function(object, r) {
  v <- terra::values(r, mat = TRUE)
  if (!is.matrix(v)) v <- matrix(v, ncol = 1)
  ok <- stats::complete.cases(v)
  pred <- rep(NA_real_, nrow(v))
  pred[ok] <- .predict_values(object, v[ok, , drop = FALSE])
  out <- r[[1]]
  terra::values(out) <- pred
  names(out) <- "suitability"
  out
}

# 在一组点位置处的预测适宜度（供评估使用）。
.predict_points <- function(object, pts, env) {
  ex <- .extract_at(env, pts)
  .predict_values(object, ex)
}
