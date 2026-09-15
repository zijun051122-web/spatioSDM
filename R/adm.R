# 基于丰度的物种分布建模（ADM）。
#
# 借鉴 `adm` R 包（Gagné & Guisan, Methods Ecol. Evol. 2025,
# doi:10.1111/2041-210x.70074）。`fit_sdm()` 建模存在/缺失（或存在/背景），
# 而 `fit_adm()` 直接建模 *丰度*（计数）。这里建模后端限于计数分布（Poisson、
# 负二项、Poisson GAM）以保持依赖足迹小。

#' 拟合一个基于丰度的物种分布模型
#'
#' 用计数回归对物种丰度（计数）建模环境预测变量。这是 `fit_sdm()` 对丰度数据的
#' 对应物，遵循 `adm` 包（Gagné & Guisan 2025）的方法。
#'
#' @param occ 带丰度计数属性列的 SpatVector，或 3 列矩阵/数据框 `(x, y, abundance)`。
#' @param field 字符串。含丰度的 SpatVector 属性列名。当 `occ` 是矩阵/数据框时忽略
#'   （用第三列）。
#' @param env 环境预测变量的 SpatRaster。
#' @param method 字符串。`"poisson"`、`"negbin"`（经 `MASS::glm.nb()` 的负二项）或
#'   `"gam_poisson"`（经 `mgcv::gam()` 的 Poisson GAM）。
#' @param gam_k 数值。平滑项基维数（仅 `"gam_poisson"`）。
#' @param ... 传给底层模型函数的额外参数。
#'
#' @return `"spatioSDM_adm_fit"` 类对象，带 `predict()` 方法。
#' @export
#' @examples
#' env <- terra::rast(list(x1 = terra::rast(nrows = 8, ncols = 8, vals = rnorm(64))))
#' occ <- terra::vect(cbind(x = c(1, 2, 3), y = c(1, 2, 1)))
#' occ$abund <- c(2, 5, 1)
#' m <- fit_adm(occ, env, field = "abund", method = "poisson")
fit_adm <- function(occ, env, field = "abund", method = c("poisson", "negbin",
                                                          "gam_poisson"),
                    gam_k = 4, ...) {
  method <- match.arg(method)
  if (!inherits(env, "SpatRaster")) stop("`env` must be a SpatRaster.")

  prep <- .prepare_adm_data(occ, env, field)
  dat <- prep$dat
  y <- prep$abund
  fdat <- data.frame(dat, abund = y)
  varnames <- names(dat)

  model <- switch(method,
    poisson = stats::glm(abund ~ ., data = fdat, family = stats::poisson(), ...),
    negbin = {
      if (!requireNamespace("MASS", quietly = TRUE)) {
        stop("Package 'MASS' is required for method = \"negbin\".")
      }
      MASS::glm.nb(abund ~ ., data = fdat, ...)
    },
    gam_poisson = {
      if (!requireNamespace("mgcv", quietly = TRUE)) {
        stop("Package 'mgcv' is required for method = \"gam_poisson\".")
      }
      rhs <- paste0("s(", varnames, ", k = ", gam_k, ")", collapse = " + ")
      f <- stats::as.formula(paste("abund ~", rhs))
      mgcv::gam(f, data = fdat, family = stats::poisson(), ...)
    }
  )

  structure(list(model = model, method = method, varnames = varnames, env = env),
            class = "spatioSDM_adm_fit")
}

#' 从拟合的丰度模型预测
#'
#' @param object 来自 [fit_adm()] 的 `"spatioSDM_adm_fit"` 对象。
#' @param newdata 预测变量的 SpatRaster（返回预测丰度的 SpatRaster）或预测变量值的
#'   数据框/矩阵（数值向量）。
#' @param ... 忽略。
#' @return 一个 SpatRaster（名为 "abundance"）或非负预测丰度（响应尺度，即计数）的
#'   数值向量。
#' @export
predict.spatioSDM_adm_fit <- function(object, newdata, ...) {
  if (inherits(newdata, "SpatRaster")) {
    return(.predict_adm_raster(object, newdata))
  }
  .predict_adm_values(object, newdata)
}

# --- 内部辅助函数 ---------------------------------------------------------

# 从 SpatVector 或 3 列矩阵/数据框提取 (x, y, abundance)。
.prepare_adm_data <- function(occ, env, field) {
  if (inherits(occ, "SpatVector")) {
    if (!field %in% names(occ)) {
      stop(sprintf("`field` \"%s\" not found in occurrence SpatVector.", field))
    }
    crd <- terra::crds(occ)
    abund <- as.numeric(terra::values(occ)[, field])
    xy <- crd
  } else {
    m <- as.matrix(occ)
    if (ncol(m) < 3) stop("Matrix/data.frame input needs (x, y, abundance) columns.")
    xy <- m[, 1:2, drop = FALSE]
    abund <- as.numeric(m[, 3])
  }

  if (any(!is.finite(abund)) || any(abund < 0)) {
    stop("Abundance must be finite and non-negative.")
  }

  # 提取一次环境值；保留预测变量完整的行。
  pts <- terra::vect(xy, crs = terra::crs(env))
  ex <- terra::extract(env, pts, ID = FALSE)
  ok <- stats::complete.cases(ex)
  if (sum(ok) == 0) stop("No occurrences with complete environmental data.")

  list(dat = as.data.frame(ex[ok, , drop = FALSE]), abund = abund[ok])
}

.predict_adm_values <- function(object, newdata) {
  if (is.matrix(newdata)) {
    newdata <- as.data.frame(newdata)
    if (is.null(colnames(newdata)) || all(colnames(newdata) == "")) {
      colnames(newdata) <- object$varnames
    }
  } else if (!is.data.frame(newdata)) {
    newdata <- as.data.frame(newdata)
  }
  newdata <- newdata[, object$varnames, drop = FALSE]

  as.numeric(stats::predict(object$model, newdata, type = "response"))
}

.predict_adm_raster <- function(object, r) {
  v <- terra::values(r, mat = TRUE)
  if (!is.matrix(v)) v <- matrix(v, ncol = 1)
  ok <- stats::complete.cases(v)
  pred <- rep(NA_real_, nrow(v))
  pred[ok] <- .predict_adm_values(object, v[ok, , drop = FALSE])
  out <- r[[1]]
  terra::values(out) <- pred
  names(out) <- "abundance"
  out
}
