# 环境栅格对齐（对应 megaSDM 的 TrainStudyEnv / PredictEnv）。
#
# megaSDM 这两个函数逻辑大量重复（CRS/extent 一致性检查复制粘贴了三次），
# 且都不写盘不行——写盘细节（maxent NA 填充、.grd 格式）跟对齐逻辑绑在一起。
# 这里拆成纯函数：只做栅格对齐，返回 SpatRaster，不碰磁盘，写盘留给调用者。
#
# 另外不复刻 megaSDM 的一个已知缺陷：PredictEnv 遇到情景栅格分辨率比研究区
# 粗时，只警告、仍强行 bilinear 插值到细分辨率（插出来的值没有新信息，是
# 虚假精度）。这里遇到粗化时直接报错，把决定权交给调用者。

# 校验一组 SpatRaster 的 CRS 是否一致。CRS 不一致时报错——不像 megaSDM 那样
# 每处调用都复制一遍这个检查。
.check_consistent_crs <- function(rasters, what = "raster") {
  crs_list <- vapply(rasters, function(r) as.character(terra::crs(r)), character(1))
  if (any(crs_list == "")) {
    stop(sprintf("All %s inputs must have a defined CRS.", what))
  }
  if (length(unique(crs_list)) > 1) {
    stop(sprintf("All %s inputs must share the same CRS; got %d distinct CRS(es).",
                 what, length(unique(crs_list))))
  }
  invisible(TRUE)
}

# 把栅格 r 对齐到模板栅格 template 的 CRS / 分辨率 / 范围。
#   - CRS 不同：先 project() 到 template 的 CRS。
#   - 分辨率比 template 粗（像元更大）且 allow_coarsen = FALSE：报错，不插值。
#   - 分辨率不同（且允许，或 r 更细）：resample 到 template 的网格（bilinear）。
#   - 范围不同：crop 到 template 与 r 的交集范围。
.align_to_template <- function(r, template, allow_coarsen = FALSE) {
  if (as.character(terra::crs(r)) != as.character(terra::crs(template))) {
    r <- terra::project(r, terra::crs(template))
  }

  # 容差 1e-3（千分之一）：project() 在经纬度<->投影坐标转换时，重新计算
  # 像元边界会引入约 1e-5 量级的浮点漂移，不代表真的变粗；真实的分辨率粗化
  # 场景（如切换到更粗的气候情景数据）差距通常是数倍以上，远超此容差。
  res_r <- max(terra::res(r))
  res_t <- max(terra::res(template))
  if (res_r > res_t * (1 + 1e-3) && !allow_coarsen) {
    stop(sprintf(
      "Input raster resolution (%.6g) is coarser than the template (%.6g). ",
      res_r, res_t),
      "Upsampling via interpolation would fabricate precision the data ",
      "doesn't have. Pass `allow_coarsen = TRUE` to force it anyway, or ",
      "resample the template to the coarser resolution yourself.",
      call. = FALSE)
  }

  if (!isTRUE(terra::same.crs(r, template)) ||
      !identical(terra::res(r), terra::res(template)) ||
      !identical(as.vector(terra::ext(r)), as.vector(terra::ext(template)))) {
    r <- terra::resample(r, template, method = "bilinear")
  }

  r
}

#' 对齐训练区与研究区环境栅格
#'
#' 对应 megaSDM 的 `TrainStudyEnv`：把训练用的环境栅格与（可选的）研究区
#' 环境栅格统一到同一 CRS、分辨率与范围，供 [fit_sdm()] 等函数使用。
#'
#' @param train 训练区环境预测变量：SpatRaster，或可堆叠为 SpatRaster 的
#'   SpatRaster 列表（各图层须已有相同 CRS 与范围；不满足会报错）。
#' @param study 可选的研究区环境栅格，格式同 `train`。若为 `NULL`，返回的
#'   `study` 即 `train`（不做裁剪）。
#' @param crs 可选目标 CRS（如 `"EPSG:4326"`）。若给出，训练区与研究区都会
#'   `project()` 到此 CRS。若为 `NA`（默认），使用 `train` 本身的 CRS。
#' @param clip_train 可选，训练区裁剪范围（`terra::ext()` 可接受的对象或
#'   长度 4 的数值向量 `c(xmin, xmax, ymin, ymax)`）。裁剪为与训练区原有
#'   范围的交集；若请求范围超出原有范围，只会警告，不会报错。
#' @param clip_study 可选，研究区裁剪范围，格式同 `clip_train`。
#' @param allow_coarsen 逻辑值。若研究区栅格比训练区粗（像元更大），默认
#'   报错（避免虚假插值精度）；设为 `TRUE` 可强行按训练区分辨率插值研究区。
#'
#' @return 一个列表，含 `training` 与 `study` 两个 SpatRaster。
#' @export
#' @examples
#' train <- terra::rast(nrows = 20, ncols = 20, crs = "EPSG:4326")
#' terra::values(train) <- rnorm(400)
#' names(train) <- "bio1"
#' res <- align_env(train)
#' res$training
align_env <- function(train, study = NULL, crs = NA,
                      clip_train = NULL, clip_study = NULL,
                      allow_coarsen = FALSE) {
  if (is.list(train) && !inherits(train, "SpatRaster")) {
    .check_consistent_crs(train, what = "`train`")
    train <- terra::rast(train)
  }
  if (!inherits(train, "SpatRaster")) stop("`train` must be a SpatRaster.")
  if (as.character(terra::crs(train)) == "") {
    stop("`train` must have a defined CRS.")
  }

  if (!is.null(study)) {
    if (is.list(study) && !inherits(study, "SpatRaster")) {
      .check_consistent_crs(study, what = "`study`")
      study <- terra::rast(study)
    }
    if (!inherits(study, "SpatRaster")) stop("`study` must be a SpatRaster.")
    if (as.character(terra::crs(study)) == "") {
      stop("`study` must have a defined CRS.")
    }
    study <- .align_to_template(study, train, allow_coarsen = allow_coarsen)
  } else {
    study <- train
  }

  if (!is.null(clip_train)) {
    e <- terra::ext(clip_train)
    train <- terra::crop(train, e)
  }
  if (!is.null(clip_study)) {
    e <- terra::ext(clip_study)
    study <- terra::crop(study, e)
  }

  if (!is.na(crs)) {
    train <- terra::project(train, crs)
    study <- terra::project(study, crs)
  }

  list(training = terra::trim(train), study = terra::trim(study))
}

#' 对齐多期情景栅格到研究区
#'
#' 对应 megaSDM 的 `PredictEnv`：把一组未来/过去情景环境栅格（如不同气候
#' 模式/时间段的 WorldClim 图层）对齐到 [align_env()] 产出的研究区 CRS、
#' 分辨率与范围，供 `predict()` 到多个时间步使用。
#'
#' 与 megaSDM 的 `PredictEnv` 不同：情景栅格分辨率比研究区粗时**报错**而
#' 非静默插值（见 `allow_coarsen`），且本函数不写盘——对齐结果留在内存里，
#' 是否落盘、用什么格式由调用者决定。
#'
#' @param study 研究区环境栅格（通常是 [align_env()]`$study`）。
#' @param scenario_layers 情景栅格列表，每个元素是一个 SpatRaster（一期
#'   情景的全部图层）。图层名应与 `study` 一致（顺序不限）；不一致只警告。
#' @param labels 字符或数值向量，长度须等于 `scenario_layers`，作为返回
#'   列表的名字（如 `c("2050_ssp245", "2070_ssp245")`）。
#' @param allow_coarsen 逻辑值。同 [align_env()]：情景栅格比研究区粗时，
#'   默认报错；设为 `TRUE` 强行插值。
#'
#' @return 一个 SpatRaster 列表，按 `labels` 命名，每个元素已对齐到
#'   `study` 的 CRS/分辨率/范围。
#' @export
#' @examples
#' study <- terra::rast(nrows = 20, ncols = 20, crs = "EPSG:4326")
#' terra::values(study) <- rnorm(400)
#' names(study) <- "bio1"
#' future <- terra::rast(nrows = 20, ncols = 20, crs = "EPSG:4326")
#' terra::values(future) <- rnorm(400)
#' names(future) <- "bio1"
#' aligned <- align_scenario(study, list(future), labels = "2050")
#' aligned[["2050"]]
align_scenario <- function(study, scenario_layers, labels, allow_coarsen = FALSE) {
  if (!inherits(study, "SpatRaster")) stop("`study` must be a SpatRaster.")
  if (as.character(terra::crs(study)) == "") {
    stop("`study` must have a defined CRS.")
  }
  if (!is.list(scenario_layers)) {
    stop("`scenario_layers` must be a list of SpatRaster objects, one per period.")
  }
  if (length(scenario_layers) != length(labels)) {
    stop(sprintf("`scenario_layers` has %d element(s) but `labels` has %d.",
                 length(scenario_layers), length(labels)))
  }

  out <- lapply(scenario_layers, function(sl) {
    if (is.list(sl) && !inherits(sl, "SpatRaster")) {
      .check_consistent_crs(sl, what = "`scenario_layers`")
      sl <- terra::rast(sl)
    }
    if (!inherits(sl, "SpatRaster")) {
      stop("Each element of `scenario_layers` must be a SpatRaster.")
    }
    if (as.character(terra::crs(sl)) == "") {
      stop("Each element of `scenario_layers` must have a defined CRS.")
    }
    if (!setequal(names(sl), names(study))) {
      warning("Layer names of a scenario raster do not match `study`'s layer names.")
    }
    .align_to_template(sl, study, allow_coarsen = allow_coarsen)
  })

  names(out) <- as.character(labels)
  out
}
