# 物种丰富度堆叠（megaSDM 的 createRichnessMaps()）。
#
# 丰富度地图由阈值化二值 SDM 求和得到。megaSDM 也比较扩散约束 vs 无约束丰富度；
# 这里把该差异作为一等函数（`richness_diff`）提供，并让堆叠器接受 SpatRaster 集合
# 或栅格目录。

#' 把二值 SDM 堆叠成物种丰富度地图
#'
#' 跨物种（若提供 `group` 因子，则在每组内）对二值存在/缺失栅格求和，得到逐像元
#' 物种丰富度。
#'
#' @param maps 一个 SpatRaster，其图层为物种（值 0/1，`> 0` 计为存在），或单层
#'   SpatRaster 的列表。
#' @param group 可选的因子/向量，长度为 `nlyr(maps)`，给出分组（如类群），为其也
#'   计算单独丰富度地图。
#'
#' @return 若 `group` 为 `NULL`，单层丰富度 SpatRaster。若提供了 `group`，一个
#'   每组一层的 SpatRaster 加上 `"total"` 层。
#' @export
#' @examples
#' r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 4)
#' s1 <- r; terra::values(s1) <- c(1, 1, 0, 0, rep(0, 12))
#' s2 <- r; terra::values(s2) <- c(1, 0, 1, 0, rep(0, 12))
#' s3 <- r; terra::values(s3) <- c(1, 1, 1, 0, rep(0, 12))
#' stack_richness(c(s1, s2, s3))
stack_richness <- function(maps, group = NULL) {
  if (is.list(maps) && length(maps) == 0) {
    stop("`maps` must contain at least one raster.")
  }
  r <- if (inherits(maps, "SpatRaster")) maps else terra::rast(maps)
  pres <- r > 0
  # 每个物种层都 NA 的单元是"未知"，而非"0 物种"；sum(..., na.rm=TRUE) 会静默
  # 把它们变 0。把它们掩码回 NA。
  known <- sum(!is.na(pres)) > 0   # 至少一层有值

  if (is.null(group)) {
    out <- sum(pres, na.rm = TRUE)
    out[!known] <- NA
    names(out) <- "richness"
    return(out)
  }

  if (length(group) != terra::nlyr(r)) {
    stop("`group` must have one element per layer in `maps`.")
  }
  if (anyNA(group)) stop("`group` must not contain NA values.")
  groups <- unique(as.character(group))
  layers <- lapply(groups, function(g) {
    idx <- which(as.character(group) == g)
    s <- sum(pres[[idx]], na.rm = TRUE)
    s[!known] <- NA
    names(s) <- g
    s
  })
  total <- sum(pres, na.rm = TRUE)
  total[!known] <- NA
  names(total) <- "total"
  terra::rast(c(layers, list(total)))
}

#' 两个丰富度地图之间的差异
#'
#' 计算扩散约束减无约束（或一般地，两个堆叠丰富度）的差异，如同 megaSDM 的
#' `createRichnessMaps()` 图 5d。
#'
#' @param constrained 施加了扩散约束的丰富度 SpatRaster。
#' @param unconstrained 无扩散约束的丰富度 SpatRaster。
#' @return 差异（`constrained - unconstrained`）的 SpatRaster。
#' @export
richness_diff <- function(constrained, unconstrained) {
  out <- constrained - unconstrained
  names(out) <- "richness_diff"
  out
}
