# 时间步分布动态地图（megaSDM 的 createTimeMaps()）。
#
# 每个像元跨一段时间序列的存在/缺失被编码成二进制串（如 "101"），使单个栅格就能
# 表示非单调（"瞬态"）分布动态——先扩张后收缩，或 wane-wax 动态——而这是单向 SDM
# 输出无法展示的。

#' 创建一个时间步分布动态地图
#'
#' 把一段二进制存在/缺失栅格序列（每时段一层）堆叠成单个栅格，其单元值编码所有
#' 时段的存在/缺失模式。`codes = "factor"` 时单元携带可读二进制串（如 `"101"` =
#' 存在、缺失、存在——"wane-wax"）；`codes = "integer"` 时字符串存为十进制值。
#'
#' @param maps 每个时段一层、按时间顺序的 SpatRaster，或单层 SpatRaster 的列表。
#'   值 `> 0` 为存在，否则缺失；`NA` 单元视为未知并保持 `NA`。
#' @param codes `"factor"`（默认）返回带二进制串标签的分类栅格；`"integer"` 返回
#'   十进制编码。
#' @param levels 可选的命名字符向量，把二进制串代码映射到人类可读标签（如
#'   `c("101" = "wane-wax")`）。仅用于 factor 输出。
#'
#' @return 单层 SpatRaster。
#' @export
#' @examples
#' r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
#' m1 <- r; terra::values(m1) <- c(1, 1, 0, 0, 0, rep(0, 20))
#' m2 <- r; terra::values(m2) <- c(1, 0, 1, 0, 0, rep(0, 20))
#' m3 <- r; terra::values(m3) <- c(1, 1, 1, 0, 0, rep(0, 20))
#' tm <- create_time_maps(c(m1, m2, m3), codes = "factor")
#' terra::cats(tm)[[1]]
create_time_maps <- function(maps, codes = c("factor", "integer"), levels = NULL) {
  codes <- match.arg(codes)

  if (inherits(maps, "SpatRaster")) {
    r <- maps
  } else if (is.list(maps)) {
    r <- terra::rast(maps)
  } else {
    stop("`maps` must be a SpatRaster or a list of SpatRasters.")
  }
  n <- terra::nlyr(r)
  if (n < 2) stop("Need at least two time periods to build a time map.")

  v <- terra::values(r, mat = TRUE)  # ncell x n
  pres <- v > 0

  # 二进制串的十进制编码，最高有效时段在前：
  #   code = sum_{j=1..n} presence[,j] * 2^(n-j)
  weights <- 2^(n - seq_len(n))
  code_num <- as.integer(pres %*% weights)

  # 保留 NA 掩码：任一 NA 输入 -> NA 代码。
  code_num[apply(v, 1, function(row) any(is.na(row)))] <- NA_integer_

  out <- r[[1]]
  names(out) <- "time_map"
  terra::values(out) <- code_num

  if (codes == "integer") {
    return(out)
  }

  # 分类输出，用可读二进制串（MSB 在前）标注。
  all_codes <- vapply(0:(2^n - 1), function(x) {
    paste0(rev(as.integer(intToBits(x))[seq_len(n)]), collapse = "")
  }, character(1))

  if (!is.null(levels)) {
    for (nm in names(levels)) {
      all_codes[all_codes == nm] <- levels[[nm]]
    }
  }

  # 通过导出的 set.cats 附加类别（S3 `levels<-` 不能用 `terra::` 调用；set.cats
  # 原地修改并返回逻辑值）。
  cats <- data.frame(ID = seq_len(2^n) - 1L, label = all_codes)
  terra::set.cats(out, layer = 1, value = cats)
  out
}
