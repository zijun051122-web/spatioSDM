# GBIF 分布点下载与清洗。
#
# megaSDM 的 OccurrenceCollection() 包装 rgbif::occ_search() 并添加质量过滤（去重、
# 去零坐标、去低精度记录）。本模块以自包含方式提供相同能力：`get_occurrences()` 从
# GBIF 下载并清洗，清洗逻辑暴露为 `.clean_occurrences()` 以便离线测试和复用于用户
# 提供的数据。

#' 从 GBIF 下载并清洗物种分布点
#'
#' 包装 `rgbif::occ_search()` 获取一个或多个物种的地理参考分布记录，然后清洗：去除
#' 无坐标记录、重复坐标、(0, 0) 坐标，以及坐标不确定度超过 `max_uncertainty` 的
#' 记录。可选地限制到空间范围并去除舍入（不精确）坐标的记录。
#'
#' @param scientific_name 字符串。要在 GBIF 搜索的学名。长度 > 1 的向量逐物种下载
#'   并返回命名列表（每物种一个 SpatVector）；单个名字直接返回 SpatVector。
#' @param limit 整数。每物种请求的最大记录数。默认 500。
#' @param extent 可选的 SpatExtent，坐标裁剪到它。
#' @param max_uncertainty 数值。丢弃坐标不确定度（米）高于此值的记录。默认 100000。
#'   用 `Inf` 保留全部。
#' @param drop_rounded 逻辑值。丢弃经纬度似乎被舍入到粗网格（如 0.1 度）的记录。
#'   默认 TRUE。
#' @param ... 传给 `rgbif::occ_search()` 的额外参数。
#'
#' @return 清洗后分布点的 SpatVector（CRS：WGS84 / 经纬度），或请求多物种时的此类
#'   SpatVector 的命名列表。
#' @export
#' @examples
#' \dontrun{
#' occ <- get_occurrences("Poliocitellus franklinii", limit = 100)
#' occs <- get_occurrences(c("Poliocitellus franklinii", "Sciurus niger"),
#'                         limit = 100)
#' }
get_occurrences <- function(scientific_name, limit = 500, extent = NULL,
                            max_uncertainty = 100000, drop_rounded = TRUE, ...) {
  if (length(scientific_name) > 1) {
    out <- lapply(scientific_name, function(sp) {
      get_occurrences(sp, limit = limit, extent = extent,
                      max_uncertainty = max_uncertainty,
                      drop_rounded = drop_rounded, ...)
    })
    names(out) <- scientific_name
    return(out)
  }

  if (!requireNamespace("rgbif", quietly = TRUE)) {
    stop("Package 'rgbif' is required; install it with install.packages(\"rgbif\").")
  }

  res <- rgbif::occ_search(scientificName = scientific_name,
                           hasCoordinate = TRUE, limit = limit, ...)
  if (is.null(res$data) || nrow(res$data) == 0) {
    stop(sprintf("No occurrence records returned for '%s'.", scientific_name))
  }
  dat <- res$data
  lon <- dat$decimalLongitude
  lat <- dat$decimalLatitude
  unc <- dat$coordinateUncertaintyInMeters

  .clean_occurrences(lon = lon, lat = lat, uncertainty = unc, extent = extent,
                     max_uncertainty = max_uncertainty, drop_rounded = drop_rounded)
}

#' 清洗原始分布坐标
#'
#' 内部辅助函数（暴露以便离线测试和复用），对原始坐标向量应用与 [get_occurrences()]
#' 相同的过滤。
#'
#' @param lon,lat 坐标的数值向量。
#' @param uncertainty 可选的坐标不确定度（米）数值向量。
#' @param extent 可选的裁剪 SpatExtent。
#' @param max_uncertainty 数值；丢弃高于此不确定度的记录。
#' @param drop_rounded 逻辑值；丢弃舍入坐标的记录。
#'
#' @return 保留点（WGS84）的 SpatVector。
.clean_occurrences <- function(lon, lat, uncertainty = NULL, extent = NULL,
                               max_uncertainty = 100000, drop_rounded = TRUE) {
  keep <- !is.na(lon) & !is.na(lat)
  lon <- lon[keep]; lat <- lat[keep]
  if (!is.null(uncertainty)) uncertainty <- uncertainty[keep]

  # 丢弃 (0, 0) 哨兵坐标（除非 extent 在 0 处，否则是明显错误）。
  zero <- lon == 0 & lat == 0
  keep <- !zero
  lon <- lon[keep]; lat <- lat[keep]
  if (!is.null(uncertainty)) uncertainty <- uncertainty[keep]

  # 丢弃坐标不确定度过高的记录。
  if (!is.null(uncertainty) && is.finite(max_uncertainty)) {
    ok_unc <- !is.na(uncertainty) & uncertainty <= max_uncertainty
    # 保留不确定度缺失的记录（无法判断），丢弃已知差的。
    keep <- is.na(uncertainty) | ok_unc
    lon <- lon[keep]; lat <- lat[keep]
  }

  # 丢弃舍入（粗）坐标。
  if (drop_rounded) {
    keep <- !.is_rounded(lon) & !.is_rounded(lat)
    lon <- lon[keep]; lat <- lat[keep]
  }

  # 若提供则裁剪到范围。
  if (!is.null(extent)) {
    keep <- lon >= extent[1] & lon <= extent[2] & lat >= extent[3] & lat <= extent[4]
    lon <- lon[keep]; lat <- lat[keep]
  }

  # 坐标去重。
  dups <- duplicated(cbind(round(lon, 6), round(lat, 6)))
  lon <- lon[!dups]; lat <- lat[!dups]

  if (length(lon) == 0) {
    stop("No occurrence records remain after cleaning.")
  }
  terra::vect(cbind(lon, lat), crs = "EPSG:4326", atts = data.frame(id = seq_along(lon)))
}

# 若坐标落在粗网格上（如 0.1 度舍入：一位小数）则为"舍入"。缩放后若恰有且仅有一个
# 非零小数位就标记——这是不精确数字化的常见伪影。
.is_rounded <- function(x) {
  x_scaled <- abs(x) * 10
  near_integer <- abs(x_scaled - round(x_scaled)) < 1e-9
  # 保留真正的整度（如恰好 34），但标记像 34.1 这样表示舍入到一位小数的值。简单
  # 启发式：若缩放值是整数但原始值本身不是整度则标记。
  near_integer & (abs(x - round(x)) > 1e-9)
}
