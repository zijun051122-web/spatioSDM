# Time-step range-dynamics maps (megaSDM's createTimeMaps()).
#
# Each pixel's presence/absence across a sequence of time periods is encoded as
# a binary string (e.g. "101"), so a single raster can represent non-monotonic
# ("transitory") range dynamics — expansion followed by contraction, or
# wane-wax dynamics — which unidirectional SDM outputs cannot show.

#' Create a time-step range-dynamics map
#'
#' Stacks a sequence of binary presence/absence rasters (one per time period)
#' into a single raster whose cell values encode the presence/absence pattern
#' across all periods. With `codes = "factor"` the cells carry the readable
#' binary string (e.g. `"101"` = present, absent, present — "wane-wax");
#' with `codes = "integer"` the string is stored as its decimal value.
#'
#' @param maps A SpatRaster with one layer per time period in chronological
#'   order, or a list of single-layer SpatRasters. Values `> 0` are presence,
#'   otherwise absence; `NA` cells are treated as unknown and remain `NA`.
#' @param codes `"factor"` (default) returns a categorical raster labelled with
#'   binary strings; `"integer"` returns the decimal encoding.
#' @param levels Optional named character vector mapping binary-string codes to
#'   human-readable labels (e.g. `c("101" = "wane-wax")`). Used only for factor
#'   output.
#'
#' @return A single-layer SpatRaster.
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

  # Decimal encoding of the binary string, most-significant period first:
  #   code = sum_{j=1..n} presence[,j] * 2^(n-j)
  weights <- 2^(n - seq_len(n))
  code_num <- as.integer(pres %*% weights)

  # Preserve NA mask: any NA input -> NA code.
  code_num[apply(v, 1, function(row) any(is.na(row)))] <- NA_integer_

  out <- r[[1]]
  names(out) <- "time_map"
  terra::values(out) <- code_num

  if (codes == "integer") {
    return(out)
  }

  # Categorical output labelled with readable binary strings (MSB first).
  all_codes <- vapply(0:(2^n - 1), function(x) {
    paste0(rev(as.integer(intToBits(x))[seq_len(n)]), collapse = "")
  }, character(1))

  if (!is.null(levels)) {
    for (nm in names(levels)) {
      all_codes[all_codes == nm] <- levels[[nm]]
    }
  }

  # Attach categories via the exported set.cats (S3 `levels<-` cannot be
  # called with `terra::`; set.cats modifies in place and returns logical).
  cats <- data.frame(ID = seq_len(2^n) - 1L, label = all_codes)
  terra::set.cats(out, layer = 1, value = cats)
  out
}
