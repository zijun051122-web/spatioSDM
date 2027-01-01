# Rebuild the two language variants from the package output.
# From the repository root run Rscript --vanilla docs/examples/figure.R
# Tiles are individual cells. No smoothing, resampling or hidden locations.
source("docs/examples/range.R", encoding = "UTF-8")
out <- "docs/figures"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
layers <- c(habitat, source_map, fast$binary[[7]], slow$binary[[7]])
v <- terra::values(layers, mat = TRUE)
colnames(v) <- c("habitat", "source", "immediate", "two_years")
stopifnot(all(v %in% 0:1), sum(v[, 2]) == 1, all(v[, 1] >= v[, 3]),
          all(v[, 1] >= v[, 4]), sum(v[, 1]) == 114)
ij <- terra::rowColFromCell(grid, seq_len(nrow(v)))
write.csv(data.frame(row = ij[, 1], col = ij[, 2], v),
          file.path(out, "range-cells.csv"), row.names = FALSE)

draw <- function(lang) {
  # All labels are fixed strings. Use Unicode and system font fallbacks on GitHub.
  cn <- lang == "zh"
  heads <- if (cn) c("适生地", "立即扩散", "等待 2 年") else
    c("Suitable habitat", "No delay", "2-year delay")
  legend <- if (cn) c("起始种群", "适生网格", "预测占据", "每格 1 km × 1 km") else
    c("Initial source", "Suitable", "Occupied", "1 km × 1 km per cell")
  title <- if (cn) "同一片适生地，六年后能占据多少格？" else
    "How much habitat is occupied after six years?"
  desc <- if (cn) "合成示例。114 个适生网格中，无等待期时预测占据 88 格，等待两年时为 48 格。" else
    "Synthetic example. Of 114 suitable cells, 88 are occupied without delay and 48 with a two-year delay."
  start <- c(24L, 371L, 718L)
  nm <- c("habitat", "immediate", "two_years")
  green <- "#006354"
  ink <- "#122F38"
  label <- function(x, y, value, size, weight = 500, anchor = "start", color = ink) {
    sprintf(paste0('<text x="%d" y="%d" font-size="%d" font-weight="%d"',
                   ' text-anchor="%s" fill="%s">%s</text>'),
            x, y, size, weight, anchor, color, value)
  }
  tile <- function(x, y, filled = FALSE) {
    if (filled) {
      sprintf('<rect x="%d" y="%d" width="13" height="13" rx="2" fill="%s"/>',
              x, y, green)
    } else {
      sprintf(paste0('<rect x="%d" y="%d" width="11" height="11" rx="1.5"',
                     ' fill="#FFFFFF" stroke="#607E8D" stroke-width="2"/>'), x+1L, y+1L)
    }
  }
  mark <- function(x, y) {
    sprintf(paste0('<circle cx="%.1f" cy="%.1f" r="7" fill="#FFBE47"',
                   ' stroke="#122F38" stroke-width="2"/>'), x + 6.5, y + 6.5)
  }
  svg <- c(sprintf(paste0('<svg xmlns="http://www.w3.org/2000/svg" width="1056" height="340"',
              ' viewBox="0 0 1056 340" role="img" aria-labelledby="title desc" xml:lang="%s">'), lang),
           paste0("<title id=\"title\">", title, "</title>"),
           paste0("<desc id=\"desc\">", desc, "</desc>"),
           '<rect width="1056" height="340" rx="14" fill="#F5F8F7"/>',
           '<g font-family="Inter, Arial, PingFang SC, Microsoft YaHei, Noto Sans CJK SC, sans-serif">')
  for (k in seq_along(start)) {
    a <- start[k]
    n <- sum(v[, nm[k]])
    x <- a + (ij[, 2] - 1L)*15
    y <- 69L + (ij[, 1] - 1L)*15
    occupied <- if (k == 1) rep(FALSE, nrow(v)) else v[, nm[k]] == 1
    empty <- v[, "habitat"] == 1 & !occupied
    seed <- v[, "source"] == 1
    other <- v[, "habitat"] == 0
    svg <- c(svg,
             label(a, 44, heads[k], 24, 700),
             label(a+313L, 44, if (cn) paste(n, "格") else paste(n, "cells"),
                   24, 700, "end", if (k == 1) "#395969" else green),
             sprintf('<circle cx="%.1f" cy="%.1f" r="1.55" fill="#D2DEDB"/>',
                     x[other]+6.5, y[other]+6.5),
             tile(x[empty], y[empty]), tile(x[occupied], y[occupied], TRUE),
             mark(x[seed], y[seed]))
  }
  svg <- c(svg,
           '<path d="M24 280H1031" stroke="#CAD9D6" stroke-width="1"/>',
           mark(26, 303), label(54, 317, legend[1], 20),
           tile(236, 303), label(264, 317, legend[2], 20),
           tile(440, 303, TRUE), label(468, 317, legend[3], 20),
           label(1031, 317, legend[4], 20, anchor = "end", color = "#395969"),
           "</g>", "</svg>")
  writeLines(enc2utf8(svg), file.path(out, paste0("range-", lang, ".svg")), useBytes = TRUE)
}
draw("zh")
draw("en")
