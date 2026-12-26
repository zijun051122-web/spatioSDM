# Reconstruct adjacent breeding-year displacements, one per marked bird.
prepare_pivot_field <- function(cache = file.path(dirname(tempdir()), "spatioSDM-pivot-field"),
                                unique_pairs = FALSE) {
  if (!dir.exists(cache) && !dir.create(cache, recursive = TRUE)) stop("Cannot create cache")
  old <- options(timeout = max(120L, getOption("timeout")))
  on.exit(options(old), add = TRUE)
  fetch <- function(record, name, md5) {
    dest <- file.path(cache, paste(record, name, sep = "_"))
    if (!file.exists(dest)) {
      tmp <- tempfile(tmpdir = cache)
      on.exit(unlink(tmp))
      url <- sprintf(c("https://zenodo.org/api/records/%s/files/%s/content",
                       "https://zenodo.org/records/%s/files/%s?download=1"), record, name)
      for (u in url) {
        status <- tryCatch(suppressWarnings(utils::download.file(u, tmp, mode = "wb", quiet = TRUE)),
                           error = function(e) 1L)
        if (status == 0L && file.exists(tmp) && tools::md5sum(tmp) == md5 &&
            file.rename(tmp, dest)) break
      }
    }
    if (!file.exists(dest) || tools::md5sum(dest) != md5) stop("Cannot verify ", dest)
    dest
  }
  # Sort within individual. A missing year cannot be bridged. Choose the
  # first eligible pair before examining either of the two nest locations.
  adjacent <- function(x) {
    stopifnot(!anyNA(x$ID), !anyNA(x$year_), !anyNA(x$box),
              !anyDuplicated(x[c("ID", "year_")]))
    x <- x[order(x$ID, x$year_, method = "radix"), ]
    i <- which(x$ID[-1L] == x$ID[-nrow(x)] & diff(x$year_) == 1L)
    i <- i[!duplicated(x$ID[i])]
    data.frame(origin = x$box[i], destination = x$box[i + 1L], year = x$year_[i + 1L])
  }
  rows <- function(dataset, series, pairs, metres) {
    stopifnot(length(metres) == nrow(pairs), all(is.finite(metres)), all(metres >= 0))
    key <- as.character(pairs$origin)
    group <- sprintf("site_%03d", match(key, sort(unique(key), method = "radix")))
    data.frame(dataset = dataset, series = series, group = group, year = as.integer(pairs$year),
               distance = metres / 1000, stringsAsFactors = FALSE)
  }
  # Westerholz. Use only breeders, never visits to other boxes.
  x <- read.csv(fetch(7329280, "bri.csv", "fe98ecc9d1ab41b2266247ca7df05cee"))
  d <- read.csv(fetch(7329280, "distance.csv", "a20cfa9acf963503fe8506cd3490a327"))
  stopifnot(nrow(x) == 1195L, length(unique(x$ID)) == 761L, all(x$clutch > 0),
            all(x$fledged > 0), sum(paste(x$ID, x$year_ + 1L) %in% paste(x$ID, x$year_)) == 402L,
            nrow(d) == 277L * 276L, !anyDuplicated(d[c("box1", "box2")]),
            all(d$box1 != d$box2), all(d$distance > 0))
  key <- paste(d$box1, d$box2)
  stopifnot(all(d$distance == d$distance[match(paste(d$box2, d$box1), key)]))
  pair <- adjacent(x)
  j <- match(paste(pair$origin, pair$destination), key)
  stopifnot(all(is.na(j) == (pair$origin == pair$destination)))
  w <- rows("westerholz_blue_tit", "Cyanistes_caeruleus", pair, ifelse(is.na(j), 0, d$distance[j]))
  stopifnot(nrow(w) == 257L, length(unique(w$group)) == 156L, sum(w$distance == 0) == 49L,
            identical(sort(unique(w$year)), 2016:2020))
  if (unique_pairs) {
    w <- w[!duplicated(pair), ]
    stopifnot(nrow(w) == 240L)
  }
  w
}
