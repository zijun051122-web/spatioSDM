# Independent field records. No model fitting or score-based filtering.
.tr_extra_birds_cache <- function() file.path(dirname(tempdir()), "spatioSDM-transferable-extra-birds")

.tr_extra_birds_fetch <- function(cache_dir, urls, name, sha) {
  if (!dir.exists(cache_dir) && !dir.create(cache_dir, recursive = TRUE))
    stop("Cannot create cache directory.")
  checksum <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE)) stop("Please install digest.")
    function(file) digest::digest(file = file, algo = "sha256")
  }
  target <- file.path(cache_dir, name)
  # The hosting site adds a dynamic footer. Pin the entire table, byte for byte.
  verify <- function(file) {
    if (name != "ofr20221082.html") return(checksum(file))
    html <- rawToChar(readBin(file, "raw", n = file.size(file)))
    tab <- regmatches(html, gregexpr("(?s)<table\\b.*?</table>", html,
                                    perl = TRUE, useBytes = TRUE))[[1L]]
    if (length(tab) < 20L) return("")
    scratch <- tempfile()
    on.exit(unlink(scratch))
    writeBin(charToRaw(tab[20L]), scratch)
    checksum(scratch)
  }
  if (file.exists(target)) {
    if (verify(target) != sha) stop("Checksum failed: ", target)
    return(target)
  }
  opts <- options(timeout = max(getOption("timeout"), 120L))
  tmp <- tempfile(tmpdir = cache_dir)
  on.exit({ options(opts); unlink(tmp) })
  for (url in rep(urls, 3L)) {
    rc <- tryCatch(suppressWarnings(utils::download.file(url, tmp, mode = "wb", quiet = TRUE)),
                   error = function(e) 1L)
    if (rc == 0L && file.exists(tmp) && verify(tmp) == sha) {
      if (!file.rename(tmp, target)) stop("Cannot cache ", target)
      return(target)
    }
  }
  stop("Could not obtain the verified file: ", name)
}


.tr_extra_goose <- function(cache_dir) {
  path <- .tr_extra_birds_fetch(
    cache_dir,
    paste0("https://www.sciencebase.gov/catalog/file/get/671aa1b8d34efed5620fb0a1?",
           "f=__disk__8a%2F41%2F7f%2F8a417f45efc4c321f4b5884db20de27d227cf069"),
    "fidelity_dat.csv",
    "f152a0fd9f98daf5b84f4d0347baa957b1d9c829a92e232336a2722694388e5a")
  a <- utils::read.csv(path, stringsAsFactors = FALSE)
  stopifnot(nrow(a) == 602L, !anyDuplicated(a$NESTID), !anyDuplicated(a$PREVNESTID),
            !anyDuplicated(a[c("BIRDID", "YEAR")]), !anyNA(a$BIRDID),
            all(is.finite(a$DIST) & a$DIST >= 0),
            all(as.integer(sub("^.*-", "", a$PREVNESTID)) + 2001L == a$YEAR))
  # Only a subset of previous nests also occurs as current nests in this file.
  prev <- match(a$PREVNESTID, a$NESTID)
  j <- which(!is.na(prev))
  delta <- with(a, sqrt((X_COORD[j] - X_COORD[prev[j]])^2 +
                         (Y_COORD[j] - Y_COORD[prev[j]])^2))
  conflict <- j[a$BIRDID[j] != a$BIRDID[prev[j]]]
  stopifnot(length(j) == 295L, length(conflict) == 1L,
            max(abs(delta - a$DIST[j])) < 2e-6)
  a <- a[-conflict, ]
  a <- a[order(a$YEAR, a$BIRDID), ]
  a <- a[!duplicated(a$BIRDID), ]
  stopifnot(nrow(a) == 244L, identical(unique(a$YEAR), 2001:2017))
  data.frame(dataset = "emperor_goose", series = "Anser canagicus",
             group = sprintf("bird%03d", seq_len(nrow(a))),
             year = as.integer(a$YEAR), distance = a$DIST / 1000,
             stringsAsFactors = FALSE)
}

.tr_extra_flycatcher <- function(cache_dir) {
  if (!requireNamespace("xml2", quietly = TRUE)) stop("Please install xml2.")
  path <- .tr_extra_birds_fetch(
    cache_dir, "https://pubs.usgs.gov/publication/ofr20221082/full",
    "ofr20221082.html",
    "710f1de88f644ed393ca45ce2f849d0e39c957e9f22d37576a43484b1aba9362")
  tables <- xml2::xml_find_all(xml2::read_html(path), "//table")
  rows <- xml2::xml_find_all(tables[[20]], ".//tr")
  fields <- lapply(rows, function(row)
    xml2::xml_text(xml2::xml_find_all(row, "./td"), trim = TRUE))
  start <- which(vapply(fields, identical, logical(1), "Confirmed"))
  end <- which(vapply(fields, identical, logical(1), "Unconfirmed"))
  stopifnot(length(start) == 1L, length(end) == 1L, end - start == 10L)
  x <- do.call(rbind, fields[seq.int(start + 1L, end - 1L)])
  day <- as.integer(substr(x[, 3], 1L, 4L))
  d <- as.numeric(x[, 4])
  group <- sub("^[0-9]{4}/", "", x[, 2])
  stopifnot(all(grepl("^[0-9]{4}/MON/[CRV][0-9]+$", x[, 2])),
            !anyDuplicated(group), all(day > as.integer(substr(x[, 2], 1L, 4L))),
            identical(day, c(2017L, 2018L, 2018L, 2019L, 2018L, 2018L, 2019L, 2019L, 2019L)),
            identical(d, c(0.5, 0.3, 8.5, 4.1, 1.1, 2.0, 4.8, 3.4, 3.2)))
  data.frame(dataset = "southwestern_willow_flycatcher",
             series = "Empidonax traillii extimus",
             group = sprintf("territory%02d", match(group, unique(group))),
             year = day, distance = d, stringsAsFactors = FALSE)
}

prepare_transferable_extra <- function(cache_dir = .tr_extra_birds_cache()) {
  rbind(.tr_extra_goose(cache_dir), .tr_extra_flycatcher(cache_dir))
}
