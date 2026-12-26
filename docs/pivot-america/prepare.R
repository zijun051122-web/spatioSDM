# Independent field records. No model fitting or score-based filtering.
.pivot_america_cache <- function() file.path(dirname(tempdir()), "spatioSDM-pivot-america")

.pivot_america_fetch <- function(cache_dir, urls, name, sha, index = NULL) {
  if (!dir.exists(cache_dir) && !dir.create(cache_dir, recursive = TRUE))
    stop("Cannot create cache directory.")
  checksum <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE)) stop("Please install digest.")
    function(file) digest::digest(file = file, algo = "sha256")
  }
  target <- file.path(cache_dir, name)
  # The USGS web footer changes. Verify the complete source table, byte for byte.
  verify <- function(file) {
    if (is.null(index)) return(checksum(file))
    html <- rawToChar(readBin(file, "raw", n = file.size(file)))
    tab <- regmatches(html, gregexpr("(?s)<table\\b.*?</table>", html,
                                    perl = TRUE, useBytes = TRUE))[[1L]]
    if (length(tab) < index) return("")
    scratch <- tempfile()
    on.exit(unlink(scratch))
    writeBin(charToRaw(tab[index]), scratch)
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


.pivot_pinedale <- function(cache_dir, unique_pairs) {
  id <- "69f377c5b66b01a134fd7dc2"
  read_table <- function(name, key, sha) {
    url <- paste0("https://www.sciencebase.gov/catalog/file/get/", id, "?f=__disk__", key)
    path <- .pivot_america_fetch(cache_dir, url, paste0(id, "_", name), sha)
    utils::read.csv(path, colClasses = c(BandNumber = "character"), stringsAsFactors = FALSE)
  }
  a <- read_table("nest_data_2020_2024_Final.csv",
                  "90%2Fb3%2F21%2F90b321964806249b05125439c1b0ea8828643191",
                  "8d0026a1943e8b7d92a6ddddac87726aa92b890556e9499027b12eb524f0073f")
  b <- read_table("SageSongbirdSurv_Final.csv",
                  "29%2F92%2F4f%2F29924f8b5de8f3250b0a292a1cbb00a6014c28a1",
                  "c63db0bea3efcd8ece8fa2e857c71435aa85c695231e0c183b45c7cdfa87c046")
  k <- match(a$BandNumber, b$BandNumber)
  stopifnot(nrow(a) == 350L, nrow(b) == 592L, !anyNA(k), !anyNA(b$BandNumber),
            !anyDuplicated(b$BandNumber), !anyDuplicated(a[c("BandNumber", "NestID")]),
            all(is.finite(a$UTME) & is.finite(a$UTMN)))
  a$plot <- b$plot[k]
  a$species <- b$Species[k]
  stopifnot(all(tapply(a$plot, a$NestID, function(g) length(unique(g))) == 1L))

  # Only pair unambiguous individual-year endpoints one year apart.
  key <- paste(a$BandNumber, a$year)
  once <- function(x) ave(as.integer(x), key, FUN = sum) == 1L
  good <- once(a$first_of_yr) & once(a$last_of_yr)
  i <- which(good & a$last_of_yr)
  j <- which(good & a$first_of_yr)
  dst <- match(paste(a$BandNumber[i], a$year[i] + 1L), key[j])
  i <- i[!is.na(dst)]
  j <- j[dst[!is.na(dst)]]
  stopifnot(sum(!good) == 2L, length(i) == 81L, all(a$year[j] == a$year[i] + 1L),
            all(a$BandNumber[i] == a$BandNumber[j]), all(a$NestID[i] != a$NestID[j]))

  idx <- order(a$year[j], a$BandNumber[i])
  idx <- idx[!duplicated(a$BandNumber[i[idx]])]
  pair <- paste(a$NestID[i[idx]], a$NestID[j[idx]])
  stopifnot(length(idx) == 62L, length(unique(pair)) == 56L)
  if (unique_pairs) idx <- idx[!duplicated(pair)]
  i <- i[idx]
  j <- j[idx]
  km <- sqrt((a$UTME[j] - a$UTME[i])^2 + (a$UTMN[j] - a$UTMN[i])^2) / 1000
  stopifnot(length(unique(a$plot[i])) == 6L, all(is.finite(km) & km >= 0))
  data.frame(dataset = "pinedale_songbirds", series = a$species[i], group = a$plot[i],
             year = as.integer(a$year[j]), distance = km, stringsAsFactors = FALSE)
}

.pivot_pendleton <- function(cache_dir) {
  if (!requireNamespace("xml2", quietly = TRUE)) stop("Please install xml2.")
  publications <- c("ofr20241009", "ofr20231096", "ofr20241006", "ofr20241065", "ofr20251057")
  indexes <- c(13L, 17L, 29L, 30L, 67L)
  hashes <- c("f3bec5c42e2a1d3e9bd46f22d5a7b3bf59e298ab2e6cc38506901d4d349e3543",
              "7fa5f637819ce1e36fe8ace7fca2a7923955dbed459a49b3e46236f8d5e8ba89",
              "9e759a531e0d6f586f82e95b4da52dcd86566de9d4dc03686ec7ce03d844ed45",
              "c5c17f84254ea3213aeb61eaf01b67468f7143e2bebda56da798b57b5e35e148",
              "5d5db819281a230b375e0a84b547ceb23697e6489a240cdf5cdd02ead8156554")
  annual <- function(k) {
    year <- 2019L + k
    url <- sprintf("https://pubs.usgs.gov/publication/%s/full", publications[k])
    file <- .pivot_america_fetch(cache_dir, url, paste0(publications[k], ".html"),
                                  hashes[k], indexes[k])
    tab <- xml2::xml_find_all(xml2::read_html(file), "//table")[[indexes[k]]]
    xml2::xml_remove(xml2::xml_find_all(tab, ".//sup"))
    cells <- lapply(xml2::xml_find_all(tab, ".//tr"), function(r)
      xml2::xml_text(xml2::xml_find_all(r, "./td"), trim = TRUE))
    if (k >= 3L) {
      # All-age appendices are split into "last seen" blocks.
      blocks <- which(lengths(cells) == 1L)
      stopifnot(identical(cells[[blocks[1L]]], paste("Last seen in", year - 1L)))
      cells <- cells[seq.int(blocks[1L] + 1L, blocks[2L] - 1L)]
    }
    x <- do.call(rbind, cells[lengths(cells) == c(6L, 4L, 5L, 5L, 5L)[k]])
    if (k >= 3L) x <- x[x[, 4L] %in% c("1", "1 year"), , drop = FALSE]
    stopifnot(nrow(x) == c(14L, 5L, 9L, 2L, 5L)[k])
    # First two juvenile tables also include immigrants born off the study site.
    x <- x[grepl("^SMR/", x[, 1L]), , drop = FALSE]
    d <- as.numeric(x[, 3L])
    stopifnot(length(d) == c(9L, 4L, 9L, 2L, 5L)[k], all(is.finite(d) & d >= 0))
    data.frame(dataset = "pendleton_vireo", series = "Vireo bellii pusillus",
               group = x[, 1L], year = year, distance = d, stringsAsFactors = FALSE)
  }
  d <- do.call(rbind, lapply(seq_along(indexes), annual))
  stopifnot(length(unique(d$group)) == 26L)
  d$group <- sprintf("origin%02d", match(d$group, unique(d$group)))
  d
}

prepare_pivot_america <- function(cache_dir = .pivot_america_cache(), unique_pairs = FALSE) {
  stopifnot(is.logical(unique_pairs), length(unique_pairs) == 1L, !is.na(unique_pairs))
  rbind(.pivot_pinedale(cache_dir, unique_pairs), .pivot_pendleton(cache_dir))
}
