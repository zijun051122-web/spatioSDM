# Source from the repository root. No archived script is executed.
prepare_block_plant <- function(cache = file.path(dirname(tempdir()), "spatioSDM-block-plant")) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl for the workbooks.")
  if (!requireNamespace("terra", quietly = TRUE)) stop("Install terra for distances between ponds.")
  if (!dir.exists(cache) && !dir.create(cache, recursive = TRUE)) stop("Cannot create ", cache)
  fetch <- function(id, file, md5) {
    path <- file.path(cache, paste(id, file, sep = "-"))
    if (!file.exists(path)) {
      tmp <- tempfile(tmpdir = cache)
      on.exit(unlink(tmp))
      urls <- sprintf(c("https://zenodo.org/records/%d/files/%s?download=1",
                        "https://zenodo.org/api/records/%d/files/%s/content"),
                      id, utils::URLencode(file, reserved = TRUE))
      for (url in urls) {
        status <- tryCatch(utils::download.file(url, tmp, mode = "wb", quiet = TRUE),
                           error = function(e) 1L)
        if (status == 0L && file.exists(tmp) && tools::md5sum(tmp) == md5 &&
            file.rename(tmp, path)) break
      }
    }
    if (!file.exists(path) || tools::md5sum(path) != md5) stop("Cannot obtain verified file: ", path)
    path
  }
  rows <- function(dataset, series, group, metres, year) {
    n <- length(metres)
    stopifnot(n > 0L, is.numeric(metres), all(is.finite(metres) & metres >= 0),
              length(group) == n, !anyNA(group), all(nzchar(group)),
              length(series) %in% c(1L, n), !anyNA(series), all(nzchar(series)),
              length(year) %in% c(1L, n), all(year == as.integer(year)))
    data.frame(dataset = dataset, series = series, group = as.character(group),
               distance = as.numeric(metres) / 1000, year = as.integer(year),
               stringsAsFactors = FALSE)
  }

  # First consecutive-year recapture per newt. Keep the first available pond each year.
  cmr <- fetch(5148590, "CMR_Data_2021.xlsx", "a636341dd0fc14c1411cf74ed0afdccc")
  loc <- fetch(5148590, "Coordinates_2021.xlsx", "f4122c83c725f9734b45d724445acb96")
  n <- readxl::read_excel(cmr, range = "A3:G5566", col_types = "text",
                          col_names = c("ID", paste0("t", 1:6)))
  k <- readxl::read_excel(cmr, range = "L2:M29", col_types = "text")
  p <- readxl::read_excel(loc, sheet = "SSP level", range = "A2:C35")
  stopifnot(nrow(n) == 5564L, !anyNA(n), !anyDuplicated(unlist(strsplit(n$ID, "/"))),
            nrow(k) == 27L, !anyDuplicated(k$State), !anyDuplicated(k$Pond),
            all(unlist(n[-1]) %in% c("0", k$State)), all(k$Pond %in% p$Pond),
            nrow(p) == 33L, !anyDuplicated(p$Pond), all(abs(p$North) < 90), all(abs(p$East) < 180))
  yr <- vapply(1:3, function(i) {
    early <- n[[2L * i]]
    ifelse(early == "0", n[[2L * i + 1L]], early)
  }, character(nrow(n)))
  first <- yr[, 1] != "0" & yr[, 2] != "0"
  later <- !first & yr[, 2] != "0" & yr[, 3] != "0"
  pond <- function(state) k$Pond[match(state, k$State)]
  from <- pond(c(yr[first, 1], yr[later, 2]))
  to <- pond(c(yr[first, 2], yr[later, 3]))
  coords <- function(pond) as.matrix(p[match(pond, p$Pond), c("East", "North")])
  d <- terra::distance(coords(from), coords(to), lonlat = TRUE, pairwise = TRUE, unit = "m")
  stopifnot(sum(first) == 236L, sum(later) == 381L, length(unique(from)) == 25L,
            all((d == 0) == (from == to)), sum(d == 0) == 501L)
  newts <- rows("Unglaub2021", "crested_newt", from, d,
                rep(c(2013L, 2014L), c(sum(first), sum(later))))

  # Signed movement between 20 m stream sections. Non-recaptures are missing.
  path <- fetch(4972867, "data_submission.zip", "28781912251ffc11dc7c88cf114c492f")
  tmp <- tempfile("terui-")
  if (!dir.create(tmp)) stop("Cannot create ", tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  book <- utils::unzip(path, files = "data_submission/data_for_submit_final.xlsx", exdir = tmp)
  j <- readxl::read_excel(book, sheet = "MarkRecapture", na = "NA")
  signed <- j[["distance_moved (m)"]]
  use <- !is.na(signed)
  stopifnot(nrow(j) == 215L, !anyDuplicated(j$indID), sum(use) == 116L,
            all(use == !is.na(j$date_recaptured)), all(use == !is.na(j$sectionID_recaptured)),
            all(j$date_recaptured[use] > j$date_marked[use]),
            all(signed[use] == 20 * (j$sectionID_recaptured - j$sectionID_release)[use]),
            sum(signed[use] == 0) == 73L, length(unique(j$sectionID_release[use])) == 46L)
  trout <- rows("Terui2017", paste0("infection_", j$infection[use]), j$sectionID_release[use],
                abs(signed[use]), format(j$date_recaptured[use], "%Y", tz = "UTC"))

  # A two-capture trajectory is a single segment, unlike a longer summed trajectory.
  b <- readxl::read_excel(fetch(7603404, "SupplData4.xlsx", "23c3fc2ad5c91a9b852d0c29bde45f35"))
  stopifnot(nrow(b) == 815L, !anyDuplicated(tolower(b$code)),
            all(b[["No. Captures"]] %in% 2:6))
  b <- b[b[["No. Captures"]] == 2, ]
  stopifnot(identical(as.integer(table(b$species)), c(490L, 146L)))
  fritillaries <- rows("Konvickova2023", b$species, b$code, b[["Trajectory length (m)"]], 2009L)

  # First transition between different detection antennas. Release sectors are not coordinates.
  path <- fetch(24293350, "psalidodon_paranae_zenodo_v1.0.0.zip", "efbd365270cb4b997dbc2185856586f9")
  read_fish <- function(name) {
    file <- paste0("psalidodon_paranae_zenodo_v1.0.0/datasets/", name, ".csv")
    utils::read.csv(unz(path, file), stringsAsFactors = FALSE)
  }
  a <- read_fish("tagged_fish")
  g <- read_fish("detections")
  s <- read_fish("antenna_distances")
  stopifnot(nrow(a) == 269L, !anyDuplicated(a$tag_code), nrow(g) == 14226L,
            !anyDuplicated(g[c("tag_code", "detection_datetime")]), !anyNA(g),
            all(g$tag_code %in% a$tag_code), length(unique(g$tag_code)) == 214L,
            all(g$detection_datetime >= a$tagging_datetime[match(g$tag_code, a$tag_code)]),
            nrow(s) == 10L, all(s$channel_distance_m > 0))
  g <- g[order(g$tag_code, g$detection_datetime, method = "radix"), ]
  stations <- g[!duplicated(g[c("tag_code", "antenna")]), ]
  next_site <- stations[duplicated(stations$tag_code), ]
  end <- next_site[!duplicated(next_site$tag_code), ]
  start <- g[match(end$tag_code, g$tag_code), ]
  key <- function(x, y) paste(pmin(x, y), pmax(x, y), sep = "-")
  pairs <- key(s$antenna_a, s$antenna_b)
  d <- s$channel_distance_m[match(key(start$antenna, end$antenna), pairs)]
  stopifnot(nrow(end) == 142L, !anyDuplicated(pairs), all(start$antenna != end$antenna),
            all(start$detection_datetime < end$detection_datetime),
            identical(as.integer(table(substr(end$detection_datetime, 1, 4))), c(62L, 65L, 15L)))
  characins <- rows("GarroneNeto2026", "Psalidodon", end$tag_code, d,
                    substr(end$detection_datetime, 1, 4))

  # First recorded movement per guppy. The streams use opposite day/month conventions.
  movement <- function(file, checksum, stream, date_format) {
    x <- utils::read.csv(fetch(5940222, file, checksum), sep = ";", stringsAsFactors = FALSE)
    date <- as.Date(x$Capture.Date, date_format)
    stopifnot(!anyNA(date), !anyDuplicated(x[c("FishID_nodash", "Capture.Date")]),
              all(as.integer(format(date, "%m")) == (x[[2]] %% 12L + 1L)),
              all(is.finite(x$min_direct) & x$min_direct != 0),
              all(is.na(x$min_dist) | abs(x$min_direct) == x$min_dist))
    data.frame(stream = stream, id = x$FishID_nodash, date = date,
               metres = abs(x$min_direct), stringsAsFactors = FALSE)
  }
  taylor <- movement("taylor.dispersed.updown.csv", "cdc48d4ec41d170c41c8f3992a60a20d",
                     "Taylor", "%m/%d/%y")
  caigual <- movement("c.disp.subsetted.csv", "6feed69d3762ff4f29b25375c7771ce7",
                      "Caigual", "%d/%m/%y")
  stopifnot(nrow(taylor) == 470L, nrow(caigual) == 651L, !any(taylor$id %in% caigual$id))
  u <- rbind(taylor, caigual)
  u <- u[order(u$date, u$id), ]
  u <- u[!duplicated(u$id), ]
  stopifnot(nrow(u) == 711L, identical(as.integer(table(format(u$date, "%Y"))), c(549L, 162L)))
  guppies <- rows("Borges2022", u$stream, format(u$date, "%Y-%m"), u$metres, format(u$date, "%Y"))

  out <- rbind(newts, trout, fritillaries, characins, guppies)
  stopifnot(nrow(out) == 2222L, sum(out$distance == 0) == 574L,
            nrow(unique(out[c("dataset", "series")])) == 8L,
            nrow(unique(out[c("dataset", "group")])) == 861L)
  out
}
