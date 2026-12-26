# Independent data sources, no model fitting or scoring. Run from source root.
prepare_transfer_animal <- function(
    cache_dir = file.path(dirname(tempdir()), "spatioSDM-transfer-animal")) {
  if (!dir.exists(cache_dir) && !dir.create(cache_dir, recursive = TRUE))
    stop("Cannot create cache directory: ", cache_dir)
  sha256 <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE))
      stop("Install 'digest' to check SHA-256 on this version of R.")
    function(path) digest::digest(file = path, algo = "sha256")
  }
  fetch <- function(record, name, expected) {
    path <- file.path(cache_dir, name)
    if (file.exists(path)) {
      if (sha256(path) != expected) stop("Invalid checksum: ", path)
      return(path)
    }
    tmp <- tempfile(tmpdir = cache_dir)
    on.exit(unlink(tmp))
    urls <- sprintf(c("https://zenodo.org/api/records/%s/files/%s/content",
                      "https://zenodo.org/records/%s/files/%s?download=1"),
                    record, utils::URLencode(name, reserved = TRUE))
    for (url in urls) {
      status <- tryCatch(utils::download.file(url, tmp, mode = "wb", quiet = TRUE),
                         error = function(e) 1L)
      if (status == 0L && file.exists(tmp) && sha256(tmp) == expected) {
        if (!file.rename(tmp, path)) stop("Cannot cache ", path)
        return(path)
      }
    }
    stop("Could not retrieve a verified copy of ", name, " from Zenodo.")
  }
  rows <- function(dataset, series, group, km, year = rep(NA_integer_, length(km))) {
    n <- length(km)
    stopifnot(n > 0, length(group) == n, !anyNA(group), length(year) == n,
              all(is.finite(km)), all(km >= 0))
    i <- order(group, seq_len(n), method = "radix")
    data.frame(dataset = dataset, series = series, group = as.character(group[i]),
               distance = km[i], year = as.integer(year[i]), stringsAsFactors = FALSE)
  }

  # First recorded breeding dispersal per individual, grouped by confirmation year.
  owl <- utils::read.csv(fetch("4118589", "dispersalDistanceData_aug282019.csv",
    "c4079e4ce7d617c3dea3065850dd0e78a4be49cdcdba0c4a533617448a7ef0cf"))
  stopifnot(nrow(owl) == 2158L, !anyNA(owl$BIRD), !anyNA(owl$YR),
            !anyDuplicated(owl[c("BIRD", "YR")]), length(unique(owl$AREA)) == 8L)
  owl <- owl[owl$YR == stats::ave(owl$YR, owl$BIRD, FUN = min), ]
  stopifnot(nrow(owl) == 1302L, !anyDuplicated(owl$BIRD), setequal(owl$YR, 1990:2017))

  # Between-season displacement. Exclude ambiguous earliest records as a set.
  piping <- utils::read.csv(fetch("8321929", "2012-2019_Between_Season_Dispersal.csv",
    "daff8c56a6befdc87556d05798abf4aa591f27af8e7604789cf00da188a4be50"))
  stopifnot(nrow(piping) == 233L, length(unique(piping$BandID)) == 127L,
            !anyNA(piping$Year), !anyNA(piping$BandID))
  first <- stats::ave(piping$Year, piping$BandID, FUN = min)
  piping <- piping[piping$Year == first, ]
  ambiguous <- duplicated(piping$BandID) | duplicated(piping$BandID, fromLast = TRUE)
  stopifnot(sum(ambiguous) == 8L, setequal(piping$BandID[ambiguous], c(70, 92, 96, 112)))
  piping <- piping[!ambiguous, ]
  stopifnot(nrow(piping) == 123L, !anyDuplicated(piping$BandID),
            setequal(piping$Year, 2012:2018))

  # Within-season dispersal. Read just one CSV from the verified zip.
  archive <- fetch("3967712", "Halimubieke et al 2019 ecology and evolution data.zip",
    "9c28064c8e99d3a55964ef3409ac26920338d6f4b0bf6da79872576102e03486")
  member <- "Halimubieke et al 2019 ecology and evolution data/Within year full.csv"
  snowy <- utils::read.csv(unz(archive, member), colClasses = "character")
  a <- snowy[snowy$breeding_attempt == "1", ]
  b <- snowy[snowy$breeding_attempt == "2", ]
  stopifnot(nrow(snowy) == 298L, nrow(a) == 149L, nrow(b) == 149L,
            identical(a$focal_indi, b$focal_indi), identical(a$year, b$year),
            !anyNA(a$focal_indi), !anyNA(a$year), !anyNA(a$Nest_ID), !anyNA(b$Nest_ID),
            !anyDuplicated(a[c("focal_indi", "year")]), length(unique(a$focal_indi)) == 111L)
  y <- as.integer(a$year)
  meters <- as.numeric(a$nest_dist)
  check <- sqrt((as.numeric(b$easting) - as.numeric(a$easting))^2 +
                (as.numeric(b$northing) - as.numeric(a$northing))^2)
  stopifnot(sum(is.na(meters)) == 2L, identical(is.na(check), is.na(meters)),
            identical(meters, as.numeric(b$nest_dist_x)),
            max(abs(check - meters), na.rm = TRUE) < 1e-6)

  # An unchanged pair has the same movement recorded for each partner. Require
  # this to be the first year for every focal bird involved, then count it once.
  movement <- paste(a$Nest_ID, b$Nest_ID, sep = "/")
  first <- y == stats::ave(y, a$focal_indi, FUN = min)
  eligible <- stats::ave(as.integer(first), movement, FUN = min) == 1L
  keep <- eligible & !duplicated(movement) & !is.na(meters)
  stopifnot(sum(table(movement) == 2L) == 24L,
            all(tapply(meters, movement, function(x) length(unique(x)) == 1L)),
            !anyDuplicated(a$focal_indi[eligible]), !anyDuplicated(movement[keep]),
            sum(keep) == 89L, setequal(y[keep], 2006:2011))

  # Published absolute stream displacement, with an independent endpoint check.
  salamander <- utils::read.csv(fetch("6819204", "Dispersal.csv",
    "322f8e7fa7caba404941c6bd9889678b39205b0ba70b20eac038474f211d3bca"))
  delta <- salamander$final_location - salamander$initial_location
  err <- abs(delta - salamander$raw_distance)
  stopifnot(nrow(salamander) == 663L, !anyNA(salamander$id), !anyDuplicated(salamander$id),
            length(unique(salamander$stream)) == 5L,
            all(salamander$absolute_distance == abs(salamander$raw_distance)),
            sum(err == 0) == 659L, sum(err == 1) == 4L,
            sum(salamander$absolute_distance == 0) == 186L)

  rbind(
    rows("northern_spotted_owl", "Strix occidentalis caurina", owl$YR, owl$DIST, owl$YR),
    rows("piping_plover", "Charadrius melodus", piping$Year, piping$DistanceKM, piping$Year),
    rows("snowy_plover", "Charadrius nivosus", y[keep], meters[keep] / 1000, y[keep]),
    rows("spring_salamander", "Gyrinophilus porphyriticus", salamander$stream,
         salamander$absolute_distance / 1000)
  )
}
