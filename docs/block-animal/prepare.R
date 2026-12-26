# Independent field records. No model fitting or score-based filtering.
.block_animal_cache <- function() file.path(dirname(tempdir()), "spatioSDM-block-animal")

.block_animal_fetch <- function(cache_dir, id, name, sha) {
  if (!dir.exists(cache_dir) && !dir.create(cache_dir, recursive = TRUE))
    stop("Cannot create cache directory.")
  checksum <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE)) stop("Please install digest.")
    function(file) digest::digest(file = file, algo = "sha256")
  }
  target <- file.path(cache_dir, paste0(id, "_", name))
  if (file.exists(target)) {
    if (checksum(target) != sha) stop("Checksum failed: ", target)
    return(target)
  }
  opts <- options(timeout = max(getOption("timeout"), if (id == "8361462") 900L else 120L))
  tmp <- tempfile(tmpdir = cache_dir)
  on.exit({ options(opts); unlink(tmp) })
  urls <- sprintf(c("https://zenodo.org/records/%s/files/%s?download=1",
                    "https://zenodo.org/api/records/%s/files/%s/content"),
                  id, utils::URLencode(name, reserved = TRUE))
  for (url in urls) {
    rc <- tryCatch(suppressWarnings(utils::download.file(url, tmp, mode = "wb", quiet = TRUE)),
                   error = function(e) 1L)
    if (rc == 0L && file.exists(tmp) && checksum(tmp) == sha) {
      if (!file.rename(tmp, target)) stop("Cannot cache ", target)
      return(target)
    }
  }
  stop("Could not obtain the verified file: ", name)
}

.block_animals <- function(dataset, series, distance, year) {
  stopifnot(!anyNA(year), all(is.finite(distance) & distance >= 0))
  data.frame(dataset = dataset, series = series, group = as.character(year),
             distance = as.numeric(distance), year = as.integer(year), stringsAsFactors = FALSE)
}

# Retain the earliest adjacent pair. Do not interpolate across gaps.
.block_adjacent <- function(a, dataset, species, unit_m = 1) {
  stopifnot(!anyNA(a), !anyDuplicated(a[c("id", "year")]))
  a <- a[order(a$id, a$year, method = "radix"), ]
  j <- seq_len(nrow(a) - 1L)
  j <- j[a$id[j] == a$id[j + 1L] & a$year[j + 1L] == a$year[j] + 1L]
  j <- j[!duplicated(a$id[j])]
  km <- sqrt((a$x[j + 1L] - a$x[j])^2 + (a$y[j + 1L] - a$y[j])^2) * unit_m / 1000
  .block_animals(dataset, species, km, a$year[j + 1L])
}

.block_winter <- function(path) {
  # Follow the source script's Nov 1 to Mar 1 window, primary flock grid cell,
  # six sightings and 10 m grid. Only numbered bands in that winter's roster.
  env <- new.env(parent = emptyenv())
  load(path, envir = env)
  grid <- env$coordinates
  stopifnot(!anyDuplicated(grid$Location))
  winter <- function(i) {
    x <- env[[sprintf("flock%02d", i)]]
    id <- as.character(env[[sprintf("attr%02d", i)]]$Bird.ID)
    j <- grep("^bird[.]id", names(x))
    ids <- as.character(unlist(lapply(x[j], as.character), use.names = FALSE))
    row <- rep(seq_len(nrow(x)), times = length(j))
    date <- as.Date(x$date, "%m/%d/%y")
    start <- as.Date(sprintf("%d-11-01", 2000L + i))
    stop_at <- as.Date(sprintf("%d-03-01", 2001L + i))
    g <- match(x$location1, grid$Location)
    ok <- !is.na(g) & !is.na(date) & date >= start & date <= stop_at
    use <- which(ok[row] & grepl("^[0-9]+$", ids) & ids %in% id)
    a <- unique(data.frame(id = ids[use], row = row[use], g = g[row[use]]))
    a <- a[ave(a$row, a$id, FUN = length) >= 6L, ]
    data.frame(id = unique(a$id), year = 2001L + i,
               x = as.numeric(tapply(grid$x.euclidean[a$g], factor(a$id, levels = unique(a$id)), mean)),
               y = as.numeric(tapply(grid$y.euclidean[a$g], factor(a$id, levels = unique(a$id)), mean)))
  }
  a <- do.call(rbind, lapply(9:18, winter))
  stopifnot(nrow(a) == 580L, length(unique(a$id)) == 357L)
  .block_adjacent(a, "golden_crowned_sparrow", "Zonotrichia atricapilla", unit_m = 10)
}

.block_devils <- function(fetch) {
  # Use only sites with six-digit eastings throughout. Work entirely in the
  # published relative coordinates, joining each session to its own trap file.
  records <- fetch("5007539", "Tasmanian devil collated capture histories.xlsx",
    "d491c7d5101888f16953aecda222a6ca84e8a450d46970f7cab8123925122397")
  keys <- c(Granville = "ea913ae9541c3a1faa53fa73e91193620768829d90b005520c4de499d124ef32",
            Narawntapu = "c7b14169b49e21be46e9f4a7c87fef6af777eab2e89e35db2a1b855d6001054b",
            wukalina = "051f5c2b0d538ef78c6ef74e99b803ccf8483cb26c525ae4d63f294374c05b19")
  read_site <- function(site) {
    file <- fetch("5007539", paste0(site, " collated trap files for Tasmanian devils TL.xlsx"),
                  keys[[site]])
    x <- readxl::read_excel(records, sheet = site, skip = 2, col_types = "text")
    x <- as.data.frame(x[, 1:4])
    names(x) <- c("code", "id", "night", "trap")
    tokens <- do.call(rbind, strsplit(x$code, "_", fixed = TRUE))
    x$year <- as.integer(sub("^07BB$", "2007", tokens[, 4]))
    x$session <- as.integer(tokens[, 2])
    x$night <- as.integer(x$night)
    x$trap <- toupper(x$trap)
    x$site <- site
    sheets <- readxl::excel_sheets(file)
    stopifnot(all(sheets[x$session] == paste0(tokens[, 3], substr(x$year, 3, 4))))
    do.call(rbind, lapply(seq_along(sheets), function(j) {
      t <- readxl::read_excel(file, sheet = j, col_types = "text")
      grid <- unique(data.frame(trap = toupper(t[[1]]), x = as.numeric(t[[2]]),
                                y = as.numeric(t[[3]])))
      stopifnot(!anyDuplicated(grid$trap), !anyNA(grid), all(grid$x >= 1e5 & grid$x < 1e6))
      d <- x[x$session == j, ]
      loc <- match(d$trap, grid$trap)
      stopifnot(!anyNA(loc))
      d$x <- grid$x[loc]
      d$y <- grid$y[loc]
      d
    }))
  }
  x <- do.call(rbind, lapply(names(keys), read_site))
  stopifnot(nrow(x) == 2306L)
  x <- x[grepl("^[0-9]{15}$", x$id), ]
  stopifnot(nrow(x) == 2290L, length(unique(x$id)) == 594L,
            all(tapply(x$site, x$id, function(g) length(unique(g)) == 1L)))
  x <- unique(x[order(x$id, x$session, x$night, method = "radix"), ])
  key <- x[c("id", "code", "night")]
  x$tied <- duplicated(key) | duplicated(key, fromLast = TRUE)
  x <- x[!duplicated(key), ]
  # First session with at least two distinct capture nights for each chip.
  j <- which(!duplicated(x[c("id", "code")]))
  j <- j[diff(c(j, nrow(x) + 1L)) >= 2L]
  j <- j[!duplicated(x$id[j])]
  stopifnot(length(j) == 398L)
  # Drop conflicting endpoints; never select a later pair to replace them.
  j <- j[!x$tied[j] & !x$tied[j + 1L]]
  a <- x[j, ]
  b <- x[j + 1L, ]
  stopifnot(!anyDuplicated(a$id), all(a$id == b$id & a$code == b$code & a$night < b$night),
            sum(b$night - a$night == 1) == 164L)
  km <- sqrt((b$x - a$x)^2 + (b$y - a$y)^2) / 1000
  .block_animals("tasmanian_devil", "Sarcophilus harrisii", km, b$year)
}

prepare_block_animal <- function(cache_dir = .block_animal_cache()) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Please install readxl.")
  fetch <- function(...) .block_animal_fetch(cache_dir, ...)
  t <- utils::read.delim(fetch("4992291", "Leedale_2018_data_B_breedgenloc.txt",
    "0b3bb263b008c630b3f2524a1ca72e2388c07d1e9e1cef619dff25d27c648f1b"))
  stopifnot(nrow(t) == 1719L, !anyDuplicated(t[c("ID", "Year")]),
            all(tapply(t$Sex, t$ID, function(s) length(unique(s)) == 1L)))
  # One female per breeding pair. Do not duplicate a movement for its mate.
  t <- with(t[t$Sex == "F", ], data.frame(id = ID, year = Year, x = Easting, y = Northing))
  s <- utils::read.delim(fetch("5000104", "Main_Dataset.txt",
    "fe25cc7c27409937b7c765ef6b5bef3095ba79c5434ab0d5878723242b09d207"), skip = 39)
  stopifnot(nrow(s) == 1040L, all(s$female.animal_Num == s$female.factor_Num))
  s <- with(s, data.frame(id = female.animal_Num, year = year, x = UTM_X, y = UTM_Y))
  birds <- .block_winter(fetch("8300469", "gcsp_datasets.rdat",
    "3b7aeafb1fb8197c11155f7c434d084bff7b6af6d4b879096e2c10a34f7eab1f"))
  out <- list(.block_adjacent(t, "long_tailed_tit", "Aegithalos caudatus"),
              .block_adjacent(s, "song_sparrow", "Melospiza melodia"),
              birds, .block_devils(fetch))
  stopifnot(all(vapply(out, nrow, integer(1)) == c(174, 256, 132, 397)),
            all(vapply(out, function(x) length(unique(x$year)), integer(1)) == c(22, 33, 9, 13)),
            all(vapply(out, function(x) sum(x$distance == 0), integer(1)) == c(2, 7, 0, 27)))
  x <- do.call(rbind, out)
  x <- x[order(x$dataset, x$year, method = "radix"), ]
  rownames(x) <- NULL
  x
}

# Separate sensitivity analysis only. The archived table is incomplete
# relative to the associated README, and the endpoint is migratory movement.
prepare_block_ducks <- function(cache_dir = .block_animal_cache()) {
  path <- .block_animal_fetch(cache_dir, "8361462", "ENC_6sp_PrairieDucks_filtered.csv",
    "f975ed3ef9e4b394d505e4c830b690f524ec9b2ac02642d333d87514e292c16c")
  fields <- c("ORIGINAL_BAND", "DISTANCE", "SP", "BANDING_YEAR", "ENCOUNTER_YEAR",
              "BANDING_MONTH", "ENCOUNTER_MONTH", "BANDING_DAY", "ENCOUNTER_DAY",
              "E_CREATE_YEAR")
  header <- names(utils::read.csv(path, nrows = 0, fileEncoding = "latin1"))
  r <- utils::read.csv(path, colClasses = ifelse(header %in% fields, NA, "NULL"),
                       fileEncoding = "latin1", stringsAsFactors = FALSE)
  stopifnot(nrow(r) == 159739L, sum(is.na(r$ORIGINAL_BAND)) == 1L)
  # Dates with an unknown banding day are admissible only in earlier months.
  use <- with(r, BANDING_YEAR == ENCOUNTER_YEAR & E_CREATE_YEAR >= ENCOUNTER_YEAR &
                (BANDING_MONTH < ENCOUNTER_MONTH |
                   BANDING_MONTH == ENCOUNTER_MONTH & BANDING_DAY < ENCOUNTER_DAY))
  r <- r[which(use), ]
  stopifnot(nrow(r) == 61681L, !anyNA(r$ORIGINAL_BAND), !anyDuplicated(r$ORIGINAL_BAND),
            all(is.finite(r$DISTANCE) & r$DISTANCE >= 0))
  species <- names(sort(table(r$SP), decreasing = TRUE))[1:4]
  stopifnot(identical(species, c("MALL", "BWTE", "GWTE", "GADW")))
  r <- r[r$SP %in% species, ]
  r <- r[order(r$SP, r$E_CREATE_YEAR, r$ORIGINAL_BAND, method = "radix"), ]
  g <- paste0(r$SP, "_", r$E_CREATE_YEAR)
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) rm(".Random.seed", envir = .GlobalEnv)
    else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  })
  set.seed(20261226L, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")
  strata <- split(seq_len(nrow(r)), factor(g, levels = unique(g)))
  i <- unlist(lapply(strata, function(j) j[sample.int(length(j), min(30L, length(j)))]),
              use.names = FALSE)
  z <- r[i, ]
  stopifnot(nrow(z) == 4901L, length(strata) == 228L, sum(z$DISTANCE == 0) == 160L,
            sum(z$E_CREATE_YEAR > z$ENCOUNTER_YEAR) == 2609L,
            max(table(g[i])) == 30L, !anyDuplicated(z$ORIGINAL_BAND))
  .block_animals("prairie_ducks", z$SP, z$DISTANCE * 1.609344, z$E_CREATE_YEAR)
}
