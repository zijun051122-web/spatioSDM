# Source from project root. No raw tags, locations or coordinates are exported.
prepare_transferable_field <- function(cache = file.path(dirname(tempdir()),
                                                          "spatioSDM-transferable-field")) {
  if (!dir.exists(cache) && !dir.create(cache, recursive = TRUE)) stop("Cannot create cache")
  old <- options(timeout = max(180L, getOption("timeout")))
  on.exit(options(old), add = TRUE)
  fetch <- function(name, hash, urls) {
    dest <- file.path(cache, name)
    if (!file.exists(dest)) {
      tmp <- tempfile(tmpdir = cache)
      on.exit(unlink(tmp))
      python <- Sys.which("python")
      if (nzchar(python)) {
        downloader <- paste("import requests,sys; r=requests.get(sys.argv[1],timeout=60);",
                            "r.raise_for_status(); open(sys.argv[2], 'wb').write(r.content)")
        for (url in urls) {
          status <- tryCatch(system2(python, c("-c", shQuote(downloader), shQuote(url), shQuote(tmp)),
                                     stdout = FALSE, stderr = FALSE), error = function(e) 1L)
          if (status == 0L && file.exists(tmp) && tools::md5sum(tmp) == hash &&
              file.rename(tmp, dest)) return(dest)
        }
      }
      for (url in urls) {
        status <- tryCatch(suppressWarnings(utils::download.file(url, tmp, mode = "wb", quiet = TRUE)),
                           error = function(e) 1L)
        if (status == 0L && file.exists(tmp) && tools::md5sum(tmp) == hash &&
            file.rename(tmp, dest)) break
      }
    }
    if (!file.exists(dest) || tools::md5sum(dest) != hash) stop("Cannot verify ", dest)
    dest
  }
  zen <- function(id, name, hash) {
    urls <- sprintf(c("https://zenodo.org/records/%d/files/%s?download=1",
                      "https://zenodo.org/api/records/%d/files/%s/content"), id, name)
    fetch(paste(id, basename(name), sep = "-"), hash, urls)
  }
  rows <- function(dataset, series, group, year, distance) {
    stopifnot(!anyNA(series), !anyNA(group), !anyNA(year), all(is.finite(distance)), all(distance >= 0))
    data.frame(dataset = dataset, series = series, group = as.character(group),
               year = as.integer(year), distance = distance, stringsAsFactors = FALSE)
  }

  # DiLeo et al. Genetic assignment, not a recapture. An ID can have two
  # destination records and their chronological order is not known.
  path <- zen(6612907, "fullsibfamLevelData.csv", "c054aaff5eeb4f4856ffd7eeaf2b393f")
  x <- read.csv(path, stringsAsFactors = FALSE)
  positive <- x$dispersalBin == 1
  stopifnot(nrow(x) == 799L, all(x$YearTo == x$YearFrom + 1L), !anyNA(x$fullsibfam),
            all(positive == (x$PatchFrom != x$PatchTo)),
            all(positive == (x$dispersalDistance > 0)), sum(positive) == 498L,
            sum(table(x$fullsibfam) == 2) == 39L)
  # The paper's annual means and maximum are in km. The README says metres.
  yearly <- tapply(x$dispersalDistance[positive], x$YearTo[positive], mean)
  stopifnot(round(yearly["2008"], 2) == 0.60, round(yearly["2012"], 2) == 1.68,
            round(max(x$dispersalDistance), 1) == 10.3)
  z <- x[!duplicated(x$fullsibfam) & !duplicated(x$fullsibfam, fromLast = TRUE), ]
  butterfly <- rows("DiLeo2022", "Melitaea_cinxia", z$PatchFrom, z$YearTo, z$dispersalDistance)
  stopifnot(nrow(butterfly) == 721L, length(unique(butterfly$group)) == 120L,
            sum(butterfly$distance == 0) == 280L)

  # LaRoque et al. First confirmed adjacent-survey pair for each PIT tag.
  # One survey was missed, so 5 and 7 are consecutive actual occasions.
  # The pinned CSV is byte-identical to the file in Zenodo release 17870953.
  path <- fetch("17870953-data_cmr_src.csv", "2ed3157cbae29ab96ef48b04df0b1036",
                sprintf("https://raw.githubusercontent.com/aterui/public-proj_cmr-movement/%s/data_raw/data_cmr_src.csv",
                        c("4dca576", "v1.0.0")))
  raw <- read.csv(path, colClasses = "character", stringsAsFactors = FALSE)
  target <- c("bluehead_chub", "creek_chub", "green_sunfish", "redbreast_sunfish")
  x <- subset(raw, !is.na(Tag_ID2) & Mortality == "n" & Species %in% target)
  x$Section <- as.integer(x$Section)
  x$Occasion <- as.integer(x$Occasion)
  x$when <- as.POSIXct(paste(x$Date, x$Time), format = "%m/%d/%Y %H:%M:%OS", tz = "UTC")
  stopifnot(nrow(raw) == 3610L, !anyNA(x$when), all(x$Section %in% 1:43),
            identical(sort(unique(x$Occasion)), setdiff(1:16, 6L)))
  x <- x[order(x$Tag_ID2, x$Occasion, x$when), ]
  x <- x[!duplicated(x[c("Tag_ID2", "Occasion")], fromLast = TRUE), ]
  visit <- match(x$Occasion, sort(unique(x$Occasion)))
  i <- which(x$Tag_ID2[-1] == x$Tag_ID2[-nrow(x)] & diff(visit) == 1L)
  stopifnot(all(x$Species[i] == x$Species[i + 1L]), all(x$when[i] < x$when[i + 1L]))
  i <- i[x$Recap[i + 1L] == "y"]
  i <- i[!duplicated(x$Tag_ID2[i])]
  stream <- rows("LaRoque2026", x$Species[i], x$Section[i],
                 format(x$when[i + 1L], "%Y", tz = "UTC"),
                 abs(x$Section[i + 1L] - x$Section[i]) * 10 / 1000)
  stopifnot(nrow(stream) == 272L, length(unique(stream$group)) == 39L,
            sum(stream$distance == 0) == 85L)

  # Letcher. Use only the two naturally reproducing trout species. Measure
  # the net displacement from first capture as age-0 to first recapture
  # in the next calendar year. Never substitute a later same-branch record.
  url <- "https://www.sciencebase.gov/catalog/file/get/66cc8fe5d34e98e8a9243552?"
  path <- fetch("cdWB_electro_DR.csv", "94ed1b1f74ef6b57cc08a6a817737d2b",
                paste0(url, c("name=cdWB_electro_DR.csv",
                              "f=__disk__e6%2F83%2F28%2Fe68328a921a5fc7ae2af1882bfa91dd778f78183")))
  keep <- c("species", "cohort", "river", "tag", "aliveOrDead", "section", "lagSection",
            "riverMeter", "distMoved", "year", "season", "sampleNumber", "isYOY", "ageInSamples")
  nm <- names(read.csv(path, nrows = 0))
  classes <- ifelse(nm %in% keep, ifelse(nm == "tag", "character", NA), "NULL")
  w <- read.csv(path, colClasses = classes, stringsAsFactors = FALSE)
  # Despite its metadata, distMoved equals a count of sections, NOT metres.
  check <- !is.na(w$distMoved)
  stopifnot(nrow(w) == 91103L, sum(check) == 35252L,
            all(w$distMoved[check] == w$section[check] - w$lagSection[check]))
  x <- subset(w, !is.na(tag) & species %in% c("bkt", "bnt") & aliveOrDead == "alive")
  stopifnot(!anyDuplicated(x[c("tag", "sampleNumber")]))
  x <- x[order(x$tag, x$sampleNumber), ]
  a <- subset(x, year == cohort & ageInSamples %in% 0:2 & isYOY)
  b <- subset(x, year == cohort + 1 & ageInSamples %in% 3:6)
  a <- a[!duplicated(a$tag), ]
  b <- b[!duplicated(b$tag), ]
  j <- match(a$tag, b$tag)
  a <- a[!is.na(j), ]
  b <- b[j[!is.na(j)], ]
  stopifnot(nrow(a) == 5452L, all(a$species == b$species), all(a$cohort == b$cohort),
            all(a$year + 1L == b$year), all(a$tag == b$tag))
  ok <- a$river == b$river & is.finite(a$riverMeter) & is.finite(b$riverMeter)
  # Pseudonymize section keys. The same section number can refer to different reaches.
  site <- paste(a$river[ok], a$riverMeter[ok])
  groups <- sprintf("reach_%03d", match(site, sort(unique(site), method = "radix")))
  west <- rows("Letcher2024", a$species[ok], groups, b$year[ok],
               abs(b$riverMeter[ok] - a$riverMeter[ok]) / 1000)
  stopifnot(nrow(west) == 5261L, length(unique(west$group)) == 91L,
            sum(west$distance == 0) == 2507L)
  out <- rbind(butterfly, stream, west)
  rownames(out) <- NULL
  out
}
