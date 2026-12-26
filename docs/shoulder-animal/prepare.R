# Independent field records. No model fitting or score-based filtering.
.shoulder_animal_cache <- function() file.path(dirname(tempdir()), "spatioSDM-shoulder-animal")

.shoulder_animal_fetch <- function(cache_dir, id, name, sha) {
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
  opts <- options(timeout = max(getOption("timeout"), 120L))
  tmp <- tempfile(tmpdir = cache_dir)
  on.exit({ options(opts); unlink(tmp) })
  urls <- sprintf(c("https://zenodo.org/api/records/%s/files/%s/content",
                    "https://zenodo.org/records/%s/files/%s?download=1"),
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

.shoulder_animal_rows <- function(dataset, series, group, year, km) {
  n <- length(km)
  stopifnot(length(group) == n, !anyNA(group), all(nzchar(group)),
            length(unique(group)) >= 2L, all(is.finite(km) & km >= 0),
            length(year) == n, all(is.na(year) | year == floor(year)))
  data.frame(dataset, series, group = as.character(group), year = as.integer(year),
             distance = as.numeric(km), stringsAsFactors = FALSE)
}

.shoulder_animal_km <- function(lon, lat, lon2, lat2) {
  r <- pi / 180
  a <- sin((lat - lat2) * r / 2)^2 + cos(lat * r) * cos(lat2 * r) * sin((lon - lon2) * r / 2)^2
  12742 * asin(sqrt(a))
}

prepare_shoulder_animal <- function(cache_dir = .shoulder_animal_cache()) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Please install readxl.")
  fetch <- function(...) .shoulder_animal_fetch(cache_dir, ...)
  rows <- .shoulder_animal_rows
  km <- .shoulder_animal_km

  # Preserve distances with missing completion years for static holdouts.
  d <- utils::read.delim(fetch("4075482",
    "Data_of_Intraspecific_Competition_Drives_Dispersal_of_an_Endangered_Ibis.txt",
    "d3272012975da7c35a85952ce4cbf3b387d506db499ff8220f1f90856e1dbeb0"))
  stopifnot(nrow(d) == 193L, !anyDuplicated(d$birdID), !anyNA(d$birdID),
            sum(is.na(d$dispYear)) == 26L, sum(d$dispYesNo == "phil") == 44L,
            max(abs(log10(1 + d$dispDist) - d$dispDistLog)) < 1e-9,
            identical(is.na(d$ageDisp), is.na(d$dispYear)),
            all(d$natYear + d$ageDisp == d$dispYear, na.rm = TRUE))
  ibis <- rows("crested_ibis", "Nipponia nippon", d$natYear, d$dispYear, d$dispDist)

  # Only colonies with published coordinates. RING is unique across both files.
  read_tern <- function(name, sha) {
    x <- utils::read.csv(fetch("16918052", name, sha), stringsAsFactors = FALSE)
    x[c("RING", "PLACE", "YEAR", "natal.origin", "natal.year", "age.years")]
  }
  d <- rbind(read_tern("Arctic_Terns_Known-origin-Northumberland_NESTING.csv",
                       "aab02a9ee68d6703a172db19c87491a396adf7bd2daaa49d44fbe03ba0877f97"),
             read_tern("Arctic_Terns_Known-origin-Coquet-Island-2020-to-2022_NESTING.csv",
                       "7b47892b1859cdd5751b30beb3e829164f0ecfe2f434413aaf2e4bc052c936ac"))
  stopifnot(nrow(d) == 273L, !anyNA(d), !anyDuplicated(d$RING), sum(d$natal.origin == "LNAN") == 6L,
            all(d$YEAR == d$natal.year + d$age.years))
  d <- d[d$natal.origin != "LNAN", ]
  lon <- c(INF = -1.6546, BRO = -1.6256, COQ = -1.54)
  lat <- c(INF = 55.6163, BRO = 55.6341, COQ = 55.33)
  s <- d$natal.origin
  t <- d$PLACE
  dist <- km(lon[s], lat[s], lon[t], lat[t])
  stopifnot(sum(dist == 0) == 216L, all((s == t) == (dist == 0)))
  tern <- rows("arctic_tern", "Sterna paradisaea", s, d$YEAR, dist)

  # Restrict import to movement and identification fields.
  path <- fetch("4988498", "Dispersal_malaria_DRYAD_final_datafile.csv",
                "9b3054a29c3e3a125dcf587bcded0a7efccbd901d84f78b0f009f8fa12cbf9a9")
  fields <- c("RING", "box.rearing", "recruit_capture_YEAR", "natal_year", "Breeding.x", "Breeding.y",
              "Natal..rearing..x", "Natal..rearing..y", "Natal.dispersal.distance..m.")
  cols <- names(utils::read.csv(path, nrows = 0))
  d <- utils::read.csv(path, colClasses = ifelse(cols %in% fields, NA_character_, "NULL"),
                       stringsAsFactors = FALSE)
  stopifnot(nrow(d) == 447L, !anyDuplicated(d$RING), !anyNA(d), all(fields %in% names(d)),
            all(d$recruit_capture_YEAR > d$natal_year))
  metres <- with(d, sqrt((Breeding.x - Natal..rearing..x)^2 + (Breeding.y - Natal..rearing..y)^2))
  stopifnot(max(abs(metres - d$Natal.dispersal.distance..m.)) < 5.1e-7)
  tit <- rows("wytham_blue_tit", "Cyanistes caeruleus", d$box.rearing, d$recruit_capture_YEAR,
              d$Natal.dispersal.distance..m. / 1000)

  # A different tawny owl project from the Finnish data. Never resolve a
  # conflicting ring by choosing one of its reported distances.
  path <- fetch("4983650", "Tawny owl Dispersal distance recruits.xlsx",
                "e5a7819c3e7edc4bd14697e511e8660e28ecc2a2dbb369dc400e0bcd8c8123db")
  d <- as.data.frame(readxl::read_excel(path, na = "NA"))[1:4]
  stopifnot(nrow(d) == 170L, length(unique(d[[1]])) == 159L, sum(is.na(d[[2]])) == 3L)
  d <- unique(d)
  conflict <- duplicated(d[[1]]) | duplicated(d[[1]], fromLast = TRUE)
  d <- d[!is.na(d[[2]]) & !conflict, ]
  birth <- as.integer(sub(".*A", "", d$BroodID))
  stopifnot(nrow(d) == 153L, !anyNA(d), !anyNA(birth), all(d$YEAR >= birth),
            sum(d$YEAR == birth) == 9L, round(max(d[[2]]) / 1000, 2) == 23.63)
  d$YEAR[d$YEAR == birth] <- NA_integer_
  owl <- rows("swiss_tawny_owl", "Strix aluco", d$BroodID, d$YEAR, d[[2]] / 1000)

  # Repeated nest visits share the same endpoints. Use the first recorded
  # nesting event only. Never substitute a later nest for a missing distance.
  path <- fetch("4960593", "nests_success_data for Dryad.csv",
                "3ab9f8badcccd09e4bbdef89187ca0153196e5cc38895bfbce567276b53d6225")
  d <- utils::read.csv(path, stringsAsFactors = FALSE)
  a <- unique(d[d$nestorder == 1L, c("unique_id", "Year.NP..x", "NATAL_LOC", "Area.NP..x", "distmoved")])
  stopifnot(nrow(d) == 864L, nrow(a) == 146L, !anyDuplicated(a$unique_id), !anyNA(a$unique_id),
            sum(is.na(a$distmoved)) == 19L)
  a <- a[!is.na(a$distmoved), ]
  stopifnot(!anyNA(a), all(a$NATAL_LOC != a$Area.NP..x))
  kite <- rows("florida_snail_kite", "Rostrhamus sociabilis", a$NATAL_LOC, a$Year.NP..x, a$distmoved)

  # unicapt.txt is a serialized data frame. Verify the file hash, parse only
  # the expected data literal, and never source a remote analysis script.
  path <- fetch("5004182", "unicapt.txt",
                "bcca59c13aaec411ef554b2a9b0f77102aaf03d0694704a2bf085afa89c98a5e")
  expr <- parse(file = path)
  stopifnot(length(expr) == 1L, identical(expr[[1]][[1]], as.name("<-")),
            identical(expr[[1]][[2]], as.name("unicapt.dat")),
            all(all.names(expr[[1]][[3]]) %in% c("structure", "list", "c", "-")))
  d <- eval(expr[[1]][[3]], envir = new.env(parent = baseenv()))
  stopifnot(nrow(d) == 1215L, !anyNA(d), !anyDuplicated(d[c("codeobstot", "Date")]),
            !any(duplicated(d$codeobstot) & !duplicated(d[c("codeobstot", "Lat_marq", "Lon_marq")])),
            all(d$Date > as.integer(format(as.Date(d$Date_marq, "%d/%m/%Y"), "%Y"))))
  d$km <- with(d, km(Lon, Lat, Lon_marq, Lat_marq))
  stopifnot(round(stats::median(d$km)) == 32, round(max(d$km)) == 627)
  d <- d[order(d$Date), ]
  d <- d[!duplicated(d$codeobstot), ]
  nest <- paste(d$Lat_marq, d$Lon_marq)
  stopifnot(nrow(d) == 814L, length(unique(nest)) == 629L)
  harrier <- rows("montagus_harrier", "Circus pygargus", match(nest, unique(nest)), d$Date, d$km)

  # One published history per female. The initial nonzero entry is
  # the natal site inserted one occasion before the first observed pup.
  path <- fetch("5013351", "SEAK.prn",
                "578c7da624d5cd2d7f075357cd7b23c3b22bde2e2b382923446274751417bfc2")
  d <- utils::read.table(path, header = TRUE, colClasses = c("character", "integer"))
  i <- as.integer(regexpr("[^0]", d$ch))
  a <- substring(d$ch, i, i)
  b <- substring(d$ch, i + 1L, i + 1L)
  year <- 2001L + i
  stopifnot(nrow(d) == 369L, all(nchar(d$ch) == 15L), all(i >= 1L & i <= 14L),
            all(year - d$byr >= 4L), all(a %in% c("F", "H", "V", "W")),
            all(b %in% c("F", "H", "V", "W", "Z")),
            all(table(factor(a, levels = c("F", "H", "V", "W"))) == c(220, 67, 22, 60)),
            all(b[a == "V"] == "V"), sum(a == b) == 310L)
  # US 50 CFR part 226 (2024), geographic reference points. Use the
  # midpoint of the two boundary coordinates for Forrester and Hazy.
  lat <- c(F = 54 + 51.75/60, H = 55 + 51.75/60, W = 57 + 38/60,
           V = 58 + 14.5/60, Z = 56 + 43/60)
  lon <- -c(F = 133 + 33.75/60, H = 134 + 34.5/60, W = 136 + 15.5/60,
            V = 136 + 45.5/60, Z = 135 + 20.5/60)
  seal <- rows("steller_sea_lion", "Eumetopias jubatus", a, year,
               km(lon[a], lat[a], lon[b], lat[b]))

  out <- rbind(ibis, tern, tit, owl, kite, harrier, seal)
  rownames(out) <- NULL
  stopifnot(nrow(out) == 2370L, sum(is.na(out$year)) == 35L, sum(out$distance == 0) == 528L)
  out
}

# Diagnostic only. The archived settlement file exceeds the number of
# continuously monitored individuals reported in the associated article.
prepare_shoulder_houbara <- function(cache_dir = .shoulder_animal_cache()) {
  path <- .shoulder_animal_fetch(cache_dir, "4978115", "datafiles_Hardouinetal.zip",
    "28710da14336a03b31480c325c372067fd39c19102329c79f5c25fc539855ec5")
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  x <- utils::unzip(path, "settlement_distance.xlsx", exdir = tmp)
  d <- as.data.frame(readxl::read_excel(x))
  stopifnot(nrow(d) == 167L, !anyDuplicated(d$ID), !anyNA(d$ID), all(d$AgeR <= d$AgeRepro))
  .shoulder_animal_rows("morocco_houbara", "Chlamydotis undulata", d$Site,
                        rep(NA_integer_, nrow(d)), d$Settlement_Distance)
}
