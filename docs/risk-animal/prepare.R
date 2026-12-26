# Independent field observations only. No model fitting, scoring or imputation.
.risk_animal_cache <- function() file.path(dirname(tempdir()), "spatioSDM-risk-animal")

.risk_animal_fetch <- function(cache, record, name, hash, archive_prefix = NULL) {
  if (!dir.exists(cache) && !dir.create(cache, recursive = TRUE))
    stop("Cannot create cache: ", cache)
  sha256 <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE)) stop("Please install digest.")
    function(p) digest::digest(file = p, algo = "sha256")
  }
  target <- file.path(cache, paste0(record, "_", name))
  if (file.exists(target)) {
    if (sha256(target) != hash) stop("Cached checksum mismatch: ", target)
    return(target)
  }
  tmp <- tempfile(tmpdir = cache)
  on.exit(unlink(tmp))
  headers <- NULL
  if (!is.null(archive_prefix)) {
    name <- archive_prefix
    headers <- c(Range = "bytes=0-148975")
  }
  urls <- sprintf(c("https://zenodo.org/api/records/%s/files/%s/content",
                    "https://zenodo.org/records/%s/files/%s?download=1"),
                  record, utils::URLencode(name, reserved = TRUE))
  for (url in urls) {
    rc <- tryCatch(suppressWarnings(utils::download.file(url, tmp, mode = "wb",
                                                        headers = headers, quiet = TRUE)),
                   error = function(e) 1L)
    if (rc == 0L && !is.null(archive_prefix)) {
      # In this pinned ZIP the first CSV is raw DEFLATE after a directory
      # entry and a 102-byte local header. Wrap its payload in a gzip stream
      # using the local header's CRC32 and uncompressed length.
      part <- readBin(tmp, "raw", 148976L)
      if (length(part) != 148976L ||
          !identical(part[115:186], charToRaw(
            "EvolutionaryPotential_NatalDispersal_BlueTit/Datasets/data_dispersal.csv"))) next
      stream <- c(as.raw(c(31, 139, 8, 0, 0, 0, 0, 0, 0, 255)),
                  part[187:148976], part[99:102], part[107:110])
      csv <- tryCatch(memDecompress(stream, "gzip"), error = function(e) NULL)
      if (length(csv) != 568698L) next
      writeBin(csv, tmp)
    }
    if (rc == 0L && file.exists(tmp) && sha256(tmp) == hash) {
      if (!file.rename(tmp, target)) stop("Cannot save ", target)
      return(target)
    }
  }
  stop("Cannot obtain verified file ", name)
}

.risk_animal_rows <- function(dataset, series, group, km, year) {
  stopifnot(length(group) == length(km), all(is.finite(km) & km >= 0), !anyNA(group))
  x <- data.frame(dataset = dataset, series = series, group = as.character(group),
                  distance = as.numeric(km), year = as.integer(year), stringsAsFactors = FALSE)
  x[order(x$year, x$group, method = "radix"), ]
}

.risk_animal_first <- function(d, id, order_by) {
  stopifnot(!anyNA(id), !anyNA(order_by), !anyDuplicated(data.frame(id, order_by)))
  i <- order(id, order_by, method = "radix")
  d[i[!duplicated(id[i])], , drop = FALSE]
}

.risk_animal_whimbrel <- function(path) {
  # Only females, to avoid counting the same pair's nest movements twice.
  mark <- readxl::read_excel(path, sheet = "Observations 2010 - 2014")
  xy <- readxl::read_excel(path, sheet = "Nest Locations 2010 - 2014", na = "NA")
  id <- xy[["Band Number"]]
  key <- mark[["Band Number"]]
  stopifnot(length(id) == 90L, !anyNA(id), !anyDuplicated(id), !anyDuplicated(key),
            setequal(id, key), sum(mark$Sex == "F") == 43L)
  female <- mark$Sex[match(id, key)] == "F"
  y <- 2010:2014
  lat <- as.matrix(xy[female, paste(y, "Nest Latitude")])
  lon <- as.matrix(xy[female, paste(y, "Nest Longitude")])
  stopifnot(all(is.na(lat) == is.na(lon)), all(abs(lat) < 90, na.rm = TRUE),
            all(abs(lon) <= 180, na.rm = TRUE))
  pair <- which(!is.na(lat[, 1:4]) & !is.na(lat[, 2:5]), arr.ind = TRUE)
  # which(..., arr.ind=TRUE) traverses year columns in ascending order.
  a <- pair[!duplicated(pair[, 1]), , drop = FALSE]
  b <- cbind(a[, 1], a[, 2] + 1L)
  year <- y[b[, 2]]
  stopifnot(nrow(pair) == 34L, nrow(a) == 20L,
            !anyDuplicated(data.frame(year, lat[a], lon[a])),
            !anyDuplicated(data.frame(year, lat[b], lon[b])))
  rad <- pi / 180
  h <- sin((lat[b] - lat[a]) * rad / 2)^2 +
    cos(lat[a] * rad) * cos(lat[b] * rad) * sin((lon[b] - lon[a]) * rad / 2)^2
  .risk_animal_rows("whimbrel", "Numenius phaeopus", year, 12742 * asin(sqrt(h)), year)
}

.risk_animal_borneo <- function(path) {
  x <- utils::read.csv(path, stringsAsFactors = FALSE)
  x$date <- as.Date(x$Date, format = "%d/%m/%Y")
  a <- x[x$New == 1, ]
  b <- x[x$Recap == 1, ]
  i <- match(b$UniqueNoALL, a$UniqueNoALL)
  stopifnot(nrow(x) == 2597L, nrow(a) == 1666L, !anyDuplicated(a$UniqueNoALL),
            all(x$New + x$Recap == 1), !anyNA(i), all(b$date >= a$date[i]),
            all(b$SiteNo == a$SiteNo[i]), all(b$SpeciesCode == a$SpeciesCode[i]))
  # When date and day are tied, prioritize a movement starting at the marked
  # trap and ending at the capture trap. Never use distance to break ties.
  b$conflict <- b$TrapMove != 100 * a$TrapNo[i] + b$TrapNo
  b <- b[order(b$UniqueNoALL, b$date, b$Day, b$conflict, method = "radix"), ]
  tied <- duplicated(b[c("UniqueNoALL", "date", "Day", "conflict")], fromLast = TRUE)
  first <- which(!duplicated(b$UniqueNoALL))
  tie <- first[tied[first]]
  stopifnot(length(tie) == 1L, b$Distance[tie] == b$Distance[tie + 1L],
            b$TrapNo[tie] == b$TrapNo[tie + 1L])
  b <- b[first, ]
  a <- a[match(b$UniqueNoALL, a$UniqueNoALL), ]
  stopifnot(nrow(b) == 527L, sum(b$conflict) == 12L, sum(b$Distance == 0) == 227L,
            all((a$TrapNo == b$TrapNo) == (b$Distance == 0)),
            all((b$Movement %in% c("SameF", "SameP")) == (b$Distance == 0)),
            length(unique(b$SpeciesCode)) == 28L, setequal(b$SiteNo, 1:4))
  .risk_animal_rows("borneo_butterflies", "fruit_feeding_butterflies", b$SiteNo,
                    b$Distance / 1000, format(b$date, "%Y"))
}

prepare_risk_animal <- function(cache_dir = .risk_animal_cache()) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Please install readxl.")
  fetch <- function(...) .risk_animal_fetch(cache_dir, ...)
  first <- .risk_animal_first
  rows <- .risk_animal_rows

  # Each record is already an observed 24-hour displacement. Later records
  # for the same ID can verify the units on adjacent dates.
  toad <- utils::read.csv(fetch("7114614", "Jreidini_and_Green_Fowlers_Toads_2002_2021.csv",
    "404732c64b754c8a17b337f7e7e0c62ac215f1ffc4e2399adab2dd02051cccc3"),
    fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  date <- as.Date(sprintf("%04d-%02d-%02d", toad$Year, toad$Month, toad$Day))
  ord <- order(toad$Toad.ID, date, method = "radix")
  j <- ord[-1L]
  i <- ord[-length(ord)]
  adjacent <- toad$Toad.ID[i] == toad$Toad.ID[j] & as.integer(date[j] - date[i]) == 1L
  m <- sqrt((toad$Easting[j] - toad$Easting[i])^2 + (toad$Northing[j] - toad$Northing[i])^2)
  stopifnot(nrow(toad) == 1381L, sum(adjacent) == 334L,
            max(abs(m[adjacent] - toad$Distance[i[adjacent]])) < 1)
  toad <- first(toad, toad$Toad.ID, date)
  stopifnot(nrow(toad) == 713L, setequal(toad$Year, 2002:2021))

  # Year_2 is deliberately anonymized, so age orders the observations of
  # each female. Anonymized labels are suitable only for grouped holdouts.
  man <- utils::read.csv(fetch("7839093", "Dataset1_across_yrs.csv",
    "e1edd85fb712d88c6f344cd6d11e13cc317d380d4e9e1ed1d36c5751e0888992"))
  stopifnot(nrow(man) == 245L)
  man <- first(man, man$Female_identity, man$Female_age_Nthyr)
  stopifnot(nrow(man) == 138L, length(unique(man$Year_2)) == 13L)

  salt <- readxl::read_excel(fetch("4960447", "Benvenuti_Plasticity_Data3_RenestDistance.xlsx",
    "ee129bf5b3dee99e5cf29006356fba5d84f7a4ce0716dab1aba39263cc060ce8"),
    sheet = 1, col_types = c(rep("text", 9), "numeric"))
  stopifnot(nrow(salt) == 155L, all(grepl("^[0-9]{3}-[0-9]{3}$", salt$Attempt)))
  salt <- first(salt, salt$FemaleID, salt$Attempt)
  end_year <- as.integer(sub("^.*-", "", salt$Year))
  stopifnot(nrow(salt) == 100L, setequal(end_year, 2011:2015), sum(salt$Range == "Across") == 31L)

  grouse <- utils::read.csv(fetch("4943474", "Nest_Distances.csv",
    "33df4c8f5de99f8d323a6c0c0d0cdcc4567d7f276c7c4c18b0c046c5d0140b7c"))
  stopifnot(nrow(grouse) == 47L, all(grouse$Consecutive == 1),
            all(grouse$Year2 == grouse$Year1 + 1))
  grouse <- first(grouse, grouse$Individual, grouse$Year2)
  stopifnot(nrow(grouse) == 36L, setequal(grouse$Year2, 2006:2010))

  # The source defines seasons explicitly. DistN1N2 belongs to the row of
  # the first nest. Use the season label from the immediately following row.
  hou <- utils::read.csv2(fetch("23296775", "data_houbara_nestings.csv",
    "8cddf98da5f73ebcd545d6c275fb17c9c8629b12e2c563bfc54e824d20ed3237"))
  k <- match(hou$Nesting, c("first", "second", "third"))
  stopifnot(nrow(hou) == 85L, !anyNA(k), sum(!is.na(hou$DistN1N2)) == 70L,
            !anyDuplicated(data.frame(hou$ID, hou$Year, k)))
  hou <- hou[order(hou$ID, hou$Year, k), ]
  i <- which(!duplicated(hou$ID))
  stopifnot(length(i) == 15L, all(hou$ID[i] == hou$ID[i + 1L]),
            all(is.na(hou$DistN1N2) == !duplicated(hou$ID, fromLast = TRUE)))
  season <- hou$Year[i + 1L]

  whimbrel <- .risk_animal_whimbrel(fetch("7641417", "Data.xlsx",
    "a7890bac6a7ea5f697304bd4d856b8565c9e3f7d337bc584b66afe41551d5ec2"))
  borneo <- .risk_animal_borneo(fetch("4980682", "RawButterflyCaptureData.csv",
    "0dfe8e0c8dfcb5fc85f9df43603f40b9b85da006a97e488d89f94d0bf4dff18d"))

  blue <- utils::read.csv(fetch("22687881", "data_dispersal.csv",
    "c7c90b0ffd6e29632632e9fe8a213672669eead5e5038ab3ae0d01aea4527f41",
    archive_prefix = "EvolutionaryPotential_NatalDispersal_BlueTit.zip"))
  rad <- pi / 180
  h <- with(blue, sin((first.recapture.latitude - birth.latitude) * rad / 2)^2 +
              cos(birth.latitude * rad) * cos(first.recapture.latitude * rad) *
              sin((first.recapture.longitude - birth.longitude) * rad / 2)^2)
  cohort <- paste(blue$station, blue$birth.year, sep = "_")
  stopifnot(nrow(blue) == 2718L, !anyNA(blue$animal), !anyDuplicated(blue$animal),
            setequal(blue$station, c("Dmuro", "Emuro", "Epirio", "Rouviere")),
            all(blue$first.recapture.year - blue$birth.year == blue$first.recapture.age),
            all(blue$first.recapture.age %in% 1:7), sum(blue$distance == 0) == 41L,
            max(abs(12742000 * asin(sqrt(h)) - blue$distance)) < 1e-7,
            length(unique(cohort)) == 131L, !anyNA(blue$brood_id),
            all(tapply(cohort, blue$brood_id, function(g) length(unique(g)) == 1L)))

  out <- rbind(
    rows("fowlers_toad", "Anaxyrus fowleri", toad$Year, toad$Distance / 1000, toad$Year),
    rows("lance_tailed_manakin", "Chiroxiphia lanceolata", paste0("code_", man$Year_2),
         man$dif_yr_dist / 1000, NA_integer_),
    rows("saltmarsh_sparrow", "Ammodramus caudacutus", end_year, salt$Distance.m / 1000, end_year),
    rows("gunnison_sage_grouse", "Centrocercus minimus", grouse$Year2,
         grouse$Nest.Distance / 1000, grouse$Year2),
    rows("houbara_bustard", "Chlamydotis undulata", season, hou$DistN1N2[i], season),
    whimbrel, borneo,
    rows("blue_tit", blue$station, cohort, blue$distance / 1000, blue$birth.year)
  )
  rownames(out) <- NULL
  stopifnot(nrow(out) == 4267L)
  out
}
