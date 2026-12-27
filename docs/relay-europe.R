# source("docs/relay-europe.R")
# d <- relay_europe("../full_runs/spatio-relay")
# See docs/relay-europe.md for licences and survey definitions.
.relay_eu_get <- function(root, record, file, md5) {
  cache <- file.path(root, "data")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(cache, paste0(record, "_", file))
  intact <- function(p) file.exists(p) && unname(tools::md5sum(p)) == md5
  if (!file.exists(path)) {
    old <- options(timeout = max(900, getOption("timeout")))
    on.exit(options(old))
    tmp <- tempfile(tmpdir = cache)
    on.exit(unlink(tmp), add = TRUE)
    urls <- c(sprintf("https://zenodo.org/api/records/%s/files/%s/content", record, file),
              sprintf("https://zenodo.org/records/%s/files/%s?download=1", record, file),
              sprintf("https://zenodo.org/records/%s/files/%s", record, file))
    for (url in urls) {
      ok <- tryCatch(utils::download.file(url, tmp, quiet = TRUE, mode = "wb") == 0L,
                     error = function(e) FALSE)
      if (ok && intact(tmp) && file.rename(tmp, path)) break
    }
  }
  if (!intact(path)) stop("Missing or changed source file: ", path)
  path
}

.relay_eu_czech <- function(root) {
  get_file <- function(name, md5) .relay_eu_get(root, "22646194", name, md5)
  a <- utils::read.csv2(get_file("count_data_JPSP_1982-2024_v2.txt",
                                  "8862d9fd75a9a00d9ba00fd9040fe727"),
                        stringsAsFactors = FALSE)
  geo <- jsonlite::read_json(get_file("jpsp.geojson", "f9391b07c38bc0e250a12035c62b3929"),
                             simplifyVector = TRUE)$features
  sites <- geo$properties
  xy <- do.call(rbind, geo$geometry$coordinates)
  stopifnot(nrow(a) == 265983L, nrow(sites) == 351L, !anyDuplicated(sites$Site),
            all(geo$geometry$type == "Point"), all(xy[,1] == sites$Longitude),
            all(xy[,2] == sites$Latitude), setequal(a$Site, sites$Site),
            all(a$Count > 0), all(endsWith(a$Date, as.character(a$Year))),
            !anyDuplicated(a[c("Site", "Year", "Date", "Species")]))
  # Each visit is a multi-species list. Keep exactly two recorded survey
  # dates per site-year, including those without any of the three targets.
  visit <- paste(a$Site, a$Date)
  key <- paste(a$Site, a$Year)
  nvisits <- table(key[!duplicated(visit)])
  ix <- which(!duplicated(key) & key %in% names(nvisits)[nvisits == 2L])
  stopifnot(min(table(visit)) == 14L, length(ix) == 2412L)
  j <- match(a$Site[ix], sites$Site)
  taxa <- c("Picus viridis", "Hippolais icterina", "Falco tinnunculus")
  do.call(rbind, lapply(taxa, function(taxon) {
    data.frame(project = "CzechJPSP", species = gsub(" ", "", taxon),
               site = as.character(a$Site[ix]), year = a$Year[ix],
               lon = sites$Longitude[j], lat = sites$Latitude[j],
               detected = as.integer(key[ix] %in% key[a$Species == taxon]))
  }))
}

.relay_eu_uk <- function(root) {
  read <- function(name, md5) {
    path <- .relay_eu_get(root, "18598453", paste0(name, ".csv"), md5)
    data.table::fread(path, data.table = FALSE, nThread = 2L, showProgress = FALSE)
  }
  v <- read("BBS_visit_dataset", "1a1b0fb63a4fa3ea133d4c2e33f000fc")
  sites <- read("grid_square_coordinates_lookup", "66c0211c91cfac89537c095c0d2c2658")
  taxa <- read("species_lookup", "8a75adf1409000c4662bb9d148bf6d61")
  sensitive <- read("list_of_sensitive_species", "bdbeedfd22283b52567e0a0af6579375")
  a <- read("BBS_bird_dataset", "26a5044bda81b5c772f685425da0ccfc")
  codes <- c("SG", "CD", "GR")
  species <- taxa$scientific_name[match(codes, taxa$species_code)]
  stopifnot(nrow(v) == 183336L, nrow(sites) == 7072L, nrow(a) == 7369495L,
            !anyDuplicated(sites$square), !anyDuplicated(taxa$species_code),
            !any(species %in% sensitive$scientific_name),
            identical(species, c("Sturnus vulgaris", "Streptopelia decaocto", "Chloris chloris")))
  # Integer event identifiers avoid materialising millions of pasted strings.
  event <- function(x) {
    j <- match(x$square, sites$square)
    stopifnot(!anyNA(j), all(x$visit %in% c("E", "L")), all(x$year %in% 1994:2024))
    2L * ((x$year - 1994L) * nrow(sites) + j) - as.integer(x$visit == "E")
  }
  va <- event(a)
  vv <- event(v)
  # Keep surveyed parent or stand-alone squares. Require a unique visit
  # in each season and complete distance/section data for both visits.
  counts <- tabulate(vv)
  present <- tabulate(va, nbins = length(counts))
  missing <- tabulate(va[!complete.cases(a)], nbins = length(counts))
  stopifnot(sum(counts > 0L) == 183334L, sum(missing > 0L) == 11009L,
            max(va) <= length(counts), all((counts > 0L) == (present > 0L)))
  ok <- (counts == 1L & present > 0L & missing == 0L)[vv] & is.na(v$parent_square)
  early <- which(ok & v$visit == "E")
  late <- match(vv[early] + 1L, vv)
  keep <- !is.na(late) & ok[late] & v$date[late] > v$date[early]
  ix <- early[which(keep)]
  j <- match(v$square[ix], sites$square)
  xy <- terra::project(cbind(sites$ETRS89Long, sites$ETRS89Lat), "EPSG:4258", "EPSG:4326")
  do.call(rbind, lapply(seq_along(codes), function(i) {
    # Bands 1-3 only. Records of flying birds alone are excluded.
    r <- which(a$species_code == codes[i] & a$distance_band %in% c("1", "2", "3"))
    detected <- rowSums(a[r, paste0("section_", 1:10)]) > 0
    seen <- (va[r[which(detected)]] + 1L) %/% 2L
    data.frame(project = "UKBBS", species = gsub(" ", "", species[i]),
               site = v$square[ix], year = v$year[ix], lon = xy[j,1], lat = xy[j,2],
               detected = as.integer(((vv[ix] + 1L) %/% 2L) %in% seen))
  }))
}

.relay_eu_finn <- function(root) {
  path <- .relay_eu_get(root, "6592592", "WBC_periods_snow_grid.RData",
                        "5efefaf87e820a30abee797d72bc4e62")
  raw <- new.env(parent = emptyenv())
  stopifnot(identical(load(path, envir = raw), "wbc_snow_grid"))
  a <- raw$wbc_snow_grid
  stopifnot(nrow(a) == 206776L, all(a$indCountNew > 0),
            all(a$indCountNew == a$Counts_urban + a$Counts_rural +
                  a$Counts_farmland + a$Counts_forest),
            all(a$year_season == a$year + (a$month == 12L)),
            all(a$xcoord == 10L * a$ykjLon), all(a$ycoord == 10L * a$ykjLat))
  v <- unique(a[c("routeId", "eventId", "year_season", "month", "day",
                  "routeLength_Habitats", "ykjLat", "ykjLon")])
  stopifnot(nrow(v) == 12719L, !anyDuplicated(v$eventId))
  key <- v[c("routeId", "year_season")]
  once <- !duplicated(key) & !duplicated(key, fromLast = TRUE)
  winter <- (v$month == 12L & v$day >= 25L) | (v$month == 1L & v$day <= 7L)
  v <- v[once & winter & v$routeLength_Habitats > 0, ]
  # The three-digit YKJ references represent 10-km squares. Use their
  # centres, not the coarser 100-km summary grid supplied in the file.
  sites <- unique(v[c("routeId", "ykjLon", "ykjLat")])
  stopifnot(nrow(v) == 11740L, nrow(sites) == 1542L, !anyDuplicated(sites$routeId))
  xy <- terra::project(10000 * (cbind(sites$ykjLon, sites$ykjLat) + 0.5),
                       "EPSG:2393", "EPSG:4326")
  stopifnot(all(xy[,1] > 18 & xy[,1] < 33), all(xy[,2] > 59 & xy[,2] < 71))
  j <- match(v$routeId, sites$routeId)
  taxa <- c("Corvus monedula", "Periparus ater", "Passer domesticus")
  do.call(rbind, lapply(taxa, function(taxon) {
    seen <- a$eventId[which(a$scientificName == taxon)]
    data.frame(project = "FinnWBC", species = gsub(" ", "", taxon),
               site = as.character(v$routeId), year = v$year_season,
               lon = xy[j,1], lat = xy[j,2], detected = as.integer(v$eventId %in% seen))
  }))
}

relay_europe <- function(root) {
  x <- rbind(.relay_eu_czech(root), .relay_eu_finn(root), .relay_eu_uk(root))
  sites <- unique(x[c("project", "site", "lon", "lat")])
  stopifnot(all(complete.cases(x)), all(x$detected %in% 0:1),
            all(abs(x$lon) <= 180), all(abs(x$lat) <= 90),
            !anyDuplicated(sites[c("project", "site")]),
            !anyDuplicated(x[c("project", "species", "site", "year")]))
  x <- x[order(x$project, x$species, x$year, x$site, method = "radix"), ]
  rownames(x) <- NULL
  x
}
