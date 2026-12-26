# Independent field records. No model fitting or score-based filtering.
.atlas_data_cache <- function() file.path(dirname(tempdir()), "spatioSDM-atlas-data")

.atlas_data_fetch <- function(cache_dir, urls, name, sha) {
  if (!dir.exists(cache_dir) && !dir.create(cache_dir, recursive = TRUE))
    stop("Cannot create cache directory.")
  checksum <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE)) stop("Please install digest.")
    function(file) digest::digest(file = file, algo = "sha256")
  }
  target <- file.path(cache_dir, name)
  if (file.exists(target)) {
    if (checksum(target) != sha) stop("Checksum failed: ", target)
    return(target)
  }
  opts <- options(timeout = max(getOption("timeout"), 300L))
  tmp <- tempfile(tmpdir = cache_dir)
  on.exit({ options(opts); unlink(tmp) })
  for (url in rep(urls, 3L)) {
    rc <- tryCatch(suppressWarnings(utils::download.file(url, tmp, mode = "wb", quiet = TRUE)),
                   error = function(e) 1L)
    if (rc == 0L && file.exists(tmp) && checksum(tmp) == sha) {
      if (!file.rename(tmp, target)) stop("Cannot cache ", target)
      return(target)
    }
  }
  stop("Could not obtain the verified file: ", name)
}


.atlas_hubbard <- function(cache_dir) {
  url <- "https://raw.githubusercontent.com/cran/AHMbook/"
  path <- .atlas_data_fetch(
    cache_dir, paste0(url, c("0.2.12", "master"), "/data/HubbardBrook.rda"),
    "HubbardBrook.rda",
    "717f6b687ed2478f263b185cf2504641108f7728d9ade0f7987e5f944ce5a469")
  e <- new.env(parent = emptyenv())
  stopifnot(identical(load(path, e), "HubbardBrook"))
  e$HubbardBrook
}

.atlas_hubbard_cov <- function(z) {
  s <- z$sitecov
  valid <- is.finite(s$Longitude) & is.finite(s$Latitude)
  stopifnot(sum(valid) == 371L, !anyDuplicated(s$PlotID))
  forest <- trimws(as.character(s$Forest))
  forest[forest == ""] <- NA_character_
  data.frame(project = "HubbardBrook", site = as.character(s$PlotID),
             lon = s$Longitude, lat = s$Latitude, elevation = s$Elev,
             aspect = s$Aspect, slope = s$Slope, forest = forest,
             stringsAsFactors = FALSE)[valid, ]
}

atlas_hubbard_sites <- function(cache_dir = .atlas_data_cache()) {
  .atlas_hubbard_cov(.atlas_hubbard(cache_dir))
}

.atlas_birds <- function(cache_dir) {
  z <- .atlas_hubbard(cache_dir)
  s <- .atlas_hubbard_cov(z)
  ix <- match(s$site, as.character(z$sitecov$PlotID))
  years <- 2005:2018
  yi <- match(as.character(years), dimnames(z$counts)[[3L]])
  stopifnot(!anyNA(yi), identical(dim(z$counts)[1:3], dim(z$dates)))
  # First four species in source order with >=20 detected AND >=20 not
  # detected sites in each of the first three monitored years of this series.
  codes <- c("BHVI", "BLBW", "BTBW", "BTNW")
  result <- lapply(codes, function(code) {
    first <- z$counts[ix, 1L, yi, code]
    second <- z$counts[ix, 2L, yi, code]
    ok <- is.finite(z$dates[ix, 1L, yi]) & is.finite(z$dates[ix, 2L, yi]) &
      is.finite(first) & is.finite(second) & first >= 0 & second >= 0
    pos <- which(ok, arr.ind = TRUE)
    j <- pos[, 1L]
    data.frame(project = "HubbardBrook", species = code, site = s$site[j],
               year = years[pos[, 2L]], lon = s$lon[j], lat = s$lat[j],
               detected = as.integer(first[pos] > 0 | second[pos] > 0),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, result)
}

.atlas_amphibians <- function(cache_dir) {
  id <- "583dc314e4b0d1899f9dea8d"
  read_table <- function(file, key, sha) {
    root <- paste0("https://www.sciencebase.gov/catalog/file/get/", id)
    urls <- paste0(root, c(paste0("?f=__disk__", key), paste0("?name=", file)))
    path <- .atlas_data_fetch(cache_dir, urls, paste0(id, "_", file), sha)
    utils::read.csv(path, colClasses = "character", na.strings = c("", "NULL", "NA"))
  }
  runs <- read_table("Runs.csv", "78%2F01%2Ff8%2F7801f81f06ac6e15da90d9aa551501a6e1f81764",
                     "ec6b314fe4cd8ec8c048a973e576c8810ea12b21c739c1140e3a12123c611730")
  sites <- read_table("Coordinates.csv", "77%2F22%2F7e%2F77227ec46ac1c01592cd7d158d442cd8343a7536",
                      "f71a87df9fc94e0d6c5d4466b4745c3bbaff874cbe7c28796b3f9eb44c2e6e83")
  stops <- read_table("Stops.csv", "a2%2Fe4%2Fbf%2Fa2e4bf0870119e7fa934d7e209e3255b8459186a",
                      "28138cdaab43a56ecad8df3b523060c812edfad018c20c67b14581c569a84b0f")
  calls <- read_table("Counts.csv", "9c%2F83%2F67%2F9c83677f1ccdc3d51ecb172004acc88fd5f0598f",
                      "60a3f6bc29402cd81fb01155923baaa07bccd172bce8b94fe1051d3ae25e7086")
  visits <- paste(stops$RunID, stops$StopNumber)
  stopifnot(!anyDuplicated(runs$RunID), !anyDuplicated(sites$SiteID),
            !anyDuplicated(visits), all(calls$CallingIndex %in% c("1", "2", "3")))
  p <- match(stops$RunID, runs$RunID)
  q <- match(stops$SiteID, sites$SiteID)
  lon <- as.numeric(sites$lon)
  lat <- as.numeric(sites$lat)
  year <- as.integer(runs$SurveyYear)
  # A missing stop, an unknown visit code or a skipped stop never creates a zero.
  j <- which(runs$State[p] == "Minnesota" & runs$UnifiedProtocol[p] == "1" &
               year[p] %in% 2006:2015 & runs$RunNumber[p] %in% 1:3 &
               stops$SkippedStop == "0" & runs$RouteNumber[p] == sites$RouteNumber[q] &
               is.finite(lon[q]) & is.finite(lat[q]))
  unit <- paste(stops$SiteID[j], year[p[j]])
  windows <- table(unit, runs$RunNumber[p[j]])
  valid <- rownames(windows)[rowSums(windows == 1L) == 3L]
  take <- unit %in% valid
  j <- j[take]
  unit <- unit[take]
  one <- !duplicated(unit)
  ix <- j[one]
  stopifnot(length(ix) == 9964L, length(unique(stops$SiteID[ix])) == 2209L,
            length(j) == 3L * length(ix))
  jj <- match(paste(calls$RunID, calls$StopNumber), visits[j])
  species <- c("Anaxyrus americanus", "Pseudacris crucifer",
               "Lithobates sylvaticus", "Lithobates pipiens")
  result <- lapply(species, function(code) {
    heard <- unit[jj[which(!is.na(jj) & calls$Species == code)]]
    data.frame(project = "NAAMP_MN", species = code, site = stops$SiteID[ix],
               year = year[p[ix]], lon = lon[q[ix]], lat = lat[q[ix]],
               detected = as.integer(unit[one] %in% heard), stringsAsFactors = FALSE)
  })
  do.call(rbind, result)
}

prepare_atlas <- function(cache_dir = .atlas_data_cache()) {
  d <- rbind(.atlas_birds(cache_dir), .atlas_amphibians(cache_dir))
  d <- d[order(d$project, d$species, d$site, d$year), ]
  rownames(d) <- NULL
  stopifnot(!anyNA(d), all(d$detected %in% 0:1), is.integer(d$year),
            !anyDuplicated(d[c("project", "species", "site", "year")]),
            all(abs(d$lon) <= 180), all(abs(d$lat) <= 90))
  fixed <- unique(d[c("project", "site", "lon", "lat")])
  stopifnot(nrow(d) == 57740L, nrow(fixed) == 2580L,
            !anyDuplicated(fixed[c("project", "site")]),
            !anyDuplicated(fixed[c("project", "lon", "lat")]))
  d
}
