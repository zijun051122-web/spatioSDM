# Five independent sources. No model fitting or score-based filtering.
.population_cache <- function() file.path(dirname(tempdir()), "spatioSDM-population-animal")

.population_fetch <- function(cache, record, name, checksum) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Please install readxl.")
  if (!dir.exists(cache) && !dir.create(cache, recursive = TRUE))
    stop("Cannot create cache: ", cache)
  digest_file <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE))
      stop("Please install digest for SHA-256 checks on this R version.")
    function(path) digest::digest(file = path, algo = "sha256")
  }
  target <- file.path(cache, name)
  if (file.exists(target)) {
    if (digest_file(target) != checksum) stop("Checksum mismatch: ", target)
    return(target)
  }
  tmp <- tempfile(tmpdir = cache)
  on.exit(unlink(tmp))
  urls <- sprintf(c("https://zenodo.org/api/records/%s/files/%s/content",
                    "https://zenodo.org/records/%s/files/%s?download=1"),
                  record, utils::URLencode(name, reserved = TRUE))
  for (url in urls) {
    status <- tryCatch(utils::download.file(url, tmp, mode = "wb", quiet = TRUE),
                       error = function(e) 1L)
    if (status == 0L && file.exists(tmp) && digest_file(tmp) == checksum) {
      if (!file.rename(tmp, target)) stop("Cannot save ", target)
      return(target)
    }
  }
  stop("Failed to obtain verified Zenodo file: ", name)
}

.population_butterfly <- function(cache) {
  .population_fetch(cache, "3998043", "Plazio-et-al-2020-data.xlsx",
    "2077c1faf96332210a1151f50c766a51d7b9daefa372245dc82e3c43861434db")
}

.population_patches <- function(path) {
  # The first two rows describe units and planned survey coverage.
  p <- readxl::read_excel(path, sheet = "Habitat patches", skip = 2,
                          col_names = c("id", "east", "north", "ha", "y2012", "y2013"))
  stopifnot(nrow(p) == 20L, all(p$id == 1:20), all(p$y2012 == 1),
            all(p$y2013 == as.integer(p$id %in% c(7, 9))),
            !anyNA(p), !anyDuplicated(p[c("east", "north")]))
  p
}

# Positive support of the observation design. No capture sheet is read.
# 2012 surveyed all 20 patches, so it also gives the union over the two years.
butterfly_support <- function(year = NULL, cache_dir = .population_cache()) {
  p <- .population_patches(.population_butterfly(cache_dir))
  if (!is.null(year)) {
    if (length(year) != 1L || !year %in% c(2012, 2013)) stop("Unknown butterfly survey year.")
    p <- p[p[[paste0("y", year)]] == 1, ]
  }
  d <- as.numeric(stats::dist(p[c("east", "north")])) / 1000
  sort(unique(d[d > 0]))
}

.population_recaptures <- function(path, patches, season) {
  z <- readxl::read_excel(path, sheet = paste(season, "captures"), skip = 2,
                          col_names = FALSE, .name_repair = "minimal")
  # Each annual sheet restarts its individual numbering.
  stopifnot(all(z[[1]] == "Maculinea teleius"), !anyNA(z[[2]]), !anyDuplicated(z[[2]]))
  dates <- seq.int(4L, ncol(z), by = 2L)
  days <- do.call(cbind, lapply(dates, function(i) as.numeric(z[[i]])))
  sites <- do.call(cbind, lapply(dates + 1L, function(i) z[[i]]))
  planned <- patches$id[patches[[paste0("y", season)]] == 1]
  stopifnot(all(is.na(days) == is.na(sites)), !anyNA(sites[, 1]),
            all(sites[!is.na(sites)] %in% planned),
            all(format(z[[4]], "%Y", tz = "UTC") == as.character(season)),
            all(apply(days, 1, function(x) all(diff(x[!is.na(x)]) >= 0))))
  # First encounter on a strictly later calendar day. A recapture at the
  # original patch is an observed zero at this resolution.
  later <- days > days[, 1]
  later[is.na(later)] <- FALSE
  i <- which(rowSums(later) > 0)
  j <- max.col(later[i, , drop = FALSE], ties.method = "first")
  from <- sites[i, 1]
  to <- sites[cbind(i, j)]
  # Same-day repeat sightings do not create any inconsistent endpoint IDs.
  recorded_days <- days[i, , drop = FALSE]
  recorded_sites <- sites[i, , drop = FALSE]
  stopifnot(!any(recorded_days == days[i, 1] & recorded_sites != from, na.rm = TRUE),
            !any(recorded_days == days[cbind(i, j)] & recorded_sites != to, na.rm = TRUE))
  km <- sqrt((patches$east[from] - patches$east[to])^2 +
             (patches$north[from] - patches$north[to])^2) / 1000
  stopifnot(all((km == 0) == (from == to)))
  data.frame(group = paste0("patch_", from), km = km, year = season)
}

prepare_population_animal <- function(cache_dir = .population_cache()) {
  fetch <- function(record, name, sha) .population_fetch(cache_dir, record, name, sha)
  rows <- function(dataset, series, group, km, year) {
    n <- length(km)
    stopifnot(n > 0, length(group) == n, !anyNA(group), all(is.finite(km) & km >= 0),
              length(year) == n, !anyNA(year))
    i <- order(year, group, seq_len(n), method = "radix")
    data.frame(dataset = dataset, series = series, group = as.character(group[i]),
               distance = km[i], year = as.integer(year[i]), stringsAsFactors = FALSE)
  }

  path <- .population_butterfly(cache_dir)
  patches <- .population_patches(path)
  butterfly <- rbind(.population_recaptures(path, patches, 2012L),
                     .population_recaptures(path, patches, 2013L))
  stopifnot(sum(butterfly$year == 2012) == 329L, sum(butterfly$year == 2013) == 260L,
            sum(butterfly$km == 0) == 507L)

  # A zero requires explicit all-recaptures-at-origin status. Never replace
  # unclassified distances or missing disperser endpoints by zero.
  bugs <- readxl::read_excel(fetch("4968455",
    "Baines, Ferzoco & McCauley. 2019. Dispersal dataset.xlsx",
    "2ee9169b26eaa9ee3e11beb44dc1512486b54144b398ea18eb295d6836cc7e4f"), na = "NA")
  moved <- bugs$dispersed == 1
  stopifnot(nrow(bugs) == 795L, !anyNA(bugs$ID), !anyDuplicated(bugs$ID),
            all(bugs$dispersed %in% 0:1), sum(moved) == 138L,
            all(is.na(bugs$dispersal_distance) == !moved),
            all(is.na(bugs$Site_Immigration) == !moved),
            all(bugs$Site_Immigration[moved] != bugs$Site_FirstCapture[moved]),
            all(bugs$dispersal_distance[moved] > 0))
  ponds <- paste0("pond_", as.integer(round(10 * bugs$Site_FirstCapture)))
  src <- bugs$Site_FirstCapture[moved]
  dst <- bugs$Site_Immigration[moved]
  pair <- paste(pmin(src, dst), pmax(src, dst))
  stopifnot(!anyNA(bugs$Site_FirstCapture), length(unique(ponds)) == 24L,
            length(unique(pair)) == 98L,
            all(tapply(bugs$dispersal_distance[moved], pair, function(x) length(unique(x)) == 1L)))
  bug_km <- ifelse(moved, bugs$dispersal_distance / 1000, 0)
  bug_year <- as.integer(format(bugs$Date_FirstCapture, "%Y", tz = "UTC"))
  stopifnot(sum(bug_year == 2016L) == 440L, sum(bug_year == 2017L) == 355L)

  sq <- utils::read.csv(fetch("4983633", "dispersal.distance.csv",
    "896093f4e2187808cb20d54126bb824d860200066d89d28e7032d5f662df1731"))
  stopifnot(nrow(sq) == 63L, !anyNA(sq$an.id), !anyDuplicated(sq$an.id),
            setequal(sq$year, 2010:2013), sum(sq$dist.moved == 0) == 1L)

  # Use all birds with first-resighting distance, not the subsample selected
  # by distance and resighting date in dispersers.csv.
  buzz <- utils::read.csv(fetch("4979699", "resighted.csv",
    "b4bb82a8a8c00d8b91bd80a7a00835de3e3e48d9e08ddc404cbd37223ad3fe66"))
  stopifnot(nrow(buzz) == 160L, !anyNA(buzz$ID), !anyDuplicated(buzz$ID),
            length(unique(buzz$year)) == 9L, sum(buzz$dist_a == 0) == 9L,
            all(tapply(buzz$year, buzz$bid, function(x) length(unique(x)) == 1L)),
            max(abs(log1p(buzz$dist_a) - buzz$ldi)) < 1e-8)

  # Fixed interval of four days. Use the raw coordinates for all animals
  # because two ancillary summaries disagree. Distance uses a sphere in km.
  toad <- readxl::read_excel(fetch("5080507", "FrenchGuianaCaneToadTracking.xlsx",
    "f48743b05d867ad5c51752bdae6f94ec5fb9538c3f9b8ada32abadb5c367c4a2"),
    sheet = "TrackingInfo", range = "A1:Z279", na = "NA")
  a <- toad[which(toad$NumericalSequence == 1), ]
  b <- toad[which(toad$NumericalSequence == 5), ]
  stopifnot(nrow(a) == 34L, nrow(b) == 33L, !anyDuplicated(a$ID), !anyDuplicated(b$ID),
            all(b$ID %in% a$ID), setequal(setdiff(a$ID, b$ID), "Montjoly4"))
  a <- a[match(b$ID, a$ID), ]
  stopifnot(all(a$Site == b$Site), all(as.numeric(difftime(b$Date, a$Date, units = "days")) == 4),
            all(format(b$Date, "%Y", tz = "UTC") == "2017"))
  phi <- as.numeric(a$Latitude) * pi / 180
  psi <- as.numeric(b$Latitude) * pi / 180
  dl <- (a$Longitude - b$Longitude) * pi / 180
  hav <- sin((psi - phi) / 2)^2 + cos(phi) * cos(psi) * sin(dl / 2)^2
  toad_km <- 2 * 6371 * asin(sqrt(hav))
  original <- toad[which(!is.na(toad[["DistanceBetweenDay1and5(m)"]])), ]
  check <- toad_km[match(original$ID, b$ID)] * 1000
  stopifnot(sum(toad_km == 0) == 11L, length(unique(a$Site)) == 4L,
            length(check) == 32L, max(abs(check - original[["DistanceBetweenDay1and5(m)"]])) < .5)
  rbind(
    rows("teleius_butterfly", "Maculinea teleius", butterfly$group, butterfly$km, butterfly$year),
    rows("backswimmer", "Notonecta undulata", ponds, bug_km, bug_year),
    rows("mount_graham_squirrel", "Tamiasciurus hudsonicus grahamensis",
         sq$year, sq$dist.moved / 1000, sq$year),
    rows("common_buzzard", "Buteo buteo", buzz$year, buzz$dist_a, buzz$year),
    rows("cane_toad", "Rhinella marina", a$Site, toad_km, rep(2017L, nrow(a)))
  )
}
