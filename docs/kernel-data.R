# Public event archives mirrored at Zenodo. Scripts run at the source root.
source("docs/external-animal/prepare.R", encoding = "UTF-8")
source("docs/external-seed/prepare.R", encoding = "UTF-8")

kernel_events <- function(cache = file.path(dirname(tempdir()), "spatioSDM-event-data")) {
  if (!dir.exists(cache)) dir.create(cache, recursive = TRUE)
  fetch <- function(record, name, md5) {
    dest <- file.path(cache, name)
    if (!file.exists(dest)) {
      url <- sprintf("https://zenodo.org/api/records/%s/files/%s/content", record, name)
      tmp <- tempfile(tmpdir = cache)
      on.exit(unlink(tmp))
      utils::download.file(url, tmp, mode = "wb", quiet = TRUE)
      stopifnot(tools::md5sum(tmp) == md5, file.copy(tmp, dest))
    }
    stopifnot(tools::md5sum(dest) == md5)
    dest
  }
  a <- prepare_external_animal()
  a$year <- as.integer(a$group)
  a$group <- as.character(a$group)
  p <- prepare_external_seed()
  p$year <- NA_integer_
  s <- readxl::read_excel(fetch(4992328, "DispersalDistancesBothAreas.xlsx",
    "a4a5e70ddf52991e9c33b64a41b1f4e9"))
  stopifnot(nrow(s) == 41, !anyDuplicated(s$squirrel_id))
  squirrel <- data.frame(dataset = "red_squirrel", series = paste0("area", s$study_area),
    group = as.character(s$year), distance = s$disp_dist / 1000, year = s$year)
  c <- read.csv(fetch(5080353, "WHCR_NDDistances.csv", "9c3ca2bbbc7deb8623e3105c6cbd2f84"))
  stopifnot(nrow(c) == 117, !anyDuplicated(c$WCEP_ID), !anyNA(c$mate))
  # Keep both ends of every observed pair and all links through shared mates together.
  ids <- unique(c(c$WCEP_ID, c$mate))
  links <- seq_along(ids)
  for (i in seq_len(nrow(c))) {
    parts <- links[match(c(c$WCEP_ID[i], c$mate[i]), ids)]
    links[links == parts[2]] <- parts[1]
  }
  crane <- data.frame(dataset = "whooping_crane", series = "Grus americana",
    group = sprintf("pair%03d", links[match(c$WCEP_ID,ids)]), distance = c$distance_km, year = c$Year)
  d <- read.delim(fetch(4944373, "deJagerData.txt", "91f061f448df88f05383c73470731ec0"))
  stopifnot(nrow(d) == 6556, all(d$Elapsed == d$endDist - d$startDist))
  # Supplemental physical experiment. Only initial releases at the shared origin.
  d <- subset(d, sample == 1 & startDist == 0)
  d <- d[rep.int(seq_len(nrow(d)), d$numSeeds), ]
  water <- data.frame(dataset = "cork", series = paste0("size", d$size), group = d$stream,
                      distance = abs(d$Elapsed) / 1000, year = NA_integer_)
  x <- rbind(a, p, squirrel, crane, water)
  stopifnot(!anyNA(x[,c("series","dataset","group","distance")]),
     all(is.finite(x$distance) & x$distance >= 0), nrow(water) == 19854L)
  x
}
