# Independent field records. No model fitting or score-based filtering.
.cohort_animal_cache <- function() file.path(dirname(tempdir()), "spatioSDM-cohort-animal")

.cohort_animal_fetch <- function(cache_dir, id, name, sha) {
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

.cohort_rows <- function(dataset, series, group, metres, year = NA_integer_) {
  stopifnot(length(group) == length(metres), !anyNA(group), all(nzchar(group)),
            is.numeric(metres), all(is.finite(metres) & metres >= 0),
            all(is.na(year) | (is.finite(year) & year == floor(year))))
  x <- data.frame(dataset, series, group = as.character(group),
                  distance = metres / 1000, year = as.integer(year),
                  stringsAsFactors = FALSE)
  stopifnot(all(vapply(split(x$group, x$series),
                       function(g) length(unique(g)) >= 2L, logical(1))))
  x[order(x$series, x$year, x$group, method = "radix"), ]
}

.cohort_excel <- function(path, sheet = 1) {
  as.data.frame(readxl::read_excel(path, sheet, na = c("", ".", "NA", "NaN")))
}

prepare_cohort_animal <- function(cache_dir = .cohort_animal_cache()) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Please install readxl.")
  fetch <- function(...) .cohort_animal_fetch(cache_dir, ...)
  excel <- .cohort_excel
  rows <- .cohort_rows

  # The experiment and observational sample partially overlap. Discard only
  # the incompatible treatment columns and verify a single profile per ring.
  f <- fetch("4942729", "Rubalcaba_et_al.xlsx",
    "f777d4a40882463c82968a6f66e47d60bd4c7535ac12d19fa4cac85305697841")
  s <- rbind(excel(f, "Observational")[, -7], excel(f, "Experimental")[, -7])
  a <- unique(s)
  stopifnot(nrow(s) == 159L, nrow(a) == 113L, !anyNA(a$RecruitID),
            !anyDuplicated(a$RecruitID), all(a$Age >= 1), !anyNA(a$Year))
  family <- ifelse(is.na(a$Father), paste0("unknown_", a$Year), paste0("sire_", a$Father))
  starling <- rows("spotless_starling", "Sturnus unicolor", family, a$Distance, a$Year + a$Age)

  # A nest-to-nest endpoint only. Never replace a missing adult nest with a
  # trap location. The second publication overlaps and is only a unit check.
  a <- excel(fetch("4964542", "Liebgold-MEC-13-0604-Mark-recapture.xls",
    "687b863332b95ad6b099f10fbec99bd9c8eccaebebb2578a031aff53964325f9"))
  b <- excel(fetch("4969817", "ME-18-0878 Liebgold et al 2019-mark-recapture data.xls",
    "bdd95af45c23fda54ca57485f532994f65f8c081724dde053e65cb24a66d5f71"))
  idx <- match(b[[1]], a[[1]])
  stopifnot(nrow(a) == 60L, nrow(b) == 59L, !anyNA(idx), !anyDuplicated(idx),
            !anyDuplicated(a[[1]]), identical(names(b)[5], "natal Nest X (UTMs)"),
            all(b[[3]] == a[[3]][idx]))
  for (j in c(4L, 5L, 8L, 9L))
    stopifnot(isTRUE(all.equal(a[[j]][idx], b[[j + 1L]], tolerance = 1e-10)))
  a <- a[stats::complete.cases(a[c(1, 3:5, 8:9)]), ]
  stopifnot(nrow(a) == 32L)
  nest <- paste(a[[4]], a[[5]])
  junco <- rows("dark_eyed_junco", "Junco hyemalis", match(nest, unique(nest)),
                sqrt((a[[4]] - a[[8]])^2 + (a[[5]] - a[[9]])^2), a[[3]] + 1L)

  # Only the breeding table identifies individual birds by ring. Keep the
  # earliest endpoint regardless of distance or binary classification.
  f <- fetch("4991121", "GS_LD_Aspinicauda.xlsx",
    "f709b78f65b0ac48bb1cb4d08e90c791b8346b884ebcd005ae327be041452090")
  s <- excel(f, "BreedDisp database")
  stopifnot(nrow(s) == 289L, !anyNA(s[c(1, 2, 4)]), !anyDuplicated(s[c(1, 4)]),
            !any(duplicated(s[[1]]) & !duplicated(s[1:2])),
            all(s$Locality %in% c("Nav", "PNFJ")))
  s <- s[order(s[[4]]), ]
  a <- s[!duplicated(s[[1]]), ]
  for (site in unique(a$Locality)) {
    d <- a[a$Locality == site, ]
    cmr <- excel(f, paste("CMR database", site))
    i <- match(d[[1]], cmr[[1]])
    j <- match(d[[4]], names(cmr))
    stopifnot(!anyNA(i), !anyNA(j), all(cmr[cbind(i, j)] == 1))
  }
  stopifnot(nrow(a) == 160L, sum(a$Distance == 0) == 64L)
  rayadito <- rows("thorn_tailed_rayadito", paste("Aphrastura spinicauda", a$Locality),
                   a[[1]], a$Distance, a[[4]])

  # Keep the two distances with unspecified year for non-temporal testing.
  a <- utils::read.csv(fetch("4091632", "Dispersal_Data.csv",
    "4fd921396cf5d1f6585b9c589f0e64b316e1b495ac5343b9cf6db35ed8426d7c"),
    strip.white = TRUE, stringsAsFactors = FALSE)
  stopifnot(nrow(a) == 23L, !anyDuplicated(a$Name), sum(is.na(a$Year.of.Dispersal)) == 2L,
            all(abs(a$Distance_m / 1000 - a$Distance_km) <= 0.05000001))
  badger <- rows("irish_badger", "Meles meles", a$Natal.Group,
                 a$Distance_m, a$Year.of.Dispersal)

  # The individual distance table is the primary source. Its two PUKU
  # entries differ from the group map. Keep them and expose the discrepancy.
  a <- utils::read.csv(fetch("4950301", "33 Birds Final Dispersal Table.csv",
    "f6b872cde28ec6f135a3b140ec33bb3c4c8b78fac8aab3c5703741f03f89ec10"),
    stringsAsFactors = FALSE)
  g <- utils::read.delim(fetch("4950301", "sparrow weaver group coords.txt",
    "4ebf6b2a3759879a465a6cc82dcd4d5e9790af4413a6eac964a1db2d9e63061e"),
    stringsAsFactors = FALSE)
  origin <- g[match(a$NATAL.GROUP, g$Name), c("East", "North")]
  dest <- g[match(a$DOM.GROUP, g$Name), c("East", "North")]
  disagreement <- abs(sqrt(rowSums((origin - dest)^2)) - a$distance) > 1e-6
  stopifnot(nrow(a) == 33L, !anyDuplicated(a$BIRD), sum(disagreement) == 2L,
            all(disagreement == (a$NATAL.GROUP == "PUKU")))
  sparrow_weaver <- rows("white_browed_sparrow_weaver", "Plocepasser mahali",
                         a$NATAL.GROUP, a$distance)

  a <- excel(fetch("5002983", "Sumasgutner et al_JAE 2016.xlsx",
    "414507de8fe4242ed879beb70dd4aea3b22cd9fe4f2316f57cff265ae61fefbb"),
    "dispersal data")
  stopifnot(nrow(a) == 39L, !anyDuplicated(a$ID),
            all(abs(log10(a[[2]]) - a[[3]]) <= 0.005),
            round(mean(a[[2]][a[[5]] == "early"]) / 1000, 2) == 5.14)
  hawk <- rows("black_sparrowhawk", "Accipiter melanoleucus", a$territory, a[[2]])

  f <- fetch("5023581", "dryad-data.zip",
    "69c7c33002735fb9731b7fc017534c0a582b52149f4885822d7f26344df00c74")
  con <- unz(f, "dispersal-data.csv", open = "r")
  a <- tryCatch(utils::read.csv2(con, stringsAsFactors = FALSE), finally = close(con))
  batch <- paste(a$Type.of.dispersal.season, a$Population.size)
  stopifnot(nrow(a) == 50L, !anyDuplicated(a$ID), length(unique(batch)) == 5L)
  chipmunk <- rows("eastern_chipmunk", "Tamias striatus", batch, a$Dispersal.distance)

  # Blank ID column. Use the published table of dispersers, not the repeated
  # mother-offspring separations in a different file.
  a <- excel(fetch("4933389", "dispersers Dryad.xlsx",
    "11dad465d553f225c537cc9e33563c5828f45cd87c9ac7874c7ab3e5f95c2e75"))
  stopifnot(nrow(a) == 20L, all(is.na(a$id)), sum(is.na(a[[5]])) == 1L)
  a <- a[!is.na(a[[5]]), ]
  stopifnot(!anyDuplicated(a), sum(a$sex == 1) == 17L, round(max(a[[5]])) == 4009L)
  kangaroo <- rows("eastern_grey_kangaroo", "Macropus giganteus", a$cohort, a[[5]])

  result <- rbind(starling, junco, rayadito, badger, sparrow_weaver, hawk, chipmunk, kangaroo)
  rownames(result) <- NULL
  stopifnot(nrow(result) == 469L, length(unique(result$dataset)) == 8L)
  result
}

# Supplement only. This estimates the juvenile-to-adult colony displacement.
# The first adult recapture need not correspond to the first breeding event.
prepare_cohort_weaver <- function(cache_dir = .cohort_animal_cache()) {
  fetch <- function(...) .cohort_animal_fetch(cache_dir, ...)
  d <- utils::read.delim(fetch("4965041", "Capture recapture data.txt",
    "77cafcd2f4dbb0e25bc6b04e8803bca0728f682aa2a4b0621ae49d6c4b04ef12"),
    colClasses = "character", quote = "", na.strings = c("", "NA"))
  # Use only Ring, S and E. All other columns are unnecessary.
  geo <- utils::read.delim(fetch("4965041",
    "Genotypes and sex of all individuals and their colony UTM coordinates.txt",
    "4d1d680e137fed418bb2365017abb5fe41632d328bcbd83bbafb165990ee1838"),
    colClasses = c("character", "NULL", "numeric", "numeric", rep("NULL", 17)),
    quote = "", stringsAsFactors = FALSE)
  stopifnot(nrow(d) == 12482L, !anyNA(d$Ring), !anyDuplicated(geo$Ring))
  juvenile_ids <- unique(d$Ring[d$Age %in% "1"])
  d <- unique(d)
  iso <- startsWith(d$Date, "2013/")
  d$date <- as.Date(d$Date, "%d/%m/%Y")
  d$date[which(iso)] <- as.Date(d$Date[which(iso)], "%Y/%m/%d")
  invalid <- is.na(d$date) | is.na(d$Colony) | format(d$date, "%Y") != d$Year
  d <- d[!d$Ring %in% d$Ring[invalid], ]

  # Use non-target birds seen at one colony as a key between the two files.
  # Require at least two independent rings, unanimous coordinates and a
  # one-to-one site map. The map uses the full survey, not a dated gazetteer.
  key <- unique(d[!d$Ring %in% juvenile_ids, c("Ring", "Colony")])
  single <- !(duplicated(key$Ring) | duplicated(key$Ring, fromLast = TRUE))
  key <- merge(key[single, ], geo, by = "Ring")
  coords <- unique(key[c("Colony", "S", "E")])
  n <- table(key$Colony)
  coords <- coords[n[coords$Colony] >= 2L & table(coords$Colony)[coords$Colony] == 1L, ]
  stopifnot(!anyNA(coords), !anyDuplicated(coords[c("S", "E")]),
            !any(key$Ring %in% juvenile_ids))

  d <- d[order(d$date), ]
  first <- d[!duplicated(d$Ring), ]
  first <- first[first$Age %in% "1", ]
  adult <- d[d$Age %in% "6", ]
  adult <- adult[!duplicated(adult$Ring), ]
  a <- merge(first, adult, by = "Ring", suffixes = c(".juv", ".adult"))
  stopifnot(nrow(a) == 512L, all(a$date.adult > a$date.juv), !anyDuplicated(a$Ring))
  i <- match(a$Colony.juv, coords$Colony)
  j <- match(a$Colony.adult, coords$Colony)
  use <- !is.na(i) & !is.na(j)
  metres <- sqrt((coords$S[i] - coords$S[j])^2 + (coords$E[i] - coords$E[j])^2)
  stopifnot(sum(use) == 444L, sum(metres[use] == 0) == 413L)
  .cohort_rows("sociable_weaver", "Philetairus socius", a$Colony.juv[use],
               metres[use], as.integer(a$Year.adult[use]))
}
