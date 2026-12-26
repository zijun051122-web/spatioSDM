# Common cache for four archives and an independent fifth study.
.new_animal_fetcher <- function(cache_dir) {
  if (!requireNamespace("readxl", quietly = TRUE))
    stop("Install 'readxl' to read the bird data.")
  if (!dir.exists(cache_dir) && !dir.create(cache_dir, recursive = TRUE))
    stop("Cannot create cache: ", cache_dir)
  sha256 <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE))
      stop("Install 'digest' for SHA-256 checks on this version of R.")
    function(path) digest::digest(file = path, algo = "sha256")
  }
  function(record, name, expected) {
    dest <- file.path(cache_dir, name)
    if (file.exists(dest)) {
      if (sha256(dest) != expected) stop("Checksum mismatch: ", dest)
      return(dest)
    }
    tmp <- tempfile(tmpdir = cache_dir)
    on.exit(unlink(tmp))
    urls <- sprintf(c("https://zenodo.org/api/records/%s/files/%s/content",
                      "https://zenodo.org/records/%s/files/%s?download=1"),
                    record, name)
    for (url in urls) {
      status <- tryCatch(utils::download.file(url, tmp, mode = "wb", quiet = TRUE),
                         error = function(e) 1L)
      if (status == 0L && file.exists(tmp) && sha256(tmp) == expected) {
        if (!file.rename(tmp, dest)) stop("Cannot cache ", dest)
        return(dest)
      }
    }
    stop("Could not download a verified copy of ", name)
  }
}

# Four independent archives. See README.md for event definitions and limitations.
prepare_new_animal <- function(
    cache_dir = file.path(dirname(tempdir()), "spatioSDM-new-animal")) {
  fetch <- .new_animal_fetcher(cache_dir)
  rows <- function(dataset, series, group, km, n, ngroup, nzero) {
    stopifnot(length(group) == n, !anyNA(group), length(unique(group)) == ngroup,
              is.numeric(km), length(km) == n, all(is.finite(km)), all(km >= 0),
              sum(km == 0) == nzero)
    idx <- order(group, seq_along(group), method = "radix")
    data.frame(dataset = dataset, series = series, group = as.character(group[idx]),
               distance = km[idx], stringsAsFactors = FALSE)
  }

  # Only the observed breeding patch, not the nine other alternatives per bird.
  dat <- new.env(parent = emptyenv())
  objects <- load(fetch("5000138", "rawD.Rdata",
    "3c695baa763f088315d276e41e7b6b03d4a6f136e14da3b4295d299e54a6986c"),
    envir = dat)
  stopifnot("rawD" %in% objects, nrow(dat$rawD) == 10220L, all(table(dat$rawD$RN) == 10))
  tit <- dat$rawD[dat$rawD$real == 1, ]
  stopifnot(!anyNA(tit$RN), !anyDuplicated(tit$RN),
            all(tit$winter == tit$gjaar), all(tit$bjaar == tit$winter + 1),
            all(as.character(tit$T_gb) == as.character(tit$bgb)),
            all((tit$pgb == tit$bgb) == (tit$T_mindist == 0)),
            round(mean(tit$T_mindist), 1) == 332.3, max(tit$T_mindist) == 2209)

  parakeet <- readxl::read_excel(fetch(
    "4452758", "DawsonPell_2021_B_Natal_dispersal.xlsx",
    "efa6a24504d9532a20d32ef894530771a667377486013f31568bb9d1261b7741"))
  stopifnot(!anyNA(parakeet$ID), !anyDuplicated(parakeet$ID),
            all(parakeet$Found_in_first_year == "Y"),
            all((parakeet[["Remained in same tree in 1st year"]] == 1) ==
                (parakeet[["Dispersal distance"]] == 0)))

  # Includes mortality and last transmission endpoints, as in the source.
  owl <- utils::read.csv(fetch("10119091", "distancebysex_input.csv",
    "14056ea40cc0cffdbee6327c4e9053a8fc6777c748aa7085ac7fe7ab3a01eb04"))
  # Two 'max' values are below 'final'. Preserve the published endpoint,
  # check it against total path length, and flag these records in README.
  stopifnot(!anyNA(owl$ID), !anyDuplicated(owl$ID), all(owl$final <= owl$total),
            setequal(owl$ID[owl$final > owl$max], c(197816, 197828)),
            sum(owl$year == 2020) == 8L, sum(owl$year == 2021) == 23L)

  # Complete locations for the paper's distance regression. The censored
  # distribution is a separate analysis; use it only to confirm distance units.
  wp <- utils::read.csv(fetch("5391920", "dispersal_distance.csv",
    "f57f45d986e0cbba9bd2f7870836a68891f3a85202151e011ab86468a4521fd2"))
  dist <- utils::read.csv(fetch("5391920", "dispersal_distribution.csv",
    "fd7d087eabdf2ef2b5f256cd617126fc90cf249aa36d3367c314c47bb72bc3d7"))
  known <- dist$Final_known == 1
  stopifnot(!anyNA(wp$RowID), !anyDuplicated(wp$RowID), !anyNA(wp$Fire.size),
            nrow(dist) == 28L, sum(known) == 15L,
            all(dist$Left_interval[known] == dist$Right_interval[known]),
            all(dist$Left_interval[known] %in% round(wp$Total_Dist / 1000, 3)))
  fire <- paste0("burn_", formatC(wp$Fire.size, format = "f", digits = 1, decimal.mark = "."))

  rbind(
    rows("great_tit", "Parus major", tit$winter, tit$T_mindist / 1000, 1022L, 16L, 496L),
    rows("monk_parakeet", "Myiopsitta monachus", parakeet$ID,
         parakeet[["Dispersal distance"]] / 1000, 76L, 76L, 31L),
    rows("barred_owl", "Strix varia", owl$year, owl$final, 31L, 2L, 0L),
    rows("black_backed_woodpecker", "Picoides arcticus", fire,
         wp$Total_Dist / 1000, 19L, 7L, 0L)
  )
}

# Fifth study, separate from the first four. All distances are verified against
# the source UTM coordinates before excluding records with ambiguous band IDs.
prepare_flicker <- function(
    cache_dir = file.path(dirname(tempdir()), "spatioSDM-new-animal")) {
  fetch <- .new_animal_fetcher(cache_dir)
  z <- readxl::read_excel(fetch("4980350", "natalrecruitdistance.xlsx",
    "a359afc706d4e201c503924bd41f84382c7d52ebdaca9a147274267b8b4a5a81"),
    sheet = "natalrecruitdistance")
  meters <- sqrt((z$utmxbirth - z$utmx)^2 + (z$utmybirth - z$utmy)^2)
  stopifnot(nrow(z) == 243L, all(z$sexreturn %in% c("m", "f")),
            all(is.finite(meters)), max(abs(meters - z$distance)) < 1e-7,
            all(z$year > z$yearborn), sum(z$distance == 0) == 2L)
  id <- ifelse(z$sexreturn == "m", z$mbnum, z$fbnum)
  ambiguous <- duplicated(id) | duplicated(id, fromLast = TRUE)
  stopifnot(sum(is.na(id)) == 1L, sum(ambiguous) == 2L,
            all(id[ambiguous] == 160391452))
  keep <- !is.na(id) & !ambiguous
  stopifnot(!anyDuplicated(id[keep]), sum(keep) == 240L,
            sum(z$distance[keep] == 0) == 2L,
            setequal(z$yearborn[keep], setdiff(1997:2012, 1999)))
  i <- which(keep)
  i <- i[order(z$yearborn[i], i)]
  data.frame(dataset = "northern_flicker", series = "Colaptes auratus",
             group = as.character(z$yearborn[i]), distance = z$distance[i] / 1000,
             stringsAsFactors = FALSE)
}
