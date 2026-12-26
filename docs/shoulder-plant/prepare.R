# Source from the repository root. No archived script is executed.
prepare_shoulder_plant <- function(cache = file.path(dirname(tempdir()), "spatioSDM-shoulder-plant"),
                                  supplement = FALSE) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl for the workbooks.")
  if (!dir.exists(cache) && !dir.create(cache, recursive = TRUE)) stop("Cannot create ", cache)
  fetch <- function(id, file, md5) {
    path <- file.path(cache, paste(id, file, sep = "-"))
    if (!file.exists(path)) {
      tmp <- tempfile(tmpdir = cache)
      on.exit(unlink(tmp))
      urls <- if (grepl("^[0-9]+[.]", file)) {
        sprintf(c("https://ndownloader.figshare.com/files/%s",
                  "https://figshare.com/ndownloader/files/%s",
                  "https://api.figshare.com/v2/file/download/%s"),
                tools::file_path_sans_ext(file))
      } else sprintf(c("https://zenodo.org/records/%d/files/%s?download=1",
                        "https://zenodo.org/api/records/%d/files/%s/content"),
                      id, utils::URLencode(file, reserved = TRUE))
      for (url in urls) {
        status <- tryCatch(suppressWarnings(utils::download.file(url, tmp, mode = "wb", quiet = TRUE)),
                           error = function(e) 1L)
        if (status == 0L && file.exists(tmp) && tools::md5sum(tmp) == md5 &&
            file.rename(tmp, path)) break
      }
    }
    if (!file.exists(path) || tools::md5sum(path) != md5) stop("Cannot obtain verified file: ", path)
    path
  }

  rows <- function(dataset, series, group, metres, year) {
    stopifnot(all(is.finite(metres)), all(metres >= 0), !anyNA(group), !anyNA(series))
    data.frame(dataset = dataset, series = as.character(series), group = as.character(group),
               year = as.integer(year), distance = metres / 1000, stringsAsFactors = FALSE)
  }

  # Same maternal tree OR same granary => same group, including transitive links.
  connected <- function(mother, trap) {
    lab <- match(mother, sort(unique(mother), method = "radix"))
    repeat {
      new <- ave(ave(lab, trap, FUN = min), mother, FUN = min)
      if (identical(new, lab)) break
      lab <- new
    }
    paste0("cluster_", lab)
  }

  # Thompson et al. The Lxxxx prefix identifies the granary oak in sheet 1.
  # The maternal pericarp genotype is matched to adult trees in sheet 2.
  path <- fetch(4944639, "Thompson_DataDryad_Genotypes_Q.lobata_Q.agrifolia.xlsx",
                "507e6dc0d440bf3ea8d6413d8fa6adec")
  q <- readxl::read_excel(path, sheet = 1, skip = 2, .name_repair = "minimal")
  g <- q[q$Year == "Adult", ]
  x <- readxl::read_excel(path, sheet = 2, skip = 2, .name_repair = "minimal")
  a <- x[x$Year == "Adult", ]
  s <- x[x$Year != "Adult", ]
  stopifnot(nrow(g) == 317L, nrow(a) == 285L, nrow(s) == 655L,
            !anyDuplicated(g$SampleID), !anyDuplicated(a$SampleID),
            !anyDuplicated(paste(s$Year, s$SampleID)), all(grepl("^L[0-9]{4}_", s$SampleID)))
  granary <- match(as.character(as.integer(substr(s$SampleID, 2L, 5L))), g$SampleID)
  stopifnot(!anyNA(granary), length(unique(granary)) == 22L)
  genotype <- function(d) {
    do.call(cbind, lapply(seq(3, 21, 2), function(j) {
      left <- d[[j]]
      right <- d[[j + 1L]]
      stopifnot(all((left == 0) == (right == 0)))
      cbind(pmin(left, right), pmax(left, right))
    }))
  }
  ag <- genotype(a)
  sg <- genotype(s)
  good <- which(rowSums(sg == 0) == 0)
  # Missing adult data cannot rule out competing parents.
  compatible <- vapply(good, function(i) {
    rowSums(sweep(ag, 2, sg[i, ], "!=") & ag != 0) == 0
  }, logical(nrow(a)))
  single <- colSums(compatible) == 1
  m <- max.col(t(compatible[, single]), ties.method = "first")
  complete <- rowSums(ag[m, ] == 0) == 0
  m <- m[complete]
  i <- good[single][complete]
  k <- granary[i]
  stopifnot(length(i) == 545L, length(unique(m)) == 52L,
            all(table(s$Year[i]) == c(388L, 157L)), all(ag[m, ] == sg[i, ]))
  oak <- rows("Thompson2014", "Quercus_agrifolia", connected(a$SampleID[m], g$SampleID[k]),
              sqrt((a$N[m] - g$N[k])^2 + (a$W[m] - g$W[k])^2), s$Year[i])

  # One individually numbered acorn per row. Unretrieved cases have unreliable
  # numeric codes (34 zeros, one positive) and are never converted to zero.
  x <- read.csv2(fetch(4967865, "rodent_dispersal.csv", "4e760ea59ec5cfc53a8f5e2934977b38"),
                 stringsAsFactors = FALSE)
  stopifnot(nrow(x) == 720L, !anyDuplicated(x[c("plot", "station", "seed")]))
  z <- subset(x, found == 1)
  stopifnot(nrow(z) == 685L, all((z$distance == 0) == (z$removed == 0)),
            sum(z$distance == 0) == 588L)
  red <- rows("Bogdziewicz2017", "Quercus_rubra", z$plot, z$distance / 100, 2014L)

  # In Gabon use only the second sheet (the experiment, not the pilot).
  # Conditions that flag tag loss, thread cutting or entanglement are excluded.
  x <- readxl::read_excel(fetch(4949481, "RosinPoulsen_SeedFateGabon.xlsx",
                                "caaf7b425bfe23edc3c52ef9c1ebe197"), sheet = 2)
  d <- x[["Distance (m)"]]
  stopifnot(nrow(x) == 76L, sum(is.na(d)) == 1L, sum(d == ">15m (not found)", na.rm = TRUE) == 4L)
  known <- !is.na(d) & d != ">15m (not found)"
  use <- known & !grepl("thread|tag removed|caught", x$Condition)
  stopifnot(sum(use) == 61L, sum(d[use] == "0") == 15L)
  # The paper fixes this experiment to Sep 22-Nov 2, 2014. Four rows carry
  # the last day as 2015. Group by month/day and keep a single field season.
  date <- format(x$Date, "%Y-%m-%d", tz = "UTC")
  stopifnot(sum(date == "2015-11-02") == 4L, all(substr(date, 6, 10) >= "09-22"))
  gabon <- rows("Rosin2017", x$Species[use], substr(date[use], 6, 10),
                as.numeric(d[use]), 2014L)

  # Join to the source-tree file for season and group. Collapse coincident
  # published coordinates even if the authors used different tree labels.
  x <- read.csv(fetch(4544026, "3_Distance_moved.csv", "5933e1969c1cab85a09ac83b925fbed4"),
                stringsAsFactors = FALSE)
  trees <- read.csv(fetch(4544026, "2_Seed_fate.csv", "84319a79d10054b62cf33e4e72286aa0"),
                    stringsAsFactors = FALSE)
  j <- match(x$Tree_id, trees$Tree_id)
  stopifnot(nrow(x) == 161L, !anyDuplicated(trees$Tree_id), !anyNA(j),
            all(trees$Tree_sp[j] == x$Tree_sp), all(trees$Forest_type[j] == x$Forest_type),
            length(unique(x$Tree_id)) == 28L, all(endsWith(trees$End_date[j], "-18")))
  observed <- sort(unique(j))
  xy <- paste(trees$Latitude, trees$Longitude)
  at <- observed[match(xy[j], xy[observed])]
  india <- rows("Gopal2020", gsub(" ", "_", x$Tree_sp), trees$Tree_id[at],
                x$Distance_moved_m, 2018L)

  # Rows are dispersal events or marked seeds, not estimated species means.
  x <- read.csv(fetch(32880176, "66248861.csv", "ed96c659093d65da1f6b8bb461c2610c"),
                stringsAsFactors = FALSE)
  stopifnot(nrow(x) == 150L, sum(duplicated(x)) == 5L, round(mean(x$Distance), 1) == 4.5)
  madagascar <- rows("Okawa2026", "Anacolosa_pervilleana", x$Trail, x$Distance, 2025L)

  x <- readxl::read_excel(fetch(4993348, "Raw data.xlsx", "d5e3a82a4dbac8846ec532fff0698a31"),
                          sheet = 3, na = c("", "NA"))
  z <- x[!is.na(x[[3]]), ]
  stopifnot(nrow(x) == 45L, nrow(z) == 33L, !anyNA(z[[2]]), all(table(z$Habitat) == 11L))
  qinling <- rows("Zhu2018", "Corydalis_giraldii", z$Habitat, as.numeric(z[[3]]) / 100, 2013L)

  x <- read.csv(fetch(7738988, "Obj2_Dispersal_Distance.csv", "26159f2914494b09dc130234a94837e9"),
                stringsAsFactors = FALSE)
  stopifnot(nrow(x) == 62L, sum(duplicated(x)) == 21L, all(x$date == "11/24/21"),
            length(unique(x$site)) == 1L)
  piper <- rows("Nelson2023", "Piper", x$station, x$dispersal.distance, 2021L)

  studies <- list(oak, red, gabon, india, madagascar, qinling, piper)
  stopifnot(all(vapply(studies, function(z) length(unique(z$group)), integer(1)) ==
                  c(13L, 4L, 11L, 27L, 11L, 3L, 12L)))

  # Separate evidence with uncertain independence. These two studies never
  # enter the default dataset. No year has been imputed for either one.
  if (isTRUE(supplement)) {
    x <- readxl::read_excel(fetch(4990279, "Dryad_data_Oliveira_seed_dispersal.xls",
                                  "35bbac75123b6d3841705b523fb0b3bc"), range = "A1:F1470")
    z <- x[!is.na(x[[6]]), ]
    stopifnot(nrow(z) == 772L, all(z[[5]] == "yes"), sum(z[[6]] < 0.05) == 118L)
    brazil <- rows("Oliveira2019", gsub(" ", "_", z[[3]]), z$Plot, z[[6]], NA_integer_)
    x <- readxl::read_excel(fetch(4613905, "inidividual_seeds_removal_dataset.xlsx",
                                  "7b49c4a48166b966052524e320699ff2"))
    stopifnot(nrow(x) == 802L, all(x$distnest %in% c(1, 10)))
    israel <- rows("BenZvi2020", "Sternbergia_clusiana", x$site, x$distance, NA_integer_)
    studies <- c(studies, list(brazil, israel))
  }
  out <- do.call(rbind, studies)
  rownames(out) <- NULL
  out
}
