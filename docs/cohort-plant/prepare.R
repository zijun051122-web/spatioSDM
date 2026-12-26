# Source from the repository root. No archived script is executed.
prepare_cohort_plant <- function(cache = file.path(dirname(tempdir()), "spatioSDM-cohort-plant")) {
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
               distance = metres / 1000, year = as.integer(year), stringsAsFactors = FALSE)
  }

  # Same maternal tree OR same trap => same group, including transitive links.
  connected <- function(mother, trap) {
    lab <- match(mother, sort(unique(mother), method = "radix"))
    repeat {
      new <- ave(ave(lab, trap, FUN = min), mother, FUN = min)
      if (identical(new, lab)) break
      lab <- new
    }
    paste0("cluster_", lab)
  }

  # Milleron et al. Maternal tissue identifies the mother, not the father.
  # Do not use proximity to assign a parent. A missing genotype is a wildcard.
  d <- read.delim(fetch(4935760, "MilleronMEC121049.txt", "25741aff35fcc1a1793efe97237ed7c6"),
                  check.names = FALSE)
  a <- d[startsWith(d$ID_Sample, "Adult_"), ]
  s <- d[startsWith(d$ID_Sample, "m!"), ]
  e <- d[startsWith(d$ID_Sample, "e!"), ]
  stopifnot(nrow(a) == 364L, nrow(s) == 158L, nrow(e) == nrow(s), !anyDuplicated(d$ID_Sample))
  e <- e[match(sub("^m!", "e!", s$ID_Sample), e$ID_Sample), ]
  stopifnot(all(e$X_UTM == s$X_UTM), all(e$Y_UTM == s$Y_UTM))
  geno <- function(z) {
    do.call(cbind, lapply(seq(4L, 14L, 2L), function(j) {
      x <- z[[j]]
      y <- z[[j + 1L]]
      stopifnot(all((x == 0) == (y == 0)))
      cbind(pmin(x, y), pmax(x, y))
    }))
  }
  ag <- geno(a)
  sg <- geno(s)
  eg <- geno(e)
  complete <- which(rowSums(sg == 0) == 0)
  compat <- vapply(complete, function(i) {
    rowSums(sweep(ag, 2, sg[i, ], "!=") & ag != 0) == 0
  }, logical(nrow(a)))
  unique_match <- colSums(compat) == 1
  u <- complete[unique_match]
  m <- max.col(t(compat[, unique_match]), ties.method = "first")
  stopifnot(length(complete) == 115L, length(u) == 68L, !any(ag[m, ] == 0))
  # Every typed embryo locus must inherit at least one maternal allele.
  for (j in seq(1L, 11L, 2L)) {
    loci <- j + 0:1
    stopifnot(all(vapply(u, function(i) {
      eg[i, j] == 0 || any(eg[i, loci] %in% sg[i, loci])
    }, logical(1))))
  }
  trap <- paste(s$X_UTM[u], s$Y_UTM[u])
  stopifnot(length(unique(m)) == 8L, length(unique(trap)) == 12L,
            !anyDuplicated(data.frame(trap, eg[u, ])))
  beech <- rows("Milleron2013", "Fagus_sylvatica", connected(a$ID_Sample[m], trap),
                sqrt((s$X_UTM[u] - a$X_UTM[m])^2 + (s$Y_UTM[u] - a$Y_UTM[m])^2), 2008L)

  # Radio-tagged acorns, two independent feeder layouts. Coordinates in the
  # workbook's second sheet only describe season one. Use reported metres.
  path <- fetch(14156705, "26681255.xlsx", "becf146e6a30762c9c124a9012c4c356")
  x <- readxl::read_excel(path, sheet = 1)
  feeder <- readxl::read_excel(path, sheet = 2)
  stopifnot(nrow(x) == 220L, !anyDuplicated(x$n_total), !anyDuplicated(x[c("year", "n_by_year")]),
            !anyDuplicated(x[c("year", "X", "Y")]), all(x$year %in% c("2015-2016", "2016-2017")))
  f <- x[x$year == "2015-2016", ]
  j <- match(f$feeder, feeder$feeder)
  check <- sqrt((f$X - feeder$X[j])^2 + (f$Y - feeder$Y[j])^2)
  stopifnot(nrow(f) == 178L, max(abs(check - f$distance)) < 0.013)
  magpie <- rows("MartinezBaroja2021", "acorn", paste(x$year, x$feeder, sep = "_"),
                 x$distance, substr(x$year, 6L, 9L))

  # First movement only. One tagged acorn is repeated identically on two rows.
  x <- read.csv(fetch(32190504, "64302081.csv", "da251bc09613cb64f0b0fd978e640c76"),
                sep = ";", stringsAsFactors = FALSE)
  z <- subset(x, numdesplaz == 1 & !is.na(distance))
  stopifnot(nrow(x) == 391L, nrow(z) == 195L, identical(z$tag[duplicated(z)], "L14INF"))
  z <- unique(z)
  stopifnot(nrow(z) == 194L, !anyDuplicated(z$tag_new))
  # Trial-day 30 after 9 December falls in the following calendar year.
  # Hold back all seeds offered on the same date, even across stations.
  late <- z$diaofre == "9-dec" & z$diadesplaz == 30
  by_batch <- ave(z$year + late, z$year, z$diaofre, FUN = max)
  stopifnot(sum(late) == 37L, all(z$year[late] == 2015), sum(by_batch == 2016L) == 68L)
  squirrel <- rows("PuenteRuiz2026", z$species, z$site, z$distance, by_batch)

  # Ant removals with a known endpoint. The original distances are centimetres.
  x <- readxl::read_excel(fetch(34112808, "69697809.xlsx", "5ef44455a2a7d3869ac7cda68390dd4b"))
  key <- c("Seed_species_code", "Transect", "Station", "Sampling_campaign",
           "Time_period", "Seed_replicate")
  stopifnot(nrow(x) == 4783L, !anyDuplicated(x[key]))
  z <- subset(x, !is.na(Dispersal_distance) & Interaction_type == "R" & Disappeared == "N")
  date <- z$Sampling_date
  year <- 2000L + as.integer(substring(date, nchar(date) - 1L))
  stopifnot(nrow(z) == 447L, all(year == 2024L + (z$Sampling_campaign > 2)))
  ant <- rows("Nascimento2026", z$Seed_species_code, paste(z$Transect, z$Station, sep = "_"),
              z$Dispersal_distance / 100, year)

  # Original cache, not recovery or re-caching. The following spring supplies
  # an availability bound, not an imputed calendar date of seed movement.
  x <- readxl::read_excel(fetch(35361094, "72701857.xlsx", "fc6a17b1d90467f4bc1dec726066dafb"))
  stopifnot(nrow(x) == 23040L, !anyDuplicated(x[c("year", "site", "tag")]),
            all((x$SH == 1) == !is.na(x$distance_SH)), all((x$SH == 1) == (x$fate == "SH")))
  z <- x[x$SH == 1, ]
  stopifnot(nrow(z) == 3973L, !anyNA(z$recovered))
  cache_seed <- rows("Ma2026", z$species, z$site_std, z$distance_SH, z$year + 1L)

  # The third worksheet repeats the distance records in the second one.
  # Confirm the unit from the archived plot label, without sourcing its code.
  path <- fetch(29606753, "56412710.xlsx", "745d8c718c7fc3936ec0ace1c8c047ec")
  labels <- readLines(fetch(29606753, "56417759.txt", "b0ed04ea7ee0bc6f2bbbae52e11cd009"),
                      warn = FALSE)
  stopifnot(any(grepl("Dispersal distance (m)", labels, fixed = TRUE, useBytes = TRUE)))
  x <- readxl::read_excel(path, sheet = 2)
  z <- x[!is.na(x$distance), ]
  check <- readxl::read_excel(path, sheet = 3)
  stopifnot(nrow(x) == 4920L, all(table(x$species, x$release.point) == 60L),
            nrow(z) == 2745L, sum(z$distance == 0) == 7L,
            sum(duplicated(z[1:10])) == 5L, all(z$consumption + z$successfully.dispersed == 1),
            isTRUE(all.equal(as.data.frame(z[c(1:6, 10)]), as.data.frame(check),
                             check.attributes = FALSE)))
  oak <- rows("Zhang2025", gsub(" ", "_", z$species), z$release.point, z$distance, NA_integer_)

  studies <- list(beech, magpie, squirrel, ant, cache_seed, oak)
  stopifnot(all(vapply(studies, function(z) length(unique(z$group)), integer(1)) ==
                  c(7L, 17L, 3L, 30L, 13L, 41L)))
  out <- do.call(rbind, studies)
  rownames(out) <- NULL
  out
}
