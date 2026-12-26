# Run from the source tree. All archives and extracted files stay outside it.
prepare_new_seed <- function(cache = file.path(dirname(tempdir()), "spatioSDM-new-seed"),
                             verify_units = FALSE) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl for the bee workbook.")
  if (!dir.exists(cache) && !dir.create(cache, recursive = TRUE)) stop("Cannot create ", cache)
  fetch <- function(id, file, md5) {
    path <- file.path(cache, paste(id, file, sep = "-"))
    if (!file.exists(path)) {
      tmp <- tempfile(tmpdir = cache)
      on.exit(unlink(tmp))
      url <- sprintf("https://zenodo.org/records/%d/files/%s?download=1",
                     id, utils::URLencode(file, reserved = TRUE))
      if (utils::download.file(url, tmp, mode = "wb", quiet = TRUE) != 0 ||
          tools::md5sum(tmp) != md5 || !file.rename(tmp, path)) {
        stop("Cannot retrieve or verify ", file)
      }
    }
    if (tools::md5sum(path) != md5) stop("Corrupt archive or changed source: ", path)
    path
  }
  member <- function(path, name) {
    # Some archive members use CR-only line endings. Read via a regular file.
    tmp <- tempfile()
    dir.create(tmp)
    on.exit(unlink(tmp, recursive = TRUE))
    f <- utils::unzip(path, files = name, exdir = tmp, junkpaths = TRUE)
    stopifnot(length(f) == 1L, file.exists(f))
    utils::read.csv(f, stringsAsFactors = FALSE)
  }
  rows <- function(dataset, series, group, distance_m) {
    stopifnot(is.numeric(distance_m), all(is.finite(distance_m) & distance_m >= 0),
              length(group) == length(distance_m), !anyNA(group), !anyNA(series))
    data.frame(dataset = dataset, series = series, group = as.character(group),
               distance = distance_m / 1000, stringsAsFactors = FALSE)
  }

  # Numbered winged fruits released from a 40 m tower. Do not use the
  # transect counts or the mechanistic model output from the same archive.
  z <- fetch(4997451, "Data files.zip", "ac8157b8158fcbddf2dbc117d29fa5d9")
  a <- member(z, "Data files/Individual fruits.csv")
  a <- a[!is.na(a$DistFrmTower), ]
  stopifnot(nrow(a) == 1309L, all(a$Year == 1983), length(unique(a$Parent)) == 20L,
            !anyDuplicated(a[c("Year", "Parent", "Fruit")]))
  tower <- rows("Augspurger2016", "Platypodium_elegans", a$Parent, a$DistFrmTower)

  # One CERVUS-based maternal-paternal separation per identified offspring.
  p <- utils::read.csv(fetch(4954336, "PollenDispersal_SeedLevel.csv",
                             "8e8ef8c4a770e0bd230af7454eae75af"), check.names = FALSE)
  names(p) <- trimws(names(p))
  stopifnot(nrow(p) == 280L, !anyDuplicated(p$Offspring), length(unique(p$Mother)) == 34L,
            all(rowSums(table(p$Mother, p$Population) > 0) == 1L))
  pollen <- rows("OConnell2018", paste0("Miconia_", p$Population), p$Mother,
                 p$Mother_Sire_Distance)
  if (isTRUE(verify_units)) {
    # Cross-check the unit against the published reproductive-tree coordinates.
    # These overlapping trees are not counted as another independent study.
    trees <- readxl::read_excel(fetch(4975053, "genotypes_Miconia affinis.xlsx",
                                      "576e5b9b60d6e0a40a62a3dd06b6a30d"),
                                sheet = "reproductive trees", range = "C1:E1024")
    key <- function(id) sub("^([A-Z]+)_?0*", "\\1", id)
    ids <- key(trees$id_individual)
    i <- match(key(p$Mother), ids)
    j <- match(key(p$Father), ids)
    stopifnot(!anyDuplicated(ids), !anyNA(i), !anyNA(j))
    lat <- trees$latitude
    lon <- trees$longitude
    dx <- (lon[i] - lon[j]) * cos((lat[i] + lat[j]) * pi / 360)
    approx_m <- 111195 * sqrt(dx^2 + (lat[i] - lat[j])^2)
    stopifnot(max(abs(approx_m / p$Mother_Sire_Distance - 1)) < 0.01)
  }

  # Separate maternal coordinate list and one paternal coordinate per offspring.
  # Join by ID. Repeated progeny arrays from one palm share a holdout group.
  z <- fetch(5963008, "DistanceCalculation.zip", "6b2d5852ee43cc7d405372a3438f3213")
  parents <- member(z, "DistanceCalculation/AssignedFathers.csv")
  coords <- member(z, "DistanceCalculation/data.csv")
  reference <- member(z, "DistanceCalculation/output.csv")
  mothers <- unique(stats::na.omit(coords[1:3]))
  stopifnot(nrow(parents) == 800L, !anyDuplicated(parents$Offspring.ID),
            identical(parents$Candidate.father.ID, coords$Candidate.father.ID),
            nrow(mothers) == 34L, !anyDuplicated(mothers$MotherID))
  i <- match(parents$Mother.Id, mothers$MotherID)
  meters <- sqrt((mothers$UTM1[i] - coords$UTM1.1)^2 + (mothers$UTM2[i] - coords$UTM2.1)^2)
  # Check the unordered set of all 41 published progeny-array means.
  batch <- cumsum(c(TRUE, diff(i) != 0))
  avg <- as.numeric(tapply(meters, batch, mean))
  stopifnot(length(avg) == 41L, nrow(reference) == 41L, sum(meters == 0) == 5L,
            max(abs(sort(avg) - sort(reference$mean))) < 1e-8)
  palm <- rows("DiazMartin2022", "Oenocarpus_bataua", parents$Mother.Id, meters)

  # Spool-tracked seeds. Use the first observed dispersed state per seed.
  # Keep a station in the same holdout group across both release years.
  first_moved <- function(file, md5) {
    x <- utils::read.csv(fetch(4989560, file, md5), sep = ";", fileEncoding = "latin1")
    x <- x[x$Destino == "D", c("Pontos", "Semente", "Data", "Distancia")]
    x$Data <- as.Date(x$Data, "%d.%m.%Y")
    stopifnot(!anyNA(x), !anyDuplicated(x[c("Pontos", "Semente", "Data")]))
    x <- x[order(x$Data), ]
    x[!duplicated(x[c("Pontos", "Semente")]), ]
  }
  s1 <- first_moved("Resultados15.08cutieira_Pronto_para_Importar.csv",
                    "b38921bd560ae6cd663a1a7c11dfec9f")
  s2 <- first_moved("Resultados_cutieira_01.08.2018_ppi.csv",
                    "3120e528872285115739f48038f448b8")
  stopifnot(nrow(s1) == 59L, nrow(s2) == 61L, all(format(s1$Data, "%Y") == "2017"),
            all(format(s2$Data, "%Y") == "2018"))
  s <- rbind(s1, s2)
  agouti <- rows("Mittelman2020", "Joannesia_princeps", s$Pontos, s$Distancia)

  # Ancillary movement study. Net displacement per observed foraging bout.
  b <- readxl::read_excel(fetch(4985071, "Brunetetal-NetDistances-ForagingBehavior-PlosOne.xlsx",
                                "a7f50e26d0b75fb113829fe5bd008ade"), sheet = "NetDistances")
  b <- b[rowSums(is.na(b)) < ncol(b), ]
  stopifnot(nrow(b) == 308L, !anyNA(b), sum(b$NetDistanceTraveled == 0) == 1L,
            all(table(b$beespecies, b$year) > 0))
  bee <- rows("Brunet2019", paste0("bee_", b$beespecies), b$year, b$NetDistanceTraveled / 100)

  rbind(tower, pollen, palm, agouti, bee)
}
