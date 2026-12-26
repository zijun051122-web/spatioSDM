# Source from the repository root. Only raw observations are read.
prepare_population_plant <- function(cache = file.path(dirname(tempdir()), "spatioSDM-population-plant")) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl for the workbooks.")
  if (!dir.exists(cache) && !dir.create(cache, recursive = TRUE)) stop("Cannot create ", cache)
  fetch <- function(id, file, md5) {
    path <- file.path(cache, paste(id, file, sep = "-"))
    if (!file.exists(path)) {
      tmp <- tempfile(tmpdir = cache)
      on.exit(unlink(tmp))
      urls <- sprintf(c("https://zenodo.org/records/%d/files/%s?download=1",
                        "https://zenodo.org/api/records/%d/files/%s/content"),
                      id, utils::URLencode(file, reserved = TRUE))
      for (url in urls) {
        status <- tryCatch(utils::download.file(url, tmp, mode = "wb", quiet = TRUE),
                           error = function(e) 1L)
        if (status == 0L && file.exists(tmp) && tools::md5sum(tmp) == md5 &&
            file.rename(tmp, path)) break
      }
    }
    if (!file.exists(path) || tools::md5sum(path) != md5) stop("Cannot obtain verified file: ", path)
    path
  }
  rows <- function(dataset, series, group, meters, year = NA_integer_) {
    n <- length(meters)
    stopifnot(n > 0L, is.numeric(meters), all(is.finite(meters) & meters >= 0),
              length(group) == n, !anyNA(group), all(nzchar(group)),
              length(series) %in% c(1L, n), !anyNA(series), all(nzchar(series)),
              length(year) %in% c(1L, n), all(is.na(year) | year == as.integer(year)))
    data.frame(dataset = dataset, series = series, group = as.character(group),
               distance = meters / 1000, year = as.integer(year), stringsAsFactors = FALSE)
  }

  # Seed-level movements from the offer plot to a primary cache, in meters.
  path <- fetch(4962272, "Secondary seed dispersal data.zip", "ddfb263455e9acc07df3fc599a5354fd")
  d <- utils::read.csv(unz(path, "4 Cache data.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  d$owner <- trimws(d$owner)
  id <- d[["cache_no."]]
  stopifnot(nrow(d) == 489L, length(unique(id)) == 309L,
            !anyDuplicated(d[c("cache_no.", "seed_id")]),
            all(stats::ave(d$seed_id, id, FUN = length) == d[["seeds/cache"]]),
            all(rowSums(table(id, d$owner) > 0) == 1L),
            identical(as.integer(table(d$owner)), c(147L, 280L, 62L)))
  sidhu <- rows("Sidhu2015", d$owner, id, d$distance)

  # Ant-depot observations. Retain only recovered endpoints from included surveys.
  x <- utils::read.csv(fetch(7150123, "Corridor_Myrm2018_ObservationData.csv",
                             "694b7eac30e0b5d163111f79f1b74c27"), stringsAsFactors = FALSE)
  s <- utils::read.csv(fetch(7150123, "Corridor_Myrm2018_SurveyInfo.csv",
                             "69e2bf970aa1a69bdfa119058ebcfc85"), stringsAsFactors = FALSE)
  s <- s[is.na(s$RemoveObservation), ]
  names(s)[names(s) == "Gridpole"] <- "GridPole"
  key <- c("Block", "Patch", "GridPole")
  x <- x[x$LocationDispersed %in% c("AntDropped", "Nest") & !is.na(x$DistanceDisp_CM), ]
  stopifnot(nrow(s) == 56L, !anyDuplicated(s[key]), nrow(x) == 131L,
            all(grepl("^Seed([1-9]|10)$", x$SeedNumber)), !anyDuplicated(x[c(key, "SeedNumber")]))
  x <- merge(x, s[c(key, "PatchType")], by = key, all.x = TRUE, sort = FALSE)
  stopifnot(nrow(x) == 131L, !anyNA(x$PatchType), all(table(x$Block, x$PatchType) > 0),
            length(unique(x$Block)) == 4L, sum(x$DistanceDisp_CM == 0) == 1L)
  burt <- rows("Burt2022", gsub(" ", "_", tolower(x$PatchType)), x$Block, x$DistanceDisp_CM / 100)

  # Recovered wire-tagged seeds measured from the nest entrance. Ten offered per nest.
  b <- readxl::read_excel(fetch(4546656, "GBZ_etall_2021_Insects_redispersal_dataset.xlsx",
                                "fb9eda3be4a07ef4a3206129bc11d6b4"), sheet = 1, skip = 5)
  ant <- c("Cataglyphis_savignyi", "Messor_ebeninus", "Messor_arenarius")
  stopifnot(nrow(b) == 251L, all(b$Ant_species %in% 1:3),
            all(table(b$nest_no) <= 10L), all(rowSums(table(b$nest_no, b$Ant_species) > 0) == 1L),
            all(colSums(table(b$nest_no, b$Ant_species) > 0) == 10L),
            identical(as.integer(table(b$Ant_species)), c(94L, 78L, 79L)))
  ben <- rows("BenZvi2021", ant[b$Ant_species], b$nest_no, b$Distance_meters)

  # Radio-tagged walnuts. Use the published distance field and the start of each season.
  path <- fetch(7140424, "dataset_JEcol_Magpies.xlsx", "7798f1e8f3ed2e23d23d3f9030787c06")
  m <- readxl::read_excel(path, sheet = "dataset_main")
  feeder <- readxl::read_excel(path, sheet = "feeders.gps")
  i <- match(paste0("Feeder", m$Feeder), feeder$id)
  discrepancy <- abs(sqrt((m$X - feeder$xcoord[i])^2 + (m$Y - feeder$ycoord[i])^2) - m$Distdisp)
  stopifnot(nrow(m) == 148L, !anyNA(m$Nut_id), !anyDuplicated(m[c("year", "Nut_id")]),
            all(m$year %in% c("2016/17", "2017/18")), all(table(m$year, m$Feeder) > 0),
            all(round(range(m$Distdisp), 2) == c(5.05, 84.95)), sum(discrepancy > 1) == 55L)
  magpie <- rows("MolinaMorales2023", "walnut", m$Feeder, m$Distdisp, as.integer(substr(m$year, 1, 4)))

  # Tape measurements within the 1 m search radius stated in the paper, section 2.3.
  h <- readxl::read_excel(fetch(8018035, "Butler_-_Haemanthus_deformis_seed_dispersal_data.xlsx",
                                "251ab9248a74aeabd2a892de9821db7c"), sheet = "seed distances")
  stopifnot(nrow(h) == 321L, sum(h$seednumber == 0) == 17L,
            sum(h$distancecm > 100, na.rm = TRUE) == 32L)
  h <- h[h$seednumber > 0 & !is.na(h$distancecm) & h$distancecm <= 100, ]
  stopifnot(nrow(h) == 272L, !anyDuplicated(h[c("year", "sites", "UNIQUEseed", "seednumber")]),
            sum(h$distancecm == 0) == 11L, all(h$sites %in% c("Cato Ridge", "Cumberland")))
  cato <- h[h$sites == "Cato Ridge", ]
  cumb <- h[h$sites == "Cumberland", ]
  stopifnot(nrow(cato) == 74L, length(unique(cato$plantnumber)) == 16L, all(cato$year == 2019),
            !anyDuplicated(cato[c("plantnumber", "seednumber")]),
            identical(as.integer(table(cumb$year)), c(72L, 126L)))
  # Plant codes change meaning in the second Cumberland survey. Keep each survey together.
  lily1 <- rows("Butler2023", "Cato_Ridge", cato$plantnumber, cato$distancecm / 100)
  lily2 <- rows("Butler2023", "Cumberland", cumb$year, cumb$distancecm / 100, cumb$year)

  out <- rbind(sidhu, burt, ben, magpie, lily1, lily2)
  stopifnot(nrow(out) == 1291L, nrow(unique(out[c("dataset", "series")])) == 12L,
            sum(out$distance == 0) == 12L, sum(!is.na(out$year)) == 346L)
  out
}
