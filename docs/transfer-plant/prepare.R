# Fetch the four original files into a temporary cache outside the source tree.
prepare_transfer_plant <- function(cache = file.path(dirname(tempdir()), "spatioSDM-transfer-plant")) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl for the two workbooks.")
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
  rows <- function(dataset, series, group, distance_m, year = NA_integer_) {
    n <- length(distance_m)
    stopifnot(n > 0L, is.numeric(distance_m), all(is.finite(distance_m) & distance_m >= 0),
              length(group) == n, !anyNA(group), all(nzchar(group)),
              length(series) %in% c(1L, n), !anyNA(series), all(nzchar(series)),
              length(year) %in% c(1L, n), all(is.na(year) | year == as.integer(year)))
    data.frame(dataset = dataset, series = series, group = as.character(group),
               distance = distance_m / 1000, year = as.integer(year), stringsAsFactors = FALSE)
  }

  # Island scrub-jay cache observations. The acorn abundance index is not a weight.
  p <- utils::read.csv(fetch(4999538, "Pesendorfer_etal_ISSJ_caches.csv",
                             "5c21fb4476810bf3c926d34b19541b08"), stringsAsFactors = FALSE)
  stopifnot(nrow(p) == 791L, !anyDuplicated(p$X), identical(sort(unique(p$year)), 2009:2011),
            all(table(p$plot, p$year) > 0), length(unique(p$plot)) == 3L,
            identical(as.integer(table(p$year)), c(226L, 301L, 264L)))
  jay <- rows("Pesendorfer2016", "acorn_cache", p$plot, p$dist, p$year)

  # First completed transport of each labelled seed. Exclude unobserved endpoints.
  r <- utils::read.csv(fetch(6412401, "Ruzi_Suarez_data_Ectatomma_ruidum_distance_deposition.csv",
                             "6ecf0eca37e721790a1ed3c70b64a2e9"), stringsAsFactors = FALSE)
  r$site <- trimws(r$site)
  r <- r[r$movement_num == "one" & r$destination != "lost", ]
  stopifnot(nrow(r) == 37L, !anyDuplicated(r[c("year", "site", "rep_num", "seed_color")]),
            all(table(r$site, r$year) > 0), length(unique(r$site)) == 4L,
            identical(sort(unique(r$year)), 2015:2016),
            identical(as.integer(table(r$year)), c(19L, 18L)))
  labelled <- rows("Ruzi2022", "Zanthoxylum_ekmanii", r$site, r$distance_cm / 100, r$year)

  # Keep the final recorded locations, not every sighting of a repeatedly moved seed.
  x <- fetch(11387985, "data.xlsx", "e3e26065946213a7352c7876da0e34e3")
  k <- readxl::read_excel(x, sheet = "dispersal events")
  k <- k[k[["seed present"]] == "yes", ]
  s <- readxl::read_excel(x, sheet = "sticky traps")
  stopifnot(nrow(k) == 626L, length(unique(k$plot)) == 16L, sum(k$distance > 150) == 30L,
            nrow(s) == 506L, length(unique(s$measurement)) == 5L)
  ants <- rows("Konecna2023", paste("ant", k$species, k$treatment, sep = "_"),
               k$plot, k$distance / 100)
  sticky <- rows("Konecna2023", "sticky_Knautia", s$measurement, s$distance / 100)

  # Select only the field observations. Tree IDs include both numbers and strings.
  m <- readxl::read_excel(fetch(4963770, "dryad_10.1111oik.02884.xlsx",
                                "2d87cfe212077ccf539f90f295713ea0"),
                          sheet = "observed_data",
                          col_types = c("text", "numeric", "numeric", "text", "text", "text"))
  tree <- toupper(trimws(m$Tree))
  stopifnot(nrow(m) == 1465L, sum(m$Distance == 0) == 23L, !anyNA(m$Landscape),
            length(unique(m$Landscape)) == 5L, nrow(unique(data.frame(m$Landscape, tree))) == 79L)
  oak <- rows("MoranLopez2016", paste0("oak_", m$Landscape), tree, m$Distance)

  out <- rbind(jay, labelled, ants, sticky, oak)
  stopifnot(nrow(out) == 3425L, nrow(unique(out[c("dataset", "series")])) == 12L,
            sum(out$distance == 0) == 23L, sum(!is.na(out$year)) == 828L)
  out
}
