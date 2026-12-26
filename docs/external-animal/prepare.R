# Four CC0 Dryad datasets mirrored on Zenodo. See README.md for units and scope.
# Raw archives stay in the OS temporary directory unless cache_dir is specified.
prepare_external_animal <- function(
    cache_dir = file.path(dirname(tempdir()), "spatioSDM-animal")) {
  if (!requireNamespace("readxl", quietly = TRUE))
    stop("Install 'readxl' to read the Florida scrub-jay workbook.")
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  if (!dir.exists(cache_dir)) stop("Cannot create cache directory: ", cache_dir)

  sha256 <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE))
      stop("On this R version install 'digest' for SHA-256 checks.")
    function(path) digest::digest(file = path, algo = "sha256")
  }

  # Dryad SHA-256 digests match the copies served by Zenodo.
  fetch <- function(record, filename, checksum) {
    path <- file.path(cache_dir, filename)
    if (file.exists(path)) {
      if (sha256(path) != checksum)
        stop("Cached file has a different SHA-256 checksum: ", path)
      return(path)
    }
    tmp <- tempfile(tmpdir = cache_dir)
    on.exit(unlink(tmp))
    urls <- sprintf(c("https://zenodo.org/api/records/%s/files/%s/content",
                      "https://zenodo.org/records/%s/files/%s?download=1"),
                    record, filename)
    for (url in urls) {
      status <- tryCatch(utils::download.file(url, tmp, mode = "wb", quiet = TRUE),
                         error = function(e) 1L)
      if (status == 0L && file.exists(tmp) && sha256(tmp) == checksum) {
        if (!file.rename(tmp, path)) stop("Cannot cache: ", filename)
        return(path)
      }
    }
    stop("Could not retrieve a verified copy of ", filename, " from Zenodo.")
  }

  build <- function(dataset, species, year, km, expected_n, n_years, n_zero) {
    stopifnot(is.numeric(km), length(km) == expected_n, length(year) == expected_n,
              all(is.finite(km)), all(km >= 0), sum(km == 0) == n_zero,
              all(is.finite(year)), all(year == as.integer(year)),
              length(unique(year)) == n_years)
    idx <- order(year, seq_along(year))
    data.frame(dataset = dataset, series = species, group = as.integer(year[idx]),
               distance = km[idx], stringsAsFactors = FALSE)
  }

  swallow <- utils::read.csv(fetch(
    "5655858", "natal_dispersal.csv",
    "dde2cf0aeda09835dfb8324c0f8c63962658840263d47446809aea884008b21c"
  ), sep = ";", stringsAsFactors = FALSE)
  stopifnot(!anyNA(swallow$idadult), !anyDuplicated(swallow$idadult),
            all((swallow$farm.ahy == swallow$farm.hy) == (swallow$distance == 0)))

  owl <- utils::read.csv(fetch(
    "5831920", "local_recruit_data.csv",
    "6ccd33b201c8019ec9e8da35e401c777dd1e81ef640b06441abcd0dfbeab863a"
  ), sep = ";", stringsAsFactors = FALSE)
  stopifnot(!anyNA(owl$Offspring_ID), !anyDuplicated(owl$Offspring_ID))

  # The panel repeats the final distance across semesters. Take only the
  # recorded event; never fill missing distances from an earlier row.
  jay <- readxl::read_excel(fetch(
    "5006615", "FLScrubJay_dispersal.xlsx",
    "4c888c08118b1ac2e332d7ba6cb0150e76f77e69bbf4ef2617801aa5e05c0840"
  ), sheet = "Data", col_types = "text")
  stopifnot(nrow(jay) == 2173L, length(unique(jay$JayID)) == 607L)
  jay <- jay[jay$Disperse == "1", ]
  stopifnot(nrow(jay) == 601L, !anyNA(jay$JayID), !anyDuplicated(jay$JayID),
            all(jay$Seq == jay$DispSeq), sum(is.na(jay$DispDist)) == 16L)
  jay <- jay[!is.na(jay$DispDist), ]

  # Only dispersers have the displacement endpoint defined by the paper.
  deer <- utils::read.table(fetch(
    "4503837", "data_dispersal_revised.txt",
    "1b1e4187b724fc9fdacf58b7f1346d0237aad859377fa75934e889b0ba16fb2a"
  ), header = TRUE, stringsAsFactors = FALSE)
  stopifnot(nrow(deer) == 146L, !anyDuplicated(deer),
            all(deer$Dispersal_yes_no %in% c("yes", "no")),
            all((deer$Dispersal_yes_no == "yes") ==
                (substr(deer$Dispersal_Status, 1, 2) %in% c("AD", "CD", "PD"))))
  deer <- deer[deer$Dispersal_yes_no == "yes", ]

  rbind(
    build("tree_swallow", "Tachycineta bicolor", swallow$year.hy,
          swallow$distance / 1000, 193L, 15L, 43L),
    build("tawny_owl", "Strix aluco", owl$Year_of_birth,
          owl$natal_dispersal, 192L, 35L, 0L),
    build("florida_scrub_jay", "Aphelocoma coerulescens", as.integer(jay$YearBorn),
          as.numeric(jay$DispDist) / 1000, 585L, 35L, 28L),
    build("roe_deer", "Capreolus capreolus", deer$Year,
          deer$Dispersal_Distance_km, 72L, 13L, 0L)
  )
}
