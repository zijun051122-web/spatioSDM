# Base R only. No calls on source(), no writes to the working tree.
# Use the archived CSV bytes; do not round distances or expand tied records.
prepare_external_seed <- function(
    cache = file.path(Sys.getenv("TEMP", unset = tempdir()), "spatioSDM-external-seed"),
    include_mimics = FALSE) {
  if (!dir.exists(cache) && !dir.create(cache, recursive = TRUE)) {
    stop("Cannot create cache directory: ", cache)
  }
  fetch <- function(local, remote, md5, sep) {
    path <- file.path(cache, local)
    if (!file.exists(path)) {
      tmp <- tempfile(tmpdir = cache)
      on.exit(unlink(tmp))
      url <- paste0("https://zenodo.org/records/", remote, "?download=1")
      status <- utils::download.file(url, tmp, mode = "wb", quiet = TRUE)
      if (status != 0 || tools::md5sum(tmp) != md5) stop("Download failed: ", url)
      if (!file.rename(tmp, path)) stop("Cannot cache ", local)
    }
    if (tools::md5sum(path) != md5) stop("Cache checksum mismatch: ", path)
    utils::read.csv(path, sep = sep, stringsAsFactors = FALSE)
  }
  rows <- function(name, series, group, km) {
    stopifnot(is.numeric(km), all(is.finite(km)), all(km >= 0),
              !anyNA(series), !anyNA(group))
    data.frame(dataset = name, series = as.character(series),
               group = as.character(group), distance = km, stringsAsFactors = FALSE)
  }

  # Yu et al. 2025. Keep all 15 seeds at each offering point together.
  # Groups contain multiple points. Their numeric codes recur across treatments.
  y <- fetch("flies.csv",
             "15706493/files/Yu_et_al_Current_Biology_Full%20raw%20dataset.csv",
             "4c67480a160590325f67d317cb1be12b", ",")
  treatments <- paste0(gsub("&", "_", y$Fly_seed_sizes, fixed = TRUE),
                       "_present", y$Fly_presence)
  point <- interaction(treatments, y$Group, y$Seed_point, drop = TRUE)
  stopifnot(nrow(y) == 2580L, sum(y$Distance_total == 0) == 22L,
            length(unique(treatments)) == 8L, all(table(treatments, y$Group) > 0),
            nlevels(point) == 172L, all(table(point) == 15L))
  out <- rows("Yu2025", treatments, y$Group, y$Distance_total / 1e5) # cm to km

  # Gonzalez-Varo et al. 2017. One event per genetically identified wild olive
  # seed, with source habitat stratification and whole source trees held out.
  o <- fetch("olive.csv", "4937543/files/fully_identified_dispersal_events.csv",
             "19472fe82d159dff4698c37c7666adde", ";")
  stopifnot(nrow(o) == 248L, !anyDuplicated(o$seed_id),
            length(unique(o$source_id)) == 48L,
            all(rowSums(table(o$source_id, o$source_habitat) > 0) == 1L))
  out <- rbind(out, rows("GonzalezVaro2017", paste0("olive_", o$source_habitat),
                         o$source_id, o$dispersal_distance_m / 1000))

  # Optional separate sensitivity sample: artificial markers, not plants.
  if (isTRUE(include_mimics)) {
    f <- fetch("fox.csv",
               "5009832/files/Gonzalez-Varo_et_al_2017_seed_dispersal_events.csv",
               "5d0fe7852cc336562237dc7b180cc3fd", ";")
    stopifnot(nrow(f) == 104L, length(unique(f$scat_id)) == 95L,
              all(rowSums(table(f$scat_id, f$year) > 0) == 1L))
    out <- rbind(out, rows("GonzalezVaro2017_mimics", paste0("mimic_", f$disperser_species),
                           f$year, f$euclidean_dispersal_distance / 1000))
  }
  out
}
