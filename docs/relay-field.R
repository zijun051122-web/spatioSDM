# From the package root:
# source("docs/relay-field.R")
# d <- relay_field("../full_runs/spatio-relay")
# AGES, CC BY-NC 4.0. See relay-field.md for the six DOIs and interpretation.
.relay_field_file <- function(root, year, md5) {
  cache <- file.path(root, "data")
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  dest <- file.path(cache, paste0("relay-field-", year, ".zip"))
  valid <- function(f) file.exists(f) && unname(tools::md5sum(f)) == md5
  if (!file.exists(dest)) {
    tmp <- tempfile(tmpdir = cache, fileext = ".zip")
    on.exit(unlink(tmp))
    url <- sprintf("https://www.ages.at/fileadmin/insektenfunde/Austria_Mosquitoes_Ovitraps_%d.zip",
                   year)
    status <- utils::download.file(url, tmp, mode = "wb", quiet = TRUE)
    if (status != 0L || !valid(tmp) || !file.rename(tmp, dest)) {
      stop("Cannot download or verify AGES archive for ", year)
    }
  }
  if (!valid(dest)) stop("Changed AGES archive: ", dest)
  dest
}

.relay_field_year <- function(path, year) {
  taxa <- c("Aedes albopictus", "Aedes geniculatus", "Aedes japonicus")
  cols <- c("locationID", "eventID", "eventDate", "eventRemarks", "lifeStage",
            "scientificName", "samplingProtocol", "occurrenceStatus",
            "decimalLatitude", "decimalLongitude", "coordinateUncertaintyInMeters",
            "individualCount")
  header <- names(utils::read.delim(unz(path, "occurrence.txt"), nrows = 0L))
  stopifnot(all(cols %in% header))
  a <- utils::read.delim(unz(path, "occurrence.txt"), quote = "", comment.char = "",
                         colClasses = ifelse(header %in% cols, NA_character_, "NULL"),
                         stringsAsFactors = FALSE)
  a <- a[a$scientificName %in% taxa & a$eventRemarks == "trap status: ok", ]
  stopifnot(all(a$samplingProtocol == "Ovitrap"), all(a$lifeStage == "egg"),
            all(substr(a$eventDate, 1L, 4L) == year),
            all(a$coordinateUncertaintyInMeters == 25),
            all(a$occurrenceStatus %in% c("present", "absent")),
            all((a$occurrenceStatus == "absent") == (a$individualCount == 0)),
            !anyDuplicated(a[c("eventID", "scientificName")]))
  sites <- unique(a[c("locationID", "decimalLongitude", "decimalLatitude")])
  stopifnot(!anyDuplicated(sites$locationID))
  # Require a minimum effort for every taxon, without imputing a zero for
  # missing species, missing visits or genus-only identifications.
  effort <- table(a$locationID, factor(a$scientificName, levels = taxa))
  sites <- sites[sites$locationID %in% rownames(effort)[rowSums(effort >= 5L) == 3L], ]
  do.call(rbind, lapply(taxa, function(sp) {
    hits <- a$locationID[a$scientificName == sp & a$occurrenceStatus == "present"]
    data.frame(project = "Austria", species = gsub(" ", "", sp),
               site = sites$locationID, year = year,
               lon = sites$decimalLongitude, lat = sites$decimalLatitude,
               detected = as.integer(sites$locationID %in% hits))
  }))
}

relay_field <- function(root = "../full_runs/spatio-relay") {
  md5 <- c("b3d1cbfe5ee2bc68d15cec5d51ed275a", "861e09ce791eabfd2ae44860fd935864",
           "5b3cf9777b345c4a05168ee7ac5d6f70", "3639f111496e2d2cfe11a13f679435d4",
           "a9fffb8097e4e6fc22c2138336f28cd4", "966634a204175d7fb5a2dcd403380a78")
  d <- do.call(rbind, lapply(2020:2025, function(y) {
    path <- .relay_field_file(root, y, md5[y - 2019L])
    .relay_field_year(path, y)
  }))
  sites <- unique(d[c("site", "lon", "lat")])
  stopifnot(!anyDuplicated(sites$site), all(complete.cases(d)),
            all(d$lon > 9 & d$lon < 18), all(d$lat > 46 & d$lat < 50),
            !anyDuplicated(d[c("site", "species", "year")]), all(d$detected %in% 0:1))
  d <- d[order(d$species, d$year, d$site, method = "radix"), ]
  rownames(d) <- NULL
  d
}
