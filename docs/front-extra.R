# Run from the repository root. See front-extra.md for sources and design.
source("docs/atlas-input.R", encoding = "UTF-8")
front_extra_plan <- data.frame(project = c("WetFlanders", "ABVFlanders", "CzechLSD"),
                               base = c(2018L, 2010L, 2021L), dt = c(3L, 3L, 2L),
                               km = c(2, 1, 3))

.front_file <- function(root, name, urls, md5) {
  cache <- file.path(root, "data")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(cache, name)
  check <- function(f) file.exists(f) && unname(tools::md5sum(f)) == md5
  if (!file.exists(path)) {
    old <- options(timeout = max(300L, getOption("timeout")))
    on.exit(options(old))
    tmp <- tempfile(tmpdir = cache)
    on.exit(unlink(tmp), add = TRUE)
    for (u in urls) {
      ok <- tryCatch(utils::download.file(u, tmp, mode = "wb", quiet = TRUE) == 0L,
                     error = function(e) FALSE)
      if (ok && check(tmp) && file.rename(tmp, path)) break
    }
  }
  if (!check(path)) stop("Missing or changed archive: ", path)
  path
}

# Keep the sampling-event denominator separate from positive records.
# Waterbird surveys with an explicit zero remain eligible.
.front_belgium <- function(root, wet) {
  key <- if (wet) "watervogels-occurrences" else "abv-events"
  ver <- if (wet) "3.15" else "1.13"
  md5 <- if (wet) "e7f5dc0818c73b8e6a754038d85b5753" else "8724bc986a2dbb44cab318a6b649b3a7"
  u <- paste0("https://ipt.inbo.be/archive.do?r=", key)
  f <- .front_file(root, paste0(key, ".zip"), c(paste0(u, "&v=", ver), u), md5)
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  utils::unzip(f, files = c("event.txt", "occurrence.txt"), exdir = tmp)
  read <- function(file, cols) data.table::fread(file.path(tmp, file), sep = "\t",
    quote = "", select = cols, data.table = FALSE, nThread = 2L, showProgress = FALSE)
  field <- if (wet) "locationID" else "verbatimLocality"
  e <- read("event.txt", c("id", "eventDate", "samplingEffort", field, "geodeticDatum",
                           "decimalLatitude", "decimalLongitude"))
  o <- read("occurrence.txt", c("id", "scientificName", "individualCount",
                               "occurrenceStatus", "identificationVerificationStatus"))
  stopifnot(!anyDuplicated(e$id), all(e$geodeticDatum == "WGS84"),
            all(o$id %in% e$id), all(o$occurrenceStatus == "present"),
            all(o$identificationVerificationStatus == "validated"), all(o$individualCount > 0))
  e$site <- e[[field]]
  date <- as.character(e$eventDate)
  e$year <- as.integer(substr(date, 1L, 4L))
  if (wet) {
    e <- e[e$year <= 2024L & substr(date, 6L, 7L) == "01" &
             e$samplingEffort == "complete survey of location & all waterbirds counted", ]
  } else {
    stopifnot(all(e$samplingEffort == "6 times 5 minutes count per UTM 1km"))
    e <- e[e$year <= 2016L, ]
  }
  e$key <- paste(e$year, e$site)
  n <- table(e$key)
  ok <- names(n)[n == (if (wet) 1L else 3L)]
  if (!wet) ok <- setdiff(ok, e$key[!e$id %in% o$id])
  e <- e[e$key %in% ok, ]
  v <- unique(data.frame(key = e$key, site = e$site, year = e$year,
                         lon = e$decimalLongitude, lat = e$decimalLatitude))
  j <- match(o$id, e$id)
  ix <- which(!is.na(j))
  list(visits = v, detections = unique(data.frame(key = e$key[j[ix]], species = o$scientificName[ix])))
}

.front_czech <- function(root) {
  fetch <- function(id, name, md5) {
    urls <- c(sprintf("https://zenodo.org/api/records/%s/files/%s/content", id, name),
              sprintf("https://zenodo.org/records/%s/files/%s?download=1", id, name))
    .front_file(root, paste0(id, "_", name), urls, md5)
  }
  a <- read.csv2(fetch(20055371, "count_data_LSD_2018-2025.txt",
                       "9c9d04f46a6da35fcf9104e7e6101028"), stringsAsFactors = FALSE)
  routes <- sf::st_read(fetch(20055371, "lsd.geojson", "aef895cbdd8f5d2601d3c6aa6dda772a"),
                        quiet = TRUE)
  previous <- sf::st_read(fetch(22646194, "jpsp.geojson", "f9391b07c38bc0e250a12035c62b3929"),
                          quiet = TRUE)
  stopifnot(nrow(a) == 73164L, !anyDuplicated(routes$Name), all(a$Count > 0),
            all(a$Period %in% c("I", "II")), nrow(previous) == 351L)
  # Route p1 is chosen by design, without inspecting target detections.
  routes <- routes[routes$Path == 1L, ]
  line <- sf::st_transform(sf::st_geometry(routes), 3035)
  old <- sf::st_transform(sf::st_geometry(previous), 3035)
  far <- lengths(sf::st_is_within_distance(line, old, dist = 5000)) == 0L
  xy <- sf::st_coordinates(sf::st_transform(sf::st_centroid(line), 4326))
  a <- a[a$Transect == "p1" & a$Name %in% routes$Name[far], ]
  a$key <- paste(a$Year, a$Name)
  both <- intersect(a$key[a$Period == "I"], a$key[a$Period == "II"])
  a <- a[a$key %in% both, ]
  j <- match(a$Name, routes$Name)
  v <- unique(data.frame(key = a$key, site = a$Name, year = a$Year, lon = xy[j,1], lat = xy[j,2]))
  list(visits = v, detections = unique(data.frame(key = a$key, species = a$Species)))
}

.front_choose <- function(raw, plan) {
  v <- raw$visits
  obs <- raw$detections
  stopifnot(!anyNA(v), !anyDuplicated(v$key),
            !anyDuplicated(unique(v[c("site", "lon", "lat")])$site))
  step <- 1000*plan$km
  grid <- at_grid(v, plan$base, step)
  xy <- terra::crds(terra::project(terra::vect(v, geom = c("lon","lat"), crs = "EPSG:4326"),
                                  terra::crs(grid)))
  v$cell <- terra::cellFromXY(grid, xy)
  v$x <- terra::xyFromCell(grid, v$cell)[,1L]
  base <- v[v$year == plan$base, ]
  base <- base[order(base$site, method = "radix"), ]
  base <- base[!duplicated(base$cell), ]
  cut <- unname(quantile(base$x, 0.75, type = 1))
  west <- base[base$x < cut - step/2, ]
  # Only western baseline records determine the shortlist. A site omitted
  # from a baseline cell by the fixed ordering has no vote in the ranking.
  train_names <- obs$species[obs$key %in% west$key]
  counts <- table(train_names[grepl("^[A-Z][a-z]+ [a-z]+$", train_names)])
  counts <- counts[counts >= 10L & counts <= nrow(west) - 10L]
  taxa <- names(counts)[order(abs(as.numeric(counts) - nrow(west)/2),
                              names(counts), method = "radix")]
  stopifnot(length(taxa) >= 2L)
  make <- function(taxon) {
    data.frame(project = plan$project, species = gsub(" ", "", taxon), site = v$site,
               year = as.integer(v$year), lon = v$lon, lat = v$lat,
               detected = as.integer(v$key %in% obs$key[obs$species == taxon]))
  }
  message(plan$project, " western training cells = ", nrow(west), ", cutoff = ", cut,
          ", selected = ", paste(taxa[1:2], counts[taxa[1:2]], collapse = ", "))
  do.call(rbind, lapply(taxa[1:2], make))
}

front_extra <- function(root) {
  z <- front_extra_plan
  d <- rbind(.front_choose(.front_belgium(root, TRUE), z[1, ]),
             .front_choose(.front_belgium(root, FALSE), z[2, ]),
             .front_choose(.front_czech(root), z[3, ]))
  stopifnot(!anyNA(d), !anyDuplicated(d[c("project", "species", "site", "year")]))
  rownames(d) <- NULL
  d
}
