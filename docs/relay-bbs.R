# Colorado, first stop of each standard roadside BBS route, 1997--2019.
# Fixed USGS release 10.5066/P144YU3S. The archive contains no model output.
relay_bbs <- function(root = "../full_runs/spatio-relay") {
  cache <- if (basename(root) == "data") root else file.path(root, "data")
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  base <- "https://www.sciencebase.gov/catalog/file/get/6a0b0b0ab66b0188da36aedd?"
  opts <- options(timeout = max(300L, getOption("timeout")))
  on.exit(options(opts), add = TRUE)
  fetch <- function(name, md5, disk, disk_first = FALSE) {
    path <- file.path(cache, paste0("bbs2026_", name))
    valid <- function(p) file.exists(p) && isTRUE(unname(tools::md5sum(p)) == md5)
    if (!file.exists(path)) {
      url <- paste0(base, c(paste0("name=", name), paste0("f=__disk__", disk)))
      if (disk_first) url <- rev(url)
      tmp <- tempfile(tmpdir = cache)
      on.exit(unlink(tmp))
      for (u in url) {
        success <- tryCatch(suppressWarnings(utils::download.file(u, tmp, mode = "wb",
                                      quiet = TRUE) == 0), error = function(e) FALSE)
        if (success && valid(tmp) && file.rename(tmp, path)) break
      }
      # Some networks reject the default Windows R HTTP client. The fallback
      # uses the same public USGS URLs and validates the same release MD5.
      python <- Sys.which("python")
      if (!file.exists(path) && nzchar(python)) {
        code <- paste("import requests,sys", "r=requests.get(sys.argv[1],timeout=120)",
                      "r.raise_for_status()", "open(sys.argv[2],'wb').write(r.content)", sep = ";")
        for (u in url) {
          status <- tryCatch(system2(python, c("-c", shQuote(code), shQuote(u), shQuote(tmp)),
                                     stdout = FALSE, stderr = FALSE), error = function(e) 1L)
          if (status == 0L && valid(tmp) && file.rename(tmp, path)) break
        }
      }
    }
    if (!valid(path)) stop("Check USGS archive and MD5 for ", path)
    path
  }
  routes <- fetch("Routes.csv", "5fd8404fd91eb6cdbc3577542ea99380",
                  "85%2Ff3%2F30%2F85f33018ad86e77e43031f08e198e53d73532eb8")
  weather <- fetch("Weather.csv", "8ba88dec90dd4b9df03bb2200c750bd6",
                   "99%2F9b%2Faa%2F999baa5fdb09c96980a32e4d599892ae563b28c8", TRUE)
  species <- fetch("SpeciesList.csv", "ae778053cf2db6013f9a24d4e91cae98",
                   "67%2F26%2F5b%2F67265bbc0d9312830188fb7e683ed344f19f5452")
  counts <- fetch("50-StopData.zip", "af3a5533a78a386760540f70d80cb240",
                  "5b%2F8f%2F57%2F5b8f5740e0f92c49ed2679cef4605399c7ca0b87", TRUE)
  r <- read.csv(routes, colClasses = c(RouteName = "NULL"))
  r <- subset(r, CountryNum == 840 & StateNum == 17 &
                RouteTypeID == 1 & RouteTypeDetailID == 1)
  w <- read.csv(weather)
  w <- subset(w, CountryNum == 840 & StateNum == 17 & Year %in% 1997:2019 &
                RPID == 101 & QualityCurrentID == 1 & RunType == 1 & Route %in% r$Route)
  stopifnot(!anyDuplicated(r$Route), !anyDuplicated(w$RouteDataID),
            !anyDuplicated(w[c("Route", "Year")]), nrow(w) == 2269L)

  # Only retain columns through Stop1. The complete species list is needed
  # to distinguish a species absent from a visit from an unobserved visit.
  con <- unz(counts, "50-StopData/Fifty2.csv", open = "r")
  on.exit(close(con), add = TRUE)
  header <- strsplit(readLines(con, n = 1L), ",", fixed = TRUE)[[1]]
  stopifnot(identical(header, c("RouteDataID", "CountryNum", "StateNum",
                    "Route", "RPID", "Year", "AOU", paste0("Stop", 1:50))))
  chunks <- list()
  repeat {
    lines <- readLines(con, n = 40000L, warn = FALSE)
    if (!length(lines)) break
    lines <- lines[grepl("^[0-9]+,840,17,", lines)]
    if (!length(lines)) next
    chunks[[length(chunks) + 1L]] <- read.csv(text = lines, header = FALSE,
      col.names = header, colClasses = c(rep("integer", 8L), rep("NULL", 49L)),
      strip.white = TRUE)
  }
  birds <- do.call(rbind, chunks)
  birds <- birds[birds$RouteDataID %in% w$RouteDataID, ]
  j <- match(birds$RouteDataID, w$RouteDataID)
  stopifnot(all(birds$Route == w$Route[j]), all(birds$Year == w$Year[j]),
            all(birds$RPID == w$RPID[j]), all(birds$Stop1 >= 0),
            !anyDuplicated(birds[c("RouteDataID", "AOU")]),
            all(tabulate(j, nbins = nrow(w)) == w$TotalSpp))
  first <- birds[birds$Stop1 > 0, ]
  w <- w[w$RouteDataID %in% first$RouteDataID, ]
  w <- w[order(w$Year, w$Route), ]
  stopifnot(nrow(w) == 2262L)
  # Species ranking frozen from 1997--2011 only.
  ids <- c(AMRO = 7610L, WEME = 5011L, MODO = 3160L, HOLA = 4740L)
  rank <- sort(table(first$AOU[first$Year <= 2011]), decreasing = TRUE)
  aou <- read.csv(species, colClasses = c(French_Common_Name = "NULL"))
  stopifnot(identical(as.integer(names(rank)[1:4]), unname(ids)),
            all(aou$English_Common_Name[match(ids, aou$AOU)] ==
                  c("American Robin", "Western Meadowlark", "Mourning Dove", "Horned Lark")))
  p <- r[match(w$Route, r$Route), c("Longitude", "Latitude")]
  stopifnot(all(is.finite(as.matrix(p))))
  xy <- terra::crds(terra::project(terra::vect(as.matrix(p), crs = "EPSG:4269"), "EPSG:4326"))
  d <- do.call(rbind, lapply(names(ids), function(id) {
    positive <- first$RouteDataID[first$AOU == ids[[id]]]
    data.frame(project = "BBS_CO", species = id, site = sprintf("CO%03d", w$Route),
               year = as.integer(w$Year), lon = xy[, 1], lat = xy[, 2],
               detected = as.integer(w$RouteDataID %in% positive))
  }))
  rownames(d) <- NULL
  stopifnot(!anyNA(d), !anyDuplicated(d[c("species", "site", "year")]))
  d
}
