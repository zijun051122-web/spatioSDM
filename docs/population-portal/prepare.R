# PortalData 6.133.0. Only the six verified CSV files below enter this analysis.
.portal_commit <- "a72d6f619059a2eec380a3888480eb7bf708cd4b"
.portal_cache <- function() file.path(dirname(tempdir()), "spatioSDM-population-portal")
.portal_files <- c(
  "Rodents/Portal_rodent.csv" = "deb897e7eb34f1a9c3163046833c4b35",
  "Rodents/Portal_rodent_trapping.csv" = "129ed43c20bfdbc0434c375d2f812262",
  "Rodents/Portal_rodent_species.csv" = "0775cc58665986fb07cd2ebbc3d41118",
  "Rodents/Portal_rodent_datanotes.csv" = "8a1b66097437763dfe53cf9fd702c46a",
  "Rodents/Portal_suspect_stakes.csv" = "9adfb8825a66401ed882b73383b804dc",
  "SiteandMethods/Portal_UTMCoords.csv" = "bde107adc4f2ec00b40c9e25edb5f4c9"
)

.portal_archive_members <- function(zip) {
  # GitHub places the 40-character commit in the end-of-central-directory comment.
  con <- file(zip, "rb")
  on.exit(close(con))
  seek(con, where = -62, origin = "end")
  tail <- readBin(con, "raw", 62)
  if (!identical(tail[1:4], as.raw(c(80, 75, 5, 6))) ||
      !identical(tail[21:22], as.raw(c(40, 0))) ||
      !identical(tail[23:62], charToRaw(.portal_commit)))
    stop("This ZIP does not contain the pinned PortalData revision.")
  info <- utils::unzip(zip, list = TRUE)
  i <- match(names(.portal_files), sub("^[^/]+/", "", info$Name))
  if (anyNA(i)) stop("Incomplete PortalData ZIP.")
  info[i, ]
}

.portal_paths <- function(cache_dir, archive = NULL) {
  if (!dir.exists(cache_dir) && !dir.create(cache_dir, recursive = TRUE))
    stop("Cannot create PortalData cache: ", cache_dir)
  if (!is.null(archive)) members <- .portal_archive_members(archive)
  relative <- names(.portal_files)
  paths <- file.path(cache_dir, basename(relative))
  valid <- function(i, path) file.exists(path) && tools::md5sum(path) == .portal_files[[i]]
  fetch <- function(url, path) {
    result <- tryCatch(suppressWarnings(utils::download.file(url, path, mode = "wb",
                                                            quiet = TRUE)),
                       error = function(e) 1L)
    result == 0L
  }
  for (i in seq_along(paths)) {
    if (valid(i, paths[i])) next
    if (file.exists(paths[i])) stop("Cached CSV checksum mismatch: ", paths[i])
    tmp <- tempfile(tmpdir = cache_dir)
    on.exit(unlink(tmp), add = TRUE, after = FALSE)
    if (is.null(archive)) {
      for (ref in c(.portal_commit, "main")) {
        url <- sprintf("https://raw.githubusercontent.com/weecology/PortalData/%s/%s",
                       ref, relative[i])
        if (fetch(url, tmp) && valid(i, tmp)) break
      }
      if (!valid(i, tmp)) {
        # Separate GitHub endpoint in case the raw-file host is unreachable.
        archive <- tempfile(fileext = ".zip")
        on.exit(unlink(archive), add = TRUE)
        url <- paste0("https://codeload.github.com/weecology/PortalData/zip/", .portal_commit)
        if (!fetch(url, archive)) stop("Cannot download the pinned PortalData archive.")
        members <- .portal_archive_members(archive)
      }
    }
    if (!is.null(archive)) {
      con <- unz(archive, members$Name[i], open = "rb")
      raw <- tryCatch(readBin(con, "raw", members$Length[i]), finally = close(con))
      writeBin(raw, tmp)
    }
    if (!valid(i, tmp)) stop("Cannot verify pinned PortalData file: ", relative[i])
    if (!file.rename(tmp, paths[i])) stop("Cannot cache ", paths[i])
  }
  stats::setNames(paths, basename(relative))
}

.portal_state <- new.env(parent = emptyenv())

.portal_layout <- function(path) {
  z <- utils::read.csv(path, stringsAsFactors = FALSE)
  z <- z[z$type == "stake", ]
  # Each grid uses row and column codes 1:7, not sequential indices 1:49.
  codes <- as.vector(outer(10 * (1:7), 1:7, "+"))
  plots <- split(z, z$plot)
  keep <- vapply(plots, function(d) {
    nrow(d) == 49L && setequal(d$number, codes) && all(d$flag == 0) &&
      all(is.finite(d$east) & is.finite(d$north)) && !anyDuplicated(d[c("east", "north")])
  }, logical(1))
  stopifnot(nrow(z) == 1176L, length(plots) == 24L,
            setequal(names(plots)[!keep], c("1", "18", "24")))
  distances <- lapply(plots[keep], function(d) {
    xy <- cbind(d$east, d$north)
    rownames(xy) <- as.character(d$number)
    as.matrix(stats::dist(xy)) / 1000
  })
  # Support depends on station design alone, never on which locations were visited.
  .portal_state$support <- lapply(distances, function(D) {
    stats::setNames(lapply(seq_len(nrow(D)), function(i) sort(unique(D[i, -i]))), rownames(D))
  })
  distances
}

portal_support <- function(group, start) {
  if (length(group) != 1L || length(start) != 1L || anyNA(group) || anyNA(start))
    stop("Supply one plot and one starting stake.")
  if (is.null(.portal_state$support)) {
    paths <- .portal_paths(.portal_cache())
    .portal_layout(paths[["Portal_UTMCoords.csv"]])
  }
  d <- .portal_state$support[[as.character(group)]][[as.character(start)]]
  if (is.null(d)) stop("Plot or stake outside the verified Portal design.")
  d
}

prepare_population_portal <- function(cache_dir = .portal_cache(), archive = NULL) {
  paths <- .portal_paths(cache_dir, archive)
  # "NA" is also a literal species code. Only empty fields denote missing data.
  read <- function(name) utils::read.csv(paths[[name]], na.strings = "",
                                         stringsAsFactors = FALSE)
  D <- .portal_layout(paths[["Portal_UTMCoords.csv"]])
  r <- read("Portal_rodent.csv")
  effort <- read("Portal_rodent_trapping.csv")
  suspect <- read("Portal_suspect_stakes.csv")
  species <- read("Portal_rodent_species.csv")
  notes <- read("Portal_rodent_datanotes.csv")
  targets <- c("PP", "DM", "PB")
  sp <- species[match(targets, species$speciescode), ]
  stopifnot(all(sp$rodent == 1 & sp$censustarget == 1),
            all(c(3, 11, 14, 16) %in% notes$note1),
            nrow(r) == 79828L, !anyDuplicated(r$recordID),
            !anyDuplicated(effort[c("period", "plot")]))
  key <- function(x) paste(x$period, x$plot, sep = "/")
  j <- match(key(r), key(effort))
  keep <- r$period > 0 & !is.na(r$id) & r$pit_tag %in% TRUE & !is.na(j) &
    effort$sampled[j] == 1 & effort$qcflag[j] == 1 & effort$effort[j] == 49
  r <- r[which(keep), ]
  e <- effort[j[which(keep)], ]
  same_date <- r$year == e$year & r$month == e$month & r$day == e$day
  # Two non-target removals (OL, OT) are dated a day later than their survey.
  stopifnot(all(same_date[r$species %in% targets]))
  r <- r[which(same_date), ]

  # Check aliases against all species before restricting to our three targets.
  labels <- unique(r[!is.na(r$species), c("id", "species")])
  inconsistent <- labels$id[duplicated(labels$id)]
  r <- r[r$species %in% targets & !(r$id %in% inconsistent), ]
  stopifnot(nrow(r) == 32476L)
  # In this release note1 is the numeric flag. note2 and note3 denote new tags.
  r <- r[(is.na(r$note1) | r$note1 %in% c(1, 12, 16, 17)) &
           is.na(r$note5) & !(r$recordID %in% suspect$recordID) & !is.na(r$stake), ]
  stopifnot(nrow(r) == 31173L)
  r <- r[r$plot %in% names(D), ]
  stopifnot(nrow(r) == 28015L, all(r$stake %in% rownames(D[[1]])))
  r <- r[order(r$id, r$period, r$recordID, method = "radix"), ]

  # Consider only the first two eligible captures for each ID. Reject a tied
  # period at either endpoint, even when the third record creates the tie.
  pair <- r[c("id", "period")]
  tied <- duplicated(pair) | duplicated(pair, fromLast = TRUE)
  i <- which(!duplicated(r$id))
  i <- i[diff(c(i, nrow(r) + 1L)) >= 2L]
  j <- i + 1L
  stopifnot(length(i) == 4807L, all(r$id[i] == r$id[j]))
  good <- !tied[i] & !tied[j] & r$period[i] < r$period[j] & r$plot[i] == r$plot[j]
  a <- r[i[good], ]
  b <- r[j[good], ]
  stopifnot(!anyDuplicated(a$id), all(a$species == b$species), all(a$year <= b$year))
  x <- data.frame(dataset = "Portal", series = b$species, group = as.character(b$plot),
                  distance = NA_real_, year = as.integer(b$year), start = as.integer(a$stake),
                  stringsAsFactors = FALSE)
  for (g in unique(x$group)) {
    k <- which(x$group == g)
    x$distance[k] <- D[[g]][cbind(as.character(a$stake[k]), as.character(b$stake[k]))]
  }
  stopifnot(all(is.finite(x$distance) & x$distance >= 0),
            all((x$distance == 0) == (a$stake == b$stake)),
            all(as.integer(table(factor(x$series, levels = targets))) == c(2384, 1124, 1052)),
            sum(x$distance == 0) == 490L)
  x <- x[order(match(x$series, targets), x$year, b$plot, b$period, b$recordID), ]
  rownames(x) <- NULL
  x
}
