# Source from the repository root. No archived script is executed.
prepare_risk_plant <- function(cache = file.path(dirname(tempdir()), "spatioSDM-risk-plant")) {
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
  rows <- function(dataset, series, group, meters) {
    n <- length(meters)
    stopifnot(n > 0L, is.numeric(meters), all(is.finite(meters) & meters >= 0),
              length(group) == n, !anyNA(group), all(nzchar(group)),
              length(series) == n, !anyNA(series), all(nzchar(series)))
    data.frame(dataset = dataset, series = series, group = as.character(group),
               distance = meters / 1000, year = NA_integer_, stringsAsFactors = FALSE)
  }

  # Tagged palms. Workbook b contains the measured distances despite the README file list.
  g <- readxl::read_excel(fetch(5914383, "Galvez_Hernandez2022b.xlsx",
                                "40d7d7230ddc705c6a7e5f79a1218cec"), na = c("NA", "NA "))
  a <- readxl::read_excel(fetch(5914383, "Galvez_Hernandez2022a.xlsx",
                                "d9fbcd22feaad8940f03c9e172973386"))
  i <- match(g$seed, a$seed.id)
  use <- !is.na(g$distance)
  stopifnot(nrow(g) == 400L, !anyDuplicated(g$seed), nrow(a) == 400L,
            !anyDuplicated(a$seed.id), !anyNA(i), all(g$season == a$season[i]),
            identical(g$seed[g$set != a$set[i]], 300),
            setequal(g$seed[use & a$status[i] == 0], c(387, 879)),
            all(use == !is.na(g$x) & use == !is.na(g$y)))
  # Batch membership comes from the deployment table, joined by unique seed id.
  # This resolves seed 300 (set 1 vs. 2) and keeps each measured id block together.
  g$set <- a$set[i]
  g <- g[use, ]
  blocks <- table(g$set, (g$seed - 1) %/% 20)
  stopifnot(nrow(g) == 151L, length(unique(g$set)) == 17L,
            all(rowSums(blocks > 0) == 1L), all(colSums(blocks > 0) == 1L),
            identical(as.integer(table(g$plot)), c(50L, 101L)),
            all(g$distance > 0 & g$distance <= 45),
            max(abs(sqrt(g$x^2 + g$y^2) - g$distance)) < 1e-10)
  palms <- rows("Galvez2022", g$plot, g$set, g$distance)

  # Extract only the tagged-acorn workbook from the verified RAR file.
  rar <- fetch(4954764, "Sunyer et al.rar", "70ab7ac61cd305c5dfc6855a68067644")
  tmp <- tempfile("sunyer-")
  if (!dir.create(tmp)) stop("Cannot create ", tmp)
  on.exit(unlink(tmp, recursive = TRUE))
  xls <- file.path(tmp, "acorns.xls")
  tar <- Sys.which(c("bsdtar", "tar"))
  for (exe in tar[nzchar(tar)]) {
    status <- system2(exe, c("-xf", shQuote(normalizePath(rar)), "-C", shQuote(tmp),
                            "acorns.xls"), stdout = FALSE, stderr = FALSE)
    if (status == 0L && file.exists(xls)) break
  }
  if (!file.exists(xls)) stop("Install bsdtar with RAR support (libarchive-tools).")
  stopifnot(tools::md5sum(xls) == "aafc66496bcab4004f88ab0dbc271546")
  s <- readxl::read_excel(xls, sheet = "aglans", range = "A1:Q361")
  cm <- s[["distance_1 (cm)"]]
  use <- !is.na(cm)
  stopifnot(nrow(s) == 360L, !anyDuplicated(s$code), all(table(s$plot, s$treatment, s$sp) == 3),
            sum(use) == 210L, all(s$handled[use] == 1), all(s$moved[use] == (cm[use] > 0)),
            sum(!use & s$moved == 1) == 13L, sum(cm[use] == 0) == 23L,
            length(unique(s$plot[use])) == 20L)
  acorns <- rows("Sunyer2013", paste(s$sp[use], s$treatment[use], sep = "_"),
                 s$plot[use], cm[use] / 100)

  # Only the actual 2016 walnuts. Use the recorded endpoint, never the sum of steps.
  w <- readxl::read_excel(fetch(4936430, "Passive_dispersal.xls",
                                "d00bb9fe845f1f6cdd46aa9f51461959"), sheet = "Data", skip = 3)
  stopifnot(nrow(w) == 600L, !anyDuplicated(w$Walnut_ID), all(table(w$Field_ID) == 100L),
            all(rowSums(table(w$Field_ID, w$Type) > 0) == 1L))
  w <- w[!is.na(w$Net_distance), ]
  steps <- as.matrix(w[paste0("d", 1:12)])
  path <- rowSums(steps)
  # Diagnostic only. Each of the 13 measurements is recorded to a tenth of a metre.
  tolerance <- 13 * 0.05 + 1e-8
  stopifnot(nrow(w) == 530L, sum(w$Net_distance == 0) == 29L,
            identical(as.integer(table(w$Type)), c(258L, 272L)),
            sum(is.na(path)) == 11L, sum(w$Net_distance > path + tolerance, na.rm = TRUE) == 2L,
            sum(2 * apply(steps, 1, max) > path + w$Net_distance + tolerance, na.rm = TRUE) == 18L)
  walnuts <- rows("Lenda2018", w$Type, w$Field_ID, w$Net_distance)

  out <- rbind(palms, acorns, walnuts)
  stopifnot(nrow(out) == 891L, nrow(unique(out[c("dataset", "series")])) == 10L,
            sum(out$distance == 0) == 52L, nrow(unique(out[c("dataset", "group")])) == 43L)
  out
}
