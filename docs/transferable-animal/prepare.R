# Independent field records. No model fitting or score-based filtering.
.transferable_animal_cache <- function() file.path(dirname(tempdir()), "spatioSDM-transferable-animal")

.transferable_animal_fetch <- function(cache_dir, id, name, sha, figfile = NULL) {
  if (!dir.exists(cache_dir) && !dir.create(cache_dir, recursive = TRUE))
    stop("Cannot create cache directory.")
  checksum <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE)) stop("Please install digest.")
    function(file) digest::digest(file = file, algo = "sha256")
  }
  target <- file.path(cache_dir, paste0(id, "_", name))
  if (file.exists(target)) {
    if (checksum(target) != sha) stop("Checksum failed: ", target)
    return(target)
  }
  opts <- options(timeout = max(getOption("timeout"), 600L))
  tmp <- tempfile(tmpdir = cache_dir)
  on.exit({ options(opts); unlink(tmp) })
  urls <- sprintf(c("https://zenodo.org/api/records/%s/files/%s/content",
                    "https://zenodo.org/records/%s/files/%s?download=1"),
                  id, utils::URLencode(name, reserved = TRUE))
  if (!is.null(figfile))
    urls <- sprintf(c("https://ndownloader.figshare.com/files/%s",
                      "https://figshare.com/ndownloader/files/%s"), figfile)
  for (url in rep(urls, 2L)) {
    rc <- tryCatch(suppressWarnings(utils::download.file(url, tmp, mode = "wb", quiet = TRUE)),
                   error = function(e) 1L)
    if (rc == 0L && file.exists(tmp) && checksum(tmp) == sha) {
      if (!file.rename(tmp, target)) stop("Cannot cache ", target)
      return(target)
    }
  }
  stop("Could not obtain the verified file: ", name)
}


.transferable_field_rows <- function(dataset, series, group, year, km) {
  stopifnot(!anyNA(group), all(nzchar(as.character(group))),
            all(is.finite(km) & km >= 0), length(year) == length(km),
            all(is.na(year) | year == as.integer(year)))
  # Local surrogate labels avoid exporting names of birth territories or groups.
  data.frame(dataset = dataset, series = series,
             group = sprintf("g%03d", match(group, unique(group))),
             year = as.integer(year), distance = as.numeric(km),
             stringsAsFactors = FALSE)
}

.transferable_mole_rat <- function(cache_dir) {
  path <- .transferable_animal_fetch(
    cache_dir, "19196732", "DisperserDataAnalysis.xlsx",
    "7e84a1ccc24d0e49b3e116871113a4ff7f3eb2b662a5d83e8ae06798384be6b8", "34107149")
  a <- readxl::read_xlsx(path, sheet = "DisperserDataAnalysis")
  yr <- as.integer(format(a$RecapDate, "%Y", tz = "UTC"))
  stopifnot(nrow(a) == 76L, !anyNA(a$AnimalID), all(a$RecapDate > a$NatalDate),
            all(a$Year == yr), all(a$NatalGroup != a$RecapGroup))
  hav <- function(lat1, lon1, lat2, lon2) {
    rad <- pi / 180
    v <- sin((lat2 - lat1) * rad / 2)^2 +
      cos(lat1 * rad) * cos(lat2 * rad) * sin((lon2 - lon1) * rad / 2)^2
    2 * 6378.137 * asin(sqrt(pmin(1, v)))
  }
  km <- with(a, hav(Lat1, Long1, Lat2, Long2))
  # Audit the archived R code's reversed longitude/latitude. Never return this version.
  reversed <- with(a, hav(Long1, Lat1, Long2, Lat2))
  stopifnot(abs(mean(reversed) - 0.909728) < 1e-6, abs(mean(km) - 0.872819) < 1e-6)
  idx <- order(a$RecapDate, a$NatalDate)
  idx <- idx[!duplicated(a$AnimalID[idx])]
  stopifnot(length(idx) == 75L, length(unique(a$NatalGroup[idx])) == 25L)
  .transferable_field_rows("damaraland_mole_rat", "Fukomys damarensis",
                           a$NatalGroup[idx], yr[idx], km[idx])
}

.transferable_loon <- function(cache_dir) {
  path <- .transferable_animal_fetch(
    cache_dir, "5551022", "permanent_loon_data_(1).accdb",
    "a505916af74d6849d3d2285a57fee6893d07df610282b016f1c4344dd6156df4")
  # Read only the author-defined table. Never open Access or run database macros.
  tab <- "GRAND ABJ LIST + natal dispersals"
  out <- tempfile(fileext = ".csv")
  ps <- tempfile(fileext = ".ps1")
  on.exit(unlink(c(ps, out)), add = TRUE)
  exe <- Sys.which("powershell.exe")
  if (nzchar(exe)) {
    lines <- c(
      'param([string]$db, [string]$dest)',
      '$ErrorActionPreference = "Stop"',
      '[System.Threading.Thread]::CurrentThread.CurrentCulture = [Globalization.CultureInfo]::InvariantCulture',
      '$cn = New-Object System.Data.Odbc.OdbcConnection("Driver={Microsoft Access Driver (*.mdb, *.accdb)};DBQ=$db;ReadOnly=1;")',
      'try {',
      '  $cn.Open()',
      '  $cmd = $cn.CreateCommand()',
      sprintf('  $cmd.CommandText = "SELECT * FROM [%s]"', tab),
      '  $t = New-Object System.Data.DataTable',
      '  [void]$t.Load($cmd.ExecuteReader())',
      '  $t | Select-Object "Band Combo","Natal Terr",\'First "Long Stay" Territory\',"1st LG STY distance","1st LG STY year" |',
      '    Export-Csv -LiteralPath $dest -NoTypeInformation -Encoding UTF8',
      '} finally { $cn.Dispose() }')
    writeLines(lines, ps)
    rc <- system2(exe, c("-NoProfile", "-NonInteractive", "-File",
                         shQuote(ps), shQuote(normalizePath(path)), shQuote(out)))
  } else if (nzchar(Sys.which("mdb-export"))) {
    rc <- system2("mdb-export", c(shQuote(path), shQuote(tab)), stdout = out)
  } else stop("The loon database needs PowerShell with the Access ODBC driver or mdb-export.")
  if (rc != 0L) stop("Could not read the loon database.")
  a <- utils::read.csv(out, check.names = FALSE, fileEncoding = "UTF-8-BOM",
                       stringsAsFactors = FALSE, na.strings = "")
  id <- a[["Band Combo"]]
  orig <- a[["Natal Terr"]]
  dest <- a[['First "Long Stay" Territory']]
  d <- a[["1st LG STY distance"]]
  y <- a[["1st LG STY year"]]
  certain <- function(x) !is.na(x) & nzchar(trimws(x)) & !grepl("?", x, fixed = TRUE)
  j <- is.finite(d) & certain(id) & certain(orig) & certain(dest)
  stopifnot(nrow(a) == 389L, sum(is.finite(d)) == 144L,
            !anyDuplicated(id[j]), sum(j) == 140L, sum(is.na(y[j])) == 9L)
  .transferable_field_rows("common_loon", "Gavia immer", orig[j], y[j], d[j])
}

.transferable_meerkat <- function(cache_dir, transition_only = FALSE) {
  path <- .transferable_animal_fetch(
    cache_dir, "5842298", "1b_Survival_data.RData",
    "b093eb00ca50d9e72955e562dea472a5c540a506c6c129c3e6fbbb9c06d0b15e")
  e <- new.env(parent = emptyenv())
  stopifnot(identical(load(path, envir = e), "surv.st"))
  a <- e$surv.st
  stopifnot(!anyNA(a$Date), !anyNA(a$indID), !anyDuplicated(a[c("indID", "Date")]),
            sum(a$stage == "Settlement") == 12601L)
  a <- a[order(a$Date), ]
  prev <- match(paste(a$indID, a$Date - 1), paste(a$indID, a$Date))
  j <- which(a$stage == "Settlement")
  j <- j[!duplicated(a$indID[j])]
  p <- prev[j]
  transition <- !is.na(p) & a$stage[p] == "Transience" &
    a$coalitionID[p] == a$coalitionID[j] & a$groupID[p] == a$groupID[j]
  a <- a[j, ]
  stopifnot(nrow(a) == 46L, length(unique(a$groupID)) == 12L,
            sum(a$netdispl == 0) == 7L, sum(transition) == 42L)
  if (transition_only) {
    a <- a[transition, ]
    stopifnot(length(unique(a$groupID)) == 11L, sum(a$netdispl == 0) == 3L)
  }
  .transferable_field_rows("meerkat_settlement", "Suricata suricatta", a$groupID,
                           as.integer(format(a$Date, "%Y")), a$netdispl / 1000)
}

# Strict subset, replacing (never supplementing) the default 46 meerkat records.
prepare_transferable_transition <- function(cache_dir = .transferable_animal_cache()) {
  .transferable_meerkat(cache_dir, transition_only = TRUE)
}

.transferable_eagle <- function(cache_dir) {
  path <- .transferable_animal_fetch(
    cache_dir, "28920065", "WTE_habitat_imprinting_Finland.xlsx",
    "3bfcb717c1b6c65e8febdc4355e84903b4fcb63995e3dc88a711f360e1f64245", "54145487")
  a <- readxl::read_xlsx(path, sheet = "Dataset1")
  stopifnot(nrow(a) == 305L, !anyNA(a$Individual), !anyDuplicated(a$Individual),
            length(unique(a[["TerritoryID, natal"]])) == 189L)
  # Expected.settlement.year is not the actual observation date.
  .transferable_field_rows("white_tailed_eagle", "Haliaeetus albicilla",
                           a[["TerritoryID, natal"]], rep(NA_integer_, nrow(a)),
                           a$Natal.dispersal.distance.m / 1000)
}

prepare_transferable_animal <- function(cache_dir = .transferable_animal_cache()) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Please install readxl.")
  rbind(.transferable_mole_rat(cache_dir), .transferable_loon(cache_dir),
        .transferable_meerkat(cache_dir), .transferable_eagle(cache_dir))
}
