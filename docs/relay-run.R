# From the package root:
# Rscript --vanilla docs/relay-run.R <fresh relay directory> <atlas-run cache> [workers]
# Assessment writes docs/relay-{scores,audit,kernels,folds}.csv. Run summaries separately.
relay_run <- function(args = commandArgs(trailingOnly = TRUE)) {
  if (!length(args) %in% 2:3 || any(!nzchar(args)))
    stop("Supply a fresh relay directory, a completed atlas-run cache and optionally workers.")
  workers <- if (length(args) == 3L) suppressWarnings(as.numeric(args[3])) else 1L
  if (!is.finite(workers) || workers < 1 || workers != floor(workers) ||
      workers > .Machine$integer.max) stop("workers must be a positive integer.")
  workers <- as.integer(workers)
  if (!dir.exists(args[2])) stop("Missing atlas-run cache: ", args[2])
  atlas <- normalizePath(args[2], winslash = "/", mustWork = TRUE)
  if (file.exists(args[1]) && (!dir.exists(args[1]) ||
      length(list.files(args[1], all.files = TRUE, no.. = TRUE))))
    stop("The relay directory must be new or empty: ", args[1])
  Sys.setenv(ATLAS_CACHE = atlas)
  # Also loads the atlas helpers, relay-model, relay-input and the BioTIME plan.
  source("docs/relay-evaluation.R", encoding = "UTF-8")
  source("docs/relay-europe.R", encoding = "UTF-8")
  source("docs/relay-bbs.R", encoding = "UTF-8")
  source("docs/relay-field.R", encoding = "UTF-8")
  pkgload::load_all(".", quiet = TRUE)
  for (id in ry_old) {
    path <- file.path(atlas, paste0(id, ".rds"))
    if (!file.exists(path)) stop("Missing atlas input: ", path)
    a <- readRDS(path)
    taxa <- names(a$panel)
    if (!identical(a$project, id) || !length(taxa) ||
        !all(file.exists(file.path(atlas, id, taxa, "seconds.rds"))))
      stop("Incomplete official atlas run for ", id)
  }
  missing <- ry_new[!file.exists(file.path("docs", "relay-climate", paste0(ry_new, ".csv")))]
  if (length(missing)) stop("Missing frozen climate inputs for ", paste(missing, collapse = ", "))
  if (!dir.exists(args[1]) && !dir.create(args[1], recursive = TRUE))
    stop("Cannot create relay directory: ", args[1])
  root <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
  if (root == atlas || file.access(root, 2L) != 0L) stop("Invalid relay directory: ", root)

  # Keep the entire survey history for each project, including pre-baseline visits.
  europe <- relay_europe(root)
  ry_prepare(root, europe[europe$project == "CzechJPSP", ], c(2010, 2015, 2020), 5)
  ry_prepare(root, europe[europe$project == "UKBBS", ], c(2014, 2019, 2024), 5)
  ry_prepare(root, europe[europe$project == "FinnWBC", ], c(2014, 2017, 2020), 10)
  rm(europe)
  ry_prepare(root, relay_bbs(root), c(2011, 2015, 2019), 10)
  ry_prepare(root, relay_field(root), c(2023, 2024, 2025), 2)
  bio <- relay_biotime(root)
  for (i in seq_len(nrow(ry_bt_plan))) {
    z <- ry_bt_plan[i, ]
    ry_prepare(root, bio[bio$project == z$project, ], z$base + (0:2) * z$dt, z$km)
  }
  rm(bio)
  stopifnot(all(file.exists(file.path(root, paste0(ry_new, ".rds")))))

  at_java()
  at_dispatch(root, workers, ry_new)
  ry_old_inputs(root)
  for (id in c(ry_old, ry_new)) ry_model(id, root)
  ry_assess(root, workers)
  writeLines(capture.output(sessionInfo()), file.path(root, "versions.txt"))
  invisible(root)
}
if (sys.nframe() == 0L) relay_run()
