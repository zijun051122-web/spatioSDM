# Run at repository root after docs/transfer-evaluation.R.
# Restore the year the outcome could be observed, without changing cohort labels.
source("docs/transfer-evaluation.R", encoding = "UTF-8")

availability_data <- function() {
  cache <- function(name) file.path(dirname(tempdir()), paste0("spatioSDM-", name))
  # Reuse the original loaders, including their checksum and unit checks.
  old <- prepare_external_animal(cache_dir = cache("animal"))
  old$group <- as.character(old$group)
  old$panel <- "first"
  birds <- prepare_new_animal(cache_dir = cache("new-animal"))
  fish <- prepare_new_fish(cache = cache("new-fish"))
  new <- rbind(birds, fish)
  new$panel <- "second"
  d <- rbind(old, new)
  link <- function(dataset, cohort, known, km, sort_by_year = TRUE) {
    z <- d[d$dataset == dataset, ]
    i <- if (sort_by_year) order(cohort, seq_along(cohort), method = "radix") else seq_along(cohort)
    stopifnot(nrow(z) == length(cohort), length(known) == nrow(z), length(km) == nrow(z),
              all(z$group == as.character(cohort[i])), max(abs(z$distance - km[i])) < 1e-11,
              !anyNA(known), all(known == as.integer(known)), all(known >= cohort))
    z$year <- as.integer(cohort[i])
    z$known <- as.integer(known[i])
    z
  }
  w <- read.csv(file.path(cache("animal"), "natal_dispersal.csv"), sep = ";")
  o <- read.csv(file.path(cache("animal"), "local_recruit_data.csv"), sep = ";")
  j <- readxl::read_excel(file.path(cache("animal"), "FLScrubJay_dispersal.xlsx"),
                          sheet = "Data", col_types = "text")
  j <- j[j$Disperse == "1" & !is.na(j$DispDist), ]
  e <- new.env(parent = emptyenv())
  load(file.path(cache("new-animal"), "rawD.Rdata"), envir = e)
  t <- e$rawD[e$rawD$real == 1, ]
  f <- read.csv(file.path(cache("new-fish"), "parentage_results_allyears.csv"))
  f <- f[!duplicated(f$offs_fish_indiv), ]
  stopifnot(!anyDuplicated(w$idadult), !anyDuplicated(o$Offspring_ID), !anyDuplicated(j$JayID),
            !anyDuplicated(t$RN), all(t$bjaar == t$winter + 1),
            all(as.integer(substr(f$offs_date, 1, 4)) == f$offs_year),
            all(as.integer(substr(f$par_date, 1, 4)) == f$par_year))
  list(link("tree_swallow", w$year.hy, w$year.ahy, w$distance / 1000),
       link("tawny_owl", o$Year_of_birth, o$year_first_breed, o$natal_dispersal),
       link("florida_scrub_jay", as.integer(j$YearBorn), as.integer(j$CensusDispYr),
            as.numeric(j$DispDist) / 1000),
       link("great_tit", t$winter, t$bjaar, t$T_mindist / 1000),
       link("clarkii", f$year, pmax(f$offs_year, f$par_year), f$dist_par_km, FALSE))
}

availability_check <- function(z, archive) {
  models <- c("transfer", "gamma", "adaptive")
  ref <- archive[archive$dataset == z$dataset[1] & archive$mode == "later" &
                   archive$model %in% models, ]
  yy <- sort(unique(z$year))
  cutoff <- yy[floor(2 * length(yy) / 3)]
  test <- z$year > cutoff
  stopifnot(nrow(ref) == 3L, setequal(ref$model, models), all(ref$cutoff == cutoff),
            all(ref$test == sum(test)), all(ref$train == sum(!test)))
  scores <- function(known_only) {
    train <- !test & (!known_only | z$known <= cutoff)
    # Selection stops here. Only original predictors and groups reach transfer_fold.
    fold <- transfer_fold(z[names(z) != "known"], train, test, "later", 1L)
    out <- fold[match(models, fold$model), ]
    stopifnot(all(out$test == sum(test)), all(out$train == sum(train)),
              all(out$first_test == min(z$year[test])))
    if (!known_only) {
      base <- ref$crps[match(models, ref$model)]
      stopifnot(max(abs(out$crps / base - 1)) < 1e-8)
    }
    cr <- out$crps
    data.frame(dataset = z$dataset[1], type = if (z$dataset[1] == "clarkii") "fish" else "bird",
               rule = if (known_only) "available" else "original", cutoff = cutoff,
               last_train_cohort = max(z$year[train]), last_known_year = max(z$known[train]),
               first_test = min(z$year[test]), train = sum(train), removed = sum(!test & !train),
               test = sum(test), mean_km = out$mean_km[1], shape = out$k[1], share = out$share[1],
               transfer = cr[1], gamma = cr[2], adaptive = cr[3],
               gain_gamma = 1 - cr[1] / cr[2], gain_adaptive = 1 - cr[1] / cr[3])
  }
  rbind(scores(FALSE), scores(TRUE))
}

run_availability <- function() {
  archive <- read.csv("docs/transfer-folds.csv", stringsAsFactors = FALSE)
  x <- do.call(rbind, lapply(availability_data(), availability_check, archive = archive))
  a <- subset(x, rule == "available")
  stopifnot(nrow(a) == 5L, all(a$last_known_year <= a$cutoff),
            all(a$removed == c(15L, 8L, 43L, 72L, 8L)),
            all(a$test == c(66L, 59L, 249L, 324L, 18L)))
  print(x, row.names = FALSE, digits = 7)
  print(aggregate(cbind(gain_gamma, gain_adaptive) ~ type + rule, x, mean))
  write.csv(x, "docs/transfer-availability.csv", row.names = FALSE)
  invisible(x)
}
if (sys.nframe() == 0L) run_availability()
