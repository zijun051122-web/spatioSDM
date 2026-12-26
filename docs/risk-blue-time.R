# Run from the repository root. Only the observation date of training labels
# changes. Test birds, forecast origins, elapsed time and fitting rules stay fixed.
source("docs/risk-evaluation.R", encoding = "UTF-8")
source("docs/risk-animal/prepare.R", encoding = "UTF-8")

risk_blue_data <- function() {
  path <- .risk_animal_fetch(.risk_animal_cache(), "22687881", "data_dispersal.csv",
    "c7c90b0ffd6e29632632e9fe8a213672669eead5e5038ab3ae0d01aea4527f41",
    archive_prefix = "EvolutionaryPotential_NatalDispersal_BlueTit.zip")
  x <- read.csv(path, stringsAsFactors = FALSE)
  x$distance <- x$distance / 1000
  stopifnot(nrow(x) == 2718L, !anyDuplicated(x$animal), !anyNA(x$animal),
            all(x$first.recapture.year > x$birth.year),
            all(x$first.recapture.age == x$first.recapture.year - x$birth.year),
            all(is.finite(x$distance) & x$distance >= 0), sum(x$distance == 0) == 41L)
  x[order(x$birth.year, x$station, method = "radix"), ]
}

risk_blue_station <- function(z, mode, ref) {
  years <- sort(unique(z$birth.year))
  late <- years[-seq_len(floor(2 * length(years) / 3))]
  origins <- if (mode == "later") late[1] else late
  station <- unique(z$station)
  parts <- lapply(origins, function(origin) {
    prior <- z$birth.year < origin
    test <- if (mode == "later") z$birth.year %in% late else z$birth.year == origin
    y <- z$distance[test]
    stopifnot(any(prior), any(test), !any(prior & test), min(z$birth.year[test]) == origin)
    both <- lapply(c("cohort", "available"), function(rule) {
      ok <- prior
      if (rule == "available") ok <- prior & z$first.recapture.year < origin
      train <- z[ok, ]
      stopifnot(nrow(train) > 0, max(train$birth.year) < origin,
                rule != "available" || max(train$first.recapture.year) < origin)
      f <- fit_transport_kernel(train$distance, elapsed_years = 1, year = train$birth.year)
      s <- transport_crps(f, y, elapsed_years = 1)
      stopifnot(nrow(s) == sum(test), max(abs(s$gamma - s$transport - s$gain)) < 1e-9)
      if (rule == "cohort") {
        r <- ref[ref$series == station & ref$mode == mode & ref$first_test == origin, ]
        stopifnot(nrow(r) == 2L, all(r$test == length(y)), all(r$train == nrow(train)),
                  abs(r$crps[r$model == "gamma"] - mean(s$gamma)) < 1e-8,
                  abs(r$crps[r$model == "transport"] - mean(s$transport)) < 1e-8)
      }
      data.frame(station = station, mode = mode, rule = rule, origin = origin,
                 train = nrow(train), removed = sum(prior & !ok), test = length(y),
                 latest_offset = max(train$first.recapture.year) - origin,
                 gamma_km = mean(s$gamma), transport_km = mean(s$transport))
    })
    do.call(rbind, both)
  })
  pairs <- do.call(rbind, parts)
  do.call(rbind, lapply(split(pairs, pairs$rule), function(d) {
    stopifnot(sum(d$test) == sum(z$birth.year %in% late))
    gamma <- weighted.mean(d$gamma_km, d$test)
    transport <- weighted.mean(d$transport_km, d$test)
    data.frame(station = station, mode = mode, rule = d$rule[1L],
               first_test = min(late), last_test = max(late), fits = nrow(d),
               train_min = min(d$train), train_max = max(d$train),
               removed_min = min(d$removed), removed_max = max(d$removed),
               max_known_offset = max(d$latest_offset), test = sum(d$test),
               gamma_km = gamma, transport_km = transport, gain = 1 - transport / gamma)
  }))
}

run_risk_blue_time <- function() {
  z <- risk_blue_data()
  r <- read.csv("docs/risk-new-folds.csv", stringsAsFactors = FALSE)
  r <- r[r$dataset == "blue_tit" & r$model %in% c("gamma", "transport"), ]
  stations <- split(z, z$station)
  detail <- do.call(rbind, lapply(c("later", "rolling"), function(mode) {
    do.call(rbind, lapply(stations, risk_blue_station, mode = mode, ref = r))
  }))
  stopifnot(nrow(detail) == 16L,
            all(detail$max_known_offset[detail$rule == "available"] < 0))
  overall <- do.call(rbind, lapply(split(detail, list(detail$mode, detail$rule)), function(d) {
    a <- d[1, ]
    a$station <- "station_equal"
    a[4:11] <- NA_integer_
    a$test <- sum(d$test)
    a$gamma_km <- mean(d$gamma_km)
    a$transport_km <- mean(d$transport_km)
    a$gain <- mean(d$gain)
    a
  }))
  scores <- rbind(detail, overall)
  rownames(scores) <- NULL
  write.csv(scores, "docs/risk-blue-time.csv", row.names = FALSE)
  print(scores, row.names = FALSE, digits = 7)
  invisible(scores)
}

if (sys.nframe() == 0L) run_risk_blue_time()
