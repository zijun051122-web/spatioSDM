# Historical first detections in Hodgson et al. (2022), doi:10.1111/gcb.16220.
# Supply arrivalsforstats.csv from https://doi.org/10.5061/dryad.dr7sqvb1k
# Run from the source tree, or with the package installed, as described in
# docs/moth-hindcast.md. No records are downloaded or written by this script.
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1L] else
  "../analysis/moth_transition_screen/data/arrivalsforstats.csv"
if (!file.exists(path)) stop("Pass the path to Dryad's arrivalsforstats.csv.")
# The source kernel has no raster dependencies. Use its implementation
# directly for a lightweight checkout run, or load the installed namespace.
api <- if (file.exists("DESCRIPTION") && file.exists("R/kernel_spec.R")) {
  ns <- new.env(parent = baseenv())
  sys.source("R/kernel_spec.R", envir = ns)
  ns
} else asNamespace("spatioSDM")

d <- read.csv(path, stringsAsFactors = FALSE)
cols <- c("latin", "OSGridref", "x", "y", "timetoevent", "didarr", "min3dist")
stopifnot(all(complete.cases(d[cols])), nrow(d) == 2029L,
          length(unique(d$latin)) == 54L, length(unique(d$OSGridref)) == 66L,
          !anyDuplicated(d[c("latin", "OSGridref")]), sum(d$didarr) == 192L,
          all(d$timetoevent >= 1), all(d$min3dist > 0))

# All censored species at each trap give the same last monitored year C.
# Check this property before using the observed schedule to estimate G.
by_trap <- split(seq_len(nrow(d)), d$OSGridref)
last <- vapply(by_trap, function(i) {
  cutoff <- unique(d$timetoevent[i][!d$didarr[i]])
  stopifnot(length(cutoff) == 1L, all(d$timetoevent[i] <= cutoff),
            length(unique(d$x[i])) == 1L, length(unique(d$y[i])) == 1L)
  cutoff
}, numeric(1))
followup <- unname(last[d$OSGridref])
km <- d$min3dist / 1000  # harmonic mean over three baseline records

# Each candidate L is a common *window* scale in km, not a fitted biological
# movement speed. Prepare fixed transforms without using any event labels.
window_scales <- exp(seq(log(1), log(4000), length.out = 241L))
make_profiles <- function(h) {
  profile <- function(shape) {
    vapply(window_scales, function(L) {
      if (is.null(shape)) return(exp(-km / L))
      spec <- if (shape == 1) {
        api$dispersal_kernel_spec("exponential", annual_mean = L / h)
      } else {
        api$dispersal_kernel_spec("gamma", annual_mean = L / h, shape = shape)
      }
      api$kernel_survival(km, spec, elapsed_years = h)
    }, numeric(nrow(d)))
  }
  curves <- list(scaled_exp = profile(NULL), annual_exp = profile(1),
                 gamma_0.2 = profile(0.2), gamma_2 = profile(2))
  # Independent Erlang survival identity for the exponential-increment case.
  j <- 121L
  x <- km * h / window_scales[j]
  ref <- exp(-x) * Reduce(`+`, lapply(0:(h - 1L), function(i) x^i / factorial(i)))
  stopifnot(max(abs(ref - curves$annual_exp[, j])) < 1e-12)
  curves
}

# In each fold fit the window scale by weighted Brier loss. As a separate
# comparison, fit p = a*q with a in [0,1] by constrained least squares.
fit_curves <- function(q, w_train, y, test) {
  xy <- drop(crossprod(w_train * y, q))
  xx <- drop(crossprod(w_train, q^2))
  raw <- which.min(xx - 2 * xy)
  a <- numeric(length(xx))
  positive <- xx > 0
  a[positive] <- pmin(1, xy[positive] / xx[positive])
  adj <- which.min(a^2 * xx - 2 * a * xy)
  cbind(raw = q[test, raw], adjusted = a[adj] * q[test, adj])
}

evaluate_blocks <- function(h, profiles, width_km) {
  bx <- floor(d$x / (1000 * width_km))
  by <- floor(d$y / (1000 * width_km))
  fold <- 1L + (bx + 2L * by) %% 5L
  y <- as.numeric(d$didarr & d$timetoevent <= h)
  known <- y == 1 | d$timetoevent >= h
  required <- ifelse(y == 1, d$timetoevent, h)
  models <- c("pooled", "species", names(profiles), paste0(names(profiles), "_adj"))
  pred <- matrix(NA_real_, nrow(d), length(models), dimnames = list(NULL, models))
  weights <- rep(NA_real_, nrow(d))
  for (k in 1:5) {
    test <- fold == k
    train <- !test
    stopifnot(any(test), !any(d$OSGridref[test] %in% d$OSGridref[train]),
              all(d$latin[test] %in% d$latin[train]))
    # The unit is a species-trap pair. Estimate the probability of being
    # observed through the required year using training pairs only.
    G <- vapply(seq_len(h), function(t) mean(followup[train] >= t), numeric(1))
    stopifnot(min(G) > 0)
    w <- as.numeric(known) / G[required]
    weights[test] <- w[test]
    wt <- w * train
    mu <- weighted.mean(y, wt)
    pred[test, "pooled"] <- mu
    counts <- rowsum(cbind(events = wt * y, weight = wt), d$latin)
    prior <- (counts[, "events"] + 10 * mu) / (counts[, "weight"] + 10)
    pred[test, "species"] <- prior[d$latin[test]]
    for (name in names(profiles)) {
      pred[test, c(name, paste0(name, "_adj"))] <-
        fit_curves(profiles[[name]], wt, y, test)
    }
  }
  stopifnot(all(is.finite(pred)), all(pred >= 0 & pred <= 1),
            all(is.finite(weights)), all((weights > 0) == known))
  loss <- (pred - y)^2
  score <- colSums(weights * loss) / sum(weights)
  fold_scores <- rowsum(weights * loss, fold) / as.vector(rowsum(weights, fold))
  wins <- colSums(fold_scores < fold_scores[, "pooled"])
  cat(sprintf(paste0("\nhorizon=%d, block_km=%d, blocks=%d, events=%d, ",
                     "known_negative=%d, unknown=%d, max_weight=%.3f\n"),
              h, width_km, length(unique(paste(bx, by))), sum(y),
              sum(known & !y), sum(!known), max(weights)))
  print(data.frame(Brier = round(score, 6), delta_pooled = round(score - score[1], 6),
                   folds_better_than_pooled = wins))
  invisible(list(score = score, by_fold = fold_scores))
}

for (h in c(10L, 20L)) {
  profiles <- make_profiles(h)
  for (width in c(100, 50, 150)) evaluate_blocks(h, profiles, width)
}
