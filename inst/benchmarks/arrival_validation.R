# Reanalysis of Hodgson et al. (2022), https://doi.org/10.5061/dryad.dr7sqvb1k
# From the package root: Rscript --vanilla inst/benchmarks/arrival_validation.R
# Optional CSV path, output directory and worker count. Writes summary tables only.
args <- commandArgs(trailingOnly = TRUE)
csv <- if (length(args)) args[1L] else "../analysis/moth_transition_screen/data/arrivalsforstats.csv"
outdir <- if (length(args) >= 2L) args[2L] else "."
workers <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
stopifnot(file.exists(csv), dir.exists(outdir), workers > 0L)
d <- read.csv(csv, stringsAsFactors = FALSE)
stopifnot(nrow(d) == 2029, length(unique(d$latin)) == 54, sum(d$didarr) == 192,
          length(unique(d$OSGridref)) == 66, !anyDuplicated(d[c("latin", "OSGridref")]))
# Recover the last observed year from the common monitoring schedule at each station.
last <- vapply(split(seq_len(nrow(d)), d$OSGridref), function(idx) {
  cutoff <- unique(d$timetoevent[idx][!d$didarr[idx]])
  stopifnot(length(cutoff) == 1L, all(d$timetoevent[idx] <= cutoff))
  cutoff
}, numeric(1))
C <- unname(last[d$OSGridref])
x <- data.frame(distance = d$min3dist / 1000, species = d$latin,
  height = d$elevnzonemean, relief = log(d$elevnzonevar), warmth = d$gdd5zonemean,
  wood = d$wood, wider = d$wider, forest = d$propwd1km, conifer = d$propconif1km,
  suburbs = d$propsbrb1km, conductivity = d$wood * log(d$condbl10),
  relief_wider = d$wider * log(d$elevnzonevar / 10000))
stopifnot(all(complete.cases(x)), all(is.finite(x$conductivity)))
site <- !duplicated(d$OSGridref)
pair <- as.matrix(dist(d[site, c("x", "y")])) / 1000
station <- match(d$OSGridref, d$OSGridref[site])
sp_id <- match(d$latin, sort(unique(d$latin)))
grid <- function(width) {
  a <- floor(d$x / (1000 * width))
  b <- floor(d$y / (1000 * width))
  list(fold = 1 + (a + 2 * b) %% 5, block = paste(a, b, sep = "/"))
}
# Same old horizon-specific likelihood-free calibration, common scale grid.
old_fit <- function(h, train, test, weights, y, distance) {
  scales <- exp(seq(log(1), log(4000), length.out = 241L))
  z <- outer(distance, scales, "/")
  result <- sapply(c("old_single", "old_annual"), function(m) {
    q <- if (m == "old_single") exp(-z) else stats::pgamma(h * z, h, lower.tail = FALSE)
    a <- drop(crossprod(weights[train] * y[train], q[train, , drop = FALSE]))
    b <- drop(crossprod(weights[train], q[train, , drop = FALSE]^2))
    amp <- ifelse(b > 0, pmin(1, a / b), 0)
    j <- which.min(amp^2 * b - 2 * amp * a)
    q[test, j] * amp[j]
  })
  as.data.frame(result)
}

fit_fold <- function(job) {
  h <- job$h
  mode <- job$mode
  gr <- grid(switch(mode, small = 50, large = 150, 100))
  if (mode == "species") gr <- list(fold = 1 + (sp_id - 1) %% 5, block = d$latin)
  keep <- switch(mode, complete = C >= h, omit = gr$block != "5/4", rep(TRUE, length(C)))
  train <- keep & gr$fold != job$fold
  test <- keep & gr$fold == job$fold
  if (mode == "buffer") {
    nearest <- apply(pair[, unique(station[test]), drop = FALSE], 1L, min)
    train <- train & nearest[station] >= 50
  }
  if (mode == "species") {
    stopifnot(!any(d$latin[test] %in% d$latin[train]))
  } else stopifnot(!any(station[test] %in% station[train]))
  stopifnot(any(test), any(train))
  y <- as.numeric(d$didarr & d$timetoevent <= h)
  known <- (y == 1 | d$timetoevent >= h)
  G <- vapply(seq_len(h), function(t) mean(C[train] >= t), numeric(1))
  stopifnot(min(G) > 0)
  w <- known / G[ifelse(y == 1, d$timetoevent, h)]
  xx <- x
  xx$event <- y
  xx$time <- pmin(d$timetoevent, h)
  pred <- old_fit(h, train, test, w, y, xx$distance)
  main <- c("height", "relief")
  rich <- setdiff(names(x), c("species", "distance"))
  candidates <- list(geo_exponential = "exponential", geo_mixed = "mixed", geo_power = "power")
  if (mode == "primary") {
    candidates <- c(candidates, list(geo_none = "none", geo_static = "static", geo_annual = "annual",
       dist_exponential = "exponential", dist_mixed = "mixed", dist_power = "power",
       spp_exponential = "exponential", spp_mixed = "mixed",
       rich_exponential = "exponential", rich_mixed = "mixed", rich_power = "power"))
  }
  forward <- list()
  fits <- list()
  for (label in names(candidates)) {
    layer <- sub("_.*", "", label)
    vars <- switch(layer, geo = main, rich = rich, character())
    fields <- c("time", "event", "distance", if (layer != "dist") "species", vars)
    fit <- fit_arrival(xx[train, fields], vars, model = candidates[[label]],
                       annual_mean = 10, shape = 3, penalty = 1, species_penalty = 1)
    if (mode == "primary" && layer == "geo") {
      cf <- function(nm) if (nm %in% names(fit$coefficients)) fit$coefficients[[nm]] else NA_real_
      fits[[label]] <- data.frame(horizon = h, fold = job$fold, model = label,
        n = fit$n, events = fit$events, objective = fit$objective,
        linear = cf("reach.linear"), local = cf("reach.local"), cumulative = cf("reach.cumulative"))
    }
    # Held-out outcomes are never provided to the prediction method.
    nd <- xx[test, setdiff(fields, c("time", "event")), drop = FALSE]
    forecast <- predict(fit, nd, horizon = if (h == 10) c(10, 20) else h)
    pred[[label]] <- forecast[, 1]
    if (h == 10) {
      forward[[label]] <- (forecast[, 2] - forecast[, 1]) / (1 - forecast[, 1])
    }
  }
  z <- data.frame(row = which(test), block = gr$block[test], fold = job$fold, h = h,
                  mode = mode, y = y[test], w = w[test], pred)
  if (mode == "primary" && h == 10) {
    # New sites, still at risk after year 10 and observed through year 20.
    # Reset old curves as a stationary, repeat-10-year baseline.
    next10 <- z
    next10$mode <- "forward"
    next10[names(forward)] <- as.data.frame(forward)
    next10$y <- as.numeric(d$didarr[test] & d$timetoevent[test] <= 20)
    next10$w <- 1
    eligible <- C[test] >= 20 & y[test] == 0
    z <- rbind(z, next10[eligible, ])
  }
  if (length(fits)) attr(z, "fits") <- do.call(rbind, fits)
  z
}

run <- function() {
  jobs <- expand.grid(fold = 1:5, h = c(10L, 20L),
     mode = c("primary", "small", "large", "complete", "omit", "buffer", "species"),
     stringsAsFactors = FALSE)
  jobs <- split(jobs, seq_len(nrow(jobs)))
  if (workers == 1L) {
    source("R/arrival.R", encoding = "UTF-8")
    return(lapply(jobs, fit_fold))
  }
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("grid", "old_fit", "fit_fold", "d", "x", "C", "pair",
                               "station", "sp_id"))
  parallel::clusterEvalQ(cl, { source("R/arrival.R", encoding = "UTF-8"); NULL })
  parallel::parLapplyLB(cl, jobs, fit_fold)
}
by_job <- run()
strata <- vapply(by_job, function(z) paste(z$mode[1], z$h[1], sep = "_"), character(1))
oof <- lapply(split(by_job, strata), function(z) do.call(rbind, z))
oof$forward <- subset(oof$primary_10, mode == "forward")
oof$primary_10 <- subset(oof$primary_10, mode != "forward")

# Paired cluster bootstrap of *fixed* out-of-fold losses. Intervals do not
# include re-fitting variability. The species holdout clusters by species.
set.seed(20261227)
score_table <- function(z) {
  stopifnot(!anyDuplicated(z$row), nrow(z) > 0, all(is.finite(z$w)))
  p <- as.matrix(z[, -(1:7)])
  stopifnot(all(is.finite(p)), all(p >= 0 & p <= 1))
  loss <- (p - z$y)^2
  brier <- colSums(loss * z$w) / sum(z$w)
  ref <- loss[, "geo_mixed"]
  delta <- ref - loss
  grouped <- rowsum(z$w * delta, z$block)
  gw <- rowsum(z$w, z$block)
  pick <- stats::rmultinom(4000L, nrow(grouped), rep(1, nrow(grouped)))
  bd <- crossprod(pick, grouped) / drop(crossprod(pick, gw))
  ci <- apply(bd, 2L, stats::quantile, probs = c(.025, .975), na.rm = TRUE)
  logscore <- colSums(-z$w * (z$y * log(pmax(p, 1e-15)) +
                     (1 - z$y) * log(pmax(1 - p, 1e-15)))) / sum(z$w)
  data.frame(setting = z$mode[1], horizon = z$h[1], model = names(brier),
             pairs = nrow(z), events = sum(z$y), observed = sum(z$w > 0),
             brier = brier, log_loss = logscore, delta = brier["geo_mixed"] - brier,
             lo = ci[1, ], hi = ci[2, ], fold_wins = colSums(rowsum(z$w * delta, z$fold) < 0),
             row.names = NULL)
}
scores <- do.call(rbind, lapply(oof, score_table))
for (h in c(10, 20)) {
  z <- subset(scores, setting == "primary" & horizon == h)
  prior <- if (h == 10) c(.036319, .036567) else c(.079030, .081657)
  stopifnot(all(abs(z$brier[match(c("old_single", "old_annual"), z$model)] - prior) < 5.1e-7))
}
write.csv(scores, file.path(outdir, "arrival-scores.csv"), row.names = FALSE)
fits <- do.call(rbind, lapply(by_job, attr, which = "fits"))
write.csv(fits, file.path(outdir, "arrival-fits.csv"), row.names = FALSE)
calibration <- function(z) {
  band <- cut(x$distance[z$row], c(0, 50, 100, 200, 400, Inf), right = FALSE)
  cols <- c("y", "old_single", "old_annual", "geo_exponential", "geo_mixed",
            "geo_power", "geo_static", "geo_annual")
  p <- as.matrix(z[cols])
  avg <- rowsum(z$w * p, band) / drop(rowsum(z$w, band))
  data.frame(horizon = z$h[1], km = rownames(avg), pairs = as.vector(table(band)),
             observed = drop(rowsum(1 * (z$w > 0), band)), events = drop(rowsum(z$y, band)),
             avg, row.names = NULL)
}
bands <- rbind(calibration(oof$primary_10), calibration(oof$primary_20))
write.csv(bands, file.path(outdir, "arrival-calibration.csv"), row.names = FALSE)
# Matched contrasts within each feature set. Do not re-select the primary model.
matched <- function(z) {
  group <- c("dist", "spp", "geo", "rich")
  mixed <- as.matrix(z[paste0(group, "_mixed")])
  base <- as.matrix(z[paste0(group, "_exponential")])
  w <- z$w / sum(z$w)
  dloss <- (mixed - z$y)^2 - (base - z$y)^2
  logloss <- function(p) -z$y * log(pmax(p, 1e-15)) - (1 - z$y) * log(pmax(1 - p, 1e-15))
  dif <- logloss(mixed) - logloss(base)
  groups <- rowsum(w, z$block)
  pick <- stats::rmultinom(4000L, nrow(groups), rep(1, nrow(groups)))
  limits <- function(delta) {
    bd <- crossprod(pick, rowsum(w * delta, z$block)) / drop(crossprod(pick, groups))
    apply(bd, 2, stats::quantile, probs = c(.025, .975), na.rm = TRUE)
  }
  ci <- limits(dloss)
  lci <- limits(dif)
  data.frame(setting = z$mode[1], horizon = z$h[1], features = group,
    brier_delta = colSums(w * dloss), lo = ci[1, ], hi = ci[2, ],
    log_delta = colSums(w * dif), log_lo = lci[1, ], log_hi = lci[2, ],
    fold_wins = colSums(rowsum(w * dloss, z$fold) < 0), row.names = NULL)
}
contrasts <- do.call(rbind, lapply(oof[c("primary_10", "primary_20", "forward")], matched))
write.csv(contrasts, file.path(outdir, "arrival-contrasts.csv"), row.names = FALSE)
print(subset(scores, setting == "primary" | model %in% c("geo_exponential","old_single")),
      row.names = FALSE, digits = 6)
