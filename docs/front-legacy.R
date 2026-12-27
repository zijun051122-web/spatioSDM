# Retrospective diagnostic of the frozen relay runs. Run from the repo root.
# Rscript --vanilla docs/front-legacy.R ../full_runs/spatio-relay
library(terra)
source("R/range_dynamics.R", encoding = "UTF-8")
source("docs/atlas-official.R", encoding = "UTF-8")

# Expected selection indicators under uniform sampling without replacement
# within the boundary tie. No labels are used to allocate the budget.
front_top <- function(p, k) {
  stopifnot(all(is.finite(p)), k >= 0, k <= length(p), k == floor(k))
  if (!k) return(numeric(length(p)))
  cut <- sort(p, decreasing = TRUE)[k]
  (p > cut) + (p == cut) * ((k - sum(p > cut)) / sum(p == cut))
}

front_plan <- function(scores, binary, start) {
  idx <- start == 0
  p <- scores[idx, , drop = FALSE]
  flags <- binary[idx, , drop = FALSE]
  k <- c(top10 = ceiling(nrow(p) / 10), top20 = ceiling(nrow(p) / 5),
         top50 = ceiling(nrow(p) / 2), k_relay = sum(flags[, "relay"]),
         k_mega = sum(flags[, "mega"]))
  plans <- lapply(k, function(n) {
    w <- vapply(seq_len(ncol(p)), function(j) front_top(p[, j], n),
                numeric(nrow(p)))
    dim(w) <- dim(p)
    colnames(w) <- colnames(p)
    stopifnot(all(abs(colSums(w) - n) < 1e-10))
    w
  })
  c(list(default = flags), plans)
}

# Recompute historical loss at the archived optimal weight within each
# origin, giving the steps of one origin a total weight of one.
front_cv <- function(sel) {
  f <- sel$folds
  stopifnot(!sel$fallback, all(f$year <= sel$baseline_year), all(f$origin < f$year))
  evaluate <- function(k) {
    d <- f[f$kernel == k, ]
    avg <- function(x) weighted.mean(x, 1 / d$steps)
    a <- avg(d$cross)
    b <- avg(d$square)
    w <- if (b > 0) min(1, max(0, -a / b)) else 0
    loss <- d$free + 2 * w * d$cross + w^2 * d$square
    ref <- sel$scores[sel$scores$kernel == k, ]
    stopifnot(abs(w - ref$weight) < 1e-10, abs(avg(loss) - ref$mse) < 1e-10)
    list(w = w, loss = tapply(loss, d$origin, mean))
  }
  win <- evaluate("window")
  best <- evaluate(sel$selected)
  gap <- win$loss - best$loss
  stopifnot(abs(best$w - sel$weight) < 1e-10, mean(gap) >= -1e-12)
  data.frame(shape = sel$selected, weight = best$w, window_weight = win$w,
             origins = length(gap), cv_wins = sum(gap > 1e-12),
             cv_losses = sum(gap < -1e-12), cv_gain = mean(gap))
}

front_scores <- function(root, id, species, years) {
  path <- file.path(root, id, species)
  obj <- readRDS(file.path(root, id, paste0(species, "-spatio.rds")))
  fit <- obj$selection
  cv <- front_cv(fit)
  state <- fit$state
  stopifnot(years[1] == fit$baseline_year, all(diff(years) == fit$steps))
  src <- as.numeric(seq_along(state$visits) %in% state$positive)
  own <- obj$runs$static
  raw <- values(unwrap(own$suitability))
  old <- values(unwrap(own$invadable))
  old_binary <- values(unwrap(own$binary))
  base <- rast(file.path(path, "native", species, paste0(years[1], "_ensembled.grd")))
  grid <- .range_grid(base)
  habitat <- values(base)
  read_map <- function(y, type, spread) {
    x <- at_read(path, if (spread) "matched" else "native", species,
                 "static", y, type, spread)
    stopifnot(compareGeom(x, base, crs = FALSE))
    values(x, mat = FALSE)
  }
  for (y in years[-1]) habitat <- cbind(habitat, read_map(y, "ensembled", FALSE))
  run <- function(h, shape, w) {
    ref <- mean(h[state$cell, 1])
    probs <- lapply(2:3, function(i) .range_propensity(state, h[, i], ref))
    paths <- .range_path(state, grid, probs, diff(years), shape, fit$levels,
                         src, update = "soft", persistence = TRUE)
    lapply(paths, function(x) w * x$local + (1 - w) * x$free)
  }
  same <- run(habitat, fit$selected, fit$weight)
  window <- run(raw, "window", cv$window_weight)
  resident <- free <- src
  site <- (state$hits + 2 * state$prevalence) / (state$visits + 2)
  outputs <- list()
  for (i in 1:2) {
    y <- years[i + 1]
    s <- habitat[, i + 1]
    mega <- read_map(y, "ensembled", TRUE)
    reach <- ifelse(s > 0, pmin(1, mega / s), 1)
    p <- .range_propensity(state, s, mean(habitat[state$cell, 1]))
    r <- state$rho^fit$steps[i]
    resident <- r * resident + (1 - r) * p * (resident + (1 - resident) * reach)
    free <- r * free + (1 - r) * p
    scores <- cbind(mega = mega, mega_history = free + fit$weight * (resident - free),
                    common_relay = same[[i]], common_free = free, relay = old[, i],
                    window_tuned = window[[i]], site_mean = site)
    binary <- 1 * (scores >= .5)
    binary[, "mega"] <- read_map(y, "binary", TRUE)
    binary[, "relay"] <- old_binary[, i + 1]
    outputs[[i]] <- list(p = scores, binary = binary, start = src, cv = cv)
  }
  outputs
}

front_eval <- function(x, h, id, sp, year, step) {
  p <- x$p[h$cell, , drop = FALSE]
  flag <- x$binary[h$cell, , drop = FALSE]
  start <- x$start[h$cell]
  stopifnot(nrow(h) > 0, all(is.finite(p)), all(flag %in% 0:1),
            all(start == h$start), !anyDuplicated(h$cell))
  plans <- front_plan(p, flag, start)
  # Only now use outcomes. No score, ranking or budget is tuned to them.
  y <- h$detected
  gain <- y[start == 0]
  e <- (p - y)^2
  out <- data.frame(project = id, species = sp, year = year, horizon = step,
                    model = colnames(p), n = nrow(h), n0 = length(gain),
                    gains = sum(gain), mse = colMeans(e),
                    mad_history = colMeans(abs(p - p[, "mega_history"])),
                    mad_window = colMeans(abs(p - p[, "window_tuned"])))
  for (a in 0:1) for (b in 0:1)
    out[[paste0("loss", a, b)]] <- colMeans(e * (start == a & y == b))
  stopifnot(max(abs(rowSums(out[paste0("loss", c("00", "01", "10", "11"))]) -
                      out$mse)) < 1e-12)
  for (rule in names(plans)) {
    w <- plans[[rule]]
    k <- colSums(w)
    tp <- colSums(w * gain)
    metrics <- data.frame(alerts = k, tp = tp, fp = k - tp,
                          precision = ifelse(k > 0, tp / k, NA_real_),
                          recall = if (sum(gain)) tp / sum(gain) else NA_real_,
                          fractional = colSums(w > 0 & w < 1))
    names(metrics) <- paste(rule, names(metrics), sep = "_")
    out <- cbind(out, metrics)
  }
  cbind(out, x$cv[rep(1, nrow(out)), , drop = FALSE])
}

front_mean <- function(d, v) {
  avg <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  mean(vapply(split(d, d$project), function(h)
    avg(vapply(split(h[[v]], h$species), avg, numeric(1))), numeric(1)), na.rm = TRUE)
}

front_run <- function(root) {
  stopifnot(identical(front_top(c(1, .5, .5, 0), 2), c(1, .5, .5, 0)),
            all(front_top(rep(1, 5), 2) == .4), all(front_top(c(1, 1), 0) == 0))
  ref <- subset(read.csv("docs/relay-scores.csv"), batch == "new" & scenario == "static")
  eq <- subset(read.csv("docs/relay-equal.csv"), batch == "new" & scenario == "static")
  rows <- list()
  for (id in unique(ref$project)) {
    message(id)
    a <- readRDS(file.path(root, paste0(id, ".rds")))
    for (sp in names(a$panel)) {
      runs <- front_scores(root, id, sp, a$years)
      test <- a$panel[[sp]]$test
      for (i in 1:2) {
        y <- a$years[i + 1]
        rows[[length(rows) + 1L]] <- front_eval(runs[[i]], test[test$year == y, ],
                                                id, sp, y, i)
      }
    }
  }
  d <- do.call(rbind, rows)
  keys <- c("project", "species", "year", "model")
  stopifnot(!anyDuplicated(d[keys]), length(unique(d$project)) == 14, nrow(d) == 68 * 7)
  old <- merge(d, ref, by = keys)
  same <- merge(d, eq, by = keys)
  stopifnot(nrow(old) == 68 * 5, nrow(same) == 68 * 4,
            max(abs(old$mse.x - old$mse.y)) < 1e-11,
            max(abs(same$mse.x - same$mse.y)) < 1e-11,
            all(old$n0.x == old$n0.y), all(old$gains.x == old$gains.y),
            max(abs(old$default_recall - old$gain_recall), na.rm = TRUE) < 1e-11,
            max(abs(same$default_recall[same$model != "mega"] -
                      same$gain05[same$model != "mega"]), na.rm = TRUE) < 1e-11)
  write.csv(d, "docs/front-legacy.csv", row.names = FALSE, na = "")
  by_model <- split(d, d$model)
  metrics <- c("mse", "loss00", "loss01", "loss10", "loss11", "mad_history", "mad_window")
  losses <- do.call(rbind, lapply(by_model, function(x)
    vapply(metrics, function(z) front_mean(x, z), numeric(1))))
  print(losses, digits = 10)
  print((losses["mega_history", ] - losses["common_relay", ])[1:5], digits = 10)
  main <- by_model$relay
  main$external_gain <- by_model$window_tuned$mse - main$mse
  series <- subset(main, horizon == 1)
  series$net <- (series$external_gain + main$external_gain[main$horizon == 2]) / 2
  other <- subset(series, shape != "window")
  print(c(origins = sum(series$origins), spatial_off = sum(series$weight == 0),
          other_kernel = nrow(other), cv_median_other = median(other$cv_gain),
          cv_losses_other = sum(other$cv_losses > 0), net_wins_other = sum(other$net > 0),
          cv_gain = front_mean(series, "cv_gain"), net_gain = front_mean(series, "net"),
          no_alerts = sum(main$default_alerts == 0),
          missed_groups = sum(main$default_alerts == 0 & main$gains > 0)))
  for (rule in c("default", "top10", "top20", "top50", "k_relay", "k_mega")) {
    cat("\n", rule, "\n")
    print(do.call(rbind, lapply(by_model, function(x) {
      m <- function(suffix) paste(rule, suffix, sep = "_")
      k <- sum(x[[m("alerts")]])
      tp <- sum(x[[m("tp")]])
      c(alerts = k, tp = tp, fp = k - tp, pooled_precision = tp / k,
        pooled_recall = tp / sum(x$gains), precision = front_mean(x, m("precision")),
        recall = front_mean(x, m("recall")))
    })))
  }
  invisible(d)
}
if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  front_run(if (length(args)) args[1] else "../full_runs/spatio-relay")
}
