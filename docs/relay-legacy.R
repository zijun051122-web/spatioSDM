# Rscript docs/relay-legacy.R
# Retrospective arithmetic only. Positive cost means higher MSE for the candidate.
s <- read.csv("docs/atlas-scores.csv", stringsAsFactors = FALSE)
a <- read.csv("docs/atlas-audit.csv", stringsAsFactors = FALSE)
k <- read.csv("docs/atlas-kernels.csv", stringsAsFactors = FALSE)
key <- function(z) paste(z$project, z$species, z$scenario, z$year, z$horizon, z$dt)
series <- function(z) paste(z$project, z$species)
eq <- function(x, y) stopifnot(length(x) == length(y), all(abs(x - y) < 1e-10))
stopifnot(nrow(s) == 768, nrow(a) == 48, nrow(k) == 60, !anyDuplicated(key(a)),
          all(a$possible == a$common), all(a$binary_diff == 0),
          all(table(a$scenario, a$project, a$horizon) == 4L),
          all(table(series(a), a$scenario, a$horizon) == 1L))
eq(s$mse, (s$mse0*s$n0 + s$mse1*s$n1)/s$n)
eq(s$detected, (s$n1 - s$losses + s$gains)/s$n)
aligned <- function(z, target, id) {
  stopifnot(!anyDuplicated(id(z)), setequal(id(z), id(target)))
  z[match(id(target), id(z)), , drop = FALSE]
}
fits <- lapply(split(s, s$model), aligned, target = a, id = key)
annual <- fits$common_annual
pick <- fits$common_selector
window <- fits$common_window
ours <- fits$ours
mega <- fits$mega
sel <- aligned(k[k$selected, ], a, series)
exp1 <- aligned(k[k$model == "exponential", ], a, series)
eq(exp1$rate_km, sel$rate_km)
eq(a$gain, mega$mse - ours$mse)
eq(a$delta0, (mega$mse0 - ours$mse0) * ours$n0 / ours$n)
eq(a$delta1, (mega$mse1 - ours$mse1) * ours$n1 / ours$n)
stopifnot(all(sel$last <= a$year - a$dt), all(sel$folds == exp1$folds))
eq(fits$persistence$mse, (ours$gains + ours$losses)/ours$n)
for (z in fits) {
  eq(z$available, a$common)
  eq(z$n, a$common)
  eq(z$n1, a$start1)
  eq(z$n0, a$start0)
  eq(z$gains, ours$gains)
  eq(z$losses, ours$losses)
}
first <- a$horizon == 1
# Old projects have equally spaced projection dates, so dt/horizon
# is the step length used in that projection, not cumulative elapsed time.
eq(a$dt[!first], 2 * a$dt[first][match(paste(series(a)[!first], a$scenario[!first]),
                                       paste(series(a)[first], a$scenario[first]))])
eq(annual$mse1[first], pick$mse1[first])
eq(window$mse1[first], pick$mse1[first])
eq(fits$aligned_selector$mse[first], pick$mse[first])
# Recover binary hits for the two unchanged strata from the reported
# integer confusion table and recalls. No continuous stratum MSE is inferred.
hits <- function(z) {
  gain <- round(z$gains * z$gain_recall)
  loss <- round(z$losses * z$loss_recall)
  eq(z$gains * z$gain_recall, gain)
  eq(z$losses * z$loss_recall, loss)
  x <- cbind(hit00 = z$tn - loss, hit01 = gain, hit10 = loss, hit11 = z$tp - gain)
  stopifnot(all(x >= 0), all(x <= cbind(z$n0-z$gains, z$gains, z$losses, z$n1-z$losses)))
  eq(1 - rowSums(x)/z$n, z$error)
  x
}
bias2 <- function(z) (z$mean_score - z$detected)^2
out <- data.frame(a[c("project","species","scenario","year","horizon","dt")],
  step = a$dt/a$horizon, n = ours$n, n0 = ours$n0, n1 = ours$n1,
  y00 = ours$n0 - ours$gains, y01 = ours$gains, y10 = ours$losses, y11 = ours$n1 - ours$losses,
  selected = sel$model, rate_km = sel$rate_km, n_proxy = sel$n_proxy,
  folds = sel$folds, exp_crps = exp1$crps, selected_crps = sel$crps,
  crps_gain = exp1$crps - sel$crps,
  official_threshold = sel$mega_threshold, aligned_threshold = sel$aligned_threshold,
  ours_threshold = sel$ours_threshold, habitat_mae = a$habitat_shift,
  mega_sources = ifelse(first, sel$positive, a$official_first_source),
  ours_sources = ifelse(first, sel$positive, a$ours_first_source),
  mega_source_at_test = ifelse(first, ours$n1, a$previous_official),
  ours_source_at_test = ifelse(first, ours$n1, a$previous_ours),
  mega = mega$mse, ours = ours$mse, ours_annual = fits$ours_annual$mse,
  common_annual = annual$mse, common_selector = pick$mse, common_window = window$mse,
  aligned_selector = fits$aligned_selector$mse, aligned_annual = fits$aligned_annual$mse,
  persistence = fits$persistence$mse, markov = fits$markov$mse,
  cost = ours$mse - mega$mse,
  contribution0 = -a$delta0, contribution1 = -a$delta1,
  engine_diff = annual$mse - mega$mse,
  annual_map_cost = fits$ours_annual$mse - annual$mse,
  own_shape_cost = ours$mse - fits$ours_annual$mse,
  common_shape_cost = pick$mse - annual$mse,
  common_threshold_cost = fits$aligned_selector$mse - pick$mse,
  annual_threshold_cost = fits$aligned_annual$mse - annual$mse,
  aligned_shape_cost = fits$aligned_selector$mse - fits$aligned_annual$mse,
  remaining_cost = ours$mse - fits$aligned_selector$mse,
  selector_vs_window = pick$mse - window$mse,
  window_gap0 = (pick$mse0 - window$mse0)*ours$n0/ours$n,
  window_gap1 = (pick$mse1 - window$mse1)*ours$n1/ours$n,
  window_bias_gap = bias2(pick) - bias2(window),
  selector_bias = pick$mean_score - pick$detected, window_bias = window$mean_score - window$detected,
  changed_annual_vs_selected = a$changed_kernel,
  baseline1_gap = ours$mse1 - mega$mse1)
for (name in c("mega", "ours", "common_annual", "common_selector", "common_window")) {
  h <- hits(fits[[name]])
  out[paste0(name, "_", colnames(h))] <- as.data.frame(h)
}
out$window_centered_gap <- out$selector_vs_window - out$window_bias_gap
# In step 1 all baseline-positive cells are zero distance from a source
# under both common kernels. Their continuous score is exactly the same.
out$first_mean_shift0 <- ifelse(first, (pick$mean_score-window$mean_score)*ours$n/ours$n0, NA)
out$grid_shortfall <- 1 - out$ours_sources / out$mega_sources
out$coverage_gap <- (out$mega_source_at_test - out$ours_source_at_test) / out$n
out$equal_weight <- 1/24
out$record_weight <- out$n / ave(out$n, out$scenario, FUN = sum)
with(out, {
  eq(cost, contribution0 + contribution1)
  eq(cost, engine_diff + annual_map_cost + own_shape_cost)
  eq(cost, engine_diff + common_shape_cost + common_threshold_cost + remaining_cost)
  eq(cost, engine_diff + annual_threshold_cost + aligned_shape_cost + remaining_cost)
  eq(selector_vs_window, window_gap0 + window_gap1)
  eq(selector_vs_window, window_bias_gap + window_centered_gap)
})
write.csv(out, "docs/relay-legacy.csv", row.names = FALSE)

# The two scenarios use the same responses and are always summarized separately.
metrics <- c("mega","ours","cost","contribution0","contribution1","engine_diff",
             "annual_map_cost","own_shape_cost","common_shape_cost","common_threshold_cost",
             "annual_threshold_cost","aligned_shape_cost","remaining_cost",
             "common_annual","common_selector","common_window",
             "selector_vs_window","window_gap0","window_gap1","window_bias_gap",
             "window_centered_gap","selector_bias","window_bias","markov","persistence")
summary_row <- function(d, weight = rep(1, nrow(d))) {
  avg <- vapply(d[metrics], weighted.mean, numeric(1), w = weight)
  c(avg, percent_cost = 100*unname(avg["cost"]/avg["mega"]))
}
association <- function(x, y) {
  # A descriptive ranking only. Species share project-specific field effort.
  stats::cor(x, y, method = "spearman")
}
for (d in split(out, out$scenario)) {
  cat("\n", d$scenario[1L], "\n")
  print(round(cbind(equal = summary_row(d), first = summary_row(d[d$horizon==1, ]),
                    second = summary_row(d[d$horizon==2, ]), pooled = summary_row(d,d$n)), 8))
  sp <- aggregate(d[c("cost","crps_gain","selector_vs_window")], d["species"], mean)
  print(c(CRPS_wins = sum(sp$crps_gain > 0), window_wins = sum(sp$selector_vs_window > 0),
          rho_CRPS_and_map_gain = association(sp$crps_gain, -sp$selector_vs_window),
          mean_exp = mean(d$exp_crps), mean_selected = mean(d$selected_crps)))
  print(aggregate(d[c("cost","selector_vs_window","contribution1")],
                  d[c("project","horizon")], mean))
  print(aggregate(d[c("common_annual","common_selector","common_window")], d["project"], mean))
  print(aggregate(d[c("n","record_weight")],d["project"],sum))
  q <- d[d$horizon == 2, ]
  print(aggregate(q[c("n", "mega_source_at_test","ours_source_at_test","y11",
                      "ours_hit11","mega_hit11")], q["project"], sum))
  print(c(first_mean_shift0 = mean(d$first_mean_shift0, na.rm = TRUE),
          second_share1 = mean(q$contribution1)/mean(q$cost),
          window_share0 = mean(d$window_gap0)/mean(d$selector_vs_window)))
  omitted <- sapply(unique(q$project), function(p)
    with(q[q$project != p, ], c(association(coverage_gap,cost),association(coverage_gap,baseline1_gap))))
  print(c(grid_rho = association(q$grid_shortfall, q$cost),
          coverage_rho = association(q$coverage_gap, q$cost),
          coverage_rho1 = association(q$coverage_gap, q$baseline1_gap),
          coverage_loo_min = min(omitted[1, ]), coverage_loo_max = max(omitted[1, ]),
          coverage1_loo_min = min(omitted[2, ]), coverage1_loo_max = max(omitted[2, ])))
  print(q[order(-q$cost), c("species","mega_sources","ours_sources","mega_source_at_test",
                             "ours_source_at_test","n","cost","contribution1")], row.names = FALSE)
  for (z in list(all = d, second = q)) {
    print(colSums(z[grep("^y[01][01]$|_hit",names(z))]))
  }
  print(sapply(unique(d$project), function(p) summary_row(d[d$project != p, ])["percent_cost"]))
}
