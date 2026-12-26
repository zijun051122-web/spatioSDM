# Run from the source root. Read the fixed benchmark, never regenerate it.
source("docs/adaptive-evaluation.R", encoding = "UTF-8")

# For held-out observation y, let a denote training mean speed and p the
# training positive fraction (p = 1 for ordinary models). For a mean-one
# positive reference law F, CRPS = y + a*p*c0(F) - 2*a*M_F(y*p/a).
# All-zero inner training folds give the point mass at 0 and loss y.
group_profile <- function(kind, x, group, hurdle) {
  if (length(unique(group)) == 1L) {
    return(if (hurdle) zero_profile(kind, x) else profile_law(kind, x))
  }
  id <- match(group, unique(group))
  sizes <- tabulate(id)
  remaining <- length(x) - sizes
  a <- vapply(seq_along(sizes), function(i) mean(x[id != i]), numeric(1))[id]
  p <- if (hurdle) {
    ((sum(x > 0) - tabulate(id[x > 0], nbins = length(sizes))) / remaining)[id]
  } else rep(1, length(x))
  z <- ifelse(a > 0, x * p / a, 0)
  objective <- function(log_shape) {
    f <- law(kind, exp(log_shape))
    mean(x + a * p * f$c0 - 2 * a * f$M(z))
  }
  # Same search bounds, coarse grid and local optimization as profile_law().
  lim <- log(if (kind == "gamma") c(.03, 200) else c(.025, 5))
  grid <- seq(lim[1], lim[2], length.out = 21)
  j <- which.min(vapply(grid, objective, numeric(1)))
  bracket <- grid[c(max(1, j - 1), min(j + 1, length(grid)))]
  pool <- c(grid[j], optimize(objective, bracket, tol = 1e-7)$minimum)
  f <- law(kind, exp(pool[which.min(vapply(pool, objective, numeric(1)))]))
  if (!hurdle) return(f)
  positive <- mean(x > 0)
  list(c0 = positive * f$c0, M = function(y) f$M(y * positive))
}

robust_split <- function(task) {
  z <- task$series
  original <- task$iteration == 0L
  kinds <- c("gamma", "lognormal")
  if (original) kinds <- c(kinds, "zero_gamma", "zero_lognormal")
  out <- lapply(sort(unique(task$fold)), function(i) {
    test <- task$fold == i
    train <- z$distance[!test]
    group <- z$group[!test]
    stopifnot(!any(group %in% z$group[test]), mean(train) > 0)
    r <- mean(train)
    x <- train / r
    y <- z$distance[test] / r
    score <- function(f) r * mean(y + f$c0 - 2 * f$M(y))
    if (original) {
      baseline <- task$baseline[task$baseline$fold == i, ]
      stopifnot(nrow(baseline) == 1L, baseline$test == sum(test),
                abs(baseline$mean_km - r) <= 1e-10 * r,
                baseline$groups == length(unique(group)))
      adaptive <- baseline$crps
    } else {
      spec <- fit_adaptive_kernel(train, group = group)
      adaptive <- score(adaptive_law(spec, x))
    }
    ref <- vapply(kinds, function(k) {
      f <- if (original) group_profile(sub("^zero_", "", k), x, group, startsWith(k, "zero_"))
           else profile_law(k, x)
      score(f)
    }, numeric(1))
    data.frame(dataset = z$dataset[1], series = z$series[1], iteration = task$iteration,
               fold = i, n = sum(test), training_groups = length(unique(group)),
               reference = kinds, adaptive = adaptive, comparator = unname(ref))
  })
  do.call(rbind, out)
}

robust_summary <- function(folds) {
  cells <- split(folds, combo(folds, c("dataset", "series", "iteration", "reference")))
  series <- do.call(rbind, lapply(cells, function(x) {
    data.frame(dataset = x$dataset[1], iteration = x$iteration[1],
               reference = x$reference[1], n = sum(x$n),
               gain = 1 - sum(x$n * x$adaptive) / sum(x$n * x$comparator))
  }))
  stopifnot(all(aggregate(n ~ iteration + reference, series, sum)$n == 3719L))
  by_source <- aggregate(gain ~ dataset + iteration + reference, series, mean)
  overall <- do.call(rbind, lapply(split(by_source, combo(by_source, c("iteration", "reference"))),
    function(x) {
      stopifnot(nrow(x) == 9L)
      data.frame(iteration = x$iteration[1], reference = x$reference[1],
                 gain = mean(x$gain), wins = sum(x$gain > 1e-12))
    }))
  print(overall[order(overall$reference, overall$iteration), ], row.names = FALSE, digits = 5)
  list(source = by_source, overall = overall)
}

run_robust <- function(workers = 3L) {
  d <- subset(new_events(), panel == "new")
  key <- paste(d$dataset, d$series, sep = "/")
  parts <- lapply(sort(unique(key), method = "radix"), function(k) d[key == k, ])
  baseline <- subset(read.csv("docs/adaptive-folds.csv"),
                     mode == "group" & panel == "new" & model == "adaptive")
  # Generate complete assignments in the main process before parallel work.
  task <- function(z, iteration) {
    labels <- sort(unique(z$group), method = "radix")
    if (iteration > 0L && length(labels) >= 5L) labels <- sample(labels)
    fold <- 1L + (match(z$group, labels) - 1L) %% min(5L, length(labels))
    list(series = z, iteration = iteration, fold = fold,
         baseline = baseline[baseline$dataset == z$dataset[1] &
                             baseline$series == z$series[1], ])
  }
  fixed <- do.call(rbind, lapply(lapply(parts, task, iteration = 0L), robust_split))
  robust_summary(fixed)
  set.seed(23949, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  tasks <- unlist(lapply(1:10, function(i) lapply(parts, task, iteration = i)), recursive = FALSE)
  if (workers > 1L) {
    pool <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(pool))
    parallel::clusterCall(pool, function(root) {
      setwd(root)
      source("docs/adaptive-robust.R", encoding = "UTF-8")
      TRUE
    }, getwd())
    results <- parallel::parLapplyLB(pool, tasks, robust_split, chunk.size = 1L)
  } else results <- lapply(tasks, robust_split)
  ans <- robust_summary(rbind(fixed, do.call(rbind, results)))
  inner <- subset(ans$source, iteration == 0L)
  ans$intervals <- do.call(rbind,lapply(split(inner,inner$reference),function(s) {
    ci <- study_interval(s$gain)
    wins <- sum(s$gain > 1e-12)
    data.frame(reference=s$reference[1],mean=mean(s$gain),wins=wins,lo=ci[1],hi=ci[2],
               sign_p=binom.test(wins,sum(abs(s$gain)>1e-12))$p.value)
  }))
  for (nm in names(ans)) {
    write.csv(ans[[nm]], paste0("docs/adaptive-robust-", nm, ".csv"), row.names = FALSE)
  }
  invisible(ans)
}
if (sys.nframe() == 0L) run_robust()
