# Run at the source root. The first optional argument points to arrivalsforstats.csv.
# Independent, post-hoc lower bounds for the legacy distance-only Brier families.
# This never changes a trained forecast, the comparison protocol or the weights.
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "../analysis/moth_transition_screen/data/arrivalsforstats.csv"
source("R/arrival.R", encoding = "UTF-8")
dat <- read.csv(path)
scores <- read.csv("docs/arrival-scores.csv")
fits <- read.csv("docs/arrival-fits.csv")
stopifnot(nrow(dat) == 2029, sum(dat$didarr) == 192)
dd <- dat$min3dist / 1000
ff <- (floor(dat$x / 1e5) + 2 * floor(dat$y / 1e5)) %% 5 + 1
# Station endpoint from the latest time including censored rows.
last <- ave(dat$timetoevent, dat$OSGridref, FUN = max)
stopifnot(all(last[!dat$didarr] == dat$timetoevent[!dat$didarr]), min(dd) > 0)

# For a fixed inverse scale z the quadratic has an exact constrained optimum.
# On [l,u], hits get S(l) and non-hits S(u). All amplitudes lie in [0,1].
bounds <- function(d, y, w, n, tol = 5e-8) {
  w <- w / sum(w)
  hit <- y == 1
  moment <- function(rho) {
    s <- if (n == 1) exp(-rho * d) else ppois(n - 1, n * rho * d)
    c(sum(w[hit] * s[hit]), sum(w[hit] * s[hit]^2), sum(w[!hit] * s[!hit]^2))
  }
  base <- sum(w[hit])
  optimum <- function(A, B) {
    a <- ifelse(B > 0, pmin(1, A / B), 0)
    base - 2 * a * A + a^2 * B
  }
  # Include the infinite last interval using a zero lower survival for non-hits.
  grid <- c(0, 2^(-14:0), Inf)
  v <- vapply(grid, moment, numeric(3))
  for (step in seq_len(60L)) {
    loss <- optimum(v[1, ], v[2, ] + v[3, ])
    i <- which.min(loss)
    left <- seq_len(length(grid) - 1)
    low <- optimum(v[1, left], v[2, left] + v[3, left + 1])
    refine <- which(low < loss[i] - tol)
    if (!length(refine)) {
      # Conservative engineering margin. This is not interval arithmetic.
      ans <- c(lower = min(low) - 1e-9, upper = loss[i] + 1e-9, rho = grid[i],
               amp = min(1, v[1, i] / (v[2, i] + v[3, i])))
      stopifnot(all(is.finite(ans)), ans[2] - ans[1] <= tol + 2.1e-9, min(low) <= loss[i]+1e-12)
      return(ans)
    }
    mid <- grid[refine] / 2 + grid[refine + 1] / 2
    mid[is.infinite(mid)] <- 2 * grid[refine[is.infinite(mid)]]
    grid <- c(grid, mid)
    ix <- order(grid)
    v <- cbind(v, vapply(mid, moment, numeric(3)))[, ix]
    grid <- grid[ix]
  }
  stop("Failed to bracket the optimum")
}

summarize <- function(h) {
  y <- as.integer(dat$didarr & dat$timetoevent <= h)
  w <- numeric(nrow(dat))
  for (j in 1:5) {
    test <- ff == j
    w[test] <- vapply(which(test), function(i) {
      t <- if (y[i] == 1) dat$timetoevent[i] else h
      as.numeric(last[i] >= t) / mean(last[!test] >= t)
    }, numeric(1))
  }
  p <- subset(scores, setting == "primary" & horizon == h)
  stopifnot(sum(w > 0) == unique(p$observed), sum(y) == unique(p$events))
  score <- setNames(p$brier, p$model)
  models <- c(old_single = 1, old_annual = h)
  do.call(rbind, lapply(names(models), function(label) {
    n <- models[[label]]
    joint <- bounds(dd, y, w, n)
    per_fold <- vapply(1:5, function(j) {
      take <- ff == j
      bounds(dd[take], y[take], w[take], n)[1:2] * sum(w[take]) / sum(w)
    }, numeric(2))
    separate <- rowSums(per_fold)
    stopifnot(separate[1] <= joint[2], separate[1] <= score[label])
    data.frame(horizon = h, model = label,
      global_lo = joint[1], global_hi = joint[2],
      fold_lo = separate[1], fold_hi = separate[2], global_scale = 1 / joint[3],
      global_amp = joint[4], geo_mixed = score["geo_mixed"], dist_mixed = score["dist_mixed"],
      row.names = NULL)
  }))
}
result <- rbind(summarize(10), summarize(20))
print(result, digits = 10, row.names = FALSE)
stopifnot(all(result$geo_mixed < result$global_lo))
# Confirm constrained optimization and the strict sensitivity inequality.
for (h in c(10,20)) {
  f <- subset(fits, horizon == h)
  obj <- function(m) f$objective[f$model == m]
  stopifnot(all(obj("geo_mixed") <= obj("geo_static")+1e-6),
            all(obj("geo_static") <= obj("geo_exponential")+1e-6))
}
for (n in c(1, 10, 20, 100)) for (k in c(1.5, 3, 10)) {
  r <- 10
  d <- n * (k-1) * r / k
  Q <- function(z) mixed_reach(d, n, r * exp(z), k)
  estimate <- (Q(1e-5) - Q(-1e-5)) / 2e-5
  peak <- exp(n*log(n/(n+k)) + k*log(k/(n+k)) - lbeta(n,k))
  M <- function(j) exp(j*log(j)-j-lgamma(j))
  stopifnot(abs(estimate-peak) < 1e-7, peak < min(M(n), M(k)))
}
# Explicit conditional-risk witness, constructed, never counted as field data.
q <- vapply(c(25, 100, 175), function(d) {
  H <- .6 * mixed_reach(d,1,10,3)^(1/3) *
    mean(mixed_reach(rep(d,20), 1:20, 10,3)^.25)
  -expm1(-H)
}, numeric(1))
for (g in list(identity, function(x) -log1p(-x))) {
  a <- g(q + c(-1, 1, -1) * .005)
  stopifnot(a[1]*a[3] > a[2]^2)
}
cat("Three-distance witness:", q, "\n")
cat("All bounds and risk checks passed.\n")
