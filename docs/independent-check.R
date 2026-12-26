# Temporal extrapolation of *recorded radial distances*, not a detection model.
# Preuss et al. (2014), https://doi.org/10.1002/ece3.1106
# https://doi.org/10.5061/dryad.ns624 — Roeselii_invasion_data.xlsx
# From the spatioSDM source directory, optionally pass the xlsx path.
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1L] else
  "../analysis/metrioptera/data/Roeselii_invasion_data.xlsx"
stopifnot(file.exists(path), requireNamespace("readxl", quietly = TRUE))
ns <- new.env()
sys.source("R/arrival.R", envir = ns)
dat <- as.data.frame(readxl::read_excel(path, sheet = "Data for all years"))
stopifnot(identical(names(dat), c("Year of observation", "Square ID",
                                "Distance (m) from initial observation point in 1981")))
names(dat) <- c("year", "id", "m")
stopifnot(nrow(dat) == 364L, !anyNA(dat), !anyDuplicated(dat$id), all(dat$m >= 0))
training <- dat$m[dat$year %in% 1989:1990] / 1000
testing <- dat$m[dat$year %in% 2008:2010] / 1000
stopifnot(length(training) == 108L, length(testing) == 233L)
cat("Records", nrow(dat), " training", length(training), " test", length(testing),
    " excluded (other periods)", nrow(dat) - length(training) - length(testing), "\n")
cat("Recorded zeros", sum(training == 0), sum(testing == 0), "\n")

# Every family has the same mean n*r. For gamma models 'a' is shape.
# For the new beta-prime model it is the shape of the gamma-distributed
# inverse rate. Parameter estimation sees only the training observations.
make_law <- function(family, n, r, a = NULL) {
  if (family == "mixed") {
    b <- (a - 1) * r
    tailp <- function(x) ns$mixed_reach(x, n, r, a)
    moment <- function(x) n * r * pbeta(x / (b + x), n + 1, a - 1)
  } else {
    shape <- switch(family, single_exp = 1, annual_exp = n,
                    annual_gamma = n * a, window_gamma = a)
    scale <- n * r / shape
    tailp <- function(x) pgamma(x, shape = shape, scale = scale, lower.tail = FALSE)
    moment <- function(x) n * r * pgamma(x, shape = shape + 1, scale = scale)
  }
  # CRPS(y) = y - 2 E[min(y,X)] + integral_0^infinity Pr(X > x)^2 dx.
  # The partial first moment E[X 1(X<=y)] uses one shifted gamma/beta CDF.
  c0 <- integrate(function(x) tailp(x)^2, 0, Inf, rel.tol = 1e-9)$value
  crps <- function(y) y - 2 * (moment(y) + y * tailp(y)) + c0
  list(S = tailp, crps = crps)
}

fit_law <- function(family, x, n, method) {
  r <- mean(x) / n
  cv2 <- var(x) / mean(x)^2
  stopifnot(cv2 > 1 / n)
  a <- switch(family, mixed = 2 + (1 + 1/n) / (cv2 - 1/n),
              annual_gamma = 1 / (n * cv2), window_gamma = 1 / cv2, NULL)
  if (method == "crps") {
    # Fixed log-scale bounds relative to the training moments only.
    offset <- if (family == "mixed") 2 else 0
    init <- if (is.null(a)) r else c(r, a - offset)
    unpack <- function(v) list(r = exp(v[1L]), a = if (length(v) == 2) offset + exp(v[2L]))
    f <- function(v) {
      z <- unpack(v)
      mean(make_law(family, n, z$r, z$a)$crps(x))
    }
    opt <- optim(log(init), f, method = "L-BFGS-B",
                 lower = log(init) - log(10), upper = log(init) + log(10))
    stopifnot(opt$convergence == 0, all(abs(opt$par - log(init)) < log(10) - .001))
    z <- unpack(opt$par)
    r <- z$r
    a <- z$a
  }
  list(r = r, a = a)
}

# Deliberately strong distributional baseline with no parametric form.
empirical_law <- function(x) {
  c0 <- mean(outer(x, x, pmin))
  list(S = function(y) colMeans(outer(x, y, ">=")),
       crps = function(y) y - 2 * colMeans(outer(x, y, pmin)) + c0)
}

score <- function(law, y) {
  v <- law$crps(y)
  # Witnesses at fixed distances, keeping every test observation in each score.
  B <- function(d) mean((law$S(d) - as.numeric(y >= d))^2)
  c(CRPS_km = mean(v), B25 = B(25), B50 = B(50), B75 = B(75))
}

# Split the integrated loss contrast at all observed jumps. For each interval
# the empirical survival is constant, so no discontinuous integrands remain.
band_gap <- function(model, reference, y) {
  cutoffs <- c(0, 25, 50, 75, Inf)
  edges <- sort(unique(c(cutoffs, y)))
  lower <- head(edges, -1L)
  upper <- tail(edges, -1L)
  delta <- vapply(seq_along(lower), function(i) {
    p <- mean(y >= upper[i])
    integrate(function(x) (model$S(x) - p)^2 - (reference$S(x) - p)^2,
              lower[i], upper[i], rel.tol = 1e-8, abs.tol = 1e-10)$value
  }, numeric(1))
  ans <- as.vector(rowsum(delta, findInterval(lower, cutoffs)))
  stopifnot(abs(sum(ans) - mean(model$crps(y) - reference$crps(y))) < 1e-7)
  setNames(ans, c("0-25", "25-50", "50-75", "75+"))
}

run <- function(train, test, t1, t2, method, primary = FALSE) {
  families <- c("single_exp", "annual_exp", "annual_gamma", "window_gamma", "mixed")
  models <- setNames(lapply(families, fit_law, x = train, n = t1, method = method), families)
  laws <- setNames(lapply(families, function(k) {
    z <- models[[k]]
    make_law(k, t2, z$r, z$a)
  }), families)
  laws$empirical <- empirical_law(train * t2 / t1)
  if (primary) {
    # Independent check against the integral definition, including zero.
    for (law in laws[families]) {
      for (x in c(0, 25, 50, 75)) {
        lower <- if (x == 0) 0 else integrate(function(z) (1 - law$S(z))^2, 0, x,
                                               rel.tol = 1e-8)$value
        upper <- integrate(function(z) law$S(z)^2, x, Inf, rel.tol = 1e-8)$value
        stopifnot(abs(law$crps(x) - (lower + upper)) < 1e-6)
      }
    }
    # Independent identity for an integer-shape annual sum:
    # integrate the conditional Poisson CDF over the gamma inverse rate.
    xp <- seq(0, 150, by = 5)
    z <- models$mixed
    mixed_numeric <- vapply(xp, function(q) {
      integrate(function(lambda) ppois(t2 - 1, lambda * q) *
                  dgamma(lambda, shape = z$a, rate = (z$a - 1) * z$r),
                0, Inf, rel.tol = 1e-10)$value
    }, numeric(1))
    stopifnot(max(abs(laws$mixed$S(xp) - mixed_numeric)) < 1e-8)
    pred <- laws$mixed$S(xp)
    stopifnot(max(abs(pred - mixed_numeric)) < 1e-8)
    cat("Package vs independent integral, maximum absolute error:",
        max(abs(pred - mixed_numeric)), "\n")
    cat("Training mean", mean(train), " r", z$r,
        " mixed shape", z$a, " test mean", mean(test),
        " predicted mean", t2 * z$r, "\n")
    cat("Observed test tails at 25/50/75 km:", colMeans(outer(test, c(25, 50, 75), ">=")), "\n")
    print(round(t(vapply(laws, function(z) z$S(c(25, 50, 75)), numeric(3))), 6))
    cat("CV test, annual exponential, mixed:", sd(test) / mean(test),
        sqrt(1/t2), sqrt(1/t2 + (1 + 1/t2) / (z$a - 2)), "\n")
    cat("Band CRPS differences, mixed minus each reference (km)\n")
    print(round(t(vapply(laws[c("single_exp", "annual_exp", "window_gamma")],
                         function(x) band_gap(laws$mixed, x, test), numeric(4))), 6))
  }
  tab <- t(vapply(laws, score, y = test, numeric(4)))
  cat("\n", method, "train n", length(train), "test n", length(test),
      "time", t1, "->", t2, "\n")
  print(round(tab, 6), digits = 9)
  invisible(tab)
}

primary <- run(training, testing, 10, 30, "moments", TRUE)
run(training, testing, 10, 30, "crps")
run(training, testing, 9, 29, "moments")
run(training[training > 0], testing[testing > 0], 10, 30, "moments")
# Sheet 2 labels 2008 and 2010 as Survey 2 but leaves 2009 blank.
run(training, dat$m[dat$year %in% c(2008, 2010)] / 1000, 10, 30, "moments")

# Post-hoc lower bounds. The held-out observations are used ONLY to give the
# two reference families an oracle choice of one global scale. None of the
# predictions or parameter fits in the preceding comparisons change.
oracle_bound <- function(y, a) {
  stopifnot(a %in% c(1, 30), all(y >= 0), any(y > 0))
  c_a <- 1 - choose(2 * a, a) / 4^a
  grad <- function(m) c_a - 2 * mean(pgamma(a * y / m, a + 1))
  objective <- function(m) {
    mean(y) - 2 * mean(y * pgamma(a * y / m, a, lower.tail = FALSE)) + m * grad(m)
  }
  # Independent evaluation from finite Erlang sums at the bracket endpoints.
  erlang <- function(m, j) {
    x <- a * y / m
    exp(-x) * Reduce(`+`, lapply(0:(j - 1), function(i) x^i / factorial(i)))
  }
  d_alt <- function(m) c_a - 2 * mean(1 - erlang(m, a + 1))
  stopifnot(c_a - 2 * mean(y > 0) < 0, c_a > 0)
  root <- uniroot(grad, c(1, 200), tol = 1e-12)$root
  center <- round(root, 6)
  radius <- 1e-6
  endpoints <- center + c(-radius, radius)
  d <- vapply(endpoints, grad, numeric(1))
  check_d <- vapply(endpoints, d_alt, numeric(1))
  stopifnot(d[1] < -1e-9, d[2] > 1e-9, max(abs(d - check_d)) < 1e-12)
  value <- objective(center)
  alt <- mean(y) - 2 * mean(y * erlang(center, a)) + center * d_alt(center)
  numerical <- mean(make_law("annual_exp", a, center / a)$crps(y))
  stopifnot(abs(value - alt) < 1e-9, abs(value - numerical) < 1e-9)
  # |d CRPS / d m| <= 2. Add a conservative floating-point comparison margin.
  c(m_star = root, d_left = d[1], d_right = d[2], min_score = objective(root),
    lower = value - 2 * radius - 1e-8, upper = value + 1e-8)
}

# Independent finite-sum check of the frozen mixed model's CRPS.
# With W = X/(X+b), W ~ Beta(n,k). For integer n the survival function is
# (1-W)^k times a polynomial; integrate each power against Beta(n+1,k-1).
mixed_check <- function(y, n, r, k) {
  w <- y / (y + (k - 1) * r)
  log_coef <- function(j, k) lgamma(k + j) - lgamma(k) - lgamma(j + 1)
  S <- function(n, k) {
    (1 - w)^k * Reduce(`+`, lapply(0:(n - 1), function(j) exp(log_coef(j, k)) * w^j))
  }
  j <- 0:(n - 1)
  c0 <- 2 * n * r * sum(exp(log_coef(j, k) + lbeta(n + 1 + j, 2 * k - 1) -
                             lbeta(n + 1, k - 1)))
  mean(y) - 2 * mean(n * r * (1 - S(n + 1, k - 1)) + y * S(n, k)) + c0
}

frozen <- fit_law("mixed", training, 10, "moments")
check <- mixed_check(testing, 30, frozen$r, frozen$a)
mixed <- unname(primary["mixed", "CRPS_km"])
stopifnot(abs(check - mixed) < 1e-9)
limits <- rbind(single_exp = oracle_bound(testing, 1),
                annual_exp = oracle_bound(testing, 30))
cat("\nPost-hoc scale oracles, not fitted forecasts\n")
print(limits, digits = 11)
cat("Frozen mixed CRPS", mixed, "finite-sum difference", check - mixed, "\n")
gap <- c(annual_min_minus_mixed = limits["annual_exp", "lower"] - (mixed + 1e-8),
         mixed_minus_single_min = (mixed - 1e-8) - limits["single_exp", "upper"])
print(gap, digits = 11)
stopifnot(gap[1] > 0.25979, gap[2] > 1.09410)
