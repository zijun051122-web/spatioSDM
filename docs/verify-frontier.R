# Stress-test the critical-rate calculation against a direct binary process.
# No weather or species data required. Run from the package source root.
for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) source(f, encoding = "UTF-8")
set.seed(20261226)
r <- terra::rast(nrows = 3, ncols = 4, xmin = 0, xmax = 4000,
                 ymin = 0, ymax = 3000, crs = "EPSG:3857")
x <- terra::xyFromCell(r, 1:12) / 1000
d <- as.matrix(stats::dist(x))
years <- c(0, 1, 3, 4, 7, 8)
n <- length(years)
rates <- c(.15, .4, .65, 1.15, 1.55, 2.5, 6)
count <- mismatch <- 0L
# Recompute from scratch, tracking establishment dates and using the Poisson
# identity for integer-shape Gamma sums. No package distances or quantiles.
direct <- function(src, h, rate, age, tau, shape) {
  occupied <- src
  since <- ifelse(src, -Inf, Inf)
  z <- matrix(FALSE, 12, n - 1)
  for (i in 2:n) {
    dt <- years[i] - years[i-1]
    eligible <- which(years[i-1] - since >= age)
    reachable <- logical(12)
    for (j in eligible) {
      reachable <- reachable | (ppois(shape * dt - 1, d[j, ] * shape / rate) >= tau)
    }
    new <- (occupied | reachable) & h[, i]
    since[new & !occupied] <- years[i]
    since[!new] <- Inf
    occupied <- new
    z[, i-1] <- new
  }
  z
}
for (scenario in 1:36) {
  src <- runif(12) < .22
  h <- matrix(runif(12 * n) < .7, nrow = 12)
  shape <- c(1, 2)[1 + scenario %% 2]
  tau <- c(.1, .5, .9)[1 + scenario %% 3]
  age <- c(0, 1, 2.5, 4)[1 + (scenario %/% 3) %% 4]
  habitat <- terra::setValues(terra::rast(r, nlyrs = n), h * 1)
  spec <- if (shape == 1) dispersal_kernel_spec("exponential", 1) else
    dispersal_kernel_spec("gamma", 1, shape = shape)
  z <- dispersal_frontier(habitat, years, terra::setValues(r, src * 1),
                          spec, reach_threshold = tau, maturity_years = age)
  b <- terra::values(z$critical_rate)
  for (rate in rates) {
    truth <- direct(src, h, rate, age, tau, shape)
    mismatch <- mismatch + sum((b <= rate) != truth)
    count <- count + length(truth)
  }
}
cat(count, "cell-time decisions,", mismatch, "mismatches\n")
stopifnot(mismatch == 0)
# Both tiling limits crossed: independent direct planar distances versus the
# blocked, sorted and pruned implementation.
grid <- terra::rast(nrows = 50, ncols = 50, xmin = 0, xmax = 50000,
                    ymin = 0, ymax = 50000, crs = "EPSG:3857")
xy <- terra::xyFromCell(grid, 1:2500) / 1000
src <- sample.int(2500, 520)
b <- rep(Inf, 2500)
b[src] <- runif(length(src), .1, 4)
v <- .frontier_step(grid, b, b, rep(TRUE, 2500), 1.45)
ref <- b
for (j in src) {
  km <- sqrt((xy[, 1] - xy[j, 1])^2 + (xy[, 2] - xy[j, 2])^2)
  ref <- pmin(ref, pmax(b[j], km / 1.45))
}
cat("Blocked distance max absolute error (km/year):", max(abs(v - ref)), "\n")
stopifnot(max(abs(v - ref)) < 1e-10)
# Compare forced FFT against the known exact law.
for (g in c(128, 2048)) {
  k <- multi_year_kernel(dispersal_kernel_spec("gamma", 1, shape = 2), 4, "fft",
                         grid_points = g)
  y <- seq(0, 12, by = .01)
  bounds <- k$survival_bounds(y)
  p <- pgamma(y, 8, rate = 2, lower.tail = FALSE)
  stopifnot(all(bounds[, 1] <= p + 1e-12), all(bounds[, 2] >= p - 1e-12))
  cat("Grid", g, "max survival error", max(abs(k$survival_fn(y) - p)),
      "max interval width", max(bounds[, 2] - bounds[, 1]), "\n")
}
