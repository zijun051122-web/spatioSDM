# The binary model has one shared, unknown rate per trajectory.
# Store the smallest rate attaining occupancy, not a separate map per draw.
.check_habitat_threshold <- function(x) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0 || x > 1) {
    stop("`suitability_threshold` must be a single number in [0, 1].")
  }
}

# Work at unit annual mean, so changing a reference rate cannot change the
# grid used for the numerical quantile.
.unit_kernel <- function(spec) {
  if (spec$kernel == "transport") return(.transport_spec(1, spec$parameters))
  if (spec$kernel %in% c("transfer","local")) return(.transfer_spec(1, spec$parameters))
  if (spec$kernel == "adaptive") return(.adaptive_spec(1, spec$parameters))
  if (spec$kernel == "speed-mixture") return(.speed_spec(1, spec$parameters))
  dispersal_kernel_spec(spec$kernel, annual_mean = 1,
                        shape = spec$parameters$shape, sigma = spec$parameters$sdlog)
}

# Minimum over sources of max(source maturity threshold, distance / q).
# Retention is a separate option, also for immature residents.
.frontier_step <- function(grid, mature, previous, suitable, q) {
  best <- previous
  best[!suitable] <- Inf
  sources <- which(is.finite(mature))
  if (!length(sources) || !any(suitable) || q == 0) return(best)
  sources <- sources[order(mature[sources])]
  first <- mature[sources[1]]
  targets <- which(suitable & best > first)
  if (!length(targets)) return(best)

  # Common case at baseline: one nearest-source surface suffices.
  if (mature[sources[length(sources)]] == first) {
    src <- terra::setValues(terra::rast(grid), as.numeric(is.finite(mature)))
    d <- terra::values(.distance_km_raster(grid, src), mat = FALSE)[targets]
    best[targets] <- pmin(best[targets], pmax(first, d / q))
    return(best)
  }

  # Bound the temporary distance matrix even when the landscape is large.
  # Once a target's best rate is <= every remaining source threshold, no
  # unprocessed source can improve that target.
  ll <- terra::is.lonlat(grid)
  unit <- if (ll) 1 else terra::linearUnits(grid)
  for (start in seq.int(1L, length(sources), by = 256L)) {
    src <- sources[start:min(start + 255L, length(sources))]
    targets <- targets[best[targets] > mature[src[1]]]
    if (!length(targets)) break
    xy <- terra::xyFromCell(grid, src)
    for (k in seq.int(1L, length(targets), by = 2048L)) {
      idx <- targets[k:min(k + 2047L, length(targets))]
      d <- terra::distance(xy, terra::xyFromCell(grid, idx), lonlat = ll,
                           unit = "km", method = "haversine")
      # Each column is one target. R recycles the source vector by column.
      cost <- pmax(d * unit / q, mature[src])
      best[idx] <- pmin(best[idx], apply(cost, 2L, min))
    }
  }
  best
}

# Indicators share a single latent rate. With p_i sorted decreasingly,
# Cov(I_i, I_j) = (1 - p_i) p_j for i < j, including ties.
.frontier_sd <- function(p) {
  p <- sort(p, decreasing = TRUE)
  miss <- 1 - p
  sqrt(sum(p * (miss + 2 * (cumsum(miss) - miss))))
}

#' 逐时间步计算占据所需的最低年均扩散率及速率不确定性下的占据概率
#'
#' 二值、各向同性、按给定年份更新，居民可留存，消失后重置成熟计时。
#' 参数、输出与证明见帮助页和 dispersal-frontier 教程。
#' @export
dispersal_frontier <- function(suitability, time_steps, source,
                               kernel = dispersal_kernel_spec("exponential", 1),
                               uncertainty = NULL, suitability_threshold = 0.5,
                               reach_threshold = 0.5, maturity_years = 0) {
  if (!inherits(suitability, "SpatRaster")) suitability <- terra::rast(suitability)
  n <- terra::nlyr(suitability)
  if (n < 2L || !is.numeric(time_steps) || length(time_steps) != n ||
      any(!is.finite(time_steps)) || any(diff(time_steps) <= 0) ||
      any(diff(time_steps) != floor(diff(time_steps)))) {
    stop("Provide at least two layers and increasing `time_steps` with whole-year intervals.")
  }
  if (!inherits(kernel, "dispersal_kernel_spec")) {
    stop("`kernel` must come from dispersal_kernel_spec().")
  }
  if (is.null(uncertainty)) {
    uncertainty <- dispersal_uncertainty_spec("fixed", annual_mean = kernel$annual_mean)
  }
  if (!inherits(uncertainty, "dispersal_uncertainty_spec")) {
    stop("`uncertainty` must come from dispersal_uncertainty_spec().")
  }
  if (isTRUE(uncertainty$illustrative)) {
    message("ILLUSTRATIVE rate distribution: not an empirical estimate.")
  }
  .check_habitat_threshold(suitability_threshold)
  if (!is.numeric(reach_threshold) || length(reach_threshold) != 1L ||
      !is.finite(reach_threshold) || reach_threshold <= 0 || reach_threshold >= 1) {
    stop("`reach_threshold` must be a single number in (0, 1).")
  }
  if (!is.numeric(maturity_years) || length(maturity_years) != 1L ||
      !is.finite(maturity_years) || maturity_years < 0) {
    stop("`maturity_years` must be a non-negative finite number.")
  }
  grid <- suitability[[1L]]
  if (!nzchar(terra::crs(grid)) ||
      (!terra::is.lonlat(grid) && !isTRUE(terra::linearUnits(grid) > 0))) {
    stop("A grid with a known CRS is required.")
  }
  base <- .as_binary_raster(source, grid)
  initial <- terra::values(base, mat = FALSE) %in% TRUE
  unit_spec <- .unit_kernel(kernel)
  critical <- vector("list", n)
  critical[[1L]] <- ifelse(initial, 0, Inf)
  previous_p <- as.numeric(initial)
  rates <- occupancy <- gains <- losses <- stats <- vector("list", n - 1L)
  for (i in 2:n) {
    t <- i - 1L
    h <- terra::values(suitability[[i]], mat = FALSE)
    if (any(h < 0 | h > 1, na.rm = TRUE)) stop("Suitability must be in [0, 1] or NA.")
    suitable <- !is.na(h) & h >= suitability_threshold
    step <- multi_year_kernel(unit_spec, time_steps[i] - time_steps[t])
    q <- step$quantile(reach_threshold)
    zero_reach <- kernel$kernel %in% c("adaptive","transfer","local","transport") && reach_threshold >= kernel$parameters$positive
    if (!is.finite(q) || (q <= 0 && !zero_reach)) {
      stop("Unresolved reach quantile. Check kernel shape and threshold.")
    }

    # At the beginning of the interval, require uninterrupted occupancy
    # since the last snapshot old enough. Baseline residents start mature.
    a <- max(1L, findInterval(time_steps[t] - maturity_years, time_steps))
    mature <- Reduce(pmax, critical[a:t])
    b <- .frontier_step(grid, mature, critical[[t]], suitable, q)
    critical[[i]] <- b
    p <- .rate_survival(uncertainty, b)
    # A missing habitat observation breaks residence, as in dispersal_series.
    # Keep missing values on the output maps instead of coding them as absence.
    mask <- function(v) { v[is.na(h)] <- NA_real_; v }
    rates[[t]] <- mask(b)
    occupancy[[t]] <- mask(p)
    gains[[t]] <- mask(pmax(p - previous_p, 0))
    losses[[t]] <- mask(pmax(previous_p - p, 0))
    previous_p <- p
    occupied <- sum(b <= kernel$annual_mean)
    sat_rate <- if (any(suitable)) max(b[suitable]) else NA_real_
    stats[[t]] <- data.frame(
      year = time_steps[i], method = step$method, unit_reach = q,
      suitable = sum(suitable), occupied_at_rate = occupied,
      gap_at_rate = sum(suitable) - occupied, expected_occupied = sum(p),
      sd_occupied = .frontier_sd(p), expected_gap = sum(1 - p[suitable]),
      saturation_rate = sat_rate,
      saturation_probability = .rate_survival(uncertainty, sat_rate)
    )
  }
  stack <- function(x, label) {
    out <- terra::setValues(terra::rast(suitability[[2:n]]), do.call(cbind, x))
    names(out) <- paste0(label, "_", time_steps[-1])
    out
  }
  list(critical_rate = stack(rates, "critical_rate"),
       occupancy_probability = stack(occupancy, "occupancy"),
       colonization_probability = stack(gains, "colonization"),
       loss_probability = stack(losses, "loss"),
       stats = do.call(rbind, stats), time_steps = time_steps, kernel = kernel,
       uncertainty_spec = uncertainty, suitability_threshold = suitability_threshold,
       reach_threshold = reach_threshold, maturity_years = maturity_years)
}
