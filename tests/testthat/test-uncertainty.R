# STAGE 3 tests: dispersal-rate uncertainty propagation.
# Oracles: analytical single-cell accessibility, fixed-rate equivalence, MCSE formula.

# 网格：每格 5 km、EPSG:3857，中心单源；候选按像元偏移放置。
make_u <- function(offsets, nx = 201L, res_m = 5000) {
  r <- terra::rast(nrows = nx, ncols = nx, xmin = 0, xmax = nx * res_m,
                   ymin = 0, ymax = nx * res_m, crs = "EPSG:3857")
  cc <- (nx + 1) %/% 2
  cur <- r; terra::values(cur) <- 0; cur[terra::cellFromRowCol(r, cc, cc)] <- 1
  fut <- r; terra::values(fut) <- 0
  for (off in offsets) fut[terra::cellFromRowCol(r, cc, cc + off)] <- 1
  list(cur = cur, fut = fut, cc = cc, r = r)
}

# ---- Test 9: negative / zero rates rejected ----------------------------
test_that("invalid rate inputs are rejected", {
  expect_error(dispersal_uncertainty_spec("fixed", annual_mean = -1), "positive")
  expect_error(dispersal_uncertainty_spec("samples", values = c(1, -2)), "positive")
  expect_error(dispersal_uncertainty_spec("gamma", shape = 2, mean = -1), "positive")
  expect_error(dispersal_uncertainty_spec("normal_truncated_positive", mean = 5, sd = -1),
               "positive")
})

test_that("rate survival includes atoms, duplicate samples and threshold equality", {
  fixed <- dispersal_uncertainty_spec("fixed", annual_mean = 2)
  samp <- dispersal_uncertainty_spec("samples", values = c(2, 4, 1, 2))
  x <- c(-Inf, 0, 1, 2, 3, 4, Inf, NA_real_)
  expect_equal(.rate_survival(fixed, x), c(1, 1, 1, 1, 0, 0, 0, NA))
  expect_equal(.rate_survival(samp, x), c(1, 1, 1, .75, .25, .25, 0, NA))
  d <- 2 * stats::qgamma(.5, shape = 4)
  expect_equal(.accessibility_prob_analytic(fixed, d, 4), 1)
  expect_equal(.accessibility_prob_analytic(samp, d, 4), .75)
  for (value in c(4, 4.5)) {
    one <- dispersal_uncertainty_spec("samples", values = value)
    expect_identical(sample_dispersal_rates(one, 25, seed = 0), rep(value, 25))
  }
})

test_that("the Monte Carlo gate includes a rate equal to the critical value", {
  d <- make_u(1, nx = 3)
  critical <- 5 / stats::qgamma(.5, shape = 2)
  exact <- dispersal_uncertainty_spec("fixed", annual_mean = critical)
  lower <- dispersal_uncertainty_spec("fixed", annual_mean = critical * (1 - 1e-12))
  one <- dispersal_uncertainty(d$cur, d$fut, exact, 2, n_sim = 3)
  expect_equal(one$saturation_probability, 1)
  expect_true(all(terra::values(one$reach_probability_sd) == 0))
  expect_equal(dispersal_uncertainty(d$cur, d$fut, lower, 2, n_sim = 3)$saturation_probability, 0)
  two <- dispersal_uncertainty(d$cur, c(d$cur, d$fut), exact, 2, n_sim = 3)
  expect_equal(two$saturation_probability, 1)
})

test_that("continuous rate tails preserve small probabilities and missing values", {
  ln <- dispersal_uncertainty_spec("lognormal", meanlog = 0, sdlog = 1)
  gm <- dispersal_uncertainty_spec("gamma", mean = 1, shape = 1)
  tn <- dispersal_uncertainty_spec("normal_truncated_positive", mean = 0, sd = 1)
  for (spec in list(ln, gm, tn)) {
    expect_equal(.rate_survival(spec, c(-1, 0, Inf, NA_real_)), c(1, 1, 0, NA))
    expect_equal(.rate_survival(spec, numeric()), numeric())
    expect_equal(.rate_survival(spec, spec$summary$median), .5)
  }
  expect_equal(log(.rate_survival(ln, exp(10))), stats::pnorm(10, lower.tail = FALSE, log.p = TRUE))
  expect_equal(log(.rate_survival(gm, 100)), -100)
  expect_equal(log(.rate_survival(tn, 10)), log(2) + stats::pnorm(10, lower.tail = FALSE, log.p = TRUE))
})

test_that("truncation far in the normal tail yields valid quantiles and draws", {
  tn <- dispersal_uncertainty_spec("normal_truncated_positive", mean = -40, sd = 1)
  # For the residual x > 0 the unnormalised density is exp(-40*x - x^2/2).
  f <- function(x) exp(-40 * x - x^2 / 2)
  z <- stats::integrate(f, 0, Inf, rel.tol = 1e-11)$value
  m <- stats::integrate(function(x) x * f(x), 0, Inf, rel.tol = 1e-11)$value / z
  expect_equal(tn$summary$mean, m, tolerance = 1e-8)
  expect_equal(.rate_survival(tn, .02), stats::integrate(f, .02, Inf, rel.tol = 1e-11)$value / z)
  q <- unname(unlist(tn$summary[c("q05", "median", "q95")]))
  expect_equal(.rate_survival(tn, q), c(.95, .5, .05))
  expect_equal(.uncertainty_cdf(tn)(q), c(.05, .5, .95))
  drew <- sample_dispersal_rates(tn, 10000, seed = 51)
  expect_length(drew, 10000)
  expect_true(all(is.finite(drew) & drew > 0))
  expect_lt(abs(mean(drew) - m), .002)
})

test_that("rate and simulation parameters must be valid before propagation", {
  for (x in list(NA_real_, NaN, Inf, numeric(), c(1, 2), "2")) {
    expect_error(dispersal_uncertainty_spec("fixed", annual_mean = x), "annual_mean")
    expect_error(dispersal_uncertainty_spec("lognormal", meanlog = 1, sdlog = x), "sdlog")
    expect_error(dispersal_uncertainty_spec("gamma", mean = 2, shape = x), "shape")
    expect_error(dispersal_uncertainty_spec("normal_truncated_positive", mean = x, sd = 1), "mean")
  }
  for (x in list(numeric(), c(1, NA_real_), c(1, Inf), matrix(1), "2")) {
    expect_error(dispersal_uncertainty_spec("samples", values = x), "values")
  }
  expect_error(dispersal_uncertainty_spec("lognormal", meanlog = 1, sdlog = 0), "sdlog")
  expect_error(dispersal_uncertainty_spec("lognormal", median = 1, q05 = 2, q95 = 4), "q05")
  expect_error(dispersal_uncertainty_spec("lognormal", median = 1, q95 = Inf), "q95")
  expect_error(dispersal_uncertainty_spec("lognormal", median = 1, meanlog = 0, sdlog = 1), "either")
  d <- make_u(1, nx = 3)
  s <- dispersal_uncertainty_spec("fixed", annual_mean = 1)
  for (x in list(numeric(), 1.5, Inf, NA_real_, c(1, 2), 2^31)) {
    expect_error(sample_dispersal_rates(s, x), "integer")
    expect_error(sample_dispersal_rates(s, 1, seed = x), "seed")
    expect_error(dispersal_uncertainty(d$cur, d$fut, s, 1, n_sim = x), "n_sim")
  }
  for (x in list(numeric(), 1.5, Inf, NA_real_, 0)) {
    expect_error(dispersal_uncertainty(d$cur, d$fut, s, x), "elapsed_years")
  }
  expect_error(dispersal_uncertainty(d$cur, d$fut, s, 1, seed = 1.5), "seed")
  expect_error(dispersal_uncertainty(d$cur, d$fut, s, 1, suitability_threshold = -1), "threshold")
  expect_error(dispersal_uncertainty(d$cur, d$fut, s, 1, store_probability_draws = NA), "draws")
})

test_that("zero sources give no access and zero candidates have undefined saturation", {
  d <- make_u(1, nx = 3)
  s <- dispersal_uncertainty_spec("fixed", annual_mean = 10)
  empty <- d$cur * 0
  none <- dispersal_uncertainty(empty, d$fut, s, 1, n_sim = 3, store_probability_draws = TRUE)
  expect_equal(none$n_candidates, 1)
  expect_true(all(terra::values(none$accessibility_probability) == 0))
  expect_equal(none$probability_draws, matrix(0, 3, 1))
  expect_equal(none$saturation_probability, 0)
  expect_equal(none$classification_probability[["strongly limited"]], 1)
  expect_true(all(is.na(none$range_metrics$mean[-1])))

  expect_warning(full <- dispersal_uncertainty(d$cur, d$cur, s, 1, n_sim = 3,
                                              store_probability_draws = TRUE), "No colonization")
  expect_equal(full$n_candidates, 0)
  expect_true(all(terra::values(full$accessibility_probability) == 0))
  expect_equal(dim(full$probability_draws), c(3L, 0L))
  expect_identical(full$saturation_probability, NA_real_)
  expect_identical(full$saturation_mcse, NA_real_)
  expect_true(all(is.na(full$classification_probability)))
})

# ---- lognormal parameter round-trip (oracle) ---------------------------
test_that("lognormal median/q05/q95 solve round-trips to < 1e-8", {
  s <- dispersal_uncertainty_spec("lognormal", median = 6, q05 = 3, q95 = 12)
  mu <- s$params$meanlog; sg <- s$params$sdlog
  rec <- c(stats::qlnorm(0.5, mu, sg), stats::qlnorm(0.05, mu, sg), stats::qlnorm(0.95, mu, sg))
  expect_lt(max(abs(rec - c(6, 3, 12)) / c(6, 3, 12)), 1e-8)
})

# ---- Test 3: different seeds give different draws ----------------------
test_that("same seed reproduces samples; different seeds differ", {
  s <- dispersal_uncertainty_spec("lognormal", median = 6, q05 = 3, q95 = 12)
  a <- sample_dispersal_rates(s, 100, seed = 42)
  b <- sample_dispersal_rates(s, 100, seed = 42)
  c <- sample_dispersal_rates(s, 100, seed = 7)
  expect_identical(a, b)
  expect_false(identical(a, c))
  expect_true(all(a > 0))
})

# ---- Test 1: zero variance == fixed rate -------------------------------
test_that("zero-variance uncertainty reproduces the fixed-rate result", {
  d <- make_u(c(20, 40, 80))
  unc0 <- dispersal_uncertainty_spec("fixed", annual_mean = 6)
  res <- dispersal_uncertainty(d$cur, d$fut, unc0, elapsed_years = 50, n_sim = 30, seed = 1)
  ci <- which(terra::values(d$fut, mat = FALSE) >= 0.5 & terra::values(d$cur, mat = FALSE) == 0)
  ap <- terra::values(res$accessibility_probability, mat = FALSE)[ci]
  expect_true(all(ap %in% c(0, 1)))
  dg <- dispersal_diagnostics(d$cur, d$fut, rate = 6, elapsed_years = 50)
  expect_equal(ap, as.numeric(dg$candidate_reach_probabilities >= 0.5))
  expect_equal(res$saturation_probability, mean(dg$binary_saturation))
})

# ---- Test 6: single-cell analytical accessibility oracle ---------------
test_that("Monte Carlo accessibility matches the analytical oracle", {
  unc <- dispersal_uncertainty_spec("lognormal", median = 6, q05 = 3, q95 = 12)
  for (D in c(150, 300, 400)) {
    off <- D * 1000 / 5000
    d <- make_u(off)
    res <- dispersal_uncertainty(d$cur, d$fut, unc, elapsed_years = 50, n_sim = 4000, seed = 3)
    ci <- which(terra::values(d$fut, mat = FALSE) >= 0.5 & terra::values(d$cur, mat = FALSE) == 0)
    A_mc <- terra::values(res$accessibility_probability, mat = FALSE)[ci]
    A_th <- .accessibility_prob_analytic(unc, D, 50)
    expect_lt(abs(A_mc - A_th), 0.05)   # MC 误差 ~ 2*MCSE
  }
})

# ---- Test 4: entire distribution limited -> P_sat ~ 0 ------------------
test_that("an entirely-too-small rate distribution gives saturation ~ 0", {
  d <- make_u(c(60, 80, 100))        # 300/400/500 km 远（median reach ~25 km）
  unc <- dispersal_uncertainty_spec("lognormal", median = 0.5, q05 = 0.25, q95 = 1)
  res <- dispersal_uncertainty(d$cur, d$fut, unc, elapsed_years = 50, n_sim = 300, seed = 1)
  expect_equal(res$saturation_probability, 0)
})

# ---- Test 5: entire distribution saturated -> P_sat ~ 1 ----------------
test_that("an entirely-too-large rate distribution gives saturation ~ 1", {
  d <- make_u(c(2, 4, 8))            # 10/20/40 km 近
  unc <- dispersal_uncertainty_spec("lognormal", median = 5000, q05 = 3000, q95 = 8000)
  res <- dispersal_uncertainty(d$cur, d$fut, unc, elapsed_years = 50, n_sim = 300, seed = 1)
  expect_equal(res$saturation_probability, 1)
})

# ---- Test 7: MCSE follows the Bernoulli formula ------------------------
test_that("saturation MCSE equals sqrt(p(1-p)/N)", {
  d <- make_u(c(30, 60, 120, 240))
  unc <- dispersal_uncertainty_spec("lognormal", median = 6, q05 = 3, q95 = 12)
  res <- dispersal_uncertainty(d$cur, d$fut, unc, elapsed_years = 50, n_sim = 500, seed = 1)
  p <- res$saturation_probability
  expect_equal(res$saturation_mcse, sqrt(p * (1 - p) / 500), tolerance = 1e-12)
  # SE 随 N 以 ~1/sqrt(N) 下降：N 增 4 倍，SE 减半
  res4 <- dispersal_uncertainty(d$cur, d$fut, unc, elapsed_years = 50, n_sim = 2000, seed = 1)
  expect_lt(res4$saturation_mcse, res$saturation_mcse + 1e-9)
})

# ---- Test 2/8: reproducible result; one rate per trajectory ------------
test_that("results are reproducible and a trajectory uses one latent rate", {
  d <- make_u(c(20, 40, 80))
  unc <- dispersal_uncertainty_spec("samples", values = c(2, 4, 6, 8, 10))
  r1 <- dispersal_uncertainty(d$cur, d$fut, unc, elapsed_years = 50, n_sim = 100, seed = 99)
  r2 <- dispersal_uncertainty(d$cur, d$fut, unc, elapsed_years = 50, n_sim = 100, seed = 99)
  expect_equal(terra::values(r1$accessibility_probability, mat = FALSE),
               terra::values(r2$accessibility_probability, mat = FALSE))
  expect_equal(r1$saturation_probability, r2$saturation_probability)

  # 多步轨迹 + fixed rate -> 每步占用概率 ∈ {0,1}（同一 rate 贯穿）
  d3 <- make_u(c(20, 40, 80))
  fut3 <- c(d3$fut, d3$fut, d3$fut)
  unc0 <- dispersal_uncertainty_spec("fixed", annual_mean = 6)
  r3 <- dispersal_uncertainty(d3$cur, fut3, unc0, elapsed_years = c(25, 25),
                              n_sim = 20, seed = 1)
  vals <- terra::values(r3$occupancy_probability, mat = FALSE)
  expect_true(all(vals %in% c(0, 1)))
})

# ---- accessibility vs mean reach probability are distinct --------------
test_that("accessibility_probability and mean_reach_probability differ", {
  # 单候选，rate 分布使 P(reach) 在 0.5 附近；mean P 与 binary accessibility 不同
  d <- make_u(60)                    # 300 km
  unc <- dispersal_uncertainty_spec("lognormal", median = 6, q05 = 3, q95 = 12)
  res <- dispersal_uncertainty(d$cur, d$fut, unc, elapsed_years = 50, n_sim = 2000, seed = 5)
  ci <- which(terra::values(d$fut, mat = FALSE) >= 0.5 & terra::values(d$cur, mat = FALSE) == 0)
  ap <- terra::values(res$accessibility_probability, mat = FALSE)[ci]
  mp <- terra::values(res$mean_reach_probability, mat = FALSE)[ci]
  expect_true(ap >= 0 && ap <= 1)
  expect_true(mp > 0 && mp < 1)
  # 两者是不同对象（一般不等）
  expect_false(isTRUE(all.equal(ap, mp)))
})

# ---- range metrics have the required columns ---------------------------
test_that("range_metrics reports the required uncertainty columns", {
  d <- make_u(c(20, 40, 80))
  unc <- dispersal_uncertainty_spec("gamma", shape = 3, mean = 6)
  res <- dispersal_uncertainty(d$cur, d$fut, unc, elapsed_years = 50, n_sim = 100, seed = 1)
  expect_named(res$range_metrics, c("metric", "mean", "sd", "q05", "q25", "median", "q75", "q95"))
  expect_true("accessible_cells" %in% res$range_metrics$metric)
  # 命名有意区别于气候适宜度驱动的分布质心位移（见 Stage 3.5 审计）。
  expect_true("accessible_range_centroid_shift_km" %in% res$range_metrics$metric)
  expect_false("centroid_shift_km" %in% res$range_metrics$metric)
})

# ---- PART 1: centroid pixel-weighting regression (independent oracle) ---
test_that("accessible-range centroid is pixel-weighted (independent oracle)", {
  # 构造：MANY source cells（一个 5x5 方块）+ 少量远端候选。
  # 早前 bug 把源质心当【一行】等权，质心被拽向候选 -> 严重偏移。
  r <- terra::rast(nrows = 61, ncols = 61, xmin = 0, xmax = 61000,
                   ymin = 0, ymax = 61000, crs = "EPSG:3857")   # 每格 1 km
  cur <- r; terra::values(cur) <- 0
  blk <- terra::cellFromRowCol(r, 28:32, 28:32)   # 25 个源像元
  cur[blk] <- 1
  fut <- r; terra::values(fut) <- 0
  cand <- terra::cellFromRowCol(r, 55, c(28, 41, 55))   # 3 个远端候选
  fut[cand] <- 1

  unc <- dispersal_uncertainty_spec("fixed", annual_mean = 500)   # 足够大 -> 全部可达
  res <- dispersal_uncertainty(cur, fut, unc, elapsed_years = 1, n_sim = 3, seed = 1)

  # ---- independent oracle: 所有 occupied cells（源 + 可达候选）等权均值 ----
  occ_idx <- which(terra::values(cur, mat = FALSE) == 1)
  acc_idx <- which(terra::values(res$accessibility_probability, mat = FALSE) == 1)
  all_xy <- terra::xyFromCell(r, c(occ_idx, acc_idx))
  oracle_lon <- mean(all_xy[, 1]); oracle_lat <- mean(all_xy[, 2])

  got_lon <- res$range_metrics$mean[res$range_metrics$metric == "accessible_range_centroid_lon"]
  got_lat <- res$range_metrics$mean[res$range_metrics$metric == "accessible_range_centroid_lat"]
  expect_equal(got_lon, oracle_lon, tolerance = 1e-10)
  expect_equal(got_lat, oracle_lat, tolerance = 1e-10)

  # 反向：若误用「源质心当一行」，质心会跳到候选簇附近（x 远离源）——断言不是那样。
  buggy_lon <- mean(c(mean(terra::xyFromCell(r, occ_idx)[, 1]),
                      terra::xyFromCell(r, acc_idx)[, 1]))
  expect_gt(abs(got_lon - buggy_lon), 1)
})

# ---- Stage 3.5: haversine oracle ---------------------------------------
test_that("centroid shift matches the haversine oracle", {
  # 纯北 1 度 -> ~111 km
  expect_equal(spatioSDM:::.centroid_shift_km(110, 26, c(110, 25), TRUE), 111.2, tolerance = 0.5)
  # 纯东 1 度 @25N -> ~100.8 km
  expect_equal(spatioSDM:::.centroid_shift_km(111, 25, c(110, 25), TRUE), 100.8, tolerance = 0.5)
})

# ---- PART 4: multi-timepoint trajectory independent oracle -------------
test_that("multi-timepoint trajectory matches an independent recursive reference", {
  # 3 个时间点，fixed rate（单 draw），手工递归 vs 生产实现。
  r <- terra::rast(nrows = 101, ncols = 101, xmin = 0, xmax = 505000,
                   ymin = 0, ymax = 505000, crs = "EPSG:3857")   # 每格 5 km
  cc <- 51
  cur <- r; terra::values(cur) <- 0; cur[terra::cellFromRowCol(r, cc, cc)] <- 1
  s1 <- r; terra::values(s1) <- 0; s1[terra::cellFromRowCol(r, cc, cc + 10)] <- 1   # 50 km
  s2 <- r; terra::values(s2) <- 0; s2[terra::cellFromRowCol(r, cc, cc + 30)] <- 1   # 150 km
  fut3 <- c(s1, s1, s2)   # 层 1 = 占位（trajectory 只用 future[[k+1]]），层 2 = t1, 层 3 = t2

  rate <- 6; dt <- 20   # d50 ~ 118 km. Only the new source can reach 150 km.
  unc <- dispersal_uncertainty_spec("fixed", annual_mean = rate)
  res <- dispersal_uncertainty(cur, fut3, unc, elapsed_years = c(dt, dt),
                               n_sim = 4, seed = 1)

  # ---- independent reference: 手工递归（不用 dispersal_uncertainty）----
  # 每一步：occ_prev = 累积占据；cand_k = suit_k ∧ ¬occ_prev；
  #          reach_k = cand_k ∧ (P(d_k) ≥ 0.5)；occ_next = occ_prev ∨ reach_k。
  # 生产实现的 occupancy 层 k 记录的是【该步新定殖候选】，故与 reach_k 比对；
  # 累积占据 occ_next 用来验证第 2 步的源确实更新为第 1 步结果。
  manual_reach <- function(occ_prev, suit_k, rate, dt) {
    sr <- suit_k; terra::values(sr) <- as.numeric(occ_prev)
    d <- terra::values(spatioSDM:::.distance_km_raster(suit_k, sr), mat = FALSE)
    P <- 1 - stats::pgamma(d, shape = dt, rate = dt / (rate * dt))
    cand <- (terra::values(suit_k, mat = FALSE) >= 0.5) & !occ_prev
    !is.na(P) & P >= 0.5 & cand
  }
  occ0 <- terra::values(cur, mat = FALSE) > 0
  reach1 <- manual_reach(occ0, s1, rate, dt)
  occ1 <- occ0 | reach1
  reach2 <- manual_reach(occ1, s2, rate, dt)

  occ <- res$occupancy_probability   # nlyr = 2
  expect_true(all(terra::values(occ, mat = FALSE) %in% c(0, 1)))   # 单 rate -> 0/1
  expect_equal(terra::values(occ[[1]], mat = FALSE) == 1, reach1)
  expect_equal(terra::values(occ[[2]], mat = FALSE) == 1, reach2)

  # 显式验证递推：第 2 步的源必须包含第 1 步新增的像元（即 occ1 ⊃ occ0）
  expect_true(any(reach1))                 # 第 1 步确实新增了像元
  expect_true(any(reach2))
  expect_false(any(manual_reach(occ0, s2, rate, dt)))
  expect_gt(sum(occ1), sum(occ0))
})

# ---- PART 4.1: one latent rate per trajectory --------------------------
test_that("a trajectory uses ONE rate draw, not a fresh draw per step", {
  # 10 年内只有高速率能跨越 50 km。逐步重抽将使两步的新增数不再逐轨迹相同。
  r <- terra::rast(nrows = 81, ncols = 81, xmin = 0, xmax = 405000,
                   ymin = 0, ymax = 405000, crs = "EPSG:3857")
  cc <- 41
  cur <- r; terra::values(cur) <- 0; cur[terra::cellFromRowCol(r, cc, cc)] <- 1
  s1 <- r; terra::values(s1) <- 0; s1[terra::cellFromRowCol(r, cc, cc + 10)] <- 1
  s2 <- r; terra::values(s2) <- 0; s2[terra::cellFromRowCol(r, cc, cc + 20)] <- 1
  fut3 <- c(s1, s1, s2)

  unc <- dispersal_uncertainty_spec("samples", values = c(3, 8))
  res <- dispersal_uncertainty(cur, fut3, unc, elapsed_years = c(10, 10),
                               n_sim = 40, seed = 7)
  fast <- as.numeric(sample_dispersal_rates(unc, 40, seed = 7) == 8)
  expect_true(any(fast == 0) && any(fast == 1))
  expect_equal(res$accessible_cells_by_step, matrix(fast, 40, 2))
  v <- terra::values(res$occupancy_probability)
  expect_equal(unname(colSums(v)), rep(mean(fast), 2))
  expect_equal(unname(v[which(terra::values(s1) > 0), ]), c(mean(fast), 0))
})

# ---- kernel restriction (rate uncertainty isolation) -------------------
test_that("illustrative rate distributions are permanently flagged", {
  d <- make_u(c(20, 40))
  unc <- dispersal_uncertainty_spec("lognormal", median = 4, q05 = 2, q95 = 8,
                                    evidence = "illustrative")
  expect_true(unc$illustrative)
  expect_message(res <- dispersal_uncertainty(d$cur, d$fut, unc, elapsed_years = 50,
                                              n_sim = 30, seed = 1), "ILLUSTRATIVE")
  expect_true(res$illustrative)
  expect_equal(res$evidence, "illustrative")
  expect_match(res$metadata$caveat, "NOT an empirical estimate")
})

test_that("dispersal_uncertainty isolates rate uncertainty (exponential only)", {
  d <- make_u(c(20))
  unc <- dispersal_uncertainty_spec("fixed", annual_mean = 6)
  expect_error(dispersal_uncertainty(d$cur, d$fut, unc, elapsed_years = 50,
                                     kernel = "weibull"), "exponential")
})
