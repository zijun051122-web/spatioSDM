# dispersal_diagnostics() 的解析 oracle 测试。
# oracle 一律用 stats::qgamma / pgamma 直接算，不复用包内任何 helper。

# 网格：每格 10 km、EPSG:3857（米）。源在中心，候选位于指定 x 方向像元偏移处。
make_diag <- function(offsets_cells, res_m = 10000, n = 41) {
  r <- terra::rast(nrows = n, ncols = n, xmin = 0, xmax = n * res_m,
                   ymin = 0, ymax = n * res_m, crs = "EPSG:3857")
  cc <- (n + 1) %/% 2
  cur <- r; terra::values(cur) <- 0
  cur[terra::cellFromRowCol(r, cc, cc)] <- 1
  fut <- r; terra::values(fut) <- 0
  for (dx in offsets_cells) fut[terra::cellFromRowCol(r, cc, cc + dx)] <- 1
  list(cur = cur, fut = fut, res_m = res_m)
}

# ---- Test A: d50 == Gamma median -------------------------------------
test_that("d50 equals the Gamma median (oracle: qgamma)", {
  d <- make_diag(c(5, 10, 20))
  out <- dispersal_diagnostics(d$cur, d$fut, rate = 2, elapsed_years = 50)
  expect_equal(out$reach_distance$d50, stats::qgamma(0.5, shape = 50, rate = 1 / 2),
               tolerance = 1e-10)
  # d10 (10% reach) 是最远分位；d90 最近。
  expect_gt(out$reach_distance$d10, out$reach_distance$d50)
  expect_gt(out$reach_distance$d50, out$reach_distance$d90)
  expect_equal(out$reach_distance$d10, stats::qgamma(0.9, shape = 50, rate = 1 / 2),
               tolerance = 1e-10)
  expect_equal(out$reach_distance$d90, stats::qgamma(0.1, shape = 50, rate = 1 / 2),
               tolerance = 1e-10)
})

# ---- Test B: hand-computed reach probabilities ------------------------
test_that("reach probabilities match 1 - pgamma at known distances", {
  d <- make_diag(c(5, 10, 20))       # 50 / 100 / 200 km
  out <- dispersal_diagnostics(d$cur, d$fut, rate = 2, elapsed_years = 50)

  expect_equal(sort(out$candidate_distances_km), c(50, 100, 200), tolerance = 1e-6)

  ref <- 1 - stats::pgamma(c(50, 100, 200), shape = 50, rate = 1 / 2)
  # 逐候选比较（函数返回的向量按像元顺序 = 50/100/200）。
  expect_lt(max(abs(out$candidate_reach_probabilities - ref)), 1e-10)

  # F50 = 距离 <= d50(=99.3) 的候选占比 = 1/3
  expect_equal(out$fraction_reachable$p50, 1 / 3, tolerance = 1e-9)
  # F10 >= F50 >= F90（更宽松的档位覆盖更多）
  expect_gte(out$fraction_reachable$p10, out$fraction_reachable$p50)
  expect_gte(out$fraction_reachable$p50, out$fraction_reachable$p90)
})

# ---- Test C: all candidates within d50 -> binary saturated ------------
test_that("all candidates inside d50 gives F50 = 1 and binary saturation", {
  d <- make_diag(c(5, 10, 20))       # 50/100/200 km，全部 < d50(rate=50,el=50)=2483
  out <- dispersal_diagnostics(d$cur, d$fut, rate = 50, elapsed_years = 50)
  expect_gt(out$reach_distance$d50, 200)
  expect_equal(out$fraction_reachable$p50, 1)
  expect_true(out$binary_saturation)
  expect_equal(out$classification, "binary saturated")
  expect_gt(out$saturation_index_max, 1)
})

# ---- Test D: all candidates beyond d50 -> F50 = 0 ---------------------
test_that("all candidates beyond d50 gives F50 = 0", {
  d <- make_diag(c(5, 10, 20))
  out <- dispersal_diagnostics(d$cur, d$fut, rate = 0.1, elapsed_years = 50)
  expect_lt(out$reach_distance$d50, 50)     # d50 远小于最近候选
  expect_equal(out$fraction_reachable$p50, 0)
  expect_false(out$binary_saturation)
  expect_lt(out$saturation_index_max, 1)
})

# ---- candidate definition excludes already-occupied -------------------
test_that("candidates exclude cells already occupied at the current step", {
  r <- terra::rast(nrows = 21, ncols = 21, xmin = 0, xmax = 210000,
                   ymin = 0, ymax = 210000, crs = "EPSG:3857")
  cur <- r; terra::values(cur) <- 0; cur[11, 11] <- 1
  fut <- r; terra::values(fut) <- 1         # 全域适生
  out <- dispersal_diagnostics(cur, fut, rate = 5, elapsed_years = 10)
  expect_equal(out$n_future_suitable, terra::ncell(r))
  expect_equal(out$n_colonization_candidates, terra::ncell(r) - 1)  # 排除源像元
  expect_false(any(out$candidate_distances_km == 0))                # 无 0 距离污染
})

# ---- SI formulas ------------------------------------------------------
test_that("saturation indices follow d50 / quantile definitions", {
  d <- make_diag(c(5, 10, 20))
  out <- dispersal_diagnostics(d$cur, d$fut, rate = 2, elapsed_years = 50)
  dv <- out$candidate_distances_km
  expect_equal(out$saturation_index_max, out$reach_distance$d50 / max(dv),
               tolerance = 1e-10)
  expect_equal(out$saturation_index_q95,
               out$reach_distance$d50 / stats::quantile(dv, 0.95, names = FALSE),
               tolerance = 1e-10)
})

# ---- elapsed = 1 degrades to exponential ------------------------------
test_that("elapsed_years = 1 uses the exponential reach probability", {
  d <- make_diag(c(5, 10, 20))
  out <- dispersal_diagnostics(d$cur, d$fut, rate = 10, elapsed_years = 1)
  ref <- exp(-c(50, 100, 200) / 10)
  expect_lt(max(abs(out$candidate_reach_probabilities - ref)), 1e-12)
})

# ---- input validation -------------------------------------------------
# 注：Stage 2 起 gamma/weibull/log-normal 已被支持，故不再断言「只支持 exponential」。
# 原断言 kernel="gamma" 报 "exponential" 是 Stage 1 的限制，Stage 2 已刻意解除，
# 该 expectation 随之更新为「缺 shape 时报 shape 错」。
test_that("dispersal_diagnostics validates inputs and kernel support", {
  d <- make_diag(c(5))
  expect_error(dispersal_diagnostics(d$cur, d$fut, rate = 5, elapsed_years = 10,
                                     kernel = "gamma"), "shape")
  expect_error(dispersal_diagnostics(d$cur, d$fut, rate = -1, elapsed_years = 10),
               "positive")
  expect_error(dispersal_diagnostics(d$cur, d$fut, rate = 5, elapsed_years = 0),
               "positive")
  expect_error(dispersal_diagnostics(d$cur, d$fut, rate = 5, elapsed_years = 10,
                                     reach_probabilities = c(0, 0.5)), "\\(0, 1\\)")
})

# ---- kernel-aware: non-exponential kernels give consistent structure ----
test_that("dispersal_diagnostics returns consistent structure across kernels", {
  d <- make_diag(c(5, 10, 20))
  specs <- list(
    dispersal_kernel_spec("exponential", annual_mean = 10),
    dispersal_kernel_spec("gamma",   annual_mean = 10, shape = 2),
    dispersal_kernel_spec("weibull", annual_mean = 10, shape = 2),
    dispersal_kernel_spec("log-normal", annual_mean = 10, sigma = 0.8))
  fields <- c("reach_distance", "fraction_reachable", "saturation_index_q95",
              "binary_saturation", "candidate_reach_probabilities")
  for (s in specs) {
    out <- dispersal_diagnostics(d$cur, d$fut, spec = s, elapsed_years = 50)
    expect_true(all(fields %in% names(out)))
    expect_true(all(c("d10", "d50", "d90") %in% names(out$reach_distance)))
    expect_equal(out$kernel, s$kernel)
  }
  # exponential 路径仍与 Stage 1 解析结果一致
  e <- dispersal_diagnostics(d$cur, d$fut, spec = specs[[1]], elapsed_years = 50)
  expect_equal(e$reach_distance$d50, stats::qgamma(0.5, shape = 50, rate = 1 / 10),
               tolerance = 1e-10)
})

# ---- no candidates warns ----------------------------------------------
test_that("no colonization candidates warns and returns NA metrics", {
  d <- make_diag(c(5))
  fut0 <- d$fut; terra::values(fut0) <- 0     # 无任何适生像元
  expect_warning(out <- dispersal_diagnostics(d$cur, fut0, rate = 5, elapsed_years = 10),
                 "No colonization candidates")
  expect_equal(out$n_colonization_candidates, 0)
  expect_true(is.na(out$binary_saturation))
})
