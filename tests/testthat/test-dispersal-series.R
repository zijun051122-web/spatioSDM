# `dispersal_series()` 的回归测试。
#
# 关键：这里有一份【独立 reference】下称 `ref_megasdm_*`，它
#   - 不调用 dispersal_series()
#   - 不调用 dispersal_kernel() / constrain_dispersal()
#   - 不共享任何核心概率计算代码
# 直接按 megaSDM 官方数学公式实现：
#     P(D >= d) = 1 - pgamma(d, shape = elapsed, rate = 1 / rate_per_year)
# 距离用解析几何从像元中心算得（不用 terra::distance），避免「同一 bug 验证自己」。

# ---- 独立 reference ---------------------------------------------------

# 解析距离(与栅格地图单位一致)，从 source 像元中心到每个像元中心。
ref_analytic_distance <- function(like, src_cell) {
  xy <- terra::xyFromCell(like, seq_len(terra::ncell(like)))
  s  <- terra::xyFromCell(like, src_cell)
  sqrt((xy[, 1] - s[1])^2 + (xy[, 2] - s[2])^2)
}

# 官方多年累计概率。rate_unit_per_year 的单位与距离一致（每步/每年）。
# 参数化：Gamma 的 rate 参数 = elapsed / (rate_unit_per_year * elapsed) = 1/rate_per_year。
ref_megasdm_prob <- function(like, src_cell, rate_unit_per_year, elapsed) {
  d <- ref_analytic_distance(like, src_cell)
  stats::pgamma(d, shape = elapsed, rate = 1 / rate_unit_per_year,
                lower.tail = FALSE)
}

# 合成栅格：101x101、每格 10 km（EPSG:3857，米）、中心单点源。
make_grid <- function(nx = 101L, res_m = 10000) {
  r <- terra::rast(nrows = nx, ncols = nx, xmin = 0, xmax = nx * res_m,
                   ymin = 0, ymax = nx * res_m, crs = "EPSG:3857")
  src_cell <- terra::cellFromRowCol(r, (nx + 1) %/% 2, (nx + 1) %/% 2)
  list(like = r, src_cell = src_cell)
}

# 便于构造输入的二值源栅格。
make_src <- function(like, src_cell) {
  s <- like; terra::values(s) <- 0; s[src_cell] <- 1; s
}

# ======================================================================
# Test 1 & 2：多年累计等价（elapsed=1 退化指数；20/50 为 Gamma）
# ======================================================================
test_that("elapsed=1: dispersal_series equals Exponential (Gamma shape=1)", {
  g <- make_grid(); like <- g$like
  suit <- like; terra::values(suit) <- 1
  src <- make_src(like, g$src_cell)

  for (rt_km in c(2, 12, 26.5)) {
    out <- suppressWarnings(dispersal_series(
      c(suit, suit), c(2000, 2001), source = src, rate_per_year = rt_km * 1000))
    pB <- terra::values(out$invadable[[1]], mat = FALSE)
    ref <- ref_megasdm_prob(like, g$src_cell, rt_km * 1000, 1)
    expect_lt(max(abs(pB - ref), na.rm = TRUE), 1e-10)
    # 显式确认 Gamma(shape=1) == Exponential
    d <- ref_analytic_distance(like, g$src_cell)
    expect_equal(stats::pgamma(d, shape = 1, rate = 1 / (rt_km * 1000), lower.tail = FALSE),
                 exp(-d / (rt_km * 1000)), tolerance = 1e-12)
  }
})

test_that("elapsed=20 and 50: multi-year Gamma equivalence (not scale*dt exponential)", {
  g <- make_grid(); like <- g$like
  suit <- like; terra::values(suit) <- 1
  src <- make_src(like, g$src_cell)

  for (rt_km in c(2, 12, 26.5)) for (el in c(20, 50)) {
    out <- suppressWarnings(dispersal_series(
      c(suit, suit), c(2000, 2000 + el), source = src, rate_per_year = rt_km * 1000))
    pB <- terra::values(out$invadable[[1]], mat = FALSE)
    ref <- ref_megasdm_prob(like, g$src_cell, rt_km * 1000, el)
    expect_lt(max(abs(pB - ref), na.rm = TRUE), 1e-10)
    # 且【必须不等于】错误的 scale*dt 指数近似（在远距离处差异显著）
    d <- ref_analytic_distance(like, g$src_cell)
    wrong <- exp(-d / (rt_km * 1000 * el))
    far <- d > 3 * rt_km * 1000 * el
    if (any(far)) expect_gt(max(abs(pB - wrong)[far], na.rm = TRUE), 1e-3)
  }
})

# ======================================================================
# Test 3：递推源（2050 约束结果作为 2070 的源）
# ======================================================================
test_that("recursive source propagation: 2070 uses 2050 constrained output", {
  g <- make_grid(); like <- g$like
  suit <- like; terra::values(suit) <- 1
  src <- make_src(like, g$src_cell)
  ss <- c(suit, suit, suit)

  out3 <- suppressWarnings(dispersal_series(ss, c(2000, 2050, 2070),
                                            source = src, rate_per_year = 12000))
  bin2050 <- out3$binary[[2]]; bin2070 <- out3$binary[[3]]

  # 手工两步：2070 的源 = 手工 2050 约束结果
  p2050 <- ref_megasdm_prob(like, g$src_cell, 12000, 50)
  m2050 <- (p2050 >= 0.5) * 1
  like2 <- like; terra::values(like2) <- m2050
  # 手工 2070：源是 m2050 的像元集合（可能多个），用 terra::distance 到这些像元。
  src2050 <- like2; terra::values(src2050)[terra::values(src2050) == 0] <- NA
  d2070 <- terra::values(terra::distance(src2050), mat = FALSE) / 1000  # km
  m2070 <- ((1 - stats::pgamma(d2070, shape = 20, rate = 1 / 12000)) >= 0.5) * 1
  m2070[is.na(m2070)] <- 0

  expect_equal(terra::values(bin2050, mat = FALSE), m2050)
  expect_equal(terra::values(bin2070, mat = FALSE), m2070)

  # 反例：从 2000 基线一步算 70 年 ≠ 递推结果
  p70 <- ref_megasdm_prob(like, g$src_cell, 12000, 70)
  wrong <- (p70 >= 0.5) * 1
  expect_false(identical(terra::values(bin2070, mat = FALSE), wrong))
})

# ======================================================================
# Test 4：距离单位
# ======================================================================
test_that("distance units: projected (m) and lonlat (km) routes", {
  # 投影：每格 10 km，正东 3 格 = 30 km。elapsed=1, rate=30 km(=30000 m) -> p=exp(-1)。
  g <- make_grid(); like <- g$like
  suit <- like; terra::values(suit) <- 1
  src <- make_src(like, g$src_cell)
  out <- suppressWarnings(dispersal_series(c(suit, suit), c(2000, 2001),
                                           source = src, rate_per_year = 30000))
  prob <- terra::values(out$invadable[[1]], mat = FALSE)
  sc <- terra::rowColFromCell(like, g$src_cell)
  east3 <- terra::cellFromRowCol(like, sc[1], sc[2] + 3)
  expect_equal(prob[east3], exp(-1), tolerance = 1e-6)

  # terra::distance 对投影栅格返回米：从源到 3 格外的解析值 30000 m。
  src_na <- src; terra::values(src_na)[terra::values(src_na) == 0] <- NA
  d3 <- terra::values(terra::distance(src_na), mat = FALSE)[east3]
  expect_equal(d3, 30000, tolerance = 1)
  expect_equal(terra::linearUnits(like), 1)   # EPSG:3857 线性单位 = 米

  # 经纬度：terra::distance 返回米，故 1 度纬度约 111 km。
  rll <- terra::rast(nrows = 21, ncols = 21, xmin = 0, xmax = 1, ymin = 0, ymax = 1,
                     crs = "EPSG:4326")
  srcll <- rll; terra::values(srcll) <- 0; srcll[11, 11] <- 1
  srcll_na <- srcll; terra::values(srcll_na)[terra::values(srcll_na) == 0] <- NA
  expect_true(terra::is.lonlat(rll))
  dll <- terra::values(terra::distance(srcll_na), mat = FALSE)
  expect_gt(max(dll, na.rm = TRUE), 50000)   # 米量级（若已是 km 会是小数值）
})

# ======================================================================
# Test 5：0.5 阈值边界（官方语义 >= 0.5）
# ======================================================================
test_that("binary threshold uses >= semantics matching megaSDM", {
  g <- make_grid(); like <- g$like
  src <- make_src(like, g$src_cell)
  # continuous 模式下，源像元 p=1、适宜度取 0.5 -> p*suit = 0.5 恰在边界。
  suit_half <- like; terra::values(suit_half) <- 0.5
  out <- suppressWarnings(dispersal_series(
    c(suit_half, suit_half), c(2000, 2001), source = src, rate_per_year = 30000,
    suitability_mode = "continuous"))
  v <- terra::values(out$binary[[2]], mat = FALSE)
  # 若用 ">" 而非 ">="，源像元的 0.5 会被排除；官方语义是 >=，故必须为 1。
  expect_equal(v[g$src_cell], 1)
})

# ======================================================================
# Test 6：binary suitability compatibility（默认模式 == 官方）
# ======================================================================
test_that("binary suitability mode reproduces megaSDM gate (p * binary_suit >= 0.5)", {
  g <- make_grid(); like <- g$like
  src <- make_src(like, g$src_cell)
  # 适宜度含 0.6 带（>=0.5 仍算适宜）与 1.0：binary 模式下二者都二值化为 1。
  v <- rep(1, terra::ncell(like))
  v[terra::values(terra::init(like, "col")) > 60] <- 0.6
  suit <- like; terra::values(suit) <- v

  out_bin <- suppressWarnings(dispersal_series(
    c(suit, suit), c(2000, 2050), source = src, rate_per_year = 12000,
    suitability_mode = "binary"))
  out_con <- suppressWarnings(dispersal_series(
    c(suit, suit), c(2000, 2050), source = src, rate_per_year = 12000,
    suitability_mode = "continuous"))

  # binary 模式 == 官方门（p >= 0.5，因为适宜度二值后为 1）
  p <- ref_megasdm_prob(like, g$src_cell, 12000, 50)
  expect_equal(terra::values(out_bin$binary[[2]], mat = FALSE), (p >= 0.5) * 1)

  # continuous 模式更严格：绝不比 binary 模式多占像元
  bB <- terra::values(out_bin$binary[[2]], mat = FALSE)
  bC <- terra::values(out_con$binary[[2]], mat = FALSE)
  expect_true(all(bC <= bB))
  expect_gt(sum(bB), sum(bC))   # 且确实更少（存在 0.5<=p<1/0.6 的像元）
})

# ======================================================================
# Test 7：continuous suitability 是扩展（不是 megaSDM 兼容）
# ======================================================================
test_that("continuous suitability mode is an extension, not megaSDM-equivalent", {
  g <- make_grid(); like <- g$like
  src <- make_src(like, g$src_cell)
  v <- rep(1, terra::ncell(like)); v[1:200] <- 0.6
  suit <- like; terra::values(suit) <- v

  ext <- suppressWarnings(dispersal_series(
    c(suit, suit), c(2000, 2050), source = src, rate_per_year = 12000,
    suitability_mode = "continuous"))
  ref_official <- (ref_megasdm_prob(like, g$src_cell, 12000, 50) >= 0.5) * 1
  expect_false(identical(terra::values(ext$binary[[2]], mat = FALSE), ref_official))
})

# ======================================================================
# 输入校验 / 收缩告警 / 统计表（保留）
# ======================================================================
test_that("dispersal_series validates its inputs", {
  g <- make_grid(); like <- g$like
  src <- make_src(like, g$src_cell)
  suit <- like; terra::values(suit) <- 1
  ss <- c(suit, suit)

  expect_error(dispersal_series(suit, 2000, source = src, rate_per_year = 1),
               "at least two")
  expect_error(dispersal_series(ss, c(2010, 2000), source = src, rate_per_year = 1),
               "increasing")
  expect_error(dispersal_series(ss, c(2000, 2010), source = src, rate_per_year = -1),
               "positive")
  expect_error(dispersal_series(ss, c(2000, 2010), rate_per_year = 1),
               "source.*threshold|threshold")
  expect_error(dispersal_series(ss, c(2000, 2010), source = src, rate_per_year = 12000,
                                suitability_mode = "bogus"))
})

test_that("dispersal_series warns when the population collapses", {
  g <- make_grid(); like <- g$like
  src <- make_src(like, g$src_cell)
  s1 <- like; terra::values(s1) <- 1
  s2 <- like; terra::values(s2) <- 0.1    # 低于二值阈值，无法存活

  expect_warning(dispersal_series(c(s1, s2), c(2000, 2010), source = src,
                                  rate_per_year = 12000), "collapsed")
})

test_that("stats table has the megaSDM dynamic columns", {
  g <- make_grid(); like <- g$like
  src <- make_src(like, g$src_cell)
  suit <- like; terra::values(suit) <- 1
  out <- suppressWarnings(dispersal_series(c(suit, suit, suit), c(2000, 2050, 2070),
                                           source = src, rate_per_year = 12000))
  expect_named(out$stats, c("year", "NumberCells", "CellChange", "T1notT2",
                            "T2notT1", "Overlap", "CentroidX", "CentroidY"))
  expect_equal(out$stats$CellChange[1], 0)
  expect_equal(out$stats$T1notT2[1], 0)
  expect_equal(out$stats$T2notT1[1], 0)
  expect_equal(out$stats$Overlap[1], out$stats$NumberCells[1])
})

test_that("annual specs project the same physical distances in metres and US survey feet", {
  for (crs in c("EPSG:3857", "EPSG:2263")) {
    r <- terra::rast(nrows = 3, ncols = 3, xmin = 1000000, xmax = 1003000,
                     ymin = 190000, ymax = 193000, crs = crs, vals = 1)
    src <- make_src(r, 5)
    km <- if (crs == "EPSG:3857") 1 else 1200 / 3937
    k <- dispersal_kernel_spec("gamma", annual_mean = 0.5, shape = 2)
    out <- dispersal_series(c(r, r), c(2000, 2002), src, kernel = k)
    expect_equal(as.vector(out$invadable)[6], pgamma(km, 4, rate = 4, lower.tail = FALSE))
    diag <- dispersal_diagnostics(src, r, spec = k, elapsed_years = 2,
                                  reach_probabilities = 0.75)
    expect_named(diag$fraction_reachable, "p75")
    expect_named(diag$reach_distance, "d75")
    expect_equal(diag$candidate_reach_probabilities,
                 as.vector(out$invadable)[-5], tolerance = 1e-6)
    expect_error(dispersal_series(c(r, r), c(0, 1), src, 2, kernel = k), "Omit")
  }
})

test_that("two-year FFT raster predictions agree with independent integration", {
  r <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3000, ymin = 0,
                   ymax = 3000, crs = "EPSG:3857", vals = 1)
  for (family in c("weibull", "log-normal")) {
    if (family == "weibull") {
      k <- dispersal_kernel_spec(family, annual_mean = 1, shape = 2)
      scale <- 1 / gamma(1.5)
      pdf <- function(x) dweibull(x, 2, scale)
      cdf <- function(x) pweibull(x, 2, scale)
    } else {
      k <- dispersal_kernel_spec(family, annual_mean = 1, sigma = 0.5)
      pdf <- function(x) dlnorm(x, -0.125, 0.5)
      cdf <- function(x) plnorm(x, -0.125, 0.5)
    }
    expected <- 1 - integrate(function(x) pdf(x) * cdf(1 - x), 0, 1)$value
    p <- constrain_dispersal(r, make_src(r, 5), kernel = k, elapsed_years = 2,
                             return_probability = TRUE)
    expect_equal(as.vector(p)[6], expected, tolerance = 1e-5)
    expect_error(constrain_dispersal(r, make_src(r, 5), kernel = k, elapsed_years = 1.5),
                 "whole number")
  }
})

test_that("immature residents persist, mature in years and restart after local loss", {
  # A-B-C lie 1 km apart. The baseline A disappears after colonizing B.
  r <- terra::rast(nrows = 1, ncols = 3, xmin = 0, xmax = 3000,
                   ymin = 0, ymax = 1000, crs = "EPSG:3857", vals = 1)
  src <- make_src(r, 1)
  later <- r
  terra::values(later) <- c(0, 1, 1)
  layers <- c(r, later, later, later, later)
  run <- function(m) dispersal_series(layers, 2000:2004, src, 1600, maturity_years = m)
  expect_equal(as.vector(run(0)$binary[[3]]), c(0, 1, 1))
  delayed <- run(2)
  expect_equal(delayed$stats$NumberCells, c(1, 1, 1, 1, 2))
  expect_equal(as.vector(delayed$binary[[4]]), c(0, 1, 0))
  # With a two-year middle interval, B is eligible at the start of the last step.
  jump <- dispersal_series(c(r, later, later, later), c(2000, 2001, 2003, 2004),
                           src, 1600, maturity_years = 2)
  expect_equal(jump$stats$NumberCells, c(1, 1, 1, 2))

  # A remains, B is lost and recolonized. B's original age must not carry over.
  gap <- make_src(r, 1)
  reset <- dispersal_series(c(r, r, gap, r, r, r, r), 0:6, src, 1600,
                            maturity_years = 2)
  expect_equal(reset$stats$NumberCells, c(1, 2, 1, 2, 2, 2, 3))
})

test_that("geographic directional distances are invariant to longitude origin", {
  for (west in c(0, 115)) {
    r <- terra::rast(nrows = 3, ncols = 3, xmin = west, xmax = west + 0.3,
                     ymin = 50, ymax = 50.3, crs = "EPSG:4326", vals = 1)
    p <- constrain_dispersal(r, make_src(r, 5), rate = 10, direction = 0,
                             anisotropy = 2, return_probability = TRUE)
    expect_equal(as.vector(p)[2], exp(-11.132 / 10), tolerance = 1e-10)
  }
})
