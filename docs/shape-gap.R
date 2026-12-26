# 八个生物来源的折外 CRPS 拆解与瑞典时间外推诊断。
# 在源码目录运行 Rscript --vanilla docs/shape-gap.R [瑞典原始 xlsx]
# 只读取上一轮归档，使用原拟合、分组、权重及公开资料校验码。
source("docs/kernel-evaluation.R", encoding = "UTF-8")
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "../analysis/metrioptera/data/Roeselii_invasion_data.xlsx"
events <- subset(kernel_events(), dataset != "cork")
stopifnot(nrow(events) == 4028L, length(unique(events$dataset)) == 8L)
ref <- read.csv("docs/kernel-folds.csv", stringsAsFactors = FALSE)
contrasts <- c("exponential", "gamma", "lognormal")
score <- function(f, y) mean(y - 2 * f$M(y) + f$c0)
laws <- function(x) {
  z <- x / mean(x)
  list(speed = mix_law(fit_speed_kernel(x)$parameters), exponential = law("exponential", 1),
       gamma = profile_law("gamma", z), lognormal = profile_law("lognormal", z))
}
integral <- function(f, a = 0, b = Inf) {
  if (a == b) return(0)
  integrate(f, a, b, rel.tol = 5e-10, abs.tol = 2e-12, subdivisions = 500L)$value
}
# M(z) = integral_0^z S(u) du。用原函数在每个测试观测处截断，
# 经验阶梯函数乘 S 的积分精确求和，余下连续项自适应求积到无穷远。
band_score <- function(p, b, y, cuts) {
  D <- function(t) p$S(t) - b$S(t)
  M <- function(t) p$M(t) - b$M(t)
  do.call(rbind, lapply(seq_len(4), function(j) {
    lo <- cuts[j]
    hi <- cuts[j + 1]
    cost <- integral(function(t) D(t)^2, lo, hi)
    em <- mean(M(pmax(lo, pmin(y, hi)))) - M(lo)
    align <- 2 * (em - integral(function(t) b$S(t) * D(t), lo, hi))
    c(cost = cost, align = align, gain = align - cost)
  }))
}

# 以各自训练均值为距离单位拟合。归档只用于独立核验。
one_fold <- function(z, take, mode, id) {
  keep <- !take & !z$group %in% z$group[take]
  stopifnot(!any(z$group[keep] %in% z$group[take]), sum(keep) > 1, sum(take) > 0)
  train <- z$distance[keep]
  r <- mean(train)
  x <- train / r
  y <- z$distance[take] / r
  fs <- laws(train)
  ps <- vapply(fs, score, numeric(1), y = y)
  a <- ref[ref$mode == mode & ref$series == z$series[1] & ref$fold == id, ]
  a <- a[match(names(fs), a$model), ]
  err <- max(abs(ps * r - a$crps))
  stopifnot(all(a$train == length(x)), all(a$test == length(y)),
            max(abs(a$training_mean_km / r - 1)) < 1e-10, err < 1e-8 * r)
  cuts <- c(0, quantile(x, c(.1, .5, .9), type = 1, names = FALSE), Inf)
  out <- lapply(contrasts, function(k) {
    mat <- band_score(fs$speed, fs[[k]], y, cuts)
    check <- abs(sum(mat[, "gain"]) - (ps[k] - ps["speed"]))
    stopifnot(check < 1e-8)
    data.frame(mode = mode, dataset = z$dataset[1], series = z$series[1], fold = id,
               baseline = k, train = length(x), test = length(y), scale_km = r,
               band = c("q00_10", "q10_50", "q50_90", "q90_up"),
               from_km = head(cuts, 4) * r, to_km = tail(cuts, 4) * r,
               baseline_crps_km = unname(r * ps[k]), speed_crps_km = unname(r * ps["speed"]),
               cost_km = r * mat[, "cost"], alignment_km = r * mat[, "align"],
               gain_km = r * mat[, "gain"], check = unname(check), archive_error_km = err)
  })
  list(fs = fs, x = x, y = y, r = r, scores = ps, band = do.call(rbind, out))
}

# 固定一个序列的全部折外分布。把折间共同差异与变动部分严格分开。
# 各折先按训练均值标准化。折权重 n_test * r 对应原始 km 的 CRPS。
variation <- function(folds, k) {
  w <- vapply(folds, function(f) length(f$y) * f$r, numeric(1))
  w <- w / sum(w)
  avg <- function(fun) sum(w * vapply(folds, fun, numeric(1)))
  p <- lapply(folds, function(f) f$fs$speed)
  b <- lapply(folds, function(f) f$fs[[k]])
  # 先平均标准化曲线，再与各自折的二阶矩比较。
  barS <- function(fs, t) Reduce("+", Map(function(f, a) a * f$S(t), fs, w))
  barD <- function(t) barS(p, t) - barS(b, t)
  vp <- avg(function(f) f$fs$speed$c0) - integral(function(t) barS(p, t)^2)
  vb <- avg(function(f) f$fs[[k]]$c0) - integral(function(t) barS(b, t)^2)
  mean_cost <- integral(function(t) barD(t)^2)
  total_cost <- avg(function(f) sum(f$band$cost_km[f$band$baseline == k]) / f$r)
  total <- avg(function(f) f$scores[k] - f$scores["speed"])
  den <- avg(function(f) f$scores[k])
  # ∑_i∑_j w_i w_j E_{Y_i}[M_{p_j}(Y_i)-M_{b_j}(Y_i)] = <Ybar,Dbar>。
  ebar <- avg(function(f) avg(function(g)
    mean(g$fs$speed$M(f$y) - g$fs[[k]]$M(f$y))))
  mean_align <- 2 * (ebar - integral(function(t) barS(b, t) * barD(t)))
  mean_gain <- mean_align - mean_cost
  var_cost <- total_cost - mean_cost
  var_gain <- total - mean_gain
  # 独立计算 2*Cov(Y,D)，核查另一种方差分解。
  cov2 <- 2 * (avg(function(f) mean(f$fs$speed$M(f$y) - f$fs[[k]]$M(f$y))) - ebar)
  stopifnot(min(vp, vb, var_cost) > -1e-8, abs(var_gain - (vb - vp + cov2)) < 1e-8)
  # 训练表现仅用于诊断。用同一组折权重、同一测试 CRPS 分母，保持绝对差可以比较。
  apparent <- avg(function(f) score(f$fs[[k]], f$x) - score(f$fs$speed, f$x))
  vals <- c(gain = total, cost = total_cost, align = total_cost + total, common_gain = mean_gain,
            varying_gain = var_gain, common_cost = mean_cost, varying_cost = var_cost,
            var_speed = vp, var_base = vb, cov2 = cov2, train_contrast = apparent)
  # 跨基线比较 L² 距离时统一使用同一序列的指数 CRPS 分母。
  den_exp <- avg(function(f) f$scores["exponential"])
  c(100 * vals / den, cost_exp_denom = 100 * total_cost / den_exp)
}

analyse <- function(z) {
  g <- match(z$group, sort(unique(z$group), method = "radix"))
  f <- 1 + (g - 1) %% min(5, max(g))
  group <- lapply(sort(unique(f)), function(i) one_fold(z, f == i, "group", i))
  features <- do.call(rbind, lapply(contrasts, function(k)
    data.frame(dataset = z$dataset[1], series = z$series[1], baseline = k,
               as.list(variation(group, k)), check.names = FALSE)))
  all <- group
  if (!all(is.na(z$year))) {
    yrs <- sort(unique(z$year))
    test <- z$year > yrs[floor(2 * length(yrs) / 3)]
    all <- c(group, list(one_fold(z, test, "later", 1)))
  }
  list(info = features, bands = do.call(rbind, lapply(all, "[[", "band")))
}
parts <- lapply(split(events, events$series), analyse)
bands <- do.call(rbind, lapply(parts, "[[", "bands"))
info <- do.call(rbind, lapply(parts, "[[", "info"))
fields <- setdiff(names(info), c("dataset", "series", "baseline"))
# 每个序列分母只计一次各折的整段 CRPS。各分段贡献在这里相加后等于原相对改善。
per_series <- do.call(rbind, lapply(split(bands, combo(bands, c("series", "baseline", "mode"))), function(z) {
  use <- !duplicated(z$fold)
  den <- sum(z$test[use] * z$baseline_crps_km[use])
  v <- rowsum(z$test * as.matrix(z[c("cost_km", "alignment_km", "gain_km")]), z$band)
  data.frame(dataset = z$dataset[1], series = z$series[1], baseline = z$baseline[1],
             mode = z$mode[1], band = rownames(v), cost = 100 * v[, 1] / den,
             align = 100 * v[, 2] / den, gain = 100 * v[, 3] / den, row.names = NULL)
}))
bands_source <- aggregate(cbind(cost, align, gain) ~ dataset + baseline + mode + band, per_series, mean)
bands_total <- aggregate(cbind(cost, align, gain) ~ baseline + mode + band, bands_source, mean)
totals <- aggregate(cbind(cost, align, gain) ~ baseline + mode, bands_total, sum)
by_source <- aggregate(cbind(cost, align, gain) ~ dataset + baseline + mode, bands_source, sum)
by_source$leave1 <- ave(by_source$gain, by_source$baseline, by_source$mode,
                         FUN = function(x) (sum(x) - x) / (length(x) - 1))
v_source <- aggregate(info[fields], info[c("dataset", "baseline")], mean)
v_total <- aggregate(v_source[fields], v_source["baseline"], mean)
prev <- read.csv("docs/kernel-by_source.csv")
check_all <- merge(by_source, prev, by.x = c("dataset", "baseline", "mode"),
                   by.y = c("dataset", "model", "mode"))
check_v <- merge(subset(by_source, mode == "group"), v_source, by = c("dataset", "baseline"))
stopifnot(nrow(check_all) == 42, nrow(check_v) == 24,
          max(abs(check_all$gain - 100 * check_all$relative_to_speed)) < 1e-6,
          max(abs(check_v$gain.x - check_v$gain.y)) < 1e-6)
print(with(subset(bands, baseline == "gamma" & band == "q00_10"),
           tapply(test, mode, function(v) c(folds = length(v), obs = sum(v)))))
write.csv(bands, "docs/shape-gap-folds.csv", row.names = FALSE)
write.csv(v_source, "docs/shape-gap-sources.csv", row.names = FALSE)
cat("Scores in percentage points. Max archive error in km", max(bands$archive_error_km),
    "max normalized integration error", max(bands$check), "\n")
print(totals, row.names = FALSE, digits = 7)
print(bands_total, row.names = FALSE, digits = 6)
print(by_source, row.names = FALSE, digits = 5)
print(v_total, row.names = FALSE, digits = 6)
print(v_source, row.names = FALSE, digits = 5)
print(subset(info, dataset == "red_squirrel"), row.names = FALSE, digits = 5)

# 瑞典后期距离。第一列尺度对应原外推，后两种尺度使用测试标签，只作事后诊断。
s <- as.data.frame(readxl::read_excel(path, sheet = "Data for all years"))
x <- s[s[[1]] %in% 1989:1990, 3] / 1000
y <- s[s[[1]] %in% 2008:2010, 3] / 1000
stopifnot(length(x) == 108, length(y) == 233)
sweden <- function(x, y, t0, t1) {
  fs <- laws(x)
  m0 <- mean(x) * t1 / t0
  m1 <- mean(y)
  floor_crps <- score(empirical(y), y)
  stopifnot(abs(floor_crps - mean(abs(outer(y, y, "-"))) / 2) < 1e-10)
  cat("Sweden: n", length(x), length(y), "mean", mean(x), mean(y),
      "projected", m0, "ratio", m1 / mean(x), "empirical CRPS", floor_crps, "\n")
  print(rbind(early = quantile(x / mean(x), c(.1,.5,.9), type = 1),
              late = quantile(y / mean(y), c(.1,.5,.9), type = 1)))
  tab <- t(vapply(fs, function(f) {
    R <- function(m) m * score(f, y / m)
    grad <- function(m) f$c0 - 2 * mean(f$M(y / m) - (y / m) * f$S(y / m))
    bracket <- range(y[y > 0]) * c(1e-4, 1e4)
    stopifnot(grad(bracket[1]) < 0, grad(bracket[2]) > 0)
    best <- uniroot(grad, bracket, tol = 1e-11)$root
    h <- 1e-4
    numeric_grad <- (R(m0 + h) - R(m0 - h)) / (2 * h)
    # 完整经验分布各跳点分隔积分，独立核查两个固定尺度及最优尺度。
    direct <- function(m) {
      cuts <- sort(unique(c(0, y, Inf)))
      sum(vapply(seq_len(length(cuts) - 1L), function(j) {
        prob <- mean(y > cuts[j])
        integral(function(t) (f$S(t / m) - prob)^2, cuts[j], cuts[j + 1L])
      }, numeric(1))) + floor_crps
    }
    stopifnot(abs(grad(best)) < 1e-8, R(best) <= min(R(m0), R(m1)) + 1e-9,
              abs(numeric_grad - grad(m0)) < 1e-7,
              max(abs(vapply(c(m0, m1, best), function(m) direct(m) - R(m), numeric(1)))) < 1e-8)
    c(forecast = R(m0), test_mean = R(m1), oracle_scale = best,
      oracle_score = R(best), cost_of_scale = R(m0) - R(best),
      tail25 = f$S(25 / m1), tail50 = f$S(50 / m1), tail75 = f$S(75 / m1))
  }, numeric(8)))
  print(tab, digits = 8)
  print(colMeans(outer(y, c(25, 50, 75), ">")))
  invisible(tab)
}
sw <- sweden(x, y, 10, 30)
stopifnot(abs(sw["speed", "forecast"] - 17.29137) < 5.1e-6,
          abs(sw["exponential", "forecast"] - 17.27925) < 5.1e-6)
sweden(x, y, 9, 29)
sweden(x[x > 0], y[y > 0], 10, 30)

# 英国是二元首次检出，直接复核归档分数，不重新训练，不与距离样本合并。
uk <- subset(read.csv("docs/kernel-uk.csv"), baseline %in% c("geo_exponential", "dist_exponential"))
stopifnot(nrow(uk) == 6L,
          max(abs(uk$delta_brier - uk$cost + uk$alignment)) < 1e-12,
          max(abs(uk$delta_brier - uk$event_delta - uk$nonevent_delta)) < 1e-12)
uk$mean_align <- with(uk, 2 * (obs_rate - mean_exp) * (mean_speed - mean_exp))
uk$centered_align <- uk$alignment - uk$mean_align
uk$mean_cost <- (uk$mean_speed - uk$mean_exp)^2
uk$centered_cost <- uk$cost - uk$mean_cost
uk$bias_delta <- with(uk, (mean_speed - obs_rate)^2 - (mean_exp - obs_rate)^2)
uk$within_delta <- uk$centered_cost - uk$centered_align
stopifnot(all(uk$centered_cost >= 0),
          max(abs(uk$delta_brier - uk$bias_delta - uk$within_delta)) < 1e-12)
cat("UK, differences in millionths of Brier (positive = worse)\n")
uk_cols <- c("event_delta", "nonevent_delta", "cost", "alignment", "mean_align",
             "centered_align", "bias_delta", "within_delta", "delta_brier")
print(cbind(uk[c("setting", "horizon", "baseline")], round(1e6 * uk[uk_cols], 4)), row.names = FALSE)
