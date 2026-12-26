# 英国蛾类初检基线的独立复算，按 100 km 空间块分折。
# 数据与原研究见 https://doi.org/10.5061/dryad.dr7sqvb1k 和 https://doi.org/10.1111/gcb.16220
# 在包根目录运行 Rscript --vanilla docs/moth-error-audit.R [arrivalsforstats.csv]
# 仅依赖 base R 与 stats。脚本不读取原模型输出，不写出原始数据。
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "../analysis/moth_transition_screen/data/arrivalsforstats.csv"
d <- read.csv(path, stringsAsFactors = FALSE)
stopifnot(nrow(d) == 2029L, sum(d$didarr) == 192L,
          length(unique(d$latin)) == 54L, length(unique(d$OSGridref)) == 66L,
          !anyDuplicated(d[c("latin", "OSGridref")]), all(d$min3dist > 0))
km <- d$min3dist / 1000
u <- floor(d$x / 100000)
v <- floor(d$y / 100000)
block <- paste(u, v, sep = "/")
fold <- 1 + (u + 2 * v) %% 5
stopifnot(length(unique(block)) == 28L)
band <- cut(km, breaks = c(0, 50, 100, 200, 400, Inf), right = FALSE)
# 同一站点所有未检出记录给出相同的监测终年。按物种与站点组合估计观测概率。
last <- ave(d$timetoevent, d$OSGridref, FUN = max)
stopifnot(all(last[!d$didarr] == d$timetoevent[!d$didarr]),
          all(unique(d$OSGridref) %in% d$OSGridref[!d$didarr]))

# 模拟原文中同一范围的搜索。独立用 Poisson 分布核对年度指数和的 Gamma 生存函数。
scales <- exp(seq(0, log(4000), length.out = 241L))
ratio <- outer(km, scales, "/")
single <- exp(-ratio)
fit_grid <- function(Q, train, test, w, y) {
  q <- Q[train, , drop = FALSE]
  den <- colSums(w[train] * q^2)
  num <- colSums((w[train] * y[train]) * q)
  a <- ifelse(den > 0, pmin(1, num / den), 0)
  j <- which.min(colSums(w[train] * (sweep(q, 2L, a, "*") - y[train])^2))
  list(pred = a[j] * Q[test, j], a = a[j], L_km = scales[j])
}

audit <- function(h, annual, keep = rep(TRUE, nrow(d))) {
  y <- as.numeric(d$didarr & d$timetoevent <= h)
  known <- y == 1 | d$timetoevent >= h
  required <- ifelse(y == 1, d$timetoevent, h)
  w <- s <- a <- numeric(nrow(d))
  pars <- vector("list", 5)
  for (k in 1:5) {
    train <- keep & fold != k
    test <- keep & fold == k
    stopifnot(!any(d$OSGridref[test] %in% d$OSGridref[train]))
    G <- vapply(seq_len(h), function(t) mean(last[train] >= t), numeric(1))
    stopifnot(min(G) > 0)
    weights <- known / G[required]
    w[test] <- weights[test]
    fs <- fit_grid(single, train, test, weights, y)
    fa <- fit_grid(annual, train, test, weights, y)
    s[test] <- fs$pred
    a[test] <- fa$pred
    pars[[k]] <- data.frame(fold = k, single_L = fs$L_km, single_a = fs$a,
                            annual_L = fa$L_km, annual_a = fa$a)
  }
  stopifnot(all((w > 0) == (keep & known)), all(s >= 0 & s <= 1), all(a >= 0 & a <= 1))
  W <- w / sum(w)
  D <- W * ((a - y)^2 - (s - y)^2)
  stopifnot(max(abs(D - W * (a - s) * (a + s - 2 * y))) < 1e-15)
  list(y = y, W = W, s = s, a = a, D = D, params = do.call(rbind, pars),
       score = c(single = sum(W * (s - y)^2), annual = sum(W * (a - y)^2)))
}

# 分组的 D 是相对于全样本的加性贡献。drop 是只删测试贡献、保留原训练拟合的剩余差值。
partition_loss <- function(z, group) {
  groups <- split(which(z$W > 0), group[z$W > 0], drop = TRUE)
  report <- do.call(rbind, lapply(groups, function(ii) {
    w <- z$W[ii]
    total <- sum(w)
    avg <- function(x) sum(w * x[ii]) / total
    gap <- sum(z$D[ii])
    data.frame(n = length(ii), event = sum(z$y[ii]), weight = total,
               observed = avg(z$y), single = avg(z$s), annual = avg(z$a),
               d_event = sum(z$D[ii] * z$y[ii]), d_nonevent = sum(z$D[ii] * (1 - z$y[ii])),
               D = gap, drop = (sum(z$D) - gap) / (1 - total))
  }))
  stopifnot(abs(sum(report$D) - sum(z$D)) < 1e-12)
  report
}

# 组内损失差的严格分解。各列以全样本为分母，可直接相加。
decompose_band <- function(z) {
  groups <- split(which(z$W > 0), band[z$W > 0])
  tab <- do.call(rbind, lapply(groups, function(ii) {
    wt <- z$W[ii]
    center <- function(x) x - weighted.mean(x, wt)
    s <- z$s[ii]
    a <- z$a[ii]
    y <- z$y[ii]
    bias <- function(x) weighted.mean(x - y, wt)^2
    # 进一步分离预测的折内变异与折间变异。折间变异也会受测试距离构成影响。
    within <- function(x) {
      left <- split(seq_along(x), fold[ii])
      sum(vapply(left, function(j) sum(wt[j] * (x[j] - weighted.mean(x[j], wt[j]))^2),
                 numeric(1)))
    }
    dispersion <- sum(wt * (center(a)^2 - center(s)^2))
    within_fold <- within(a) - within(s)
    data.frame(bias = sum(wt) * (bias(a) - bias(s)),
               within_fold = within_fold, between_fold = dispersion - within_fold,
               covariance_term = -2 * sum(wt * center(y) * (center(a) - center(s))),
               D = sum(z$D[ii]))
  }))
  stopifnot(max(abs(rowSums(tab[, 1:4]) - tab$D)) < 1e-12)
  tab
}

for (h in c(10L, 20L)) {
  annual <- matrix(ppois(h - 1, h * as.vector(ratio)), nrow(d))
  z <- audit(h, annual)
  ref <- if (h == 10L) c(.036319, .036567) else c(.079030, .081657)
  stopifnot(max(abs(z$score - ref)) < 5e-7)
  cat("\nHorizon", h, "\n")
  print(c(z$score, gap = sum(z$D), n = sum(z$W > 0)), digits = 11)
  print(round(z$params, 6), row.names = FALSE)
  print(round(partition_loss(z, z$y), 9))
  print(round(partition_loss(z, band), 9))
  print(round(partition_loss(z, fold), 9))
  cat("Share [50, 200) km", sum(z$D[km >= 50 & km < 200]) / sum(z$D), "\n")
  print(round(decompose_band(z), 9))
  # 固定距离下五条在训练折拟合的曲线之间的变动，不受测试样本距离分布影响。
  at_km <- c(25, 50, 75, 100, 125, 150, 200)
  profiles <- t(vapply(at_km, function(x) with(z$params, {
    s <- single_a * exp(-x / single_L)
    a <- annual_a * ppois(h - 1, x * h / annual_L)
    c(single_min = min(s), single_max = max(s), single_sd = sd(s),
      annual_min = min(a), annual_max = max(a), annual_sd = sd(a))
  }), numeric(6)))
  print(round(cbind(at_km, profiles), 7))
  groups <- list(species = d$latin, station = d$OSGridref, block = block)
  for (label in names(groups)) {
    group <- groups[[label]]
    p <- partition_loss(z, group)
    cat(label, nrow(p), "annual worse", sum(p$D > 0), "annual better", sum(p$D < 0),
        "drop range", range(p$drop), "reversals", sum(p$drop < 0), "\n")
    o <- order(p$D)
    print(round(p[c(head(o, 3), tail(o, 3)), c("n", "event", "D", "drop")], 9))
  }
  # 依次彻底删去一个空间块，重新估计所有训练折权重、曲线参数，并重新评估。
  # 删除敏感性分析，不用重叠训练折作为独立重复估计显著性。
  deleted <- vapply(unique(block), function(b) {
    sum(audit(h, annual, keep = block != b)$D)
  }, numeric(1))
  cat("Block deletion and refit range", range(deleted), "reversals", sum(deleted < 0), "\n")
  print(round(sort(deleted), 9))
  important <- block == names(which.min(deleted))
  cat("Largest reduction upon deletion: stations, follow-up, scored counts, events\n")
  print(aggregate(cbind(n = 1 + 0 * last, known = z$W > 0, event = z$y)[important, , drop = FALSE],
                  by = list(station = d$OSGridref[important], final = last[important]), FUN = sum))
  # 只评估有完整监测计划的站。另以同一子集重新拟合，对应不同的目标总体。
  full <- last >= h
  q <- audit(h, annual, keep = full)
  cat("Full station schedules", length(unique(d$OSGridref[full])), "pairs", sum(full),
      "events", sum(z$y[full]), "\n")
  print(rbind(heldout_only = c(single = mean((z$s[full] - z$y[full])^2),
                               annual = mean((z$a[full] - z$y[full])^2)),
              refit = q$score), digits = 10)
  cat("Peak log-scale slope (unit amplitude):", h * dpois(h - 1, h), "\n")
}
