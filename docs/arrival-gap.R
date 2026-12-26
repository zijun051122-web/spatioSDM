# 从源码目录运行 Rscript --vanilla docs/arrival-gap.R [arrivalsforstats.csv]
# 原数据 https://doi.org/10.5061/dryad.dr7sqvb1k 。只打印表格，不写入文件。
# 独立重建所有折与评分，不运行 benchmark，不读其折外预测。
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1L] else "../analysis/moth_transition_screen/data/arrivalsforstats.csv"
source("R/arrival.R", encoding = "UTF-8")
d <- read.csv(path, stringsAsFactors = FALSE)
stopifnot(nrow(d) == 2029L, length(unique(d$latin)) == 54L, sum(d$didarr) == 192L,
          !anyDuplicated(d[c("latin", "OSGridref")]), length(unique(d$OSGridref)) == 66L)
cutoff <- ave(d$timetoevent, d$OSGridref, FUN = max)
stopifnot(all(cutoff[!d$didarr] == d$timetoevent[!d$didarr]),
          all(d$OSGridref %in% d$OSGridref[!d$didarr]))
u <- floor(d$x / 1e5)
v <- floor(d$y / 1e5)
key <- data.frame(row = seq_len(nrow(d)), station = d$OSGridref, species = d$latin,
                  km = d$min3dist / 1000, block = paste(u, v, sep = "/"),
                  fold = 1 + (u + 2 * v) %% 5, t = d$timetoevent)
features <- data.frame(distance = key$km, species = key$species,
                       height = d$elevnzonemean, relief = log(d$elevnzonevar))
names_geo <- c("height", "relief")
models <- c("dist_exponential", "dist_mixed", "spp_exponential", "spp_mixed",
            "geo_exponential", "geo_static", "geo_mixed")

# 旧单指数使用原来的 241 个尺度，直接按残差平方和选最小值。
Q <- exp(-outer(key$km, exp(seq(0, log(4000), length.out = 241)), "/"))
single <- function(train, test, w, y) {
  q <- Q[train, , drop = FALSE]
  b <- colSums(q^2 * w[train])
  a <- ifelse(b > 0, pmin(1, colSums(q * (w[train] * y[train])) / b), 0)
  j <- which.min(colSums(w[train] * (sweep(q, 2L, a, "*") - y[train])^2))
  Q[test, j] * a[j]
}

# 逐年强度可由相邻累计生存率的比值恢复。额外构造两种只回拨模型时钟的诊断。
late <- function(fit, forecast, nd) {
  stopifnot(all(forecast[, 20] < 1))
  H <- -log1p(-forecast)
  rate <- H[, 11:20] - H[, 10:19]
  p <- -expm1(-rowSums(rate))
  check <- (forecast[, 20] - forecast[, 10]) / (1 - forecast[, 10])
  slope <- unname(fit$coefficients["log_year"] / fit$dynamic$scale["log_year"])
  reset <- sweep(rate, 2L, ((1:10) / (11:20))^slope, "*")
  stopifnot(max(abs(p - check)) < 1e-12, all(rate >= 0))
  sp <- numeric(nrow(nd))
  if (length(fit$species)) {
    known <- nd$species %in% fit$species
    sp[known] <- fit$coefficients[paste0("species.", nd$species[known])]
  }
  list(pred = p, clock = -expm1(-rowSums(reset)), first = forecast[, 10],
       slope = slope, sp = unname(sp))
}

refit <- function(h, k) {
  train <- key$fold != k
  test <- !train
  stopifnot(!any(key$station[test] %in% key$station[train]))
  y <- as.numeric(d$didarr & key$t <= h)
  time <- pmin(h, key$t)
  # 对事件用检出年、其余用期限。提前停测仍进入似然，到期评分权重为零。
  G <- vapply(seq_len(h), function(t) mean(cutoff[train] >= t), numeric(1))
  w <- (key$t >= h | y == 1) / G[ifelse(y == 1, key$t, h)]
  z <- data.frame(key[test, ], y = y[test], w = w[test], old_single = single(train, test, w, y))
  f <- NULL
  if (h == 10L) {
    f <- z
    f$w <- 1
    f$y <- as.numeric(d$didarr[test] & key$t[test] > 10 & key$t[test] <= 20)
  }
  for (name in models) {
    layer <- sub("_.*", "", name)
    family <- sub(".*_", "", name)
    cov <- if (layer == "geo") names_geo else character()
    fields <- c("distance", if (layer != "dist") "species", cov)
    dat <- data.frame(time = time[train], event = y[train], features[train, fields, drop = FALSE])
    fit <- fit_arrival(dat, cov, model = family, annual_mean = 10, shape = 3,
                       penalty = 1, species_penalty = 1)
    nd <- features[test, fields, drop = FALSE]
    pred <- predict(fit, nd, horizon = seq_len(20L))
    z[[name]] <- pred[, h]
    if (h == 10L) {
      r <- late(fit, pred, nd)
      f[[name]] <- r$pred
      if (family == "mixed") {
        f[[paste0(layer, "_clock")]] <- r$clock
        f[[paste0(layer, "_repeat")]] <- r$first
      }
      if (name == "geo_mixed") {
        z$sp_factor <- exp(r$sp)
        f$slope <- r$slope
        f$sp_factor <- exp(r$sp)
        f$year_coef <- unname(fit$coefficients["reach.cumulative"])
      }
    }
  }
  if (h == 10L) f <- f[cutoff[test] >= 20 & z$y == 0, ]
  list(primary = z, forward = f)
}
r10 <- lapply(1:5, function(k) refit(10L, k))
r20 <- lapply(1:5, function(k) refit(20L, k))
join <- function(folds, name) {
  z <- do.call(rbind, lapply(folds, "[[", name))
  stopifnot(!anyDuplicated(z$row), all(is.finite(z$w)))
  z <- z[z$w > 0, ]
  z$w <- z$w / sum(z$w)
  z
}
z10 <- join(r10, "primary")
z20 <- join(r20, "primary")
fw <- join(r10, "forward")
tasks <- list(yr10 = z10, yr20 = z20, yr11_20 = fw)

# 到这里才用已归档的数字做自动核验。
scores <- read.csv("docs/arrival-scores.csv", stringsAsFactors = FALSE)
verify <- function(z, setting, h) {
  rows <- scores[scores$setting == setting & scores$horizon == h &
                   scores$model %in% c("old_single", models), ]
  probs <- as.matrix(z[rows$model])
  B <- colSums(z$w * (probs - z$y)^2)
  L <- -colSums(z$w * (z$y * log(pmax(probs, 1e-15)) +
                       (1 - z$y) * log(pmax(1 - probs, 1e-15))))
  err <- max(abs(B - rows$brier), abs(L - rows$log_loss))
  stopifnot(setequal(rows$model, c("old_single", models)), !anyDuplicated(rows$model),
            all(nrow(z) == rows$observed),
            all(sum(z$y) == rows$events), err < 1e-8)
  err
}
cat("Largest archive error\n")
print(max(verify(z10, "primary", 10), verify(z20, "primary", 20), verify(fw, "forward", 10)))

contrast <- function(z, base = "geo_exponential", alt = "geo_mixed") {
  b <- z[[base]]
  m <- z[[alt]]
  y <- z$y
  E <- function(x) sum(z$w * x)
  dm <- m - b
  cost <- E(dm^2)
  align <- 2 * E((y - b) * dm)
  D <- E((m - y)^2) - E((b - y)^2)
  bias <- (E(m) - E(y))^2 - (E(b) - E(y))^2
  spread <- E((m - E(m))^2) - E((b - E(b))^2)
  gain <- 2 * E((y - E(y)) * dm)
  stopifnot(abs(D - cost + align) < 1e-12, abs(D - bias - spread + gain) < 1e-12)
  c(base = E((b - y)^2), alt = E((m - y)^2), cost = cost, align = align, D = D,
    bias = bias, spread = spread, gain = gain)
}
by_step <- function(z, pairs) {
  ans <- do.call(rbind, lapply(pairs, function(p) contrast(z, p[1], p[2])))
  rownames(ans) <- vapply(pairs, paste, "", collapse = " -> ")
  ans
}
steps <- list(c("old_single", "geo_mixed"), c("geo_exponential", "geo_mixed"),
              c("geo_exponential", "geo_static"), c("geo_static", "geo_mixed"),
              c("old_single", "dist_exponential"), c("dist_exponential", "dist_mixed"),
              c("dist_mixed", "spp_mixed"), c("spp_mixed", "geo_mixed"),
              c("dist_exponential", "spp_exponential"), c("spp_exponential", "geo_exponential"),
              c("spp_exponential", "spp_mixed"))

# 分组均值各自归一化，损失贡献 D 使用全样本分母。drop 只扣除测试组，不重新拟合。
groups <- function(z, group, base = "geo_exponential", alt = "geo_mixed") {
  b <- z[[base]]
  m <- z[[alt]]
  D <- z$w * ((m - z$y)^2 - (b - z$y)^2)
  tab <- do.call(rbind, lapply(split(seq_len(nrow(z)), group, drop = TRUE), function(ii) {
    W <- sum(z$w[ii])
    avg <- function(x) sum(z$w[ii] * x[ii]) / W
    gap <- sum(D[ii])
    c(n = length(ii), events = sum(z$y[ii]), obs = avg(z$y), base = avg(b), alt = avg(m),
      eventD = sum(D[ii] * z$y[ii]), noneventD = sum(D[ii] * (1 - z$y[ii])), D = gap,
      drop = (sum(D) - gap) / (1 - W))
  }))
  stopifnot(abs(sum(tab[, "D"]) - sum(D)) < 1e-12)
  tab
}
show <- function(x) print(round(x, 9), digits = 9)
strata <- function(z, base) {
  keys <- list(km = cut(z$km, c(0, 50, 100, 200, 400, Inf), right = FALSE),
               first_year = ifelse(z$y == 0, "none", paste0("through_", 5 * ceiling(z$t / 5))),
               risk = cut(z$geo_mixed, c(0, .02, .05, .1, .2, 1.01), right = FALSE),
               fold = z$fold, station = z$station, species = z$species, block = z$block)
  for (k in names(keys)) {
    g <- groups(z, keys[[k]], base)
    cat(k, "groups", nrow(g), "favours mixed", sum(g[, "D"] < 0),
        "drop sign flips", sum(g[, "drop"] * sum(g[, "D"]) < 0), "\n")
    if (nrow(g) > 10) g <- g[order(g[, "D"])[c(1:3, nrow(g) - 2:0)], , drop = FALSE]
    show(g)
  }
}
for (name in names(tasks)) {
  z <- tasks[[name]]
  cat("\n", name, "n", nrow(z), "events", sum(z$y), "mean", sum(z$w * z$y), "\n")
  path <- by_step(z, steps)
  stopifnot(abs(sum(path[5:8, "D"]) - path[1, "D"]) < 1e-12,
            abs(sum(path[3:4, "D"]) - path[2, "D"]) < 1e-12)
  show(path)
  strata(z, "geo_exponential")
}
cat("\n11-20 vs old_single\n")
strata(fw, "old_single")
show(groups(fw, cut(fw$sp_factor, c(0, 1, 2, 3, Inf), right = FALSE), "old_single"))
show(unique(as.matrix(fw[c("fold", "slope", "year_coef")])))
report <- function(z, models) {
  t(vapply(models, function(model) {
    p <- z[[model]]
    c(rate = mean(p), expected = sum(p), B = mean((p - z$y)^2))
  }, numeric(3)))
}
show(report(fw, c("old_single", models, "dist_repeat", "dist_clock",
                  "spp_repeat", "spp_clock", "geo_repeat", "geo_clock")))
show(by_step(fw, list(c("old_single", "geo_repeat"), c("geo_repeat", "geo_clock"),
                      c("geo_clock", "geo_mixed"), c("geo_repeat", "geo_mixed"))))

# 距离组内的均值偏差、离散与协变，三项对全样本的贡献可直接相加。
band_parts <- function(z, base = "geo_exponential") {
  km <- cut(z$km, c(0, 50, 100, 200, 400, Inf), right = FALSE)
  tab <- do.call(rbind, lapply(split(z, km), function(g) {
    W <- sum(g$w)
    g$w <- g$w / W
    x <- W * contrast(g, base)
    c(x[c("bias", "spread", "gain")], within = unname(x["spread"] - x["gain"]), x["D"])
  }))
  stopifnot(abs(sum(tab[, "D"]) - contrast(z, base)["D"]) < 1e-12)
  tab
}
cat("\nBand decomposition\n")
for (name in names(tasks)) {
  cat(name, "mixed minus geo_exponential\n")
  show(band_parts(tasks[[name]]))
}
cat("yr11_20 mixed minus old_single\n")
show(band_parts(fw, "old_single"))
cat("\nTime effects by fold\n")
show(groups(fw, fw$fold, "geo_repeat"))
show(groups(fw, fw$fold, "geo_clock"))
cat("\nSpecies multiplier in the same 20-year station cohort\n")
early <- z10[cutoff[z10$row] >= 20, ]
early$w <- 1 / nrow(early)
stopifnot(setequal(early$row[early$y == 0], fw$row),
          all(early$sp_factor[match(fw$row, early$row)] == fw$sp_factor))
for (z in list(early, fw)) {
  cat("n", nrow(z), "observed", sum(z$y), "predicted", sum(z$geo_mixed), "\n")
  show(groups(z, cut(z$sp_factor, c(0, 1, 2, Inf), right = FALSE), "dist_mixed"))
  show(by_step(z, list(c("old_single", "geo_mixed"), c("dist_mixed", "spp_mixed"),
                      c("spp_mixed", "geo_mixed"))))
}
cat("\nStationary risk illustration for exp(u) >= 2\n")
initial <- early[early$sp_factor >= 2, ]
later <- fw[fw$sp_factor >= 2, ]
q <- initial$geo_mixed
v <- mean((q - mean(q))^2)
p2 <- sum(q * (1 - q)) / sum(1 - q)
stopifnot(abs(p2 - mean(q) + v / (1 - mean(q))) < 1e-12,
          setequal(initial$row[initial$y == 0], later$row))
show(c(p1 = mean(q), v = v, p2 = p2, actual_survivor_repeat = mean(later$geo_repeat),
       v_needed_if_exact = (mean(initial$y) - mean(later$y)) * (1 - mean(initial$y))))
cat("\nHigh risk and model changes\n")
for (g in list(fw$fold, fw$sp_factor >= 2)) {
  print(table(g, fw$geo_mixed >= .2))
}
for (p in list(c("dist_mixed", "spp_mixed"), c("spp_mixed", "geo_mixed"),
               c("geo_repeat", "geo_mixed"))) {
  cat(p, "\n")
  show(groups(fw, fw$geo_mixed >= .2, p[1], p[2]))
}

# 解释后十年两种评分方向相反的原因。分母均为整个风险集的记录数。
loss <- function(p, y) -ifelse(y == 1, log(pmax(p, 1e-15)), log(pmax(1 - p, 1e-15)))
log_gap <- loss(fw$geo_mixed, fw$y) - loss(fw$old_single, fw$y)
brier_gap <- (fw$geo_mixed - fw$y)^2 - (fw$old_single - fw$y)^2
loss_by <- function(g) {
  out <- rowsum(cbind(n = rep(1, nrow(fw)), event = fw$y, D = brier_gap / nrow(fw),
                       L = log_gap / nrow(fw)), g)
  stopifnot(abs(sum(out[, "L"]) - mean(log_gap)) < 1e-12)
  show(out)
}
cat("\n11-20 mixed minus old_single, by distance and event status\n")
loss_by(cut(fw$km, c(0, 50, 100, 200, 400, Inf), right = FALSE))
loss_by(fw$y)
loss_by(interaction(fw$km >= 100, fw$y))
