# 英国首次检出补充消融。冻结同一指数拟合，对比原 Erlang 和对数正态候选。
# Rscript --vanilla docs/adaptive-uk.R [arrivalsforstats.csv] [output.csv]
# https://doi.org/10.5061/dryad.dr7sqvb1k
args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args)) args[1] else "../analysis/moth_transition_screen/data/arrivalsforstats.csv"
out <- if (length(args) >= 2) args[2] else "docs/adaptive-uk.csv"
source("R/arrival.R", encoding = "UTF-8")
source("R/speed_kernel.R", encoding = "UTF-8")
d <- read.csv(path, stringsAsFactors = FALSE)
stopifnot(nrow(d) == 2029L, sum(d$didarr) == 192L, length(unique(d$latin)) == 54L,
          length(unique(d$OSGridref)) == 66L, !anyDuplicated(d[c("latin", "OSGridref")]))
schedule <- ave(d$timetoevent, d$OSGridref, FUN = max)
stopifnot(all(schedule[!d$didarr] == d$timetoevent[!d$didarr]),
          all(d$OSGridref %in% d$OSGridref[!d$didarr]))
u <- floor(d$x / 100000)
v <- floor(d$y / 100000)
fold <- 1 + (u + 2 * v) %% 5
block <- paste(u, v, sep = "/")
x <- data.frame(distance = d$min3dist / 1000, species = d$latin,
                height = d$elevnzonemean, relief = log(d$elevnzonevar))
basis <- .speed_basis()
stopifnot(identical(dim(basis$A), c(35L, 50L)), min(basis$A) >= 0,
          max(abs(colSums(basis$A) - 1)) < 1e-13,
          max(abs(drop(crossprod(basis$mu, basis$A)) - 1)) < 1e-13)

# 旧 Erlang 和本次候选共用同一个指数拟合。这里无个体距离，绝不调用
# fit_adaptive_kernel()。仅用合成中心检查对数正态分量公式。
source("R/adaptive_kernel.R", encoding = "UTF-8")
sdlog <- rep(c(.08, .16, .32, .64, 1.28), 7)
log_mu <- log(basis$mu) - sdlog^2 / 2
stopifnot(max(abs(exp(log_mu + sdlog^2 / 2) - basis$mu)) < 1e-13)
vertices <- function(z) {
  raw <- vapply(seq_along(basis$shape), function(j) {
    pgamma(z, basis$shape[j], scale = basis$mu[j] / basis$shape[j], lower.tail = FALSE)
  }, numeric(length(z)))
  ln <- vapply(seq_along(log_mu), function(j) {
    plnorm(z, meanlog = log_mu[j], sdlog = sdlog[j], lower.tail = FALSE)
  }, numeric(length(z)))
  # 1:50 为上一轮，51:101 为单指数及 50 个对数正态顶点。
  S <- cbind(raw %*% basis$A, exp(-z), ln %*% basis$A)
  stopifnot(max(abs(S[, 1] - S[, 51])) < 1e-13, min(S) >= 0, max(S) <= 1 + 1e-14)
  S
}
grid <- c(0, 10^seq(-4, 2, length.out = 151))
V <- vertices(grid)
erlang <- vapply(seq_along(basis$mu), function(j) {
  t <- grid * basis$shape[j] / basis$mu[j]
  exp(-t) * Reduce("+", lapply(seq_len(basis$shape[j]) - 1, function(i) t^i / factorial(i)))
}, numeric(length(grid)))
direct <- vapply(seq_len(50), function(j) {
  take <- which(basis$A[, j] > 0)
  h <- unique(sdlog[take])
  stopifnot(length(h) == 1)
  par <- list(bandwidth = h, center = basis$mu[take], weight = basis$A[take, j],
              zero = 0, positive = 1)
  .adaptive_survival(grid, par, 1)
}, numeric(length(grid)))
area <- vapply(seq_along(log_mu), function(j) integrate(function(z) {
  plnorm(z, log_mu[j], sdlog[j], lower.tail = FALSE)
}, 0, Inf, rel.tol = 1e-10)$value, numeric(1))
errors <- c(erlang = max(abs(erlang %*% basis$A - V[, 1:50])),
            lognormal = max(abs(direct - V[, 52:101])),
            means = max(abs(drop(crossprod(area, basis$A)) - 1)))
stopifnot(max(errors) < 1e-9)
print(errors)

# 每个训练折拟合旧单指数的幅度和尺度。后期任务重用同一十年概率。
old <- function(train, w, y) {
  L <- exp(seq(0, log(4000), length.out = 241))
  Q <- exp(-outer(x$distance[train], L, "/"))
  den <- colSums(w * Q^2)
  num <- colSums(w * y * Q)
  a <- ifelse(den > 0, pmin(1, num / den), 0)
  j <- which.min(a^2 * den - 2 * a * num)
  P <- a[j] * vertices(x$distance / L[j])
  list(P = P, scale = L[j], amplitude = a[j])
}

# 保持指数强度模型的所有参数不变。在 d=0 直接求累计强度 C，避免从小尾概率反推。
hazard <- function(train, y, time, h, geo) {
  cov <- if (geo) c("height", "relief") else character()
  nd <- x[c("distance", if (geo) "species", cov)]
  tr <- data.frame(nd[train, , drop = FALSE], event = y, time = time)
  fit <- fit_arrival(tr, cov, model = "exponential", penalty = 1, species_penalty = 1)
  cf <- fit$coefficients
  beta <- unname(cf["reach.linear"] / fit$static$scale["reach.linear"])
  stopifnot(is.finite(beta), beta > 0)
  eta0 <- rep(unname(cf[1] - beta * fit$static$center["reach.linear"]), nrow(x))
  if (geo) {
    for (v in cov) {
      a <- paste0("x.", v)
      eta0 <- eta0 + cf[a] * (nd[[v]] - fit$static$center[a]) / fit$static$scale[a]
    }
    i <- nd$species %in% fit$species
    eta0[i] <- eta0[i] + cf[paste0("species.", nd$species[i])]
  }
  annual <- exp(cf["log_year"] * (log(1:20) - fit$dynamic$center["log_year"]) /
                fit$dynamic$scale["log_year"])
  S <- vertices(beta * nd$distance)
  P <- -expm1(-exp(eta0) * sum(annual[seq_len(h)]) * S)
  full <- if (h == 10) -expm1(-exp(eta0) * sum(annual) * S) else P
  check <- predict(fit, nd, horizon = c(10, 20))
  stopifnot(max(abs(P[, 1] - check[, h / 10])) < 1e-12,
            max(abs(full[, 1] - check[, 2])) < 1e-12, all(full >= P))
  list(P = P, full = full, scale = 1 / beta, amplitude = NA_real_,
       survival10 = if (h == 10) exp(-exp(eta0) * sum(annual[1:10]) * S),
       next10 = if (h == 10) -expm1(-exp(eta0) * sum(annual[11:20]) * S))
}

# 调整后的线性项对应 Brier + lambda * 加权预测变化平方。
learn <- function(P, w, y) {
  stopifnot(abs(sum(w) - 1) < 1e-12, sum(y) > 0)
  G <- crossprod(P, w * P)
  b <- drop(crossprod(P, w * y))
  lambda <- 1 / sqrt(sum(y))
  fit <- .speed_simplex(G, (b + lambda * G[, 1]) / (1 + lambda), tol = 1e-9)
  a <- fit$w
  p <- drop(P %*% a)
  q <- P[, 1]
  gain <- sum(w * ((q - y)^2 - (p - y)^2))
  change <- sum(w * (p - q)^2)
  # 简单形一阶最优性，训练 Brier 改善至少 (1+2*lambda)*change 减去优化容差。
  gap <- (1 + lambda) * fit$gap
  vertex_means <- drop(crossprod(basis$mu, basis$A))
  if (length(a) == 51L) vertex_means <- c(1, vertex_means)
  stopifnot(min(a) >= 0, abs(sum(a) - 1) < 1e-12,
            length(a) == length(vertex_means), abs(sum(a * vertex_means) - 1) < 1e-12,
            gain + gap + 1e-12 >= (1 + 2 * lambda) * change)
  list(w = a, lambda = lambda, gain = gain, gap = gap, change = change)
}

run_fold <- function(k, h, model) {
  train <- fold != k
  test <- !train
  stopifnot(!any(d$OSGridref[train] %in% d$OSGridref[test]))
  y <- as.numeric(d$didarr & d$timetoevent <= h)
  G <- vapply(seq_len(h), function(t) mean(schedule[train] >= t), numeric(1))
  stopifnot(all(G > 0))
  w <- (y == 1 | d$timetoevent >= h) / G[ifelse(y == 1, d$timetoevent, h)]
  wt <- w[train] / sum(w[train])
  pred <- if (model == "old_single") old(train, wt, y[train]) else
    hazard(train, y[train], pmin(h, d$timetoevent[train]), h, model == "geo_exponential")
  parts <- list(erlang = 1:50, lognormal = 51:101)
  fit <- lapply(parts, function(ix) learn(pred$P[train, ix], wt, y[train]))
  get_probs <- function(P) {
    p <- vapply(names(parts), function(j) drop(P[, parts[[j]]] %*% fit[[j]]$w), numeric(nrow(P)))
    cbind(exponential = P[, 1], p)
  }
  p <- get_probs(pred$P[test, ])
  z <- data.frame(row = which(test), fold = k, block = block[test], y = y[test], w = w[test], p)
  late <- NULL
  if (h == 10) {
    late <- z
    if (model != "old_single") {
      F20 <- get_probs(pred$full[test, ])
      stopifnot(all(p < 1), all(F20 >= p))
      cond <- (F20 - p) / (1 - p)
      for (j in names(parts)) {
        ix <- parts[[j]]
        posterior <- sweep(pred$survival10[test, ix], 2, fit[[j]]$w, "*")
        chk <- rowSums(posterior * pred$next10[test, ix]) / rowSums(posterior)
        stopifnot(max(abs(chk - cond[, j])) < 1e-12)
      }
      late[colnames(cond)] <- as.data.frame(cond)
    }
    late$y <- as.numeric(d$didarr[test] & d$timetoevent[test] > 10 & d$timetoevent[test] <= 20)
    late$w <- 1
    late <- late[schedule[test] >= 20 & y[test] == 0, ]
  }
  audit <- do.call(rbind, lapply(names(parts), function(j) {
    opt <- fit[[j]]
    data.frame(model = model, candidate = j, h = h, fold = k, events = sum(y[train]),
      scale_km = pred$scale, amp = pred$amplitude, lambda = opt$lambda, train_gain = opt$gain,
      change = opt$change, gap = opt$gap, exponential_weight = opt$w[1],
      active = paste(which(opt$w > 0), collapse = "/"))
  }))
  list(primary = z, forward = late, audit = audit)
}
models <- c("old_single", "dist_exponential", "geo_exponential")
all_folds <- list()
for (h in c(10, 20)) for (model in models) {
  all_folds[[paste(h, model)]] <- lapply(1:5, run_fold, h = h, model = model)
}
audit <- do.call(rbind, lapply(all_folds, function(ff) do.call(rbind, lapply(ff, "[[", "audit"))))
print(audit, row.names = FALSE, digits = 6)

# 所有折外预测冻结后，才读取原分数校验基线。每一任务内各模型重用同一空间块抽样。
archive <- read.csv("docs/arrival-scores.csv")
old_archive <- read.csv("docs/kernel-uk.csv")
scores <- function(z, model, mode, h, draws) {
  p <- as.matrix(z[c("exponential", "erlang", "lognormal")])
  stopifnot(!anyDuplicated(z$row), all(is.finite(p)), min(p) >= 0, max(p) <= 1)
  W <- z$w / sum(z$w)
  B <- (p - z$y)^2
  L <- -z$y * log(pmax(p, 1e-15)) - (1 - z$y) * log(pmax(1 - p, 1e-15))
  b <- colSums(W * B)
  l <- colSums(W * L)
  prior <- archive[archive$setting == mode & archive$horizon == h & archive$model == model, ]
  prev <- old_archive[old_archive$setting == mode & old_archive$horizon == h &
                      old_archive$baseline == model, ]
  err <- max(abs(c(b[1] - prior$brier, l[1] - prior$log_loss, b[1] - prev$brier_exp,
                   l[1] - prev$log_exp, b[2] - prev$brier_speed, l[2] - prev$log_speed)))
  stopifnot(nrow(prior) == 1, nrow(prev) == 1, nrow(z) == prior$pairs,
            sum(z$w > 0) == prior$observed, sum(z$y) == prior$events, err < 1e-8)
  compare <- function(a, r) {
    D <- B[, a] - B[, r]
    dl <- L[, a] - L[, r]
    change <- sum(W * (p[, a] - p[, r])^2)
    align <- 2 * sum(W * (p[, a] - p[, r]) * (z$y - p[, r]))
    stopifnot(abs(change - align - (b[a] - b[r])) < 1e-12)
    boot <- crossprod(draws, rowsum(cbind(W, W * D, W * dl), z$block))
    lohi <- function(j) quantile(boot[, j] / boot[, 1], c(.025, .975), na.rm = TRUE, names = FALSE)
    out <- c(delta_brier = sum(W * D), improvement_pct = -100 * sum(W * D) / unname(b[r]),
       lo = lohi(2)[1], hi = lohi(2)[2], fold_wins = sum(rowsum(W * D, z$fold) < 0),
       delta_log = sum(W * dl), log_lo = lohi(3)[1], log_hi = lohi(3)[2], cost = change,
       alignment = align, event_delta = sum(W * D * z$y), nonevent_delta = sum(W * D * (1 - z$y)))
    if (a == 3 && r == 1) {
      cat(mode, h, model, "fold and distance contributions\n")
      print(t(rowsum(W * D, z$fold)), digits = 5)
      print(t(rowsum(W * D, cut(x$distance[z$row], c(0, 50, 100, 200, 400, Inf),
                                right = FALSE))), digits = 5)
    }
    out
  }
  # 与旧表的 12 项对照统计量逐一核验，包括同种子、同空间块抽样区间。
  old_stats <- compare(2, 1)
  old_error <- max(abs(old_stats - unlist(prev[1, names(old_stats)], use.names = FALSE)))
  stopifnot(old_error < 1e-8)
  vs_exp <- compare(3, 1)
  vs_erlang <- compare(3, 2)
  names(vs_erlang) <- paste0("vs_erlang_", names(vs_erlang))
  data.frame(setting = mode, horizon = h, baseline = model, pairs = nrow(z),
    observed = sum(z$w > 0), events = sum(z$y), brier_exp = b[1], brier_erlang = b[2],
    brier_lognormal = b[3], log_exp = l[1], log_erlang = l[2], log_lognormal = l[3],
    as.list(vs_exp), as.list(vs_erlang), obs_rate = sum(W * z$y), mean_exp = sum(W * p[, 1]),
    mean_erlang = sum(W * p[, 2]), mean_lognormal = sum(W * p[, 3]),
    archive_error = err, old_stats_error = old_error, row.names = NULL)
}

set.seed(20261227)
results <- list()
for (task in c("primary10", "primary20", "forward10")) {
  h <- as.numeric(sub("[a-z]+", "", task))
  mode <- sub("[0-9]+", "", task)
  for (model in models) {
    z <- do.call(rbind, lapply(all_folds[[paste(h, model)]], "[[", mode))
    if (model == models[1]) {
      rows <- z$row
      nb <- length(unique(z$block))
      draws <- rmultinom(4000L, nb, rep(1, nb))
    }
    stopifnot(identical(rows, z$row))
    results[[paste(task, model)]] <- scores(z, model, mode, h, draws)
  }
}
tab <- do.call(rbind, results)
write.csv(tab, out, row.names = FALSE)
print(tab, digits = 7, row.names = FALSE)
