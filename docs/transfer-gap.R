# 原 8 项与新增 9 项研究的同口径复查。源目录运行 Rscript --vanilla docs/transfer-gap.R
# 复用归档的自适应带宽，按训练观测直接重建核，保留真实零点质量。
source("docs/adaptive-robust.R", encoding = "UTF-8")
new <- subset(new_events(), panel == "new")
legacy <- subset(kernel_events(), dataset != "cork")
legacy$panel <- "previous"
new$year <- suppressWarnings(as.numeric(as.character(new$group)))
fields <- c("panel", "dataset", "series", "group", "distance", "year")
data <- rbind(new[fields], legacy[fields])
arch <- subset(read.csv("docs/adaptive-folds.csv", stringsAsFactors = FALSE),
               panel %in% c("new", "previous") & model %in% c("adaptive", "zero_gamma", "gamma"))

# 用训练距离、归档所选 h 重建 lognormal 平滑生存曲线。权重含重复值，零质量单列。
recover <- function(x, h) {
  center <- sort(unique(x[x > 0]))
  par <- list(bandwidth = h, center = center, weight = tabulate(match(x, center), length(center)) / length(x),
              zero = mean(x == 0), positive = mean(x > 0))
  c0 <- unname(.adaptive_score(x, rep(1L, length(x)), h)["c0"])
  f <- adaptive_law(list(parameters = par, annual_mean = 1, fit = list(integral_squared = c0)), x)
  f$par <- par
  f
}
# 保留训练零质量，反解标准正距离 Gamma 形状以备折间方差核验。
gamma_shape <- function(f, p) {
  k <- uniroot(function(k) p * law("gamma", k)$c0 - f$c0, c(.01, 250), tol = 1e-10)$root
  z <- c(.01, .2, 1, 3, 10)
  stopifnot(max(abs(law("gamma", k)$M(p * z) - f$M(z))) < 1e-8)
  k
}
rebuild <- function(z, take, mode, fold_id) {
  keep <- !take & !z$group %in% z$group[take]
  stopifnot(!any(z$group[keep] %in% z$group[take]), sum(take) > 0)
  train <- z$distance[keep]
  test <- z$distance[take]
  id <- z$group[keep]
  m <- mean(train)
  p <- mean(train > 0)
  mt <- mean(test)
  pt <- mean(test > 0)
  x <- train / m
  rec <- arch[arch$dataset == z$dataset[1] & arch$series == z$series[1] &
              arch$mode == mode & arch$fold == fold_id, ]
  row <- rec[rec$model == "adaptive", ]
  stopifnot(nrow(row) == 1, nrow(rec) == 3, row$groups == length(unique(id)),
            row$train == sum(keep), row$test == sum(take), abs(row$mean_km / m - 1) < 1e-10,
            abs(row$zeros - (1 - p)) < 1e-10)
  a <- recover(x, row$h)
  b <- group_profile("gamma", x, id, TRUE)
  k <- gamma_shape(b, p)
  # 到这里均只用训练资料。以下尺度和正值比例替换只用于测试后的反事实分解。
  score <- function(f, scale = m, positive = p) {
    if (scale == 0) return(0)
    t <- positive / p
    mt + scale * (t * f$c0 - 2 * mean(f$M(test / scale * t)))
  }
  A <- score(a)
  B <- score(b)
  err <- max(abs(A - row$crps), abs(score(zero_profile("gamma", x)) - rec$crps[rec$model == "zero_gamma"]))
  stopifnot(err < 1e-8 * m)
  tab <- data.frame(panel = z$panel[1], mode = mode, dataset = z$dataset[1], series = z$series[1],
      fold = fold_id, train = sum(keep), n = sum(take), groups = length(unique(id)),
      h = row$h, shape = k, train_mean = m, test_mean = mt, train_zero = 1 - p, test_zero = 1 - pt,
      adaptive = A, gamma = B, gamma_train_fit = rec$crps[rec$model == "zero_gamma"],
      ordinary_gamma = rec$crps[rec$model == "gamma"], a_scale = score(a, mt), g_scale = score(b, mt),
      a_both = score(a, mt, pt), g_both = score(b, mt, pt),
      a_zero = score(a, m, pt), g_zero = score(b, m, pt), archive_error = err)
  list(tab = tab, a = a, b = b, y = test / m, k = k, p = p)
}
series_folds <- function(z) {
  g <- match(z$group, sort(unique(z$group), method = "radix"))
  group <- 1 + (g - 1) %% min(5, max(g))
  folds <- lapply(sort(unique(group)), function(j) rebuild(z, group == j, "group", j))
  if (z$panel[1] == "previous" && all(is.na(z$year))) return(folds)
  if (z$panel[1] == "new" && !all(grepl("^[12][0-9]{3}$", z$group))) return(folds)
  yrs <- sort(unique(z$year))
  test <- z$year > yrs[floor(2 * length(yrs) / 3)]
  c(folds, list(rebuild(z, test, "later", 1L)))
}
runs <- lapply(split(data, combo(data, c("panel", "dataset", "series"))), series_folds)
folds <- do.call(rbind, lapply(runs, function(s) do.call(rbind, lapply(s, "[[", "tab"))))
stopifnot(nrow(folds) == nrow(arch) / 3, sum(folds$n[folds$mode == "group"]) == 7747L)
collapse <- function(z) {
  loss <- function(v) sum(v * z$n)
  A <- loss(z$adaptive)
  B <- loss(z$gamma)
  N <- loss(z$a_scale)
  G <- loss(z$g_scale)
  P <- loss(z$a_both)
  Q <- loss(z$g_both)
  main <- (B - A) / B
  scale <- ((B - G) - (A - N)) / B
  zero <- ((G - Q) - (N - P)) / B
  shape <- (Q - P) / B
  scale_last <- (loss(z$g_zero - z$a_zero) - Q + P) / B
  zero_first <- (B - A - loss(z$g_zero - z$a_zero)) / B
  stopifnot(abs(main - scale - zero - shape) < 1e-12,
            abs(main - scale_last - zero_first - shape) < 1e-12)
  data.frame(panel = z$panel[1], mode = z$mode[1], dataset = z$dataset[1], series = z$series[1],
    n = sum(z$n), gain = main, scale = scale, zero = zero, shape = shape,
    scale_last = scale_last, zero_first = zero_first,
    same_mean = if (G > 0) 1 - N / G else NA_real_, same_both = if (Q > 0) 1 - P / Q else NA_real_,
    ordinary = 1 - A / loss(z$ordinary_gamma), train_only = 1 - A / loss(z$gamma_train_fit))
}
per_series <- do.call(rbind, lapply(split(folds, combo(folds, c("panel", "mode", "dataset", "series"))), collapse))
cols <- c("gain", "scale", "zero", "shape", "same_mean", "same_both", "ordinary", "train_only",
          "scale_last", "zero_first")
sources <- aggregate(per_series[cols], per_series[c("panel", "mode", "dataset")], mean)
sources$leave1 <- ave(sources$gain, sources$panel, sources$mode,
                      FUN = function(v) (sum(v) - v) / (length(v) - 1))
prior <- subset(read.csv("docs/adaptive-robust-source.csv"), reference == "zero_gamma" & iteration == 0)
matched <- merge(subset(sources, panel == "new" & mode == "group"), prior, by = "dataset")
stopifnot(nrow(matched) == 9, max(abs(matched$gain.x - matched$gain.y)) < 1e-8)
cat("Max absolute difference from robust study results",max(abs(matched$gain.x - matched$gain.y)),"\n")
overall <- do.call(rbind, lapply(split(sources, combo(sources, c("panel", "mode"))), function(z) {
  ci <- study_interval(z$gain)
  data.frame(panel=z$panel[1], mode=z$mode[1], n=nrow(z), wins=sum(z$gain>1e-12),
             as.list(100*colMeans(z[cols])), lo=100*ci[1], hi=100*ci[2])
}))
cat("Percentage points. Archive max abs error", max(folds$archive_error), "\n")
print(overall, digits=6, row.names=FALSE)
print(cbind(sources[1:3], 100*sources[c("gain","scale","zero","shape","leave1")]),
      digits=5, row.names=FALSE)
print(subset(folds,mode=="later", select=c(dataset, series, train, n, train_mean,test_mean,train_zero,test_zero,adaptive,gamma)),
      digits=5, row.names=FALSE)

# 计算标准化生存曲线内积。避免窄带宽导致数值积分漏峰。
# 两个均值为 c 的正对数正态变量，E[min(X_i,X_j)] 为两个有序截断期望之和。
cross_adaptive <- function(u, v) {
  a <- u$a$par
  b <- v$a$par
  s <- sqrt(a$bandwidth^2 + b$bandwidth^2)
  lx <- log(a$center)
  ly <- log(b$center)
  out <- 0
  for (i in seq.int(1L, length(lx), by = 160L)) {
    ii <- i:min(length(lx), i + 159L)
    d <- outer(-lx[ii], ly, "+") / s
    out <- out + sum((a$weight[ii] * a$center[ii]) * pnorm(d - s/2) * rep(b$weight, each=length(ii))) +
      sum(a$weight[ii] * pnorm(-d - s/2) * rep(b$weight * b$center, each=length(ii)))
  }
  out
}
cross_gamma <- function(u, v) {
  a <- u$k * u$p
  b <- v$k * v$p
  v$p * pbeta(a/(a+b), u$k+1, v$k) + u$p * pbeta(b/(a+b), v$k+1, u$k)
}
variation <- function(r) {
  g <- Filter(function(f) f$tab$mode == "group", r)
  z <- do.call(rbind,lapply(g,"[[","tab"))
  n <- nrow(z)
  w <- z$n * z$train_mean
  w <- w / sum(w)
  den <- sum(w * z$gamma/z$train_mean)
  W <- outer(w,w)
  A <- B <- M <- matrix(0, n, n)
  for (i in seq_len(n)) for (j in seq_len(n)) {
    if (j <= i) {
      A[i,j] <- A[j,i] <- cross_adaptive(g[[i]], g[[j]])
      B[i,j] <- B[j,i] <- cross_gamma(g[[i]], g[[j]])
    }
    # M_ij 是测试折 i 的经验尾函数与折 j 预测差的内积。
    y <- g[[i]]$y
    M[i,j] <- mean(g[[j]]$a$M(y) - g[[j]]$b$M(y))
  }
  err <- max(abs(diag(A)-vapply(g,function(f)f$a$c0,numeric(1))),
             abs(diag(B)-vapply(g,function(f)f$b$c0,numeric(1))))
  va <- sum(w * diag(A)) - sum(W * A)
  vb <- sum(w * diag(B)) - sum(W * B)
  common <- sum(W * (B - A + 2*M))
  cov2 <- 2 * (sum(w * diag(M)) - sum(W * M))
  gain <- 1 - sum(z$n * z$adaptive) / sum(z$n * z$gamma)
  stopifnot(min(va,vb) > -1e-9, err < 1e-8,
            abs((common + vb - va + cov2)/den - gain) < 1e-8)
  data.frame(panel = z$panel[1], dataset = z$dataset[1], series = z$series[1],
             gain = gain, common = common/den, var_a = va/den, var_g = vb/den,
             variance_diff = (vb - va)/den, covariance_term = cov2/den, check = err)
}
vseries <- do.call(rbind,lapply(runs,variation))
vfields <- c("gain","common","var_a","var_g","variance_diff","covariance_term")
vsource <- aggregate(vseries[vfields],vseries[c("panel","dataset")],mean)
voverall <- aggregate(vsource[vfields],vsource["panel"],mean)
cat("Variation, percentage points. Largest diagonal mismatch",max(vseries$check),"\n")
print(cbind(vsource[1:2],100*vsource[vfields]), digits=6,row.names=FALSE)
print(cbind(voverall[1],100*voverall[vfields]),digits=6,row.names=FALSE)
print(subset(vseries,dataset=="red_squirrel"),digits=6,row.names=FALSE)
vsource$mode <- "group"
sources <- merge(sources, vsource, by=c("panel","dataset","mode"), all.x=TRUE)
stopifnot(max(abs(sources$gain.x - sources$gain.y),na.rm=TRUE)<1e-8)
sources$gain <- sources$gain.x
sources$gain.x <- sources$gain.y <- NULL
stopifnot(nrow(folds) == nrow(arch) / 3, nrow(sources)==26)
original <- read.csv("docs/adaptive-sources.csv")
for (k in c("gamma", "zero_gamma")) {
  chk <- merge(sources, subset(original,model==k), by=c("panel","dataset","mode"))
  old <- if (k=="gamma") chk$ordinary else chk$train_only
  stopifnot(nrow(chk)==26, max(abs(chk$improvement-old)) < 1e-8)
}
strict <- subset(sources,panel=="new" & dataset!="barred_owl")
cat("New studies excluding single training group exception\n")
print(aggregate(gain~mode, strict, mean), row.names=FALSE)
cat("New group without the two largest observed gains, descriptive only:",
    mean(sort(subset(sources, panel=="new" & mode=="group")$gain)[1:7]),"\n")
sources <- sources[c("panel","mode","dataset","gain",setdiff(names(sources),c("panel","mode","dataset","gain")))]
write.csv(folds,"docs/transfer-gap-folds.csv",row.names=FALSE)
write.csv(sources,"docs/transfer-gap-sources.csv",row.names=FALSE)
