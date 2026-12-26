# STAGE 2 — 生态标准化的多核扩散框架。
#
# 两个方法学目标：
#   ① 不同核在【相同生态学含义】下可比：统一以「年均扩散距离」E[D_annual] = annual_mean
#      为输入，软件据此解出各自的统计参数（rate / scale / meanlog），避免直接比较不同
#      统计意义的 scale 参数。
#   ② 明确区分【年度核】与【多年累计位移】：S_n = D_1 + ... + D_n。
#        exponential / gamma 的 IID 和仍是同族 Gamma（精确闭式）；
#        其余多年和通常无闭式，用 FFT 数值卷积（显式标记为数值方法）。
#
# 与已有代码的关系：dispersal_kernel() 的 rate 参数其实【已经】是年均值
# （exponential/gamma/weibull/log-normal 的均值都等于 rate，见审计），本文件的
# spec 在其上补上显式的统计量、多年累计与统一查询接口。
#
# shared-rate 只在给定速率时年度独立，窗口累计服从缩放的 Beta prime 分布。

# 只保留最近一次大网格，避免扫描不同速率时缓存占用随样本数增长。
.kernel_cache <- new.env(parent = emptyenv())

.positive_scalar <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
}

#' 构造生态标准化的扩散核规格
#'
#' 以**年均扩散距离** `annual_mean = E[D_annual]`（km/年）为唯一生态输入，解出各分布的
#' 统计参数。这样 exponential / gamma / weibull / log-normal 在**相同年均尺度**下可比，
#' 不再直接比较彼此意义不同的 scale 参数。
#'
#' 参数化（记 `annual_mean` 为 \eqn{r}）：
#' \itemize{
#'   \item `shared-rate` 在每个窗口内共享随机逆速率。见 [mixed_reach()]。
#'   \item `exponential`：\eqn{D \sim Exp(\mathrm{rate} = 1/r)}，均值 = r，CV = 1。
#'   \item `gamma`：\eqn{D \sim \Gamma(k,\ \mathrm{rate}=k/r)}，均值 = r，CV = \eqn{1/\sqrt{k}}；
#'     `shape`（即 k）控制尾部（越小尾越重）。**必须指定 `shape`**。
#'   \item `weibull`：\eqn{D \sim Weibull(k,\ \mathrm{scale}=r/\Gamma(1+1/k))}，均值 = r；
#'     k < 1 尾重、k > 1 尾轻。**必须指定 `shape`**。
#'   \item `log-normal`：\eqn{D \sim LogNormal(\mu,\ \sigma)}，\eqn{\mu = \log r - \sigma^2/2}，
#'     均值 = r；`sigma` 控制尾部（越大尾越重）。**必须指定 `sigma`**。
#' }
#'
#' @param kernel 字符串。`"exponential"` / `"gamma"` / `"weibull"` / `"log-normal"` / `"shared-rate"`。
#' @param annual_mean 数值。年均扩散距离 `E[D_annual]`（km/年），正值。这是**生态**参数。
#' @param shape 数值。`gamma` / `weibull` 要求正值。`shared-rate` 要求大于 1，至多为 2 时方差无穷。
#' @param sigma 数值。`log-normal` 的对数尺度标准差（正值）。
#'
#' @return 一个 `"dispersal_kernel_spec"` 列表，含：`kernel`、`annual_mean`、
#'   `parameters`（统计参数）、`annual`（年均 `mean/sd/cv/median/q10/q50/q90/q99`）。
#' @export
#' @examples
#' s <- dispersal_kernel_spec("weibull", annual_mean = 10, shape = 2)
#' s$annual$mean   # 10
#' s$annual$q99    # 年均 99% 分位
dispersal_kernel_spec <- function(kernel = c("exponential", "gamma", "weibull", "log-normal",
                                          "shared-rate"),
                                  annual_mean, shape = NULL, sigma = NULL) {
  kernel <- match.arg(kernel)
  if (missing(annual_mean) || !.positive_scalar(annual_mean)) {
    stop("`annual_mean` must be a single positive finite number (km/year).")
  }
  r <- annual_mean
  parameters <- list()
  cdf_a <- NULL; q_a <- NULL; var_a <- NULL

  if (kernel == "exponential") {
    parameters$rate <- 1 / r                       # stats::rexp 的 rate 参数
    cdf_a <- function(d, lower.tail = TRUE) stats::pexp(d, rate = 1 / r, lower.tail = lower.tail)
    q_a   <- function(p, lower.tail = TRUE) stats::qexp(p, rate = 1 / r, lower.tail = lower.tail)
    var_a <- r^2
  } else if (kernel == "shared-rate") {
    b <- .arrival_scale(r, shape)
    parameters <- list(shape = shape, b = b)
    cdf_a <- function(d, lower.tail = TRUE) {
      log_s <- .log_mixed_reach(pmax(d, 0), 1, b, shape)
      if (lower.tail) -expm1(log_s) else exp(log_s)
    }
    q_a <- function(p, lower.tail = TRUE) .mixed_quantile(p, 1, b, shape, lower.tail)
    var_a <- if (shape > 2) r^2 * (1 + 2 / (shape - 2)) else Inf
  } else if (kernel == "gamma") {
    if (is.null(shape)) stop("`shape` is required for kernel = \"gamma\" (tail control).")
    if (!.positive_scalar(shape)) stop("`shape` must be a single positive finite number.")
    k <- shape
    parameters$shape <- k; parameters$rate <- k / r; parameters$scale <- r / k
    cdf_a <- function(d, lower.tail = TRUE) stats::pgamma(d, k, rate = k / r, lower.tail = lower.tail)
    q_a   <- function(p, lower.tail = TRUE) stats::qgamma(p, k, rate = k / r, lower.tail = lower.tail)
    var_a <- r^2 / k
  } else if (kernel == "weibull") {
    if (is.null(shape)) stop("`shape` is required for kernel = \"weibull\" (tail control).")
    if (!.positive_scalar(shape)) stop("`shape` must be a single positive finite number.")
    k <- shape; lambda <- exp(log(r) - lgamma(1 + 1 / k))
    if (!.positive_scalar(lambda)) stop("Weibull scale is not representable for this `shape`.")
    parameters$shape <- k; parameters$scale <- lambda
    cdf_a <- function(d, lower.tail = TRUE) stats::pweibull(d, k, lambda, lower.tail = lower.tail)
    q_a   <- function(p, lower.tail = TRUE) stats::qweibull(p, k, lambda, lower.tail = lower.tail)
    var_a <- r^2 * expm1(lgamma(1 + 2 / k) - 2 * lgamma(1 + 1 / k))
  } else {
    if (is.null(sigma)) stop("`sigma` is required for kernel = \"log-normal\" (tail control).")
    if (!.positive_scalar(sigma)) stop("`sigma` must be a single positive finite number.")
    s <- sigma; mu <- log(r) - s^2 / 2
    parameters$meanlog <- mu; parameters$sdlog <- s
    cdf_a <- function(d, lower.tail = TRUE) stats::plnorm(d, mu, s, lower.tail = lower.tail)
    q_a   <- function(p, lower.tail = TRUE) stats::qlnorm(p, mu, s, lower.tail = lower.tail)
    var_a <- r^2 * expm1(s^2)
  }

  spec <- list(
    kernel = kernel,
    annual_mean = r,
    parameters = parameters,
    annual = list(
      mean = r,
      sd = sqrt(var_a),
      cv = sqrt(var_a) / r,
      median = q_a(0.5),
      q10 = q_a(0.10), q50 = q_a(0.50), q90 = q_a(0.90), q99 = q_a(0.99)
    )
  )
  # 年度分布的 CDF / 生存 / 分位（供多年卷积与查询复用，不对外暴露）。
  attr(spec, "annual_cdf") <- cdf_a
  attr(spec, "annual_q")   <- q_a
  class(spec) <- "dispersal_kernel_spec"
  spec
}

# ---- 内部访问器 -------------------------------------------------------
.spec_cdf <- function(spec) attr(spec, "annual_cdf")
.spec_q   <- function(spec) attr(spec, "annual_q")

# FFT 对保留区间内、舍入到 j * dx 的条件概率质量作线性卷积。
.fft_sum_kernel <- function(spec, elapsed_years, tail_probability, grid_points) {
  cdf_a <- .spec_cdf(spec); q_a <- .spec_q(spec)
  n <- as.double(elapsed_years)
  keep <- n * (grid_points - 1) + 1
  L <- 2^ceiling(log2(keep))
  if (L > .Machine$integer.max) stop("FFT too large. Reduce `grid_points` or `elapsed_years`.")
  x_hi <- q_a(tail_probability / n, lower.tail = FALSE)
  if (!is.finite(x_hi) || x_hi <= 0) stop("Failed to bound the annual distribution's tail.")
  dx <- x_hi / (grid_points - 1)
  if (dx <= 0 || !is.finite((keep - 0.5) * dx)) stop("FFT grid outside numerical range.")
  j <- 0:(grid_points - 1)
  lo <- pmax(j - 0.5, 0) * dx
  hi <- (j + 0.5) * dx
  pmf <- cdf_a(lo, lower.tail = FALSE) - cdf_a(hi, lower.tail = FALSE)
  pmf[pmf < 0] <- 0
  pmf <- pmf / sum(pmf)
  if (max(pmf) >= 0.5) {
    warning("At least half the retained annual mass lies in one FFT bin. ",
            "Increase `grid_points` and inspect `survival_bounds`.", call. = FALSE)
  }

  Fp <- stats::fft(c(pmf, numeric(L - length(pmf))))
  conv <- Re(stats::fft(Fp^n, inverse = TRUE))[seq_len(keep)] / L
  conv[conv < 0] <- 0
  .fft_grid(conv / sum(conv), n, dx, x_hi, tail_probability, grid_points, cdf_a, q_a)
}

# 单独构造查询闭包，避免它们保留 FFT 的中间复数向量。
.fft_grid <- function(conv, n, dx, x_hi, tail_probability, grid_points, cdf_a, q_a) {
  force(cdf_a)
  force(q_a)
  keep <- length(conv)
  x <- (seq_len(keep) - 1) * dx
  # 在各箱的边界插值，原点的半箱从 0 开始。反向累加保留小的上尾概率。
  edges <- c(0, x + dx / 2)
  prob <- c(pmin(1, rev(cumsum(rev(conv)))), 0)
  prob[1L] <- 1
  # M = max(D_i) 满足 M <= S <= n*M。对点估计及其逆函数同时施加该解析界，
  # 尤其能保护重尾分布中分辨率不足的区域。反向尾部形式避免 1 - F^n 的消减。
  max_surv <- function(d) -expm1(n * log1p(-cdf_a(d, lower.tail = FALSE)))
  constrain <- function(d, p) pmin(max_surv(d / n), pmax(max_surv(d), p))
  surv <- constrain(x, prob[-1L] + conv / 2)
  surv[1L] <- 1

  grid_surv <- function(d) {
    p <- stats::approx(edges, prob, xout = d, rule = 2, ties = "ordered")$y
    constrain(d, p)
  }
  grid_q <- function(p) {
    if (any(p < 0 | p > 1, na.rm = TRUE)) stop("Probabilities must be in [0, 1].")
    out <- rep(NA_real_, length(p))
    out[p == 0] <- Inf
    out[p == 1] <- 0
    ok <- !is.na(p) & p > 0 & p < 1
    # 到达判据为 >=，故概率平台取最右端。
    i <- findInterval(-p[ok], -prob)
    f <- (prob[i] - p[ok]) / (prob[i] - prob[i + 1L])
    out[ok] <- edges[i] + f * (edges[i + 1L] - edges[i])
    q_max <- q_a(-expm1(log1p(-p) / n), lower.tail = FALSE)
    pmin(n * q_max, pmax(q_max, out))
  }
  grid_bounds <- function(d) {
    # 在没有截断的条件下，舍入和 T 与真实和 S 的距离不超过 n*dx/2。
    # 用离散的 P(T >= z) 作界，不能把插值近似当成精确分布。
    G <- function(z) prob[findInterval(z, x, left.open = TRUE) + 1L]
    a <- n * dx / 2
    lower <- pmax(max_surv(d), (1 - tail_probability) * G(d + a))
    upper <- pmin(max_surv(d / n), tail_probability + (1 - tail_probability) * G(d - a))
    cbind(lower, upper)
  }
  list(method = "fft", elapsed_years = n, x = x, pdf = conv,
       cdf = 1 - surv, survival = surv, grid_dx = dx, x_hi_annual = x_hi,
       survival_fn = grid_surv, quantile = grid_q,
       survival_bounds = grid_bounds,
       tail_probability = tail_probability, grid_points = grid_points)
}

.exact_kernel <- function(n, survival_fn, quantile, ...) {
  force(survival_fn)
  bounds <- function(d) {
    p <- survival_fn(d)
    cbind(lower = p, upper = p)
  }
  list(method = "exact", elapsed_years = n, survival_fn = survival_fn,
       quantile = quantile, survival_bounds = bounds, ...)
}

# Gamma 族（exponential 与 gamma 年度分布）的精确多年累计。
.exact_gamma_sum <- function(shape_n, rate_param, n) {
  # Gamma(1) 是指数分布。直接调用指数分布可避免中位距离处多出一位舍入误差。
  if (shape_n == 1) {
    return(.exact_kernel(
      n,
      survival_fn = function(d) stats::pexp(d, rate = rate_param, lower.tail = FALSE),
      quantile = function(p) stats::qexp(p, rate = rate_param, lower.tail = FALSE),
      shape = shape_n, rate = rate_param
    ))
  }
  .exact_kernel(
    n,
    survival_fn = function(d) stats::pgamma(d, shape_n, rate = rate_param, lower.tail = FALSE),
    quantile = function(p) stats::qgamma(p, shape_n, rate = rate_param, lower.tail = FALSE),
    shape = shape_n, rate = rate_param
  )
}

#' 构造多年累计位移分布
#'
#' 把年度扩散核 `D_1` 传播到 `elapsed_years` 年的**累计位移** `S_n = D_1 + ... + D_n`。
#' 方法：
#' \itemize{
#'   \item `exponential` 年度核：`S_n ~ Gamma(shape = n, rate = 1/r)`（**精确**）。
#'   \item `gamma(k, rate = k/r)` 年度核：`S_n ~ Gamma(shape = n*k, rate = k/r)`（**精确**）。
#'   \item `shared-rate` 在窗口内共享逆速率，解析计算，不能用独立卷积。
#'   \item 所有单年分布以及 `shape = 1` 的多年 Weibull 均可精确计算。
#'   \item 其余多年 `weibull` / `log-normal` 用 **FFT 数值卷积**（`method = "fft"`），
#'     以 `tail_probability` 与 `grid_points` 控制截断与分辨率。
#' }
#' FFT 要求年度推进距离独立同分布且非负。FFT 截断总概率至多为 `tail_probability`，
#' 在保留事件上，舍入和与真实和相差至多 `elapsed_years * grid_dx / 2`。
#' 记年度最大距离为 \eqn{M}，利用 \eqn{M \le S_n \le n M} 进一步收紧上下界，
#' 同时将插值概率和逆分位限制在对应的解析范围内。平台处取达到概率阈值的最远距离。
#' `survival_bounds(d)` 给出理论界，不包括浮点舍入、模型和参数误差。
#' 若上下界跨越判定阈值，建议增加 `grid_points` 并复查。
#'
#' @param spec 来自 [dispersal_kernel_spec()] 的规格对象。
#' @param elapsed_years 正整数。累计年数。
#' @param method `"auto"`（默认，优先精确解）、`"exact"`（要求精确解）或 `"fft"`（强制数值卷积）。
#' @param tail_probability 数值。FFT 网格的尾部截断预算，介于 0 与 1 之间，默认 `1e-8`。
#' @param grid_points 至少为 2 的整数。FFT 年度分布的网格点数，默认 `2^14`。
#'
#' @return 一个列表，含 `method`（`"exact"` / `"fft"`）、`elapsed_years`、
#'   `survival_fn`（`d -> P(S_n >= d)` 的函数）、`quantile`（`p -> d`，`P(S_n >= d) = p`）。
#'   `survival_bounds(d)` 返回两列矩阵 `lower`、`upper`，精确解的上下界相等。
#'   `fft` 方法另含网格 `x`、`pdf`（条件概率质量）、`cdf`、`survival`、`grid_dx`。
#' @export
#' @examples
#' k <- multi_year_kernel(dispersal_kernel_spec("weibull", 10, shape = 2), 3)
#' k$survival_fn(c(20, 30, 40))
#' k$survival_bounds(c(20, 30, 40))
multi_year_kernel <- function(spec, elapsed_years, method = "auto",
                              tail_probability = 1e-8, grid_points = 2^14L) {
  if (!inherits(spec, "dispersal_kernel_spec")) stop("`spec` must come from dispersal_kernel_spec().")
  if (!is.numeric(elapsed_years) || length(elapsed_years) != 1L ||
      !is.finite(elapsed_years) || elapsed_years < 1 || elapsed_years != floor(elapsed_years)) {
    stop("`elapsed_years` must be a whole number >= 1.")
  }
  if (!is.character(method) || length(method) != 1L || !method %in% c("auto", "exact", "fft")) {
    stop("`method` must be one of 'auto', 'exact', 'fft'.")
  }
  n <- elapsed_years
  r <- spec$annual_mean
  # 支持旧版序列化规格，其中内部年度函数只接受下尾参数。
  if (!"lower.tail" %in% names(formals(.spec_q(spec)))) {
    spec <- dispersal_kernel_spec(spec$kernel, r, spec$parameters$shape, spec$parameters$sdlog)
  }
  if (spec$kernel == "transport") {
    if (method == "fft") stop("IID FFT cannot preserve a fitted window shape. Use method = 'exact'.")
    scale <- r*n^spec$parameters$power
    if (!is.finite(scale)) stop("Window mean outside numerical range.")
    return(.exact_kernel(n, survival_fn = function(d) .transport_cdf(d,spec$parameters,scale),
                         quantile = function(p) .transport_q(p,spec$parameters,scale)))
  }
  if (spec$kernel %in% c("transfer","local")) {
    if (method == "fft") stop("IID FFT cannot preserve a fitted window shape. Use method = 'exact'.")
    scale <- r*n^spec$parameters$power
    if (!is.finite(scale)) stop("Window mean outside numerical range.")
    return(.exact_kernel(n, survival_fn = function(d) .transfer_cdf(d,spec$parameters,scale),
                         quantile = function(p) .transfer_q(p,spec$parameters,scale)))
  }
  if (spec$kernel == "adaptive") {
    if (method == "fft") stop("IID FFT cannot preserve a persistent speed. Use method = 'exact'.")
    # The selector's one-component lognormal can have a fitted time exponent.
    power <- spec$parameters$power
    scale <- if (is.null(power)) n*r else r*n^power
    if (!is.finite(scale)) stop("Window mean outside numerical range.")
    return(.exact_kernel(n, survival_fn = function(d) .adaptive_survival(d, spec$parameters, scale),
                         quantile = function(p) .adaptive_q(p, spec$parameters, scale)))
  }
  if (spec$kernel == "speed-mixture") {
    if (method == "fft") stop("IID FFT cannot preserve a persistent speed. Use method = 'exact'.")
    if (!is.finite(r * n)) stop("Window mean outside numerical range.")
    return(.exact_kernel(n, survival_fn = function(d) .speed_cdf(d, spec$parameters, r*n, FALSE),
                         quantile = function(p) .speed_q(p, spec$parameters, r*n, FALSE)))
  }
  if (spec$kernel == "shared-rate") {
    if (method == "fft") stop("IID FFT cannot preserve a shared rate. Use method = 'exact'.")
    k <- spec$parameters$shape
    b <- spec$parameters$b
    return(.exact_kernel(n,
      survival_fn = function(d) exp(.log_mixed_reach(pmax(d, 0), n, b, k)),
      quantile = function(p) .mixed_quantile(p, n, b, k, FALSE)))
  }
  if (method != "fft") {
    if (spec$kernel == "exponential" || (spec$kernel == "weibull" && spec$parameters$shape == 1)) {
      return(.exact_gamma_sum(shape_n = n, rate_param = 1 / r, n = n))
    }
    if (spec$kernel == "gamma") {
      return(.exact_gamma_sum(shape_n = n * spec$parameters$shape, rate_param = spec$parameters$rate, n = n))
    }
    if (n == 1) {
      return(.exact_kernel(n,
        survival_fn = function(d) .spec_cdf(spec)(d, lower.tail = FALSE),
        quantile = function(p) .spec_q(spec)(p, lower.tail = FALSE)))
    }
    if (method == "exact") {
      stop("kernel '", spec$kernel, "' has no exact multi-year form; use method = \"fft\".")
    }
  }
  if (!.positive_scalar(tail_probability) || tail_probability >= 1) {
    stop("`tail_probability` must be a single number in (0, 1).")
  }
  if (!.positive_scalar(grid_points) || grid_points < 2 || grid_points != floor(grid_points)) {
    stop("`grid_points` must be a whole number >= 2.")
  }
  key <- list(spec$kernel, r, spec$parameters, n, tail_probability, grid_points)
  if (identical(.kernel_cache$key, key)) return(.kernel_cache$result)
  res <- .fft_sum_kernel(spec, n, tail_probability, grid_points)
  .kernel_cache$key <- key
  .kernel_cache$result <- res
  res
}

#' 多年累计到达概率 P(S_n >= distance)
#'
#' 年度核的统一查询接口。上层（[dispersal_diagnostics()] 等）无需关心各分布的数学形式。
#'
#' @param distance 数值向量。距离（km）。
#' @param spec 来自 [dispersal_kernel_spec()] 的规格对象。
#' @param elapsed_years 正整数。累计年数。
#' @param ... 传给 [multi_year_kernel()] 的参数（如 `tail_probability`、`grid_points`）。
#'
#' @return `[0, 1]` 内与 `distance` 等长的到达概率向量。
#' @export
#' @examples
#' s <- dispersal_kernel_spec("exponential", annual_mean = 10)
#' kernel_survival(c(0, 50, 200), s, elapsed_years = 50)
kernel_survival <- function(distance, spec, elapsed_years, ...) {
  myk <- multi_year_kernel(spec, elapsed_years, ...)
  myk$survival_fn(distance)
}
