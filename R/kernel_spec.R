# STAGE 2 — 生态标准化的多核扩散框架。
#
# 两个方法学目标：
#   ① 不同核在【相同生态学含义】下可比：统一以「年均扩散距离」E[D_annual] = annual_mean
#      为输入，软件据此解出各自的统计参数（rate / scale / meanlog），避免直接比较不同
#      统计意义的 scale 参数。
#   ② 明确区分【年度核】与【多年累计位移】：S_n = D_1 + ... + D_n。
#        exponential / gamma 的 IID 和仍是同族 Gamma（精确闭式）；
#        weibull / log-normal 无闭式，用 FFT 数值卷积（显式标记为数值方法）。
#
# 与已有代码的关系：dispersal_kernel() 的 rate 参数其实【已经】是年均值
# （exponential/gamma/weibull/log-normal 的均值都等于 rate，见审计），本文件的
# spec 在其上补上显式的统计量、多年累计与统一查询接口。
#
# 只支持 exponential / gamma / weibull / log-normal（有限均值、定义清楚）。cauchy /
# composite / mixture 留待以后。

# 多年核的简单缓存：键为 (kernel, annual_mean, shape, sigma, elapsed, method, 网格设置)。
.kernel_cache <- new.env(parent = emptyenv())

.spec_signature <- function(spec, elapsed_years, method, tail_probability, grid_points) {
  paste(spec$kernel, spec$annual_mean,
        spec$parameters$shape %||% NA, spec$parameters$sdlog %||% NA,
        elapsed_years, method, tail_probability, grid_points, sep = "|")
}

#' 构造生态标准化的扩散核规格
#'
#' 以**年均扩散距离** `annual_mean = E[D_annual]`（km/年）为唯一生态输入，解出各分布的
#' 统计参数。这样 exponential / gamma / weibull / log-normal 在**相同年均尺度**下可比，
#' 不再直接比较彼此意义不同的 scale 参数。
#'
#' 参数化（记 `annual_mean` 为 \eqn{r}）：
#' \itemize{
#'   \item `exponential`：\eqn{D \sim Exp(\mathrm{rate} = 1/r)}，均值 = r，CV = 1。
#'   \item `gamma`：\eqn{D \sim \Gamma(k,\ \mathrm{rate}=k/r)}，均值 = r，CV = \eqn{1/\sqrt{k}}；
#'     `shape`（即 k）控制尾部（越小尾越重）。**必须指定 `shape`**。
#'   \item `weibull`：\eqn{D \sim Weibull(k,\ \mathrm{scale}=r/\Gamma(1+1/k))}，均值 = r；
#'     k < 1 尾重、k > 1 尾轻。**必须指定 `shape`**。
#'   \item `log-normal`：\eqn{D \sim LogNormal(\mu,\ \sigma)}，\eqn{\mu = \log r - \sigma^2/2}，
#'     均值 = r；`sigma` 控制尾部（越大尾越重）。**必须指定 `sigma`**。
#' }
#'
#' @param kernel 字符串。`"exponential"` / `"gamma"` / `"weibull"` / `"log-normal"`。
#' @param annual_mean 数值。年均扩散距离 `E[D_annual]`（km/年），正值。这是**生态**参数。
#' @param shape 数值。`gamma` / `weibull` 的形状参数（**生态**用尾部控制；正值）。
#' @param sigma 数值。`log-normal` 的对数尺度标准差（正值）。
#'
#' @return 一个 `"dispersal_kernel_spec"` 列表，含：`kernel`、`annual_mean`、
#'   `parameters`（统计参数）、`annual`（年均 `mean/sd/cv/median/q10/q50/q90/q99`）。
#' @export
#' @examples
#' s <- dispersal_kernel_spec("weibull", annual_mean = 10, shape = 2)
#' s$annual$mean   # 10
#' s$annual$q99    # 年均 99% 分位
dispersal_kernel_spec <- function(kernel = c("exponential", "gamma", "weibull", "log-normal"),
                                  annual_mean, shape = NULL, sigma = NULL) {
  kernel <- match.arg(kernel)
  if (missing(annual_mean) || !is.numeric(annual_mean) || length(annual_mean) != 1L ||
      !is.finite(annual_mean) || annual_mean <= 0) {
    stop("`annual_mean` must be a single positive finite number (km/year).")
  }
  r <- annual_mean
  parameters <- list()
  cdf_a <- NULL; q_a <- NULL; var_a <- NULL

  if (kernel == "exponential") {
    parameters$rate <- 1 / r                       # stats::rexp 的 rate 参数
    cdf_a <- function(d) stats::pexp(d, rate = 1 / r)
    q_a   <- function(p) stats::qexp(p, rate = 1 / r)
    var_a <- r^2
  } else if (kernel == "gamma") {
    if (is.null(shape)) stop("`shape` is required for kernel = \"gamma\" (tail control).")
    if (!is.numeric(shape) || shape <= 0) stop("`shape` must be positive.")
    k <- shape
    parameters$shape <- k; parameters$rate <- k / r; parameters$scale <- r / k
    cdf_a <- function(d) stats::pgamma(d, shape = k, rate = k / r)
    q_a   <- function(p) stats::qgamma(p, shape = k, rate = k / r)
    var_a <- r^2 / k
  } else if (kernel == "weibull") {
    if (is.null(shape)) stop("`shape` is required for kernel = \"weibull\" (tail control).")
    if (!is.numeric(shape) || shape <= 0) stop("`shape` must be positive.")
    k <- shape; lambda <- r / gamma(1 + 1 / k)
    parameters$shape <- k; parameters$scale <- lambda
    cdf_a <- function(d) stats::pweibull(d, shape = k, scale = lambda)
    q_a   <- function(p) stats::qweibull(p, shape = k, scale = lambda)
    var_a <- lambda^2 * (gamma(1 + 2 / k) - gamma(1 + 1 / k)^2)
  } else {
    if (is.null(sigma)) stop("`sigma` is required for kernel = \"log-normal\" (tail control).")
    if (!is.numeric(sigma) || sigma <= 0) stop("`sigma` must be positive.")
    s <- sigma; mu <- log(r) - s^2 / 2
    parameters$meanlog <- mu; parameters$sdlog <- s
    cdf_a <- function(d) stats::plnorm(d, meanlog = mu, sdlog = s)
    q_a   <- function(p) stats::qlnorm(p, meanlog = mu, sdlog = s)
    var_a <- r^2 * (exp(s^2) - 1)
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

# FFT 数值卷积：n 个 IID 年度分布的 PDF 卷积。
#   网格：以年度分布的上分位 Bound 覆盖尾部，bin 中心在 j*dx。
#   截断预算：每年 tail_probability/elapsed，故总和截断质量 ≲ tail_probability。
.fft_sum_kernel <- function(spec, elapsed_years, tail_probability, grid_points) {
  cdf_a <- .spec_cdf(spec); q_a <- .spec_q(spec)
  per_year_tail <- tail_probability / elapsed_years
  x_hi <- q_a(1 - per_year_tail)
  if (!is.finite(x_hi) || x_hi <= 0) stop("Failed to bound the annual distribution's tail.")
  dx <- x_hi / (grid_points - 1)
  j <- 0:(grid_points - 1)
  lo <- pmax(j - 0.5, 0) * dx
  hi <- (j + 0.5) * dx
  pmf <- cdf_a(hi) - cdf_a(lo)              # bin 质量为 bin 中心 j*dx
  pmf[pmf < 0] <- 0
  pmf <- pmf / sum(pmf)

  n <- elapsed_years
  L <- 2^ceiling(log2(n * (length(pmf) - 1) + 1))
  Fp <- stats::fft(c(pmf, numeric(L - length(pmf))))
  Fp <- Fp^n
  conv <- Re(stats::fft(Fp, inverse = TRUE)) / L
  conv[conv < 0] <- 0
  keep <- n * (length(pmf) - 1) + 1
  conv <- conv[seq_len(keep)]
  x <- (seq_len(keep) - 1) * dx
  conv <- conv / sum(conv)
  cdf <- cumsum(conv) - conv / 2
  surv <- pmax(0, 1 - cdf)
  surv[length(surv)] <- 0

  grid_surv <- function(d) {
    out <- stats::approx(x, surv, xout = d, rule = 2)$y
    out[d <= 0] <- 1
    pmax(pmin(out, 1), 0)
  }
  grid_q <- function(p) {
    # surv 单调下降；用 inv 反查
    o <- order(surv)
    xs <- x[o]; ss <- surv[o]
    keepu <- !duplicated(ss)
    xs <- xs[keepu]; ss <- ss[keepu]
    stats::approx(ss, xs, xout = p, rule = 2, ties = "ordered")$y
  }
  list(method = "fft", elapsed_years = n, x = x, pdf = conv,
       cdf = cdf, survival = surv, grid_dx = dx, x_hi_annual = x_hi,
       survival_fn = grid_surv, quantile = grid_q,
       tail_probability = tail_probability, grid_points = grid_points)
}

# Gamma 族（exponential 与 gamma 年度分布）的精确多年累计。
.exact_gamma_sum <- function(shape_n, rate_param, n) {
  list(
    method = "exact", elapsed_years = n,
    survival_fn = function(d) { o <- stats::pgamma(d, shape_n, rate = rate_param, lower.tail = FALSE); o[d <= 0] <- 1; o },
    quantile = function(p) stats::qgamma(1 - p, shape_n, rate = rate_param),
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
#'   \item `weibull` / `log-normal`：无闭式卷积，用 **FFT 数值卷积**（`method = "fft"`），
#'     以 `tail_probability` 与 `grid_points` 控制截断与分辨率。
#' }
#' **绝不**用 `scale × n` 冒充多年分布。
#'
#' @param spec 来自 [dispersal_kernel_spec()] 的规格对象。
#' @param elapsed_years 正整数。累计年数。
#' @param method `"auto"`（默认，按核选择）或 `"fft"`（强制数值卷积）。
#' @param tail_probability 数值。FFT 网格的尾部截断预算（总和量级），默认 `1e-8`。
#' @param grid_points 整数。FFT 年度分布的网格点数，默认 `2^14`。
#'
#' @return 一个列表，含 `method`（`"exact"` / `"fft"`）、`elapsed_years`、
#'   `survival_fn`（`d -> P(S_n >= d)` 的函数）、`quantile`（`p -> d`，`P(S_n >= d) = p`）。
#'   `fft` 方法另含网格 `x`、`pdf`、`cdf`、`survival`。
#' @export
multi_year_kernel <- function(spec, elapsed_years, method = "auto",
                              tail_probability = 1e-8, grid_points = 2^14L) {
  if (!inherits(spec, "dispersal_kernel_spec")) stop("`spec` must come from dispersal_kernel_spec().")
  if (!is.numeric(elapsed_years) || length(elapsed_years) != 1L ||
      !is.finite(elapsed_years) || elapsed_years < 1 || elapsed_years != floor(elapsed_years)) {
    stop("`elapsed_years` must be a whole number >= 1.")
  }
  n <- elapsed_years

  if (method == "auto") {
    method <- if (spec$kernel %in% c("exponential", "gamma")) "exact" else "fft"
  }
  key <- .spec_signature(spec, n, method, tail_probability, grid_points)
  if (!is.null(.kernel_cache[[key]])) return(.kernel_cache[[key]])

  r <- spec$annual_mean
  res <- if (method == "exact") {
    if (spec$kernel == "exponential") {
      .exact_gamma_sum(shape_n = n, rate_param = 1 / r, n = n)
    } else if (spec$kernel == "gamma") {
      .exact_gamma_sum(shape_n = n * spec$parameters$shape, rate_param = spec$parameters$rate, n = n)
    } else {
      stop("kernel '", spec$kernel, "' has no exact multi-year form; use method = \"fft\".")
    }
  } else if (method == "fft") {
    .fft_sum_kernel(spec, n, tail_probability, grid_points)
  } else {
    stop("Unknown `method`: ", method)
  }
  .kernel_cache[[key]] <- res
  res
}

#' 多年累计到达概率 P(S_n >= distance)
#'
#' 四个核的统一查询接口。上层（[dispersal_diagnostics()] 等）无需关心各分布的数学形式。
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
