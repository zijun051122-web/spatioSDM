# STAGE 3 — 年扩散距离的不确定性传播。
#
# 目标：把「年均扩散距离 r」从固定值扩展为随机变量 R ~ f(r)，并把这种不确定性
# 传播到未来空间可达性、范围指标与**饱和判定**上。
#
# 关键约束：
#   * fixed-rate 行为完全不变（本文件只新增路径）；
#   * 每次模拟抽一个 rate，复用 Stage 2 已验证的 kernel_spec / multi_year_kernel /
#     kernel_survival，绝不另写扩散公式；
#   * 只处理 rate 不确定性（不含 kernel / shape / 气候 / 算法不确定性）；
#   * 流式累加，不保存 N 张栅格。

.rate_scalar <- function(x) {
  is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
}

.rate_draw_count <- function(n, name) {
  if (!.rate_scalar(n) || n < 1 || n != floor(n) || n > .Machine$integer.max) {
    stop("`", name, "` must be a positive integer within R's integer range.")
  }
}

# 在对数上尾上归一化，避免截断点位于远右尾时 1 - pnorm(...) 舍入为零。
.trunc_log_survival <- function(x, m, s) {
  stats::pnorm(pmax(x, 0), m, s, lower.tail = FALSE, log.p = TRUE) -
    stats::pnorm(0, m, s, lower.tail = FALSE, log.p = TRUE)
}

.trunc_rate_quantile <- function(p, m, s) {
  log_tail <- stats::pnorm(0, m, s, lower.tail = FALSE, log.p = TRUE)
  stats::qnorm(log_tail + log1p(-p), m, s, lower.tail = FALSE, log.p = TRUE)
}

#' 构造年扩散距离的不确定性规格
#'
#' 把年均扩散距离 `R` 描述为一个正值随机变量。第一版只处理 **rate 不确定性**
#' （不含 kernel / shape 不确定性）。
#'
#' 支持五种 `type`：
#' \itemize{
#'   \item `"fixed"`：`R` 为常数（`annual_mean`）。用于 fixed-rate 等价性验证。
#'   \item `"samples"`：来自经验样本（`values`，正值向量），抽样时**有放回**。
#'   \item `"lognormal"`：对数正态。给 `meanlog`+`sdlog`，或用生态学直观的
#'     `median`（及可选的 `q05`/`q95`）反解 \eqn{\mu,\sigma}。
#'   \item `"normal_truncated_positive"`：**正截断**正态（`mean`、`sd`），
#'     保证 \eqn{R>0}。**不是**取绝对值，后者会改变分布。
#'   \item `"gamma"`：Gamma（`shape`、`mean`，内部 `rate = shape/mean`）。
#' }
#'
#' @param type 字符串。见上。
#' @param annual_mean 有限正数。`type = "fixed"` 时的常数。
#' @param values 非空、有限正数向量。经验样本可包含重复值，单值样本每次抽取均返回该值。
#' @param meanlog,sdlog 对数正态的有限对数均值与正标准差。与分位数输入二选一。
#' @param median,q05,q95 有限正分位数。提供中位数及至少一个尾部分位数，
#'   并满足 `q05 < median < q95`（按已提供项）。若两端均给出，以中位数定位、
#'   以两端对数差估计标准差，只有对数对称时才能精确匹配全部三个分位数。
#' @param mean,sd 正截断正态的截断前均值与正标准差。Gamma 分布使用正均值 `mean`。
#' @param shape 有限正数。`type = "gamma"` 的形状（与 `mean` 配合）。
#' @param evidence 字符串。该分布的证据等级，默认 `"unspecified"`。取值
#'   `"A"`（原始经验样本）/ `"B"`（多个已发表估计）/ `"C"`（仅已发表区间）/
#'   `"D"`（单点估计）/ `"illustrative"`（**仅为方法演示的人为分布，非经验估计**）/
#'   `"unspecified"`。**非 A/B 的取值不得用于论文的 empirical uncertainty 验证**；
#'   作为方法演示使用的人为分布必须标为 `"illustrative"`，该标记会传播到
#'   [dispersal_uncertainty()] 的输出元数据中。
#'
#' @return 一个 `"dispersal_uncertainty_spec"` 列表，含 `type`、`params`、`evidence`、
#'   `summary`（`mean/q05/median/q95`）、以及内部的采样与 CDF 函数。
#' @export
#' @examples
#' s <- dispersal_uncertainty_spec("lognormal", median = 6, q05 = 3, q95 = 12)
#' s$summary
dispersal_uncertainty_spec <- function(
    type = c("fixed", "samples", "lognormal", "normal_truncated_positive", "gamma"),
    annual_mean = NULL, values = NULL,
    meanlog = NULL, sdlog = NULL, median = NULL, q05 = NULL, q95 = NULL,
    mean = NULL, sd = NULL, shape = NULL, evidence = "unspecified") {
  type <- match.arg(type)
  if (!is.character(evidence) || length(evidence) != 1L || is.na(evidence)) {
    stop("`evidence` must be a single evidence label.")
  }
  evidence <- match.arg(evidence,
                        c("A", "B", "C", "D", "illustrative", "unspecified"))
  params <- list(); sampler <- NULL; cdf <- NULL

  if (type == "fixed") {
    if (!.rate_scalar(annual_mean) || annual_mean <= 0) stop("`annual_mean` must be positive and finite.")
    params$annual_mean <- annual_mean
    sampler <- function(n) rep(annual_mean, n)
    cdf <- function(x) as.numeric(x >= annual_mean)
  } else if (type == "samples") {
    if (!is.numeric(values) || !is.null(dim(values)) || !length(values) ||
        any(!is.finite(values)) || any(values <= 0)) {
      stop("`values` must be a non-empty vector of positive finite numbers.")
    }
    params$values <- values
    sampler <- function(n) values[sample.int(length(values), n, replace = TRUE)]
    ec <- stats::ecdf(values)
    cdf <- function(x) ec(x)
  } else if (type == "lognormal") {
    if (!is.null(meanlog) || !is.null(sdlog)) {
      if (!.rate_scalar(meanlog) || !.rate_scalar(sdlog) || sdlog <= 0) {
        stop("Provide finite `meanlog` and positive finite `sdlog`.")
      }
      if (!is.null(median) || !is.null(q05) || !is.null(q95)) {
        stop("Use either `meanlog` and `sdlog` or the quantile inputs.")
      }
      mu <- meanlog; sig <- sdlog
    } else {
      if (!.rate_scalar(median) || median <= 0) stop("Provide a positive finite `median`.")
      if (!is.null(q05) && (!.rate_scalar(q05) || q05 <= 0 || q05 >= median)) {
        stop("Require finite 0 < q05 < median.")
      }
      if (!is.null(q95) && (!.rate_scalar(q95) || q95 <= median)) {
        stop("Require finite median < q95.")
      }
      mu <- log(median)
      if (!is.null(q05) && !is.null(q95)) {
        sig <- (log(q95) - log(q05)) / (stats::qnorm(0.95) - stats::qnorm(0.05))
      } else if (!is.null(q95)) {
        sig <- (log(q95) - mu) / stats::qnorm(0.95)
      } else if (!is.null(q05)) {
        sig <- (mu - log(q05)) / stats::qnorm(0.95)
      } else stop("Provide `q05` and/or `q95` (with `median`).")
      if (sig <= 0) stop("Cannot solve a positive lognormal sigma from the given quantiles.")
    }
    params$meanlog <- mu; params$sdlog <- sig
    sampler <- function(n) stats::rlnorm(n, mu, sig)
    cdf <- function(x) stats::plnorm(x, mu, sig)
  } else if (type == "normal_truncated_positive") {
    if (!.rate_scalar(mean) || !.rate_scalar(sd) || sd <= 0) {
      stop("Provide finite `mean` and positive finite `sd`.")
    }
    sampler <- function(n) .trunc_rate_quantile(stats::runif(n), mean, sd)
    cdf <- function(x) -expm1(.trunc_log_survival(x, mean, sd))
    params$mean <- mean; params$sd <- sd
  } else { # gamma
    if (!.rate_scalar(shape) || shape <= 0) stop("`shape` must be positive and finite.")
    if (!.rate_scalar(mean) || mean <= 0) stop("`mean` must be positive and finite.")
    rate_param <- shape / mean
    if (!is.finite(rate_param) || rate_param <= 0) stop("Gamma rate outside numerical range.")
    params$shape <- shape; params$rate <- rate_param; params$mean <- mean
    sampler <- function(n) stats::rgamma(n, shape = shape, rate = rate_param)
    cdf <- function(x) stats::pgamma(x, shape = shape, rate = rate_param)
  }

  summ <- .uncertainty_summary(type, params)
  if (any(!is.finite(unlist(summ))) || any(unlist(summ) <= 0)) {
    stop("Rate summary outside the positive finite numerical range. Check the distribution parameters.")
  }
  spec <- list(type = type, params = params, evidence = evidence,
               illustrative = identical(evidence, "illustrative"), summary = summ)
  attr(spec, "sampler") <- sampler
  attr(spec, "cdf") <- cdf
  class(spec) <- "dispersal_uncertainty_spec"
  spec
}

# summary 的解析优先实现（避免抽样噪声）。
.uncertainty_summary <- function(type, params) {
  if (type == "fixed") {
    m <- params$annual_mean
    return(list(mean = m, q05 = m, median = m, q95 = m))
  }
  if (type == "samples") {
    v <- params$values
    return(list(mean = mean(v), q05 = stats::quantile(v, 0.05, names = FALSE),
                median = stats::median(v), q95 = stats::quantile(v, 0.95, names = FALSE)))
  }
  if (type == "lognormal") {
    mu <- params$meanlog; s <- params$sdlog
    return(list(mean = exp(mu + s^2 / 2), q05 = stats::qlnorm(0.05, mu, s),
                median = exp(mu), q95 = stats::qlnorm(0.95, mu, s)))
  }
  if (type == "normal_truncated_positive") {
    m <- params$mean; s <- params$sd
    log_tail <- stats::pnorm(0, m, s, lower.tail = FALSE, log.p = TRUE)
    qf <- function(p) .trunc_rate_quantile(p, m, s)
    return(list(mean = m + s * exp(stats::dnorm(-m / s, log = TRUE) - log_tail),
                q05 = qf(0.05), median = qf(0.5), q95 = qf(0.95)))
  }
  sh <- params$shape; rt <- params$rate
  list(mean = sh / rt, q05 = stats::qgamma(0.05, sh, rate = rt),
       median = stats::qgamma(0.5, sh, rate = rt), q95 = stats::qgamma(0.95, sh, rate = rt))
}

#' 从扩散率不确定性规格抽样
#'
#' @param spec 来自 [dispersal_uncertainty_spec()]。
#' @param n 正整数。抽样数。
#' @param seed R 整数范围内的单个整数或 `NULL`。相同 seed 可复现样本。
#' @return 长度 `n` 的有限正值向量（km/年）。数值上溢或下溢导致无效抽样时会报错。
#' @export
sample_dispersal_rates <- function(spec, n, seed = NULL) {
  if (!inherits(spec, "dispersal_uncertainty_spec")) stop("`spec` must come from dispersal_uncertainty_spec().")
  .rate_draw_count(n, "n")
  if (!is.null(seed)) {
    if (!.rate_scalar(seed) || abs(seed) > .Machine$integer.max || seed != floor(seed)) {
      stop("`seed` must be NULL or a single integer within R's integer range.")
    }
    set.seed(seed)
  }
  out <- attr(spec, "sampler")(as.integer(n))
  if (length(out) != n || any(!is.finite(out)) || any(out <= 0)) {
    stop("Unable to generate the requested number of positive finite rates. Check numerical range.")
  }
  out
}

# 内部：R 的 CDF。
.uncertainty_cdf <- function(spec) attr(spec, "cdf")

# P(R >= x) 包括恰好等于临界速率的质量。连续分布直接查询上尾。
.rate_survival <- function(spec, x) {
  if (!inherits(spec, "dispersal_uncertainty_spec")) stop("Invalid rate uncertainty specification.")
  p <- spec$params
  switch(spec$type,
    fixed = as.numeric(x <= p$annual_mean),
    samples = {
      n <- length(p$values)
      below <- findInterval(x, sort(p$values), left.open = TRUE)
      (n - below) / n
    },
    lognormal = stats::plnorm(x, p$meanlog, p$sdlog, lower.tail = FALSE),
    normal_truncated_positive = exp(.trunc_log_survival(x, p$mean, p$sd)),
    gamma = stats::pgamma(x, shape = p$shape, rate = p$rate, lower.tail = FALSE),
    stop("Unknown rate distribution.")
  )
}

# ======================================================================
# 解析 oracle：单个候选像元
# ======================================================================
# 单候选到源距离 d、间隔 n 年、exponential 核、年率 R：
#   multi-year 位移 S_n | R ~ Gamma(shape = n, scale = R)
#   中位可达距离 = R * qgamma(0.5, shape = n)
#   二值可达 ⟺ P(S_n >= d | R) >= 0.5 ⟺ R >= r*,  其中 r* = d / qgamma(0.5, shape = n)
# 故  P(accessible) = P(R >= r*) = 1 - F_R(r*-)。
# 直接使用同一临界值比较，避免 qgamma 再经 pgamma 时恰好 0.5 的概率向下舍入。
.critical_exponential_rate <- function(d, elapsed) {
  d / multi_year_kernel(dispersal_kernel_spec("exponential", 1), elapsed)$quantile(0.5)
}

.accessibility_prob_analytic <- function(spec, d, elapsed) {
  .rate_survival(spec, .critical_exponential_rate(d, elapsed))
}

# ======================================================================
# 主函数：不确定性传播
# ======================================================================
#' 传播年扩散距离的不确定性
#'
#' 把年均扩散距离 `R ~ f(r)` 的不确定性，通过 [dispersal_kernel_spec()]→多年累计→
#' [kernel_survival()] 的 Stage 2 已验证框架，传播到未来空间可达性与范围动态指标。
#'
#' **语义**：每次模拟抽**一个** rate，并（对多时间步）贯穿整条轨迹（species-level
#' dispersal-parameter uncertainty）；不是每步独立重抽（那是另一种随机过程，本版不支持）。
#'
#' 第一版 `kernel` 固定为 `"exponential"`（megaSDM 兼容基线），以隔离 rate 不确定性。
#'
#' @param current 当前占据区（SpatRaster >0 / SpatVector / 坐标矩阵）。
#' @param future 适生度 SpatRaster。单层表示未来单步。多层时首层提供基准网格，
#'   初始占据取自 `current`，从第二层开始更新。
#' @param uncertainty 来自 [dispersal_uncertainty_spec()]。
#' @param elapsed_years 正整数年间隔。可传单值供各步共用，或多层时按顺序传入层数减一个间隔。
#' @param kernel 字符串。第一版只接受 `"exponential"`。
#' @param suitability_threshold 介于 0 与 1 之间（含端点）的二值化阈值，默认 0.5。
#' @param n_sim 正整数。模拟次数，默认 1000。
#' @param seed 整数或 `NULL`。随机种子，相同 seed 必得相同结果（用于复现）。
#' @param store_probability_draws 逻辑值。单步时是否保存每次模拟的候选到达概率，默认 `FALSE`。
#'
#' @return 单步模式返回列表，含：
#'   \itemize{
#'     \item `accessibility_probability`：候选处「二值可达」的跨模拟比例（0–1 栅格）。
#'     \item `mean_reach_probability`：候选处「到达概率」的跨模拟均值（0–1 栅格）。
#'     \item `reach_probability_sd`：到达概率的跨模拟标准差。
#'     \item `saturation_probability`、`saturation_mcse`。无源但有候选时到达与饱和概率
#'       为零。无候选时饱和概率、标准误和分类比例均为 `NA`。
#'     \item `range_metrics`：`accessible_cells` /
#'       `accessible_range_centroid_lat` / `accessible_range_centroid_lon` /
#'       `accessible_range_centroid_shift_km` 的
#'       `mean/sd/q05/q25/median/q75/q95`。`accessible_cells` 只计新增候选。
#'       质心按源与新增可达像元等权计算，相对原源质心的位移在经纬网格上用
#'       haversine 距离，在投影网格上用平面距离。
#'     \item `classification_probability`：各 F50 类别的出现比例。
#'     \item `n_sim`、`seed`、`uncertainty_spec`、`kernel`、`elapsed_years`、`metadata`。
#'   }
#'   多步模式沿用累积源语义，已占据像元即使失去适宜性也保留为源。
#'   历史字段 `occupancy_probability` 仅记录各步**新增**可达像元的模拟比例。
#'   `accessible_cells_by_step` 为逐轨迹、逐步新增数。`saturation_probability_by_step`
#'   记录有候选且全部可达的轨迹比例，`saturation_probability` 和 `saturation_mcse`
#'   对应最后一步。需更新局地消失、成熟期和当前占据概率时可用 [dispersal_frontier()]。
#' @export
dispersal_uncertainty <- function(current, future, uncertainty, elapsed_years,
                                  kernel = "exponential", suitability_threshold = 0.5,
                                  n_sim = 1000, seed = NULL,
                                  store_probability_draws = FALSE) {
  if (!identical(kernel, "exponential")) {
    stop("Stage 3 supports only kernel = \"exponential\" (rate-uncertainty isolation).")
  }
  if (!inherits(uncertainty, "dispersal_uncertainty_spec")) {
    stop("`uncertainty` must come from dispersal_uncertainty_spec().")
  }
  if (isTRUE(uncertainty$illustrative)) {
    message("NOTE: the rate distribution is marked ILLUSTRATIVE (evidence = \"illustrative\"). ",
            "It is NOT an empirical estimate and is for method demonstration only.")
  }
  if (!inherits(future, "SpatRaster")) future <- terra::rast(future)
  .rate_draw_count(n_sim, "n_sim")
  .check_habitat_threshold(suitability_threshold)
  if (!is.logical(store_probability_draws) || length(store_probability_draws) != 1L ||
      is.na(store_probability_draws)) stop("`store_probability_draws` must be TRUE or FALSE.")
  if (!is.numeric(elapsed_years) || !is.null(dim(elapsed_years)) || !length(elapsed_years) ||
      any(!is.finite(elapsed_years)) || any(elapsed_years < 1 | elapsed_years != floor(elapsed_years))) {
    stop("`elapsed_years` must contain positive whole years.")
  }

  nlyr <- terra::nlyr(future)
  if (length(elapsed_years) != nlyr - 1 && length(elapsed_years) != 1) {
    stop("`elapsed_years` must have length nlyr-1 (one per step) or 1.")
  }
  if (length(elapsed_years) == 1 && nlyr > 2) elapsed_years <- rep(elapsed_years, nlyr - 1)

  occ_bin <- .as_binary_raster(current, future[[1]])

  # ---- 单步：距离只算一次（不随 draw 变），流式累加 --------------------
  if (nlyr == 1) {
    return(.uncertainty_single_step(future, occ_bin, uncertainty, elapsed_years[1],
                                    suitability_threshold, n_sim, store_probability_draws, seed))
  }

  # ---- 多步：每次 draw 一个 rate，贯穿整条轨迹 --------------------------
  .uncertainty_trajectory(future, occ_bin, uncertainty, elapsed_years,
                          suitability_threshold, n_sim, seed)
}

# 单步的流式累加实现。
.uncertainty_single_step <- function(future, occ_bin, uncertainty, elapsed, thr, n_sim,
                                     store_draws, seed) {
  rates <- sample_dispersal_rates(uncertainty, n_sim, seed)
  future1 <- future[[1]]
  is_occ  <- terra::values(occ_bin, mat = FALSE) %in% TRUE
  is_suit <- terra::values(future1, mat = FALSE) >= thr
  is_cand <- is_suit & !is_occ; is_cand[is.na(is_cand)] <- FALSE
  cand_idx <- which(is_cand)
  n_cand <- length(cand_idx)
  n_source <- sum(is_occ)
  source_centroid <- if (n_source) {
    colMeans(terra::xyFromCell(future, which(is_occ)))
  } else c(NA_real_, NA_real_)
  if (n_source && n_cand) {
    dv <- terra::values(.distance_km_raster(future1, occ_bin), mat = FALSE)[cand_idx]
    critical <- .critical_exponential_rate(dv, elapsed)
  } else {
    critical <- rep(Inf, n_cand)
  }

  if (n_cand == 0) {
    warning("No colonization candidates.", call. = FALSE)
  }

  acc_count <- numeric(n_cand); mean_P <- numeric(n_cand); m2 <- numeric(n_cand)
  sat <- logical(n_sim); F50v <- numeric(n_sim)
  acc_cells <- numeric(n_sim); clat <- numeric(n_sim); clon <- numeric(n_sim)
  draws <- if (store_draws) matrix(NA_real_, n_sim, n_cand) else NULL

  for (j in seq_len(n_sim)) {
    Pj <- if (n_source && n_cand) {
      kernel_survival(dv, dispersal_kernel_spec("exponential", annual_mean = rates[j]), elapsed)
    } else numeric(n_cand)
    aj <- rates[j] >= critical
    acc_count <- acc_count + aj
    # Welford 累计，固定速率下标准差精确为零。
    delta <- Pj - mean_P
    mean_P <- mean_P + delta / j
    m2 <- m2 + delta * (Pj - mean_P)
    if (store_draws) draws[j, ] <- Pj
    sat[j] <- if (n_cand) all(aj) else NA
    F50v[j] <- if (n_cand) mean(aj) else NA_real_
    acc_cells[j] <- sum(aj)
    cen <- .combined_centroid(source_centroid, n_source, future, cand_idx, aj)
    clat[j] <- cen[2]; clon[j] <- cen[1]
  }

  acc_prob <- acc_count / n_sim
  sd_P <- sqrt(m2 / n_sim)

  empty_rast <- future1 * 0
  mk <- function(vals) { r <- empty_rast; w <- terra::values(r, mat = FALSE); w[cand_idx] <- vals; terra::values(r) <- w; r }

  p_sat <- mean(sat); mcse <- sqrt(p_sat * (1 - p_sat) / n_sim)
  cls <- .classification_probabilities(F50v)
  iso <- terra::is.lonlat(future)
  shift <- .centroid_shift_km(clon, clat, source_centroid, iso)
  if (!iso) shift <- shift * terra::linearUnits(future)

  list(
    accessibility_probability = mk(acc_prob),
    mean_reach_probability = mk(mean_P),
    reach_probability_sd = mk(sd_P),
    saturation_probability = p_sat,
    saturation_mcse = mcse,
    range_metrics = .metric_table(list(
      accessible_cells = acc_cells,
      accessible_range_centroid_lat = clat,
      accessible_range_centroid_lon = clon,
      accessible_range_centroid_shift_km = shift)),
    classification_probability = cls,
    n_sim = n_sim, seed = seed, uncertainty_spec = uncertainty,
    kernel = "exponential", elapsed_years = elapsed,
    probability_draws = draws,
    n_candidates = n_cand,
    evidence = uncertainty$evidence,
    illustrative = isTRUE(uncertainty$illustrative),
    metadata = list(package = "spatioSDM", stage = 3,
                    rate_evidence = uncertainty$evidence,
                    illustrative = isTRUE(uncertainty$illustrative),
                    note = "species-level dispersal-rate uncertainty; one latent rate per draw",
                    caveat = if (isTRUE(uncertainty$illustrative))
                      "ILLUSTRATIVE rate distribution: NOT an empirical estimate; for method demonstration only."
                      else NULL)
  )
}

# 多步轨迹：每个 draw 一个 rate 跑完全程，累加每步新增可达概率。
.uncertainty_trajectory <- function(future, occ_bin, uncertainty, elapsed_years,
                                    thr, n_sim, seed) {
  rates <- sample_dispersal_rates(uncertainty, n_sim, seed)
  nlyr <- terra::nlyr(future)
  nc <- terra::ncell(future)
  sat <- matrix(FALSE, n_sim, nlyr - 1)
  acc_cells <- matrix(0, n_sim, nlyr - 1)

  occ_count <- lapply(seq_len(nlyr - 1), function(k) numeric(nc))
  for (j in seq_len(n_sim)) {
    src <- occ_bin
    for (k in seq_len(nlyr - 1)) {
      fk <- future[[k + 1]]
      is_occ  <- terra::values(src, mat = FALSE) %in% TRUE
      is_suit <- terra::values(fk, mat = FALSE) >= thr
      is_cand <- is_suit & !is_occ; is_cand[is.na(is_cand)] <- FALSE
      ci <- which(is_cand)
      if (!length(ci) || !any(is_occ)) next
      dvk <- terra::values(.distance_km_raster(fk, src), mat = FALSE)[ci]
      ak <- rates[j] >= .critical_exponential_rate(dvk, elapsed_years[k])
      occ_count[[k]][ci[ak]] <- occ_count[[k]][ci[ak]] + 1
      sat[j, k] <- all(ak)
      acc_cells[j, k] <- sum(ak)
      # 该步之后：源 = 原源 ∪ 新可达
      new_src <- src
      if (length(ci[ak])) terra::values(new_src)[ci[ak]] <- 1
      src <- new_src
    }
  }

  mk <- function(cnt) { r <- future[[2]]; w <- cnt / n_sim; terra::values(r) <- w; r }
  acc_rasters <- lapply(seq_len(nlyr - 1), function(k) mk(occ_count[[k]]))
  names(acc_rasters) <- paste0("occupancy_prob_step", seq_len(nlyr - 1))

  p_sat <- mean(sat[, nlyr - 1])
  list(
    occupancy_probability = terra::rast(acc_rasters),
    saturation_probability = p_sat,
    saturation_mcse = sqrt(p_sat * (1 - p_sat) / n_sim),
    saturation_probability_by_step = colMeans(sat),
    accessible_cells_by_step = acc_cells,
    n_sim = n_sim, seed = seed, uncertainty_spec = uncertainty,
    kernel = "exponential", elapsed_years = elapsed_years,
    metadata = list(package = "spatioSDM", stage = 3,
                    note = "one latent rate per trajectory (species-level uncertainty)")
  )
}

# 组合质心：源像元 + 该 draw 可达的候选像元。
# 必须**按像元数加权**：源有 n_source 个像元，可达候选有 length(accessible) 个。
# （早前版本把源质心当作单行与候选等权，会把质心拽向候选簇——已修正。）
.combined_centroid <- function(source_centroid, n_source, future, cand_idx, accessible) {
  if (!any(accessible)) return(source_centroid)
  acc_xy <- terra::xyFromCell(future, cand_idx[accessible])
  (n_source * source_centroid + colSums(acc_xy)) / (n_source + nrow(acc_xy))
}

.centroid_shift_km <- function(clon, clat, source_centroid, iso) {
  if (anyNA(source_centroid)) return(rep(NA_real_, length(clon)))
  if (iso) {
    # haversine（km）
    lon1 <- source_centroid[1]; lat1 <- source_centroid[2]
    R <- 6371; rad <- function(d) d * pi / 180
    dlon <- rad(clon - lon1); dlat <- rad(clat - lat1)
    a <- sin(dlat / 2)^2 + cos(rad(lat1)) * cos(rad(clat)) * sin(dlon / 2)^2
    2 * R * asin(pmin(sqrt(a), 1))
  } else {
    lu <- 1  # 投影：坐标单位线性，/1000 得 km
    sqrt((clon - source_centroid[1])^2 + (clat - source_centroid[2])^2) * lu / 1000
  }
}

.metric_table <- function(named_vectors) {
  rows <- lapply(names(named_vectors), function(nm) {
    v <- named_vectors[[nm]]
    data.frame(metric = nm, mean = if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE),
               sd = stats::sd(v, na.rm = TRUE),
               q05 = stats::quantile(v, 0.05, na.rm = TRUE, names = FALSE),
               q25 = stats::quantile(v, 0.25, na.rm = TRUE, names = FALSE),
               median = stats::median(v, na.rm = TRUE),
               q75 = stats::quantile(v, 0.75, na.rm = TRUE, names = FALSE),
               q95 = stats::quantile(v, 0.95, na.rm = TRUE, names = FALSE),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

.classification_probabilities <- function(F50v) {
  cls <- vapply(F50v, .classify_limitation, character(1))
  lv <- c("strongly limited", "partially limited", "weakly limited",
          "near saturation", "binary saturated")
  if (all(is.na(cls))) return(stats::setNames(rep(NA_real_, length(lv)), lv))
  vapply(lv, function(l) mean(cls == l, na.rm = TRUE), numeric(1))
}
