# Shared inverse speed across the years of a trajectory. Conditional on
# lambda, the distances are iid Exp(lambda), with lambda ~ Gamma(k, b)
# in shape/rate notation. b=(k-1)*r fixes E[1/lambda] at r.
.arrival_scale <- function(annual_mean, shape) {
  if (!is.numeric(annual_mean) || length(annual_mean) != 1L ||
      !is.finite(annual_mean) || annual_mean <= 0) stop("Use a positive finite annual_mean.")
  if (!is.numeric(shape) || length(shape) != 1L || !is.finite(shape) || shape <= 1) {
    stop("Use finite shape > 1 for a finite mean speed.")
  }
  b <- (shape - 1) * annual_mean
  if (!is.finite(b) || b <= 0) stop("The mixing scale is outside the numerical range.")
  b
}

.arrival_years <- function(x) {
  is.numeric(x) && length(x) > 0 && all(is.finite(x) & x >= 1 & x == floor(x))
}

.log_mixed_reach <- function(d, n, b, k) {
  # Choose the smaller beta argument to retain precision near both endpoints.
  near <- d <= b
  x <- pmin(d, b) / pmax(d, b)
  x <- x / (1 + x)
  if (length(n) == 1L) n <- rep(n, length(d))
  out <- rep(NA_real_, length(d))
  j <- which(near)
  out[j] <- stats::pbeta(x[j], n[j], k, lower.tail = FALSE, log.p = TRUE)
  j <- which(!near)
  out[j] <- stats::pbeta(x[j], k, n[j], log.p = TRUE)
  out
}

# Use two beta tails to avoid subtracting a quantile close to one.
.mixed_quantile <- function(p, n, b, k, lower.tail) {
  b * stats::qbeta(p, n, k, lower.tail = lower.tail) /
    stats::qbeta(p, k, n, lower.tail = !lower.tail)
}

#' Reach under a shared, heterogeneous annual speed
#' @export
mixed_reach <- function(distance, elapsed_years, annual_mean, shape) {
  b <- .arrival_scale(annual_mean, shape)
  if (!is.numeric(distance) || any(distance < 0, na.rm = TRUE)) {
    stop("distance must be non-negative, in km.")
  }
  if (!.arrival_years(elapsed_years) ||
      (length(elapsed_years) != 1L && length(elapsed_years) != length(distance))) {
    stop("elapsed_years must contain positive integers, one or one per distance.")
  }
  exp(.log_mixed_reach(distance, elapsed_years, b, shape))
}


# Static and year-varying design columns. All columns prefixed "reach."
# are decreasing in distance, and their coefficients are constrained >= 0.
.arrival_static <- function(data, model, covariates, b, shape) {
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)) ||
      !all(c("distance", covariates) %in% names(data))) {
    stop("Supply a nonempty data frame with distance and all named covariates.")
  }
  d <- data[["distance"]]
  valid <- function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x))
  if (!valid(d) || any(d < 0)) stop("distance must contain finite non-negative km.")
  x <- matrix(numeric(0), nrow(data), 0L)
  if (model %in% c("exponential", "static", "annual", "mixed")) {
    x <- cbind(x, reach.linear = -d)
  }
  if (model %in% c("static", "mixed")) {
    x <- cbind(x, reach.local = .log_mixed_reach(d, 1, b, shape))
  }
  if (model == "power") x <- cbind(x, reach.power = -log1p(d))
  if (length(covariates)) {
    mat <- data[covariates]
    if (!all(vapply(mat, valid, logical(1)))) stop("Use finite numeric covariates.")
    names(mat) <- paste0("x.", covariates)
    x <- cbind(x, as.matrix(mat))
  }
  x
}

.arrival_dynamic <- function(d, year, model, b, shape, r) {
  z <- cbind(log_year = log(year))
  if (model == "mixed") {
    z <- cbind(z, reach.cumulative = .log_mixed_reach(d, year, b, shape))
  }
  if (model == "annual") {
    z <- cbind(z, reach.cumulative = stats::pgamma(d, year, scale = r,
                                                   lower.tail = FALSE, log.p = TRUE))
  }
  z
}

.arrival_standardize <- function(x, center = NULL, scale = NULL) {
  if (!ncol(x)) return(list(x = x, center = numeric(), scale = numeric()))
  if (any(!is.finite(x))) stop("Non-finite design. Check distances and reference scales.")
  if (is.null(center)) {
    center <- colMeans(x)
    scale <- apply(x, 2L, stats::sd)
    scale[!is.finite(scale) | scale == 0] <- 1
  }
  z <- sweep(sweep(x, 2L, center, "-"), 2L, scale, "/")
  if (any(!is.finite(z))) stop("Non-finite standardized data. Check scale of inputs.")
  list(x = z, center = center, scale = scale)
}

# Each observed year contributes either no detection (loss = exp(eta)),
# or first detection (loss = -log(1 - exp(-exp(eta)))).
.arrival_loss <- function(eta, hits) {
  loss <- score <- exp(eta)
  if (length(hits)) {
    v <- loss[hits]
    small <- v < 1e-8
    big <- v > 40
    mid <- !small & !big
    loss[hits[small]] <- -eta[hits[small]] + v[small] / 2
    score[hits[small]] <- -1 + v[small] / 2
    loss[hits[big]] <- exp(-v[big])
    score[hits[big]] <- -exp(eta[hits[big]] - v[big])
    lo <- mid & v <= log(2)
    hi <- mid & !lo
    loss[hits[lo]] <- -log(-expm1(-v[lo]))
    loss[hits[hi]] <- -log1p(-exp(-v[hi]))
    score[hits[mid]] <- -v[mid] / expm1(v[mid])
  }
  list(loss = sum(loss), score = score)
}

.arrival_species <- function(data) {
  sp <- data[["species"]]
  if (is.null(sp) || !is.null(dim(sp)) || anyNA(sp) || any(!nzchar(as.character(sp)))) {
    stop("Provide non-missing species identifiers.")
  }
  as.character(sp)
}

#' Estimate an annual first-detection model from right-censored monitoring
#' @export
fit_arrival <- function(data, covariates = character(),
                        model = c("mixed", "exponential", "static", "annual", "power", "none"),
                        annual_mean = 10, shape = 3, penalty = 1, species_penalty = 1) {
  model <- match.arg(model)
  b <- .arrival_scale(annual_mean, shape)
  if (!is.character(covariates) || anyNA(covariates) || anyDuplicated(covariates) ||
      any(covariates %in% c("event", "time", "species", "distance"))) {
    stop("covariates must name distinct additional predictors.")
  }
  positive <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
  if (!positive(penalty) || !positive(species_penalty)) stop("Use positive finite penalties.")
  static <- .arrival_standardize(.arrival_static(data, model, covariates, b, shape))
  time <- data[["time"]]
  event <- data[["event"]]
  if (!.arrival_years(time) || !is.null(dim(time)) || sum(time) > .Machine$integer.max) {
    stop("time must be positive whole years with total exposure in integer range.")
  }
  if (!(is.logical(event) || is.numeric(event)) || !is.null(dim(event)) ||
      !length(event) || !all(event %in% 0:1) || !any(event == 1) || sum(event) == sum(time)) {
    stop("event must be 0/1 with both detected and non-detected risk years.")
  }
  time <- as.integer(time)
  id <- rep.int(seq_len(nrow(data)), time)
  hits <- cumsum(time)[as.logical(event)]
  dynamic <- .arrival_standardize(.arrival_dynamic(data$distance[id], sequence(time),
                                                   model, b, shape, annual_mean))
  x <- cbind(intercept = 1, static$x)
  sp <- if ("species" %in% names(data)) .arrival_species(data) else character()
  groups <- unique(sp)
  if (length(groups)) {
    indicators <- outer(sp, groups, "==") * 1
    colnames(indicators) <- paste0("species.", groups)
    x <- cbind(x, indicators)
  }
  z <- dynamic$x
  ix <- seq_len(ncol(x))
  iz <- ncol(x) + seq_len(ncol(z))
  labels <- c(colnames(x), colnames(z))
  lambda <- ifelse(startsWith(labels, "species."), species_penalty, penalty)
  lambda[1L] <- 0
  lower <- ifelse(startsWith(labels, "reach."), 0, -Inf)
  initial <- numeric(length(labels))
  initial[1L] <- log(sum(event) / sum(time))
  # Reuse the most recent likelihood/gradient pair from L-BFGS-B.
  last <- result <- NULL
  evaluate <- function(par) {
    if (!identical(par, last)) {
      eta <- drop(x %*% par[ix])[id] + drop(z %*% par[iz])
      at <- .arrival_loss(eta, hits)
      gs <- rowsum(at$score, id, reorder = FALSE)
      g <- c(crossprod(x, gs), crossprod(z, at$score)) + lambda * par
      last <<- par
      result <<- list(value = at$loss + sum(lambda * par^2) / 2, gradient = g)
    }
    result
  }
  opt <- stats::optim(initial, function(p) evaluate(p)$value, function(p) evaluate(p)$gradient,
                      method = "L-BFGS-B", lower = lower,
                      control = list(maxit = 500L, factr = 1e5))
  if (opt$convergence != 0L) stop("Arrival fit failed to converge: ", opt$message)
  coef <- stats::setNames(opt$par, labels)
  structure(list(coefficients = coef, model = model, covariates = covariates,
                 species = groups, annual_mean = annual_mean, shape = shape,
                 penalty = penalty, species_penalty = species_penalty,
                 static = static[c("center", "scale")], dynamic = dynamic[c("center", "scale")],
                 objective = opt$value, n = nrow(data), events = sum(event), max_time = max(time)),
            class = "spatioSDM_arrival")
}

#' Cumulative probability of first detection by each horizon
#' @export
predict.spatioSDM_arrival <- function(object, newdata, horizon, ...) {
  if (!.arrival_years(horizon) || anyDuplicated(horizon) || max(horizon) > .Machine$integer.max) {
    stop("horizon must contain distinct positive whole years.")
  }
  b <- .arrival_scale(object$annual_mean, object$shape)
  raw <- .arrival_static(newdata, object$model, object$covariates, b, object$shape)
  x <- .arrival_standardize(raw, object$static$center, object$static$scale)$x
  beta <- object$coefficients
  eta <- rep(unname(beta[1L]), nrow(newdata))
  if (ncol(x)) eta <- eta + drop(x %*% beta[colnames(x)])
  if (length(object$species)) {
    sp <- .arrival_species(newdata)
    known <- sp %in% object$species
    eta[known] <- eta[known] + beta[paste0("species.", sp[known])]
  }
  H <- numeric(nrow(newdata))
  out <- matrix(0, nrow(newdata), length(horizon),
                dimnames = list(NULL, paste0("year_", horizon)))
  for (t in seq_len(max(horizon))) {
    raw <- .arrival_dynamic(newdata$distance, rep(t, nrow(newdata)), object$model,
                            b, object$shape, object$annual_mean)
    z <- .arrival_standardize(raw, object$dynamic$center, object$dynamic$scale)$x
    H <- H + exp(eta + drop(z %*% beta[colnames(z)]))
    if (t %in% horizon) out[, match(t, horizon)] <- -expm1(-H)
  }
  out
}
