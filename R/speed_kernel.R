# Each vertex has mean one. Allow either a single speed distribution or
# a balanced pair of slower and faster components of the same shape.
.speed_basis <- function() {
  a <- c(1, 2, 4, 8, 16)
  m <- c(1, 1/8, 1/4, 1/2, 2, 4, 8)
  shape <- rep(a, length(m))
  mu <- rep(m, each = length(a))
  A <- diag(length(mu))[, seq_along(a), drop = FALSE]
  for (low in m[2:4]) for (high in m[5:7]) {
    block <- matrix(0, length(mu), length(a))
    block[mu == low, ] <- diag(length(a)) * (high - 1) / (high - low)
    block[mu == high, ] <- diag(length(a)) * (1 - low) / (high - low)
    A <- cbind(A, block)
  }
  # Gram integral of two survival functions = E[min(X_i, X_j)].
  rate <- shape / mu
  part <- outer(seq_along(rate), seq_along(rate), function(i, j) {
    mu[i] * stats::pbeta(rate[i] / (rate[i] + rate[j]), shape[i] + 1, shape[j])
  })
  list(shape = shape, mu = mu, A = A, gram = part + t(part))
}

.speed_integral <- function(y, shape, mu) {
  scale <- mu / shape
  mu * stats::pgamma(y, shape + 1, scale = scale) +
    y * stats::pgamma(y, shape, scale = scale, lower.tail = FALSE)
}

# Minimize w'G w - 2 b'w on the probability simplex. Add a violating
# vertex, optimize on the active face and step to the boundary if necessary.
# A tiny diagonal term stabilizes only the face solve. The certificate
# always uses the original objective, including for dependent vertices.
.speed_simplex <- function(G, b, tol = 1e-9) {
  w <- as.numeric(seq_along(b) == 1L)
  active <- 1L
  for (iter in seq_len(500L)) {
    g <- 2 * (drop(G %*% w) - b)
    gap <- max(0, sum(g * w) - min(g))
    if (gap <= tol) return(list(w = w, gap = gap))
    active <- union(active, which.min(g))
    for (pivot in seq_along(active)) {
      H <- G[active, active, drop = FALSE]
      diag(H) <- diag(H) + 1e-12
      K <- rbind(cbind(H, 1), c(rep(1, length(active)), 0))
      u <- solve(K, c(b[active], 1))[seq_along(active)]
      neg <- u < -1e-12
      if (!any(neg)) {
        w[] <- 0
        w[active] <- pmax(0, u)
        w <- w / sum(w)
        active <- which(w > 0)
        break
      }
      v <- w[active]
      fraction <- min(v[neg] / (v[neg] - u[neg]))
      w[active] <- pmax(0, v + fraction * (u - v))
      w[w < 1e-13] <- 0
      w <- w / sum(w)
      active <- which(w > 0)
    }
  }
  stop("Speed kernel optimization failed its optimality check.")
}

.speed_cdf <- function(d, par, mean, lower.tail) {
  y <- d / mean
  out <- y
  out[] <- 0
  for (j in seq_along(par$weight)) {
    out <- out + par$weight[j] * stats::pgamma(y, par$shape[j],
      scale = par$relative_mean[j] / par$shape[j], lower.tail = lower.tail)
  }
  out <- pmin(out, 1)
  out[which(d <= 0)] <- as.numeric(!lower.tail)
  out
}

.speed_q <- function(p, par, mean, lower.tail) {
  vapply(p, function(prob) {
    if (is.na(prob)) return(NA_real_)
    if (prob < 0 || prob > 1) return(NaN)
    if (prob == 0 || prob == 1) return(if ((prob == 0) == lower.tail) 0 else Inf)
    low <- if (prob <= .5) lower.tail else !lower.tail
    target <- min(prob, 1 - prob)
    br <- range(stats::qgamma(target, par$shape, scale = par$relative_mean / par$shape,
                               lower.tail = low))
    if (br[1] == br[2]) return(mean * br[1])
    # Widen the bracket against roundoff at a component quantile.
    f <- function(z) .speed_cdf(exp(z), par, 1, low) - target
    lo <- log(max(.Machine$double.xmin, br[1])) - 1
    hi <- log(br[2]) + 1
    if (low && f(lo) >= 0) return(0)
    mean * exp(stats::uniroot(f, c(lo, hi), tol = 1e-12)$root)
  }, numeric(1), USE.NAMES = FALSE)
}

.speed_spec <- function(r, par, fit = NULL) {
  force(r)
  force(par)
  cdf <- function(d, lower.tail = TRUE) .speed_cdf(d, par, r, lower.tail)
  q <- function(p, lower.tail = TRUE) .speed_q(p, par, r, lower.tail)
  cv <- sqrt(sum(par$weight * par$relative_mean^2 * (1 + 1/par$shape)) - 1)
  cuts <- q(c(.1, .5, .9, .99))
  structure(list(kernel = "speed-mixture", annual_mean = r, parameters = par,
    annual = list(mean = r, sd = r * cv, cv = cv, median = cuts[2],
                  q10 = cuts[1], q50 = cuts[2], q90 = cuts[3], q99 = cuts[4]), fit = fit),
    class = "dispersal_kernel_spec", annual_cdf = cdf, annual_q = q)
}

.speed_fit <- function(x, penalty, basis, keep = seq_len(ncol(basis$A))) {
  r <- mean(x)
  y <- x / r
  if (any(!is.finite(y))) stop("Normalized distances outside numerical range.")
  A <- basis$A[, keep, drop = FALSE]
  G <- crossprod(A, basis$gram %*% A)
  b <- vapply(seq_along(basis$mu), function(i)
    mean(.speed_integral(y, basis$shape[i], basis$mu[i])), numeric(1))
  b <- drop(crossprod(A, b))
  # Divide the whole objective by 1+penalty for stable scaling.
  target <- b / (1 + penalty) + (penalty / (1 + penalty)) * G[, 1]
  opt <- .speed_simplex(G, target)
  w <- opt$w
  raw <- drop(A %*% w)
  ix <- which(raw > 0)
  pars <- list(shape = basis$shape[ix], relative_mean = basis$mu[ix],
               weight = raw[ix] / sum(raw[ix]))
  loss <- function(v) 1 + sum(v * (drop(G %*% v) - 2*b))
  e <- as.numeric(seq_along(w) == 1L)
  list(par = pars, r = r, fit = list(n = length(y), penalty = penalty,
    crps = r * loss(w), exponential_crps = r * loss(e),
    separation = r * sum((w - e) * drop(G %*% (w-e))), gap = opt$gap))
}

#' Fit a mean-preserving mixture of persistent dispersal speeds
#' @export
fit_speed_kernel <- function(distance, elapsed_years = 1, penalty = NULL) {
  if (!is.numeric(distance) || !is.null(dim(distance)) || !length(distance) ||
      any(!is.finite(distance) | distance < 0) || !any(distance > 0)) {
    stop("distance must be a finite non-negative vector with at least one positive value.")
  }
  if (!.arrival_years(elapsed_years) || !is.null(dim(elapsed_years)) ||
      !length(elapsed_years) %in% c(1L, length(distance))) {
    stop("elapsed_years must be positive whole years, one or one per distance.")
  }
  if (is.null(penalty)) penalty <- 1 / sqrt(length(distance))
  if (!is.numeric(penalty) || length(penalty) != 1L || !is.finite(penalty) || penalty < 0) {
    stop("penalty must be one finite non-negative number.")
  }
  x <- distance / elapsed_years
  if (mean(x) <= 0) stop("Mean speed underflow.")
  model <- .speed_fit(x, penalty, .speed_basis())
  .speed_spec(model$r, model$par, model$fit)
}
