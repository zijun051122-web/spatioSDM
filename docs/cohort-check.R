# From the repository root: Rscript --vanilla docs/cohort-check.R
# Fixed artificial cases only. No empirical test data or package installation.
local({
  for (name in c("arrival", "speed_kernel", "transfer_kernel", "transport_kernel",
                 "block_kernel", "envelope_kernel"))
    sys.source(file.path("R", paste0(name, ".R")), envir = environment())
  grid <- sort(c((0:32) / 32, .99, .998))

  certify <- function(h, target, lambda, p, budget, raw) {
    b <- h$b
    n <- length(b)
    H <- h$H
    u <- h$mu
    # Use the first/last bin to eliminate the equality constraints. No QR
    # transform, barrier schedule, or multipliers from the primal solver.
    us <- (u[-c(1, n)] - u[1]) / (u[n] - u[1])
    N <- rbind(us - 1, diag(n - 2L), -us)
    d <- raw - b
    corrected <- drop(N %*% d[-c(1,n)])
    eq <- max(abs(c(sum(d), sum(d * u), d - corrected)))
    d <- corrected
    M <- outer(u, u, pmin)
    B <- sweep(M, 2, p * drop(H %*% b), "-")
    # Include the redundant last constraint as a check, but avoid
    # duplicating it when choosing multipliers.
    margin <- budget + 2 * drop(B %*% d) - p * sum(d * (H %*% d))
    floor_margin <- .99 * b + d
    slack <- c(floor_margin, margin[-n])
    stopifnot(eq < 1e-11, min(slack, margin) >= 0)
    R <- H + diag(lambda / b)
    c0 <- target - drop(H %*% b)
    grad <- 2 * drop(crossprod(N, R %*% d - c0))
    J <- rbind(-diag(n), -2 * sweep(B[-n,,drop=FALSE], 2, p * drop(H %*% d), "-")) %*% N
    A <- crossprod(N, R %*% N)
    # Minimize a convenient upper bound for the duality gap. Every
    # nonnegative multiplier is valid even if this optimization is inexact.
    F <- forwardsolve(t(chol(A)), cbind(grad, t(J)))
    v <- F[,1]
    W <- F[,-1,drop=FALSE]
    fn <- function(y) sum(slack * y) + sum((v + W %*% y)^2) / 4
    gr <- function(y) slack + drop(crossprod(W, v + W %*% y)) / 2
    y <- optim(numeric(length(slack)), fn, gr, method = "L-BFGS-B", lower = 0,
               control = list(factr = 0, pgtol = 1e-12, lmm = 20, maxit = 2000))$par
    stopifnot(min(y) >= 0)
    res <- drop(grad + crossprod(J, y))
    L <- A + p * sum(y[-seq_len(n)]) * crossprod(N, H %*% N)
    comp <- sum(slack * y)
    gap <- comp + sum(forwardsolve(t(chol(L)), res)^2) / 4
    obj <- sum(d * (R %*% d - 2 * c0))
    raw_d <- raw - b
    raw_obj <- sum(raw_d * (R %*% raw_d - 2 * c0))
    stopifnot(abs(obj - raw_obj) < 1e-11, obj <= 1e-11)
    # Compare the candidate to a feasible step toward the Gamma reference.
    D <- sum(d * (R %*% d))
    a <- if (D > 0) min(1, sqrt((gap + 1e-13) / D)) else 1
    loss <- sum(d * (H %*% d - 2 * c0))
    check <- sum(d * (H %*% d)) + 2 * lambda * sum(d^2/b) - a * D - (gap + 1e-13)/a
    stopifnot(-loss + 1e-12 >= check)
    c(eq = eq, floor_min = min(floor_margin), cap_min = min(margin), obj = obj,
      stat = max(abs(res)), comp = comp, gap = gap)
  }

  # Integrate each bin's conditional survivor using ordinary x coordinates.
  # On its own bin it is a truncated tail. Before/after that bin it is 1/0.
  audit_basis <- function(h, z, prob) {
    k <- h$shape
    q <- qgamma(grid, shape = k, scale = 1/k)
    n <- length(h$b)
    m <- h2 <- target <- numeric(n)
    for(i in seq_len(n)) {
      lo <- q[i]
      hi <- q[i+1L]
      surv <- function(x) (pgamma(x, k, scale = 1/k, lower.tail = FALSE) -
                              (1-grid[i+1L])) / (grid[i+1L]-grid[i])
      area <- function(fun, a, b)
        integrate(fun, a, b, rel.tol = 2e-11, abs.tol = 3e-14, subdivisions = 400L)$value
      m[i] <- lo + area(surv, lo, hi)
      h2[i] <- lo + area(function(x) surv(x)^2, lo, hi)
      # Integral of the conditional survivor to each standardized outcome.
      tmp <- pmin(z, lo)
      tmp[z >= hi] <- m[i]
      j <- which(z > lo & z < hi)
      if (length(j)) {
        val <- unique(z[j])
        tmp[j] <- lo + vapply(val, function(v) area(surv, lo, v), numeric(1))[match(z[j], val)]
      }
      target[i] <- sum(tmp * prob)
    }
    # For two disjoint bins the earlier survivor is zero wherever the later
    # survivor falls below one.
    H <- outer(m, m, pmin)
    diag(H) <- h2
    list(err = max(abs(c(h$mu - m, h$H - H))), target = target)
  }

  audit_loss <- function(spec) {
    par <- spec$parameters
    w <- par$weights
    p <- par$positive
    k <- par$shape
    q <- qgamma(grid, shape = k, scale = 1 / k)
    # Independent piecewise-linear survivor map on the Gamma tail axis.
    trans <- approxfun(rev(1 - grid), c(0, cumsum(rev(w))), rule = 2)
    base <- function(x) pgamma(x, k, scale = 1 / k, lower.tail = FALSE)
    fit <- function(x) trans(base(x))
    quadrature <- function(fn, cuts) {
      vapply(seq_len(length(cuts)-1L), function(i)
        integrate(fn, cuts[i], cuts[i+1L], abs.tol = 1e-13, rel.tol = 2e-11,
                  subdivisions = 400L)$value, numeric(1))
    }
    # Evaluate squared CDF below, squared survival above y. Integrate separately
    # at every bin boundary and at the observation itself.
    r <- spec$annual_mean
    times <- c(1, 2, 4, 1, 5, 3, 1)
    R <- r * times^par$power
    z <- c(0, .0001, .1, .9, 1, 3, 16)
    y <- R * z / p
    direct <- function(S) vapply(seq_along(z), function(i) {
      cuts <- sort(unique(c(q, z[i])))
      sum(quadrature(function(x) (as.numeric(x < z[i]) - p * S(x))^2, cuts)) * R[i] / p
    }, numeric(1))
    old <- direct(base)
    new <- direct(fit)
    score <- transport_crps(spec, y, times)
    err <- max(abs(c(score$gamma - old, score$transport - new,
                     score$gain - (old - new))) / rep(R, 3))
    # g'(z) is twice the survivor difference. Find every interior sign change
    # in the tail probability coordinate and integrate to each extremum.
    roots <- numeric()
    taildiff <- function(t) trans(t) - t
    for (i in seq_len(length(w))) {
      interval <- 1 - grid[c(i+1L, i)]
      if (prod(taildiff(interval)) < 0)
        roots <- c(roots, uniroot(taildiff, interval, tol = 1e-14)$root)
    }
    all_nodes <- sort(unique(c(q, qgamma(roots, k, scale = 1 / k, lower.tail = FALSE))))
    at_zero <- p * sum(quadrature(function(x) base(x)^2 - fit(x)^2, q))
    gains <- at_zero + 2 * c(0, cumsum(quadrature(function(x) fit(x) - base(x), all_nodes)))
    extremes <- max(abs(c(min(gains) - score$lower[1] / r, max(gains) - score$upper[1] / r)))
    metrics <- c(mean_err = abs(sum(quadrature(fit, q)) - 1), loss_err = err,
                 range_err = extremes, worst = min(gains), harm = spec$fit$harm,
                 cap = spec$fit$budget * spec$fit$trust)
    stopifnot(metrics["mean_err"] < 1e-9, err < 1e-8, extremes < 2e-9,
              min(gains) + spec$fit$harm >= -2e-9, spec$fit$harm <= metrics["cap"] + 1e-10)
    metrics
  }

  audit_model <- function(x, year = NULL, power = 1, group = NULL) {
    time <- rep_len(1:3, length(x))
    spec <- fit_envelope_kernel(x * time^power, time, year = year, power = power, group = group)
    f <- spec$fit
    h <- spec$parameters$basis
    p <- spec$parameters$positive
    wt <- rep(1 / length(x), length(x))
    if (!is.null(year)) {
      periods <- sort(unique(year))
      age <- length(periods) - match(year, periods)
      local <- exp(-log(2) * age / max(2, sqrt(length(periods))))
      wt <- (wt + local / sum(local)) / 2
    }
    positive <- x > 0
    z <- x[positive] * sum(wt[positive]) / sum(x * wt)
    prob <- wt[positive] / sum(wt[positive])
    observed <- audit_basis(h, z, prob)
    stopifnot(observed$err < 1e-9, abs(sum(wt[positive]) - p) < 1e-12,
              abs(sum(x * wt) - spec$annual_mean) < 1e-12)
    # Check the deployed solution using direct numerical integration. Undo
    # the final shrinkage before assessing optimality of the internal solve.
    d <- spec$parameters$weights - h$b
    H <- h$H
    c0 <- observed$target - H %*% h$b
    gain <- p * sum(d * (2 * c0 - H %*% d))
    e <- abs(gain - f$training_gain)
    stopifnot(e < 1e-9, min(spec$parameters$weights / h$b) >= .01 - 1e-11)
    info <- c(k = h$shape, p = p, quad_err = observed$err, train_err = e, audit_loss(spec))
    if (sum(positive) < 3L) {
      stopifnot(all(d == 0))
      return(list(info = info, dual = NULL))
    }
    model_t <- drop(crossprod(prob, matrix(.transport_m(z, h), nrow = length(z))))
    stopifnot(max(abs(observed$target - model_t)) < 1e-10)
    sol <- h$b + d / f$trust
    cert <- certify(h, model_t, f$lambda, p, f$budget, sol)
    list(info = info, dual = cert)
  }
  x <- c(0, .05, .07, .08, .2, 1, .01, 0, .2, .4, .4, 4,
         0, 0, 0, .22, .25, .4, .01, .05, .1, .2, .3, 5)
  fits <- list(
    grouped = audit_model(x, power = .75, group = rep(1:8, times = 3L)),
    recent = audit_model(x, year = rep(2001:2004, each = 6L), group = rep(1:8, times = 3L)),
    low_shape = audit_model(c(rep(1e-6, 175), 1)),
    high_shape = audit_model(rep(1, 16)),
    sparse = audit_model(c(rep(0, 90), .1, .3, 1, 1.1, 2)),
    no_fit = audit_model(c(0, 0, .5, 2))
  )
  info <- do.call(rbind, lapply(fits, "[[", "info"))
  dual <- do.call(rbind, lapply(fits, "[[", "dual"))
  print(info)
  print(dual)

  stress <- function(k, p, lambda, z, budget = .08) {
    h <- .transport_basis(k, grid)
    z <- z / mean(z)
    t <- colMeans(.transport_m(z, h))
    w <- .envelope_solve(h, t, lambda, p, budget)
    certify(h, t, lambda, p, budget, w)
  }
  stress_test <- rbind(low = stress(.03, 1, .001, c(rep(1e-6, 175), 1)),
              high = stress(200, 1, .0003, rep(1, 100)),
              dual = stress(1, 1, 1e-4, rep(1, 20)),
              atom = stress(.5, .01, .0001, c(.01,.02,.03,.04,100)),
              tight = stress(.5, .99, .0001, c(.01,.02,.03,.04,100), 1e-5),
              skew = stress(.7, .99, .0001, c(.01,.02,.03,.04,100)))
  print(stress_test)
  checks <- rbind(dual, stress_test)
  stopifnot(nrow(checks) == 11L, max(checks[, "stat"]) < 1e-4,
            max(checks[, "gap"]) < 1e-7,
            any(checks[, "floor_min"] < 1e-8), any(checks[, "cap_min"] < 1e-8))
  cat("Maximum absolute objective-gap estimate, public models and stress tests:",
      max(dual[, "gap"]), max(stress_test[, "gap"]), "\n")

  exponential <- function() {
    h <- .transport_basis(1, grid)
    target <- .transport_m(1, h)
    w <- .envelope_solve(h, target, .0001, 1, .08)
    ans <- .transport_spec(1, list(positive = 1, zero = 0, power = 1,
                                    shape = 1, basis = h, weights = w))
    y <- c(0, .1, 1, 2, 10)
    out <- transport_crps(ans, y)
    stopifnot(max(abs(out$gamma - (y - 1.5 + 2 * exp(-y)))) < 1e-12,
              out$gain[1] < -.07, out$gain[3] > .12, min(out$lower) >= -.08 - 1e-9)
    print(cbind(y, out))
    # At extremely large distances the two raw scores can round to the
    # same value. Evaluate the analytic difference, not a subtraction.
    far <- transport_crps(ans, 1e17)
    stopifnot(abs(far$gain - out$gain[1]) < 1e-10)
    print(c(analytic = far$gain, subtraction = far$gamma - far$transport))
  }
  exponential()
})
