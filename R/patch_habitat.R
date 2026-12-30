#' Estimate a regularised habitat reference from calibration surveys
#' @export
patch_habitat <- function(hits, visits = NULL, network = NULL, covariates = NULL,
                          penalty = 4, detection = NULL) {
  if (!.positive_scalar(penalty)) stop("penalty must be positive.")
  y <- .patch_data(hits, visits, NULL)
  h <- y$hits
  v <- y$visits
  n <- nrow(h)
  if (is.null(detection)) {
    # The conditional chance of a second detection given a first detection,
    # pooled over ordered pairs of visits with two pseudo-successes.
    detection <- if (any(v > 1)) (2 + sum(h*(h-1)))/(4 + sum(h*(v-1))) else 1
  }
  if (!.positive_scalar(detection) || detection > 1)
    stop("detection must be one positive probability.")
  trials <- rowSums(1 - (1 - detection)^v)
  successes <- rowSums(h > 0)
  keep <- trials > 0
  fraction <- (successes + .5)/(trials + 1)
  center <- min(.995, (sum(successes) + .5)/(sum(trials) + 1))
  baseline <- rep(center, n)
  if (!is.null(covariates)) {
    x <- as.matrix(covariates)
    .patch_check(x, "covariates", lo = -Inf)
    if (nrow(x) != n) stop("One covariate row is required per site.")
    x <- sweep(x, 2, colMeans(x[keep, , drop = FALSE]))
    rms <- sqrt(colMeans(x[keep, , drop = FALSE]^2))
    x <- sweep(x, 2, ifelse(rms > 0, rms, 1), "/")
    x[, rms == 0] <- 0
    x[] <- pmin(3, pmax(-3, x))
    # Ridge-scored quasi-binomial mean. Weights cap a long site's leverage.
    base <- stats::qlogis(center)
    beta <- numeric(ncol(x))
    weight <- pmin(trials, 10)
    target <- pmin(fraction, 1)
    for (i in seq_len(30)) {
      p <- stats::plogis(base + drop(x %*% beta))
      info <- crossprod(x, x * (weight * p * (1 - p))) + diag(penalty, ncol(x))
      score <- drop(crossprod(x, weight * (target - p))) - penalty * beta
      step <- drop(solve(info, score))
      beta <- beta + step/max(1, max(abs(step)))
      if (max(abs(step)) < 1e-7) break
    }
    baseline <- stats::plogis(base + drop(x %*% beta))
  }
  habitat <- baseline
  if (!is.null(network)) {
    .patch_net(network, n)
    # A node never directly supplies its own residual. Unknown sites carry
    # no residual at all. A weakly connected node stays close to baseline.
    residual <- (pmin(trials, successes) - trials*baseline)/(1 + trials)
    habitat <- baseline + .8 * drop(patch_pressure(network, residual+1) -
                                      patch_pressure(network, rep(1,n)))
  }
  list(habitat = pmin(.995, pmax(.005, habitat)), detection = detection,
       baseline = baseline, surveys = rowSums(v))
}
