# Local multiplicative smoothing, preserving the mean and the observed zero mass.
# For i and j with positive relative speeds x_i,x_j, A and B give the first
# (ordered) term of E[min(X_i,X_j)] and E[min(X_i,x_j)] respectively.
# Both integral matrices equal the corresponding term plus its transpose.
# Accumulate by held-out group in blocks to avoid an n-by-n allocation.
.adaptive_score <- function(x, id, h) {
  n <- length(x)
  ng <- max(id)
  sizes <- tabulate(id, nbins = ng)
  z <- which(x > 0)
  pos <- x[z]
  g <- id[z]
  a <- b <- aa <- bb <- numeric(ng)
  # Combine identical group/center pairs, including repeated distances.
  if (anyDuplicated(pos)) {
    key <- (match(pos, unique(pos)) - 1) * as.double(ng) + g
    take <- !duplicated(key)
    cnt <- tabulate(match(key, key[take]))
    pos <- pos[take]
    g <- g[take]
  } else cnt <- rep(1, length(pos))
  log_pos <- log(pos)
  add <- function(v, ix) {
    ans <- numeric(ng)
    sums <- rowsum(v, ix, reorder = FALSE)
    ans[as.integer(rownames(sums))] <- sums[, 1]
    ans
  }
  for (first in seq.int(1L, length(pos), by = 256L)) {
    i <- first:min(length(pos), first + 255L)
    same <- outer(g[i], g, "==")
    dif <- outer(-log_pos[i], log_pos, "+")
    weight <- outer(cnt[i] * pos[i], cnt)
    A <- weight * stats::pnorm((dif - h^2) / (sqrt(2)*h))
    B <- weight * stats::pnorm((dif - h^2/2) / h)
    a <- a + add(rowSums(A),g[i]) + add(colSums(A),g)
    b <- b + add(rowSums(B),g[i]) + add(colSums(B),g)
    aa <- aa + 2*add(rowSums(A*same),g[i])
    bb <- bb + 2*add(rowSums(B*same),g[i])
  }
  total <- sum(a)
  cross <- sum(b)
  c0 <- total/n^2
  m <- length(z)
  empirical <- sum(sort(x[z]) * (2*(m-seq_len(m))+1)) / n^2
  # The parts of the loss containing y are constant across bandwidths.
  cv <- if (ng == 1L) NA_real_ else {
    k <- n - sizes
    mean(x) + sum(sizes * (total-2*a+aa)/k^2 - 2*(b-bb)/k)/n
  }
  c(cv = cv, deviation = max(0,c0 - 2*cross/n^2 + empirical),
    c0 = c0, train = mean(x) - 2*cross/n^2 + c0)
}

.adaptive_survival <- function(d, par, r, lower.tail = FALSE) {
  z <- log(pmax(d, 0)) - log(r)
  out <- numeric(length(d))
  if (lower.tail) out[] <- par$zero
  h <- par$bandwidth
  for (j in seq_along(par$center)) {
    out <- out + par$weight[j] * stats::pnorm(z, log(par$center[j])-h^2/2, h,
                                              lower.tail = lower.tail)
  }
  out <- pmin(out, 1)
  if (lower.tail) {
    out[which(d < 0)] <- 0
    out[which(d == 0)] <- par$zero
  } else {
    # Raster reach uses >= at zero, including immobile trajectories.
    # For positive distances the theoretical upper tail is strictly
    # below the positive mass, even if a component rounds to one.
    out <- pmin(out, par$positive * (1 - .Machine$double.eps/2))
    out[which(d <= 0)] <- 1
  }
  out[which(d == Inf)] <- as.numeric(lower.tail)
  if (!is.null(dim(d))) dim(out) <- dim(d)
  out
}

.adaptive_q <- function(p, par, r, lower.tail = FALSE) {
  h <- par$bandwidth
  loc <- log(par$center) - h^2/2
  mass <- par$positive
  vapply(p, function(a) {
    if (is.na(a)) return(NA_real_)
    if (a < 0 || a > 1) return(NaN)
    if (if (lower.tail) a <= par$zero else a >= mass) return(0)
    u <- if (lower.tail) a - par$zero else mass - a
    v <- if (lower.tail) 1 - a else a
    if (v == 0) return(Inf)
    low <- u < v
    target <- min(u, v)
    # Solve on log distance, using the smaller tail.
    t <- stats::qnorm(target/mass, lower.tail = low)
    bounds <- range(loc) + h*t + c(-h,h)
    fn <- function(l) sum(par$weight*stats::pnorm(l, loc, h, lower.tail = low)) - target
    root <- stats::uniroot(fn, bounds, tol = 1e-12)$root
    exp(log(r)+root)
  }, numeric(1), USE.NAMES = FALSE)
}

.adaptive_spec <- function(r, par, fit = NULL) {
  force(r)
  force(par)
  cdf <- function(d, lower.tail = TRUE) .adaptive_survival(d, par, r, lower.tail)
  q <- function(p, lower.tail = TRUE) .adaptive_q(p, par, r, lower.tail)
  cv <- sqrt(max(0, sum(par$weight*par$center^2)*exp(par$bandwidth^2)-1))
  cuts <- q(c(.1,.5,.9,.99))
  structure(list(kernel = "adaptive", annual_mean = r, parameters = par,
    annual = list(mean = r, sd = r*cv, cv = cv, median = cuts[2],
                  q10 = cuts[1], q50 = cuts[2], q90 = cuts[3], q99 = cuts[4]),
    fit = fit), class = "dispersal_kernel_spec", annual_cdf = cdf, annual_q = q)
}

#' Fit a mean-preserving dispersal kernel with a point mass at zero
#' @export
fit_adaptive_kernel <- function(distance, elapsed_years = 1, group = NULL) {
  if (!is.numeric(distance) || !is.null(dim(distance)) || !length(distance) ||
      any(!is.finite(distance) | distance < 0) || !any(distance > 0)) {
    stop("distance must be a finite non-negative vector with at least one positive value.")
  }
  n <- length(distance)
  if (!.arrival_years(elapsed_years) || !is.null(dim(elapsed_years)) ||
      !length(elapsed_years) %in% c(1L,n)) {
    stop("elapsed_years must contain positive whole years, one or one per distance.")
  }
  if (is.null(group)) group <- seq_len(n)
  if (!is.atomic(group) || !is.null(dim(group)) || length(group)!=n ||
      anyNA(group) || any(!nzchar(as.character(group)))) {
    stop("group must contain one non-missing identifier per distance.")
  }
  id <- match(group, unique(group))
  x <- distance / elapsed_years
  r <- mean(x)
  if (r <= 0 || any(x[distance > 0]/r <= 0) || any(!is.finite(x/r))) {
    stop("Normalized speeds outside numerical range.")
  }
  x <- x/r
  mass <- sum((tabulate(id)/n)^2)
  cap <- mass/4
  bandwidth <- sort(unique(c(1/(4*n),.04,.08,.16,.32,.64,1.28)))
  scores <- t(vapply(bandwidth, function(h) .adaptive_score(x, id, h), numeric(4)))
  eligible <- scores[,"deviation"] <= cap + 1e-12
  if (!any(eligible)) stop("No admissible bandwidth. Check numerical range.")
  selected <- if (max(id)==1L) 1L else which.min(ifelse(eligible,scores[,"cv"],Inf))
  if (!eligible[selected]) stop("Minimum bandwidth failed the numerical check.")
  grid <- data.frame(bandwidth = bandwidth, crps = r*scores[,"cv"],
                     deviation = r*scores[,"deviation"], eligible = eligible)
  center <- sort(unique(x[x>0]))
  par <- list(center = center, weight = tabulate(match(x, center),length(center))/n,
              zero = mean(x==0), positive = mean(x>0), bandwidth = bandwidth[selected])
  .adaptive_spec(r, par, list(n = n, groups = max(id), effective_groups = 1/mass,
    cv = grid, selected = selected, crps = unname(r*scores[selected,"train"]),
    deviation = grid$deviation[selected], limit = r*cap, integral_squared = unname(r*scores[selected,"c0"])))
}
