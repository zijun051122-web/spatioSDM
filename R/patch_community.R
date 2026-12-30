# User-specified, age-structured scenario model. This is a separate
# mechanistic projection, not an estimator of ages from survey histories.
.patch_cube <- function(x, n, k, steps, label, hi = 1) {
  .patch_check(x, label, hi)
  if (is.null(dim(x)) && length(x) %in% c(1L, k))
    return(array(rep(x, each = n), c(n, k, steps)))
  if (is.matrix(x) && nrow(x) == n && ncol(x) == k)
    return(array(x, c(n, k, steps)))
  if (length(dim(x)) != 3L || any(dim(x) != c(n, k, steps)))
    stop(label, " must be a scalar, species vector, site-by-species matrix or scenario array.")
  x
}

#' Project recruitment, a propagule bank and interspecific competition
#' @export
project_patch_community <- function(network, adults, steps, juveniles = 0, bank = 0,
                                    habitat = 1, competition = NULL, capacity = 10,
                                    fecundity = 1, dispersal = .3, germination = .5,
                                    dormancy = .5, establishment = .5,
                                    maturation = .5, juvenile_survival = .7,
                                    adult_survival = .8, external = 0,
                                    mode = c("transport", "pressure")) {
  mode <- match.arg(mode)
  if (!is.matrix(adults)) stop("adults must be a site-by-species matrix.")
  .patch_check(adults, "adults")
  steps <- .range_count(steps, "steps")
  n <- nrow(adults)
  k <- ncol(adults)
  if (inherits(network, "spatioSDM_network")) network <- rep(list(network), k)
  if (!is.list(network) || length(network) != k) stop("Supply one network or one per species.")
  for (net in network) .patch_net(net, n)
  if (is.null(competition)) competition <- diag(k)
  .patch_check(competition, "competition")
  if (!is.matrix(competition) || nrow(competition) != k || ncol(competition) != k)
    stop("competition must be a species-by-species matrix.")
  cube <- function(x, label, hi = 1) .patch_cube(x, n, k, steps, label, hi)
  H <- cube(habitat, "habitat")
  K <- cube(capacity, "capacity", Inf)
  F <- cube(fecundity, "fecundity", Inf)
  D <- cube(dispersal, "dispersal")
  G <- cube(germination, "germination")
  B <- cube(dormancy, "dormancy")
  E <- cube(establishment, "establishment")
  M <- cube(maturation, "maturation")
  S <- cube(juvenile_survival, "juvenile_survival")
  P <- cube(adult_survival, "adult_survival")
  X <- cube(external, "external", Inf)
  A <- adults
  J <- matrix(.patch_cube(juveniles, n, k, 1, "juveniles", Inf), n, k)
  L <- matrix(.patch_cube(bank, n, k, 1, "bank", Inf), n, k)
  fields <- c("arrival", "bank", "recruits", "establishment", "juveniles", "adults",
              "emigrants")
  out <- setNames(lapply(fields, function(z)
    array(0, c(n, k, steps), dimnames = list(rownames(A), colnames(A),
                                              paste0("t+", seq_len(steps))))), fields)
  for (t in seq_len(steps)) {
    at <- function(x) matrix(x[, , t], n, k)
    seed <- at(F) * A
    emigrants <- at(D) * seed
    arrival <- at(X)
    for (s in seq_len(k)) {
      arrival[, s] <- arrival[, s] + patch_pressure(network[[s]], emigrants[, s], mode)[, 1]
    }
    pool <- L + (seed - emigrants) + arrival
    # Competition[i,j] is the effect of species j on recruitment of i.
    crowd <- (A + J) %*% t(competition)
    cap <- at(K)
    free <- ifelse(cap > 0, cap/(cap + crowd), 0)
    recruits <- pool * at(G) * at(E) * at(H) * free
    L <- pool * (1 - at(G)) * at(B)
    survivors <- J * at(S)
    A <- A * at(P) + survivors * at(M)
    J <- survivors * (1 - at(M)) + recruits
    if (any(!is.finite(A + J + L))) stop("Population overflow at step ", t, ".")
    out$arrival[, , t] <- arrival
    out$emigrants[, , t] <- emigrants
    out$bank[, , t] <- L
    out$recruits[, , t] <- recruits
    out$establishment[, , t] <- -expm1(-recruits)
    out$juveniles[, , t] <- J
    out$adults[, , t] <- A
  }
  out
}

#' Generate closed replicate visits from a non-negative abundance index
#' @export
sample_patch_surveys <- function(intensity, visits = 1, detection = 1) {
  if (!is.matrix(intensity)) stop("Use a site-by-step matrix for intensity.")
  .patch_check(intensity, "intensity")
  n <- nrow(intensity)
  times <- ncol(intensity)
  v <- .patch_field(visits, n, times, "visits", Inf)
  p <- .patch_field(detection, n, times, "detection")
  if (any(v != floor(v))) stop("visits must be non-negative integers.")
  animals <- matrix(stats::rpois(length(intensity), intensity), n, times,
                    dimnames = dimnames(intensity))
  hits <- matrix(stats::rbinom(length(v), v, p * (animals > 0)), n, times,
                 dimnames = dimnames(intensity))
  count <- animals
  count[hits == 0] <- NA_real_
  hits[v == 0] <- NA_real_
  list(abundance = animals, occupancy = animals > 0, hits = hits, count = count, visits = v)
}
