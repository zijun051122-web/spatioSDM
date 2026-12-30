# Directed links have receivers in rows and donors in columns. Distance
# probabilities weight links, they are not a density per unit area.

.patch_check <- function(x, label, hi = Inf, lo = 0) {
  if (!is.numeric(x) || !length(x) || any(!is.finite(x)) || any(x < lo | x > hi))
    stop("Invalid values in ", label, ".")
  invisible(x)
}

.patch_field <- function(x, n, t, label, hi = 1, lo = 0) {
  .patch_check(x, label, hi, lo)
  if (is.null(dim(x)) && length(x) %in% c(1L, n)) return(matrix(x, n, t))
  if (!is.matrix(x) || nrow(x) != n || ncol(x) != t)
    stop(label, " must be a scalar, a site vector or a site-by-step matrix.")
  x
}

#' Construct a directed network for site-based range dynamics
#' @export
patch_network <- function(xy = NULL, scale = NULL, kernel = "dual",
                          permeability = NULL, donors = NULL, links = NULL,
                          max_distance = Inf, block_size = 256L) {
  if (is.null(links)) {
    xy <- as.matrix(xy)
    .patch_check(xy, "xy", lo = -Inf)
    if (ncol(xy) != 2L) stop("xy must have two projected coordinate columns.")
    n <- nrow(xy)
    spec <- inherits(kernel, "dispersal_kernel_spec")
    if (spec) {
      if (!is.null(scale)) stop("Kernel specifications already set the scale.")
    } else {
      if (!.positive_scalar(scale)) stop("Supply a positive distance scale.")
      kernel <- match.arg(kernel, c("dual", "exponential", "power"))
    }
    if (!is.numeric(max_distance) || length(max_distance) != 1L ||
        is.na(max_distance) || max_distance <= 0) stop("Invalid max_distance.")
  } else {
    if (!is.null(xy) || !is.null(scale) || !missing(kernel) || !missing(max_distance))
      stop("Use either links or the distance arguments.")
    .patch_check(links, "links")
    if (!is.matrix(links) || nrow(links) != ncol(links) || any(diag(links) != 0))
      stop("links must be square with zero diagonal.")
    n <- nrow(links)
  }
  if (is.null(donors)) donors <- rep(TRUE, n)
  if (!is.logical(donors) || length(donors) != n || anyNA(donors) || !is.null(dim(donors)))
    stop("donors must be a logical site vector.")
  if (!is.null(permeability)) {
    .patch_check(permeability, "permeability", 1)
    if (!is.matrix(permeability) || nrow(permeability) != n || ncol(permeability) != n)
      stop("permeability must be a square site-by-site matrix.")
  }
  step <- min(.range_count(block_size, "block_size"), max(1L, floor(1e6/n)))
  outgoing <- numeric(n)
  parts <- lapply(seq.int(1L, n, by = step), function(a) {
    i <- a:min(n, a + step - 1L)
    if (is.null(links)) {
      d <- sqrt(outer(xy[i, 1], xy[, 1], "-")^2 + outer(xy[i, 2], xy[, 2], "-")^2)
      if (any(!is.finite(d))) stop("Coordinate differences overflowed.")
      if (spec) {
        w <- matrix(kernel_survival(as.numeric(d), kernel, 1L), length(i), n)
      } else {
        z <- d/scale
        w <- switch(kernel, dual = .survey_tail(z, "dual", 1),
                    exponential = exp(-z), power = 1/(1 + z)^2)
      }
      w[d > max_distance] <- 0
      w[cbind(seq_along(i), i)] <- 0
    } else w <- links[i, , drop = FALSE]
    w[, !donors] <- 0
    outgoing <<- outgoing + colSums(w)
    denom <- rowSums(w)
    if (any(!is.finite(denom))) stop("Non-finite total link weights.")
    # Normalize before applying barriers. A severed route is a real loss.
    raw_donors <- NULL
    if (!is.null(permeability)) {
      # Keep sampling support separate from permeability. Computing this
      # before applying a barrier prevents it being counted as missing data.
      frac2 <- rowSums((w/ifelse(denom>0,denom,1))^2)
      raw_donors <- ifelse(frac2>0,1/frac2,0)
      w <- w * permeability[i, , drop = FALSE]
    }
    k <- which(w > 0, arr.ind = TRUE)
    list(to = i[k[, 1]], from = k[, 2], value = w[k], denom = denom,
         raw_donors = raw_donors)
  })
  combine <- function(key) unlist(lapply(parts, `[[`, key), use.names = FALSE)
  to <- as.integer(combine("to"))
  from <- as.integer(combine("from"))
  if (any(!is.finite(outgoing))) stop("Non-finite total source weights.")
  receiver_scale <- pmax(1, combine("denom"))
  source_scale <- pmax(1, outgoing)
  w <- as.numeric(combine("value"))/receiver_scale[to]
  # Use BLAS for small matrices, grouped edge sums for large sparse networks.
  dense <- sparse <- NULL
  if (n <= 512L) {
    dense <- matrix(0, n, n)
    dense[cbind(to, from)] <- w
  } else if (length(w) && requireNamespace("Matrix", quietly = TRUE)) {
    sparse <- Matrix::sparseMatrix(i = to, j = from, x = w, dims = c(n, n))
  }
  total <- sq <- released <- numeric(n)
  if (length(w)) {
    totals <- rowsum(cbind(w, w^2), to)
    total[as.integer(rownames(totals))] <- totals[, 1]
    sq[as.integer(rownames(totals))] <- totals[, 2]
    rest <- rowsum(as.numeric(combine("value"))/source_scale[from], from)
    released[as.integer(rownames(rest))] <- rest[, 1]
  }
  effective <- ifelse(sq > 0, total^2/sq, 0)
  raw <- if (is.null(permeability)) effective else combine("raw_donors")
  structure(list(n = n, to = to, from = from, weight = w, dense = dense, sparse = sparse,
                 source_scale = source_scale, receiver_scale = receiver_scale,
                 diagnostics = data.frame(incoming = total,
                    effective_donors = effective, isolated = total == 0,
                    coverage = pmin(1,combine("denom")), potential_donors = raw,
                    transferred_fraction = pmin(1, released))),
            class = "spatioSDM_network")
}

.patch_net <- function(network, n) {
  if (!inherits(network, "spatioSDM_network") || network$n != n)
    stop("Supply a patch_network with one node per site.")
}

#' Apply a patch network to one or several non-negative source fields
#' @export
patch_pressure <- function(network, source, mode = c("pressure", "transport")) {
  if (is.null(dim(source))) source <- as.matrix(source)
  if (!is.matrix(source)) stop("Use a vector or a site-by-field matrix.")
  .patch_check(source, "source")
  .patch_net(network, nrow(source))
  mode <- match.arg(mode)
  if (mode == "transport") {
    # Undo receiver normalisation and normalise by each donor's outbound
    # links before barriers. Reuse the same sparse matrix for both maps.
    if (is.null(network$source_scale)) stop("Rebuild the network for transport.")
    return(network$receiver_scale * patch_pressure(network, source / network$source_scale))
  }
  if (!is.null(network$dense)) return(network$dense %*% source)
  if (!is.null(network$sparse) && requireNamespace("Matrix", quietly = TRUE))
    return(as.matrix(network$sparse %*% source))
  y <- matrix(0, network$n, ncol(source))
  if (length(network$to)) {
    for (j in seq_len(ncol(source))) {
      a <- rowsum(network$weight * source[network$from, j], network$to)
      y[as.integer(rownames(a)), j] <- a[, 1]
    }
  }
  y
}
