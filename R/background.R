# Keep the smallest exponential clocks, stratified by round if requested.
# An item outside the first k can never re-enter on appending another block:
# inserting a smaller clock can only improve each stratum's r-th clock.
.bg_keep <- function(pool, cell, clock, bin, k) {
  if (k == 0L) return(NULL)
  cell <- c(pool$cell, cell)
  clock <- c(pool$clock, clock)
  bin <- c(pool$bin, bin)
  if (is.null(bin)) {
    ix <- order(clock, cell, method = "radix")
  } else {
    by_bin <- order(bin, clock, cell, method = "radix")
    starts <- !duplicated(bin[by_bin])
    rank <- integer(length(cell))
    rank[by_bin] <- seq_along(cell) - cummax(starts * (seq_along(cell)-1L))
    ix <- order(rank, clock, cell, method = "radix")
  }
  ix <- ix[seq_len(min(k, length(ix)))]
  list(cell = cell[ix], clock = clock[ix], bin = bin[ix])
}

.bg_bins <- function(x, lo, hi, categorical, nbins) {
  # Tuple keys avoid integer overflow or rounding collisions in mixed-radix IDs.
  cols <- lapply(seq_len(ncol(x)), function(j) {
    v <- x[, j]
    if (categorical[j]) return(v)
    if (hi[j] == lo[j]) return(rep.int(0L, length(v)))
    scale <- max(abs(lo[j]), abs(hi[j]))
    u <- (v/scale - lo[j]/scale) / (hi[j]/scale - lo[j]/scale)
    pmin(nbins - 1L, floor(nbins * u))
  })
  do.call(paste, c(cols, sep = ":"))
}

#' Sample background cells from a training domain
#'
#' See man/sample_background.Rd for interval definitions and effort weighting.
#' @export
sample_background <- function(env, occ, n = 1000, method = c("random", "environment", "hybrid"),
                              buffer_km = NULL, buffer_fraction = 1, accessible = NULL,
                              bias = NULL, exclude_occ = TRUE, seed = 1, nbins = 5L,
                              hybrid_fraction = 0.5, block_cells = 100000L) {
  method <- match.arg(method)
  number <- function(x) is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
  count <- function(x, minval = 1) number(x) && x >= minval && x <= .Machine$integer.max && x == floor(x)
  fraction <- function(x) number(x) && x >= 0 && x <= 1
  if (!count(n)) stop("n must be a positive integer.")
  if (!count(seed, 0)) stop("seed must be a non-negative integer.")
  if (!count(nbins, 2)) stop("nbins must be an integer of at least two.")
  if (!count(block_cells)) stop("block_cells must be a positive integer.")
  if (!fraction(hybrid_fraction)) stop("hybrid_fraction must be in [0,1].")
  if (!fraction(buffer_fraction)) stop("buffer_fraction must be in [0,1].")
  if (is.null(buffer_km) && buffer_fraction != 1) stop("buffer_fraction requires buffer_km.")
  if (!is.null(buffer_km) && (!number(buffer_km) || buffer_km <= 0))
    stop("buffer_km must be a positive distance in km.")
  if (!is.logical(exclude_occ) || !is.null(dim(exclude_occ)) || length(exclude_occ) != 1L ||
      is.na(exclude_occ)) stop("exclude_occ must be TRUE or FALSE.")
  old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (!is.null(old)) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  set.seed(seed)

  if (!inherits(env, "SpatRaster") || !terra::hasValues(env))
    stop("env must be a SpatRaster with values.")
  tmpl <- terra::rast(env, nlyrs = 1)
  if (inherits(occ, "SpatVector")) {
    if (terra::geomtype(occ) != "points") stop("occ must contain points.")
    if (nzchar(terra::crs(occ)) && !terra::same.crs(occ, env))
      stop("occ and env must have the same CRS.")
    xy <- terra::crds(occ)
  } else {
    if (!(is.matrix(occ) || is.data.frame(occ)) || ncol(occ) < 2L)
      stop("occ needs at least two columns (x, y).")
    xy <- as.matrix(occ[, 1:2, drop = FALSE])
  }
  if (!is.numeric(xy) || nrow(xy) == 0L || any(!is.finite(xy)))
    stop("occ needs finite numeric point coordinates.")
  cells <- unique(terra::cellFromXY(tmpl, xy))
  if (anyNA(cells)) stop("Some occ points are outside env.")
  if (inherits(accessible, "SpatVector")) {
    if (terra::geomtype(accessible) != "polygons" || !terra::same.crs(accessible, env))
      stop("accessible must be polygons in the same CRS as env.")
    accessible <- terra::rasterize(accessible, tmpl, field = 1, background = 0, touches = FALSE)
  }
  check_layer <- function(r, name) {
    if (!inherits(r, "SpatRaster") || terra::nlyr(r) != 1L || !terra::hasValues(r) ||
        !terra::same.crs(tmpl, r) ||
        !terra::compareGeom(tmpl, r, res = TRUE, stopOnError = FALSE))
      stop(name, " must be a single layer aligned with env.")
    if (terra::is.factor(r)) stop(name, " must be numeric or logical.")
  }
  stack <- env
  if (!is.null(accessible)) {
    check_layer(accessible, "accessible")
    stack <- c(stack, accessible)
    domain_col <- terra::nlyr(stack)
  }
  if (!is.null(bias)) {
    check_layer(bias, "bias")
    stack <- c(stack, bias)
    weight_col <- terra::nlyr(stack)
  }
  if (!is.null(buffer_km)) {
    if (!nzchar(terra::crs(tmpl)) ||
        (!terra::is.lonlat(tmpl) && !isTRUE(terra::linearUnits(tmpl) > 0)))
      stop("buffer_km requires an explicit CRS and known distance units.")
    pts <- terra::vect(unique(xy), crs = terra::crs(tmpl))
    # Distances from cell centres to actual point coordinates, not snapped cells.
    stack <- c(stack, terra::distance(tmpl, pts, unit = "km"))
    dist_col <- terra::nlyr(stack)
  }
  # Use two disjoint quotas only when a buffer is supplied.
  inside <- floor(n * buffer_fraction + 0.5)
  quota <- c(inside, n - inside)
  names(quota) <- if (is.null(buffer_km)) c("domain", "unused") else c("inside", "outside")
  fraction_env <- switch(method, random = 0, environment = 1, hybrid = hybrid_fraction)
  ne <- floor(n * fraction_env + 0.5)
  ei <- floor(inside * fraction_env + 0.5)
  strat <- c(ei, ne - ei)
  p <- terra::nlyr(env)
  nr <- nrow(env)
  nc <- ncol(env)
  step <- min(nr, max(1, floor(block_cells/nc)))
  lo <- rep(Inf, p)
  hi <- rep(-Inf, p)
  cat_layer <- terra::is.factor(env)
  available <- 0 * quota
  dropped <- 0
  env_pool <- rand_pool <- vector("list", 2L)
  terra::readStart(stack)
  on.exit(terra::readStop(stack), add = TRUE)
  # Only the environmental design needs an initial pass to estimate bin limits.
  for (pass in if (ne > 0) 1:2 else 2L) {
    for (row in seq(1, nr, by = step)) {
      v <- terra::readValues(stack, row = row, nrows = min(step, nr-row+1), mat = TRUE)
      id <- (row-1) * nc + seq_len(nrow(v))
      x <- v[, seq_len(p), drop = FALSE]
      keep <- rowSums(!is.finite(x)) == 0L
      if (!is.null(accessible)) {
        a <- v[,domain_col]
        keep <- keep & is.finite(a) & a > 0
      }
      occupied <- id %in% cells
      if (any(occupied & !keep))
        stop("occ contains cells outside the training domain or with missing predictors.")
      if (exclude_occ) keep <- keep & !occupied
      b <- if (is.null(bias)) rep.int(1, length(id)) else v[,weight_col]
      if (any(keep & (is.infinite(b) | (!is.na(b) & b < 0))))
        stop("bias must be non-negative and finite or NA in the training domain.")
      keep <- keep & !is.na(b) & b > 0
      zone <- rep.int(1L, length(id))
      if (!is.null(buffer_km)) {
        dist <- v[,dist_col]
        if (any(keep & !is.finite(dist))) stop("Non-finite distance within training domain.")
        zone <- 1L + as.integer(dist > buffer_km)
      }
      if (pass == 2L) {
        available <- available + tabulate(zone[keep], nbins = 2L)
        dropped <- dropped + sum(occupied & exclude_occ)
      }
      use <- which(keep & quota[zone] > 0)
      if (!length(use)) next
      if (pass == 1L) {
        train <- use[strat[zone[use]] > 0]
        if (length(train)) {
          sub <- x[train,, drop = FALSE]
          lo <- pmin(lo, apply(sub, 2L, min))
          hi <- pmax(hi, apply(sub, 2L, max))
        }
        next
      }
      # Independent streams interleaved by cell make the result block invariant.
      keys <- matrix(stats::runif(2 * length(use)), ncol = 2L, byrow = TRUE)
      keys <- log(-log(keys)) - log(b[use])
      for (j in which(quota > 0)) {
        ix <- which(zone[use] == j)
        if (!length(ix)) next
        k <- use[ix]
        if (strat[j] > 0) {
          bin <- .bg_bins(x[k,,drop = FALSE], lo, hi, cat_layer, nbins)
          env_pool[[j]] <- .bg_keep(env_pool[[j]], id[k], keys[ix,1L], bin, strat[j])
        }
        if (quota[j] > strat[j]) {
          # At most strat[j] of these candidates can be removed by the first draw.
          rand_pool[[j]] <- .bg_keep(rand_pool[[j]], id[k], keys[ix,2L], NULL, quota[j])
        }
      }
    }
  }
  if (any(available < quota)) {
    j <- which(available < quota)[1L]
    stop(sprintf("Not enough eligible cells in %s: requested %.0f, available %.0f.",
                 names(quota)[j], quota[j], available[j]))
  }
  chosen <- unlist(lapply(which(quota > 0), function(j) {
    first <- env_pool[[j]]$cell
    rest <- rand_pool[[j]]$cell
    c(first, rest[!rest %in% first][seq_len(quota[j]-strat[j])])
  }), use.names = FALSE)
  stopifnot(length(chosen) == n, !anyNA(chosen), !anyDuplicated(chosen))
  point <- terra::xyFromCell(tmpl, chosen)
  out <- data.frame(x = point[,1L], y = point[,2L], cell = chosen)
  z <- if (is.null(buffer_km)) 1L else 1:2
  attr(out, "diagnostics") <- list(method = method, n = n, seed = seed,
    occurrence_cells = length(cells), excluded_occ = dropped,
    buffer_km = buffer_km, biased = !is.null(bias), masked = !is.null(accessible),
    zones = data.frame(zone = names(quota)[z], eligible = unname(available[z]),
      sampled = unname(quota[z]), environment = unname(strat[z]),
      random = unname(quota[z]-strat[z]),
      sampled_bins = vapply(env_pool[z], function(a) length(unique(a$bin)), integer(1))))
  out
}
