# A single probability interval gives exactly the requested Gamma law.
# These specifications retain the same atom and window scaling as the
# nonparametric candidates, even when the fitted annual mean includes zeros.
.select_gamma <- function(a, k, method) {
  s <- a$s
  h <- .transport_basis(k, c(0, 1))
  par <- list(positive=s$p, zero=s$zero, power=s$b, shape=k, basis=h, weights=h$b)
  .transport_spec(s$m, par, list(method=method, n=a$n))
}

.select_blocks <- function(g, k) {
  id <- match(g, sort(unique(g), method="radix"))
  (id - 1L) %% k + 1L
}

# Only the current training archive is passed to this function. In the
# absence of years cap the nested calibration at five whole-group folds.
.select_candidates <- function(d, time, g, year, recent, power) {
  if (is.null(year)) g <- .select_blocks(g, 5L)
  a <- .transfer_setup(d, time, g, year, recent, power, fit_shape=FALSE)
  s <- a$s
  fits <- list(exponential=.select_gamma(a, 1, "exponential"),
               gamma=NULL, lognormal=NULL,
               pivot=.pivot_fit(a, !is.null(year), recent), local=NULL)
  # In chronological validation all historical observations can be
  # linked to the validation groups. Never relax the exclusion silently.
  inner <- .transfer_folds(d, time, g, year, recent, power)
  if (!length(inner)) return(fits)
  sig <- .transfer_shape(inner, ln=TRUE)
  fits$lognormal <- .adaptive_spec(s$m,
    list(positive=s$p, zero=s$zero, power=s$b, bandwidth=sig,
         weight=s$p, center=1/s$p), list(method="lognormal", n=a$n))
  fits$local <- fit_local_kernel(d, time, g, year, recent, power)
  fits$gamma <- .select_gamma(a, fits$local$parameters$shape, "gamma")
  fits
}

# For positive mean-one X, write M(z)=E[min(X,z)], C=E[min(X,X')].
# CRPS/r = y/r + p*C - 2*M(p*y/r), r being the unconditional window mean.
.select_loss <- function(fits, y, time) {
  p <- fits$exponential$parameters$positive
  r <- fits$exponential$annual_mean * time^fits$exponential$parameters$power
  if (any(!is.finite(r) | r <= 0) || any(!is.finite(y/r)))
    stop("Validation distance or time outside numerical range.")
  z <- p*(y/r)
  loss <- matrix(NA_real_, length(y), length(fits), dimnames=list(NULL,names(fits)))
  ref <- pivot_crps(fits$pivot, y, time)
  loss[,"exponential"] <- ref$exponential/r
  loss[,"pivot"] <- ref$pivot/r
  if (!is.null(fits$local)) {
    par <- fits$local$parameters
    a <- par$share
    cg <- .transfer_gc(par$shape)
    mg <- .speed_integral(z, par$shape, 1)
    loss[,"gamma"] <- y/r + p*cg - 2*mg
    cc <- (1-a)^2*cg + 2*a*(1-a)*par$cross + a^2*par$local$c0
    mm <- (1-a)*mg + a*.transfer_piece(z, par$local, TRUE)
    loss[,"local"] <- y/r + p*cc - 2*mm
    h <- fits$lognormal$parameters$bandwidth
    ml <- stats::plnorm(z, h^2/2, h) + z*stats::plnorm(z, -h^2/2, h, lower.tail=FALSE)
    loss[,"lognormal"] <- y/r + 2*p*stats::pnorm(-h/sqrt(2)) - 2*ml
  }
  active <- !vapply(fits, is.null, logical(1))
  if (any(!is.finite(loss[,active])) || any(loss[,active] < -1e-7))
    stop("CRPS outside numerical precision.")
  pmax(loss, 0)
}

#' Compare dispersal shapes by grouped or forward validation
#' @export
select_dispersal_kernel <- function(distance, elapsed_years=1, group=NULL, year=NULL,
                                    recent=!is.null(year), power=1, folds=5L,
                                    rule=c("one_se","minimum"),
                                    exclude_groups=!is.null(group)) {
  rule <- match.arg(rule)
  if (!is.numeric(folds) || !is.null(dim(folds)) || length(folds)!=1L ||
      !is.finite(folds) || folds<2 || folds!=floor(folds) || folds>.Machine$integer.max)
    stop("folds must be a whole number of at least two.")
  if (!is.logical(exclude_groups) || !is.null(dim(exclude_groups)) ||
      length(exclude_groups)!=1L || is.na(exclude_groups))
    stop("exclude_groups must be TRUE or FALSE.")
  if (!is.null(group) && is.null(year) && !exclude_groups)
    stop("Group overlap is allowed only with forward validation by year.")
  # Validate input and obtain the fallback. Never pass this fit to a fold.
  full <- .transfer_setup(distance, elapsed_years, group, year, recent, power,
                          fit_shape=FALSE)
  n <- full$n
  time <- rep_len(elapsed_years, n)
  ids <- seq_len(n)
  g <- if (is.null(group)) ids else as.character(group)
  train_group <- if (exclude_groups) g else ids
  chronological <- !is.null(year)
  if (chronological) {
    years <- sort(unique(year))
    targets <- years[seq_along(years) > max(1L, length(years)-folds)]
    strategy <- if (!is.null(group) && exclude_groups) "forward_group" else "forward"
  } else {
    block <- .select_blocks(g, folds)
    targets <- seq_len(max(block))
    strategy <- if (is.null(group)) "row" else "group"
  }
  k <- length(targets)
  models <- c("exponential","gamma","lognormal","pivot","local")
  splits <- vector("list", k)
  metrics <- matrix(NA_real_, k, length(models), dimnames=list(NULL,models))
  audit <- data.frame(fold=seq_len(k), test_year=if (chronological) targets else rep(NA_real_,k),
      train_last=rep(NA_real_,k), train_n=integer(k), test_n=integer(k),
      excluded_n=integer(k), shared_groups=integer(k), train_positive=integer(k),
      annual_mean=rep(NA_real_,k), positive=rep(NA_real_,k), power=rep(NA_real_,k),
      used=logical(k), note=character(k))
  for (i in seq_len(k)) {
    test <- which(if (chronological) year==targets[i] else block==targets[i])
    base <- if (chronological) which(year<targets[i]) else ids[-test]
    train <- if (exclude_groups) base[!g[base] %in% g[test]] else base
    splits[[i]] <- list(train=train, test=test)
    if (chronological && length(train)) audit$train_last[i] <- max(year[train])
    audit$train_n[i] <- length(train)
    audit$test_n[i] <- length(test)
    audit$excluded_n[i] <- length(base)-length(train)
    audit$shared_groups[i] <- length(intersect(g[train],g[test]))
    audit$train_positive[i] <- sum(distance[train]>0)
    if (audit$train_positive[i] < 5L) {
      audit$note[i] <- "Fewer than five positive training distances."
      next
    }
    fits <- .select_candidates(distance[train], time[train], train_group[train],
                               year[train], recent, power)
    spec <- fits$exponential
    audit$annual_mean[i] <- spec$annual_mean
    audit$positive[i] <- spec$parameters$positive
    audit$power[i] <- spec$parameters$power
    if (is.null(fits$local)) audit$note[i] <- "No eligible inner history for shape tuning."
    metrics[i,] <- colMeans(.select_loss(fits, distance[test], time[test]))
    audit$used[i] <- TRUE
  }
  x <- metrics[audit$used,,drop=FALSE]
  m <- nrow(x)
  scores <- data.frame(model=models, folds=unname(colSums(is.finite(x))),
                       crps=NA_real_, excess=NA_real_, paired_se=NA_real_,
                       eligible=FALSE, selected=FALSE)
  if (m) scores$crps <- colMeans(x)
  selected <- "exponential"
  fallback <- m < 2L
  if (fallback) {
    reason <- "Fewer than two usable folds. Refit the matched exponential."
    kernel <- .select_gamma(full, 1, selected)
  } else {
    final <- .select_candidates(distance, time, train_group, year, recent, power)
    available <- is.finite(scores$crps) & !vapply(final, is.null, logical(1))
    best <- which.min(replace(scores$crps, !available, Inf))
    scores$excess <- scores$crps - scores$crps[best]
    scores$paired_se <- apply(x - x[,best], 2L, stats::sd)/sqrt(m)
    limit <- if (rule=="one_se") scores$paired_se else 0
    scores$eligible <- available & scores$excess <= limit
    selected <- models[which(scores$eligible)[1L]]
    kernel <- final[[selected]]
    reason <- if (rule=="one_se") "First candidate within one paired standard error."
              else "Lowest mean validation CRPS."
  }
  scores$selected <- models==selected
  list(kernel=kernel, selected=selected, scores=scores, folds=cbind(audit,metrics),
       splits=splits, strategy=strategy, rule=rule, fallback=fallback, reason=reason)
}
