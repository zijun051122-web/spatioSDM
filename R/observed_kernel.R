# Integral primitives in units of the window mean for records, not paths.
.observed_base <- function(spec,t) {
  if (!inherits(spec,"dispersal_kernel_spec") || !spec$kernel %in%
      c("local","transfer","gamma","exponential"))
    stop("spec must be a local, transfer, gamma or exponential kernel.")
  if (!.arrival_years(t) || length(t)!=1L || !is.null(dim(t)))
    stop("elapsed_years must be a single positive whole number.")
  par <- spec$parameters
  if (spec$kernel %in% c("local","transfer")) {
    r <- spec$annual_mean*t^par$power
    a <- par$share
    k <- par$shape
    p <- par$positive
    l <- par$local
    cc <- par$cross
  } else {
    r <- spec$annual_mean*t
    k <- if(spec$kernel=="gamma") par$shape*t else t
    a <- 0
    p <- 1
    cc <- 0
  }
  if(!is.finite(r) || !is.finite(k)) stop("Window parameters out of range.")
  G <- function(z) stats::pgamma(z,k,rate=k,lower.tail=FALSE)
  M <- function(q) {
    z <- q*p
    v <- .speed_integral(z,k,1)
    if (a>0) v <- (1-a)*v + a*.transfer_piece(z,l,TRUE)
    v[which(q==Inf)] <- 1
    v
  }
  S <- function(q) {
    ans <- G(q*p)
    if(a>0) ans <- (1-a)*ans+a*.transfer_piece(q*p,l)
    p*ans
  }
  full <- p*((1-a)^2*.transfer_gc(k)+2*a*(1-a)*cc+if(a>0) a^2*l$c0 else 0)
  # H(q) = integral from 0 to q of S^2. Only the Gamma-square part needs
  # quadrature. Split at one to avoid missing the mass on long intervals.
  H <- function(q) {
    if(q==0) return(0)
    if(q==Inf) return(full)
    z <- q*p
    area <- function(left,right)
      stats::integrate(function(d) G(d)^2,left,right,rel.tol=1e-10,abs.tol=1e-12,
                       subdivisions=500L)$value
    gg <- if(z<=1) area(0,z) else .transfer_gc(k)-area(z,Inf)
    if(a==0) return(p*gg)
    knots <- l$knots
    if(z>=max(knots)) {
      uu <- l$c0
      gu <- cc
    } else {
      u <- c(knots[knots<z],z)
      v <- .transfer_piece(u,l)
      delta <- diff(u)
      left <- v[-length(v)]
      right <- v[-1]
      uu <- sum(delta*(left^2+left*right+right^2))/3
      # Integrate the piecewise linear survivor against G. Use stored
      # slopes instead of dividing by the spacing of nearly tied knots.
      slope <- l$slope[seq_along(delta)]
      m1 <- .speed_integral(u,k,1)
      m2 <- ((1+1/k)*stats::pgamma(u,k+2,rate=k)+u^2*G(u))/2
      gu <- sum(left*diff(m1)+slope*(diff(m2)-u[-length(u)]*diff(m1)))
    }
    p*((1-a)^2*gg+2*a*(1-a)*gu+a^2*uu)
  }
  list(scale=r,S=S,M=M,H=H,c0=full)
}

#' Project a fixed-window kernel onto gaps in the observation design
#' @export
observed_kernel <- function(spec,support=NULL,upper=Inf,elapsed_years=1) {
  if (!is.numeric(upper) || length(upper)!=1L || !is.null(dim(upper)) ||
      is.na(upper) || upper<=0) stop("upper must be positive or Inf.")
  gap <- !is.null(support)
  if (gap) {
    if(!is.numeric(support) || !is.null(dim(support)) ||
       any(!is.finite(support) | support<0 | support>upper))
      stop("support must contain finite distances between 0 and upper.")
    support <- sort(unique(support))
    if(length(support)<2L) stop("support needs two or more distinct distances.")
  } else if(!is.finite(upper)) stop("Provide support or a finite upper limit.")
  f <- .observed_base(spec,elapsed_years)
  r <- f$scale
  knots <- support/r
  cap <- upper/r
  if ((is.finite(upper)&&(!is.finite(cap)||cap<=0)) ||
      any(!is.finite(knots)) || any(diff(knots)<=0))
    stop("Observation limits outside numerical range.")
  end <- f$H(cap)
  if(gap) {
    area <- f$M(knots)
    avg <- diff(area)/diff(knots)
    # Short intervals can lose precision in the difference quotient.
    short <- which(diff(knots)<1e-6*pmax(1,knots[-1]))
    for(i in short) {
      avg[i] <- stats::integrate(f$S,knots[i],knots[i+1],rel.tol=1e-10,
                                 abs.tol=1e-13*(knots[i+1]-knots[i]))$value/(knots[i+1]-knots[i])
    }
    # The exact average lies between the two endpoint survivors.
    v <- f$S(knots)
    avg <- pmax(v[-1],pmin(v[-length(v)],avg))
    last <- knots[length(knots)]
    left <- f$H(knots[1])
    right <- if(last==cap) end else f$H(last)
    norm <- left+sum(diff(knots)*avg^2)+max(0,end-right)
  } else {
    avg <- numeric()
    norm <- end
  }
  if(norm>f$c0+1e-8 || !is.finite(norm)) stop("Projection failed the integral check.")
  norm <- min(norm,f$c0)
  survival <- function(d,strict=FALSE) {
    out <- f$S(pmax(d,0)/r)
    if(gap) {
      j <- findInterval(d,support,left.open=!strict)
      ok <- which(j>0 & j<length(support))
      out[ok] <- avg[j[ok]]
    }
    out[which(if(strict) d<0 else d<=0)] <- 1
    out[which(d>upper | (strict & d==upper) | d==Inf)] <- 0
    if(!is.null(dim(d))) dim(out) <- dim(d)
    out
  }
  score <- function(y) {
    if (!is.numeric(y) || any(!is.finite(y) | y<0)) stop("y must be finite and non-negative.")
    z <- pmin(y,upper)/r
    a <- f$M(z)
    if(gap) {
      j <- findInterval(pmin(y,upper),support)
      ok <- which(j>0 & j<length(support))
      i <- j[ok]
      a[ok] <- area[i]+(z[ok]-knots[i])*avg[i]
    }
    # When y is a tiny cap, cancellation may leave a negative last bit.
    value <- y+r*(norm-2*a)
    if (any(value < -1e-9*r)) stop("CRPS outside numerical precision.")
    pmax(value,0)
  }
  # The gain is guaranteed only for outcomes outside the open gaps and
  # not above the cap. Off-design observations can still be scored.
  admissible <- function(y) {
    ok <- is.finite(y) & y>=0 & y<=upper
    if(gap) ok <- ok & (y<=support[1] | y>=support[length(support)] | y%in%support)
    ok
  }
  structure(list(support=support,upper=upper,elapsed_years=elapsed_years,
    mean=r*f$M(cap),zero=1-survival(0,TRUE),survival_fn=survival,
    admissible=admissible,crps=score,interval_survival=avg,
    guaranteed_gain=r*(f$c0-norm),integral_squared=r*norm),
    class="observed_distance_kernel")
}

#' Retain only as much local correction as a Gamma comparison can guarantee
#' @export
guarded_kernel <- function(spec,support=NULL,upper=Inf,elapsed_years=1) {
  if (!inherits(spec,"dispersal_kernel_spec") || !spec$kernel %in% c("local","transfer"))
    stop("A fitted local or transfer kernel is required.")
  fitted <- observed_kernel(spec,support,upper,elapsed_years)
  ref <- spec
  ref$parameters$share <- 0
  g <- observed_kernel(ref,support,upper,elapsed_years)
  par <- spec$parameters
  k <- par$shape
  a <- par$share
  r <- spec$annual_mean*elapsed_years^par$power
  # A computable adverse-loss envelope. For z beyond the final local
  # knot, M_U(z)=1 and M_G(z)<=1. Else bound M_G-M_U by monotonicity.
  end <- max(par$local$knots)
  z <- sort(unique(c(par$local$knots,seq(0,end,length.out=513))))
  gm <- .speed_integral(z,k,1)
  um <- .transfer_piece(z,par$local,TRUE)
  worst <- max(0,gm[-1]-um[-length(um)])
  bad <- max(0,fitted$integral_squared-g$integral_squared+2*r*a*worst)
  # A lower bound on Gamma's projection gain obtained from half-interval
  # averages and a single tail rectangle. It does not require quadrature.
  s <- g$support*par$positive/r
  floor <- 0
  if(length(s)) {
    left <- s[-length(s)]
    right <- s[-1]
    mid <- left+(right-left)/2
    change <- 2*.speed_integral(mid,k,1)-.speed_integral(left,k,1)-.speed_integral(right,k,1)
    floor <- r*par$positive*sum(change^2/(right-left))
  }
  if(is.finite(upper)) {
    start <- upper*par$positive/r
    step <- c(1,1/sqrt(k),1/k,.1/k,.01/k)
    floor <- floor+r*par$positive*max(step*stats::pgamma(start+step,k,rate=k,lower.tail=FALSE)^2)
  }
  floor <- max(0,min(g$guaranteed_gain,floor)-1e-11*r)
  if(floor==0) stop("Cannot resolve a strictly positive bound for this design.")
  rho <- if(bad==0) 1 else min(1,floor/(2*bad))
  # Projection is linear, so scaling the share implements the same convex
  # mixture as pooling the two projected distributions.
  spec$parameters$share <- rho*a
  ans <- if(rho==1) fitted else observed_kernel(spec,support,upper,elapsed_years)
  ans$retained <- rho
  ans$share <- rho*a
  ans$gamma_floor <- floor-rho*bad
  ans$gamma_projection_gain <- g$guaranteed_gain
  ans$adverse_bound <- bad
  ans
}
