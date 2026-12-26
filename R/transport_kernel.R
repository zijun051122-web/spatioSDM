# Monotone recalibration of Gamma probability coordinates. There is no
# discretisation of observed distances or truncation of the positive tail.
.transport_basis <- function(k,u=c(0,.025,.075,.15,.25,.4,.55,.7,.82,.91,.96,.99,.998,1)) {
  b <- diff(u)
  q <- stats::qgamma(u,k,rate=k)
  m <- stats::pgamma(q,k+1,rate=k)
  mu <- diff(m)/b
  nu <- (1+1/k)*diff(stats::pgamma(q,k+2,rate=k))/b
  # E min(X_i,X_j) is the smaller conditional mean off the diagonal.
  H <- outer(mu,mu,pmin)
  diag(H) <- vapply(seq_along(b),function(i) {
    tail <- function(z) ((stats::pgamma(z,k,rate=k,lower.tail=FALSE)-
                           (1-u[i+1L]))/b[i])^2
    q[i]+stats::integrate(tail,q[i],q[i+1L],rel.tol=2e-10,abs.tol=1e-13,
                          subdivisions=350L)$value
  },numeric(1))
  if(abs(sum(b*(H%*%b))-.transfer_gc(k))>2e-8)
    stop("Probability basis outside numerical precision.")
  list(shape=k,u=u,b=b,q=q,m=m,mu=mu,nu=nu,H=H)
}

# Weighted first partial moments of each probability interval law.
.transport_m <- function(z,h) {
  F <- stats::pgamma(z,h$shape,rate=h$shape)
  m <- stats::pgamma(z,h$shape+1,rate=h$shape)
  vapply(seq_along(h$b),function(i) {
    value <- ((m-h$m[i])+z*(h$u[i+1L]-F))/h$b[i]
    value[z<=h$q[i]] <- z[z<=h$q[i]]
    value[z>=h$q[i+1L]] <- h$mu[i]
    value
  },numeric(length(z)))
}

# Active-set solve of a strictly convex quadratic with two equalities.
# Start from the feasible identity. Add the first blocking bound on a
# line search and release active bounds with negative KKT multipliers.
.transport_opt <- function(h,target,lambda) {
  b <- h$b
  Q <- h$H+diag(lambda/b)
  rhs <- target+lambda
  A <- rbind(1,h$mu)
  floor <- .01*b
  w <- b
  active <- rep(FALSE,length(w))
  for(iter in seq_len(200L)) {
    free <- !active
    af <- A[,free,drop=FALSE]
    mat <- rbind(cbind(Q[free,free,drop=FALSE],t(af)),cbind(af,matrix(0,2,2)))
    sol <- solve(mat,c(rhs[free]-Q[free,active,drop=FALSE]%*%floor[active],
                       1-A[,active,drop=FALSE]%*%floor[active]))
    nextw <- floor
    nextw[free] <- sol[seq_len(sum(free))]
    neg <- which(free & nextw<floor-1e-12)
    if(length(neg)) {
      step <- (w[neg]-floor[neg])/(w[neg]-nextw[neg])
      j <- which.min(step)
      w <- w+max(0,step[j])*(nextw-w)
      active[neg[j]] <- TRUE
      next
    }
    w <- nextw
    grad <- drop(Q%*%w-rhs+crossprod(A,sol[sum(free)+1:2]))
    if(any(active & grad< -1e-10)) {
      active[which.min(ifelse(active,grad,Inf))] <- FALSE
      next
    }
    if(max(abs(A%*%w-1))>1e-9 || min(w)<=0 || max(abs(grad[free]))>1e-8)
      stop("Probability calibration failed numerical checks.")
    return(w)
  }
  stop("Probability calibration did not converge.")
}

.transport_cdf <- function(d,par,r,lower.tail=FALSE) {
  z <- pmax(0,as.numeric(d))*par$positive/r
  h <- par$basis
  w <- par$weights
  i <- findInterval(z,h$q,all.inside=TRUE)
  if(lower.tail) {
    F <- stats::pgamma(z,h$shape,rate=h$shape)
    a <- c(0,cumsum(w))[i]+w[i]*(F-h$u[i])/h$b[i]
    out <- par$zero+par$positive*pmin(1,pmax(0,a))
    out[which(d<0)] <- 0
  } else {
    v <- stats::pgamma(z,h$shape,rate=h$shape,lower.tail=FALSE)
    a <- c(rev(cumsum(rev(w))),0)[i+1L]+w[i]*(v-(1-h$u[i+1L]))/h$b[i]
    out <- par$positive*pmin(1,pmax(0,a))
    out[which(d<=0)] <- 1
  }
  if(!is.null(dim(d))) dim(out) <- dim(d)
  out
}

.transport_q <- function(p,par,r,lower.tail=FALSE) {
  h <- par$basis
  w <- par$weights
  left <- c(0,cumsum(w))
  right <- c(rev(cumsum(rev(w))),0)
  vapply(p,function(x) {
    if(is.na(x)) return(NA_real_)
    if(x<0 || x>1) return(NaN)
    l <- if(lower.tail) x-par$zero else par$positive-x
    t <- if(lower.tail) 1-x else x
    if(l<=0) return(0)
    if(t==0) return(Inf)
    if(l<t) {
      a <- l/par$positive
      i <- findInterval(a,left,all.inside=TRUE)
      u <- h$u[i]+h$b[i]*(a-left[i])/w[i]
    } else {
      a <- t/par$positive
      i <- length(w)+1L-findInterval(a,rev(right),all.inside=TRUE)
      u <- 1-h$u[i+1L]+h$b[i]*(a-right[i+1L])/w[i]
    }
    stats::qgamma(min(1,max(0,u)),h$shape,rate=h$shape,lower.tail=l<t)*r/par$positive
  },numeric(1),USE.NAMES=FALSE)
}

.transport_spec <- function(r,par,fit=NULL) {
  force(r)
  force(par)
  cdf <- function(d,lower.tail=TRUE) .transport_cdf(d,par,r,lower.tail)
  q <- function(p,lower.tail=TRUE) .transport_q(p,par,r,lower.tail)
  cv <- sqrt(max(0,sum(par$weights*par$basis$nu)/par$positive-1))
  cuts <- q(c(.1,.5,.9,.99))
  structure(list(kernel="transport",annual_mean=r,parameters=par,
    annual=list(mean=r,sd=r*cv,cv=cv,median=cuts[2],q10=cuts[1],q50=cuts[2],
                q90=cuts[3],q99=cuts[4]),fit=fit),class="dispersal_kernel_spec",
    annual_cdf=cdf,annual_q=q)
}

.transport_fit <- function(setup,forward,recent,stabilize=FALSE) {
  s <- setup$s
  h <- .transport_basis(setup$k)
  mass <- sqrt(setup$mass)
  z <- s$center
  wt <- s$wt
  id <- setup$id[setup$positive]
  if(forward && setup$multiple) {
    v <- setup$folds
    zz <- lapply(v,function(a) a$z[a$z>0])
    z <- unlist(zz,use.names=FALSE)
    id <- rep(seq_along(v),lengths(zz))
    wt <- rep(1,length(z))
    if(recent && length(z)) {
      decay <- 2^((id-length(v))/max(2,sqrt(length(v))))
      wt <- (1/length(z)+decay/sum(decay))/2
    }
  }
  lambda <- .03*(1+mass)/sqrt(max(1,length(z)))
  # Optional sensitivity rule based on the eleven free shape coordinates
  # and the effective number of independent calibration groups.
  neff <- if(length(z)) 1/sum(rowsum(wt/sum(wt),id)^2) else 0
  if(stabilize) {
    if(neff<=1+1e-10) lambda <- Inf else
      lambda <- lambda*(1+(length(h$b)-2)/(neff-1))
  }
  w <- h$b
  score <- lower <- 0
  if(length(z) && is.finite(lambda)) {
    if(!all(is.finite(z))) stop("Non-finite standardized training distance.")
    M <- matrix(.transport_m(z,h),nrow=length(z))
    target <- drop(crossprod(wt/sum(wt),M))
    w <- .transport_opt(h,target,lambda)
    delta <- w-h$b
    score <- sum(delta*(2*target-h$H%*%(w+h$b)))
    lower <- sum(delta*(h$H%*%delta))+2*lambda*sum(delta^2/h$b)
    if(score+1e-9<lower) stop("Calibration failed the training bound.")
  }
  par <- list(positive=s$p,zero=s$zero,power=s$b,shape=setup$k,basis=h,weights=w)
  .transport_spec(s$m,par,list(n=setup$n,groups=max(setup$id),effective_groups=1/setup$mass,
     forward=forward,recent=recent,calibration_n=length(z),lambda=lambda,
     stabilize=stabilize,calibration_groups=neff,
     training_gain=score,training_lower=lower))
}

#' Learn a mean-preserving transformation on positive probability coordinates
#' @export
fit_transport_kernel <- function(distance,elapsed_years=1,group=NULL,year=NULL,
                                 recent=!is.null(year),power=1,stabilize=FALSE) {
  if(!is.logical(stabilize) || length(stabilize)!=1L || !is.null(dim(stabilize)) || is.na(stabilize))
    stop("stabilize must be TRUE or FALSE.")
  setup <- .transfer_setup(distance,elapsed_years,group,year,recent,power)
  .transport_fit(setup,!is.null(year),recent,stabilize)
}

#' Paired CRPS and data-independent outcome bounds for a fitted transport kernel
#' @export
transport_crps <- function(spec,distance,elapsed_years=1) {
  if(!inherits(spec,"dispersal_kernel_spec") || !identical(spec$kernel,"transport"))
    stop("spec must be a fitted transport kernel.")
  if(!is.numeric(distance) || !length(distance) || !is.null(dim(distance)) ||
     any(!is.finite(distance) | distance<0)) stop("Expected finite non-negative distances.")
  if(!.arrival_years(elapsed_years) || !is.null(dim(elapsed_years)) ||
     !length(elapsed_years)%in%c(1L,length(distance))) stop("Invalid elapsed_years.")
  par <- spec$parameters
  h <- par$basis
  w <- par$weights
  p <- par$positive
  r <- spec$annual_mean*elapsed_years^par$power
  if(any(!is.finite(r))) stop("Window mean outside numerical range.")
  z <- distance*p/r
  if(any(!is.finite(z))) stop("Standardized distance out of range.")
  d <- w-h$b
  cg <- .transfer_gc(h$shape)
  ca <- sum(w*(h$H%*%w))
  M <- function(x) matrix(.transport_m(x,h),nrow=length(x))
  m <- M(z)
  gamma <- distance+r*(p*cg-2*.speed_integral(z,h$shape,1))
  loss <- distance+r*(p*ca-2*drop(m%*%w))
  # The derivative of the partial-moment difference is piecewise affine
  # in the Gamma CDF, so extrema lie at interval ends or a single root.
  s <- c(rev(cumsum(rev(d))),0)
  i <- which(s[-1]*s[-length(s)]<0)
  u <- h$u[i]+h$b[i]*s[i]/d[i]
  nodes <- c(h$q,stats::qgamma(pmin(1,pmax(0,u)),h$shape,rate=h$shape))
  vals <- p*(cg-ca)+2*drop(M(nodes)%*%d)
  gain <- r*(p*(cg-ca)+2*drop(m%*%d))
  data.frame(gamma=pmax(gamma,0),transport=pmax(loss,0),gain=gain,
             lower=r*(min(vals)-1e-10),upper=r*(max(vals)+1e-10))
}
