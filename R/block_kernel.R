# Keep the Gamma scale, positive probability and shape fixed. Estimate the
# uncertainty of a direction from entire groups, not independent records.
.block_moments <- function(a,forward,recent,h) {
  s <- a$s
  z <- s$center
  id <- a$id[a$positive]
  wt <- s$wt
  nf <- 0L
  if(forward && a$multiple) {
    v <- lapply(a$folds,function(f) f$z[f$z>0])
    nf <- sum(lengths(v)>0L)
    if(nf>=2L) {
      z <- unlist(v,use.names=FALSE)
      id <- rep(seq_along(v),lengths(v))
      wt <- rep(1/length(z),length(z))
      if(recent) {
        w <- 2^((id-length(v))/max(2,sqrt(length(v))))
        wt <- (wt+w/sum(w))/2
      }
    }
  }
  if(!all(is.finite(z))) stop("Non-finite block residual.")
  wt <- wt/sum(wt)
  M <- matrix(.transport_m(z,h),nrow=length(z))
  g <- drop(rowsum(wt,id))
  R <- rowsum(M*wt,id)/g
  ne <- 1/sum(g^2)
  t <- drop(crossprod(g,R))
  e <- (R-rep(t,each=length(g)))*g/sqrt(max(1e-12,1-1/ne))
  list(t=t,e=e,n=length(z),ne=ne,nf=nf,g=g)
}

# Eigenvectors in the tangent space of both constraints diagonalize the
# shape penalty and the CRPS metric. Reproject after direction-wise shrinkage.
.block_spectral <- function(h,m,forward) {
  b <- h$b
  v <- sqrt(b)
  mat <- cbind(v,v*h$mu)
  if(forward) {
    # Derivative of bin probabilities with respect to log scale.
    ds <- diff(-stats::dgamma(h$q,h$shape+1,rate=h$shape))
    mat <- cbind(mat,v*drop(h$H%*%ds))
  }
  A <- qr.Q(qr(mat),complete=TRUE)[,-seq_len(ncol(mat)),drop=FALSE]*v
  B <- A%*%eigen(crossprod(A,h$H%*%A),symmetric=TRUE)$vectors
  gap <- m$t-drop(h$H%*%b)
  proj <- drop(crossprod(B,gap))
  noise <- colSums((m$e%*%B)^2)
  variance_weight <- if(forward) 1 else .25
  shrink <- proj^2/pmax(1e-30,proj^2+variance_weight*noise)
  target <- drop(h$H%*%b)+drop(B%*%(proj*shrink))/b
  penalty <- (if(forward) .008 else .003)*(1+1/sqrt(m$ne))/sqrt(m$n)
  w <- .transport_opt(h,target,penalty)
  list(w=w,shrink=shrink,penalty=penalty)
}

# A mean-preserving contraction from the two flanks into the central bin.
# The gain is bounded below uniformly, even for random training samples.
.block_peak <- function(h,m,p,budget) {
  n <- length(h$b)
  b <- h$b
  B <- do.call(cbind,lapply(c(1L,2L,4L),function(r) {
    i <- seq.int(r+1L,n-r)
    v <- (h$mu[i+r]-h$mu[i])/(h$mu[i+r]-h$mu[i-r])
    I <- diag(n)
    I[,i]-sweep(I[,i-r],2,v,"*")-sweep(I[,i+r],2,1-v,"*")
  }))
  A <- drop(crossprod(B,h$H%*%b))
  C <- colSums(B*(h$H%*%B))
  cap <- apply(-B/b,2,max)
  # Feasibility, maximum harm and a one-standard-error training decision.
  se <- sqrt(colSums((m$e%*%B)^2))
  l <- drop(crossprod(B,m$t))-A-se
  stopifnot(min(A)>0,min(C)>0)
  limit <- budget/(p*A+sqrt((p*A)^2+p*C*budget))
  alpha <- pmin(.99/cap,limit,pmax(0,l/C))
  utility <- 2*l*alpha-C*alpha^2
  j <- which.max(utility)
  w <- b+alpha[j]*B[,j]
  list(w=w,shrink=alpha[j],penalty=0)
}

.block_fit <- function(a,forward,recent,method="spectral",budget=.0002) {
  s <- a$s
  h <- .transport_basis(a$k,sort(c(seq(0,1,length.out=33),.99,.998)))
  m <- .block_moments(a,forward,recent,h)
  timed <- forward || isTRUE(a$trend)
  if(m$ne<=1+1e-9 || m$n<3L) {
    sol <- list(w=h$b,shrink=0,penalty=Inf)
  } else if(method=="peak") {
    sol <- .block_peak(h,m,s$p,budget)
  } else sol <- .block_spectral(h,m,timed)
  # Regularize more strongly when scale errors accumulate across periods.
  trust <- if(method=="peak") 1 else if(timed) {
    (m$ne-1)/(m$ne+1)*m$n/(m$n+12)
  } else (m$ne-1)/(m$ne-1+.125)*m$n/(m$n+10)
  trust <- max(0,trust)
  w <- h$b+trust*(sol$w-h$b)
  d <- w-h$b
  stopifnot(min(w)>0,abs(sum(d))<1e-9,abs(sum(h$mu*d))<1e-9)
  par <- list(positive=s$p,zero=s$zero,power=s$b,shape=a$k,basis=h,weights=w)
  fit <- list(method=method,n=a$n,groups=max(a$id),forward=forward,recent=recent,
    forward_groups=m$nf,calibration_n=m$n,calibration_groups=m$ne,
    lambda=sol$penalty,shrink=sol$shrink,trust=trust,
    budget=if(method=="peak") budget else Inf)
  ans <- .transport_spec(s$m,par,fit)
  if(method=="spectral") {
    # By concavity in the amplitude, scaling down by a factor t guarantees
    # at least t times the original gain, for every possible future distance.
    harm <- -transport_crps(ans,0)$lower/s$m
    if(harm>.08) {
      par$weights <- h$b+d*(.08/harm)
      fit$trust <- trust*(.08/harm)
      ans <- .transport_spec(s$m,par,fit)
    }
  }
  ans
}

#' Block-aware estimation with a common Gamma benchmark
#' @export
fit_block_kernel <- function(distance,elapsed_years=1,group=NULL,year=NULL,
                             recent=!is.null(year),power=1,
                             method=c("spectral","peak"),budget=.0002) {
  method <- match.arg(method)
  if(!is.numeric(budget) || length(budget)!=1L || !is.null(dim(budget)) ||
      !is.finite(budget) || budget<1e-8 || budget>1)
    stop("budget must be a finite number in [1e-8, 1].")
  a <- .transfer_setup(distance,elapsed_years,group,year,recent,power)
  .block_fit(a,!is.null(year),recent,method,budget)
}
