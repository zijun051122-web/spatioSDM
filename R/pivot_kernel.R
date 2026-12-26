# Exponential null for positive distances divided by their own sample mean.
# The null is only a calibration device; the score bounds use no sampling law.
.pivot_basis <- function() {
  .transport_basis(1,c(0,.01,.03,.06,.1,.15,.2,.25,.3,.35,.4,.45,.5,.55,.6,
                       .65,.7,.75,.8,.85,.9,.93,.96,.98,.99,.995,.999,.9999,1))
}

.pivot_signal <- function(s,h,correct=TRUE) {
  x <- sort(s$center/mean(s$center))
  n <- length(x)
  K <- drop(h$H%*%h$b)
  if(n<3L)return(list(T=0*K,energy=0,noise=0,offset=0*K))
  # Empirical integrated squared survival minus the fitted-exponential
  # finite-sample null. Its mean under that null is known exactly.
  J <- function(v) -expm1(n*log1p(-pmin(v/n,1)))
  C <- sum(x*(2*(n-seq_along(x))+1))/n^2
  energy <- max(0,C-2*mean(J(x))+n/(2*n-1))
  noise <- (n-1)/(2*n*(2*n-1))
  at <- colMeans(.transport_m(x,h))
  ref <- if(!correct)K else vapply(seq_along(h$b),function(j) {
    # E[min(Z,X_j)], Z/n ~ Beta(1,n-1), X_j exponential in bin j.
    stats::integrate(function(v) J(v)*exp(-v),h$q[j],h$q[j+1L],
                     abs.tol=1e-14,rel.tol=1e-11)$value/h$b[j]
  },numeric(1))
  list(T=at-ref,energy=energy,noise=noise,offset=ref-K)
}

.pivot_direction <- function(s,h,t,reg,B,joint=TRUE) {
  n <- length(s$center)
  g <- .guard_geometry(h,s$p)
  b <- h$b
  shrink <- reg/sqrt(n)
  d <- if(n<3L)numeric(length(b)) else if(joint) {
    .guard_solve(g,t$T,matrix(0,length(b),length(b)),shrink,0,B)
  } else .transport_opt(h,g$K+t$T,shrink)-b
  A <- 2*s$p*sum(d*g$K)-2*.mid_min(h,d)
  Q <- max(0,sum(d*(h$H%*%d)))
  pen <- shrink*sum(d*d/b)
  l <- 2*sum(d*t$T)
  cap <- if(l<=Q+pen)0 else min(1,2*B/max(1e-14,A+sqrt(A^2+4*B*s$p*Q)))
  list(d=d,A=A,Q=Q,linear=l,penalty=pen,cap=cap)
}
.pivot_strength <- function(t,cost,rule){
  if(cost==0)return(1)
  if(t$energy<=0)return(0)
  if(rule=="ratio")t$energy/(t$energy+cost*t$noise) else max(0,1-cost*t$noise/t$energy)
}

.pivot_fit <- function(a,forward,recent,correct=TRUE,cost=2,rule="positive",
                       reg=.02,B=.08,joint=TRUE) {
  s <- a$s
  h <- .pivot_basis()
  t <- .pivot_signal(s,h,correct)
  u <- .pivot_direction(s,h,t,reg,B,joint)
  gate <- .pivot_strength(t,cost,rule)
  amp <- gate*u$cap
  w <- h$b+amp*u$d
  risk <- amp*u$A+s$p*amp^2*u$Q
  stopifnot(abs(sum(w)-1)<1e-9,abs(sum(w*h$mu)-1)<1e-9,
            min(w/h$b)>.009999,risk<=B+1e-9)
  par <- list(positive=s$p,zero=s$zero,power=s$b,shape=1,basis=h,weights=w)
  fit <- list(method="pivot",n=a$n,groups=max(a$id),forward=forward,recent=recent,
     calibration_n=length(s$center),energy=t$energy,noise=t$noise,gate=gate,cap=u$cap,
     trust=amp,harm=risk,budget=B,correct=correct,penalty=u$penalty*amp^2,
     centered_gain=amp*u$linear-amp^2*u$Q,
     empirical_gain=amp*(u$linear+2*sum(u$d*t$offset))-amp^2*u$Q)
  .transport_spec(s$m,par,fit)
}

#' Estimate a shape correction around the matched single exponential
#' @export
fit_pivot_kernel <- function(distance,elapsed_years=1,group=NULL,year=NULL,
                             recent=!is.null(year),power=1) {
  a <- .transfer_setup(distance,elapsed_years,group,year,recent,power,fit_shape=FALSE)
  .pivot_fit(a,!is.null(year),recent)
}

#' Score a pivot kernel against its matched single exponential
#' @export
pivot_crps <- function(spec,distance,elapsed_years=1) {
  if(!inherits(spec,"dispersal_kernel_spec") || !identical(spec$fit$method,"pivot"))
    stop("Expected a kernel from fit_pivot_kernel().")
  out <- transport_crps(spec,distance,elapsed_years)
  names(out)[1:2] <- c("exponential","pivot")
  if(spec$fit$trust==0) {
    out$pivot <- out$exponential
    out$gain <- out$lower <- out$upper <- 0
  }
  out
}
