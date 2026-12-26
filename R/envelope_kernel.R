# Lower envelope at every possible future distance. M_i(z) is an average of
# min(z, X_i) on bin i. On that bin all other M_j are affine. The chord for
# positive increments and Jensen's bound for negative increments give a
# continuous envelope controlled at the conditional means and the endpoints.
.envelope_solve <- function(h,target,lambda,p,budget) {
  b <- h$b
  n <- length(b)
  s <- sqrt(b)
  U <- qr.Q(qr(cbind(s,s*h$mu)),complete=TRUE)[,-(1:2),drop=FALSE]*s
  K <- crossprod(U,h$H%*%U)
  Q <- K+diag(lambda,n-2L)
  A <- drop(h$H%*%b)
  l <- drop(crossprod(U,target-A))
  # At the first and last conditional means the linear part is zero.
  D <- 2*drop(crossprod(U,p*A))
  P <- sweep(2*outer(h$mu,h$mu,pmin)[-n,,drop=FALSE]%*%U,2,D,"-")
  u <- numeric(n-2L)
  if(max(abs(l))<1e-13) return(b)
  value <- function(v,tau) {
    w <- drop(.99*b+U%*%v)
    r <- drop(budget+P%*%v)-p*sum(v*(K%*%v))
    if(min(w,r)<=0) return(Inf)
    sum(v*(Q%*%v-2*l))-tau*(sum(log(w))+sum(log(r)))
  }
  for(tau in min(.001,budget/10,max(abs(l))*.01)*10^-(0:6)) {
    for(iter in seq_len(60L)) {
      w <- drop(.99*b+U%*%u)
      ku <- drop(K%*%u)
      r <- drop(budget+P%*%u)-p*sum(u*ku)
      J <- sweep(P,2,2*p*ku,"-")/r
      G <- U/w
      grad <- 2*drop(Q%*%u-l)-tau*(colSums(J)+colSums(G))
      H <- 2*Q+tau*(crossprod(J)+crossprod(G)+2*p*K*sum(1/r))
      s <- sqrt(diag(H))
      step <- drop(solve(H/outer(s,s),grad/s,tol=1e-19))/s
      dec <- sum(grad*step)
      if(dec<=max(1e-20,tau*1e-5)) break
      a <- 1
      old <- value(u,tau)
      while(value(u-a*step,tau)>old-.01*a*dec && a>1e-14) a <- a/2
      if(a<=1e-14) break
      u <- u-a*step
    }
  }
  if(sum(u*(Q%*%u-2*l))>=0) return(b)
  b+drop(U%*%u)
}

# A single shape estimator for grouped and future-cohort predictions.
.envelope_fit <- function(a,forward,recent) {
  s <- a$s
  h <- .transport_basis(a$k,sort(c(seq(0,1,length.out=33),.99,.998)))
  b <- h$b
  m <- .block_moments(a,FALSE,recent,h)
  lambda <- .015*(1+1/sqrt(m$ne))/sqrt(m$n)
  budget <- .08
  trust <- m$n*s$p/(60+m$n*s$p)
  w0 <- if(m$n<3L) b else .envelope_solve(h,m$t,lambda,s$p,budget)
  d <- trust*(w0-b)
  w <- b+d
  harm <- s$p*sum(d*(h$H%*%(w+b)))-2*min(0,outer(h$mu,h$mu,pmin)%*%d)
  gain <- s$p*sum(d*(2*m$t-h$H%*%(w+b)))
  stopifnot(min(w/b)>.009999,abs(sum(d))<1e-9,abs(sum(d*h$mu))<1e-9,
            gain>= -1e-10,harm<=trust*budget+1e-10)
  par <- list(positive=s$p,zero=s$zero,power=s$b,shape=a$k,basis=h,weights=w)
  fit <- list(method="envelope",n=a$n,groups=max(a$id),forward=forward,recent=recent,
    calibration_n=m$n,calibration_groups=m$ne,lambda=lambda,budget=budget,
    trust=trust,harm=harm,training_gain=gain)
  .transport_spec(s$m,par,fit)
}

#' Estimate a mean-preserving shape with a global loss envelope
#' @export
fit_envelope_kernel <- function(distance,elapsed_years=1,group=NULL,year=NULL,
                                recent=!is.null(year),power=1) {
  setup <- .transfer_setup(distance,elapsed_years,group,year,recent,power)
  .envelope_fit(setup,!is.null(year),recent)
}
