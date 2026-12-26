# Adjacent transfers are generators, not a menu of competing fits. Each
# takes mass from both neighbours in proportions that preserve the mean.
.cohort_basis <- function(h) {
  n <- length(h$b)
  i <- 2L:(n-1L)
  rho <- (h$mu[i+1L]-h$mu[i])/(h$mu[i+1L]-h$mu[i-1L])
  I <- diag(n)
  I[,i]-sweep(I[,i-1L],2L,rho,"*")-sweep(I[,i+1L],2L,1-rho,"*")
}

# Solve a single strictly convex program. Slack constraints impose the
# density floor, nonnegative generator coefficients and a worst-case
# excess CRPS. Interior Newton iterates are always feasible.
.cohort_solve <- function(B,b,K,A,L,penalty,budget) {
  n <- ncol(B)
  Q <- K+penalty
  scale <- max(abs(L),1e-9)
  if(max(L)<=0) return(rep(0,n))
  u <- rep(min(b)*.02,n)
  slack <- function(v) budget-sum(v*(2*A+K%*%v))
  while(slack(u)<budget/2) u <- u/2
  obj <- function(v,tau) {
    z <- drop(.99*b+B%*%v)
    r <- slack(v)
    if(min(z,v,r)<=0) return(Inf)
    sum(v*(Q%*%v-2*L))-tau*(sum(log(v))+sum(log(z))+log(r))
  }
  for(tau in scale*c(1e-3,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9)) {
    for(iter in seq_len(60L)) {
      z <- drop(.99*b+B%*%u)
      r <- slack(u)
      g <- 2*drop(A+K%*%u)/r
      grad <- 2*drop(Q%*%u-L)+tau*(g-1/u-drop(crossprod(B,1/z)))
      H <- 2*Q+tau*(diag(1/u^2,n)+crossprod(B/z)+2*K/r+tcrossprod(g))
      # Diagonal equilibration for skewed Gamma laws.
      s <- sqrt(diag(H))
      step <- drop(solve(H/outer(s,s),grad/s,tol=1e-19))/s
      dec <- sum(step*grad)
      if(dec<=max(1e-20,tau*1e-5)) break
      a <- 1
      old <- obj(u,tau)
      while(obj(u-a*step,tau)>old-.01*a*dec && a>1e-14) a <- a/2
      if(a<=1e-14) break
      u <- u-a*step
    }
  }
  if(sum(u*(Q%*%u-2*L))>=0) return(rep(0,n))
  u
}

.cohort_fit <- function(a,forward,recent,budget=.002,reg=.003,discount=.25,blend=0) {
  s <- a$s
  h <- .transport_basis(a$k,sort(c(seq(0,1,length.out=33),.99,.998)))
  b <- h$b
  B <- .cohort_basis(h)
  K <- crossprod(B,h$H%*%B)
  A <- drop(crossprod(B,h$H%*%b))
  m <- .block_moments(a,FALSE,recent,h)
  t <- m$t
  if(forward && blend>0) {
    v <- .block_moments(a,TRUE,recent,h)
    t <- (1-blend)*t+blend*v$t
  }
  noise <- sqrt(colSums((m$e%*%B)^2))
  lambda <- reg*(1+1/sqrt(m$ne))/sqrt(m$n)
  L <- drop(crossprod(B,t))-A-discount*noise
  R <- lambda*crossprod(B/sqrt(b))
  u <- if(m$n<3L) rep(0,ncol(B)) else
    .cohort_solve(B,b,K,A,L,R,budget/s$p)
  d <- drop(B%*%u)
  w <- b+d
  harm <- s$p*sum(u*(2*A+K%*%u))
  stopifnot(min(w/b)>.009999,abs(sum(d))<1e-9,abs(sum(d*h$mu))<1e-9,
            harm<=budget+1e-10,min(u)>=0)
  par <- list(positive=s$p,zero=s$zero,power=s$b,shape=a$k,basis=h,weights=w)
  fit <- list(method="cohort",n=a$n,groups=max(a$id),forward=forward,recent=recent,
    calibration_n=m$n,calibration_groups=m$ne,lambda=lambda,coefficients=u,
    budget=budget,harm=harm,training_gain=s$p*sum(u*(2*L-K%*%u)))
  .transport_spec(s$m,par,fit)
}
