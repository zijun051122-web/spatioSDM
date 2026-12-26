# Candidate family for the historical development screen only.
source("R/envelope_kernel.R",encoding="UTF-8")
.screen_fit <- function(a,forward,recent,budget=.003,reg=.003,discount=0,blend=0) {
  s <- a$s
  h <- .transport_basis(a$k,sort(c(seq(0,1,length.out=33),.99,.998)))
  b <- h$b
  m <- .block_moments(a,FALSE,recent,h)
  t <- m$t
  if(forward && blend>0) {
    v <- .block_moments(a,TRUE,recent,h)
    t <- (1-blend)*t+blend*v$t
  }
  if(discount>0) {
    v <- sqrt(b)
    U <- qr.Q(qr(cbind(v,v*h$mu)),complete=TRUE)[,-(1:2),drop=FALSE]*v
    Q <- U%*%eigen(crossprod(U,h$H%*%U),symmetric=TRUE)$vectors
    A <- drop(h$H%*%b)
    l <- drop(crossprod(Q,t-A))
    k <- l^2/pmax(1e-30,l^2+discount*colSums((m$e%*%Q)^2))
    t <- A+drop(Q%*%(l*k))/b
  }
  lambda <- reg*(1+1/sqrt(m$ne))/sqrt(m$n)
  w <- if(m$n<3L) b else .envelope_solve(h,t,lambda,s$p,budget)
  d <- w-b
  harm <- s$p*sum(d*(h$H%*%(w+b)))-2*min(0,outer(h$mu,h$mu,pmin)%*%d)
  stopifnot(min(w/b)>.009999,abs(sum(d))<1e-9,abs(sum(d*h$mu))<1e-9,
            harm<=budget+1e-10)
  par <- list(positive=s$p,zero=s$zero,power=s$b,shape=a$k,basis=h,weights=w)
  fit <- list(method="envelope",n=a$n,groups=max(a$id),forward=forward,recent=recent,
    calibration_n=m$n,calibration_groups=m$ne,lambda=lambda,budget=budget,harm=harm,
    training_gain=s$p*sum(d*(2*t-h$H%*%(w+b))))
  .transport_spec(s$m,par,fit)
}
