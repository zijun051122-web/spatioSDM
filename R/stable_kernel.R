# The columns of Z span both mass and mean preserving increments.
# In these coordinates each score constraint is a concave quadratic.
.guard_geometry <- function(h,p) {
  b <- h$b
  root <- sqrt(b)
  Z <- root*qr.Q(qr(cbind(root,root*h$mu)),complete=TRUE)[,-(1:2),drop=FALSE]
  u <- sort(c(h$u,h$u[-1L]-b/2))
  m <- .transport_m(stats::qgamma(u,h$shape,rate=h$shape),h)
  H <- crossprod(Z,h$H%*%Z)
  K <- drop(h$H%*%b)
  list(Z=Z,H=H,K=K,score=2*sweep(m,2,p*K)%*%Z,p=p,b=b)
}
.guard_solve <- function(g,T,V,reg,stability,budget) {
  Z <- g$Z
  J <- g$p*g$H
  Q <- g$H+stability*crossprod(Z,V%*%Z)+diag(reg,ncol(Z))
  t0 <- drop(crossprod(Z,T))
  A <- g$score
  base <- .99*g$b
  x <- numeric(ncol(Z))
  # Follow the logarithmic barrier path. An analytic global cap is applied
  # after the final step even if the numerical optimum is approximate.
  for(tau in c(1e-4,1e-5,1e-6,1e-7,1e-8,1e-9)) {
    for(iter in seq_len(24L)) {
      a <- base+drop(Z%*%x)
      jx <- drop(J%*%x)
      b <- budget+drop(A%*%x)-sum(x*jx)
      D <- sweep(A,2,2*jx)
      E <- rbind(Z/a,D/b)
      grad <- 2*drop(Q%*%x)-2*t0-tau*colSums(E)
      hess <- 2*Q+tau*(crossprod(E)+2*sum(1/b)*J)
      # Equilibrate near tight constraints. A vanishing diagonal ridge is
      # used in the search direction only, never in the criterion.
      scale <- sqrt(diag(hess))
      stepmat <- hess/outer(scale,scale)
      diag(stepmat) <- 1+1e-11
      v <- -drop(solve(stepmat,grad/scale))/scale
      descent <- sum(v*grad)
      if(descent>= -max(1e-16,tau*1e-5))break
      da <- drop(Z%*%v)/a
      db <- drop(D%*%v)/b
      sq <- sum(v*(J%*%v))/b
      l <- 2*sum(v*(Q%*%x-t0))
      q <- sum(v*(Q%*%v))
      step <- 1
      while(step>1e-14) {
        ratio <- step*c(da,db-step*sq)
        if(min(ratio)> -1 && step*(l+step*q)-tau*sum(log1p(ratio))<=.01*step*descent)break
        step <- step/2
      }
      if(step<=1e-14)break
      x <- x+step*v
    }
  }
  drop(Z%*%x)
}
.guard_targets <- function(a,h,g) {
  s <- a$s
  M <- function(z)matrix(.transport_m(z,h),nrow=length(z))
  T <- drop(crossprod(s$wt,M(s$center)))-g$K
  P <- do.call(rbind,lapply(a$folds,function(f)colMeans(M(f$z))-f$p*g$K))
  q <- max(.1,s$p)
  L <- colMeans(P)/q
  V <- crossprod(sweep(P,2,colMeans(P)))/(nrow(P)*q)+tcrossprod(L-T)
  list(T=T,V=V,L=L)
}

.stable_fit <- function(a,forward,recent,stability=30,shrink=40,joint=TRUE) {
  h <- .mid_setup(a)
  s <- a$s
  p <- s$p
  n <- length(s$center)
  b <- h$b
  g <- .guard_geometry(h,p)
  targets <- .guard_targets(a,h,g)
  reg <- .05/sqrt(n)
  B <- .08
  d <- numeric(length(b))
  if(n>=3L) {
    if(joint) {
      d <- .guard_solve(g,targets$T,targets$V,reg,stability,B)
    } else {
      aux <- h
      aux$H <- h$H+stability*targets$V
      d <- .transport_opt(aux,drop(aux$H%*%b)+targets$T,reg)-b
    }
  }
  # Check the achieved objective directly. The final guarantee does not
  # depend on solving a barrier subproblem to a particular tolerance.
  variation <- max(0,sum(d*(targets$V%*%d)))
  cost <- max(0,sum(d*(h$H%*%d)))
  penalty <- stability*variation+reg*sum(d^2/b)
  linear <- 2*sum(d*targets$T)
  A <- 2*p*sum(d*g$K)-2*.mid_min(h,d)
  cap <- min(1,2*B/max(1e-14,A+sqrt(A^2+4*p*cost*B)))
  amp <- if(linear<=cost+penalty) 0 else cap*n/(n+shrink)
  harm <- amp*A+p*cost*amp^2
  w <- b+amp*d
  stopifnot(min(w/b)>.009999,abs(sum(w)-1)<1e-9,
            abs(sum(w*h$mu)-1)<1e-9,harm<=B+1e-9)
  par <- list(positive=p,zero=s$zero,power=s$b,shape=a$k,basis=h,weights=w)
  fit <- list(method="stable",n=a$n,groups=max(a$id),forward=forward,recent=recent,
     calibration_n=n,effective_groups=1/a$mass,stability=stability,shrink=shrink,
     joint=joint,trust=amp,harm=harm,budget=B,cap=cap,variation=variation*amp^2,
     fitted_gain=amp*linear-amp^2*cost,penalty=penalty*amp^2)
  .transport_spec(s$m,par,fit)
}

#' Mean-preserving kernel with loss sensitivity regularization across folds
#' @export
fit_stable_kernel <- function(distance,elapsed_years=1,group=NULL,year=NULL,
                              recent=!is.null(year),power=1) {
  a <- .transfer_setup(distance,elapsed_years,group,year,recent,power)
  .stable_fit(a,!is.null(year),recent)
}
