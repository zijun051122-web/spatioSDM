# Run from the repository root: Rscript --vanilla docs/transferable-check.R
# Synthetic audit only. Do not read or fit any validation archive.
source("docs/shoulder-evaluation.R", encoding="UTF-8")
source("R/stable_kernel.R", encoding="UTF-8")
source("docs/cohort-test.R", encoding="UTF-8")

# Numerically integrate clipped conditional survivors. No incomplete moment
# identities from the fitted kernel enter this reference calculation.
audit_reference <- function(k,u) {
  n <- length(u)-1L
  b <- diff(u)
  q <- qgamma(u,k,rate=k)
  S <- function(x,j) pmin(1,pmax(0,(pgamma(x,k,rate=k,lower.tail=FALSE)-
                                         (1-u[j+1L]))/b[j]))
  quad <- function(fn,a,b) {
    if(a==b) return(0)
    integrate(fn,a,b,abs.tol=2e-13,rel.tol=1e-11,subdivisions=500L)$value
  }
  H <- matrix(0,n,n)
  mu <- numeric(n)
  for(j in seq_len(n)) {
    mu[j] <- q[j]+quad(function(x)S(x,j),q[j],q[j+1L])
    H[j,j] <- q[j]+quad(function(x)S(x,j)^2,q[j],q[j+1L])
    if(j<n) H[j,(j+1L):n] <- H[(j+1L):n,j] <- mu[j]
  }
  M <- function(z) {
    v <- outer(z,mu,pmin)
    j <- findInterval(z,q,all.inside=TRUE)
    for(i in which(z>q[j] & z<q[j+1L]))
      v[i,j[i]] <- q[j[i]]+quad(function(x)S(x,j[i]),q[j[i]],z[i])
    v
  }
  # Independent integral of squared CDF residuals for finite outcomes.
  crps <- function(z,p,w) {
    cuts <- sort(unique(c(q,z)))
    v <- vapply(seq_len(length(cuts)-1L),function(i) {
      lo <- cuts[i]
      hi <- cuts[i+1L]
      j <- findInterval(lo,q,all.inside=TRUE)
      later <- sum(w[seq_along(w)>j])
      quad(function(x) (as.numeric(hi<=z)-p*(later+w[j]*S(x,j)))^2,lo,hi)
    },numeric(1))
    sum(v)/p
  }
  # Derivative of the partial-moment difference inside probability cell j
  # equals the difference in survival. Search for zeros on probability scale.
  extrema <- function(d) {
    root <- vapply(seq_len(n),function(j) {
      tail <- sum(d[seq_along(d)>j])
      f <- function(t) tail+d[j]*(1-t)
      if(f(0)*f(1)<0) u[j]+b[j]*uniroot(f,c(0,1),tol=1e-14)$root else u[j]
    },numeric(1))
    xx <- qgamma(unique(c(u,root)),k,rate=k)
    range(M(xx)%*%d)
  }
  list(M=M,H=H,mu=mu,b=b,crps=crps,extrema=extrema)
}

audit_case <- function(y,group=NULL,year=NULL,t=1,power=1,force_k=NULL) {
  timed <- !is.null(year)
  a <- .transfer_setup(y,t,group,year,timed,power)
  if(!is.null(force_k)) a$k <- force_k
  v <- .stable_fit(a,timed,timed)
  par <- v$parameters
  f <- v$fit
  h <- par$basis
  b <- h$b
  w <- par$weights
  d <- w-b
  p <- par$positive
  r <- v$annual_mean
  N <- sum(y>0)
  reg <- .05/sqrt(N)
  ref <- audit_reference(a$k,h$u)
  H <- ref$H
  M <- ref$M
  e_basis <- max(abs(H-h$H),abs(ref$mu-h$mu))
  stopifnot(abs(sum(w)-1)<1e-10,abs(sum(w*ref$mu)-1)<1e-9,
            min(w/b)>.009999,e_basis<1e-9)
  K <- drop(H%*%b)
  z <- y*p/(r*t^par$power)
  rawwt <- rep(1/length(y),length(y))
  if(timed) {
    rank <- match(year,sort(unique(year)))
    decay <- 2^((rank-max(rank))/max(2,sqrt(max(rank))))
    rawwt <- (rawwt+decay/sum(decay))/2
  }
  T <- drop(crossprod(rawwt,M(z)))/p-K
  # A column corresponds to one fold. cov(t(P)) uses F-1, whereas the
  # empirical distribution assigns every fold probability 1/F.
  P <- vapply(a$folds,function(s) colMeans(M(s$z))-s$p*K,numeric(length(b)))
  F <- ncol(P)
  q <- max(.1,p)
  L <- rowMeans(P)/q
  V <- tcrossprod(L-T)
  if(F>1L) V <- V + cov(t(P))*(F-1)/(F*q)
  g <- .guard_geometry(h,p)
  target <- .guard_targets(a,h,g)
  e_targets <- max(abs(target$T-T),abs(target$L-L),abs(target$V-V))
  projection <- drop(crossprod(d,P))
  spread <- mean((projection-mean(projection))^2)/q+(mean(projection)/q-sum(d*T))^2
  stopifnot(e_targets<1e-8,min(eigen(V,symmetric=TRUE,only.values=TRUE)$values)> -1e-9,
            abs(f$variation-spread)<1e-10)
  # The solver targets positive shape. On the full training set the
  # normalized weighted gain is p times the reported fitted_gain.
  trained <- transport_crps(v,y,t)
  score <- sum(rawwt*trained$gain/(r*t^par$power))
  obj <- 2*sum(d*T)-sum(d*(H%*%d))
  penalty <- 30*spread+reg*sum(d^2/b)
  e_objective <- max(abs(score-p*f$fitted_gain),abs(obj-f$fitted_gain),
                     abs(penalty-f$penalty))
  stopifnot(e_objective<1e-9,obj>=penalty-1e-10)
  # Direct CDF integration at a zero, a knot, two interior points and a tail.
  test <- qgamma(c(0,.025,.463,.9,.99992),a$k,rate=a$k)
  sc <- transport_crps(v,test*r/p)
  cg <- vapply(test,ref$crps,numeric(1),p=p,w=b)
  ca <- vapply(test,ref$crps,numeric(1),p=p,w=w)
  e_scores <- max(abs(cg-sc$gamma/r),abs(ca-sc$transport/r),
                  abs(cg-ca-sc$gain/r))
  bounds <- p*(sum(b*(H%*%b))-sum(w*(H%*%w)))+2*ref$extrema(d)
  e_bounds <- max(abs(bounds[1]+f$harm),abs(sc$lower/r+1e-10-bounds[1]),
                  abs(sc$upper/r-1e-10-bounds[2]))
  stopifnot(min(bounds)>= -.08000001,e_bounds<1e-9,e_scores<1e-8,
            all(cg-ca>=bounds[1]-1e-9),all(cg-ca<=bounds[2]+1e-9))
  # Check the unshrunk discrete problem separately. Nonnegative dual
  # multipliers can bound its objective gap without relying on stationarity.
  gap <- 0
  if(N>=3L) {
    raw <- .guard_solve(g,target$T,target$V,reg,30,.08)
    nodes <- sort(c(h$u,h$u[-1L]-b/2))
    A <- 2*sweep(M(qgamma(nodes,a$k,rate=a$k)),2,p*K)
    cost <- sum(raw*(H%*%raw))
    slack <- c(.99*b+raw,.08+drop(A%*%raw)-p*cost)
    stopifnot(min(slack)> -1e-9,abs(sum(raw))<1e-10,abs(sum(raw*ref$mu))<1e-9)
    lambda <- 1e-9/pmax(slack,1e-15)
    jac <- rbind(diag(length(b)),sweep(A,2,2*p*drop(H%*%raw)))
    D <- H+30*V+diag(reg/b)
    grad <- 2*(T-drop(D%*%raw))+drop(crossprod(jac,lambda))
    # Lagrangian Hessian is -2Dstar. Eliminate mass and mean multipliers
    # by least squares under Dstar^{-1}. Supremum increment is ||res||^2/4.
    Dstar <- D+p*sum(tail(lambda,nrow(A)))*H
    R <- chol(Dstar)
    whiten <- function(X) forwardsolve(t(R),X)
    residual <- qr.resid(qr(whiten(cbind(1,ref$mu))),whiten(grad))
    gap <- sum(lambda*slack)+sum(residual^2)/4
    lin <- 2*sum(T*raw)
    stopifnot(lin-sum(raw*(D%*%raw))> -1e-9)
    # Check the separate, continuum worst-case cap via a scalar root.
    worst <- ref$extrema(raw)[1]
    harm <- function(x) 2*x*(p*sum(raw*K)-worst)+p*x*x*cost
    cap <- if(harm(1)<=.08) 1 else uniroot(function(x)harm(x)-.08,c(0,1),tol=1e-12)$root
    stopifnot(abs(cap-f$cap)<1e-8,max(abs(d-raw*f$trust))<1e-9)
    if(f$trust>0)stopifnot(abs(f$trust-N/(N+40)*cap)<1e-8)
  } else stopifnot(f$trust==0,all(d==0))
  c(p=p,k=a$k,folds=F,harm=f$harm,cap=f$cap,basis=e_basis,target=e_targets,
    objective=e_objective,crps=e_scores,extrema=e_bounds,dual_gap=gap)
}

audit_run <- function() {
  short <- c(0,.1,.1,.1,.4,.6,1,2,9,10,20)
  irregular <- rep(c(2000,2002,2003,2008,2012,2019),c(2,5,4,3,6,4))
  cases <- list(
    singleton=list(y=2),
    two_pos=list(y=c(0,1,0,2,0),group=c(1,2,3,2,3)),
    one_group=list(y=short,group=rep(1,length(short))),
    sparse=list(y=c(rep(0,97),.3,1,10),group=rep(1:10,10)),
    timed=list(y=rep(c(0,0,.1,.4,.8,3,5,18),3),year=irregular,t=rep(1:4,6),power="estimate"),
    no_positive_early=list(y=c(rep(0,12),short,1),year=irregular),
    tied=list(y=rep(1,120),group=rep(1:12,10)),
    lower_shape=list(y=short,force_k=.03),
    upper_shape=list(y=short,force_k=200),
    low_scale=list(y=short*1e-80),
    high_scale=list(y=short*1e80),
    long_tail=list(y=c(rep(c(0,.01,.1),30),.2,20,1e4),group=rep(1:3,31)))
  ans <- t(vapply(cases,function(x)do.call(audit_case,x),numeric(11L)))
  print(signif(ans,5))
  print(apply(abs(ans[,6:11]),2,max))
  stopifnot(max(ans[,"dual_gap"])<1e-6,min(ans[,"cap"])<.99)
  audit_atoms()
  invisible(ans)
}
# A three-cluster construction with two complete possible archives per
# cluster. The training histories and every test-year/group size are fixed.
# Only the distances of future individuals in each cluster may change.
# This is a check for independent heterogeneous clusters, not a claim about
# iid archives, spatially restricted supports or unrelated physical designs.
audit_atoms <- function() {
  train <- list(c(.1,.1,.1,.4,.6,1,2,9,10,20),rep(c(.15,2,3),each=8),
                c(.1,.15,.16,1,3,5,9))
  pair <- vapply(train,function(x) {
    model <- fit_stable_kernel(x)
    test <- c(x,.65*mean(x))
    gain <- function(y) transport_crps(model,y)$gain/model$annual_mean
    # Every adverse score is realized at a finite observed test distance.
    adverse <- rep(test[which.min(gain(test))],length(test))
    c(mean(gain(test)),mean(gain(adverse)))
  },numeric(2))
  m <- c(6,1,9) # perfectly correlated replicas within a cluster
  y <- pair[1,]
  a <- pair[2,]
  w <- m/sum(m)
  pi <- atom(y,m,a)
  # Independent KKT check: maximize sum(log(pi)) at sum w*E[Y]=0.
  # For free coordinates w*(y-a)*pi must be constant. Saturated pi=1
  # have no larger cost, by concavity this suffices for global optimality.
  free <- pi<1-1e-8
  level <- mean((w*pi*(y-a))[free])
  stopifnot(all(a<0),all(y>0),any(free),all(pi>0),all(pi<=1),
            max(abs(pi-pmin(1,level/(w*(y-a)))))<1e-8)
  patterns <- as.matrix(expand.grid(rep(list(0:1),length(pi))))
  X <- sapply(seq_along(w),function(i)ifelse(patterns[,i],y[i],a[i]))
  prob <- apply(patterns,1,function(r)prod(ifelse(r==1,pi,1-pi)))
  estimand <- sum(prob*(X%*%w))
  ev <- apply(X,1,function(x)cluster_e(x,m,.08000001)["E"])
  hit <- sum(prob[rowSums(patterns)==length(pi)])
  stopifnot(abs(sum(prob)-1)<1e-12,estimand<=1e-12,estimand>= -1e-9,
            sum(prob*ev)<=1+1e-10,abs(hit-prod(pi))<1e-12,hit>.05)
  # A deterministic level-.05 test valid for all such cluster laws cannot
  # reject at this particular synthetic archive. Its rejection probability
  # under the constructed null would be at least hit. The result does not
  # rule out power at other archives or tests assuming narrower support.
  print(c(null_mean=estimand,expected_e=sum(prob*ev),observed_archive_mass=hit))
  invisible(pi)
}

if(sys.nframe()==0L)audit_run()
