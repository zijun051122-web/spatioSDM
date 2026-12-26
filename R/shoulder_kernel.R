# M_j averaged over Uniform(x-h,x+h); each interval preserves its centre.
.mid_moment <- function(h,x,wt,half) {
  primitive <- function(z) {
    k <- h$shape
    f <- pgamma(z,k,rate=k)
    m <- pgamma(z,k+1,rate=k)
    v <- (1+1/k)*pgamma(z,k+2,rate=k)
    s <- (1+1/k)*pgamma(h$q,k+2,rate=k)
    a <- vapply(seq_along(h$b),function(i) {
      t <- (z*(m-h$m[i])-.5*(v-s[i])+.5*z^2*(h$u[i+1L]-f))/h$b[i]
      t[z<=h$q[i]] <- .5*z[z<=h$q[i]]^2
      t[z>=h$q[i+1L]] <- h$mu[i]*z[z>=h$q[i+1L]]-.5*h$nu[i]
      t
    },numeric(length(z)))
    matrix(a,nrow=length(z))
  }
  ok <- half>1e-14 & x<1e70
  M <- matrix(0,nrow=length(x),ncol=length(h$b))
  if(any(ok)) {
    hi <- x[ok]+half[ok]
    lo <- x[ok]-half[ok]
    m <- (primitive(hi)-primitive(lo))/(2*half[ok])
    # Avoid cancellation for intervals strictly to the left or right.
    for(j in seq_along(h$b)) {
      m[lo>=h$q[j+1L],j] <- h$mu[j]
      m[hi<=h$q[j],j] <- x[ok][hi<=h$q[j]]
    }
    M[ok,] <- m
  }
  if(any(!ok)) M[!ok,] <- matrix(.transport_m(x[!ok],h),nrow=sum(!ok))
  drop(crossprod(wt,M))
}
.mid_width <- function(s,k,mult,focus=TRUE) {
  x <- s$center
  u <- pgamma(x,k,rate=k)
  if(!mult)return(x*0)
  # Pair distances in rank space. A crowded shoulder should be resolved
  # even if more distant neighbours on the opposite side lie in the tail.
  n <- length(x)
  z <- sort(x)
  r <- rank(x,ties.method="average")
  half <- function(span) {
    l <- z[pmax(1L,floor(r)-span)]
    a <- z[pmin(n,ceiling(r)+span)]
    sqrt(x-l+(a-l)*.1)*sqrt(a-x+(a-l)*.1)/.6
  }
  d <- (half(ceiling(sqrt(n)))+2*half(ceiling(sqrt(n)/2)))/3
  rho <- if(focus) pmax(0,pmin(1,(u-.4)/.1,(.97-u)/.07)) else 0
  x*pmin(.9,pmax(.015,mult*(1-.55*rho)*d/x))
}
.mid_setup <- function(a) {
  .transport_basis(a$k,c(0,.025,.075,.15,.25,.35,.45,seq(.5,.9,.025),.94,.97,.99,.998,1))
}
.mid_min <- function(h,d) {
  s <- c(rev(cumsum(rev(d))),0)
  i <- which(s[-1]*s[-length(s)]<0)
  u <- h$u[i]+h$b[i]*s[i]/d[i]
  nodes <- c(h$q,stats::qgamma(pmin(1,pmax(0,u)),h$shape,rate=h$shape))
  min(drop(.transport_m(nodes,h)%*%d))
}


# All bandwidths use the same shape, weights, rate and penalty reference.
# The optional flat version is used for a matched ablation in the study.
.mid_fit <- function(a,forward,recent,flat=FALSE,focus=TRUE) {
  h <- .mid_setup(a)
  b <- h$b
  K <- drop(h$H%*%b)
  penalty <- 4*sqrt(a$mass)
  width <- c(.25,.75,1.5,2.5)
  mid <- (h$u[-1L]-b/2)>.5 & (h$u[-1L]-b/2)<.9
  direction <- function(s,v) {
    n <- length(s$center)
    if(!s$p || n<3L)return(numeric(length(b)))
    half <- if(flat) s$center*min(.9,.3*v) else .mid_width(s,a$k,v,focus)
    t <- .mid_moment(h,s$center,s$wt,half)
    reg <- .02*(1+sqrt(a$mass))/sqrt(n)
    pen <- reg*ifelse(mid & !flat & focus,.5,1)
    .transport_opt(h,t,pen)-b
  }
  internal <- function(s) {
    if(!a$multiple || !s$p || length(s$center)<3L)
      return(matrix(0,length(width),2L))
    L <- 2*(colMeans(matrix(.transport_m(s$z,h),nrow=length(s$z)))-s$p*K)
    t(vapply(width,function(v) {
      d <- direction(s,v)
      c(sum(d*L),max(0,s$p*sum(d*(h$H%*%d))))
    },numeric(2)))
  }
  cv <- Reduce("+",lapply(a$folds,internal))/length(a$folds)
  L <- cv[,1]
  C <- cv[,2]
  raw <- pmax(0,pmin(1,L/(2*pmax(C,1e-20))))
  raw[C<=1e-16] <- 1
  w <- (raw+penalty)/(1+penalty)
  obj <- L*w-C*(w^2+penalty*(w-1)^2)
  j <- if(max(abs(obj))<1e-14) 2L else which.max(obj)
  s <- a$s
  d <- direction(s,width[j])
  A <- 2*s$p*sum(d*K)-2*.mid_min(h,d)
  Q <- max(0,s$p*sum(d*(h$H%*%d)))
  budget <- .08
  cap <- 2*budget/max(1e-14,A+sqrt(A^2+4*Q*budget))
  amp <- min(w[j],cap)
  harm <- amp*A+amp^2*Q
  weights <- b+amp*d
  stopifnot(abs(sum(weights)-1)<1e-9,min(weights/b)>.009999,
            abs(sum(h$mu*weights)-1)<1e-9,harm<=budget+1e-9)
  par <- list(positive=s$p,zero=s$zero,power=s$b,shape=a$k,basis=h,weights=weights)
  fit <- list(method="shoulder",n=a$n,groups=max(a$id),forward=forward,recent=recent,
     calibration_n=length(s$center),effective_groups=1/a$mass,flat=flat,focus=focus&&!flat,
     width=width[j],trust=amp,harm=harm,budget=budget,selected=j,
     cv=data.frame(width=width,linear=L,cost=C,amplitude=w,objective=obj))
  .transport_spec(s$m,par,fit)
}

#' Mean-preserving local smoothing on the middle and upper probability range
#' @export
fit_shoulder_kernel <- function(distance,elapsed_years=1,group=NULL,year=NULL,
                                recent=!is.null(year),power=1) {
  a <- .transfer_setup(distance,elapsed_years,group,year,recent,power)
  .mid_fit(a,!is.null(year),recent)
}
