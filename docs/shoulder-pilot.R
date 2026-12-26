# Only historical archives are used to compare these local smoothing rules.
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
  if(all(half==0)) M <- matrix(.transport_m(x,h),nrow=length(x)) else
    M <- (primitive(x+half)-primitive(x-half))/(2*half)
  drop(crossprod(wt,M))
}
.mid_width <- function(s,k,mult) {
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
    sqrt((x-l+(a-l)*.1)*(a-x+(a-l)*.1))/.6
  }
  d <- (half(ceiling(sqrt(n)))+2*half(ceiling(sqrt(n)/2)))/3
  rho <- pmax(0,pmin(1,(u-.4)/.1,(.97-u)/.07))
  x*pmin(.9,pmax(.015,mult*(1-.55*rho)*d/x))
}
.mid_setup <- function(a) {
  .transport_basis(a$k,c(0,.025,.075,.15,.25,.35,.45,seq(.5,.9,.025),.94,.97,.99,.998,1))
}
.mid_solve <- function(h,target,pen) {
  b <- h$b
  # Exact active-set quadratic solution. Each segment has its own ridge.
  Q <- h$H+diag(pen/b)
  rhs <- target+pen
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
      stop("Local probability calibration failed numerical checks.")
    return(w)
  }
  stop("Local probability calibration did not converge.")
}
.mid_min <- function(h,d) {
  s <- c(rev(cumsum(rev(d))),0)
  i <- which(s[-1]*s[-length(s)]<0)
  u <- h$u[i]+h$b[i]*s[i]/d[i]
  nodes <- c(h$q,stats::qgamma(pmin(1,pmax(0,u)),h$shape,rate=h$shape))
  min(drop(.transport_m(nodes,h)%*%d))
}
