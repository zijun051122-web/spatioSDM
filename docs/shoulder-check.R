# Evaluate the local smoother, full and restricted CRPS, independent of the
# analytic partial-moment code. No calibration or study selection here.
source("docs/shoulder-evaluation.R",encoding="UTF-8")
check_one <- function(x,g=NULL,yr=NULL) {
  f <- fit_shoulder_kernel(x,group=g,year=yr)
  par <- f$parameters
  p <- par$positive; k <- par$shape; h <- par$basis
  r <- f$annual_mean
  v <- c(0,.03,.4,1,1.9,5,23)
  sc <- transport_crps(f,v*r/p)
  H <- function(z) {
    prob <- pgamma(z,k,rate=k)
    j <- findInterval(prob,h$u,all.inside=TRUE)
    mass <- c(0,cumsum(par$weights))
    mass[j]+(prob-h$u[j])*par$weights[j]/h$b[j]
  }
  G <- function(z)pgamma(z,k,rate=k)
  band <- qgamma(c(.5,.9),k,rate=k)
  pair <- function(y) {
    grid <- sort(unique(c(h$q,y,band)))
    m <- vapply(seq_len(length(grid)-1L),function(i){
      g <- function(z) ((p*(1-G(z))-(z<y))^2-(p*(1-H(z))-(z<y))^2)/p
      integrate(g,grid[i],grid[i+1L],abs.tol=1e-12,rel.tol=1e-10)$value
    },numeric(1))
    c(sum(m),sum(m[which(grid>=band[1]&grid<band[2])]))
  }
  got <- t(vapply(v,pair,numeric(2)))
  expect <- cbind(sc$gain/r,shoulder_mid(f,v*r/p))
  stopifnot(max(abs(got-expect))<1e-8)
  d <- par$weights-h$b
  min_gain <- function(t)transport_crps(f,t*r/p)$gain/r
  e <- min(vapply(seq_along(h$b),function(i) {
     yy <- c(h$u[i],h$u[i+1L])
     phi <- function(u) if(u>=1)min_gain(0) else min_gain(qgamma(u,k,rate=k))
     min(phi(yy[1]),phi(yy[2]),optimize(phi,yy,tol=1e-11)$objective)
  },numeric(1)))
  stopifnot(abs(f$fit$harm+e)<1e-8)
  data.frame(n=length(x),p=p,shape=k,full_error=max(abs(got[,1]-expect[,1])),
      middle_error=max(abs(got[,2]-expect[,2])),worst=e,declared=f$fit$harm)
}
a <- rbind(check_one(1:16,rep(1:4,4)),
  check_one(rep(1,22)),check_one(c(rep(1e-7,12),1)),check_one(c(rep(0,40),1,3,10,10)),
  check_one(c(0,.1,.4,.6,.1,.8,1,1.7,3,4),yr=rep(1:5,each=2)),check_one(c(0,1,1,0)))
print(a,digits=6)
write.csv(a,"docs/shoulder-numerics.csv",row.names=FALSE)
