test_that("exact self-normalization centering and energy agree with integration", {
  h <- .pivot_basis()
  for (x in list(1:3,rep(1,10),c(.01,1,1,2,20),seq_len(45))) {
    z <- x/mean(x)
    n <- length(z)
    t <- .pivot_signal(list(center=x),h)
    nodes <- sort(unique(c(0,z,n)))
    int <- function(fun)sum(vapply(seq_len(length(nodes)-1L),function(i)
      integrate(fun,nodes[i],nodes[i+1L],abs.tol=1e-11)$value,numeric(1)))
    S <- function(u)(1-u/n)^(n-1)
    expect_equal(t$energy,int(function(u)(rowMeans(outer(u,z,"<"))-S(u))^2),
      tolerance=1e-10)
    expect_equal(t$noise,(n+1)/(2*n)-int(function(u)S(u)^2),tolerance=1e-10)
    for(j in c(1,8,16,26,28)) {
      seg <- sort(unique(c(0,n,h$q[h$q<n])))
      ref <- sum(vapply(seq_len(length(seg)-1L),function(i)
        integrate(function(u)S(u)*pmax(0,pmin(1,(exp(-u)-(1-h$u[j+1L]))/h$b[j])),
          seg[i],seg[i+1L],abs.tol=1e-12)$value,numeric(1)))
      expect_equal(t$offset[j]+drop(h$H%*%h$b)[j],ref,tolerance=1e-9)
    }
  }
})
test_that("the pivot correction is optional, mean-preserving and bounded", {
  for (x in list(1:4,c(rep(1,32),9),rep(3,12),c(0,0,1,3),c(rep(1e-9,40),1))) {
    f <- fit_pivot_kernel(x,power=.5)
    p <- f$parameters
    h <- p$basis
    expect_equal(f$annual_mean,mean(x))
    expect_equal(p$positive,mean(x>0))
    expect_equal(sum(p$weights),1)
    expect_equal(sum(h$mu*p$weights),1,tolerance=1e-9)
    expect_gt(min(p$weights/h$b),.009999)
    expect_gte(f$fit$centered_gain,f$fit$penalty-1e-10)
    d <- c(0,h$q[is.finite(h$q)],qexp(seq(.001,.999,.001)),100)*mean(x)
    time <- rep_len(c(1,4,9),length(d))
    r <- mean(x)*sqrt(time)
    q <- pivot_crps(f,d,time)
    expect_equal(q$exponential,d+r*(p$positive/2+2*expm1(-d*p$positive/r)),
                 tolerance=1e-10)
    expect_lte(f$fit$harm,.080000001)
    expect_gte(min(q$gain/r),-f$fit$harm-1e-8)
    expect_equal((q$exponential-q$pivot)/r,q$gain/r,tolerance=1e-8)
  }
  f <- fit_pivot_kernel(1:4)
  expect_equal(f$fit$trust,0)
  expect_identical(pivot_crps(f,1:8)$gain,numeric(8))
  g <- fit_pivot_kernel(c(rep(1,32),9))
  expect_gt(g$fit$trust,0)
  expect_error(pivot_crps(fit_stable_kernel(1:4),2),"pivot")
  expect_error(fit_pivot_kernel(c(0,0)),"positive")
})
test_that("pivot predictions respect time and measurement units", {
  yr <- rep(2011:2014,each=3)
  expect_equal(fit_pivot_kernel(1:12,group=rep(1:3,4),year=yr)$parameters,
               fit_pivot_kernel(1:12,year=yr)$parameters)
  expect_error(fit_pivot_kernel(1:12,group=1:3,year=yr),"group")
  x <- c(0,rep(1,12),1,1,20)
  y <- rep(2011:2014,each=4)
  f <- fit_pivot_kernel(x,year=y)
  r <- fit_local_kernel(x,year=y)
  j <- rev(seq_along(y))
  g <- fit_pivot_kernel(1e3*x[j],year=y[j])
  expect_equal(f$annual_mean,r$annual_mean)
  expect_equal(f$parameters$positive,r$parameters$positive)
  expect_equal(f$parameters$weights,g$parameters$weights,tolerance=1e-6)
  expect_equal(kernel_survival(1:4,f,1),kernel_survival(1000*(1:4),g,1),tolerance=1e-6)
})
