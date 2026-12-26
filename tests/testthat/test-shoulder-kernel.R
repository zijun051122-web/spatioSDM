test_that("shoulder score bounds and moments hold over the full support", {
  for(x in list(rep(1,18),1:30,c(0,0,1,1,3,5,4,2,0,8,21),c(rep(1e-8,45),1))) {
    f <- fit_shoulder_kernel(x,power=.75)
    p <- f$parameters
    a <- p$weights
    h <- p$basis
    expect_equal(sum(a),1,tolerance=1e-10)
    expect_equal(sum(a*h$mu),1,tolerance=1e-10)
    expect_true(all(a>.009999*h$b))
    expect_true(f$fit$trust>=0 && f$fit$trust<=1)
    expect_lte(f$fit$harm,.08+1e-10)
    z <- c(0,1,1e5,h$mu,h$q[is.finite(h$q)],
           stats::qgamma(seq(.001,.999,by=.001),p$shape,rate=p$shape))
    t <- rep_len(c(1,3,10),length(z))
    r <- f$annual_mean*t^.75
    v <- transport_crps(f,z*r/p$positive,t)
    expect_true(all(v$gain/r>=-f$fit$harm-1e-9))
    expect_true(all(v$lower/r>=-f$fit$harm-1e-8))
    expect_lt(max(abs(v$gain-(v$gamma-v$transport))/r),1e-8)
  }
})
test_that("shoulder fit matches the common Gamma with group or time inputs", {
  x <- c(0,2,1,1,2,4,2,4,3,5,0,8)
  g <- rep(1:6,each=2)
  for(y in list(NULL,rep(1:3,each=4))) {
    f <- fit_shoulder_kernel(x,group=g,year=y)
    ref <- fit_transport_kernel(x,group=g,year=y)
    expect_equal(f$annual_mean,ref$annual_mean)
    expect_equal(f$parameters$positive,ref$parameters$positive)
    expect_equal(f$parameters$shape,ref$parameters$shape)
    expect_equal(transport_crps(f,x)$gamma,transport_crps(ref,x)$gamma)
    j <- rev(seq_along(x))
    v <- fit_shoulder_kernel(x[j],group=g[j],year=if(!is.null(y)) y[j])
    expect_equal(f$parameters$weights,v$parameters$weights,tolerance=1e-6)
    expect_equal(kernel_survival(c(1,2),f,1),1-attr(f,"annual_cdf")(c(1,2)),tolerance=1e-9)
  }
})
test_that("shoulder fit validates inputs and reverts for tiny samples", {
  x <- fit_shoulder_kernel(c(0,0,1,1))
  expect_equal(x$parameters$weights,x$parameters$basis$b)
  expect_error(fit_shoulder_kernel(c(0,0)),"positive")
  expect_error(fit_shoulder_kernel(c(1,2,-1)),"distance")
  expect_error(fit_shoulder_kernel(1:3,year=1:2),"year")
  expect_error(fit_shoulder_kernel(1:3,power=-1),"power")
})


test_that("integrated smoothed target matches direct quadrature", {
  h <- .mid_setup(list(k=1.3))
  x <- c(.21,.37,.37,.9,1,1.5,2,4)
  s <- list(center=x,wt=rep(1/length(x),length(x)))
  half <- .mid_width(s,1.3,.75)
  expect_true(all(half>=.015*x & half<=.9*x))
  expect_equal(half[2],half[3])
  expect_true(any(half < .mid_width(s,1.3,.75,FALSE)))
  got <- .mid_moment(h,x,s$wt,half)
  for (i in c(1,7,12,19,23,25,28)) {
    a <- vapply(seq_along(x),function(j)
      integrate(function(y)matrix(.transport_m(y,h),nrow=length(y))[,i],
        x[j]-half[j],x[j]+half[j],abs.tol=1e-10,rel.tol=1e-9)$value/(2*half[j]),numeric(1))
    expect_equal(got[i],mean(a),tolerance=1e-7)
  }
})
test_that("bandwidth choice is invariant to distance units", {
  x <- c(0,1,1,2,3,4,1,8,10,6,7,22,11,8,4,7)
  a <- fit_shoulder_kernel(x,year=rep(1:4,each=4))
  b <- fit_shoulder_kernel(100*x,year=rep(1:4,each=4))
  expect_equal(a$fit$width,b$fit$width)
  expect_equal(a$parameters$weights,b$parameters$weights,tolerance=1e-6)
  expect_equal(100*a$annual_mean,b$annual_mean)
  expect_equal(a$fit$selected,which.max(a$fit$cv$objective))
})
