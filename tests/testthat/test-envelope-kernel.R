test_that("envelope score bounds and moments hold over the full support", {
  for(x in list(rep(1,18),1:30,c(0,0,1,1,3,5,4,2,0,8,21),c(rep(1e-8,45),1))) {
    f <- fit_envelope_kernel(x,power=.75)
    p <- f$parameters
    a <- p$weights
    h <- p$basis
    expect_equal(sum(a),1,tolerance=1e-10)
    expect_equal(sum(a*h$mu),1,tolerance=1e-10)
    expect_true(all(a>.009999*h$b))
    expect_true(f$fit$training_gain>=-1e-10)
    expect_lte(f$fit$harm,.08*f$fit$trust+1e-10)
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
test_that("envelope fit matches the common Gamma with group or time inputs", {
  x <- c(0,2,1,1,2,4,2,4,3,5,0,8)
  g <- rep(1:6,each=2)
  for(y in list(NULL,rep(1:3,each=4))) {
    f <- fit_envelope_kernel(x,group=g,year=y)
    ref <- fit_transport_kernel(x,group=g,year=y)
    expect_equal(f$annual_mean,ref$annual_mean)
    expect_equal(f$parameters$positive,ref$parameters$positive)
    expect_equal(f$parameters$shape,ref$parameters$shape)
    expect_equal(transport_crps(f,x)$gamma,transport_crps(ref,x)$gamma)
    j <- rev(seq_along(x))
    v <- fit_envelope_kernel(x[j],group=g[j],year=if(!is.null(y)) y[j])
    expect_equal(f$parameters$weights,v$parameters$weights,tolerance=1e-6)
    expect_equal(kernel_survival(c(1,2),f,1),1-attr(f,"annual_cdf")(c(1,2)),tolerance=1e-9)
  }
})
test_that("envelope fit validates inputs and reverts for tiny samples", {
  x <- fit_envelope_kernel(c(0,0,1,1))
  expect_equal(x$parameters$weights,x$parameters$basis$b)
  expect_error(fit_envelope_kernel(c(0,0)),"positive")
  expect_error(fit_envelope_kernel(c(1,2,-1)),"distance")
  expect_error(fit_envelope_kernel(1:3,year=1:2),"year")
  expect_error(fit_envelope_kernel(1:3,power=-1),"power")
})
