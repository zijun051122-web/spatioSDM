test_that("block kernel has the same window scales, shape and zero mass", {
  x <- c(0,1,2,2,3,1,2,1,0,3,4,12,1,1,5,20,21,4)
  g <- rep(1:6,each=3)
  for (method in c("spectral","peak")) {
    f <- fit_block_kernel(x,year=g,power=.75,method=method)
    a <- fit_transport_kernel(x,year=g,power=.75)
    p <- f$parameters
    expect_equal(p$shape,a$parameters$shape)
    expect_equal(p$zero,a$parameters$zero)
    expect_equal(f$annual_mean,a$annual_mean)
    expect_equal(sum(p$weights),1,tolerance=1e-10)
    expect_equal(sum(p$weights*p$basis$mu),1,tolerance=1e-10)
    expect_true(all(p$weights>.0099*p$basis$b))
    expect_equal(f$fit$forward_groups,4)
    u <- seq(.1,.99,length.out=16)
    q <- attr(f,"annual_q")(u)
    ok <- u>p$zero
    expect_equal(attr(f,"annual_cdf")(q[ok]),u[ok],tolerance=1e-8)
    expect_equal(kernel_survival(2^(.75)*q[ok],f,2),1-u[ok],tolerance=1e-8)
    j <- rev(seq_along(x))
    b <- fit_block_kernel(x[j],year=g[j],power=.75,method=method)
    expect_equal(p$weights,b$parameters$weights,tolerance=1e-7)
  }
})
test_that("bounded loss holds at each interval and in the tails", {
  for(x in list(rep(1,20),rep(c(0,1,2,2,4),8),c(rep(1e-6,40),100))) {
    for(method in c("spectral","peak")) {
      f <- fit_block_kernel(x,method=method,budget=1e-4)
      p <- f$parameters
      y <- c(0,1e-5,1,1e5,stats::qgamma(seq(.001,.999,by=.001),p$shape,rate=p$shape))
      d <- transport_crps(f,y*f$annual_mean/p$positive)
      expect_true(all(d$gain>=d$lower & d$gain<=d$upper))
      expect_true(min(d$lower)/f$annual_mean>=-(if(method=="spectral") .08 else .0001)-1e-8)
      # For far-tail distances the subtraction loses significant digits.
      expect_lt(max(abs(d$gain-(d$gamma-d$transport)))/f$annual_mean,1e-9)
      if(method=="peak") expect_equal(min(d$gain),d$gain[1],tolerance=1e-9)
    }
  }
})
test_that("calibration respects the number of blocks and validates the budget", {
  for (m in c("spectral","peak")) {
    f <- fit_block_kernel(1:6,group=rep("a",6),method=m)
    expect_equal(f$parameters$weights,f$parameters$basis$b)
    x <- fit_block_kernel(1:6,year=rep(1:2,each=3),method=m)
    expect_equal(x$fit$forward_groups,1)
    expect_equal(x$fit$calibration_n,6)
    expect_equal(fit_block_kernel(c(0,0,1,2),method=m)$parameters$weights,
                 fit_block_kernel(c(0,0,1,2),method=m)$parameters$basis$b)
  }
  for(b in list(-1,NA_real_,1:2,Inf,"a",matrix(1),0,2))
    expect_error(fit_block_kernel(1:3,budget=b),"budget")
  expect_error(fit_block_kernel(1:3,method="bad"),"arg")
  expect_error(fit_block_kernel(1:3,year=c(1,2)),"year")
})
