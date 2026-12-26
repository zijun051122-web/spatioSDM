test_that("stability penalty preserves the common reference and the full loss cap", {
  for (x in list(rep(1,8),c(1,0,0,1,0,0,0,0),1:8,c(rep(1e-7,7),1),
                 c(0,0,1,2,3,4,8,2),c(2,5,3,1,1,2,2,4))) {
    yr <- rep(1:4,each=2)
    f <- fit_stable_kernel(x,year=yr,power=.7)
    a <- fit_local_kernel(x,year=yr,power=.7)
    p <- f$parameters
    h <- p$basis
    expect_equal(f$annual_mean,a$annual_mean)
    expect_equal(p$shape,a$parameters$shape)
    expect_equal(p$positive,a$parameters$positive)
    expect_equal(sum(p$weights),1,tolerance=1e-10)
    expect_equal(sum(h$mu*p$weights),1,tolerance=1e-10)
    expect_gt(min(p$weights/h$b),.009999)
    expect_gte(f$fit$fitted_gain,f$fit$penalty-1e-10)
    expect_lte(f$fit$harm,.080000001)
    z <- c(0,1,1e5,h$q[is.finite(h$q)],qgamma(seq(.001,.999,.001),p$shape,rate=p$shape))
    time <- rep_len(c(1,2,10),length(z))
    r <- f$annual_mean*time^.7
    s <- transport_crps(f,r*z/p$positive,time)
    expect_gte(min(s$gain/r),-f$fit$harm-1e-8)
    expect_lt(max(abs(s$gamma-s$transport-s$gain)/r),1e-8)
    expect_equal(kernel_survival(c(1,2),f,1),1-attr(f,"annual_cdf")(c(1,2)),tolerance=1e-9)
  }
})
test_that("joint fit is invariant under units and within-fold permutations", {
  d <- c(0,1,1,4,5,1,3,6,5,8,7,0,10,22,42,8)
  g <- rep(1:8,each=2)
  year <- rep(1:4,each=4)
  i <- rev(seq_along(g))
  f <- fit_stable_kernel(d,group=g,year=year)
  other <- fit_stable_kernel(1000*d[i],group=g[i],year=year[i])
  expect_equal(f$parameters$weights,other$parameters$weights,tolerance=1e-6)
  expect_equal(f$annual_mean*1000,other$annual_mean)
  expect_gt(f$fit$fitted_gain,0)
  expect_gt(f$fit$variation,0)
  expect_equal(f$fit$trust,f$fit$cap*14/54)
  expect_equal(fit_stable_kernel(c(0,1,2))$fit$trust,0)
  expect_error(fit_stable_kernel(c(0,0)),"distance")
  expect_error(fit_stable_kernel(1:4,year=1:4,group=rep(1,4)),"earlier")
  expect_error(fit_stable_kernel(1:4,elapsed_years=0),"elapsed")
})
