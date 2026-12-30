test_that("grouped arrivals agree with an integrated marked Poisson law", {
  y <- rbind(c(10,7),c(0,2),c(1,0),c(NA,NA))
  s <- matrix(c(6,0,0,NA_real_),4)
  net <- patch_network(links=matrix(0,4,4))
  fit <- function(m,dt=c(3,4,2),...) forecast_linked_census(
    y,s,net,elapsed=4,intervals=dt,group_size=m,weights=c(1,0,0),...)
  f <- fit(4)
  singleton <- fit(1)
  expect_equal(f$group_size,4)
  expect_equal(f$expected_count,singleton$expected_count)
  expect_equal(f$recruitment,singleton$recruitment)
  expect_true(all(f$occupancy<singleton$occupancy))
  expect_true(all(f$variance>singleton$variance))
  # Numerical integration uses the age distribution of the entering groups.
  u <- function(t) exp(-f$hazard*t)
  z <- function(t) f$baseline_rate*u(t)/(1+3*u(t))
  b <- function(t) f$baseline_rate*u(t)
  v <- function(t) f$baseline_rate*(u(t)+6*u(t)^2)
  area <- function(fun,t) integrate(fun,0,t,rel.tol=1e-11)$value
  for (i in 1:2) {
    k <- c(3,4)[i]
    past <- c(0,3)[i]
    alpha <- f$effect$shape[3]
    beta <- f$effect$rate[3]
    expect_equal(unname(f$occupancy[3,i]),1-(1+area(z,k+past)/beta)^(-alpha))
    expect_equal(unname(f$colonisation[3,i]),
      1-(1+area(z,k)/(beta+area(z,past)))^(-alpha))
    expect_equal(unname(f$variance[3,i]),
      alpha/beta*(area(v,k+past)+area(b,k+past)^2/beta))
  }
  joined <- fit(4,9)
  for (name in c("expected_count","variance","occupancy","new_since_start"))
    expect_equal(f[[name]][,3],joined[[name]][,1])
  expect_equal(unname(f$occupancy[4,]),rep(1-(1+area(z,Inf)/3)^(-3),3))
  last <- f$occupancy[,1:2]
  now <- last*f$persistence[,2:3]+(1-last)*f$colonisation[,2:3]
  expect_equal(unname(now),unname(f$occupancy[,2:3]))
  frozen <- fit(4,mortality=0,establishment=0)
  expect_true(all(frozen$new_since_start==0))
  expect_equal(frozen$expected_count[,3],frozen$expected_count[,1])
  zero_hazard <- fit(4,mortality=0)
  expect_equal(unname(zero_hazard$occupancy[3,1]),
    1-(1+f$baseline_rate*3/(4*f$effect$rate[3]))^(-f$effect$shape[3]))
  for (bad in list(0,.1,"bad",NA_real_,c(2,4),Inf))
    expect_error(fit(bad),"group_size")
})

test_that("group calibration, empirical mixtures and time units are coherent", {
  y <- cbind(1:8,c(1:5,0,0,24))
  s <- matrix(c(1:5,0,0,4))
  y <- rbind(y,c(NA,NA))
  s <- rbind(s,NA_real_)
  net <- patch_network(links=matrix(0,9,9))
  fit <- function(mult=1,m="estimate") forecast_linked_census(y,s,net,elapsed=5*mult,
    intervals=c(3,10,5)*mult,group_size=m,weights=c(1,0,0),initial="empirical")
  f <- fit()
  expect_gt(f$group_size,1)
  a <- f$baseline_rate/f$hazard
  k <- exp(-5*f$hazard)
  z <- a*log(f$group_size/(1+(f$group_size-1)*k))/(f$group_size-1)
  expect_equal(8*(1-(1+z/3)^(-3)),1)
  expect_equal(fit(12)$group_size,f$group_size)
  expect_equal(fit(12)$occupancy,f$occupancy)
  expect_equal(f$expected_count,fit(m=1)$expected_count)
  for (nm in c("occupancy","expected_count","retained","recruitment","new_since_start"))
    expect_equal(f[[nm]][9,],colMeans(f[[nm]][1:8,]))
  for (i in 1:3) {
    stock <- f$expected_count[1:8,i]
    expect_equal(unname(f$variance[9,i]),mean(f$variance[1:8,i]+(stock-mean(stock))^2))
  }
  prev <- c(6/8,f$occupancy[9,1:2])
  expect_equal(unname(f$occupancy[9,]),unname(prev*f$persistence[9,]+
                                                    (1-prev)*f$colonisation[9,]))
  expect_equal(.census_group_size(1,.8,0,3),1)
  expect_equal(.census_group_size(1,.8,1,3),1)
})
