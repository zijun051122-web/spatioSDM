test_that("linked hazards, gamma mixing and thinning agree with closed forms", {
  net <- patch_network(links=matrix(0,4,4))
  y <- rbind(c(10,7),c(0,2),c(1,0),c(NA,NA))
  links <- matrix(c(6,0,0,NA_real_),4)
  f <- forecast_linked_census(y,links,net,elapsed=5,intervals=c(5,6),
                              weights=c(1,0,0),precision=3)
  s <- 6.5/12
  expect_equal(exp(-5*f$hazard),s)
  a <- (1-s)/f$hazard
  expect_equal(f$baseline_rate,3.5/(4*a))
  shape <- c(4,5,3,3)
  rate <- c(rep(3+a*f$baseline_rate,3),3)
  expect_equal(f$effect$shape,shape)
  expect_equal(f$effect$rate,rate)
  initial <- c(7,2,0,0)
  b <- c(0,0,0,f$baseline_rate/f$hazard)
  b1 <- b*s+a*f$baseline_rate
  expect_equal(f$expected_count[,1],initial*s+shape*b1/rate)
  expect_equal(f$variance[,1],initial*s*(1-s)+shape*b1/rate*(1+b1/rate))
  expect_equal(f$occupancy[,1],1-(1-s)^initial*(1+b1/rate)^(-shape))
  expect_equal(f$colonisation[,1],1-(1+a*f$baseline_rate/(rate+b))^(-shape))
  expect_equal(f$new_since_start[,1],f$colonisation[,1]*
                 c(0,0,1,(1+b[4]/rate[4])^(-shape[4])))
  expect_equal(f$retained+f$recruitment,f$expected_count)
  expect_true(is.na(f$persistence[3,1]))
  expect_equal(f$occupancy[,2],f$occupancy[,1]*f$persistence[,2]+
                 (1-f$occupancy[,1])*f$colonisation[,2])
  joined <- forecast_linked_census(y,links,net,elapsed=5,intervals=11,
                                   weights=c(1,0,0),precision=3)
  for (item in c("expected_count","occupancy","variance","new_since_start"))
    expect_equal(joined[[item]][,1],f[[item]][,2])
})

test_that("duration-aware linked inputs preserve time units and intervention limits", {
  net <- patch_network(cbind(1:3,0),1)
  y <- rbind(c(6,4,3),c(2,2,2),c(0,1,0))
  s <- rbind(c(4,3),c(1,1),c(0,0))
  years <- matrix(2:7,3,2)
  fit <- forecast_linked_census(y,s,net,years,years)
  months <- forecast_linked_census(y,s,net,12*years,12*years)
  expect_equal(fit$hazard,12*months$hazard)
  expect_equal(fit$occupancy,months$occupancy)
  expect_equal(fit$expected_count,months$expected_count)
  expect_equal(sum(fit$weights),1)
  expect_true(all(fit$weights>=0))
  freeze <- forecast_linked_census(y,s,net,years,years,establishment=0,mortality=0)
  expect_equal(freeze$expected_count[,2],y[,3])
  expect_true(all(freeze$recruitment==0))
  live <- forecast_linked_census(y,s,net,years,years,mortality=0)
  expect_equal(live$retained[,1],y[,3])
  expect_gt(live$recruitment[1,1],0)
  expect_true(all(live$new_since_start<=live$occupancy+1e-12))
  for (v in list(matrix(c(0,1),1),matrix(c(1,0),1),matrix(c(1,1),1))) {
    z <- rbind(v,c(1,1))
    a <- forecast_linked_census(z,matrix(c(min(v),1),2),patch_network(links=matrix(0,2,2)))
    expect_true(is.finite(a$hazard)&&a$hazard>0)
  }
  expect_error(forecast_linked_census(y,s+1,net),"survivors")
  expect_error(forecast_linked_census(y,s,net,elapsed=0),"positive")
  expect_error(forecast_linked_census(y,s,net,elapsed=1:3),"duration")
  expect_error(forecast_linked_census(y,s,net,weights=c(1,.1,0)),"weights")
  expect_error(forecast_linked_census(y*0,s*0,net),"risk")
  expect_error(forecast_linked_census(y,s,net,mortality=-1),"mortality")
  y[1,2] <- NA_real_
  expect_error(forecast_linked_census(y,s,net),"complete")
})

test_that("unknown stock mixtures retain empty mass and covariance over time", {
  y <- rbind(c(2,1),c(0,0),c(5,4),c(NA,NA))
  s <- matrix(c(1,0,3,NA_real_),4)
  net <- patch_network(links=matrix(0,4,4))
  f <- forecast_linked_census(y,s,net,elapsed=4,intervals=c(3,7),
                              initial="empirical",weights=c(1,0,0))
  for (item in c("occupancy","expected_count","retained","recruitment","new_since_start"))
    expect_equal(f[[item]][4,],colMeans(f[[item]][1:3,]))
  for (t in 1:2) {
    q <- f$expected_count[1:3,t]
    expect_equal(unname(f$variance[4,t]),mean(f$variance[1:3,t]+(q-mean(q))^2))
  }
  prob <- c(2/3,unname(f$occupancy[4,1]))
  expect_equal(unname(f$occupancy[4,]),
    unname(prob*f$persistence[4,]+(1-prob)*f$colonisation[4,]))
  expect_true(is.na(f$effect$shape[4]))
  gate <- matrix(0,4,4)
  gate[4,2] <- 1
  near <- forecast_linked_census(y,s,patch_network(links=gate),initial="empirical",
                                 proximity=1,establishment=0)
  expect_equal(unname(near$expected_count[4,1]),0)
  freeze <- forecast_linked_census(y,s,net,initial="empirical",mortality=0,
                                   establishment=0)
  expect_equal(unname(freeze$occupancy[4,1]),2/3)
  expect_error(forecast_linked_census(y,s,patch_network(cbind(1:4,0),1),
               initial="empirical"),"mask")
  expect_error(forecast_linked_census(y,s,net,proximity=1.5),"proximity")
})
