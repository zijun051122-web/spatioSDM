test_that("thinning and Poisson additions match their probability generating function", {
  y <- matrix(c(4,0),2)
  net <- patch_network(links=matrix(c(0,1,1,0),2))
  f <- forecast_patch_counts(y,net,3,coefficients=c(.6,.4))
  r <- .4*2*f$reference[1]*4/(f$reference[1]+4)
  expect_equal(f$recruitment[,1],c(0,r))
  expect_equal(f$expected_count[,1],c(2.4,r))
  expect_equal(f$variance[,1],c(.96,r))
  expect_equal(f$occupancy[,1],c(1-.4^4,1-exp(-r)))
  expect_equal(f$new_since_start[,1],c(0,1-exp(-r)))
  expect_equal(f$persistence[,1],c(1-.4^4,NA_real_))
  old <- f$occupancy[,1:2]
  expect_equal(unname(f$occupancy[,2:3]),
    unname(old*f$persistence[,2:3]+(1-old)*f$colonisation[,2:3]))
  g <- forecast_patch_counts(y,net,3,coefficients=c(.6,.4),establishment=0)
  expect_equal(g$expected_count[,3],c(4*.6^3,0))
  expect_equal(g$occupancy[,3],c(1-(1-.6^3)^4,0))
  expect_true(all(g$recruitment==0))
})

test_that("gaps propagate the count distribution, never a fabricated zero", {
  net <- patch_network(links=matrix(0,1,1))
  y <- matrix(c(10,NA,NA),1)
  v <- forecast_patch_counts(y,net,2,coefficients=c(.5,.5))
  expect_equal(unname(v$expected_count[1,1]),1.25)
  expect_equal(unname(v$occupancy[1,2]),1-(1-.5^4)^10)
  v <- forecast_patch_counts(matrix(2.5,1),net,effort=matrix(2,1),
                             coefficients=c(1,0))
  expect_equal(as.numeric(v$variance),2.5)
  expect_equal(as.numeric(v$occupancy),1-exp(-2.5))
  expect_error(forecast_patch_counts(matrix(.7,1),net),"integer")
  expect_error(forecast_patch_counts(y,net,effort=matrix(1,1,3)),"effort")
  expect_error(forecast_patch_counts(y,net,coefficients=c(.7,.6)),"summing")
})

test_that("bounded recruitment fit is globally optimal on the triangle", {
  set.seed(805)
  grid <- as.matrix(expand.grid(seq(0,1,.02),seq(0,1,.02)))
  grid <- grid[rowSums(grid)<=1,,drop=FALSE]
  for (i in 1:8) {
    A <- crossprod(matrix(rnorm(10),5))+diag(.05,2)
    b <- rnorm(2)*5
    u <- .patch_triangle(A,b)
    expect_true(all(u>=0) && sum(u)<=1+1e-14)
    value <- function(x) rowSums((x %*% A)*x)-2*drop(x %*% b)
    expect_lte(value(matrix(u,1)),min(value(grid))+1e-10)
  }
  net <- patch_network(cbind(1:3,0),1)
  y <- rbind(c(2,0,1,3),c(1,NA,1,2),c(NA,NA,NA,NA))
  v <- forecast_patch_counts(y,net,2)
  expect_equal(sum(v$coefficients),1)
  expect_equal(v$training_pairs,4)
  expect_true(all(v$expected_count>=0 & is.finite(v$variance)))
  expect_true(all(v$occupancy >= v$new_since_start))
})

test_that("an unseen baseline calls for joint detection turnover", {
  net <- patch_network(links=matrix(0,2,2))
  f <- fit_patch_dynamics(matrix(c(1,NA_real_),2),net,survival=.4,
                          detection=.25,habitat=.3,dispersal=0)
  r <- predict(f,2,visits=3,reference_visits=2)
  missed <- .3*(1-.25)^2
  start_neg <- .7+missed
  c <- unname(r$colonisation[2,1])
  first <- start_neg*c+missed*.4*(1-c)
  expect_equal(unname(r$new_detection[2,1]),first*(1-.75^3))
  expect_true(all(r$new_detection<=r$detection+1e-12))
  expect_true(all(predict(f,2,reference_visits=4)$new_detection<=predict(f,2)$new_detection))
  exact <- fit_patch_dynamics(matrix(c(0,1),2),net)
  y <- predict(exact,3)
  expect_equal(y$new_detection,y$new_since_start)
})

test_that("habitat calibration only uses observed reference sites", {
  hits <- rbind(c(0,1),c(2,2),c(NA,NA))
  visits <- rbind(c(2,2),c(2,2),c(0,0))
  net <- patch_network(cbind(1:3,0),1,donors=c(TRUE,TRUE,FALSE))
  cov <- cbind(c(1,2,3),1)
  h <- patch_habitat(hits,visits,net,cov)
  expect_equal(h$detection,6/9)
  expect_gt(h$baseline[2],h$baseline[1])
  expect_equal(h$surveys,c(4,4,0))
  expect_true(all(h$habitat>0 & h$habitat<1))
  expect_error(patch_habitat(hits,visits,net,1:4),"covariate")
  g <- patch_network(cbind(1:513,0),1,max_distance=1.2)
  base <- g
  base$sparse <- NULL
  expect_equal(patch_pressure(g,cbind(1:513,0)),patch_pressure(base,cbind(1:513,0)),
               ignore_attr=TRUE)
})
test_that("survey calibration keeps outcomes separate and histories masked", {
  x <- rbind(c(1,0,1,1),c(0,1,1,0),c(1,1,0,1),c(0,0,1,1),
             c(1,0,0,0),c(0,0,1,1),rep(NA_real_,4))
  count <- ifelse(x==1,3,NA_real_)
  xy <- cbind(1:7,0)
  fit <- forecast_patch_panel(x,xy,2,count=count)
  w <- fit$weights
  totals <- tapply(w$weight,list(w$outcome,w$zone),sum)
  expect_equal(as.numeric(totals),rep(1,6))
  expect_true(all(w$weight>=0 & w$weight<=1))
  expect_true(all(fit$forecast$new_detection<=fit$forecast$detection))
  expect_true(all(fit$forecast$new_detection[which(x[,4]==1),]==0))
  expect_true(all(is.finite(fit$forecast$expected_count)))
  only <- forecast_patch_panel(x[,4,drop=FALSE],xy,1)
  expect_true(all(only$weights$pairs==0))
  expect_true(all(only$weights$weight==.5))
  expect_null(only$forecast$expected_count)
  expect_error(forecast_patch_panel(x,xy,count=matrix(NA_real_,7,4)),"every positive")
  expect_error(forecast_patch_panel(x,xy,region=c(TRUE,FALSE)),"region")
})
