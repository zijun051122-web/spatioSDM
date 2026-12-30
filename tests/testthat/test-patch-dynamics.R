test_that("directed pressure accounts for barriers, long jumps and isolated sites", {
  links <- matrix(c(0, 2, 2, 0, 0, 0, .4, 0, 0), 3, byrow=TRUE)
  open <- patch_network(links=links)
  gate <- matrix(1, 3, 3)
  gate[1,2] <- 0
  net <- patch_network(links=links, permeability=gate)
  expect_equal(drop(patch_pressure(open, 1:3)), c(2.5, 0, .4))
  expect_equal(drop(patch_pressure(net, 1:3)), c(1.5, 0, .4))
  expect_equal(net$diagnostics$effective_donors, c(1, 0, 1))
  expect_equal(net$diagnostics$incoming, c(.5, 0, .4))
  expect_identical(which(net$diagnostics$isolated), 2L)
  xy <- cbind(1:4, 0)
  a <- patch_network(xy, 2, "exponential", block_size=1)
  b <- patch_network(xy, kernel=dispersal_kernel_spec("exponential", 2))
  expect_equal(patch_pressure(a, 1:4), patch_pressure(b, 1:4))
  expect_equal(diag(a$dense), rep(0,4))
  no <- patch_network(xy, 1, donors=rep(FALSE,4))
  expect_equal(patch_pressure(no, 1:4), matrix(0,4,1))
  expect_error(patch_network(links=diag(3)), "zero diagonal")
  expect_error(patch_network(xy, 1, permeability=matrix(2,4,4)), "permeability")
  expect_error(patch_pressure(a, 1:3), "one node")
})

test_that("large sparse and dense calculations give the same edge sums", {
  xy <- cbind(1:520, 0)
  net <- patch_network(xy, 1, "exponential", max_distance=1.1, block_size=16L)
  expect_null(net$dense)
  p <- patch_pressure(net, cbind(1:520, 520:1))
  expect_equal(p[c(1,2,520),1], c(2,4,519)*exp(-1))
  expect_equal(p[,1], rev(p[,2]))
})

test_that("repeated zeros update a hidden state, missing surveys do not", {
  net <- patch_network(links=matrix(0, 3, 3))
  fit <- fit_patch_dynamics(matrix(c(0,1,NA_real_),3), net, matrix(c(2,2,0),3),
                            habitat=.6, detection=.5, survival=.8, dispersal=0)
  expect_equal(fit$occupancy, c(.6*.25/(.4+.6*.25),1,.6))
  x <- predict(fit, steps=3, visits=2, establishment=0)
  expect_equal(x$occupancy[,1], fit$occupancy*.8)
  expect_equal(x$occupancy[,3], fit$occupancy*.8^3)
  expect_equal(x$detection, x$occupancy*.75)
  expect_true(all(x$gain==0 & x$new_since_start==0))
  expect_equal(x$persistence[,1], rep(.8,3))
  expect_equal(x$occupancy_sd[,1], rep(0,3))
  expect_equal(predict(fit, visits=1)$occupancy, predict(fit, visits=3)$occupancy)
  expect_equal(predict(fit, steps=2)$occupancy[,1], predict(fit)$occupancy[,1])
  expect_equal(predict(fit, external=0)$occupancy[,1], fit$occupancy*.8)
  expect_null(x$expected_count)
})

test_that("the component filter equals a two-state enumeration", {
  net <- patch_network(links=matrix(0,1,1))
  v <- matrix(c(2,1),1)
  hits <- matrix(c(0,1),1)
  f <- fit_patch_dynamics(hits, net, v, detection=c(.3,.8),
                          habitat=.4, strength=2, survival=.6, dispersal=0)
  likelihood <- function(p) {
    u <- .4 * (1-p)^2
    pi <- (.8 + u/(.6+u))/3
    c <- (1-.6) * pi/(1-.6*pi)
    p*(.6*c + u*(.6+.4*c))
  }
  a <- likelihood(c(.3,.8))
  expect_equal(f$grid$weight, a/sum(a))
  expect_equal(exp(f$state$log_score), a)
  expect_equal(f$occupancy, 1)
  expect_equal(f$observation, "repeat visits")
  expect_error(fit_patch_dynamics(hits, net, v, detection=1,
                                  survival=0, dispersal=1), "incompatible")
})

test_that("projected probabilities and transitions obey the same mass balance", {
  x <- rbind(c(0,1,1),c(1,NA,0),c(NA,NA,NA))
  net <- patch_network(cbind(1:3,0),1,donors=c(TRUE,TRUE,FALSE))
  f <- fit_patch_dynamics(x,net,detection=c(.2,.6,.95))
  y <- predict(f, 5, habitat=matrix(seq(.1,.9,length.out=15),3))
  prev <- cbind(f$occupancy,y$occupancy[,1:4])
  expect_equal(unname(y$occupancy), unname(prev+y$gain-y$loss), tolerance=1e-12)
  expect_equal(unname(y$occupancy),
               unname(prev*y$persistence+(1-prev)*y$colonisation),tolerance=1e-12)
  expect_equal(y$new_since_start[,1], y$gain[,1])
  expect_true(all(y$new_since_start <= 1-f$occupancy+1e-12))
  expect_true(all(y$detection<=y$occupancy+1e-12))
  expect_identical(f$observation, "assumed detection")
  expect_equal(sum(f$grid$weight),1)
  expect_true(all(is.finite(unlist(y))))
  expect_true(all(y$colonisation>=0 & y$colonisation<=1+1e-12))
  no_residents <- predict(f, survival_factor=0, establishment=0)
  expect_equal(no_residents$occupancy[,1], rep(0,3))
})

test_that("population index distinguishes founder cohorts and resident carryover", {
  net <- patch_network(links=matrix(c(0,1,1,0),2))
  f <- fit_patch_dynamics(matrix(c(1,0),2), net, count=matrix(c(5,NA),2),
                          founder=0, survival=.8, dispersal=1)
  y <- predict(f)
  expect_equal(unname(y$occupancy[1,1]),.8)
  expect_gt(y$occupancy[2,1],0)
  expect_equal(y$expected_count[2,1],y$occupancy[2,1])
  expect_equal(unname(y$abundance_index[1,1]),4)
  expect_equal(y$expected_count,y$abundance_index)
  expect_equal(predict(f, capacity=0)$expected_count, y$occupancy)
})

test_that("stage timing, dormancy and competition have explicit effects", {
  g <- patch_network(links=matrix(c(0,1,1,0),2))
  a <- matrix(c(2,0),2)
  proj <- project_patch_community(g,a,3,fecundity=1,dispersal=1,
    germination=.5,dormancy=1,establishment=1,maturation=1,juvenile_survival=1,
    adult_survival=0,competition=matrix(0,1))
  expect_equal(proj$arrival[,1,1],c(0,2))
  expect_equal(proj$bank[,1,1],c(0,1))
  expect_equal(proj$recruits[,1,2],c(0,.5))
  expect_equal(proj$adults[,1,1],c(0,0))
  expect_equal(proj$adults[,1,2],c(0,1))
  expect_equal(proj$establishment[,1,1],1-exp(-c(0,1)))
  with_comp <- project_patch_community(g,cbind(a,a),1,
    competition=matrix(c(1,0,2,1),2),dispersal=0)
  expect_lt(with_comp$recruits[1,1,1],with_comp$recruits[1,2,1])
  expect_equal(unname(project_patch_community(g,a,1,capacity=0)$recruits[1,1,1]),0)
})

test_that("survey generation preserves missed and unsurveyed intervals", {
  set.seed(724)
  obs <- sample_patch_surveys(matrix(c(0,100,100,100),2), matrix(c(1,3,0,2),2),
                              detection=matrix(c(1,1,1,0),2))
  expect_equal(as.vector(obs$hits), c(0,3,NA,0))
  expect_equal(as.vector(is.na(obs$count)),c(TRUE,FALSE,TRUE,TRUE))
  net <- patch_network(links=matrix(0,2,2))
  f <- fit_patch_dynamics(obs$hits, net, obs$visits, obs$count)
  expect_true(f$counts)
  expect_error(fit_patch_dynamics(obs$hits,net), "integer")
  expect_error(fit_patch_dynamics(obs$hits,net,matrix(1,2,2)), "Unsurveyed")
  expect_error(fit_patch_dynamics(matrix(c(0,0),2),net,count=matrix(c(1,NA),2)), "count")
  expect_error(predict(f,2,visits=.1), "visits")
  expect_error(predict(f,2,habitat=matrix(0,2,1)), "site-by-step")
  expect_error(predict(f,2,habitt=.8), "Unused")
})
