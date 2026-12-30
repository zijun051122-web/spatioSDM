test_that("sparse survey edges and physical barriers have different effects", {
  w <- matrix(0,5,5)
  w[3,1:2] <- c(.15,.45)
  w[4,1:2] <- 1
  w[5,1:2] <- .5
  pass <- matrix(1,5,5)
  pass[4,] <- 0
  pass[5,1] <- 0
  g <- patch_network(links=w,permeability=pass)
  expect_equal(g$diagnostics$coverage,c(0,0,.6,1,1))
  expect_equal(g$diagnostics$incoming,c(0,0,.6,0,.5))
  expect_equal(g$diagnostics$potential_donors,c(0,0,1.6,2,2))
  obs <- matrix(c(1,0,NA,NA,NA),5)
  fit <- function(k,graph=g) fit_patch_dynamics(obs,graph,habitat=.5,dispersal=1,
                                                survival=.5,source_prior=k)
  base <- predict(fit(NULL))
  expect_equal(base$pressure[,1],c(0,0,.3,0,0))
  fill <- predict(fit(0))
  expect_equal(fill$pressure[,1],c(1,1,.7,0,0))
  shrunk <- predict(fit(1))
  expect_equal(shrunk$pressure[,1],c(1,1,.4+(.3*1.6+.6)/2.6,0,.5/3))
  expect_equal(shrunk$colonisation[4,1],unname(0),ignore_attr=TRUE)
  expect_equal(predict(fit(1),external=0)$pressure[,1],c(0,0,.3*1.6/2.6,0,0))
  # Diminishing permeability must never replace the removed input.
  g2 <- patch_network(links=w,permeability=pass*.5)
  q <- predict(fit(1,g2))
  expect_true(all(q$pressure<=shrunk$pressure))
  expect_equal(q$pressure[3,1]-.4,(shrunk$pressure[3,1]-.4)/2)
  expect_error(fit(-1),"source_prior")
  expect_error(fit(c(1,2)),"source_prior")
  expect_error(fit(NA_real_),"source_prior")
  old <- g
  old$diagnostics$coverage <- NULL
  expect_error(fit(0,old),"Rebuild")
  expect_equal(predict(fit(NULL,old))$pressure,base$pressure)
})

test_that("a common source field stays at its reference on an open graph", {
  set.seed(812)
  for (i in 1:4) {
    A <- matrix(runif(64,max=.2*i),8,8)
    diag(A) <- 0
    A[1,] <- 0
    A[2,] <- A[2,]*.02
    g <- patch_network(links=A)
    for (k in c(0,1,20)) {
      policy <- .patch_open(g,k)
      constant <- rep(1.75,8)
      x <- policy$reference*constant+policy$trust*drop(patch_pressure(g,constant))
      expect_equal(x,constant)
      expect_true(all(policy$reference>=0))
    }
  }
  obs <- rbind(c(0,1,1),c(1,0,1),c(1,1,0),rep(NA_real_,3))
  net <- patch_network(cbind(1:4,0),.2,donors=c(TRUE,TRUE,TRUE,FALSE))
  a <- fit_patch_dynamics(obs,net,source_prior=1)
  q <- predict(a,steps=3)
  prev <- cbind(a$occupancy,q$occupancy[,1:2])
  expect_lt(max(abs(q$occupancy-prev-q$gain+q$loss)),1e-12)
  expect_true(all(q$occupancy>=0 & q$occupancy<=1))
  expect_equal(predict(fit_patch_dynamics(obs,net,dispersal=0,source_prior=1))$pressure,
               predict(fit_patch_dynamics(obs,net,dispersal=0))$pressure)
})
