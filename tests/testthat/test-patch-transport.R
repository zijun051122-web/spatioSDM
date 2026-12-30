test_that("conservative dispersal applies barriers after source normalization", {
  routes <- matrix(0,4,4)
  routes[2:4,1] <- c(1,2,1)
  routes[1,2] <- .2
  gate <- matrix(1,4,4)
  gate[3,1] <- .25
  net <- patch_network(links=routes,permeability=gate,block_size=1)
  source <- c(8,5,1,4)
  flow <- patch_pressure(net,source,"transport")
  expect_equal(drop(flow), c(1,2,1,2))
  expect_equal(net$diagnostics$transferred_fraction,c(.625,.2,0,0))
  expect_equal(sum(flow),sum(source*net$diagnostics$transferred_fraction))
  expect_gt(sum(patch_pressure(net,source)),sum(flow))
  a <- cbind(source,rev(source))
  m <- project_patch_community(net,a,steps=2,dispersal=1,
                               fecundity=1,germination=0,dormancy=1)
  expect_equal(unname(m$arrival[,,1]),patch_pressure(net,a,"transport"),
               ignore_attr=TRUE)
  expect_lte(sum(m$bank),2*sum(m$emigrants))
  expect_equal(sum(m$bank[,,2]),sum(m$arrival))
  expect_error(patch_pressure(net,source,"unused"))
  expect_equal(project_patch_community(net,a,1,dispersal=1,mode="pressure")$arrival[,,1],
               patch_pressure(net,a),ignore_attr=TRUE)
  s <- patch_network(cbind(1:520,0),scale=1.8,max_distance=4)
  u <- cbind(1:520,520:1)
  g <- patch_pressure(s,u,"transport")
  expect_equal(colSums(g),colSums(u*s$diagnostics$transferred_fraction))
  s$sparse <- NULL
  expect_equal(g,patch_pressure(s,u,"transport"),ignore_attr=TRUE)
})

test_that("a survival intervention cannot boost same-step colonisation", {
  net <- patch_network(links=matrix(0,2,2))
  a <- fit_patch_dynamics(matrix(c(1,0),2),net,survival=.7,dispersal=0)
  f <- predict(a)
  shock <- predict(a,survival_factor=.1)
  expect_equal(f$colonisation,shock$colonisation)
  expect_lt(shock$persistence[1,1],f$persistence[1,1])
  expect_equal(f$occupancy[2,1],shock$occupancy[2,1])
})

test_that("linked individuals constrain retention and require valid censuses", {
  y <- rbind(c(10,8,7),c(1,0,1),c(NA,2,3))
  net <- patch_network(cbind(1:3,0),1)
  matches <- rbind(c(6,5),c(0,0),c(NA,1))
  z <- forecast_patch_counts(y,net,survivors=matches)
  expect_equal(z$matched_at_risk,21)
  expect_equal(unname(z$coefficients[1]),12.5/22)
  expect_equal(sum(z$coefficients),1)
  expect_error(forecast_patch_counts(y,net,survivors=matches,coefficients=c(1,0)),"either")
  expect_error(forecast_patch_counts(y,net,survivors=y),"column")
  for (value in c(9,1.7,-1,Inf)) {
    matches[1,1] <- value
    expect_error(forecast_patch_counts(y,net,survivors=matches),"matches")
  }
  matches[1,1] <- 6
  matches[3,1] <- 0
  expect_error(forecast_patch_counts(y,net,survivors=matches),"matches")
  expect_error(forecast_patch_counts(y[,1,drop=FALSE],net,
                                     survivors=matrix(numeric(0),3,0)),"at risk")
  expect_error(forecast_patch_counts(y,net,effort=2*(!is.na(y)),
                                     survivors=matches),"matches")
})
