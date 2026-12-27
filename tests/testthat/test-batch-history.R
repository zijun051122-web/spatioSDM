test_that("history jobs run the same model as standalone dynamic forecasts", {
  set.seed(758)
  e <- terra::rast(nrows=6,ncols=7,nlyrs=2,xmin=0,xmax=7000,ymin=0,ymax=6000,crs="EPSG:32612")
  terra::values(e) <- cbind(stats::rnorm(42),stats::rnorm(42))
  names(e) <- c("a","b")
  h <- expand.grid(cell=1:36,year=2010:2015)
  h$site <- as.character(h$cell)
  h$detected <- stats::rbinom(nrow(h),1,.5)
  b <- subset(h,year==2015)
  job <- list(occ=terra::xyFromCell(e,b$cell[b$detected==1]),
              bg=terra::xyFromCell(e,b$cell[b$detected==0]),history=h)
  run <- function(j)run_sdm_batch(list(bird=j),list(base=e,updated=e+.1),
    list(stable=c("2016"="base","2017"="base"),
         shift=c("2016"="updated","2017"="updated")),2015,method="glm")
  batch <- run(job)
  obj <- batch$species$bird
  expect_s3_class(obj$selection,"range_dynamics")
  expect_equal(batch$manifest$spatial_weight,rep(obj$selection$weight,6))
  expect_equal(obj$threshold,.5)
  expect_equal(obj$projections,2L)
  r <- obj$runs$shift
  y <- range_dynamics_series(r$suitability,2015:2017,obj$selection)
  expect_equal(terra::values(y$invadable),terra::values(r$invadable))
  expect_equal(terra::values(y$binary),terra::values(r$binary))
  auto <- run(c(job,list(retention="auto")))
  expect_equal(auto$manifest$persistence,rep(auto$species$bird$selection$persistence,6))
  expect_equal(nrow(auto$species$bird$selection$scores),8L)
  bad <- job
  bad$bg <- NULL
  expect_error(run(bad),"surveyed contrast")
  bad <- job
  bad$bg <- bad$bg[-1,,drop=FALSE]
  expect_error(run(bad),"agree")
  job$history$year[1] <- 2017
  expect_error(run(job),"future")
})
