test_that("validation losses are the normalized integrals of the deployed laws", {
  d <- c(0,0,.32,.4,.6,.93,1,1.1,1.5,1.66,1.8,2,2.4,2.5,5)
  fits <- .select_candidates(d, rep(1,length(d)), seq_along(d), NULL, FALSE, .5)
  y <- c(0,1.7)
  loss <- .select_loss(fits,y,c(1,4))
  expect_named(fits, c("exponential","gamma","lognormal","pivot","local"))
  for (model in names(fits)) {
    fit <- fits[[model]]
    expect_s3_class(fit,"dispersal_kernel_spec")
    expect_equal(fit$annual_mean, mean(d))
    expect_equal(.spec_cdf(fit)(0), mean(d==0))
    win <- multi_year_kernel(fit,4)
    expect_equal(win$survival_fn(c(0,1,2)), .spec_cdf(fit)(c(0,.5,1), FALSE))
    expect_equal(win$quantile(.3),2*.spec_q(fit)(.3,FALSE),tolerance=1e-8)
    # Integrate in units of each forecast mean, splitting at the event
    # and any knots of the local or transport components.
    p <- mean(d>0)
    cuts <- c(fit$parameters$local$knots,fit$parameters$basis$q)/p
    for (j in 1:2) {
      f <- multi_year_kernel(fit,j^2)$survival_fn
      r <- j*mean(d)
      t <- y[j]/r
      u <- sort(unique(c(0,t,cuts,Inf)))
      ref <- sum(vapply(seq_len(length(u)-1L),function(i)
        integrate(function(v) (f(r*v)-(v<t))^2,u[i],u[i+1L],
                  abs.tol=1e-10,rel.tol=1e-9)$value,numeric(1)))
      expect_equal(unname(loss[j,model]),ref,tolerance=1e-7)
    }
  }
})

test_that("forward validation purges linked histories and refits each time scale", {
  year <- rep(2010:2014, each=10)
  group <- c(1:10,9:18,17:26,25:34,33:42)
  t <- rep(1:2,25)
  d <- (seq_along(t) %% 11)*sqrt(t)
  a <- select_dispersal_kernel(d,t,group,year,power="estimate",folds=3)
  expect_identical(a$strategy,"forward_group")
  expect_equal(a$folds$test_year,2012:2014)
  expect_true(all(a$folds$train_last<a$folds$test_year))
  expect_true(all(a$folds$shared_groups==0))
  expect_true(all(a$folds$excluded_n==2))
  for (i in 1:3) {
    tr <- a$splits[[i]]$train
    te <- a$splits[[i]]$test
    expect_true(max(year[tr]) < min(year[te]))
    expect_false(any(group[tr] %in% group[te]))
    ref <- fit_pivot_kernel(d[tr],t[tr],group[tr],year[tr],power="estimate")
    expect_equal(a$folds$power[i],ref$parameters$power)
    expect_equal(a$folds$positive[i],ref$parameters$positive)
    expect_equal(a$folds$annual_mean[i],ref$annual_mean)
  }
  d[year==2014] <- d[year==2014]*50
  b <- select_dispersal_kernel(d,t,group,year,power="estimate",folds=3)
  expect_equal(a$folds[1:2,],b$folds[1:2,])
  expect_equal(a$folds$annual_mean,b$folds$annual_mean)
  expect_equal(a$folds$power,b$folds$power)
})

test_that("group splits, selection rules and distance units are reproducible", {
  d <- rep(c(0,.3,1,4,.6,6,1.2),4)
  g <- rep(letters[1:14],each=2)
  a <- select_dispersal_kernel(d,group=g,folds=4,rule="minimum")
  expect_false(a$fallback)
  expect_equal(sort(unlist(lapply(a$splits,`[[`,"test"))),seq_along(d))
  expect_true(all(a$folds$shared_groups==0))
  tab <- a$scores
  expect_equal(tab$crps,unname(colMeans(a$folds[tab$model])))
  expect_identical(a$selected,tab$model[which.min(tab$crps)])
  b <- select_dispersal_kernel(d*100,group=g,folds=4)
  expect_equal(a$scores$crps,b$scores$crps,tolerance=1e-6)
  expect_identical(b$selected,with(b$scores,model[which(excess<=paired_se)[1]]))
  expect_equal(b$kernel$annual_mean,100*mean(d))
  expect_equal(kernel_survival(0,b$kernel,elapsed_years=3),1)
})

test_that("sparse or linked archives fall back explicitly", {
  a <- select_dispersal_kernel(c(0,1,2),power=.5)
  expect_true(a$fallback)
  expect_identical(a$selected,"exponential")
  expect_true(all(is.na(a$scores$crps)))
  expect_equal(multi_year_kernel(a$kernel,4)$survival_fn(3),2/3*exp(-1))
  expect_true(select_dispersal_kernel(1:20,year=rep(2000,20))$fallback)
  g <- rep(1:8,3)
  y <- rep(1:3,each=8)
  b <- select_dispersal_kernel(1:24,group=g,year=y)
  expect_true(b$fallback)
  expect_true(all(b$folds$train_n==0))
  c <- select_dispersal_kernel(1:24,group=g,year=y,exclude_groups=FALSE)
  expect_false(c$fallback)
  expect_true(all(c$folds$shared_groups==8))
  expect_error(select_dispersal_kernel(0),"positive")
  expect_error(select_dispersal_kernel(1,folds=1),"folds")
  expect_error(select_dispersal_kernel(1,group=1,exclude_groups=FALSE),"overlap")
  expect_error(select_dispersal_kernel(1,year=NA_real_),"year")
})
