# A 2 x 3 grid of square kilometre cells and nonuniform habitat in each year.
survey_surface <- function(feet = FALSE) {
  unit <- if (feet) 1000 * 3937 / 1200 else 1000
  g <- terra::rast(nrows = 2, ncols = 3, xmin = 0, xmax = 3 * unit,
                   ymin = 0, ymax = 2 * unit, nlyrs = 3,
                   crs = if (feet) "EPSG:2263" else "EPSG:3857")
  terra::values(g) <- cbind(c(.2, .7, .5, .4, .1, .6),
                            c(.8, .3, .7, .5, .6, .1),
                            c(.6, .2, .1, .9, .8, .4))
  g
}

survey_archive <- function() {
  data.frame(site = c("A", "B", "A", "B", "C"), cell = c(1, 4, 1, 4, 6),
             year = c(1999, 1999, 2000, 2000, 2000), detected = c(0, 0, 1, 0, 0))
}

test_that("event rankings use historical changes and exclude hidden cells", {
  g <- survey_surface()[[1]]
  h <- survey_archive()
  z <- survey_turnover(g,2000,1,h,1,2)
  expect_equal(z$pairs,2)
  expect_equal(z$sources,2)
  # A gained, B remained negative. Their distances to cell 2 are 1 and sqrt(2).
  x <- c(2,sqrt(2)*1.6)
  wt <- exp(-x)
  expect_equal(z$window,(.5+wt[1])/(1+sum(wt)))
  wt <- .5*(exp(-2*x)+1/(1+(pi*x/3)^2))
  expect_equal(z$dual,(.5+wt[1])/(1+sum(wt)))
  expect_equal(survey_turnover(g,2000,3,h,1,2)$lag,1)
  h$detected[1] <- 1
  expect_equal(survey_turnover(g,2000,1,h,1,2)$pairs,2)
  expect_equal(survey_turnover(g,2000,1,h,1,4,FALSE)$pairs,1)
  h$site[2] <- "other"
  expect_equal(survey_turnover(g,2000,1,h,1,4,FALSE)$dual,.5)
  expect_equal(survey_turnover(g,2000,1,h[3:5,],1,2:3)$window,c(.5,.5))
  expect_error(survey_turnover(g,2000,1,h,1,1),"hidden")
  expect_error(survey_turnover(g,2000,1,h,1,2,FALSE),"hidden")
  expect_error(survey_turnover(g,1999,1,h,1,2),"future")
  expect_error(survey_turnover(g,2000,0,h,1,2),"lag")
})

# Independent scalar reference. The recurrence always advances the three
# survey stations, even when the caller requests only an unsurveyed cell.
survey_oracle <- function(h, kernel, rate = 1.2) {
  stations <- c(1, 4, 6)
  visits <- c(2, 0, 0, 2, 0, 1)
  hits <- c(1, 0, 0, 0, 0, 0)
  x <- rep(0:2, 2)
  y <- rep(0:1, each = 3)
  previous <- c(1, 0, 0)
  result <- matrix(0, 6, 2)
  for (step in 1:2) {
    dt <- c(2, 1)[step]
    env <- h[, step + 1]
    for (i in 1:6) {
      prior <- 1 / 3 + (env[i] - .4) / 2
      num <- prior
      den <- 1
      for (j in seq_along(stations)) {
        s <- stations[j]
        if (i == s) next
        d <- sqrt((x[i] - x[s])^2 + (y[i] - y[s])^2)
        if (kernel != "flat") d <- d * (1 + 2 * abs(env[i] - env[s]))
        z <- d / (dt * rate)
        w <- switch(kernel, habitat = 0, window = exp(-z),
                    annual = if (dt == 2) exp(-2 * z) * (1 + 2 * z) else exp(-z),
                    .5 * exp(-2 * z) + .5 / (1 + (pi * z / 3)^2))
        num <- num + w * previous[j]
        den <- den + w
      }
      result[i, step] <- (hits[i] + prior + num / den) / (visits[i] + 2)
    }
    previous <- result[stations, step]
  }
  result
}

test_that("surveyed and unsurveyed cells follow the scalar two-step recurrence", {
  s <- survey_surface()
  h <- survey_archive()
  years <- c(2000, 2002, 2003)
  for (k in c("dual", "window", "annual", "flat", "habitat")) {
    expected <- survey_oracle(terra::values(s), k)
    fit <- survey_diffusion(s, years, h, 1.2, kernel = k, block_size = 2)
    expect_equal(fit$kernel, k)
    expect_equal(unname(terra::values(fit$invadable)), expected, tolerance = 1e-10)
    b <- unname(terra::values(fit$binary))
    expect_equal(b[c(1, 4, 6), 1], c(1, 0, 0))
    expect_equal(b[, 2:3], 1 * (expected >= .5))
    cells <- c(5, 1, 3, 6)
    small <- survey_diffusion(s, years, h, 1.2, kernel = k, cells = cells, block_size = 1)
    expect_equal(unname(small$scores), expected[cells, ], tolerance = 1e-10)
    expect_null(small$invadable)
    expect_null(small$binary)
  }
})

test_that("a projected distance uses physical kilometres and preserves query order", {
  h <- survey_archive()
  years <- c(2000, 2002, 2003)
  m <- survey_diffusion(survey_surface(), years, h, 1.2, cells = 1:6)
  ft <- survey_diffusion(survey_surface(TRUE), years, h[5:1, ], 1.2, cells = 6:1)
  expect_equal(unname(ft$scores), unname(m$scores[6:1, ]), tolerance = 1e-9)
  one <- survey_diffusion(survey_surface(), years, h, 1.2, cells = 2)
  expect_equal(unname(one$scores), unname(m$scores[2, , drop = FALSE]))
  expect_error(survey_diffusion(terra::rast(crs = "EPSG:4326", nlyrs = 3),
                                years, h, 1.2))
})

test_that("nearest uses the closest other station including non-detections", {
  s <- survey_surface()[[1:2]] * 0 + .5
  h <- data.frame(site = c("A", "B"), cell = c(1, 3), year = 2000,
                  detected = c(1, 0))
  fit <- survey_diffusion(s, 2000:2001, h[2:1, ], 1, kernel = "nearest",
                          cells = c(1, 3, 4, 6, 2))
  resident <- (1 + .5 + .5 / (1 + exp(-2))) / 3
  outer <- (.5 + (.5 + exp(-1)) / (1 + exp(-1))) / 2
  # Cell 2 is equidistant. The fixed alphabetical order selects station A.
  expect_equal(unname(fit$scores),
               matrix(c(resident, 1 - resident, outer, 1 - outer, outer), ncol = 1))
})

test_that("replacement sites and former sites cannot contribute historical votes", {
  s <- survey_surface()
  h <- survey_archive()
  h$site[1:2] <- c("X", "Y")
  h <- rbind(h, data.frame(site = "Z", cell = 5, year = 1999, detected = 1))
  forecast <- function(x) survey_diffusion(s, c(2000, 2002, 2003), x, 1, cells = 1:6)
  expect_equal(forecast(h)$scores, forecast(h[h$year == 2000, ])$scores)
})

test_that("auto selection cannot use an unvalidated spatial weight", {
  s <- survey_surface()
  h <- subset(survey_archive(), year == 2000)
  yrs <- c(2000, 2002, 2003)
  auto <- survey_diffusion(s, yrs, h, 1, kernel = "auto",
                           environment = s[[1]], method = "glm")
  expect_equal(auto$kernel, "window")
  expect_equal(auto$weight, 0)
  expect_true(auto$fallback)
  expect_equal(nrow(auto$validation), 0)
  window <- survey_diffusion(s, yrs, h, 1, kernel = "window")
  expect_equal(terra::values(auto$invadable), terra::values(window$invadable))
})

test_that("auto uses west-only fits and predicts both steps before scoring", {
  env <- terra::rast(nrows = 1, ncols = 8, xmin = 0, xmax = 8000, ymin = 0, ymax = 1000,
                     crs = "EPSG:3857", vals = (1:8) / 8)
  names(env) <- "gradient"
  a <- c(1, 0, 0, 1, 1, 0, 0, 1)
  b <- c(0, 1, 0, 1, 1, 0, 1, 0)
  h <- data.frame(site = LETTERS[1:8], cell = 1:8, year = rep(2000:2006, each = 8),
                  detected = c(a, b, b, b, b, a, a))
  # Vary the three held-out responses so the selected weight is interior.
  h$detected[h$cell >= 6] <- c(1, 1, 1,  1, 0, 1,  1, 1, 0,  1, 1, 1,
                               1, 0, 0,  1, 1, 1,  1, 1, 0)
  run <- function(archive, s = env, rate = 17)
    survey_diffusion(c(s, s, s), 2006:2008, archive, rate, kernel = "auto",
                     environment = env, method = "glm", folds = 5, cells = 1:8)
  fit <- run(h)
  expect_false(fit$fallback)
  expect_length(fit$skipped, 0)
  v <- fit$validation
  expect_setequal(v$origin, 2001:2005)
  expect_equal(nrow(v), 6 * 2 * (4 * 2 + 1))
  expect_true(all(v$year == v$origin + v$step & v$year <= 2006))
  expect_true(all(v$cut == 5.5 & v$rate == 1))
  expect_true(all(v$n == ifelse(v$east, 3, 5)))
  candidates <- fit$candidates
  expect_setequal(candidates$kernel, c("window", "dual", "annual", "flat", "habitat", "nearest"))
  for (i in seq_len(nrow(candidates))) {
    z <- v[v$kernel == candidates$kernel[i], ]
    loss <- function(w) mean(tapply(z$window + 2 * w * z$cross + w^2 * z$square,
                                    z$origin, mean))
    opt <- stats::optimize(loss, c(0, 1))
    expect_equal(candidates$mse[i], min(loss(0), loss(1), opt$objective), tolerance = 1e-7)
    expect_equal(candidates$mse[i], loss(candidates$weight[i]))
  }
  best <- which.min(candidates$mse)
  expect_equal(fit$kernel, candidates$kernel[best])
  expect_equal(fit$weight, candidates$weight[best])
  expect_true(fit$weight > 0 && fit$weight < 1)
  fixed <- function(k)
    survey_diffusion(c(env, env, env), 2006:2008, h, 17, kernel = k, cells = 1:8)$scores
  expect_equal(fit$scores, fit$weight * fixed(fit$kernel) + (1 - fit$weight) * fixed("window"))
  # The eastern response in 2005 can change its own loss only. Its use as
  # an inner training source, or to initialize a second step, would fail here.
  ix <- h$year == 2005 & h$cell >= 6
  h$detected[ix] <- 1 - h$detected[ix]
  changed <- run(h, 1 - env, 2)$validation
  affected <- v$year == 2005 & v$east
  expect_equal(changed[!affected, ], v[!affected, ])
  expect_false(isTRUE(all.equal(changed$window[affected], v$window[affected])))
})

test_that("the reference projection enforces the squared loss bound for either label", {
  s <- survey_surface()
  h <- survey_archive()
  years <- c(2000, 2002, 2003)
  ref <- s[[2:3]]
  target <- cbind(c(.1, .9, 0, 1, .45, .4), c(1, 0, .5, .4, .8, .1))
  terra::values(ref) <- target
  raw <- survey_diffusion(s, years, h, 1.2, cells = 1:6)
  guarded <- survey_diffusion(s, years, h, 1.2, reference = ref, threshold = .2)
  actual <- unname(terra::values(guarded$invadable))
  lower <- 1 - sqrt((1 - target)^2 + .04)
  upper <- sqrt(target^2 + .04)
  expected <- pmin(upper, pmax(lower, unname(raw$scores)))
  expect_equal(actual, expected, tolerance = 1e-10)
  expect_equal(unname(terra::values(guarded$binary)[, 2:3]), 1 * (expected >= .2))
  for (y in 0:1)
    expect_lte(max((actual - y)^2 - (target - y)^2), .04 + 1e-12)
  zero <- survey_diffusion(s, years, h, 1.2, reference = ref, max_regret = 0, cells = 6:1)
  expect_equal(unname(zero$scores), target[6:1, ])
  expect_error(survey_diffusion(s, years, h, 1.2, reference = ref[[1]]))
  expect_error(survey_diffusion(s, years, h, 1.2, reference = terra::shift(ref, dx = 1000)))
  expect_error(survey_diffusion(s, years, h, 1.2, reference = ref, max_regret = -.1))
  expect_error(survey_diffusion(s, years, h, 1.2, reference = ref * 2))
  expect_error(survey_diffusion(s, years, h, 1.2, reference = ref * NA_real_))
})

test_that("missing future habitat drops the affected station for that transition", {
  s <- survey_surface()
  h <- survey_archive()
  z <- terra::values(s)
  z[1, 2] <- NA_real_
  terra::values(s) <- z
  fit <- survey_diffusion(s, c(2000, 2002, 2003), h, 1, kernel = "window", cells = c(1, 2))
  # The only positive station lacks habitat, so stations 4 and 6 contribute
  # zero to the numerator but both enter the normalization at cell 2.
  mu <- 1 / 3 + (.3 - .4) / 2
  w <- exp(-sqrt(2) * (1 + 2 * .2) / 2)
  expect_true(is.na(fit$scores[1, 1]))
  expect_equal(unname(fit$scores[2, 1]), (mu + mu / (1 + 2 * w)) / 2)
  expect_true(all(is.finite(fit$scores[, 2])))
})

test_that("later outcomes and invalid survey inputs cannot enter the recurrence", {
  s <- survey_surface()
  h <- survey_archive()
  run <- function(history = h, years = c(2000, 2002, 2003), rate = 1, ...)
    survey_diffusion(s, years, history, rate, ...)
  expect_error(run(rbind(h, transform(h[1, ], year = 2002))))
  expect_error(run(rbind(h, h[1, ])))
  expect_error(run(transform(h, cell = c(2, 4, 1, 4, 6))))
  expect_error(run(transform(h, detected = 1)))
  expect_error(run(years = c(2000, 2001, 2001)))
  expect_error(run(years = c(2000, 2000.5, 2001)))
  expect_error(run(rate = 0))
  expect_error(run(threshold = -1))
  expect_error(run(block_size = 0))
  expect_error(run(cells = c(1, 7)))
  expect_error(run(cells = 1.5))
  expect_error(run(cells = c(1, 1)))
  expect_error(run(kernel = "auto"))
})

test_that("alert budgets share the boundary tie and exclude ineligible cells", {
  p <- c(.8, NA, .7, .7, .7, .6, 1)
  ok <- c(rep(TRUE, 6), FALSE)
  expected <- c(1, 0, 1 / 3, 1 / 3, 1 / 3, 0, 0)
  expect_equal(survey_alerts(p, 2, ok), expected)
  perm <- c(3, 6, 5, 2, 4, 7, 1)
  expect_equal(survey_alerts(p[perm], 2, ok[perm]), expected[perm])
  expect_equal(survey_alerts(p, 0), numeric(7))
  expect_equal(survey_alerts(rep(.3, 5), 2), rep(.4, 5))
  expect_equal(survey_alerts(p, 6), c(1, 0, 1, 1, 1, 1, 1))
  expect_error(survey_alerts(p, -1))
  expect_error(survey_alerts(p, .5))
  expect_error(survey_alerts(p, 6, ok))
  expect_error(survey_alerts(c(1, 1.1), 1))
  expect_error(survey_alerts(matrix(.5, 2, 2), 1))
  expect_error(survey_alerts(p, 1, eligible = rep(NA, 7)))
  expect_error(survey_alerts(p, 1, eligible = c(TRUE, FALSE)))
})
