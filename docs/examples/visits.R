# Same forecast, different sampling effort. Sites use projected coordinates in km.
# hits counts visits with a detection. An NA means no survey took place.
library(spatioSDM)
xy <- cbind(x = 0:3, y = c(0, 0, 1, 1))
hits <- rbind(A = c(2, 2, 1), B = c(0, 1, 0),
              C = c(0, NA, 1), D = c(NA, NA, NA))
visits <- 2 * (!is.na(hits))
net <- patch_network(xy, scale = 2, donors = rowSums(visits) > 0)
h <- patch_habitat(hits, visits, net)
fit <- fit_patch_dynamics(hits, net, visits, habitat = h$habitat)

once <- predict(fit, steps = 1, visits = 1)
twice <- predict(fit, steps = 1, visits = 2)
survey_result <- round(cbind(
  occupied = once$occupancy[, 1],
  one_visit = once$detection[, 1],
  two_visits = twice$detection[, 1]
), 3)
print(survey_result)
stopifnot(isTRUE(all.equal(once$occupancy, twice$occupancy)),
          all(once$detection <= twice$detection),
          all(twice$detection <= twice$occupancy))
