# Run offline after installing spatioSDM. A fixed, synthetic habitat.
# This is a small Cartesian example with one kilometre between cell centres.
# For geographic work choose a distance-preserving local projection.
library(spatioSDM)
library(terra)

grid <- rast(nrows = 13, ncols = 21, xmin = 0, xmax = 21000,
             ymin = 0, ymax = 13000, crs = "EPSG:3857")
x <- init(grid, "col")
y <- init(grid, "row")
habitat <- (x - 5)^2 + (y - 8)^2 <= 16 |
           (x - 11)^2 + (y - 5)^2 <= 12 |
           (x - 18)^2 + (y - 8)^2 <= 9
source_map <- (x == 4) & (y == 8)

project_range <- function(wait) {
  dispersal_series(
    suitability = rep(habitat, 7), time_steps = 2020:2026,
    source = source_map, maturity_years = wait,
    kernel = dispersal_kernel_spec("exponential", annual_mean = 3.3)
  )
}
fast <- project_range(0)
slow <- project_range(2)
trajectory <- data.frame(year = fast$stats$year, immediate = fast$stats$NumberCells,
                         wait_two_years = slow$stats$NumberCells)
print(trajectory)
stopifnot(all(trajectory$immediate == c(1, 21, 48, 59, 74, 85, 88)),
          all(trajectory$wait_two_years == c(1, 21, 21, 21, 48, 48, 48)))
