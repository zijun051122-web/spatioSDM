# spatioSDM

[简体中文](../README.md) · [Installation](#installation) · [Choose a workflow](#choose-a-workflow) · [Field evaluation](#field-evaluation) · [R scripts](examples)

**spatioSDM is an R package for predicting how species distributions change over time.** Start with environmental layers and known populations to map where a species could spread. With repeated surveys, you can also estimate whether it establishes, whether occupied sites stay occupied and how likely a survey is to detect it.

Imagine a landscape with 114 suitable cells and one mature population. How far could the species spread in six years if a new population needed two years to produce dispersers?

![Simulated landscape with 114 suitable cells. By 2026 the species occupies 88 cells with immediate maturity and 48 with a two-year delay. Both runs start at the yellow point.](figures/range-en.svg)

With immediate maturity, the projected range reaches **88 cells**. With a two-year delay, it reaches **48**. The habitat and dispersal kernel are identical. The difference comes from when new populations can contribute to onward spread. [Cell values](figures/range-cells.csv) · [Figure source](examples/figure.R)

## Installation

You need R 4.1.0 or later and `terra` 1.7 or later. The commands below install the package from GitHub with its required R dependencies. Both examples on this page run offline after installation.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("zijun051122-web/spatioSDM", upgrade = "never")
library(spatioSDM)
packageVersion("spatioSDM")
```

The current version is **0.2.0**. The package runs without Java or megaSDM. To fit a habitat model with base R, select `method = "glm"`. The default method requires `maxnet`. Other options use `mgcv`, `gbm` or `randomForest`. Install `future` and `future.apply` to run species jobs in parallel.

## Choose a workflow

You can begin with existing suitability maps or fit a habitat model from occurrence points. For repeat surveys at fixed sites, you can go straight to the occupancy model.

| Your data | Your question | Where to start |
|---|---|---|
| Occurrence points and climate layers | How well does a habitat model transfer to another region? | [GBIF and WorldClim tutorial](../vignettes/real-data.Rmd) |
| Habitat maps, source populations and dispersal distances | Which sites could the species reach by a given year? | [Project a range](#project-a-range) |
| Repeat visits to fixed sites | How do occupancy and survey effort affect detection? | [Forecast a survey](#forecast-a-survey) |
| Multiple species and future environments | Where might species richness change? | [Two-species scenario script](examples/scenarios.R) |
| Counts or individuals matched across censuses | How many individuals remain and how many enter? | [Patch, census and community models](../vignettes/patch-dynamics.Rmd) |
| Observed distances, durations and groups | Which kernel predicts later distances best? | `?select_dispersal_kernel` and [worked example in Chinese](workflows.md#用实测距离选核) |

## Project a range

Three circular patches define the simulated habitat. Each cell is 1 km wide. We update the range annually from 2020 through 2026, using an exponential kernel with a mean annual distance of 3.3 km.

```r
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
data.frame(year = fast$stats$year, immediate = fast$stats$NumberCells,
           wait_two_years = slow$stats$NumberCells)
```

| Time to maturity | 2020 | 2021 | 2022 | 2023 | 2024 | 2025 | 2026 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Immediate | 1 | 21 | 48 | 59 | 74 | 85 | 88 |
| Two years | 1 | 21 | 21 | 21 | 48 | 48 | 48 |

The initial population is mature, so both projections reach 21 cells in 2021. With a two-year delay, populations established in 2021 can first act as sources in the 2023–2024 step. Run `plot(slow$binary[[7]])` to see the final map.

This projection uses a threshold to classify occupied cells. For changing conditions, replace `rep(habitat, 7)` with one suitability layer per year, starting at baseline. Sources are updated only at the specified time steps. [Runnable script](examples/range.R) · [Critical rates and uncertainty](../vignettes/dispersal-frontier.Rmd)

## Forecast a survey

A survey may miss a species that is present. With repeat visits within a period, you can estimate occupancy and the chance of detecting the species at least once under a proposed sampling plan.

The example covers four sites and three years. Coordinates are in kilometres. Each surveyed site receives two visits per year. `hits` counts visits with a detection. **Zero means surveyed without detection. `NA` means unsurveyed.** Site D has known coordinates only. It can receive dispersers but cannot serve as a source here.

```r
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
round(cbind(occupied = once$occupancy[, 1],
            one_visit = once$detection[, 1],
            two_visits = twice$detection[, 1]), 3)
```

| Site | Occupied next year | Detected in one visit | Detected at least once in two visits |
|---|---:|---:|---:|
| A | 0.832 | 0.453 | 0.640 |
| B | 0.715 | 0.381 | 0.542 |
| C | 0.745 | 0.402 | 0.570 |
| D | 0.693 | 0.381 | 0.536 |

At site D, a second visit raises the chance of detection from 38.1% to 53.6%. Occupancy stays at 69.3% because the sampling plan alone has changed. These are simulated data. With single visits and no external information on detection, the default model estimates apparent occupancy.

Use `twice$colonisation` for the probability that a previously empty site becomes occupied. Use `twice$persistence` for the probability that a previously occupied site is occupied again at the next step. [Runnable script](examples/visits.R) · [Model details](../man/fit_patch_dynamics.Rd)

## Field evaluation

In 38 monitoring projects, we forecast two successive survey periods using the same historical information for both methods. Neither method saw the first period’s outcome before predicting the second. We also withheld an entire region across all years. Each project received equal weight. The Brier score measures mean squared error against observed detections. Lower is better.

| Target | Earlier dual-scale model | 0.2.0 occupancy model | Relative error reduction | Projects improved |
|---|---:|---:|---:|---:|
| Previously surveyed sites | 0.17314 | 0.17176 | 0.80% | 19 / 38 |
| Withheld region | 0.24043 | 0.22030 | 8.37% | 25 / 38 |

The main gain in withheld regions came from reducing overprediction at sites without detections. With a budget to revisit the top 20% of candidate sites, recall of new detections in those regions **fell from 30.23% to 25.18%** across 129 new detection events. For survey planning, compare discoveries at a fixed budget alongside probability scores.

This comparison concerns two complete workflows within spatioSDM. It does not isolate the effect of kernel shape. Results against external packages varied across monitoring programmes. [Project-level scores](colonisation/tables/by-project.csv) · [Comparisons with drmr, mrangr, geohabnet and TreeMig](colonisation/README.md) · [Assumptions and inference](colonisation/proof.md)

## Documentation and citation

- For help in R, run `?spatioSDM::dispersal_series` or `example(run_sdm_batch)`. The [workflow guide](workflows.md), [function index](functions.md) and [research archive](README.md) are in Chinese.
- Read the [change log](../NEWS.md) and [development notes](../DEVELOPMENT.md). When [reporting a problem](https://github.com/zijun051122-web/spatioSDM/issues), include a minimal example and `sessionInfo()`. Substitute synthetic coordinates for sensitive locations.
- spatioSDM is an independent R package building on the time-step approach of [Shipley et al. (2022)](https://doi.org/10.1111/ecog.05450). The code is available under the [MIT licence](../LICENSE). Use `citation("spatioSDM")` or [CITATION.cff](../CITATION.cff) for the software and cite relevant methods and datasets separately. [Sources and data terms](colonisation/sources.md)
