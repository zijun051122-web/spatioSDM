# spatioSDM

[简体中文](../README.md) · [Install](#installation) · [Dispersal methods](#three-questions-about-dispersal) · [Package comparison](#working-with-megasdm-and-biomod2) · [Field results](#field-evaluation) · [Examples](#choose-a-workflow)

**spatioSDM is an R package for predicting how species distributions change over time.** Combine habitat suitability maps, dispersal distances and field surveys to estimate where a species can spread, whether it will establish and persist, and how likely a survey is to detect it.

Compare kernels at the **same mean annual distance**, set the time to maturity for new populations, or use **detections and non-detections from multiple sites** to forecast unsurveyed regions.

## Predicting eastern bird detections from western surveys

Using the US Forest Service landbird survey in the northern Rockies, we started with 439 western grid cells surveyed in 1996. We withheld all eastern species records across all years and forecast 1998 and 2000 in sequence. In 2000, surveyors detected the **Dark-eyed Junco** (*Junco hyemalis*) in 43 of the 92 eastern cells they revisited.

![Dark-eyed Junco in 2000. Field detections compared with megaSDM using survey sources (MSE 0.4154) or modelled sources (0.2532), and spatioSDM using survey sources and the dual kernel (0.2447).](figures/rockies-en.svg)

**Why is the second map so pale?** The eastern sites are far from the known western sources. Starting from western detections, megaSDM assigned a mean score of 0.075. Using its own modelled initial range raised that to 0.579. spatioSDM combined western detection frequency, information from multiple stations and local habitat to give 0.506. The observed fraction was 0.467. Our predictions were smoother than the field observations and missed some local variation.

Each tile covers 24 × 24 km. Small grey dots indicate no test records. Mean squared error (MSE) is calculated at the original 8 km resolution. Lower is better. The comparison measures detections on return visits. It cannot identify individual flight paths. [USFS study and data credits](field/README.md#data-credit-and-scope) · [Both birds by year](field/rockies-errors.csv) · [Map data](field/junco-blocks.csv)

## Installation

You need R 4.1.0 or later and `terra` 1.7 or later. The commands below install the package from GitHub with its required R dependencies. The simulated examples below run offline after installation.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("zijun051122-web/spatioSDM", upgrade = "never")
library(spatioSDM)
packageVersion("spatioSDM")
```

The current version is **0.2.0**. The package runs without Java or megaSDM. To fit a habitat model with base R, select `method = "glm"`. The default method requires `maxnet`. Other options use `mgcv`, `gbm` or `randomForest`. Install `future` and `future.apply` to run species jobs in parallel.

**Run the field example.** [Download the repository](https://github.com/zijun051122-web/spatioSDM/archive/refs/heads/main.zip), unzip it and run the following from the directory containing `DESCRIPTION`. The script recalculates the two birds’ forecasts from the supplied cell data before reading eastern outcomes and archived predictions from the official megaSDM implementation.

```r
source("docs/examples/rockies.R", encoding = "UTF-8")
field_summary
```

[Reproduction guide](field/README.md) · [Original comparison](front-study.md) · [Figure code](field/figures.R)

## Three questions about dispersal

**1. Do species with the same mean dispersal distance reach distant sites equally often?**

A dispersal kernel describes how movement is distributed across distances. Compare shapes at a fixed mean and distinguish independent annual steps from displacement over a whole observation window. With measured distances, `select_dispersal_kernel()` compares five candidates by group or year and retains the probability of zero movement. With a range of plausible speeds, `dispersal_frontier()` estimates the minimum annual rate needed to occupy each cell by a target year. [Selecting a kernel](workflows.md#用实测距离选核) · [Critical rates](../vignettes/dispersal-frontier.Rmd)

**2. How should we score a site far from the nearest known population?**

`survey_diffusion()` draws on both detections and surveyed non-detections. Its dual kernel combines an exponential term for nearby sites with a longer tail. The same physical distance carries less weight when habitat suitability differs. As evidence from neighbouring sites weakens, the score approaches a local estimate based on baseline detection frequency and habitat. Requesting a prediction for an unsurveyed cell never adds it to the survey network. With a reference forecast, `max_regret` can also bound the extra squared error allowed per prediction. [Weights and update equations](field/README.md#多站点如何参与预测)

**3. What happens after arrival?**

In `dispersal_series()`, a new population can take time to mature before it disperses. With repeat visits, `fit_patch_dynamics()` separates colonisation of empty sites, persistence at occupied sites and detection. Matched census records also let you forecast how many individuals stay and how many enter. [Maturity](#project-a-range) · [Repeat visits](#forecast-a-survey) · [Census forecasts](workflows.md#从普查到数量预测)

## Working with megaSDM and biomod2

| Goal | Starting point | What spatioSDM adds |
|---|---|---|
| Batch MaxEnt projections and time-step dispersal | [megaSDM](https://github.com/brshipley/megaSDM) accumulates annual exponential increments in [dispersalRate()](https://github.com/brshipley/megaSDM/blob/ff0bf9a9c5a807b391e5492f551a98c8df6828aa/R/dispersalRate.R) | Reuse the suitability maps to compare kernel shapes, maturity delays and predictions informed by multiple stations |
| Algorithm comparison and ensemble projection | [biomod2](https://github.com/biomodhub/biomod2) provides [ensemble forecasts](https://biomodhub.github.io/biomod2/reference/BIOMOD_EnsembleForecasting.html) and [range change summaries](https://biomodhub.github.io/biomod2/reference/BIOMOD_RangeSize.html) | Supply aligned 0–1 suitability layers, baseline populations and survey records to investigate reachability and persistence |
| Predict occupancy and plan fieldwork | Start with [repeated surveys](../vignettes/patch-dynamics.Rmd) | Distinguish missed visits, surveyed non-detections and detections, then compare discoveries under a fixed budget |

Check the scale, layer order, coordinate reference system and resolution of external maps. [Using existing projections](field/README.md#接入已有的适宜度图) explains how to pass them to spatioSDM.

## Field evaluation

### Two future surveys in regions withheld from training

We compared 15 projects, each with two species. All eastern survey records were withheld. Both methods used the same official MaxEnt suitability maps, annual distance scale and survey intervals. The second forecast never saw the first survey outcome. Projects are ordered by the number of test records.

![MSE for all 15 projects. The dual workflow improved on megaSDM with survey sources in 14 projects and with modelled sources in 15. The San Francisco estuary favoured the official survey-source configuration.](figures/transfer-en.svg)

| Eastern holdout | Equal-project MSE | Reduction with the dual workflow | Projects improved |
|---|---:|---:|---:|
| Official megaSDM 2.0.0, western survey sources | 0.35752 | 31.16% | 14 / 15 |
| Official megaSDM 2.0.0, modelled sources | 0.28441 | 13.47% | 15 / 15 |
| spatioSDM, western survey sources and dual kernel | 0.24611 | — | — |

**Where did the gain come from?** Reduced bias accounted for about 76% of the improvement over the survey-source comparison. Without neighbours the error was 0.24723. Replacing only the dual kernel with a window exponential gave a slightly lower error of 0.24598. The 31.16% difference measures the whole workflow. It cannot be attributed to kernel shape alone. The official survey-source method performed better in the San Francisco estuary.

[Project scores](field/paired-projects.csv) · [Comparison design](field/README.md#怎样比较两种起点) · [Full results](front-study.md) · [Inference for the prespecified combined forecast](front-proof.md)

### Adding survey information to a biomod2 ensemble

Using [biomod2 4.3-4-6](https://github.com/biomodhub/biomod2/releases/tag/v4.3-4-6), we fitted a generalised linear model and a random forest to the western Rockies surveys and averaged their predictions. We used this same ensemble map to examine the contributions of a local detection baseline and neighbouring stations.

![With the dual kernel, three of four species-year combinations improved over the static biomod2 ensemble. The baseline without neighbours had the lowest average error.](figures/ensemble-en.svg)

Giving both birds and both years equal weight, MSE fell from **0.27195** for the static ensemble to **0.25260** with the detection baseline and dual kernel, a **7.11%** reduction. The baseline without neighbours reached **0.24933**. This single-project demonstration uses additional survey information. It shows how the packages can work together and does not establish an overall ranking. [Integration script](field/biomod.R) · [Yearly scores](field/biomod-errors.csv) · [Cell scores](field/biomod-scores.csv)

### Colonisation and persistence after arrival

In a separate set of 38 monitoring projects, we compared the earlier dual-scale method with the 0.2.0 occupancy model using the same histories. The Brier score measures mean squared error against observed detections. Lower is better.

![Each dot represents one project. Brier scores fell in 19 of 38 projects at monitored sites and in 25 of 38 in withheld regions.](figures/occupancy-en.svg)

| Target | Earlier dual-scale model | Occupancy model | Relative error reduction |
|---|---:|---:|---:|
| Previously surveyed sites | 0.17314 | 0.17176 | 0.80% |
| Withheld region | 0.24043 | 0.22030 | 8.37% |

For survey planning, check recall at a fixed budget. When visiting only the top 20% of candidates, recall **fell from 30.23% to 25.18%** across 129 new detections in the withheld regions. [Project scores](colonisation/tables/gains.csv) · [Comparisons with drmr, mrangr, geohabnet and TreeMig](colonisation/README.md) · [Assumptions](colonisation/proof.md)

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

In a simulated landscape with 114 suitable cells, a single mature population spreads to **88 cells** in six years with immediate maturity and **48** with a two-year delay.

![Simulated landscape with 114 suitable cells. By 2026 the species occupies 88 cells with immediate maturity and 48 with a two-year delay. Both runs start at the yellow point.](figures/range-en.svg)

[Cell values](figures/range-cells.csv) · [Figure source](examples/figure.R)

<details>
<summary>Run the simulation and inspect each year</summary>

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

</details>

## Forecast a survey

A survey may miss a species that is present. With repeat visits within a period, you can estimate occupancy and the chance of detecting the species at least once under a proposed sampling plan.

<details>
<summary>Compare one visit with two visits at four sites</summary>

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

</details>

## Documentation and citation

- For help in R, run `?spatioSDM::dispersal_series` or `example(run_sdm_batch)`. The [workflow guide](workflows.md), [function index](functions.md) and [research archive](README.md) are in Chinese.
- Read the [change log](../NEWS.md) and [development notes](../DEVELOPMENT.md). When [reporting a problem](https://github.com/zijun051122-web/spatioSDM/issues), include a minimal example and `sessionInfo()`. Substitute synthetic coordinates for sensitive locations.
- spatioSDM is an independent R package building on the time-step approach of [Shipley et al. (2022)](https://doi.org/10.1111/ecog.05450). The code is available under the [MIT licence](../LICENSE). Use `citation("spatioSDM")` or [CITATION.cff](../CITATION.cff) for the software and cite relevant methods and datasets separately. [Sources and data terms](colonisation/sources.md)
