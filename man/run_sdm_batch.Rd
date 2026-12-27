\name{run_sdm_batch}
\alias{run_sdm_batch}
\title{Project multiple species through a shared catalogue of environments}
\description{
Fits one habitat model per species, predicts suitability for the environments
on each scenario, and updates occupancy through time with a species-specific
dispersal kernel. Returns species maps, range summaries and, when all species
succeed, richness maps.
}
\usage{
run_sdm_batch(jobs, env, scenarios, baseline_year, method = "maxnet",
              fit_args = list(), background = list(), threshold = "maxTSS",
              reach = 0.5, seed = 1L, workers = 1L, output = NULL,
              reuse = TRUE, on_error = c("stop", "record"))
}
\arguments{
\item{jobs}{Named list of species. Each element is a named list of inputs
described under Details. Species names must be unique and non-blank.}
\item{env}{Named list of \code{terra} \code{SpatRaster} objects. The
\code{base} entry supplies the training and baseline environment. Each
entry needs the same grid, coordinate reference system (CRS), and set of
unique predictor names. Layers may appear in different orders. Give each
entry a unique, non-blank catalogue key.}
\item{scenarios}{Named list of non-empty character vectors. Each vector
maps strictly increasing integer years after \code{baseline_year} to
catalogue keys, for example \code{c("2030" = "warm", "2040" = "hot")}.
The baseline is added automatically. Keys may repeat within and across
scenarios. Each scenario name must be unique and non-blank.}
\item{baseline_year}{Integer year for \code{env$base} and initial occupancy.}
\item{method}{Habitat model method passed to \code{\link{fit_sdm}}.
One of \code{"maxnet"}, \code{"glm"}, \code{"gam"}, \code{"gbm"},
or \code{"randomForest"}. Install the corresponding optional package
when required.}
\item{fit_args}{Named list of additional arguments shared by all calls
to \code{\link{fit_sdm}}. The batch supplies \code{occ}, \code{bg},
\code{absence}, \code{env} and \code{method}.}
\item{background}{Default named arguments for \code{\link{sample_background}}
when neither background points nor absences are supplied. The batch sets
\code{occ}, \code{env} and \code{seed}. The sampler defaults to 1,000 cells.
Set a smaller \code{n} when fewer eligible cells are available.}
\item{threshold}{Habitat suitability cutoff from 0 to 1, or \code{"maxTSS"}
to choose a cutoff with \code{\link{evaluate_sdm}} on the training points.
The latter is an in-sample choice. Use an independently chosen cutoff
when required by the validation design.}
\item{reach}{Minimum dispersal probability for occupancy of a suitable
cell, strictly positive and at most 1.}
\item{seed}{Non-negative integer less than \code{.Machine$integer.max}.
Each job uses the seed plus its zero-based position modulo this limit.
Keep job order fixed for reproducible sampling. The caller's random number
generator settings and state are restored on exit.}
\item{workers}{Positive integer. The default runs serially. Values above
one require \pkg{future} and \pkg{future.apply} and request local
multisession processing across species, capped by the number of jobs.
Allow memory for each worker's rasters and model.}
\item{output}{Either \code{NULL} to return maps without creating a batch
directory, or the path of a new directory for GeoTIFFs and CSV summaries.
Keep this directory available while using file-backed maps.}
\item{reuse}{If \code{TRUE}, predict each requested catalogue key only once
per species. If \code{FALSE}, predict each occurrence of each key.}
\item{on_error}{With \code{"stop"}, an error in a species calculation
stops the batch. With \code{"record"}, return successful jobs and a failure
table, omitting richness if any species failed. Invalid catalogue or scenario
definitions stop the batch in either mode.}
}
\details{
Each job must supply \code{occ}. Standard jobs take exactly one of
\code{rate_km}, \code{kernel} and \code{distances}. Repeated-survey jobs
instead take \code{history} and optionally \code{rate_km}.
\describe{
\item{\code{occ}}{Presence locations as a point \code{SpatVector} in
the baseline CRS, or a numeric matrix or data frame with x and y as its
first two columns in that CRS. All training points must lie on the grid
and have complete values for the selected variables.}
\item{\code{bg}, \code{absence}, \code{background}}{Choose at most one.
Supply background points or observed absences in the format used for
\code{occ}. Alternatively, pass a named list of sampling arguments to
replace the batch's \code{background} list for this job. If all three
fields are absent, the batch's sampling defaults apply.}
\item{\code{variables}}{Optional character vector of predictor names.
By default all baseline layers are used.}
\item{\code{history}}{Optional training surveys, as in
\code{\link{fit_range_dynamics}}. Requires projected predictors and
identical years across paths. Supply the baseline detection and contrast
locations as \code{occ} and \code{bg} or \code{absence}, matching the
cells of the selected baseline surveys. No automatic background is used.
The model refits the habitat model in forward validation. It then
uses \code{\link{range_dynamics_series}} with baseline detections by
default, a continuous update and an output cutoff of 0.5 if
\code{"maxTSS"} was requested. A numeric cutoff applies to the final
scores only. The standard \code{reach} gate is not used. Do not combine
this field with \code{kernel}, \code{distances} or \code{maturity_years}.
The returned \code{selection} stores the dynamics fit and \code{kernel}
summarises the selected shape and annual mean. The manifest column
\code{spatial_weight} reports the weight on the spatial branch.}
\item{\code{retention}}{For a job with \code{history}, pass \code{"on"}
(default), \code{"auto"} or \code{"off"} to \code{\link{fit_range_dynamics}}.
Automatic mode selects whether to use resident retention inside the
training period. The manifest records the choice as \code{persistence}.}
\item{\code{source}}{Optional initial occupied cells as a raster with
positive values for occupied cells, or initial points accepted by
\code{\link{dispersal_series}}. If omitted for a standard job, baseline suitability is
thresholded. Points outside the grid are dropped with a warning. If
all source points lie outside, or any requested environmental surface
has no complete cell, the job fails. Training points alone do not
define the initial map in a standard job.}
\item{\code{rate_km}}{Positive annual mean distance in kilometres. Uses
an annual exponential kernel. Over a whole number of years the sum of
independent annual distances follows a gamma distribution.}
\item{\code{kernel}}{A \code{dispersal_kernel_spec} object, for example
from \code{\link{dispersal_kernel_spec}}.}
\item{\code{distances}}{Named list or data frame of arguments for
\code{\link{select_dispersal_kernel}}. Include \code{distance} in
kilometres. Use \code{year} for the observation end year, which must
not exceed \code{baseline_year}. Include training records only.
When years are omitted the caller must check temporal eligibility.}
\item{\code{threshold}}{Optional species-specific habitat cutoff or
\code{"maxTSS"}, overriding the batch setting.}
\item{\code{maturity_years}}{Non-negative waiting time before a newly
occupied cell can act as a source. Defaults to zero. Baseline sources
are mature. Maturity is checked at the supplied time steps.}
}
Suitability may be reused across scenarios. Each scenario starts its own
occupancy trajectory from the baseline. \code{\link{dispersal_series}}
uses the interval between consecutive years and applies the habitat and
reach cutoffs separately. For example, two paths can end at the same
environment with different occupied cells because their previous
environments differed.

With an output directory, the one-based positions of jobs and scenarios
give the file IDs in the manifest. Each \file{species-I} directory holds
\file{scenario-J-suitability.tif}, \file{scenario-J-binary.tif} and
\file{scenario-J-invadable.tif} for its successful scenarios. Intermediate
predictions use \file{environment-K.tif} in prediction order.
The root contains \file{manifest.csv}, \file{failures.csv} and, for a
complete batch, \file{richness-J.tif}. A failed job may leave partial
files. Use the returned failure table before consuming maps.
}
\value{
A list with the following components.
\describe{
\item{\code{species}}{Named list of successful jobs. Each entry contains
\code{runs} by scenario, the fitted \code{method}, the \code{kernel}
specification, the \code{selected} kernel label, optional \code{selection}
diagnostics, the habitat \code{threshold}, training counts \code{n_occ}
and \code{n_contrast}, optional \code{background} diagnostics, and the
number of suitability \code{projections}. Each run contains
\code{suitability} and \code{binary} rasters including the baseline,
an \code{invadable} raster for the future steps only, \code{stats} and
\code{time_steps}.}
\item{\code{manifest}}{One row per successful species, scenario and year.
Includes file IDs, method, kernel, annual mean in km, threshold, training
counts and the range statistics from \code{\link{dispersal_series}}.}
\item{\code{failures}}{Data frame with the species name and error message
for each recorded failure.}
\item{\code{richness}}{Named list of sums of binary occupancy maps by
scenario and year. A missing cell for any species propagates to the sum.
Empty if any species failed.}
\item{\code{scenarios}}{Input scenario definitions.}
\item{\code{output}}{Normalized output path or \code{NULL}.}
}
}
\examples{
set.seed(102)
e <- terra::rast(nrows = 10, ncols = 12, nlyrs = 2,
                 xmin = 0, xmax = 12000, ymin = 0, ymax = 10000,
                 crs = "EPSG:32612")
terra::values(e) <- cbind(rnorm(120), rnorm(120))
names(e) <- c("temperature", "rain")
xy <- terra::xyFromCell(e, sample(1:118, 84))
jobs <- list(
  A = list(occ = xy[1:20, ], absence = xy[24:65, ],
           source = e[[1]] > 0, rate_km = 2),
  B = list(occ = xy[30:53, ], background = list(n = 45),
           kernel = dispersal_kernel_spec("exponential", 1))
)
paths <- list(change = c("2022" = "hot", "2023" = "cool"),
              stable = c("2022" = "hot", "2023" = "hot"))
result <- run_sdm_batch(jobs, list(base = e, hot = e + 0.1, cool = e - 0.2),
                        paths, 2020, method = "glm", threshold = 0.32,
                        seed = 2L)
result$species$A$projections
result$manifest[, c("species", "scenario", "year", "NumberCells")]
}
