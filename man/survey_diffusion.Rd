\name{survey_diffusion}
\alias{survey_diffusion}
\title{Forecast future detections across a survey network and unvisited cells}
\description{
Propagate detection scores among fixed survey stations and predict their
surroundings. Both detections and surveyed non-detections contribute.
Predictions are conditional on comparable survey effort. Individual
movement and latent occupancy are not identified.
}
\usage{
survey_diffusion(suitability, time_steps, history, rate_km,
                 kernel = c("dual", "window", "annual", "flat", "habitat",
                            "nearest", "auto"),
                 reference = NULL, max_regret = 0.04, threshold = 0.5,
                 cells = NULL, block_size = 2048L, environment = NULL,
                 method = "maxnet", fit_args = list(), folds = 3L)
}
\arguments{
\item{suitability}{Projected \code{terra::SpatRaster} with known linear
units, containing scores in [0, 1] or NA. Supply one layer per year,
including the baseline. All baseline stations require baseline scores.}
\item{time_steps}{Increasing integer years starting with the baseline.}
\item{history}{Training records for one species, with \code{site},
\code{cell}, \code{year} and numeric \code{detected} (0 or 1). Station
cells must be fixed. Use one observation per site and year, omit missed
visits and exclude the entire test region. See \code{\link{fit_range_dynamics}}
for the cell tie rule. Supply baseline records alone to omit earlier history.}
\item{rate_km}{Positive annual spatial scale in kilometres. The final
forecast uses this value. Estimate it without test records.}
\item{kernel}{Neighbour kernel. See Details.}
\item{reference}{Optional reference score raster on the same grid, one
layer for each future year. Required at every scored target. Only the
reported scores are limited relative to the reference.}
\item{max_regret}{Allowed extra squared loss in [0, 1] per prediction
when a reference is supplied. Zero returns the reference at scored
targets. One leaves the forecast unrestricted.}
\item{threshold}{Binary cutoff in [0, 1]. No feedback to later steps.}
\item{cells}{Optional distinct grid indices. Request these targets only
to avoid computing full output maps. All survey stations still update.}
\item{block_size}{Maximum targets per distance block. The implementation
also limits the size of each target by station matrix where possible.}
\item{environment}{Projected baseline predictor raster on the same grid.
Required for \code{"auto"} to refit models at inner origins. Use only
covariates known at forecast time.}
\item{method}{Training backend for \code{"auto"}, as in
\code{\link{fit_range_dynamics}}.}
\item{fit_args}{Named extra options for the inner habitat fits.}
\item{folds}{Maximum number of historical origins to attempt.}
}
\details{
The environmental prior is the observed baseline prevalence plus half
the difference between local suitability and mean baseline suitability at
survey stations, clipped to [0, 1]. Given the prior and one pseudo-visit
at this prior, average the preceding station scores using kernel weights.
Average the result with the prior. Shrink local historical counts towards
this score using two pseudo-visits. Only the baseline station in a cell
contributes local history. Stations never act as their own neighbours.
Cells missing current habitat return NA and are excluded as neighbours.
Other targets do not become additional stations.

Distance is the projected centre distance times one plus twice the
absolute difference in current suitability. Divide by annual scale times
interval length to obtain \eqn{x}. The \code{"dual"} survival weight is
\eqn{(\exp(-2x) + 1/(1+(\pi x/3)^2))/2}. The \code{"window"} weight is
\eqn{\exp(-x)}. The \code{"annual"} weight uses the gamma survival with
shape and rate both equal to the year interval. These three distance
laws have the same mean before habitat adjustment. The \code{"flat"}
variant uses the dual weight with geographic distance alone.
\code{"nearest"} takes only the closest other station with an exponential
weight using geographic distance. \code{"habitat"} omits neighbours.

With \code{"auto"}, refit historical models in the western part of the
training area and score both zones in subsequent training years, using
the 75th percentile of station x coordinates as the internal split.
Each fold estimates its own scale. For each candidate, least squares
fits a convex mixture with the window prediction, weighting origins,
steps within origins, and zones within steps equally. Ties favour the
window. If all folds fail, return the window and flag the fallback.
Validation uses fixed training environmental layers. These scores are
for model selection and require independent testing.

For reference \eqn{b} and tolerance \eqn{B}, the final score is projected
to the interval from \eqn{1-\sqrt{(1-b)^2+B}} to \eqn{\sqrt{b^2+B}}.
For either label its excess squared loss relative to \eqn{b} is at most
\eqn{B}. This deterministic property does not guarantee an improvement.
}
\value{
A list with \code{kernel}, \code{weight}, \code{validation},
\code{candidates}, \code{skipped}, \code{fallback} and \code{time_steps}.
By default \code{invadable} contains continuous future scores and
\code{binary} includes the initial detections and thresholded forecasts.
The baseline binary layer encodes the observed source set, with zero
outside that set and NA where baseline habitat is missing. With
\code{cells}, returns \code{cells} and the target by future year matrix
\code{scores} instead of rasters.
}
\examples{
s <- terra::rast(nrows = 2, ncols = 4, xmin = 0, xmax = 4000,
                 ymin = 0, ymax = 2000, crs = "EPSG:32631")
terra::values(s) <- seq(0.2, 0.9, length.out = 8)
h <- data.frame(site = letters[1:4], cell = c(1, 2, 5, 6),
                year = 2010, detected = c(1, 0, 0, 1))
x <- survey_diffusion(c(s, s, s), c(2010, 2012, 2014), h, 1,
                      reference = c(s, s), cells = c(3, 4, 7, 8))
survey_alerts(x$scores[, 1], 2)
}
