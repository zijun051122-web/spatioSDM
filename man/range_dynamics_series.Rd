\name{range_dynamics_series}
\alias{range_dynamics_series}
\title{Propagate detection forecasts over a projected suitability grid}
\description{
Advance unrestricted and spatially constrained forecasts in parallel from
a common baseline. Combine their predictions at each requested year without
using later survey outcomes. Interpret the output as scores for detection
under comparable survey conditions. No observation model separates detection
from true population presence.
}
\usage{
range_dynamics_series(suitability, time_steps, fit, source = NULL,
                      threshold = 0.5, kernel = fit$selected,
                      weight = fit$weight, update = c("soft", "binary", "fixed"),
                      persistence = NULL, memory = TRUE)
}
\arguments{
\item{suitability}{Projected \code{terra::SpatRaster} with one layer per
year in \code{time_steps}, on the grid used for fitting. Values must be in
\code{[0, 1]} or missing. Each layer needs data, and all baseline survey
cells need finite baseline values. Use a consistent mask across layers
because missing states may propagate into later years.}
\item{time_steps}{The baseline year followed by the target years.
Successive differences must equal \code{fit$steps}.}
\item{fit}{A \code{range_dynamics} object from \code{\link{fit_range_dynamics}}.}
\item{source}{Optional initial source map or points. Supply a
\code{SpatRaster} (positive first-layer cells), a point \code{SpatVector},
or a matrix or data frame with grid x and y coordinates in its first two
columns. Points must lie inside the grid. The default uses cells with
baseline detections. Changing the source leaves the fitted history intact.}
\item{threshold}{Number in \code{[0, 1]}. Future binary maps include
scores greater than or equal to this value. Also used to select sources
for \code{update = "binary"}.}
\item{kernel}{One of \code{"window"}, \code{"annual"}, \code{"broad"}
or \code{"narrow"}. The default uses the fitted choice.}
\item{weight}{Weight \eqn{\lambda} of the constrained forecast in
\code{[0, 1]}. At zero only the unrestricted forecast contributes.
Check \code{fit$fallback} before interpreting a default weight as learned.}
\item{update}{Sources for the constrained path. \code{"soft"} integrates
over level sets of its last scores, \code{"binary"} thresholds those
scores and \code{"fixed"} keeps the initial sources.}
\item{persistence}{Logical override. The default \code{NULL} uses the
fitted choice (enabled for older fits). If true, include historical turnover and
allow previous presence to persist without fresh arrivals. If false,
the constrained forecast is local propensity times reach and the
unrestricted forecast is local propensity.}
\item{memory}{Logical. If true, combine detections at the baseline
station with two pseudo-visits at the local environmental propensity.}
}
\details{
For an interval of \eqn{d} years the distance survival function is Gamma
with mean \eqn{d} times the fitted annual scale. Shape is 1 for
\code{window} (exponential), \eqn{d} for \code{annual}, 0.5 for
\code{broad} and 2 for \code{narrow}. The first two therefore agree for
one-year steps. Distances are Euclidean between projected cell centres
in kilometres. Use a local projection with small distance distortion.
The calculation ignores landscape barriers and does not model movement
along routes.

The local environmental propensity is baseline detection prevalence plus
the difference between current suitability and mean baseline suitability
at baseline survey cells, clipped to \code{[0, 1]}. Survey history can
modify this propensity via \code{memory}. With persistence, the retained
fraction is the fitted annual retention coefficient raised to \eqn{d}.
The constrained path also uses the reach score to limit new arrivals.
Each path advances its own scores before mixing. A multi-year interval
performs one update. To propagate through intermediate years, include
those years in both the fitting design and the forecast layers.

Use only scenarios available when issuing a forecast. Observed later
environmental layers support retrospective assessment. Forecasts outside
the surveyed region or under a changed survey protocol require separate
validation.
}
\value{
A list with \code{binary} (one raster layer per year including the
baseline), \code{invadable} (continuous mixed scores for future years),
\code{stats} (cell counts, changes, overlap and centroids),
\code{time_steps}, \code{kernel} and \code{weight}. In \code{stats},
\code{CellChange} compares with the baseline and gains and losses compare
successive maps.
}
\examples{
# A single training year requires a supplied scale and leaves no validation folds.
s <- terra::rast(nrows = 2, ncols = 3, xmin = 500000, xmax = 503000,
                 ymin = 0, ymax = 2000, crs = "EPSG:32631")
terra::values(s) <- c(0.7, 0.5, 0.4, 0.4, 0.6, 0.5)
h <- data.frame(site = letters[1:6], cell = 1:6, year = 2010,
                detected = c(1, 0, 0, 0, 1, 0))
fit <- fit_range_dynamics(h, s, 2010, steps = c(1, 3), rate_km = 1)
stopifnot(fit$fallback)
out <- range_dynamics_series(c(s, s, s), c(2010, 2011, 2014), fit)
out$stats
stopifnot(terra::nlyr(out$invadable) == 2)
}
