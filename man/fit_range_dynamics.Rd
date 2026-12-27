\name{fit_range_dynamics}
\alias{fit_range_dynamics}
\title{Select a spatial range constraint by forward validation of survey histories}
\description{
Estimate annual turnover and an apparent spread scale from one species'
survey history. Compare spatial reach functions and estimate the weight of
the spatial constraint on held-out visits within the training period.
The target is detection under comparable survey effort. Latent occupancy and
imperfect detection are not separately estimated.
}
\usage{
fit_range_dynamics(history, env, baseline_year, steps, method = "maxnet",
                   fit_args = list(), folds = 3L, levels = 8L, rate_km = NULL,
                   retention = c("on", "auto", "off"))
}
\arguments{
\item{history}{Data frame with complete columns \code{site} (fixed station
identifier), \code{cell} (one-based cell index in \code{env}), \code{year}
(whole years) and numeric \code{detected} (1 for detection or 0 for a
surveyed non-detection). Supply at most one record per station and year.
Omit missed visits. A station must stay in the same grid cell.}
\item{env}{A projected \code{terra::SpatRaster} of environmental predictors
with known linear units and complete data at the survey cells. The same
predictor layers are used at all training origins. Use predictors available
at those origins when interpreting the exercise as forecasting.}
\item{baseline_year}{Last year allowed in \code{history}, included in the
fit. Later records cause an error. The baseline must include detections and
non-detections in distinct cells.}
\item{steps}{Positive whole-year intervals between successive maps. For
example, \code{c(2, 1)} requests predictions two and three years after
the baseline.}
\item{method}{Backend for \code{\link{fit_sdm}} in training folds. One of
\code{"maxnet"}, \code{"glm"}, \code{"gam"}, \code{"gbm"} or
\code{"randomForest"}.}
\item{fit_args}{Named options for \code{\link{fit_sdm}}. The arguments
\code{occ}, \code{bg}, \code{env}, \code{method} and \code{absence}
are reserved. At each origin, detections supply occurrence cells and
surveyed non-detections supply background cells.}
\item{folds}{Positive integer maximum number of training origins to attempt.}
\item{levels}{Positive integer number of probability levels for numerical
integration over possible source sets.}
\item{rate_km}{Optional positive annual scale in kilometres per year for
the final baseline state. Each validation fold still estimates its own scale
using only observations through its origin.}
\item{retention}{Use the historical turnover and resident terms
(\code{"on"}), compare both modes on the same internal folds
(\code{"auto"}), or use only the current propensity and spatial
reach (\code{"off"}). The local survey history is used in all modes.}
}
\details{
When several stations share a cell in a year, the first station in character
radix order represents that cell for turnover and baseline status. Adjacent-year
transitions require matching station identifiers. The default annual scale is
the mean positive distance from newly detected cells to the nearest detection
cell in the previous year, using same-station changes from zero to one.
Supply \code{rate_km} if this scale cannot be estimated. The scale depends on
station spacing and detection effort. It does not measure individual movement.

Annual gain and loss estimates divide the respective number of changes
plus 0.5 by the number of eligible transitions plus 1. The annual retention
coefficient is \eqn{\max(0,1-\mathrm{gain}-\mathrm{loss})}. It is zero
when there are no adjacent-year transitions.

Validation prefers the requested sequence of lags, most recent eligible
origins first. If necessary, a multi-step request can use a sequence of
annual intervals or its first interval alone. All requests allow a final
one-year alternative. An origin is used at most once. Each origin needs an
earlier survey year, at least two cells in each detection class and at
least one revisited station per target year. Records after each origin
are held out from that fold's fit
and later steps use the preceding predictions. Check \code{folds} for the
actual origin and target years. These are same-site forecasts and do not
establish transferability to new regions.

For each kernel, the fitted weight \eqn{\lambda} in \eqn{[0,1]} minimizes
the squared prediction error of a convex mixture of unrestricted and
spatially constrained forecasts. Visits have equal weight within each
target year, steps have equal weight within an origin and origins have
equal weight. If \eqn{a} is the unrestricted prediction minus the outcome
and \eqn{d} is the constrained minus the unrestricted prediction,
the optimum is \eqn{-E[ad]/E[d^2]} clipped to \eqn{[0,1]}, using these
weighted empirical averages. For zero denominator the weight is zero.
A zero weight retains only the unrestricted forecast.
Ties follow the order \code{window}, \code{annual}, \code{broad},
\code{narrow}. The scores are for model selection. Reserve later surveys
for independent assessment.

With \code{retention = "auto"}, each kernel and retention combination
gets its own fitted weight. The two modes share each fold's habitat fit.
Ties between modes favour retention. Additional choices may increase
selection uncertainty when few surveys are available. The fallback for
automatic selection uses retention.

Failed folds, including a change of backend or a missing fold-specific
scale, are skipped. With no successful folds, the default is
\code{window} with weight 0.5 and missing validation error. This fallback
does not repair invalid baseline data or a missing final scale.
}
\value{
A \code{range_dynamics} list with baseline \code{state}, \code{grid},
\code{baseline_year}, \code{steps}, \code{levels}, \code{method},
\code{selected} kernel, \code{weight}, requested \code{retention},
logical \code{persistence} used by default, candidate \code{scores},
per-origin and per-step \code{folds}, error messages in \code{skipped}
and a logical \code{fallback}. Supply the final suitability maps separately
to \code{\link{range_dynamics_series}}.
}
\examples{
e <- terra::rast(nrows = 3, ncols = 4, xmin = 500000, xmax = 504000,
                 ymin = 0, ymax = 3000, crs = "EPSG:32631")
terra::values(e) <- seq(0.1, 0.9, length.out = 12)
names(e) <- "habitat"
h <- expand.grid(cell = 1:12, year = 2000:2007)
h$site <- paste0("station", h$cell)
h$detected <- as.integer((h$cell + h$year) \%\% 4 < 2)
fit <- fit_range_dynamics(h, e, 2007, steps = c(2, 1), method = "glm")
fit$scores
stopifnot(!fit$fallback, all(fit$folds$year <= 2007))
}
