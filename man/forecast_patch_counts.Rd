\name{forecast_patch_counts}
\alias{forecast_patch_counts}
\alias{forecast_patch_panel}
\title{Predict local counts and calibrate survey forecasts on historical holdouts}
\description{
Project retention and recruitment from repeated censuses. Optionally learn
separate convex combinations of process, history and count forecasts by
forward validation for observed sites and unobserved regions.
}
\usage{
forecast_patch_counts(counts, network, steps = 1L, effort = NULL,
                      coefficients = NULL, penalty = 2,
                      establishment = 1, external = 1,
                      survival_factor = 1, survivors = NULL)

forecast_patch_panel(hits, xy = NULL, steps = 1L, visits = NULL,
                     count = NULL, covariates = NULL, scale = NULL,
                     region = NULL, origins = 3L, penalty = 2)
}
\arguments{
\item{counts}{Non-negative site-by-time matrix including surveyed zeros.
Use \code{NA} for unsurveyed intervals. Each column spans one common time
step. With multiple visits supply the average over all visits, including
non-detections.}
\item{network}{A \code{\link{patch_network}} in the same row order.}
\item{steps}{Positive integer forecast horizon.}
\item{effort}{Integer visit matrix, zero exactly at missing counts.
By default an observed cell represents a single census. The product of
\code{counts} and \code{effort} must give integer observations.}
\item{coefficients}{Optional pair of retention and inflow fractions,
non-negative with sum at most one. The balance is local input.
If omitted, minimise a penalised loss on observed consecutive pairs.}
\item{penalty}{Positive shrinkage parameter. For counts it favours retention
0.25 and inflow 0.15. For a panel it favours equal weights.}
\item{establishment,survival_factor}{Multipliers in [0, 1] on additions
and retention. Supply scalars, site vectors or site-by-forecast matrices.}
\item{external}{Non-negative multiplier of local background additions,
with the same shape choices.}
\item{survivors}{Optional matrix of individually matched counts, one column
per adjacent training pair. Use \code{NA} when linkage is unavailable.
Each link needs two single censuses and cannot exceed either count.
Overrides retention estimation using a half-count correction. Omit when
supplying \code{coefficients}.}
\item{hits,visits}{Training survey matrices as in
\code{\link{fit_patch_dynamics}}. All missing rows request predictions for
unsurveyed sites.}
\item{count}{Optional mean count over positive visits only, required
at every detection when supplied. Use \code{NA} elsewhere.
This convention differs from \code{counts}.}
\item{xy}{Projected numeric coordinates, one row per site. Omit to disable
spatial links.}
\item{covariates}{Optional static numeric site-by-covariate matrix.}
\item{scale}{Positive graph distance scale. By default use twice the
median positive nearest-neighbour distance among training sites in each
split. Links beyond eight scales are truncated.}
\item{region}{Logical site vector for the inner geographic holdout.
The entire training history of these rows is hidden during inner spatial
validation. For an outer holdout, mask all those rows in the input data
before calling. With coordinates and at least five observed sites, the
default inner block is the upper quartile of the longest central axis.}
\item{origins}{Maximum number of recent historical forecast origins.}
}
\details{
For a census, a count is carried forward by binomial thinning and
independent Poisson additions. Mean additions before intervention combine
a local stock reference and graph pressure on density-limited source means.
A single census resets to its observed total. A repeated-survey mean resets
to a Poisson index. Repeated counts need comparable effort and need not
estimate true abundance. The variance conditions on fitted coefficients,
references and input means. Reproduction uses expected donor fields.

The panel refits all components at each historical origin. It estimates
different weights for a per-visit detection, a new detection and a count.
Without internal validation pairs the weights are equal. In the absence
of counts it uses the occupancy filter and historical shrinkage only.
The new-detection score is clipped to the marginal detection probability.
It is zero after known positives and uses the component detection forecasts
after known negatives. Only single-visit pairs calibrate this event.
}
\value{
\code{forecast_patch_counts} returns site-by-step matrices of
\code{expected_count}, \code{variance}, \code{occupancy},
\code{recruitment} (expected additions), \code{colonisation},
\code{persistence} (missing if previous presence was impossible) and
\code{new_since_start}. It includes \code{coefficients}, \code{reference},
\code{training_pairs} and \code{matched_at_risk} when linked.

\code{forecast_patch_panel} returns \code{forecast} with
\code{detection}, \code{new_detection} and optionally \code{expected_count},
each a site-by-step matrix. It includes \code{weights} with target,
zone, component, validation pair count and weight, and the uncombined
\code{components}.
}
\examples{
xy <- cbind(1:4, 0)
g <- patch_network(xy, 1, donors = c(TRUE, TRUE, TRUE, FALSE))
y <- rbind(c(4, 2, 1), c(0, 1, 2), c(1, 0, 1), c(NA, NA, NA))
retained <- rbind(c(2, 1), c(0, 1), c(0, 0), c(NA, NA))
forecast_patch_counts(y, g, 2, survivors = retained)$coefficients
hits <- 1 * (y > 0)
panel <- forecast_patch_panel(hits, xy, 2, count = ifelse(y > 0, y, NA))
panel$forecast$detection
panel$weights
}
\seealso{\code{\link{fit_patch_dynamics}}, \code{\link{survey_alerts}}}
