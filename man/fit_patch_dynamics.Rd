\name{fit_patch_dynamics}
\alias{fit_patch_dynamics}
\alias{predict.spatioSDM_patch}
\title{Filter patch occupancy and forecast establishment and persistence}
\description{
Fit a finite grid of occupancy filters to one species. Forecast with
time-varying scenarios without substituting future survey labels.
}
\usage{
fit_patch_dynamics(hits, network, visits = NULL, count = NULL,
                   habitat = 0.5, establishment = 1, external = 1,
                   detection = NULL, survival = c(0, .25, .55, .8, .95),
                   dispersal = c(0, .35, .7), strength = 3,
                   growth = 1.5, founder = .5, source_prior = NULL)

\method{predict}{spatioSDM_patch}(object, steps = 1L, habitat = object$habitat,
        visits = 1, establishment = object$establishment,
        external = object$external, survival_factor = 1,
        capacity = 1, reference_visits = 1, ...)
}
\arguments{
\item{hits}{Numeric matrix of successful visits. Rows are sites and
columns are consecutive equal time steps. Use zero for surveyed
non-detections and \code{NA} for unsurveyed intervals. Include gaps as
columns. Keep sites in network order.}
\item{network}{A \code{\link{patch_network}} with one node per row.}
\item{visits}{For fitting, a matching matrix of integer visits with 0 or
\code{NA} exactly at unsurveyed cells. If omitted, one visit per observed
cell. For prediction, a positive integer field of planned visits.
Surveys within one time step share a closed occupancy state.}
\item{count}{Optional matrix of mean recorded counts on positive visits.
Supply values at least one or \code{NA}. All cells without a detection must
be \code{NA}.}
\item{habitat}{Reference occupancy field in [0, 1]. May come from
\code{\link{patch_habitat}}.}
\item{establishment}{Multiplier in [0, 1] on the establishment intensity.
Zero prevents new arrivals from establishing.}
\item{external}{Non-negative multiplier of background propagule pressure.}
\item{detection}{Unique grid of conditional per-visit probabilities in
(0, 1]. By default use one for single visits and the grid
0.05, 0.15, 0.3, 0.5, 0.7, 0.85, 0.95, 1 for repeat visits.}
\item{survival}{Unique grid of local patch survival probabilities in [0, 1).
This is patch carryover, not individual survival.}
\item{dispersal}{Unique grid of pressure shares in [0, 1] supplied by
the directed graph. The remaining share is background pressure.}
\item{strength}{Positive weight of habitat relative to surveyed intervals.}
\item{growth}{Beverton-Holt growth factor at least one for the excess
positive count above one.}
\item{founder}{Fraction in [0, 1] of reference excess assigned to new
colonists.}
\item{source_prior}{Optional non-negative weight in effective donor
units. The default \code{NULL} leaves unsupported graph pressure at zero.
Zero supplies the unmonitored fraction from \code{external}. Positive
values also shrink observed source pressure towards that reference.
Use only when weak coverage reflects sparse sampling.}
\item{object}{A fitted \code{spatioSDM_patch} object.}
\item{steps}{Positive integer number of forward steps.}
\item{survival_factor}{Field in [0, 1] multiplying survival. It leaves the
same-step establishment rate on an empty site unchanged.}
\item{capacity}{Non-negative multiplier of the conditional count excess.}
\item{reference_visits}{Positive integer or site vector. Number of
hypothetical visits at the origin for \code{new_detection}.}
\item{...}{Reserved. Additional arguments cause an error.}
}
\details{
A field may be scalar, a vector with one value per site or a site-by-time
matrix for the specified training or forecasting period. Forecast habitat,
establishment and external input default to the last training values.

Within a component, \eqn{q} is the previous probability of occupancy,
\eqn{s} the scenario-adjusted survival probability, \eqn{s_0} its fitted
value and \eqn{\pi} a smoothed reference. Given pressure \eqn{F} and
establishment factor \eqn{E}, an empty site becomes occupied with probability
\eqn{c=1-\exp[-F E \log((1-s_0\pi)/(1-\pi))]}. The next probability is
\eqn{sq+(1-sq)c}. This allows recolonisation after loss. Successful
surveys imply occupancy. A zero has likelihood
\eqn{1-q+q(1-p)^v} for detection probability \eqn{p} and \eqn{v} visits.
Unvisited cells skip the update. Mixture weights are normalised plug-in
survey likelihood scores over the grid. Estimated habitat and count
references use training data only. They must be refitted within each fold.
Without repeated visits, the default target is apparent occupancy.
Positive counts supply a smoothed index of source strength. The observation
model assumes no false positives and independent visits given occupancy.

With a numeric \code{source_prior} of \eqn{k}, let \eqn{C_0} and
\eqn{n} be the network's pre-barrier coverage and effective donor count,
and let \eqn{C} be incoming mass after permeability. A graph pressure
\eqn{F} relative to its reference occupancy is replaced by
\eqn{a F + [1-C_0+(1-a)C]X}, where \eqn{X} is external pressure and
\eqn{a=n/(n+k)} (zero if no donors). This does not compensate mass
removed by permeability. True isolation, an explicitly forbidden donor
or a biological distance cut-off cannot be distinguished from poor
survey coverage by geometry alone. Retain the default for closed systems.
}
\value{
A fit holds the terminal \code{occupancy}, \code{state}, weighted
\code{grid}, last scenario fields, \code{observation} convention,
\code{site} names and \code{counts} flag.

Prediction returns site-by-step matrices. \code{occupancy} is the marginal
occupied probability and \code{detection} the probability of at least one
detection in the planned visits. \code{colonisation} and \code{persistence}
condition on absence and presence in the preceding interval. When that
event is impossible, the corresponding mean intervention probability is
reported. \code{gain} and \code{loss} are one-step joint transitions.
\code{new_since_start} is absent at origin and occupied at the endpoint.
\code{new_detection} is negative on a hypothetical independent origin
survey and positive at the endpoint. For an observed negative baseline use
\code{detection} directly. \code{pressure} gives mean propagule pressure.
\code{occupancy_sd} measures only between-component spread.

With counts, \code{abundance_index} averages occupancy times conditional
positive mean. \code{expected_count} additionally multiplies each component
by per-visit detection and is for a single visit.
}
\examples{
xy <- cbind(0:2, 0)
g <- patch_network(xy, 1, donors = c(TRUE, TRUE, FALSE))
h <- rbind(c(1, 2, 1), c(0, 1, 0), c(NA, NA, NA))
v <- 2 * (!is.na(h))
env <- patch_habitat(h, v, g)
fit <- fit_patch_dynamics(h, g, v, habitat = env$habitat)
p <- predict(fit, steps = 2, visits = 2)
p$colonisation
p$persistence
predict(fit, establishment = 0)$gain
}
\seealso{\code{\link{forecast_patch_counts}}, \code{\link{forecast_patch_panel}}}
