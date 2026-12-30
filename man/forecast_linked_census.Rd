\name{forecast_linked_census}
\alias{forecast_linked_census}
\title{Forecast retention and additions from linked censuses of unequal duration}
\description{
Fit a constant loss hazard from individual matches and a separate rate
of new entries from repeated counts. Forecast marginal counts and
occupancy with a persistent gamma-distributed site effect.
}
\usage{
forecast_linked_census(counts, survivors, network, elapsed = 1,
                       intervals = 1, weights = NULL, precision = 3,
                       penalty = 2, establishment = 1, mortality = 1,
                       initial = c("equilibrium", "empirical"),
                       proximity = .5, group_size = 1)
}
\arguments{
\item{counts}{Numeric site-by-census matrix with at least two columns.
Supply complete non-negative integer rows including zeros, or fully
missing rows for withheld sites. Keep the same site order throughout.}
\item{survivors}{Site-by-transition matrix of non-negative integer matches,
one fewer column than \code{counts}. Each value must be no larger than
either adjacent count. Withheld rows must be entirely missing.}
\item{network}{A \code{\link{patch_network}}. Use a training donor mask
for a strict geographic holdout.}
\item{elapsed}{Positive historical durations. Use a scalar, a vector
with one entry per transition, or a matrix shaped like \code{survivors}.}
\item{intervals}{Positive prospective durations in the same units.
Use a vector with one entry per future interval or a matrix with one row
per site and one column per interval. These are incremental durations.}
\item{weights}{Optional three non-negative fractions summing to one for
background, local production and immigration, in this order. If omitted,
estimate by penalised least squares with a positive background floor.}
\item{precision}{Positive shape and rate of the mean-one gamma prior
for the site multiplier.}
\item{penalty}{Positive regularisation of the local and inflow fractions
towards one third each.}
\item{establishment}{Multiplier in [0, 1] of the entry rate.
Supply a scalar, a site vector or a site-by-forecast matrix.}
\item{mortality}{Non-negative multiplier of the loss hazard applying to
residents and entrants. Same shape choices as \code{establishment}.}
\item{initial}{At unobserved sites use a conditional equilibrium count
or a mixture of observed terminal cohorts and their fitted site effects.
The empirical option requires a network excluding unobserved donors.}
\item{proximity}{Fraction in [0, 1] of incoming pressure used to weight
the empirical mixture. Remaining mass is shared across all observed sites.}
\item{group_size}{Mean number entering together per Poisson event, at
least one. Use \code{"estimate"} to match the number of historical
site-intervals with at least one addition. The default is one.}
}
\details{
The probability of retention over duration \eqn{d} is
\eqn{s=\exp(-h d)}. The loss hazard \eqn{h} solves a binomial score with
half a retained and half a lost record at the median training duration.
An entry intensity \eqn{r} gives expected surviving entries
\eqn{r(1-s)/h}, with limit \eqn{rd} for zero hazard. Rates combine
background input and saturating local and neighbouring stocks from
the preceding wave. The graph operates on predicted means. For
asynchronous surveys it describes exchange between survey rounds.
By default unknown sites start from an equilibrium stock conditional
on the site effect and estimated reference pressure. This assumption can
overstate abundance and occupancy in a heterogeneous landscape. The
empirical option instead advances each possible initial cohort using the
target's durations, intervention and inflow, then averages the conditional
predictions. Its variance includes between-cohort differences.

Conditional on each site multiplier, the default count is a sum of binomial
survivors and a Poisson stock of entrants. The multiplier is integrated
over all future steps, including the conditioning on previous absence.
With a group mean \eqn{m>1}, entries arrive as positive geometric batches at
one m-th of the individual rate. Each member experiences independent
attrition. The count mean is unchanged, the variance increases, and
occupancy can decrease. The zero probability is integrated over entry
times within each interval. The algorithm tracks all prior intervals,
so the time cost is quadratic in the number of steps for grouped entry.

Group calibration uses the mean-one gamma prior for historical entry
probabilities. It returns one if no additions were observed or there were
at least as many positive intervals as expected under singleton entry.
Site effects retain their original singleton working distribution.
This is a plug-in forecasting rule, not a posterior fit of a compound
Poisson model.
The variance omits uncertainty in fitted coefficients and graph choice.
Interpret a match as staying in the measured class. Changes in size,
taxonomic identification, coverage or record linkage may affect both
retention and additions. Use comparable census units and complete links.
}
\value{
A list of site-by-interval matrices for \code{retained} from the preceding
census, \code{recruitment} still present at the next census,
\code{expected_count}, \code{variance}, \code{occupancy},
\code{colonisation}, \code{persistence} (missing after certain absence)
and \code{new_since_start}. Also includes \code{hazard},
\code{baseline_rate}, \code{group_size}, \code{weights}, and sitewise \code{effect} shape
and rate parameters. These are missing at empirical mixture sites, which
have no single site effect. \code{initial} records the initialisation used.
}
\examples{
g <- patch_network(cbind(0:2, 0), 1, donors = c(TRUE, TRUE, FALSE))
y <- rbind(c(7, 5), c(0, 2), c(NA, NA))
s <- matrix(c(4, 0, NA_real_), 3)
fit <- forecast_linked_census(y, s, g, elapsed = 5, intervals = c(4, 6))
fit$expected_count
stopifnot(isTRUE(all.equal(fit$retained + fit$recruitment, fit$expected_count)))
}
\seealso{\code{\link{forecast_patch_counts}}, \code{\link{fit_patch_dynamics}}}
