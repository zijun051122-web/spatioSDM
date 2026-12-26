\name{fit_speed_kernel}
\alias{fit_speed_kernel}
\title{Fit a mean-preserving mixture of persistent dispersal speeds}
\usage{
fit_speed_kernel(distance, elapsed_years = 1, penalty = NULL)
}
\arguments{
\item{distance}{A vector of observed non-negative, finite advance distances
in km, including at least one positive value. Zero is a recorded distance,
not an indicator for a missing outcome.}
\item{elapsed_years}{Positive whole years, either one value or one per record.}
\item{penalty}{Non-negative coefficient on integrated squared survival
difference from the equal-mean exponential. The default is one divided
by the square root of the number of training records.}
}
\description{
Estimate the distribution of observed distance divided by observation time.
The mean is fixed to the sample mean of those speeds. A speed persists
throughout a prediction window, so its distance scales linearly with time.
}
\details{
The basis includes Erlang distributions of shapes 1, 2, 4, 8 and 16.
For each shape, a component at the reference mean and balanced pairs of
slower (1/8, 1/4 or 1/2) and faster (2, 4 or 8) relative means all have
the same overall mean. Non-negative weights summing to one minimize
penalized continuous ranked probability score (CRPS) over these vertices.
The single exponential is included. Scores on training records do not
guarantee performance at new sites or times.

This model assumes a sample representative of the target speed distribution.
It does not adjust for missed events, censoring or distance-dependent
observation effort. A one-event sample can be analysed at unit horizon.
Yearly extrapolation requires separate justification. The continuous
mixture does not estimate an atom at zero. Each raster step uses its
own marginal kernel. No speed posterior is tracked between steps.
Independent annual convolution is unsupported.
}
\value{
A \code{dispersal_kernel_spec} object with kernel \code{"speed-mixture"},
\code{annual_mean}, component \code{parameters} (shape, relative mean and
weight), annual summary and \code{fit}. The latter includes training size,
penalty, training CRPS, equal-mean exponential CRPS, integrated squared
survival separation (all scores in km per year), and a dimensionless
optimality gap for the objective divided by mean speed times one plus
the penalty. Use the returned object directly in projection functions.
}
\seealso{\code{\link{kernel_survival}}, \code{\link{multi_year_kernel}},
\code{\link{dispersal_series}}, \code{\link{dispersal_frontier}}}
\examples{
s <- fit_speed_kernel(c(0, 0.6, 1.2, 1.4, 2.2, 5.7), elapsed_years = 2)
s$annual_mean
s$fit
kernel_survival(c(1, 2, 5), s, elapsed_years = 3)
}
