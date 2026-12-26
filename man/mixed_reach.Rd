\name{mixed_reach}
\alias{mixed_reach}
\title{Cumulative reach with persistent differences in annual speed}
\usage{
mixed_reach(distance, elapsed_years, annual_mean, shape)
}
\arguments{
  \item{distance}{Non-negative distances in km. Missing values are preserved.}
  \item{elapsed_years}{A positive whole number of years, or one per distance.}
  \item{annual_mean}{Positive finite mean advance in km per year.}
  \item{shape}{Finite shape of the Gamma mixing law, greater than one.
    A finite variance requires a value greater than two.}
}
\description{
Compute the survival probability of an accumulated non-negative advance
budget with a single latent speed shared across years within a trajectory.
}
\details{
Let \eqn{k} be \code{shape}, \eqn{r} be \code{annual_mean} and
\eqn{b=(k-1)r}. Draw a rate from a Gamma distribution with shape \eqn{k}
and rate \eqn{b}. Conditional on that rate, annual advances are independent
exponentials with the drawn rate. The mean cumulative advance after \eqn{n}
years is \eqn{nr}. Its distribution divided by \eqn{b} is beta prime
with parameters \eqn{n,k}. For \eqn{k>2}, its squared coefficient of
variation is \eqn{1/n+(1+1/n)/(k-2)}.

The distance is a scalar advance budget. Estimating establishment or
detection probabilities requires additional assumptions. The function
does not change the raster kernel or the binary threshold model.
}
\value{A numeric vector of reach probabilities, one per distance.}
\seealso{\code{\link{fit_arrival}}, \code{\link{multi_year_kernel}}}
\examples{
mixed_reach(c(0, 20, 100, 200), 10, annual_mean = 10, shape = 3)
mixed_reach(rep(100, 3), c(1, 10, 20), annual_mean = 10, shape = 3)
}
