\name{fit_arrival}
\alias{fit_arrival}
\alias{predict.spatioSDM_arrival}
\title{Model time to first detection with right censoring}
\usage{
fit_arrival(data, covariates = character(),
  model = c("mixed", "exponential", "static", "annual", "power", "none"),
  annual_mean = 10, shape = 3, penalty = 1, species_penalty = 1)

\method{predict}{spatioSDM_arrival}(object, newdata, horizon, ...)
}
\arguments{
  \item{data}{Data frame with one row per monitoring trajectory. Required
    columns are \code{distance} (finite non-negative km), \code{time}
    (positive whole years to first detection or end of follow-up), and
    \code{event} (1 for detection, 0 for right censoring). Include at
    least one detected and one undetected risk year. An optional
    \code{species} identifier adds regularized species intercepts.}
  \item{covariates}{Names of additional finite numeric predictors.}
  \item{model}{Choice of distance features, described below.}
  \item{annual_mean}{Positive reference mean annual advance in km per year.}
  \item{shape}{Gamma mixing shape greater than one.}
  \item{penalty}{Positive ridge penalty for standardized slopes.}
  \item{species_penalty}{Positive ridge penalty for species intercepts.}
  \item{object}{A fitted \code{spatioSDM_arrival} object.}
  \item{newdata}{Data frame with distance, the chosen covariates, and
    species if used for training. Unseen species receive a zero offset.}
  \item{horizon}{Distinct positive whole years since monitoring began.
    Times beyond the fitted range are extrapolations.}
  \item{...}{Reserved for future use.}
}
\description{
Fit a discrete-time first-detection model. Follow-up is assumed continuous
from year one, with conditionally non-informative censoring. Monitoring
records alone do not separate arrival, establishment and detection.
}
\details{
The conditional detection probability in year \eqn{t} is
\eqn{1-\exp(-\exp(\eta_t))}. The predictor includes an unpenalized
intercept, log year and the selected covariates. Static predictors are
standardized over training trajectories and dynamic terms over training
risk years. The loss is the summed negative log likelihood plus one half
of the weighted sum of squared coefficients. Fitting expands the data
to risk years and uses constrained L-BFGS-B.

Distance features have non-negative coefficients. For distance \eqn{d}
in km, the exponential model uses \eqn{-d}, the power model uses
\eqn{-\log(1+d)} and the none model omits distance effects. Static
adds log one-year \code{mixed_reach} to the exponential model.
Mixed adds log year-\eqn{t} \code{mixed_reach} to static. Annual adds
the log survival of a Gamma distribution with shape \eqn{t} and scale
\code{annual_mean} to the exponential model. Reference values are fixed
basis parameters, not speed estimates. Choose them independently of
evaluation records. Predictions are non-increasing in distance for fixed
other inputs and non-decreasing over time.
}
\value{
\code{fit_arrival} returns an object of class \code{spatioSDM_arrival}
containing coefficients, training standardization, settings, penalized
objective, numbers of trajectories and events, and maximum observed time.
\code{predict} returns a matrix of cumulative first-detection probabilities
with rows matching \code{newdata} and columns in the requested horizon order.
}
\seealso{\code{\link{mixed_reach}}}
\examples{
tr <- data.frame(distance = c(20, 30, 45, 80, 120, 140),
                 time = c(2, 3, 4, 7, 8, 10), event = c(1, 1, 0, 1, 0, 0),
                 species = rep(c("a", "b"), 3))
fit <- fit_arrival(tr, model = "mixed")
predict(fit, data.frame(distance = c(50, 90), species = c("a", "a")),
        horizon = c(5, 10))
}
