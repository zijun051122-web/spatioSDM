\name{survey_alerts}
\alias{survey_alerts}
\title{Allocate a fixed number of visits among candidate survey sites}
\description{
Rank eligible finite detection scores. Split remaining visits evenly
among tied scores at the budget boundary.
}
\usage{
survey_alerts(score, budget, eligible = NULL)
}
\arguments{
\item{score}{Numeric vector of forecasts in [0, 1]. NA is excluded.}
\item{budget}{Nonnegative whole number of visits, no larger than the
number of eligible sites with finite scores.}
\item{eligible}{Optional logical vector matching \code{score}. Exclude
known detections when targeting transitions at previously visited sites.
Use no future or hidden baseline information when defining eligibility.}
}
\value{
Numeric vector of inclusion probabilities in input order summing to the
budget. A tied group receives the marginal probabilities of sampling
uniformly without replacement to fill the remaining slots. These
probabilities can be used to compute expected hits. They do not specify
a realized sample. Each visit is charged one slot regardless of area
or travel distance.
}
\examples{
survey_alerts(c(.8, .5, .5, .2, NA), 2)
survey_alerts(c(.8, .5, .5, .2), 1, c(FALSE, TRUE, TRUE, TRUE))
}
