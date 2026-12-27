\name{survey_turnover}
\alias{survey_turnover}
\title{Rank new detections using historical survey pairs}
\description{
Estimate a score for the change from non-detection to detection using
past survey pairs, with separate denominators for surveyed and hidden regions.
}
\usage{
survey_turnover(suitability, year, lag, history, rate_km, cells,
                unknown = TRUE)
}
\arguments{
\item{suitability}{A single projected baseline SpatRaster. Values at baseline
stations and targets must be finite and between zero and one.}
\item{year}{Baseline year, a whole number.}
\item{lag}{Positive whole number of years from baseline to the target.}
\item{history}{Survey history as in \code{\link{survey_diffusion}}.
The baseline must have both detections and surveyed non-detections.}
\item{rate_km}{Positive annual distance scale in kilometres.}
\item{cells}{Vector of raster cell numbers for the target region.}
\item{unknown}{Use all training pairs for a target region excluded from
the entire history. Set to FALSE for baseline stations, conditioning on
non-detection at the start of each training pair.}
}
\details{
This exploratory ranking uses only baseline stations. Pair surveys at
the same site separated by the requested lag. If necessary, take the
nearest available positive lag with eligible pairs, preferring shorter
lags in a tie. A cell-year is represented by its first site in radix
order, and a replacement station cannot supply another station's history.

For a hidden region, count the fraction of all pairs that changed from
zero to one at each station. For surveyed targets the denominator counts
pairs starting at zero. Only apply these latter rankings to targets
initially undetected. Each neighbouring station contributes one fraction,
weighted by the kernel at the requested distance scale. Add one prior
observation at the pooled fraction smoothed by half a success and half
a failure. Exclude the target from the neighbours and combine local
transition counts with two observations at this smoothed estimate.
Use \code{\link{survey_alerts}} to allocate visits. Scores rank
observed changes under the survey protocol and can reflect imperfect
detection. They do not estimate individual dispersal or true colonisation.
}
\value{
A list with the training \code{lag} actually used, total eligible
\code{pairs}, the number of contributing \code{sources}, and two
vectors of scores in target order, \code{dual} and \code{window}.
With no eligible pairs the lag is NA, both counts are zero and all
scores are 0.5 (an uninformative tie).
}
\examples{
g <- terra::rast(nrows = 1, ncols = 4, xmin = 0, xmax = 4000,
                 ymin = 0, ymax = 1000, crs = "EPSG:3857")
terra::values(g) <- c(.6, .4, .3, .4)
h <- data.frame(site = c("a", "b", "a", "b"), cell = c(1, 2, 1, 2),
                year = c(2010, 2010, 2011, 2011), detected = c(0, 0, 1, 0))
s <- survey_turnover(g, 2011, 1, h, 1, 3:4)
survey_alerts(s$dual, 1)
}
