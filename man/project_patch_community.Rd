\name{project_patch_community}
\alias{project_patch_community}
\alias{sample_patch_surveys}
\title{Project a stage-structured patch community and generate repeated surveys}
\description{
Propagate a seed or propagule bank, juveniles and adults under competition
and changing conditions. Generate closed repeated visits from a specified
count intensity.
}
\usage{
project_patch_community(network, adults, steps, juveniles = 0, bank = 0,
                        habitat = 1, competition = NULL, capacity = 10,
                        fecundity = 1, dispersal = .3, germination = .5,
                        dormancy = .5, establishment = .5,
                        maturation = .5, juvenile_survival = .7,
                        adult_survival = .8, external = 0,
                        mode = c("transport", "pressure"))

sample_patch_surveys(intensity, visits = 1, detection = 1)
}
\arguments{
\item{network}{One \code{\link{patch_network}} or a list of one per species.}
\item{adults}{Non-negative site-by-species matrix of starting adult numbers
or intensities. Ordering must agree with the networks and species inputs.}
\item{steps}{Positive integer number of projection intervals.}
\item{juveniles,bank}{Initial non-negative juvenile and dormant stocks.
Use scalars, species vectors or matrices shaped like \code{adults}.}
\item{habitat}{Suitability multiplier on recruitment in [0, 1].}
\item{competition}{Non-negative species-by-species matrix. Entry \eqn{i,j}
gives the crowding effect of species \eqn{j} on establishment of
species \eqn{i}. Defaults to the identity.}
\item{capacity}{Non-negative density scale for recruitment. Zero blocks
all new recruits at that site.}
\item{fecundity}{Non-negative propagules per adult.}
\item{dispersal}{Fraction of propagules exported.}
\item{germination}{Fraction of the propagule pool germinating.}
\item{dormancy}{Fraction of non-germinating propagules retained in the bank.}
\item{establishment}{Probability of establishment after germination under
full suitability without crowding.}
\item{maturation}{Fraction of surviving juveniles joining adults.}
\item{juvenile_survival,adult_survival}{Stage-specific survival probabilities.}
\item{external}{Non-negative arrivals originating outside the network.}
\item{mode}{By default allocate donor mass by conservative transport.
Use \code{"pressure"} for a receiver-weighted intensity scenario.}
\item{intensity}{Non-negative site-by-time matrix of Poisson means.}
\item{visits,detection}{Non-negative integer visits and per-visit probability
of detection given presence. Supply scalars, site vectors or matrices with
the dimensions of \code{intensity}.}
}
\details{
Apart from initial states, the competition matrix and the network, fields
may be scalars, species vectors, site-by-species matrices or
site-by-species-by-time arrays. Fractions and probabilities lie in [0, 1].
Propagules produced this step and the existing bank are available to
germinate together. Recruitment is reduced by the factor
\eqn{K/(K+C)}, with capacity \eqn{K} and weighted crowding \eqn{C}
from the previous adults and juveniles. New recruits cannot mature until
a later step. Parameters describe a scenario supplied by the caller.

The survey generator draws one Poisson count per site and interval, held
fixed over all visits. Given presence each successful visit records that
full count. Set the random seed before simulation for reproducibility.
}
\value{
The projection returns site-by-species-by-step arrays of \code{emigrants},
\code{arrival} (incoming and external), \code{bank}, \code{recruits},
\code{establishment} (probability of at least one recruit under a
Poisson interpretation), \code{juveniles} and \code{adults}.

The generator returns matrices of latent \code{abundance},
\code{occupancy}, survey \code{hits}, positive \code{count} and
\code{visits}. Unsurveyed cells have missing hits and count.
}
\examples{
g <- patch_network(cbind(1:3, 0), 1)
adults <- cbind(oak = c(10, 0, 0), pine = c(0, 5, 0))
a <- project_patch_community(g, adults, steps = 3,
  competition = matrix(c(1, .2, .5, 1), 2))
set.seed(17)
obs <- sample_patch_surveys(a$adults[, 1, ], visits = 3, detection = .6)
obs$hits
}
\seealso{\code{\link{patch_pressure}}, \code{\link{fit_patch_dynamics}}}
