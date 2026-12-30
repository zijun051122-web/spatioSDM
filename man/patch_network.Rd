\name{patch_network}
\alias{patch_network}
\alias{patch_pressure}
\alias{patch_habitat}
\title{Construct a directed patch network and a survey-based habitat reference}
\description{
Build links from projected distances or a directed affinity matrix. Apply
them to external source fields as receiver pressure or as donor-limited
transport. Estimate a regularised reference from training surveys.
}
\usage{
patch_network(xy = NULL, scale = NULL, kernel = "dual",
              permeability = NULL, donors = NULL, links = NULL,
              max_distance = Inf, block_size = 256L)

patch_pressure(network, source, mode = c("pressure", "transport"))

patch_habitat(hits, visits = NULL, network = NULL, covariates = NULL,
              penalty = 4, detection = NULL)
}
\arguments{
\item{xy}{Numeric matrix of projected coordinates with two columns, one
row per site. Keep the same site order for all inputs.}
\item{scale}{Positive distance scale in the units of \code{xy}. Omit for
an explicit kernel specification.}
\item{kernel}{One of \code{"dual"}, \code{"exponential"}, \code{"power"}
or a \code{\link{dispersal_kernel_spec}} evaluated at one interval.
For a specification, use coordinates in its distance units.}
\item{permeability}{Optional square matrix in [0, 1]. A zero blocks a route
after normalisation. Rows receive and columns supply.}
\item{donors}{Logical vector indicating eligible sources. All are eligible
by default. Mask unobserved sources for strict spatial holdout.}
\item{links}{Alternative non-negative square affinity matrix with zero
diagonal. Use without \code{xy}, \code{scale}, \code{kernel} or
\code{max_distance}.}
\item{max_distance}{Maximum link length in units of \code{xy}.}
\item{block_size}{Positive integer upper limit on receiver rows per
distance block. The complete graph still needs quadratic storage.}
\item{network}{A \code{patch_network} object. Optional in
\code{patch_habitat}, where it provides a spatial residual correction.}
\item{source}{Non-negative vector or site-by-field matrix.}
\item{mode}{Use relative pressure at each receiver or allocate the
available mass at each donor.}
\item{hits,visits}{Survey matrices as in \code{\link{fit_patch_dynamics}}.
Pass only training observations.}
\item{covariates}{Optional finite numeric site-by-covariate matrix,
including prediction sites. Columns are scaled using surveyed rows only.}
\item{penalty}{Positive ridge penalty for habitat coefficients.}
\item{detection}{Single per-visit detection probability in (0, 1].
When omitted, use one for single visits or a smoothed conditional
redetection fraction over ordered pairs of visits.}
}
\details{
For scaled distance \eqn{x}, the default link affinity is
\eqn{(\exp(-2x)+(1+(\pi x/3)^2)^{-1})/2}. The alternatives are
\eqn{\exp(-x)} and \eqn{(1+x)^{-2}}. Self-links are zero. Let
\eqn{A_{ij}} be the remaining affinity after truncation and donor
masking, and \eqn{B_{ij}} the permeability. Pressure multiplies the
source by the matrix with entries
\eqn{B_{ij} A_{ij}/\max(1,\sum_k A_{ik})}. Transport uses
\eqn{B_{ij} A_{ij}/\max(1,\sum_k A_{kj})}. The latter cannot send
more than the donor supplies. Unsent and blocked mass leaves the system.

Habitat estimation uses the probability of at least one detection per
surveyed interval as effective effort. A ridge logistic fit to smoothed
fractions holds the global intercept fixed. With a graph, the fit adds
0.8 times the pressure of shrunk training residuals. Habitat is clipped
to [0.005, 0.995]. It is a plug-in reference, potentially confounded by
survey design. Recompute it inside each validation split.
}
\value{
\code{patch_network} returns a \code{spatioSDM_network} list with
\code{n}, edge indices \code{from} and \code{to}, pressure \code{weight},
source and receiver scaling factors, matrix caches and \code{diagnostics}.
Diagnostics give incoming pressure for unit sources, effective donor
count, isolation and the fraction transferred from each donor.
The fields \code{coverage} and \code{potential_donors} are the
receiver mass and effective source count before permeability.
These are geometry summaries, not observed sampling probabilities.
\code{patch_pressure} returns a site-by-field matrix, including for a
single source field. \code{patch_habitat} returns \code{habitat},
\code{detection}, the non-spatial \code{baseline} and per-site
\code{surveys}.
}
\examples{
xy <- cbind(c(0, 1, 2), c(0, 0, 1))
net <- patch_network(xy, scale = 1, donors = c(TRUE, TRUE, FALSE))
patch_pressure(net, c(2, 1, 0), "transport")
h <- rbind(c(1, 1), c(0, 1), c(NA, NA))
patch_habitat(h, network = net)$habitat
}
\seealso{\code{\link{fit_patch_dynamics}}, \code{\link{project_patch_community}}}
