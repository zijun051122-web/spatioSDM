# A rank neighbourhood is scale invariant. Tied distances share a common
# neighbourhood even when the observational weights differ.
.local_width <- function(x,multiplier) {
  n <- length(x)
  k <- ceiling(sqrt(n))
  z <- sort(x)
  j <- rank(x,ties.method="average")
  delta <- z[pmin(n,ceiling(j)+k)]-z[pmax(1,floor(j)-k)]
  pmin(.9,pmax(.02,multiplier*delta/(2*x)))
}

# Local uniform intervals may overlap in any order. The survival at t is
# sum w ((hi-t)_+ - (lo-t)_+) / (hi-lo). Reverse sums avoid accumulating
# residual slopes from short intervals beyond their upper endpoints.
.local_piecewise <- function(x,w,h) {
  lo <- (1-h)*x
  hi <- (1+h)*x
  u <- sort(unique(c(0,lo,hi)))
  rate <- w/(hi-lo)
  ramp <- function(end) {
    i <- order(end)
    j <- findInterval(u,end[i])+1L
    suffix <- function(z) c(rev(cumsum(rev(z[i]))),0)[j]
    suffix(rate*end)-u*suffix(rate)
  }
  v <- ramp(hi)-ramp(lo)
  v[1] <- 1
  v <- cummin(pmin(1,pmax(0,v)))
  v[length(v)] <- 0
  dx <- diff(u)
  a <- v[-length(v)]
  b <- v[-1]
  area <- c(0,cumsum(dx*(a+b)/2))
  if (!is.finite(area[length(area)]) || abs(area[length(area)]-1)>1e-7)
    stop("Local mixture outside numerical precision.")
  area[length(area)] <- 1
  list(knots=u,survival=v,area=area,slope=c(diff(v)/dx,0),
       c0=sum(dx*(a^2+a*b+b^2))/3,second=sum(w*x^2*(1+h^2/3)))
}

#' Estimate a mean-preserving kernel with locally varying positive widths
#' @export
fit_local_kernel <- function(distance,elapsed_years=1,group=NULL,year=NULL,
                             recent=!is.null(year),power=1) {
  .fit_transfer(distance,elapsed_years,group,year,recent,power,TRUE,TRUE)
}
