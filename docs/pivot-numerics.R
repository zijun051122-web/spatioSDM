# Rscript --vanilla docs/pivot-numerics.R  (from package root).
# Fixed examples only. Do not read observations, score tables or external files.
local({
  for (f in c("arrival","speed_kernel","transfer_kernel","transport_kernel",
              "shoulder_kernel","stable_kernel","pivot_kernel"))
    source(file.path("R", paste0(f, ".R")), local = TRUE)
  quad <- function(f, a, b) {
    if (a == b) return(0)
    integrate(f, a, b, abs.tol = 2e-13, rel.tol = 1e-11)$value
  }
  by_parts <- function(f, grid) {
    vapply(seq_len(length(grid)-1L), function(i) quad(f, grid[i], grid[i+1]), 0)
  }
  check <- function(y) {
    x <- sort(y[y > 0] / mean(y[y > 0]))
    n <- length(x)
    h <- .pivot_basis()
    s <- .pivot_signal(list(center = x), h)
    sn <- function(z) pmax(0, 1-z/n)^(n-1)
    residual <- function(z) 1 - findInterval(z, x)/n - sn(z)
    # Exchangeability, including the joint survivor of two distinct points.
    variance <- function(z) sn(z)/n + (1-1/n)*sn(2*z) - sn(z)^2
    noise <- sum(by_parts(variance, c(0,n/2,n)))
    grid <- sort(unique(c(0,x,n,h$q)))
    energy <- sum(by_parts(function(z) residual(z)^2, grid))
    # Integrate the conditional survivor against the residual, without J or M.
    Sj <- function(z,j) pmin(1,pmax(0, (exp(-z) - (1-h$u[j+1]))/h$b[j]))
    Tref <- vapply(seq_along(h$b), function(j)
      sum(by_parts(function(z) residual(z)*Sj(z,j),grid)), 0)
    fit <- fit_pivot_kernel(y)
    w <- fit$parameters$weights
    p <- mean(y > 0)
    delta <- function(z) {
      Reduce("+", lapply(seq_along(w),function(j) w[j]*Sj(z,j))) - exp(-z)
    }
    # Difference of integrated squared survivors and the partial-area extrema.
    change <- sum(by_parts(function(z) delta(z)*(delta(z)+2*exp(-z)),h$q))
    base <- c(0,cumsum(by_parts(delta,h$q)))
    extrema <- unlist(lapply(seq_along(w), function(i) {
      partial <- function(z) base[i]+quad(delta,h$q[i],z)
      interval <- c(h$q[i], min(45,h$q[i+1]))
      c(base[i], optimize(partial,interval,tol=1e-10)$objective,
        optimize(partial,interval,maximum=TRUE,tol=1e-10)$objective)
    }))
    # Last interval has constant density ratio. Include its limit at infinity.
    bounds <- range(c(extrema,0))*2-p*change
    lohi <- pivot_crps(fit,0)[1,c("lower","upper")]
    c(n=n, trust=fit$fit$trust, noise=abs(noise-s$noise), energy=abs(energy-s$energy),
      T=max(abs(Tref-s$T)), area=abs(tail(base,1)), harm=abs(bounds[1]+fit$fit$harm),
      extrema=max(abs(bounds-as.numeric(lohi)/mean(y))))
  }
  z <- do.call(rbind,lapply(list(c(.2,.5,1.3), rep(1,7), c(rep(0,30),rep(2,20)),
                                c(rep(.001,18),100), c(0,1:40)),check))
  print(z,digits=4)
  stopifnot(max(z[,-(1:2)]) < 2e-9, any(z[,"trust"]>0))
})
