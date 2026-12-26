# Independent checks on the risk theorem. All numerical witness laws in
# this file have known parameters. They are not additional field studies.
source("docs/kernel-evaluation.R", encoding="UTF-8")
Q <- function(x,m) exp(-x/m)
H <- function(x,m) (1+2*x/m)*exp(-2*x/m)
risk <- function(a) 5/8+a/2-2*a/(1+2*a)-4*a^2/(1+2*a)^2
drisk <- function(a) .5-2/(1+2*a)^2-8*a/(1+2*a)^3
lo <- 1.03
hi <- 1.04
lower <- risk(lo)+(hi-lo)*drisk(lo)
opt <- uniroot(drisk,c(lo,hi),tol=1e-13)$root
upper <- function(n) (3/8+(sqrt(3/8)+1/sqrt(72))^2)/n+(1+1/sqrt(n))*1e-9
stopifnot(drisk(lo)<0,drisk(hi)>0,lower>.01358,upper(70)<.01298)
for (m in c(.01,.2,.7,1,opt,1.6,5,100)) {
  I <- function(f) integrate(f,0,Inf,rel.tol=1e-11)$value
  v <- (1-m)^2/(1+m)^2
  stopifnot(abs(I(function(x) (Q(x,m)-H(x,1))^2)-risk(m)) < 1e-9,
            abs(I(function(x) (Q(x,m)-Q(x,1))^2)-(m-1)^2/(2*(m+1))) < 1e-9,
            abs(I(function(x) (H(x,m)-H(x,1))^2)-(1+m)*(3*v/4-v^2/8)) < 1e-9)
}
cat("Best exponential scale ratio, risk, certified lower and upper bounds:",
    opt,risk(opt),lower,upper(70),"\n")
# Evaluate the exact integrated excess risk of fitted mixtures on the known law.
# No finite test sample is used to choose a prediction.
trial <- function(n,truth) {
  shape <- if (truth=="gamma") 2 else 1
  z <- .speed_fit(rgamma(n,shape,rate=shape),1/sqrt(n),basis)
  p <- z$par
  rate <- p$shape/(p$relative_mean*z$r)
  v <- rate/(rate+shape)
  cross <- sum(p$weight*(p$relative_mean*z$r*pbeta(v,p$shape+1,shape)+
                pbeta(1-v,shape+1,p$shape)))
  risk <- z$r*mix_law(p)$c0 + if (shape==2) 5/8 else 1/2
  risk <- risk-2*cross
  c(kernel=risk, plug_in=if(shape==2) 5/8+z$r/2-2*z$r/(1+2*z$r)-
    4*z$r^2/(1+2*z$r)^2 else (z$r-1)^2/(2*(z$r+1)))
}
set.seed(317)
for (truth in c("gamma","exponential")) for (n in c(25,70,200)) {
  sims <- replicate(500,trial(n,truth))
  cat(truth, n, "risk vs plug-in and MC standard error:",rowMeans(sims),
      sd(sims[1,])/sqrt(ncol(sims)),"\n")
}
