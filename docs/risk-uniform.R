# Uniform comparison to all unit-mean Gamma shapes. Supplementary analysis.
source("docs/risk-ladybird/prepare.R",encoding="UTF-8")
source("docs/risk-time.R",encoding="UTF-8")
uniform_gamma <- function(f,y,intervals=128L,alpha=.05/4) {
  p <- f$parameters$positive
  r <- f$annual_mean
  z <- y*p/r
  n <- length(y)
  s <- transport_crps(f,y)
  # Split by c(k) = integral S_k^2, monotone from 0 to 1.
  cut <- (1:(intervals-1L))/intervals
  k <- c(0,vapply(cut,function(v) exp(uniroot(function(l)
        .transfer_gc(exp(l))-v,c(-20,14),tol=1e-11)$root),numeric(1)),Inf)
  c0 <- c(0,.transfer_gc(k[-c(1L,length(k))]),1)
  rad <- 2*r*sqrt(log(intervals/alpha)/(2*n))
  # A common lower bound -3r for every bracket makes one fixed
  # multiplicative test valid even at both infinite parameter limits.
  bet <- .95/(3*r)
  stopifnot(all(diff(k)>0),max(abs(c0-(0:intervals)/intervals))<1e-7)
  ans <- do.call(rbind,lapply(seq_len(intervals),function(i) {
    M <- if(is.finite(k[i+1])) .speed_integral(z,k[i+1],1) else pmin(z,1)
    diff <- y-s$transport+r*(p*c0[i]-2*M)
    stopifnot(all(diff>= -3*r))
    e_floor <- (sum(log1p(bet*diff))-log(intervals/alpha))/(n*bet)
    data.frame(left=k[i],right=k[i+1],c_lower=c0[i],c_upper=c0[i+1],
       observed_lower=mean(diff),radius=rad,hoeffding_lower=mean(diff)-rad-1e-8*r,
       product_lower=e_floor-1e-8*r)
  }))
  opt <- optimize(function(l) mean(y+r*(p*.transfer_gc(exp(l))-2*.speed_integral(z,exp(l),1))),
                  c(-10,10))
  attr(ans,"info") <- data.frame(n=n,mean_km=r,matched_k=f$parameters$shape,
     gamma=mean(s$gamma),transport=mean(s$transport),oracle_k=exp(opt$minimum),
     oracle_crps=opt$objective,intervals=intervals,empirical_floor=min(ans$observed_lower),
     radius=rad,hoeffding_lower=min(ans$hoeffding_lower),product_lower=min(ans$product_lower))
  ans
}
run_uniform <- function() {
  z <- prepare_risk_ladybird()
  set.seed(41073)
  z <- z[order(z$year,runif(nrow(z))),]
  x <- subset(z,year<=2011)
  y <- subset(z,year>2011)
  f <- fit_transport_kernel(x$near,year=x$year)
  a <- uniform_gamma(f,y$near)
  stopifnot(nrow(y)==5935L,abs(mean(transport_crps(f,y$near)$gain)-
       read.csv("docs/risk-uk-test.csv")$gain[1])<1e-9)
  # Sensitivity analysis. Refit BOTH conditional laws on the last year.
  v <- x$near[x$year==2011]
  recent <- fit_transport_kernel(v,group=rep(2011,length(v)))
  b <- uniform_gamma(recent,y$near)
  tab <- rbind(cbind(history="2004-2011",attr(a,"info")),cbind(history="2011",attr(b,"info")))
  write.csv(rbind(cbind(history="2004-2011",a),cbind(history="2011",b)),
            "docs/risk-uniform-intervals.csv",row.names=FALSE)
  write.csv(tab,"docs/risk-uniform-summary.csv",row.names=FALSE)
  print(tab,digits=8,row.names=FALSE)
}
if(sys.nframe()==0L) run_uniform()
