# Secondary decomposition using the same positive exponential quantiles.
source("docs/pivot-evaluation.R",encoding="UTF-8")
pv_bands <- function(xy) {
  x <- xy$x; y <- xy$y; t <- xy$timed
  group <- if(!t)x$group
  year <- if(t)x$year
  a <- .transfer_setup(x$distance,1,group,year,t,1)
  s <- a$s; p <- s$p; r <- s$m; v <- p*y$distance/r
  q <- fit_local_kernel(x$distance,group=group,year=year)
  stable <- .stable_fit(a,t,t)
  full <- .pivot_fit(a,t,t,cost=0)
  pivot <- .pivot_fit(a,t,t)
  ref <- transfer_score(q,y$distance,1)/r
  whole <- s
  whole$r <- rep(r,nrow(x));whole$z <- x$distance*p/r
  kg <- .transfer_shape(list(whole))
  ln <- .transfer_shape(list(whole),TRUE)
  pooled <- a;pooled$k <- kg
  u <- transport_crps(.stable_fit(pooled,t,t),y$distance)
  ql <- transfer_score(q,y$distance,1,ln)
  D <- full$parameters$weights-full$parameters$basis$b
  Q <- p*sum(D*(full$parameters$basis$H%*%D))
  L <- Q+pivot_crps(full,y$distance)$gain/r
  g <- pivot$fit$gate
  stopifnot(max(abs(g*L-g^2*Q-pivot_crps(pivot,y$distance)$gain/r))<1e-9)
  gap <- data.frame(dataset=x$dataset[1],series=x$series[1],mode=xy$mode,year=y$year,
         L=L,Q=Q,gated=g*L-g^2*Q,pivot=pivot_crps(pivot,y$distance)$pivot/r,
         exponential=ref[,"exponential"],pooled_gamma=u$gamma/r,pooled_stable=u$transport/r,
         pooled_log=ql[,"lognormal"]/r)
  cuts <- qexp(c(0,.5,.9,1))
  run <- function(model,f){
    pars <- f$parameters
    if(model=="local"){
      h <- pars$local
      S <- function(z).transfer_cdf(z,pars,p,FALSE)/p
      I <- function(z)(1-pars$share)*.speed_integral(z,pars$shape,1)+
        pars$share*.transfer_piece(z,h,TRUE)
      nodes <- h$knots
    }else{
      h <- pars$basis
      S <- function(z).transport_cdf(z,pars,p,FALSE)/p
      I <- function(z)drop(matrix(.transport_m(z,h),nrow=length(z))%*%pars$weights)
      nodes <- h$q
    }
    band <- function(j){
      lo <- cuts[j];hi <- cuts[j+1L]
      grid <- sort(unique(c(lo,nodes[nodes>lo&nodes<hi],hi)))
      C <- sum(vapply(seq_len(length(grid)-1L),function(k)
        integrate(function(z)exp(-2*z)-S(z)^2,grid[k],grid[k+1L],
                  abs.tol=1e-13,rel.tol=1e-11)$value,numeric(1)))
      A <- function(z)I(z)+expm1(-z)
      p*C+2*(A(pmin(v,hi))-A(pmin(v,lo)))
    }
    gains <- do.call(cbind,lapply(1:3,band))
    loss <- if(model=="local")ref[,"transfer"] else transport_crps(f,y$distance)$transport/r
    stopifnot(max(abs(rowSums(gains)-ref[,"exponential"]+loss))<1e-8)
    data.frame(dataset=x$dataset[1],series=x$series[1],mode=xy$mode,year=y$year,model=model,
       near=gains[,1],mid=gains[,2],far=gains[,3],gain=rowSums(gains),loss=loss)
  }
  list(bands=rbind(run("local",q),run("stable",stable),run("no_gate",full),run("pivot",pivot)),
       gap=gap)
}
pv_band_report <- function(z=pv_sources()){
  jobs <- pv_plan(subset(z,batch=="primary"),FALSE)$todo
  out <- lapply(jobs,pv_bands)
  d <- do.call(rbind,lapply(out,"[[","bands"))
  gap <- do.call(rbind,lapply(out,"[[","gap"))
  cols <- names(gap)[5:ncol(gap)]
  for(k in 4:2)gap <- aggregate(gap[cols],gap[c("mode","dataset","series","year")[1:k]],mean)
  write.csv(gap,"docs/pivot-comparators.csv",row.names=FALSE)
  v <- aggregate(gap[cols],gap["mode"],mean)
  print(v,digits=5)
  print(100*(1-v$pivot/v[c("pooled_gamma","pooled_stable","pooled_log")]),digits=5)
  keys <- c("mode","model","dataset","series","year")
  cols <- c("near","mid","far","gain","loss")
  for(k in 5:3)d <- aggregate(d[cols],d[keys[1:k]],mean)
  ref <- subset(read.csv("docs/pivot-new-studies.csv"),batch=="primary")
  m <- merge(d,ref,by=c("mode","dataset"))
  stopifnot(nrow(m)==32)
  for(j in unique(m$model)){
    ix <- m$model==j
    stopifnot(max(abs(m$loss[ix]-m[ix,j]))<1e-8)
  }
  write.csv(d,"docs/pivot-bands.csv",row.names=FALSE)
  for(s in split(d,d$mode)){
    a <- aggregate(s[cols],s["model"],mean)
    p <- a[a$model=="pivot",cols]
    print(s[1,"mode"])
    for(j in seq_len(nrow(a))){
      print(a$model[j])
      print(100*(a[j,cols]-p)/a$loss[j],digits=5)
    }
  }
}
if(sys.nframe()==0L)pv_band_report()
