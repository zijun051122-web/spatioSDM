# Post-hoc decomposition along the integration axis, not by observed y.
# Run from repository root: Rscript --vanilla docs/cohort-tail.R
source("docs/cohort-evaluation.R",encoding="UTF-8")
tail_u <- c(0,.5,.9,.99,1)
tail_calc <- function(z,mode) {
  yrs <- sort(unique(z$year))
  late <- mode=="later"
  if(late && (length(yrs)<2 || anyNA(z$year))) return(NULL)
  train <- if(late) z$year<=yrs[floor(2*length(yrs)/3)] else z$rank%%2==1
  x <- z[train,]; y <- z[!train,]
  timed <- late && length(unique(x$year))>1L
  yr <- if(timed) x$year
  group <- if(!timed) x$group
  a <- .transfer_setup(x$distance,1,group,yr,timed,1)
  f <- .envelope_fit(a,timed,timed)
  l <- fit_local_kernel(x$distance,year=yr,group=group)
  h <- f$parameters$basis
  p <- a$s$p; r <- a$s$m; k <- a$k
  par <- l$parameters
  stopifnot(abs(l$annual_mean/r-1)<1e-10,abs(par$shape-k)<1e-9,abs(par$positive-p)<1e-10)
  v <- y$distance*p/r
  years <- if(late) y$year else rep(1,nrow(y))
  wt <- 1/as.numeric(table(years)[as.character(years)])/length(unique(years))
  cut <- qgamma(tail_u,k,rate=k)
  # For z=d*p/r use conditional positive survivors G, E, U.
  # D(G,F) = p * integral(G^2-F^2) + 2 * E integral_0^z(F-G).
  # E is piecewise affine in G; split at every change of slope.
  delta <- f$parameters$weights-h$b
  G <- function(x) pgamma(x,k,rate=k,lower.tail=FALSE)
  I <- function(x) .speed_integral(x,k,1)
  J <- function(x) ((1+1/k)*pgamma(x,k+2,rate=k)+x^2*G(x))/2
  A <- function(x) {
    j <- findInterval(x,h$q,all.inside=TRUE)
    w <- f$parameters$weights
    c(rev(cumsum(rev(w))),0)[j+1]+w[j]*(G(x)-(1-h$u[j+1]))/h$b[j]
  }
  int <- function(f,x,y) integrate(f,x,y,abs.tol=2e-13,rel.tol=1e-10,subdivisions=500L)$value
  # The unpooled variable-width local survivor is a linear spline:
  # exact cross product with G via I=integral G and J=integral xG.
  local <- par$local; alpha <- par$share
  prodU <- function(lo,hi) {
    u <- local$knots
    if(lo>=max(u)) return(c(0,0))
    t <- sort(unique(c(lo,u[u>lo & u<hi],min(max(u),hi))))
    x <- t[-length(t)]; y <- t[-1L]
    j <- findInterval(x,u)
    b <- local$slope[j]; a <- local$survival[j]-b*u[j]
    left <- a+b*x; right <- a+b*y
    c(sum((y-x)*(left^2+left*right+right^2))/3,
      sum(a*diff(I(t))+b*diff(J(t))))
  }
  moment <- function(q) {
    t <- pmin(v,q)
    m <- matrix(.transport_m(t,h),nrow=length(t))
    c(sum(wt*drop(m%*%delta)),
      alpha*sum(wt*(.transfer_piece(t,local,TRUE)-I(t))))
  }
  out <- do.call(rbind,lapply(1:4,function(i) {
    lo <- cut[i]; hi <- cut[i+1L]
    nodes <- sort(unique(c(lo,h$q[h$q>lo & h$q<hi],hi)))
    de <- sum(vapply(seq_len(length(nodes)-1L),function(j)
      int(function(t) G(t)^2-A(t)^2,nodes[j],nodes[j+1L]),numeric(1)))
    gg <- int(function(t) G(t)^2,lo,hi)
    cross <- prodU(lo,hi)
    dl <- (2*alpha-alpha^2)*gg-alpha^2*cross[1]-2*alpha*(1-alpha)*cross[2]
    val <- p*c(de,dl)+2*(moment(hi)-moment(lo))
    data.frame(z[1,c("panel","dataset","series")],mode=mode,band=i,
      qmin=tail_u[i],qmax=tail_u[i+1L],envelope=val[1],local=val[2])
  }))
  out
}
cohort_tail <- function() {
  z <- cohort_data("new")
  v <- do.call(rbind,lapply(split(z,z$k),function(a)
    rbind(tail_calc(a,"fixed"),tail_calc(a,"later"))))
  ser <- aggregate(cbind(envelope,local)~dataset+series+mode,v,sum)
  old <- subset(read.csv("docs/cohort-new-series.csv"),mode%in%c("fixed","later"))
  q <- merge(ser,old,by=c("dataset","series","mode"))
  err <- max(abs(q$envelope.x-q$gamma+q$envelope.y),abs(q$local.x-q$gamma+q$local.y))
  stopifnot(nrow(q)==nrow(ser),nrow(q)==nrow(old),err<1e-8)
  cat("Series",nrow(q),"max error",err,"\n")
  study <- aggregate(cbind(envelope,local)~panel+dataset+mode+band+qmin+qmax,v,mean)
  old <- read.csv("docs/cohort-new-studies.csv")
  s <- merge(study,old[c("dataset","mode","gamma")],by=c("dataset","mode"))
  pooled <- rbind(s,transform(s,panel="all"))
  a <- aggregate(cbind(gamma,envelope,local)~panel+mode+band+qmin+qmax,pooled,mean)
  a$env_pp <- 100*a$envelope/a$gamma
  a$local_pp <- 100*a$local/a$gamma
  a$env_minus_local_pp <- a$env_pp-a$local_pp
  ref <- read.csv("docs/cohort-new-summary.csv")
  for(m in c("envelope","local")) {
    chk <- merge(aggregate(a[m],a[c("panel","mode")],sum),ref[ref$model==m,],by=c("panel","mode"))
    check <- max(abs(chk[[m]]/chk$avg*(1-chk$gain)-chk$gain))
    stopifnot(check<1e-8)
    cat(m,"max relative gain discrepancy",check,"\n")
  }
  print(subset(a,panel=="all"),digits=8,row.names=FALSE)
  write.csv(a[order(a$panel,a$mode,a$band),],"docs/cohort-tail.csv",row.names=FALSE)
  invisible(a)
}
if(sys.nframe()==0L)cohort_tail()
