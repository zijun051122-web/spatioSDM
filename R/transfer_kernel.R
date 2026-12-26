# Mean-one positive law. Between successive endpoints the survivor of a
# mixture of uniforms is linear, so both of its integrals are exact.
.transfer_local <- function(x, w, h) {
  if (length(h)>1L) return(.local_piecewise(x,w,h))
  ix <- order(x)
  x <- x[ix]
  w <- w[ix]
  lo <- (1-h)*x
  hi <- (1+h)*x
  u <- sort(unique(c(0,lo,hi)))
  i <- findInterval(u,lo)
  j <- findInterval(u,hi)
  # Reverse sums retain precision when a very small centre is present.
  tail_sum <- function(z) c(rev(cumsum(rev(z))),0)
  mass <- tail_sum(w)
  inv <- tail_sum(w/x)
  v <- mass[i+1] + ((1+h)*(mass[j+1]-mass[i+1]) -
                     u*(inv[j+1]-inv[i+1]))/(2*h)
  v[1] <- 1
  v <- cummin(pmax(0,pmin(1,v)))
  v[length(v)] <- 0
  dx <- diff(u)
  a <- v[-length(v)]
  b <- v[-1]
  area <- c(0,cumsum(dx*(a+b)/2))
  c0 <- sum(dx*(a^2+a*b+b^2))/3
  if (abs(area[length(area)]-1)>1e-7) stop("Local mean outside numerical precision.")
  area[length(area)] <- 1
  list(knots=u, survival=v, area=area, slope=c(diff(v)/dx,0),
       c0=c0, second=sum(w*x^2)*(1+h^2/3))
}

.transfer_piece <- function(y, local, integral=FALSE) {
  y <- pmax(y,0)
  u <- local$knots
  z <- pmin(y,u[length(u)])
  i <- findInterval(z,u)
  delta <- z-u[i]
  if (integral) {
    local$area[i]+delta*(local$survival[i]+delta*local$slope[i]/2)
  } else {
    pmin(1,pmax(0,local$survival[i]+delta*local$slope[i]))
  }
}

.transfer_gc <- function(k) 1-exp(lgamma(k+.5)-lgamma(k))/(k*sqrt(pi))

# E[min(G,U)] from the integral of E[min(G,y)] over each uniform.
.transfer_cross <- function(x,w,h,k) {
  J <- function(y) y*stats::pgamma(y,k+1,rate=k) +
    (y^2*stats::pgamma(y,k,rate=k,lower.tail=FALSE) -
       (1+1/k)*stats::pgamma(y,k+2,rate=k))/2
  sum(w*(J(x*(1+h))-J(x*(1-h)))/(2*h*x))
}

.transfer_period <- function(d, time, period, recent, power) {
  n <- length(d)
  b <- power
  if (is.character(power)) {
    # One mean per distinct duration. The slope penalty is one squared
    # log-time unit centred at the midpoint of diffusion and constant speed.
    means <- tapply(d,time,mean)
    use <- means>0
    x <- log(as.numeric(names(means)[use]))
    y <- log(means[use])
    b <- if (length(x)<2L) .75 else
      max(0,min(2,(.75+sum((x-mean(x))*(y-mean(y))))/(1+sum((x-mean(x))^2))))
  }
  w <- rep(1/n,n)
  if (recent) {
    j <- match(period,sort(unique(period)))
    z <- 2^((j-max(j))/max(2,sqrt(max(j))))
    w <- (w+z/sum(z))/2
  }
  x <- d/(time^b)
  pos <- d>0
  p <- if (recent) sum(w[pos]) else mean(pos)
  if (all(pos)) p <- 1
  if (!any(pos)) return(list(p=0,b=b,m=0,w=w))
  m <- sum(x*w)
  a <- m/p
  center <- x[pos]/a
  if (!is.finite(a) || a<=0 || any(!is.finite(center) | center<=0) ||
      any(!is.finite(1/center)) || any(!is.finite(center^2))) {
    stop("Speeds outside numerical range.")
  }
  list(p=p,b=b,m=m,w=w,zero=if(recent) sum(w[!pos]) else mean(!pos),
       center=center,wt=w[pos]/p,a=a)
}

.transfer_folds <- function(d,time,g,period,recent,power) {
  ordered <- !is.null(period)
  id <- if (ordered) match(period,sort(unique(period))) else g
  n <- max(id)
  # One group: fit the parametric component in-sample and disable correction.
  ids <- if (n==1) 1L else if (ordered) seq.int(max(1L,floor(n/3))+1L,n) else seq_len(n)
  folds <- lapply(ids,function(i) {
    test <- id==i
    train <- if (n==1L) test else if (ordered) id<i & !(g %in% g[test]) else !test
    if (!any(train)) return(NULL)
    s <- .transfer_period(d[train],time[train],period[train],recent,power)
    y <- d[test]
    s$y <- y
    s$r <- s$m*time[test]^s$b
    s$z <- if (s$p==0) rep(0,length(y)) else y*s$p/s$r
    s
  })
  Filter(Negate(is.null),folds)
}

.transfer_shape <- function(folds,ln=FALSE) {
  # The constant observation term is irrelevant to optimization.
  z <- unlist(lapply(folds,"[[","z"),use.names=FALSE)
  r <- unlist(lapply(folds,"[[","r"),use.names=FALSE)
  p <- unlist(lapply(folds,function(f) rep(f$p,length(f$r))),use.names=FALSE)
  if (!any(p>0)) return(1)
  r <- r/max(r)
  fun <- function(l) {
    k <- exp(l)
    if (ln) {
      c0 <- 2*stats::pnorm(-k/sqrt(2))
      M <- stats::plnorm(z,k^2/2,k)+z*stats::plnorm(z,-k^2/2,k,lower.tail=FALSE)
    } else {
      c0 <- .transfer_gc(k)
      M <- .speed_integral(z,k,1)
    }
    mean(r*(p*c0-2*M))
  }
  limits <- log(if(ln) c(.025,5) else c(.03,200))
  grid <- seq(limits[1],limits[2],length.out=21)
  j <- which.min(vapply(grid,fun,numeric(1)))
  best <- stats::optimize(fun,grid[c(max(1,j-1),min(21,j+1))],tol=1e-7)$minimum
  exp(if(fun(grid[j])<=fun(best)) grid[j] else best)
}

.transfer_gain <- function(s,k,h,variable=FALSE) {
  if (s$p==0) return(c(alignment=0,separation=0))
  if (variable) h <- .local_width(s$center,h)
  local <- .transfer_local(s$center,s$wt,h)
  cc <- .transfer_cross(s$center,s$wt,h,k)
  gg <- .transfer_gc(k)
  dist <- max(0,gg+local$c0-2*cc)
  # The improvement over the matched Gamma is 2*l*alignment-l^2*separation.
  D <- .transfer_piece(s$z,local,TRUE)-.speed_integral(s$z,k,1)
  c(alignment=sum(s$r*(D+s$p*(gg-cc))),separation=sum(s$r*s$p*dist))
}

.transfer_cdf <- function(d,par,r,lower.tail=FALSE) {
  p <- par$positive
  z <- pmax(d,0)/r*p
  v <- .transfer_piece(z,par$local)
  g <- stats::pgamma(z,par$shape,rate=par$shape,lower.tail=lower.tail)
  a <- par$share
  if (lower.tail) {
    ans <- pmin(1,par$zero+p*((1-a)*g+a*(1-v)))
    ans[which(d<0)] <- 0
    ans[which(d==0)] <- par$zero
  } else {
    ans <- pmin(p*(1-.Machine$double.eps/2),p*((1-a)*g+a*v))
    ans[which(d<=0)] <- 1
  }
  if(!is.null(dim(d))) dim(ans) <- dim(d)
  ans
}

.transfer_q <- function(p,par,r,lower.tail=FALSE) {
  mass <- par$positive
  a <- par$share
  k <- par$shape
  vapply(p,function(u) {
    if (is.na(u)) return(NA_real_)
    if (u<0 || u>1) return(NaN)
    if (if(lower.tail) u<=par$zero else u>=mass) return(0)
    left <- if(lower.tail) u-par$zero else mass-u
    right <- if(lower.tail) 1-u else u
    if(right==0) return(Inf)
    low <- left<right
    target <- min(left,right)/mass
    fn <- function(l) {
      z <- exp(l)
      v <- .transfer_piece(z,par$local)
      (1-a)*stats::pgamma(z,k,rate=k,lower.tail=low) + a*(if(low) 1-v else v) - target
    }
    upper <- max(1,max(par$local$knots),stats::qgamma(target,k,rate=k,lower.tail=low))
    if (low && fn(-745)>=0) return(0)
    root <- stats::uniroot(fn,c(-746,log(upper)+1),tol=1e-11)$root
    exp(root+log(r)-log(mass))
  },numeric(1),USE.NAMES=FALSE)
}

.transfer_spec <- function(r,par,fit=NULL) {
  force(r)
  force(par)
  cdf <- function(d, lower.tail=TRUE) .transfer_cdf(d,par,r,lower.tail)
  q <- function(p, lower.tail=TRUE) .transfer_q(p,par,r,lower.tail)
  a <- par$share
  cv <- sqrt(max(0,((1-a)*(1+1/par$shape)+a*par$local$second)/par$positive-1))
  cuts <- q(c(.1,.5,.9,.99))
  kind <- if (isTRUE(par$local_shape)) "local" else "transfer"
  structure(list(kernel=kind,annual_mean=r,parameters=par,
    annual=list(mean=r,sd=r*cv,cv=cv,median=cuts[2],q10=cuts[1],q50=cuts[2],
                q90=cuts[3],q99=cuts[4]),fit=fit),class="dispersal_kernel_spec",
    annual_cdf=cdf,annual_q=q)
}

#' Estimate the dispersion around a Gamma anchor with held-out groups or years
#' @export
fit_transfer_kernel <- function(distance,elapsed_years=1,group=NULL,year=NULL,
                                recent=!is.null(year),power=1) {
  .fit_transfer(distance,elapsed_years,group,year,recent,power,FALSE,FALSE)
}

.transfer_setup <- function(distance,elapsed_years,group,year,recent,power,fit_shape=TRUE) {
  if (!is.numeric(distance) || !is.null(dim(distance)) || !length(distance) ||
      any(!is.finite(distance) | distance<0) || !any(distance>0))
    stop("distance must be finite and non-negative with at least one positive value.")
  n <- length(distance)
  if (!.arrival_years(elapsed_years) || !is.null(dim(elapsed_years)) ||
      !length(elapsed_years)%in%c(1L,n)) stop("elapsed_years must contain positive whole years.")
  if (is.null(group)) group <- seq_len(n)
  if (!is.atomic(group) || !is.null(dim(group)) || length(group)!=n ||
      anyNA(group) || any(!nzchar(as.character(group)))) stop("Invalid group identifiers.")
  if (!is.null(year) && (!is.numeric(year) || !is.null(dim(year)) || length(year)!=n ||
      any(!is.finite(year)))) stop("year must have one finite numeric value per record.")
  if (!is.logical(recent) || !is.null(dim(recent)) || length(recent)!=1L || is.na(recent) ||
      (recent && is.null(year))) stop("recent = TRUE requires year.")
  if (!identical(power,"estimate") && (!is.numeric(power) || !is.null(dim(power)) || length(power)!=1L ||
      !is.finite(power) || power<0 || power>2)) stop("power must be in [0,2] or 'estimate'.")
  time <- rep_len(elapsed_years,n)
  # Estimating the time exponent and then the Gamma shape can amplify
  # summation-order roundoff. Canonicalize the archive before both fits.
  if (!is.null(year) && identical(power,"estimate")) {
    ix <- order(year,time,distance,as.character(group),method="radix")
    distance <- distance[ix]
    time <- time[ix]
    year <- year[ix]
    group <- group[ix]
  }
  g <- match(group,unique(group))
  s <- .transfer_period(distance,time,year,recent,power)
  id <- if(is.null(year)) g else match(year,unique(year))
  # A fixed exponential reference requires no out-of-group Gamma fit.
  if (!fit_shape) return(list(s=s,n=n,id=id))
  mass <- sum(rowsum(s$w,id)^2)
  multiple <- max(id)>1L
  folds <- .transfer_folds(distance,time,g,year,recent,power)
  if (!length(folds)) stop("No earlier training records remain after excluding linked groups.")
  k <- .transfer_shape(folds)
  list(s=s,k=k,n=n,id=id,folds=folds,mass=mass,multiple=multiple,positive=distance>0)
}

.fit_transfer <- function(distance,elapsed_years,group,year,recent,power,variable,symmetric) {
  setup <- .transfer_setup(distance,elapsed_years,group,year,recent,power)
  s <- setup$s
  k <- setup$k
  n <- setup$n
  id <- setup$id
  folds <- setup$folds
  mass <- setup$mass
  multiple <- setup$multiple
  N <- sum(vapply(folds,function(f) length(f$y),integer(1)))
  width <- if (variable) c(.5,1,2) else c(.1,.3,.6,.9)
  penalty <- sqrt(mass)
  obj <- t(vapply(width,function(h)
    Reduce("+",lapply(folds,.transfer_gain,k=k,h=h,variable=variable))/N, numeric(2)))
  B <- obj[,1]
  C <- obj[,2]
  anchor <- if (symmetric) .5 else 0
  a <- (pmax(0,pmin(1,B/pmax(C,.Machine$double.xmin)))+penalty*anchor)/(1+penalty)
  a[C<=0 | !multiple] <- anchor
  gain <- 2*a*B-a^2*C
  objective <- gain-penalty*C*(a-anchor)^2
  j <- if (!multiple && symmetric) 2L else which.max(objective)
  h <- width[j]
  if (variable) h <- .local_width(s$center,h)
  local <- .transfer_local(s$center,s$wt,h)
  cross <- .transfer_cross(s$center,s$wt,h,k)
  par <- list(shape=k,share=a[j],bandwidth=width[j],positive=s$p,zero=s$zero,
              power=s$b,local=local,cross=cross)
  if (variable || symmetric) par$local_shape <- TRUE
  if (variable) par$relative_width <- range(h)
  lower <- (1+2*penalty)*a^2*C
  if (symmetric) {
    # Comparison to the fixed half-and-half mixture for each bandwidth.
    lower <- (1+2*penalty)*(a-anchor)^2*C
    gain <- gain-(B-C/4)
    if (!multiple) gain[] <- lower[] <- objective[] <- NA_real_
  }
  grid <- data.frame(width,alignment=B,separation=C,share=a,gain=gain,
                     lower=lower,objective=objective)
  .transfer_spec(s$m,par,list(n=n,groups=max(id),effective_groups=1/mass,
       forward=!is.null(year),recent=recent,validated=if(multiple) N else 0L,
       cv=grid,selected=j,penalty=penalty))
}
