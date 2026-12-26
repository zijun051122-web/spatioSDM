# Independent UK frozen audit. No model, preparation or test scripts are sourced.
# No outputs are written to the repository. The archive is read in place.
review_data <- function(cache=file.path(dirname(tempdir()),"spatioSDM-risk","lady.zip")) {
  if(!file.exists(cache)) {
    cache <- tempfile(fileext=".zip")
    on.exit(unlink(cache),add=TRUE)
    utils::download.file("https://data-package.ceh.ac.uk/data/70ee24a5-d19c-4ca8-a1ce-ca4b51e54933.zip",
                         cache,mode="wb",quiet=TRUE)
  }
  name <- "data/Harmonia_axyridis_UKDistribution_2004to2016.txt"
  con <- unz(cache,name,open="rb")
  bytes <- tryCatch(readBin(con,"raw",n=7319143L),finally=close(con))
  p <- tempfile()
  on.exit(unlink(p),add=TRUE)
  writeBin(bytes,p)
  stopifnot(tools::md5sum(p)=="38e72ead496fe168b80ce55ebda3a096")
  raw <- read.delim(p,quote='"',na.strings=c("","NA"),stringsAsFactors=FALSE)
  x <- subset(raw,complete.cases(GR_1KM,LATITUDE_1KM,LONGITUDE_1KM))
  stopifnot(nrow(raw)==48510L,nrow(x)==48027L,all(x$PRECISION<=1000))
  # Earliest closed year for each grid. Independent grouped reduction.
  d <- aggregate(list(year=as.integer(sub(".*/","",x$ENDDATE))),
           list(grid=x$GR_1KM,lat=x$LATITUDE_1KM,lon=x$LONGITUDE_1KM),min)
  d <- d[order(d$year,d$grid,method="radix"),]
  stopifnot(!anyDuplicated(d$grid),nrow(d)==16101L,sum(d$year==2003L)==3L)
  # On the unit sphere minimum chord length equals maximum dot product.
  # Exhaustively compare all earlier grids with each current block of 64.
  lat <- d$lat*pi/180
  lon <- d$lon*pi/180
  xyz <- cbind(cos(lat)*cos(lon),cos(lat)*sin(lon),sin(lat))
  d$near <- NA_real_
  for(year in 2004:2016) {
    prev <- which(d$year<year)
    current <- which(d$year==year)
    for(i in split(current,ceiling(seq_along(current)/64))) {
      cross <- tcrossprod(xyz[i,,drop=FALSE],xyz[prev,,drop=FALSE])
      j <- prev[max.col(cross,ties.method="first")]
      stopifnot(all(d$year[j]<d$year[i]))
      chord <- sqrt(rowSums((xyz[i,,drop=FALSE]-xyz[j,,drop=FALSE])^2))
      d$near[i] <- 12742*asin(chord/2)
    }
  }
  d <- subset(d,year>=2004)
  stopifnot(all(is.finite(d$near)),all(d$near>0),
            sum(d$year<=2011L)==10163L,sum(d$year>=2012L)==5935L)
  set.seed(41073)
  d[order(d$year,runif(nrow(d))),]
}

# All UK distances are positive. The normalized baseline has shape=rate=k.
review_M <- function(z,k) {
  pgamma(z,k+1,rate=k)+z*pgamma(z,k,rate=k,lower.tail=FALSE)
}
review_gamma <- function(y,m,k) y+m*(1-beta(k+.5,.5)/pi-2*review_M(y/m,k))
review_shape <- function(y,m) {
  loss <- function(logk) mean(review_gamma(y,m,exp(logk)))
  grid <- seq(log(.03),log(200),length.out=45)
  ix <- which.min(vapply(grid,loss,numeric(1)))
  stopifnot(ix>1,ix<length(grid))
  exp(optimize(loss,grid[c(ix-1L,ix+1L)],tol=1e-10)$minimum)
}
review_w <- function(years) {
  n <- length(years)
  elapsed <- max(years)-years
  tilt <- exp(-log(2)*elapsed/max(2,sqrt(length(unique(years)))))
  .5/n+.5*tilt/sum(tilt)
}
review_integrate <- function(f,a,b) {
  integrate(f,a,b,rel.tol=2e-11,abs.tol=1e-13,subdivisions=500L)$value
}

# Enumerate possible active bound sets (13 coefficients here). Solve each
# equality-constrained subproblem and verify the full KKT signs. A feasible
# optimum with these signs is unique because the diagonal penalty is positive.
review_qp <- function(H,target,b,mu,pen) {
  d <- length(b)
  Q <- H+diag(pen/b)
  rhs <- target+pen
  A <- rbind(rep(1,d),mu)
  floor <- .01*b
  for(na in 0:(d-2L)) {
    choices <- if(na==0) list(integer()) else combn(d,na,simplify=FALSE)
    for(index in choices) {
      free <- setdiff(seq_len(d),index)
      if(min(mu[free])>1 || max(mu[free])<1) next
      B <- A[,free,drop=FALSE]
      K <- rbind(cbind(2*Q[free,free,drop=FALSE],t(B)),cbind(B,matrix(0,2,2)))
      # Solve for nonnegative increments over the entire lower-bound vector.
      right <- c(2*(rhs-Q%*%floor)[free],1-A%*%floor)
      solution <- as.numeric(solve(K,right))
      w <- floor
      w[free] <- w[free]+solution[seq_along(free)]
      if(min(w-floor)< -1e-10) next
      g <- drop(2*(Q%*%w-rhs)+t(A)%*%tail(solution,2))
      if(any(g[index]< -1e-9)) next
      stopifnot(max(abs(g[free]))<1e-9,max(abs(A%*%w-1))<1e-10)
      return(w)
    }
  }
  stop("No KKT solution")
}

review_fit <- function(train) {
  stopifnot(setequal(unique(train$year),2004:2011))
  weights <- review_w(train$year)
  full_m <- sum(weights*train$near)
  fwd <- do.call(rbind,lapply(2006:2011,function(yr) {
    pre <- subset(train,year<yr)
    data.frame(year=yr,y=train$near[train$year==yr],m=sum(pre$near*review_w(pre$year)))
  }))
  k <- review_shape(fwd$y,fwd$m)
  u <- c(0,.025,.075,.15,.25,.4,.55,.7,.82,.91,.96,.99,.998,1)
  b <- diff(u)
  q <- qgamma(u,k,rate=k)
  # On the active interval a conditional survivor is affine in the
  # original survivor. Use direct quadrature for its first two integrals.
  z <- fwd$y/fwd$m
  mu <- constant <- target <- numeric(length(b))
  wt <- review_w(fwd$year)
  for(j in seq_along(b)) {
    l <- q[j]
    r <- q[j+1L]
    tail_mass <- 1-u[j+1L]
    S <- function(v) (pgamma(v,k,rate=k,lower.tail=FALSE)-tail_mass)/b[j]
    mu[j] <- l+review_integrate(S,l,r)
    constant[j] <- l+review_integrate(function(v) S(v)^2,l,r)
    v <- pmin(r,pmax(z,l))
    Mj <- pmin(l,z)+(review_M(v,k)-review_M(l,k)-tail_mass*(v-l))/b[j]
    target[j] <- sum(wt*Mj)
  }
  H <- outer(mu,mu,pmin)
  diag(H) <- constant
  g <- tapply(weights,train$year,sum)
  pen <- .03*(1+sqrt(sum(g^2)))/sqrt(nrow(fwd))
  w <- review_qp(H,target,b,mu,pen)
  stopifnot(abs(sum(b*mu)-1)<1e-9,abs(sum(w*mu)-1)<1e-9)
  list(k=k,m=full_m,w=w,b=b,q=q,u=u,mu=mu,n=nrow(fwd),pen=pen)
}

# Integrate the entire transported survivor interval-by-interval, without
# using the fitted Gram matrix to score or to find the paired loss bounds.
review_law <- function(f) {
  q <- f$q
  k <- f$k
  j <- seq_along(f$b)
  ratio <- f$w/f$b
  # S_T = intercept + ratio*S_G on each interval.
  intercept <- 1-cumsum(f$w)-ratio*(1-f$u[-1])
  intercept[length(intercept)] <- 0
  Sg <- function(z) pgamma(z,k,rate=k,lower.tail=FALSE)
  St <- function(z,i) intercept[i]+ratio[i]*Sg(z)
  int <- function(power) vapply(j,function(i)
    review_integrate(function(z) St(z,i)^power,q[i],q[i+1L]),numeric(1))
  prefix <- c(0,cumsum(int(1)))
  square <- sum(int(2))
  stopifnot(abs(tail(prefix,1)-1)<1e-9)
  mt <- function(z) {
    i <- findInterval(z,q,all.inside=TRUE)
    prefix[i]+intercept[i]*(z-q[i])+ratio[i]*(review_M(z,k)-review_M(q[i],k))
  }
  score <- function(y,m=f$m) {
    gamma <- review_gamma(y,m,k)
    transport <- y+m*(square-2*mt(y/m))
    data.frame(gamma=gamma,transport=transport,gain=gamma-transport)
  }
  # Endpoints and crossings in the probability coordinate give the full
  # domain of paired differences. Search for roots numerically; infinity
  # has the same difference as zero because both normalized means equal 1.
  probs <- f$u
  for(i in j) {
    g <- function(p) intercept[i]+(ratio[i]-1)*(1-p)
    ends <- f$u[i+0:1]
    if(prod(g(ends))<0)
      probs <- c(probs,uniroot(g,ends,tol=1e-14)$root)
  }
  points <- qgamma(probs[probs<1],k,rate=k)
  limits <- range(score(points,1)$gain)+c(-1,1)*1e-10
  # A second check: directly integrate the squared survivor error at three
  # test distances. Split at each probability knot and the outcome itself.
  check_integral <- function(y,m) {
    z <- y/m
    cuts <- sort(unique(c(q,z)))
    val <- vapply(seq_along(cuts)[-1],function(i) {
      a <- cuts[i-1L]
      h <- findInterval(a,q,all.inside=TRUE)
      review_integrate(function(v)(St(v,h)-as.numeric(a<z))^2,a,cuts[i])
    },numeric(1))
    m*sum(val)
  }
  list(score=score,limits=limits*f$m,check_integral=check_integral)
}

review_bound <- function(diff,limits,block) {
  size <- as.numeric(table(block))
  x <- as.numeric(tapply(diff,block,sum))/length(diff)
  w <- size/sum(size)
  a <- w*limits[1]
  b <- w*limits[2]
  stopifnot(all(x>=a),all(x<=b),sum(w)>1-1e-12)
  lam <- c(1/128,1/64,1/32,1/16,1/8,1/4,1/2,3/4,.95)/max(-a)
  logs <- colSums(log1p(outer(x,lam)))
  log_e <- function(delta) {
    v <- logs-lam*delta
    max(v)+log(sum(exp(v-max(v)))/length(v))
  }
  low <- sum(a)
  if(log_e(low)>log(40))
    low <- uniroot(function(delta)log_e(delta)-log(40),c(sum(a),sum(b)),tol=1e-13)$root
  data.frame(blocks=length(x),positive=sum(x>0),gain=sum(x),range_low=sum(a),
             range_high=sum(b),log_e_zero=log_e(0),p=min(1,exp(-log_e(0))),
             lower975=low,hoeffding975=sum(x)-sqrt(sum((b-a)^2)*log(40)/2))
}

review_main <- function() {
  d <- review_data()
  train <- subset(d,year<=2011L)
  test <- subset(d,year>=2012L)
  stopifnot(!any(train$grid%in%test$grid),max(train$year)<min(test$year))
  model <- review_fit(train)
  law <- review_law(model)
  y <- test$near
  frozen <- law$score(y)
  probe <- c(min(y),median(y),max(y))
  numerical <- vapply(probe,law$check_integral,numeric(1),m=model$m)
  stopifnot(max(abs(numerical-law$score(probe)$transport))<1e-9)
  annual <- aggregate(frozen,list(year=test$year),mean)
  annual$n <- as.numeric(table(test$year))
  old <- subset(read.csv("docs/risk-uk-years.csv"),endpoint=="near" & mode=="frozen")
  check <- read.csv("docs/risk-uk-test.csv")
  test_stat <- rbind(cell=review_bound(frozen$gain,law$limits,seq_along(y)),
                     year=review_bound(frozen$gain,law$limits,test$year))
  keys <- c("gamma","transport","gain")
  stopifnot(nrow(old)==5L,all(old$year==annual$year),all(old$test==annual$n),
            all(old$cut==2011L),all(old$train==nrow(train)),
            all(check$blocks==test_stat$blocks),all(check$positive==test_stat$positive))
  errs <- c(annual=max(abs(old[keys]-annual[keys])),
            main=max(abs(colMeans(frozen)-unlist(check[1,keys]))),
            limits=max(abs(test_stat$range_low-check$range_low),
                       abs(test_stat$range_high-check$range_high)),
            lower=max(abs(test_stat$lower975-check$lower975)),
            log_e=max(abs(test_stat$log_e_zero-check$log_e_zero)))
  # Scale substitution and training-only shape refits are sensitivity
  # diagnostics. The final row uses test data expressly as a hindsight floor.
  last <- train$near[train$year==2011L]
  m <- mean(last)
  shapes <- c(frozen=model$k,scale_only=model$k,
              gamma_2011=review_shape(last,m),gamma_all_train=review_shape(train$near,m),
              gamma_hindsight=review_shape(y,m))
  means <- c(model$m,rep(m,length(shapes)-1L))
  sensitivity <- do.call(rbind,lapply(seq_along(shapes),function(j) {
    a <- mean(review_gamma(y,means[j],shapes[j]))
    b <- mean(law$score(y,means[j])$transport)
    data.frame(case=names(shapes)[j],scale=means[j],gamma_shape=unname(shapes[j]),
               gamma=a,transport=b,gain=a-b,pct=100*(1-b/a))
  }))
  print(c(ntrain=nrow(train),ntest=nrow(test),calibration=model$n,
          shape=model$k,scale=model$m,penalty=model$pen),digits=11)
  print(annual,digits=10,row.names=FALSE)
  print(test_stat,digits=12)
  print(sensitivity,digits=10,row.names=FALSE)
  print(errs,digits=6)
  stopifnot(max(errs[1:4])<1e-6,errs[5]<.001)
  invisible(list(model=model,annual=annual,tests=test_stat,sensitivity=sensitivity,errors=errs))
}

if(sys.nframe()==0L) review_main()
