source("docs/risk-trend.R",encoding="UTF-8")
source("R/block_kernel.R",encoding="UTF-8")
source("R/envelope_kernel.R",encoding="UTF-8")
trend_setup <- function(x,recent) {
  ages <- sort(unique(x$t))
  stopifnot(length(ages)>4,all(x$d>0))
  # Evaluate the fixed-length scale model only after four cohorts exist.
  z <- do.call(rbind,lapply(ages[-(1:4)],function(i) {
    y <- x[x$t==i,]
    y$r <- cohort_scale(x[x$t<i,],i)
    y$z <- y$d/y$r
    y
  }))
  # A single common scale at each window, fixed even when it was biased.
  # Both fits minimize the same weighted normalized positive CRPS.
  a <- .transfer_setup(z$z,1,rep(1,nrow(z)),NULL,FALSE,1)
  s <- .transfer_period(z$z,rep(1,nrow(z)),z$t,recent,1)
  s$center <- z$z
  s$m <- 1
  a$s <- s
  a$id <- match(z$t,unique(z$t))
  a$mass <- sum(rowsum(s$w,a$id)^2)
  obj <- function(l) .transfer_gc(exp(l))-2*sum(s$w*.speed_integral(z$z,exp(l),1))
  a$k <- exp(optimize(obj,log(c(.03,200)),tol=1e-8)$minimum)
  a$trend <- TRUE
  a
}

block_time <- function(d,endpoint,cut,mode,recent,power,trend=FALSE) {
  x <- subset(d,year<=cut)
  y <- subset(d,year>cut)
  if(mode=="rolling") y <- subset(y,year==min(year))
  a <- if(trend) trend_setup(x,recent) else .transfer_setup(x$d,x$t,NULL,x$year,recent,power)
  r <- if(trend) cohort_scale(x,y$t) else a$s$m*y$t^a$s$b
  score <- function(f) transport_crps(f,y$d/(if(trend) r else 1),if(trend) 1 else y$t)
  e <- .envelope_fit(a,!trend,recent)
  b <- .block_fit(a,!trend,recent)
  p <- .block_fit(a,!trend,recent,"peak")
  z <- score(.transport_fit(a,!trend,recent))
  v <- data.frame(year=y$year,r=r,y=y$d,
     data.frame(gamma=z$gamma,envelope=score(e)$transport,transport=z$transport,spectral=score(b)$transport,
        peak=score(p)$transport)*if(trend) r else 1)
  do.call(rbind,lapply(split(v,v$year),function(w) data.frame(endpoint=endpoint,
     cut=cut,mode=mode,recent=recent,power=as.character(if(trend) "trend" else power),
     n=nrow(w),g=b$fit$calibration_groups,as.list(colMeans(w)))))
}
block_regional <- function(path="../analysis/metrioptera/data/Roeselii_invasion_data.xlsx",uk=FALSE) {
  us <- read_lyde()
  tab <- list()
  for(endpoint in c("lyde_established","lyde_present")) {
    d <- radial_events(us,endpoint)
    for(mode in c("frozen","rolling")) for(cut in if(mode=="frozen") 2021 else 2021:2024)
     for(recent in c(FALSE,TRUE)) for(power in list(1,"estimate","trend"))
       tab[[length(tab)+1L]] <- block_time(d,endpoint,cut,mode,recent,power,power=="trend")
  }
  s <- readxl::read_excel(path,sheet="Data for all years")
  d <- subset(data.frame(year=s[[1]],d=s[[3]]/1000),year%in%c(1989:1990,2008:2010))
  d$t <- ifelse(d$year<=1990,10,30)
  for(b in c(.5,.75,1)) tab[[length(tab)+1L]] <- block_time(d,"sweden",1990,"frozen",FALSE,b)
  if(uk) {
    source("docs/risk-ladybird/prepare.R",encoding="UTF-8")
    u <- prepare_risk_ladybird()
    d <- data.frame(year=u$year,d=u$near,t=1)
    for(mode in c("frozen","rolling")) for(cut in if(mode=="frozen") 2011 else 2011:2015)
       tab[[length(tab)+1L]] <- block_time(d,"UK",cut,mode,TRUE,1)
  }
  v <- do.call(rbind,tab)
  keys <- c("endpoint","mode","recent","power")
  w <- do.call(rbind,lapply(split(v,combo(v,keys)),function(y) data.frame(y[1,keys],
    n=sum(y$n),as.list(vapply(y[c("r","y","gamma","envelope","transport","spectral","peak")],
      weighted.mean,numeric(1),w=y$n)))))
  chk <- function(z,keys,t) {
    a <- merge(z,w,by=keys)
    if(t) a <- subset(a,power=="trend")
    stopifnot(nrow(a)==nrow(z),max(abs(a$gamma.x-a$gamma.y))<1e-7,
       max(abs(a$transport.x-a$transport.y))<1e-7)
  }
  chk(read.csv("docs/risk-trend-summary.csv"),keys[1:3],TRUE)
  chk(read.csv("docs/risk-radial-summary.csv"),keys,FALSE)
  for(k in c("envelope","spectral","peak","transport")) w[[paste0("gain_",k)]] <- 1-w[[k]]/w$gamma
  write.csv(v,"docs/cohort-regional-years.csv",row.names=FALSE)
  write.csv(w,"docs/cohort-regional.csv",row.names=FALSE)
  print(w[c(keys,"gamma","envelope","gain_spectral","gain_envelope")],row.names=FALSE,digits=4)
}
if(sys.nframe()==0L) block_regional(uk=TRUE)
