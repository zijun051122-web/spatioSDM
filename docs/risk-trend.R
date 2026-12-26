# Additional experiment after observing the radial results. A four-cohort
# local linear mean forecast is shared by BOTH competitors. Learn shape
# from the residuals that this very same scale rule produced historically.
source("docs/risk-time.R",encoding="UTF-8")
cohort_scale <- function(x,t) {
  stopifnot(all(t>max(x$t)))
  ages <- sort(unique(x$t))
  j <- ages[seq.int(max(1,length(ages)-3),length(ages))]
  m <- vapply(j,function(a) mean(x$d[x$t==a]),numeric(1))
  slope <- if(length(j)==1) 0 else sum((m-mean(m))*(j-mean(j)))/sum((j-mean(j))^2)
  pmax(mean(m)+slope*(t-mean(j)),mean(m)/10)
}
trend_fit <- function(x,recent) {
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
  .transport_fit(a,FALSE,recent)
}
run_trend <- function() {
  a <- read_lyde()
  jobs <- expand.grid(endpoint=c("lyde_established","lyde_present"),recent=c(TRUE,FALSE),
             mode=c("frozen","rolling"),cut=2021:2024,stringsAsFactors=FALSE)
  jobs <- subset(jobs,cut==2021|mode=="rolling")
  v <- do.call(rbind,lapply(seq_len(nrow(jobs)),function(i) {
    j <- jobs[i,]
    z <- radial_events(a,j$endpoint)
    x <- z[z$year<=j$cut,]
    y <- z[z$year>j$cut,]
    if(j$mode=="rolling") y <- y[y$year==j$cut+1,]
    f <- trend_fit(x,j$recent)
    r <- cohort_scale(x,y$t)
    d <- transport_crps(f,y$d/r)*r
    do.call(rbind,lapply(split(seq_along(y$t),y$year),function(k)
      data.frame(j,year=y$year[k[1]],n=length(k),mean_km=mean(r[k]),observed=mean(y$d[k]),
        shape=f$parameters$shape,gamma=mean(d$gamma[k]),transport=mean(d$transport[k]))))
  }))
  key <- c("endpoint","mode","recent")
  s <- do.call(rbind,lapply(split(v,combo(v,key)),function(d) {
    out <- as.data.frame(as.list(vapply(d[c("mean_km","observed","gamma","transport")],
                               weighted.mean,numeric(1),w=d$n)))
    data.frame(d[1,key],n=sum(d$n),out,gain=1-out$transport/out$gamma)
  }))
  ref <- merge(s,subset(read.csv("docs/risk-radial-summary.csv"),power=="estimate"),by=key)
  stopifnot(max(abs(ref$mean_km.x-ref$trend_mean))<1e-9)
  write.csv(v,"docs/risk-trend-years.csv",row.names=FALSE)
  write.csv(s,"docs/risk-trend-summary.csv",row.names=FALSE)
  print(s,row.names=FALSE,digits=6)
}
if(sys.nframe()==0L) run_trend()
