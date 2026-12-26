source("docs/risk-test.R",encoding="UTF-8")
source("docs/transfer-radial.R",encoding="UTF-8")

# Both forecasts see the identical history and receive the identical mean,
# mass at zero and Gamma shape in each comparison.
time_pair <- function(x,y,recent,power) {
  stopifnot(max(x$year)<min(y$year))
  setup <- .transfer_setup(x$d,x$t,NULL,x$year,recent,power)
  fit <- .transport_fit(setup,TRUE,recent)
  static <- .transport_fit(setup,FALSE,recent)
  old <- fit_local_kernel(x$d,x$t,year=x$year,recent=recent,power=power)
  z <- transport_crps(fit,y$d,y$t)
  v <- transfer_score(old,y$d,y$t,.transfer_shape(setup$folds,TRUE))
  r <- fit$annual_mean*y$t^fit$parameters$power
  stopifnot(max(abs(z$gamma-v[,"gamma"])/r)<1e-8,all(z$gain>=z$lower & z$gain<=z$upper))
  out <- data.frame(year=y$year,mean_km=r,observed=y$d,z,local=v[,"transfer"],
          lognormal=v[,"lognormal"],exponential=v[,"exponential"],
          static=transport_crps(static,y$d,y$t)$transport)
  # Additional common scale, after the US case was already known. Predict
  # the radius with a line fitted to the four latest cohort means.
  if(length(unique(x$t))>=4) {
    t <- sort(unique(x$t))
    j <- t[seq.int(length(t)-3,length(t))]
    m <- vapply(j,function(a) mean(x$d[x$t==a]),numeric(1))
    slope <- sum((m-mean(m))*(j-mean(j)))/sum((j-mean(j))^2)
    adj <- pmax(mean(m)+slope*(y$t-mean(j)),mean(m)/10)
    a <- .transport_spec(1,fit$parameters)
    a$annual_mean <- 1
    s <- transport_crps(a,y$d/adj)
    out$trend_mean <- adj
    out$trend_gamma <- s$gamma*adj
    out$trend_transport <- s$transport*adj
  } else out$trend_mean <- out$trend_gamma <- out$trend_transport <- NA_real_
  out
}
time_collect <- function(d,endpoint,cut,mode,recent,power) {
  x <- d[d$year<=cut,]
  y <- d[d$year>cut,]
  if(mode=="rolling") y <- y[y$year==min(y$year),]
  z <- time_pair(x,y,recent,power)
  out <- do.call(rbind,lapply(split(z,z$year),function(v)
    data.frame(endpoint=endpoint,mode=mode,power=as.character(power),recent=recent,
        train=nrow(x),test=nrow(v),cut=cut,year=v$year[1],as.data.frame(as.list(colMeans(v[-1]))))))
  out
}
time_group <- function(z,file) {
  keys <- c("endpoint","mode","power","recent")
  fields <- names(z)[match("mean_km",names(z)):ncol(z)]
  ans <- do.call(rbind,lapply(split(z,combo(z,keys)),function(u) {
    val <- vapply(u[fields],weighted.mean,numeric(1),w=u$test)
    b <- as.data.frame(as.list(val))
    data.frame(u[1,keys],n=sum(u$test),b,vs_gamma=1-b$transport/b$gamma,
        vs_local=1-b$transport/b$local,vs_static=1-b$transport/b$static,
        trend_vs_gamma=1-b$trend_transport/b$trend_gamma)
  }))
  write.csv(z,paste0("docs/risk-",file,"-years.csv"),row.names=FALSE)
  write.csv(ans,paste0("docs/risk-",file,"-summary.csv"),row.names=FALSE)
  print(ans[c(keys,"n","gamma","transport","vs_gamma","vs_static","trend_gamma","trend_transport")],
        row.names=FALSE,digits=5)
  ans
}
run_radial_risk <- function(path="../analysis/metrioptera/data/Roeselii_invasion_data.xlsx") {
  a <- read_lyde()
  us <- do.call(rbind,lapply(c("lyde_established","lyde_present"),function(id) {
    d <- radial_events(a,id)
    jobs <- expand.grid(mode=c("frozen","rolling"),recent=c(TRUE,FALSE),
                        power=c("1","estimate"),cut=2021:2024,stringsAsFactors=FALSE)
    jobs <- subset(jobs,mode=="rolling"|cut==2021)
    do.call(rbind,lapply(seq_len(nrow(jobs)),function(i) {
      q <- jobs[i,]
      time_collect(d,id,q$cut,q$mode,q$recent,if(q$power=="1") 1 else "estimate")
    }))
  }))
  s <- readxl::read_excel(path,sheet="Data for all years")
  d <- subset(data.frame(year=s[[1]],d=s[[3]]/1000),year%in%c(1989:1990,2008:2010))
  d$t <- ifelse(d$year<=1990,10,30)
  sw <- do.call(rbind,lapply(c(.5,.75,1),function(b) time_collect(d,"sweden",1990,"frozen",FALSE,b)))
  x <- rbind(us,sw)
  chk <- merge(x,read.csv("docs/population-radial.csv"),
        by=c("endpoint","mode","power","recent","year","cut","test"))
  stopifnot(nrow(chk)==73,max(abs(chk$gamma.x-chk$gamma.y))<1e-8,
            max(abs(chk$local.x-chk$local.y))<1e-8)
  invisible(time_group(x,"radial"))
}
run_uk_risk <- function() {
  source("docs/risk-ladybird/prepare.R",encoding="UTF-8")
  b <- prepare_risk_ladybird()
  stopifnot(all(is.finite(b$radial)),all(is.finite(b$near)),all(b$year%in%2004:2016))
  risk_raw(data.frame(dataset="UK",series="nearest",distance=b$near,group=b$year),"uk")
  d <- data.frame(d=b$near,year=b$year,t=1)
  set.seed(41073)
  d <- d[order(d$year,runif(nrow(d))),]
  x <- subset(d,year<=2011)
  y <- subset(d,year>2011)
  v <- time_pair(x,y,TRUE,1)
  z <- risk_weight(v[c("gamma","transport","gain","lower","upper")],rep(1/nrow(v),nrow(v)))
  z$year <- v$year
  yr <- risk_block(z,"year")
  scores <- rbind(risk_bound(z,"cell_sequence"),risk_bound(yr,"year_block"))
  write.csv(scores,"docs/risk-uk-test.csv",row.names=FALSE)
  print(scores,digits=7)
  annual <- do.call(rbind,lapply(c("near","radial"),function(endpoint) {
    d <- data.frame(d=b[[endpoint]],year=b$year,t=if(endpoint=="near") 1 else b$year-2003)
    pow <- if(endpoint=="near") 1 else "estimate"
    rbind(time_collect(d,endpoint,2011,"frozen",TRUE,pow),
      do.call(rbind,lapply(2011:2015,function(i) time_collect(d,endpoint,i,"rolling",TRUE,pow))))
  }))
  s <- time_group(annual,"uk")
  stopifnot(abs(subset(s,endpoint=="near" & mode=="frozen")$gain-scores$gain[1])<1e-8)
  invisible(s)
}
if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if("uk"%in%args) run_uk_risk() else if(length(args)) run_radial_risk(args[1]) else run_radial_risk()
}
