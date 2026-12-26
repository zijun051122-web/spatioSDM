# Paired post-hoc diagnostics for the previous transport model. No new model.
source("docs/risk-trend.R",encoding="UTF-8")

bg_bind <- function(x) do.call(rbind,x)
bg_groups <- function(d,key) split(d,combo(d,key))
bg_scale <- function(f,m) {
  f$annual_mean <- m
  f
}

# With direction H = S_fitted - S_Gamma, Q(c)=c*alignment-c^2*cost.
bg_cost <- function(f,m) {
  p <- f$parameters
  h <- p$basis
  v <- p$weights-h$b
  m*p$positive*sum(v*(h$H%*%v))
}
bg_local_cost <- function(f,m) {
  p <- f$parameters
  m*p$positive*p$share^2*(.transfer_gc(p$shape)+p$local$c0-2*p$cross)
}
bg_score <- function(f,y,m) {
  v <- transport_crps(bg_scale(f,m),y)
  q <- mean(v$gain)
  cost <- bg_cost(f,m)
  a <- q+cost
  fit <- f$fit
  stopifnot(abs(q-mean(v$gamma-v$transport))<1e-9*m,cost>=-1e-10*m)
  data.frame(cells=fit$calibration_n,effective=fit$calibration_groups,
    lambda=fit$lambda,training=fit$training_gain,k=f$parameters$shape,
    projected=m,observed=mean(y),gamma=mean(v$gamma),transport=mean(v$transport),
    gain=q,alignment=a,cost=cost,adverse=a<=0,overshoot=a>0 && q<0,
    aligned_mean_gain=if(mean(y)>0) mean(transport_crps(bg_scale(f,mean(y)),y)$gain) else NA_real_)
}

bg_fields <- c("gamma","transport","local","stable","gain","local_gain","stable_gain",
    "vs_local","alignment","cost","local_alignment","local_cost","delta_align","delta_cost",
    "aligned_mean_gain","aligned_mean_local")
bg_fold <- function(z,tr,te,mode,fold) {
  x <- z[tr,]
  y <- z$distance[te]
  stopifnot(!any(z$group[te]%in%x$group),any(x$distance>0),length(y)>0)
  setup <- .transfer_setup(x$distance,1,x$group,NULL,FALSE,1)
  f <- .transport_fit(setup,FALSE,FALSE)
  s <- .transport_fit(setup,FALSE,FALSE,TRUE)
  l <- fit_local_kernel(x$distance,group=x$group)
  m <- f$annual_mean
  g <- transport_crps(f,y)
  local <- transfer_score(l,y,1)
  stopifnot(max(abs(local[,"gamma"]-g$gamma))<1e-8*m)
  K <- bg_cost(f,m)
  J <- bg_local_cost(l,m)
  base <- data.frame(gamma=g$gamma,transport=g$transport,local=local[,"transfer"],
                     stable=transport_crps(s,y)$transport)
  base$gain <- g$gain
  base$local_gain <- g$gamma-base$local
  base$stable_gain <- g$gamma-base$stable
  base$vs_local <- base$gain-base$local_gain
  base$alignment <- g$gain+K
  base$cost <- K
  base$local_alignment <- base$local_gain+J
  base$local_cost <- J
  base$delta_align <- base$alignment-base$local_alignment
  base$delta_cost <- K-J
  if(mean(y)>0) {
    base$aligned_mean_gain <- transport_crps(bg_scale(f,mean(y)),y)$gain
    a <- transfer_score(bg_scale(l,mean(y)),y,1)
    base$aligned_mean_local <- a[,"gamma"]-a[,"transfer"]
  } else base$aligned_mean_gain <- base$aligned_mean_local <- NA_real_
  stopifnot(max(abs(base$vs_local-base$delta_align+base$delta_cost))<1e-8*m)
  collect <- function(ii,part) {
    if(!any(ii)) return(NULL)
    b <- base[ii,]
    data.frame(dataset=z$dataset[1],series=z$series[1],mode=part,fold=fold,
       train=nrow(x),test=nrow(b),groups=f$fit$groups,calibration_n=f$fit$calibration_n,
       effective=f$fit$calibration_groups,lambda=f$fit$lambda,
       train_gain=f$fit$training_gain,train_max_fraction=max(x$distance)/sum(x$distance),
       predicted=m,held_mean=mean(y[ii]),positive=f$parameters$positive,
       as.data.frame(as.list(colMeans(b[bg_fields]))))
  }
  rbind(collect(rep(TRUE,length(y)),mode),
        if(mode=="cv") collect(z$set[te]=="test","cv_holdout_rows") else NULL)
}

bg_direct_summary <- function(rows) {
  ser <- bg_bind(lapply(bg_groups(rows,c("dataset","series","mode")),function(u) {
    n <- sum(u$test)
    a <- vapply(u[bg_fields],weighted.mean,numeric(1),w=u$test)
    s <- vapply(u[bg_fields],function(v)weighted.mean(v/u$predicted,u$test),numeric(1))
    z <- cbind(u[1,c("dataset","series","mode")],test=n,raw_gamma=unname(a["gamma"]),
       vs_gamma=unname(a["gain"]/a["gamma"]),vs_old=unname(a["vs_local"]/a["local"]),
       local_vs_gamma=unname(a["local_gain"]/a["gamma"]),
       common_gap=unname(a["vs_local"]/a["gamma"]),
       common_align=unname(a["delta_align"]/a["gamma"]),
       common_cost=unname(a["delta_cost"]/a["gamma"]),
       common_stable=unname(a["stable_gain"]/a["gamma"]),as.data.frame(as.list(s)))
    z
  }))
  fields <- setdiff(names(ser),c("dataset","series","mode","test","raw_gamma"))
  src <- aggregate(ser[fields],ser[c("dataset","mode")],mean)
  tab <- aggregate(src[fields],src["mode"],mean)
  tab$pooled_gamma <- tab$gain/tab$gamma
  tab$pooled_local <- tab$vs_local/tab$local
  tab$pooled_baseline <- tab$local_gain/tab$gamma
  list(series=ser,studies=src,metrics=tab)
}

bg_direct <- function() {
  d <- risk_data()
  split <- read.csv("docs/risk-test-split.csv",
              colClasses=c("character","character","character","character","integer"))
  key <- function(z) paste(z$dataset,z$series,z$group,sep="/")
  d$set <- split$set[match(key(d),key(split))]
  stopifnot(!anyNA(d$set),!anyDuplicated(key(split)),sum(d$set=="test")==2443L)
  d$cv <- NA_integer_
  for(z in bg_groups(d,c("dataset","series"))) {
    mask <- d$dataset==z$dataset[1] & d$series==z$series[1]
    g <- if(z$dataset[1]=="Sunyer2013") d$group[d$dataset=="Sunyer2013"] else z$group
    u <- sort(unique(g),method="radix")
    d$cv[mask] <- 1L+(match(z$group,u)-1L)%%min(length(u),5L)
  }
  rows <- bg_bind(lapply(bg_groups(d,c("dataset","series")),function(z) {
    cv <- bg_bind(lapply(sort(unique(z$cv)),function(k)
      bg_fold(z,z$cv!=k,z$cv==k,"cv",k)))
    rbind(cv,bg_fold(z,z$set=="train",z$set=="test","holdout",1L))
  }))
  archive <- subset(read.csv("docs/risk-new-folds.csv"),mode=="group")
  for(model_id in c("gamma","transport","local","stabilized")) {
    ref <- subset(archive,model==model_id,select=c(dataset,series,fold,crps))
    test <- merge(subset(rows,mode=="cv"),ref,by=c("dataset","series","fold"))
    field <- if(model_id=="stabilized") "stable" else model_id
    stopifnot(nrow(test)==96L,max(abs(test[[field]]/test$crps-1))<1e-7)
  }
  ans <- bg_direct_summary(rows)
  s <- subset(ans$studies,mode=="holdout")
  ref <- read.csv("docs/risk-test-study.csv")
  check <- merge(s,ref,by="dataset")
  base <- merge(s,read.csv("docs/risk-stability-study.csv"),by="dataset")
  stopifnot(nrow(s)==11L,nrow(base)==11L,
            max(abs(check$gain.x/11-check$gain.y))<1e-9,
            max(abs(base$local.x-base$local.y))<1e-8,
            max(abs(base$stable-base$transport.y))<1e-8)
  hold <- subset(rows,mode=="holdout")
  cv <- subset(rows,mode=="cv")
  stopifnot(sum(cv$test)==5158L,sum(hold$test)==2443L)
  for(m in c("cv","holdout")) {
    z <- subset(rows,mode==m)
    ns <- table(unique(z[c("dataset","series")])$dataset)
    z$weight <- if(m=="cv") z$test/ave(z$test*z$gamma,z$dataset,z$series,FUN=sum) else 1/z$predicted
    z$weight <- z$weight/11/as.numeric(ns[z$dataset])
    z$stratum <- ifelse(z$effective<=1+1e-8,"one",
                       ifelse(z$effective<3,"between_1_3",ifelse(z$effective<6,"3_to_6","at_least_6")))
    g <- bg_bind(lapply(split(z,z$stratum),function(v) {
      u <- colSums(v[bg_fields]*v$weight)
      data.frame(mode=m,stratum=v$stratum[1],folds=nrow(v),
               adverse=sum(v$alignment<=0),overshoot=sum(v$alignment>0 & v$gain<0),
               as.data.frame(as.list(u)))
    }))
    if(m=="cv") ans$strata <- g else ans$strata <- rbind(ans$strata,g)
  }
  ans$limits <- bg_bind(lapply(split(ans$strata,ans$strata$mode),function(g) {
    L <- sum(g$alignment)
    K <- sum(g$cost)
    t <- min(1,max(0,L/(2*K)))
    old <- sum(g$local_gain)
    stopifnot(abs(sum(g$gain)-L+K)<1e-10)
    data.frame(mode=g$mode[1],alignment=L,cost=K,gain=L-K,
               hindsight_multiplier=t,ceiling=t*L-t^2*K,
               local_gain=old,ceiling_minus_local=t*L-t^2*K-old)
  }))
  stopifnot(max(abs(ans$limits$gain-c(.00485971548907961,-.00212378544412975)))<1e-8)
  c(list(folds=rows),ans)
}

# Previous US power fit and four-cohort scale trend, crossed with both shapes.
bg_geometry <- function(x,setup,recent,trend=FALSE) {
  if(trend) {
    years <- sort(unique(x$year))[-(1:4)]
    lagged <- lapply(years,function(j) {
      d <- x[x$year==j,]
      d$d/cohort_scale(x[x$year<j,],d$t)
    })
  } else lagged <- lapply(setup$folds,function(d)d$z[d$z>0])
  z <- unlist(lagged,use.names=FALSE)
  id <- rep(seq_along(lagged),lengths(lagged))
  w <- rep(1/length(z),length(z))
  if(recent) {
    decay <- 2^((id-max(id))/max(2,sqrt(max(id))))
    w <- (w+decay/sum(decay))/2
  }
  data.frame(origins=length(lagged),n_cal=length(z),avg_z=sum(z*w),
             eff=1/sum(rowsum(w,id)^2),max_mass=max(rowsum(w,id)))
}
bg_aggregate <- function(y,group) {
  columns <- c("projected","observed","gamma","transport","gain","alignment","cost",
               "aligned_mean_gain","avg_z","eff","n_cal","origins","max_mass")
  bg_bind(lapply(bg_groups(y,group),function(d) {
    x <- vapply(d[columns],weighted.mean,numeric(1),w=d$test)
    data.frame(d[1,group],n=sum(d$test),negative=sum(d$adverse),over=sum(d$overshoot),
         as.data.frame(as.list(x)),relative=unname(x["gain"]/x["gamma"]))
  }))
}
bg_us <- function() {
  z <- read_lyde()
  hist <- read.csv("docs/risk-radial-years.csv")
  joint <- read.csv("docs/risk-trend-years.csv")
  key <- c("endpoint","mode","recent","cut","year")
  base <- subset(hist,power=="estimate" & endpoint!="sweden")
  stopifnot(nrow(base)==32L,nrow(joint)==32L)
  previous <- merge(base,joint,by=key,suffixes=c("",".trend"))
  outcomes <- lapply(c(lyde_present="lyde_present",lyde_established="lyde_established"),
                     function(e) radial_events(z,e))
  jobs <- unique(previous[c("endpoint","cut","recent")])
  years <- bg_bind(lapply(seq_len(nrow(jobs)),function(i) {
    a <- jobs[i,]
    d <- outcomes[[a$endpoint]]
    x <- d[d$year<=a$cut,]
    setup <- .transfer_setup(x$d,x$t,NULL,x$year,a$recent,"estimate")
    old <- .transport_fit(setup,TRUE,a$recent)
    trend <- trend_fit(x,a$recent)
    g0 <- bg_geometry(x,setup,a$recent)
    g1 <- bg_geometry(x,setup,a$recent,TRUE)
    u <- previous[previous$endpoint==a$endpoint & previous$recent==a$recent &
                    previous$cut==a$cut,]
    bg_bind(lapply(seq_len(nrow(u)),function(j) {
      r <- u[j,]
      y <- d[d$year==r$year,]
      m0 <- old$annual_mean*y$t[1]^old$parameters$power
      m1 <- cohort_scale(x,y$t[1])
      one <- function(f,m,mode,g) {
        tab <- bg_score(f,y$d,m)
        stopifnot(tab$cells==g$n_cal,abs(g$eff-tab$effective)<1e-7)
        meta <- r[key]
        rownames(meta) <- NULL
        cbind(meta,train=nrow(x),test=nrow(y),variant=mode,g,tab)
      }
      aa <- one(old,m0,"base",g0)
      ab <- one(old,m1,"scale",g0)
      ba <- one(trend,m0,"shape",g1)
      bb <- one(trend,m1,"both",g1)
      stopifnot(r$test==nrow(y),r$n==nrow(y),max(abs(c(
        aa$transport-r$transport,aa$gamma-r$gamma,
        ab$transport-r$trend_transport,ab$gamma-r$trend_gamma,
        bb$transport-r$transport.trend,bb$gamma-r$gamma.trend,
        m0-r$mean_km,m1-r$trend_mean)))<1e-7)
      rbind(aa,ab,ba,bb)
    }))
  }))
  ids <- c("endpoint","mode","recent")
  summary <- bg_aggregate(years,c(ids,"variant"))
  changes <- bg_bind(lapply(bg_groups(summary,ids),function(d) {
    v <- function(u) d$gain[d$variant==u]
    p <- v("base"); q <- v("scale"); r <- v("shape"); s <- v("both")
    data.frame(d[1,ids],base=p,scale_only=q,refit_only=r,both=s,
      change=s-p,scale_effect=(q-p+s-r)/2,shape_effect=(r-p+s-q)/2,
      gamma_improvement=d$gamma[d$variant=="base"]-d$gamma[d$variant=="both"],
      transport_improvement=d$transport[d$variant=="base"]-d$transport[d$variant=="both"])
  }))
  stopifnot(nrow(changes)==8L,max(abs(changes$scale_effect+changes$shape_effect-changes$change))<1e-8)
  late <- subset(years,variant=="both")
  late$contribution <- late$gain*late$test/ave(late$test,late$endpoint,late$mode,late$recent,FUN=sum)
  cohorts <- aggregate(late[c("test","projected","observed","gain","alignment","cost",
                            "aligned_mean_gain","contribution")],late[c("endpoint","year")],mean)
  list(us_years=years,us=summary,changes=changes,cohorts=cohorts)
}

bg_sweden <- function(path) {
  raw <- readxl::read_excel(path,sheet="Data for all years")
  d <- data.frame(year=raw[[1]],d=raw[[3]]/1000)
  x <- subset(d,year%in%1989:1990)
  u <- subset(d,year%in%2008:2010)
  ref <- subset(read.csv("docs/risk-radial-summary.csv"),endpoint=="sweden")
  bg_bind(lapply(c(.5,.75,1),function(p) {
    setup <- .transfer_setup(x$d,10,NULL,x$year,FALSE,p)
    a <- .transport_fit(setup,TRUE,FALSE)
    b <- .transport_fit(setup,FALSE,FALSE)
    g <- bg_geometry(x,setup,FALSE)
    stopifnot(a$fit$calibration_n==75,nrow(x)==108,nrow(u)==233,
              abs(a$fit$calibration_groups-1)<1e-9,g$origins==1L)
    r <- ref[as.numeric(ref$power)==p,]
    one <- function(f,kind) {
      q <- bg_score(f,u$d,f$annual_mean*30^p)
      q$calibration_ratio <- if(kind=="forward") g$avg_z else 1
      q$target_ratio <- mean(u$d[u$d>0])*f$parameters$positive/q$projected
      stopifnot(abs(q$gamma-r$gamma)<1e-8,
        abs(q$transport-if(kind=="forward") r$transport else r$static)<1e-8)
      cbind(power=p,variant=kind,q)
    }
    rbind(one(a,"forward"),one(b,"static"))
  }))
}

if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  path <- if(length(args)) args[1] else "../analysis/metrioptera/data/Roeselii_invasion_data.xlsx"
  out <- c(bg_direct(),bg_us(),list(sweden=bg_sweden(path)))
  for(n in names(out)) write.csv(out[[n]],paste0("docs/block-gap-",n,".csv"),row.names=FALSE)
  print(out$metrics,digits=6,row.names=FALSE)
  print(out$changes,digits=6,row.names=FALSE)
  print(out$sweden,digits=6,row.names=FALSE)
}
