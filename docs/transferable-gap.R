# Decompose the previous panel only. Post-hoc normalisations are never predictors.
source("docs/shoulder-evaluation.R",encoding="UTF-8")
tg_old <- function(z,mode) {
  if(mode!="fixed")z <- z[!is.na(z$year),]
  years <- sort(unique(z$year))
  if(mode!="fixed"&&length(years)<2)return(NULL)
  bound <- years[floor(length(years)*2/3)]
  train <- test <- rep(TRUE,nrow(z))
  if(mode!="fixed"){train <- z$year<=bound;test <- !train}
  if(mode!="later"){train <- train&z$rank%%2==1;test <- test&z$rank%%2==0}
  x <- z[train,]; y <- z[test,]
  if(!nrow(y)||!any(x$distance>0))return(NULL)
  timed <- mode!="fixed"&&length(unique(x$year))>1
  args <- list(distance=x$distance,group=if(!timed)x$group,year=if(timed)x$year)
  a <- do.call(.transfer_setup,c(args,list(elapsed_years=1,recent=timed,power=1)))
  r <- a$s$m; p <- a$s$p
  id <- if(mode=="fixed")rep(1,nrow(y))else y$year
  wt <- 1/as.numeric(table(id)[as.character(id)])/length(unique(id))
  q <- sum(wt[y$distance>0])
  ratio <- if(q>0)sum(wt*y$distance)*p/(r*q) else 1
  f <- .mid_fit(a,timed,timed)
  neutral <- .mid_fit(a,timed,timed,focus=FALSE)
  local <- do.call(fit_local_kernel,args)
  at <- function(v) {
    b <- transport_crps(f,v)
    l <- transfer_score(local,v,1,.6)
    cbind(gamma=b$gain/r,local=(l[,"transfer"]-b$transport)/r,
      focus=(transport_crps(neutral,v)$transport-b$transport)/r)
  }
  s <- at(c(y$distance,y$distance/ratio,0))
  n <- nrow(y)
  zs <- s[2*n+1L,]
  gain <- drop(crossprod(wt,s[seq_len(n),,drop=FALSE]))
  # Share of gains due to zeros, movement probability, conditional scale and residual shape.
  H <- if(q>0)(gain-zs)/q else rep(NA,3L)
  H0 <- if(q>0)(drop(crossprod(wt,s[n+seq_len(n),,drop=FALSE]))-zs)/q else H
  # Sensitivity: fit a common in-sample shape with the same training means and zero mass.
  full <- a$s
  full$r <- rep(r,nrow(x))
  full$z <- x$distance*p/r
  a$k <- .transfer_shape(list(full))
  alt <- transport_crps(.mid_fit(a,timed,timed),y$distance)
  altgain <- sum(wt*alt$gain)/r
  change <- sum(wt*(transport_crps(f,y$distance)$gamma-alt$gamma))/r
  h <- f$parameters$basis
  span <- .mid_width(a$s,f$parameters$shape,f$fit$width)
  v <- a$s$center
  u <- pgamma(v,h$shape,rate=h$shape)
  idx <- u>=.5 & u<=.9
  mass <- function(m)sum(m$parameters$weights[h$u[-1]>.5&h$u[-1]<=.9])
  data.frame(dataset=z$dataset[1],series=z$series[1],mode=mode,train=nrow(x),test=nrow(y),
    distinct_positive=length(unique(signif(v,9))),train_positive=length(v),ne=f$fit$effective_groups,
    q=q,p=p,km_test_over_train=sum(wt*y$distance)/r,
    positive_ratio=if(q>0)ratio else NA,k=h$shape,pooled_k=a$k,pooled_gain=altgain,
    pooled_baseline_improvement=change,middle_n=sum(idx),clipped=sum(idx & (span/v<=.0150001|span/v>=.899999)),
    middle_mass=mass(f),neutral_mass=mass(neutral),l1=sum(abs(f$parameters$weights-neutral$parameters$weights)),
    method=names(gain),gain=gain,zeros=(1-q)*zs,positive=q*H+q*zs,
    frequency=(q-p)*H,scale=p*(H-H0),shape=zs+p*H0,row.names=NULL)
}
if(sys.nframe()==0L){
  z <- shoulder_data()
  d <- do.call(rbind,lapply(split(z,z$k),function(x)do.call(rbind,lapply(c("fixed","later","both"),function(m)tg_old(x,m)))))
  ref <- read.csv("docs/shoulder-fresh-series.csv")
  q <- merge(d,ref,by=c("dataset","series","mode"))
  stopifnot(nrow(q)==nrow(d),nrow(q)==3*sum(ref$mode%in%c("fixed","later","both")),
    max(abs(q$gain+q$shoulder-ifelse(q$method=="local",q$local,ifelse(q$method=="gamma",q$gamma,q$no_focus))))<1e-9,
    max(abs(q$gain-q$frequency-q$scale-q$shape),na.rm=TRUE)<1e-9)
  write.csv(d,"docs/transferable-gap.csv",row.names=FALSE)
  print(subset(d,method=="gamma"&dataset%in%c("arctic_tern","steller_sea_lion")),digits=4,row.names=FALSE)
}
