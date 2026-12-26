# Post-hoc diagnostics for the archived block panel only.
# From project root: Rscript --vanilla docs/cohort-gap.R
source("docs/block-evaluation.R", encoding="UTF-8")
cg_tol <- 1e-10
cg_grid <- c(.0002, .0004, .001, .002, .01, .08, 1)
cg_save <- function(d,nm) write.csv(d,paste0("docs/cohort-gap-",nm,".csv"),row.names=FALSE)
cg_bind <- function(x) do.call(rbind,x)
cg_rows <- function(z,keys,fun) cg_bind(lapply(split(z,combo(z,keys)),fun))
cg_cap <- function(h,d) if(any(d<0)) min(-.99*h$b[d<0]/d[d<0]) else Inf
cg_best <- function(L,K,cap=Inf) {
  c0 <- pmin(cap,pmax(0,L/(2*pmax(K,1e-30))))
  ifelse(K>1e-17,c0,0)
}
cg_gain <- function(L,K,c) c*(L-c*K)

# Integral of (S_spectral - S_gamma) * (S_local - S_gamma), multiplied by p.
# The continuous positive local survivor is affine between its knots.
# The spectral change is affine in S_gamma in each probability interval.
cg_cross <- function(h,d,u) {
  knots <- sort(unique(c(h$q[is.finite(h$q)],u$local$knots)))
  k <- h$shape
  x <- knots[-length(knots)]
  y <- knots[-1L]
  G0 <- .speed_integral(knots,k,1)
  G1 <- ((1+1/k)*pgamma(knots,k+2,rate=k)+
           knots^2*pgamma(knots,k,rate=k,lower.tail=FALSE))/2
  i <- findInterval(x,h$q)
  B <- d[i]/h$b[i]
  A <- c(rev(cumsum(rev(d))),0)[i+1L]-B*(1-h$u[i+1L])
  j <- findInterval(x,u$local$knots)
  v <- u$local$slope[j]
  a <- u$local$survival[j]-u$local$knots[j]*v
  integral <- sum(A*(y-x)*(a+v*(x+y)/2)+B*(a*diff(G0)+v*diff(G1)))
  u$positive*u$share*(integral-sum(d*(h$H%*%h$b)))
}

# Maximum common multiplier constrained by the 1% bin floor and the original
# pointwise budget. The lower score returned by transport_crps has a 1e-10 pad.
cg_budget <- function(Lmin,K,B) {
  if(K<1e-17) return(Inf)
  2*B/(sqrt(Lmin^2+4*K*B)-Lmin)
}

cg_fit <- function(d,mode) {
  years <- sort(unique(d$year))
  later <- mode=="later"
  if(later && (length(years)<2L || anyNA(d$year))) return(NULL)
  tr <- if(later) d$year<=years[floor(2*length(years)/3)] else d$rank%%2==1
  x <- d[tr,]
  y <- d[!tr,]
  if(later) stopifnot(max(x$year)<min(y$year)) else stopifnot(!any(x$group%in%y$group))
  ny <- if(later) length(unique(x$year)) else 0
  timed <- later && ny>1L
  g <- if(!timed) x$group
  yr <- if(timed) x$year
  a <- .transfer_setup(x$distance,1,g,yr,timed,1)
  f <- .block_fit(a,timed,timed)
  peak <- .block_fit(a,timed,timed,"peak")
  local <- fit_local_kernel(x$distance,group=g,year=yr)
  p <- a$s$p
  r <- a$s$m
  h <- f$parameters$basis
  m <- .block_moments(a,timed,timed,h)
  u <- local$parameters
  stopifnot(max(abs(c(local$annual_mean/r-1,u$positive-p,u$shape-a$k)))<1e-9)
  M <- function(y) matrix(.transport_m(y*p/r,h),nrow=length(y))
  b <- h$b
  Q <- drop(h$H%*%b)
  ds <- f$parameters$weights-b
  dp <- peak$parameters$weights-b
  K <- function(d) p*sum(d*(h$H%*%d))
  L <- function(d,M) 2*(drop(M%*%d)-p*sum(Q*d))
  Ks <- K(ds)
  Kp <- K(dp)
  Kl <- p*u$share^2*(u$local$c0+.transfer_gc(u$shape)-2*u$cross)
  Sl <- cg_cross(h,ds,u)
  stopifnot(Ks>=0,Kp>=0,Kl>=0, Sl^2<=Ks*Kl+1e-12)
  cosSL <- if(Ks*Kl>1e-20) Sl/sqrt(Ks*Kl) else NA_real_
  z <- y$distance*p/r
  yy <- M(y$distance)
  s <- transport_crps(f,y$distance)
  t <- transport_crps(peak,y$distance)
  l <- transfer_score(local,y$distance,1)
  gamma <- s$gamma/r
  Ls <- L(ds,yy)
  Lp <- L(dp,yy)
  Ll <- 2*u$share*(.transfer_piece(z,u$local,TRUE)-.speed_integral(z,a$k,1)+
                       p*(.transfer_gc(a$k)-u$cross))
  stopifnot(max(abs(gamma-l[,"gamma"]/r),abs(gamma-t$gamma/r),
                abs(Ls-Ks-s$gain/r),abs(Lp-Kp-t$gain/r),
                abs(Ll-Kl-gamma+l[,"transfer"]/r))<1e-8)
  minS <- s$lower[1]/r+1e-10
  minP <- t$lower[1]/r+1e-10
  capS <- cg_cap(h,ds)
  capP <- cg_cap(h,dp)
  peak_bind <- if(Kp<1e-17) "flat" else if(abs(minP+.0002)<1e-9) "budget" else
    if(abs(capP-1)<1e-7) "mass" else "training"
  active <- m$ne>1+1e-9 && m$n>=3L
  original <- if(active) .block_spectral(h,m,timed)$w-b else b*0
  ts <- if(timed) (m$ne-1)/(m$ne+1)*m$n/(m$n+12) else
    (m$ne-1)/(m$ne-1+.125)*m$n/(m$n+10)
  ts <- max(0,ts)
  trust <- f$fit$trust
  stopifnot(max(abs(ds-trust*original))<1e-10,trust<=ts+1e-10)
  # Single-factor comparisons: the original spectral direction with the final
  # budget limiter removed, or with trust set to one but the limiter retained.
  raw <- if(trust>0) 1/trust else 1
  harm_raw <- (Ks*raw-(minS+Ks))*raw
  notrust <- raw * if(harm_raw>.08) .08/harm_raw else 1
  nobudget <- if(trust>0) ts/trust else 1
  # No scores are involved in the choice of these directions. All parameters
  # of the shared Gamma and its training moments remain frozen.
  alt <- lapply(cg_grid,function(B) {
    if(active) .block_peak(h,m,p,B)$w-b else 0*b
  })
  stopifnot(max(abs(alt[[1]]-dp))<1e-12)
  ids <- if(later) y$year else rep(0,nrow(y))
  nn <- as.numeric(table(ids)[as.character(ids)])
  wt <- 1/nn/length(unique(ids))
  # Separate shift in the positive fraction, positive mean and residual shape,
  # using the same ordering as block-diagnose.R for all three kernels.
  part <- function(gain,at0,recenter) {
    ix <- y$distance>0
    q <- sum(wt[ix])
    stopifnot(q>0)
    k <- r/p/(sum(wt*y$distance)/q)
    A <- weighted.mean(gain[ix],wt[ix])-at0
    B <- weighted.mean(recenter(y$distance[ix]*k),wt[ix])-at0
    c(zero=(q-p)*A,scale=p*(A-B),shape=at0+p*B)
  }
  tr_gain <- function(d,v) L(d,M(v))-K(d)
  sr <- part(Ls-Ks,tr_gain(ds,0),function(v) tr_gain(ds,v))
  pr <- part(Lp-Kp,tr_gain(dp,0),function(v) tr_gain(dp,v))
  lr0 <- function(v) { sc <- transfer_score(local,v,1); (sc[,"gamma"]-sc[,"transfer"])/r }
  lr <- part(Ll-Kl,lr0(0),lr0)
  stopifnot(max(abs(c(sum(sr),sum(pr),sum(lr))-c(sum(wt*Ls)-Ks,sum(wt*Lp)-Kp,sum(wt*Ll)-Kl)))<1e-8)
  # Empirical risk of assigning the score-weighted test CDF itself.
  empirical <- function(y,w) {
    j <- order(y)
    w <- w[j]/sum(w)
    sum(w*y[j]*(2*cumsum(w)-1-w))/r
  }
  floor_series <- empirical(y$distance,wt)
  # Series-level constant terms repeat across frozen years.
  meta <- data.frame(d[1,c("dataset","panel","series")],mode=mode,
         train=nrow(x),years=ny,cutoff=if(later) max(x$year) else NA,
         n_forward=m$nf,n_cal=m$n,ne=m$ne,trust=trust,pre_cap_trust=ts,
         horizon=if(!later) "fixed" else if(ny==1) "one" else if(ny==2) "two" else "many",
         p=p,r=r,k=a$k,cosSL=cosSL,cross=Sl,
         capS=capS,capP=capP,capL=1/u$share,safeS=min(capS,cg_budget(minS+Ks,Ks,.08)),
         safeP=min(capP,cg_budget(minP+Kp,Kp,.0002)),
         s_bound=minS,p_bound=minP,binding=peak_bind,
         s_zero=sr[1],s_scale=sr[2],s_shape=sr[3],
         l_zero=lr[1],l_scale=lr[2],l_shape=lr[3],
         p_zero=pr[1],p_scale=pr[2],p_shape=pr[3],floor_series=floor_series,
         row.names=NULL)
  rows <- cg_bind(lapply(split(seq_along(ids),ids),function(i) {
    Z <- mean(Ls[i]); T <- mean(Lp[i]); U <- mean(Ll[i])
    data.frame(meta,test_year=ids[i[1]],ahead=match(ids[i[1]],sort(unique(ids))),
       test=length(i),gamma=mean(gamma[i]),floor_year=empirical(y$distance[i],wt[i]),
       sL=Z,sK=Ks,s=Z-Ks,pL=T,pK=Kp,peak=T-Kp,lL=U,lK=Kl,l=U-Kl,
       gap=(Z-Ks)-(U-Kl),s_nobudget=cg_gain(Z,Ks,nobudget),
       s_notrust=cg_gain(Z,Ks,notrust),s_raw=cg_gain(Z,Ks,raw))
  }))
  budgets <- cg_bind(lapply(seq_along(cg_grid),function(j) {
    v <- alt[[j]]
    q <- K(v)
    B <- cg_grid[j]
    # Keep the old j and scale along that ray, capped by its converged
    # training solution. Reconstruct its training penalty once from dp.
    if(Kp>1e-17) {
      U <- sum(dp*(m$t-Q))-sqrt(sum((m$e%*%dp)^2))
      c0 <- min(capP,cg_budget(minP+Kp,Kp,B),max(0,U*p/Kp))
    } else c0 <- 0
    data.frame(meta[,c("panel","dataset","series","mode")],budget=B,
       gamma=sum(wt*gamma), peak_L=sum(wt*L(v,yy)),peak_K=q,
       peak=sum(wt*L(v,yy))-q, same_peak=cg_gain(sum(wt*Lp),Kp,c0),
       same_direction=as.numeric(identical(which(v>0),which(dp>0)) &&
                            identical(which(v<0),which(dp<0))),
       peak_floor= -2*p*sum(v*Q)-q,old_factor=c0)
  }))
  stopifnot(abs(budgets$peak[1]-budgets$same_peak[1])<1e-9,
            all(budgets$peak_floor>=-cg_grid-1e-8))
  list(rows=rows,budgets=budgets)
}


# Nested study summaries use equal years, equal series, then equal studies.
# All score columns (including changes) in detailed tables are dimensionless.
cg_summarise <- function(rows,budgets) {
  cn <- read.csv("docs/block-clusters.csv")
  stopifnot(min(rows$sK,rows$lK,rows$pK)>1e-17)
  rs <- sqrt(rows$sK)
  rl <- sqrt(rows$lK)
  aspec <- rows$sL/(2*rs)
  aloc <- rows$lL/(2*rl)
  rows$direction <- (rs+rl)*(aspec-aloc)
  rows$amplitude <- (rs-rl)*(aspec+aloc-rs-rl)
  rows$angle_cost <- 2*(rs*rl-rows$cross)
  rows$norm_cost <- (rs-rl)^2
  stopifnot(max(abs(rows$gap-rows$direction-rows$amplitude))<1e-9)
  rows$gap_zero <- rows$s_zero-rows$l_zero
  rows$gap_scale <- rows$s_scale-rows$l_scale
  rows$gap_shape <- rows$s_shape-rows$l_shape
  keys <- c("dataset","panel","mode","horizon")
  values <- c("gamma","s","peak","l","sL","sK","pL","pK","lL","lK",
    "gap","direction","amplitude","angle_cost","norm_cost","cosSL",
    "gap_zero","gap_scale","gap_shape","floor_year","floor_series","trust",
    "s_nobudget","s_notrust","s_raw")
  ser <- aggregate(rows[values],rows[c(keys,"series")],mean)
  stopifnot(max(abs(ser$gap-ser$gap_zero-ser$gap_scale-ser$gap_shape))<1e-8)
  # Multi-series studies can only be scaled until the first series hits a bound.
  caps <- aggregate(rows[c("safeS","safeP","capS","capP","capL")],rows[keys],min)
  study <- merge(merge(aggregate(ser[values],ser[keys],mean),caps,by=keys),cn,by="dataset")
  stopifnot(nrow(study)==86L)
  cg_save(rows,"folds")
  cg_save(study,"studies")
  # Roster fixed, only comparison within studies with multiple future years.
  part <- subset(rows,mode=="later")
  part$nt <- ave(part$ahead,part$dataset,part$series,FUN=max)
  part <- part[part$nt>1L,]
  part$window <- ifelse(part$ahead==1L,"first","later")
  per <- aggregate(part[c("gamma","s","peak","l","gap","direction","amplitude")],
                   part[c("dataset","window","series","horizon")],mean)
  after <- aggregate(per[c("gamma","s","peak","l","gap","direction","amplitude")],
                     per[c("dataset","window","horizon")],mean)
  cg_save(after,"windows")
  splitset <- list(fixed=subset(study,mode=="fixed"),later=subset(study,mode=="later"))
  for(h in c("one","two","many")) splitset[[h]] <- study[study$horizon==h,]
  for(t in c("fixed","later")) for(s in c("field","gps"))
    splitset[[paste(t,s,sep="_")]] <- study[study$mode==t & study$panel==s,]
  scaled <- function(z,m) {
    L <- z[[paste0(m,"L")]]
    K <- z[[paste0(m,"K")]]
    u <- if(m=="s") z$safeS else if(m=="p") z$safeP else z$capL
    A <- mean(L); B <- mean(K); G <- mean(z$gamma)
    c0 <- cg_best(A,B)
    c1 <- min(c0,min(u))
    data.frame(model=m,studies=nrow(z),wins=sum(L-K>cg_tol),
      wrong=sum(L<0),overshoot=sum(L>=0 & L<K),below_optimum=sum(L>2*K),
      L=100*A/G,K=100*B/G,net=100*(A-B)/G,
      won_gain=100*sum((L-K)[L>K])/sum(z$gamma),
      wrong_gain=100*sum((L-K)[L<0])/sum(z$gamma),
      overshoot_gain=100*sum((L-K)[L>=0 & L<K])/sum(z$gamma),unconstrained_c=c0,
      upper=100*cg_gain(A,B,c0)/G,safe_cap=min(u),safe_c=c1,
      safe_gain=100*cg_gain(A,B,c1)/G,twice=100*cg_gain(A,B,2)/G)
  }
  scale <- cg_bind(lapply(names(splitset),function(g)
    cg_bind(lapply(c("s","p","l"),function(m) data.frame(stratum=g,scaled(splitset[[g]],m))))))
  cg_save(scale,"multipliers")
  gaps <- cg_bind(lapply(names(splitset),function(g) {
    z <- splitset[[g]]
    y <- rows[rows$dataset%in%z$dataset & rows$mode==z$mode[1],]
    v <- unique(y[c("dataset","series","binding","trust","pre_cap_trust")])
    gain <- c("s","peak","l","gap","direction","amplitude","gap_zero","gap_scale",
      "gap_shape","s_nobudget","s_notrust","s_raw","angle_cost","norm_cost")
    data.frame(stratum=g,n=nrow(z),series=nrow(v),wins_local=sum(z$gap>cg_tol),
      raw_wins_local=sum(z$s_raw>z$l+cg_tol),notrust_wins_local=sum(z$s_notrust>z$l+cg_tol),
      gamma=mean(z$gamma),gap_sum=sum(z$gap),s_vs_local=100*sum(z$gap)/sum(z$gamma-z$l),
      mean_cos=mean(z$cosSL),trust=mean(z$trust),s_cap=sum(v$trust<v$pre_cap_trust-1e-10),
      peak_cap=sum(v$binding=="budget"),mass_cap=sum(v$binding=="mass"),
      gamma_empirical=mean(z$gamma-z$floor_series),
      empirical_capture=mean(z$s)/mean(z$gamma-z$floor_series),
      as.list(100*colMeans(z[gain])/mean(z$gamma)))
  }))
  cg_save(gaps,"gaps")
  # Leave one whole pre-existing dependence cluster out. Retain original
  # study weights. Approximate uncertainty is descriptive, not a new test.
  influence <- list()
  for(g in c("fixed","later","one","two","many")) {
    z <- splitset[[g]]
    z$raw_gap <- z$s_raw-z$l
    for(m in c("s","l","peak","gap","direction","amplitude","s_raw","s_notrust","raw_gap")) {
      ratio <- function(v) 100*sum(v[[m]])/sum(v$gamma)
      a <- ratio(z)
      k <- unique(z$cluster)
      leave <- vapply(k,function(i) ratio(z[z$cluster!=i,]),numeric(1))
      se <- sqrt((length(k)-1)*mean((leave-mean(leave))^2))
      influence[[length(influence)+1L]] <- data.frame(stratum=g,metric=m,n=nrow(z),clusters=length(k),
         pct=a,se=se,min=min(leave),min_omit=k[which.min(leave)],
         max=max(leave),max_omit=k[which.max(leave)])
    }
  }
  cg_save(cg_bind(influence),"influence")
  # First hold the original peak direction and only relax amplitude. Then
  # compare with retraining the old single-peak selector at each same budget.
  cg_save(budgets,"budget")
  a <- aggregate(budgets[c("gamma","peak","same_peak","peak_L","peak_K")],
                 budgets[c("mode","dataset","budget")],mean)
  budget <- cg_rows(a,c("mode","budget"),function(z) {
    sel <- budgets[budgets$mode==z$mode[1] & budgets$budget==z$budget[1],]
    data.frame(mode=z$mode[1],budget=z$budget[1],studies=nrow(z),
      fixed_direction=100*sum(z$same_peak)/sum(z$gamma),
      retrained=100*sum(z$peak)/sum(z$gamma),
      wins=sum(z$peak>cg_tol),series=nrow(sel),switches=sum(!sel$same_direction),
      worst_case=max(-sel$peak_floor),worst_observed=min(z$peak))
  })
  cg_save(budget[order(budget$mode,budget$budget),],"peak")
  print(gaps[1:5,c("stratum","n","wins_local","s","peak","l","gap","direction","amplitude")],
    digits=6,row.names=FALSE)
}

cg_run <- function() {
  d <- rbind(block_data("field"),block_data("gps"))
  stopifnot(nrow(d)==12002L,length(unique(d$dataset))==49L)
  split0 <- cg_bind(lapply(c("field","gps"),function(a)
    read.csv(paste0("docs/block-",a,"-split.csv"),colClasses=c(group="character"))))
  now <- unique(d[c("dataset","series","group","rank")])
  stopifnot(nrow(now)==nrow(split0),nrow(merge(now,split0,by=names(now)))==nrow(now))
  lst <- list()
  for(v in split(d,d$k)) for(mode in c("fixed","later")) {
    z <- cg_fit(v,mode)
    if(!is.null(z)) lst[[length(lst)+1L]] <- z
  }
  rows <- cg_bind(lapply(lst,"[[","rows"))
  budgets <- cg_bind(lapply(lst,"[[","budgets"))
  old <- rbind(read.csv("docs/block-gps-folds.csv"),read.csv("docs/block-field-folds.csv"))
  old <- old[old$mode%in%c("fixed","later"),]
  old$test_year[old$mode=="fixed"] <- 0
  m <- merge(rows,old,by=c("dataset","panel","series","test_year","mode","train","test","cutoff"))
  err <- max(abs(c(m$gamma.x-m$gamma.y/m$mean_km,
    m$s-(m$gamma.y-m$spectral)/m$mean_km,
    m$peak.x-(m$gamma.y-m$peak.y)/m$mean_km,
    m$l-(m$gamma.y-m$local)/m$mean_km)))
  stopifnot(nrow(m)==nrow(rows),nrow(m)==nrow(old),err<1e-8)
  cat("Matched archived scores:",nrow(m),"max abs error",err,"\n")
  cg_summarise(rows,budgets)
  invisible(list(rows=rows,budgets=budgets))
}
if(sys.nframe()==0L) cg_run()
