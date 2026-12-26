# Post-hoc decomposition of the archived seventeen studies only.
# Run from the project root: Rscript --vanilla docs/shoulder-gap.R
source("docs/cohort-tail.R", encoding="UTF-8")
sg_models <- c("envelope","spectral","transport","exponential","local")
sg_save <- function(x,name) write.csv(x,paste0("docs/shoulder-gap-",name,".csv"),row.names=FALSE)
sg_series <- function(z,mode) {
  yrs <- sort(unique(z$year))
  late <- mode=="later"
  if(late && (length(yrs)<2L || anyNA(z$year))) return(NULL)
  tr <- if(late) z$year<=yrs[floor(2*length(yrs)/3)] else z$rank%%2==1
  x <- z[tr,]; y <- z[!tr,]
  timed <- late && length(unique(x$year))>1L
  yr <- if(timed) x$year
  group <- if(!timed) x$group
  a <- .transfer_setup(x$distance,1,group,yr,timed,1)
  fits <- list(.envelope_fit(a,timed,timed),.block_fit(a,timed,timed),
               .transport_fit(a,timed,timed))
  local <- fit_local_kernel(x$distance,year=yr,group=group)
  p <- a$s$p; r <- a$s$m; k <- a$k
  v <- y$distance*p/r
  ids <- if(late)y$year else rep(1,nrow(y))
  wt <- 1/as.numeric(table(ids)[as.character(ids)])/length(unique(ids))
  # Additional fixed-task sensitivity: equal test groups within series.
  # Frozen future comparisons keep their original annual weighting.
  balance <- if(late) wt else 1/as.numeric(table(y$group)[as.character(y$group)])/length(unique(y$group))
  size <- as.numeric(table(y$group))/nrow(y)
  q <- sum(wt[v>0]); m <- sum(wt*v)/q
  stopifnot(q>0,abs(local$annual_mean/r-1)<1e-10,abs(local$parameters$shape-k)<1e-10)
  cut <- qgamma(tail_u,k,rate=k)
  G <- function(t) pgamma(t,k,rate=k,lower.tail=FALSE)
  I <- function(t) .speed_integral(t,k,1)
  J <- function(t) ((1+1/k)*pgamma(t,k+2,rate=k)+t^2*G(t))/2
  # Unpooled local survival U is affine on each of its knot intervals.
  # Integrate U^2 and UG exactly using I, J as primitives of G and tG.
  u <- local$parameters$local; alpha <- local$parameters$share
  locprod <- function(lo,hi) {
    if(lo>=max(u$knots)) return(c(0,0))
    t <- sort(unique(c(lo,u$knots[u$knots>lo & u$knots<hi],min(max(u$knots),hi))))
    xx <- t[-length(t)]; yy <- t[-1L]
    j <- findInterval(xx,u$knots)
    b <- u$slope[j]; a <- u$survival[j]-b*u$knots[j]
    left <- a+b*xx; right <- a+b*yy
    c(sum((yy-xx)*(left^2+left*right+right^2))/3,
      sum(a*diff(I(t))+b*diff(J(t))))
  }
  # Positive-part differences in survival F-G, with common point mass 1-p.
  S <- function(j,t) {
    if(j==4L) return(exp(-t))
    if(j==5L) return(G(t)+alpha*(.transfer_piece(t,u)-G(t)))
    h <- fits[[j]]$parameters$basis
    w <- fits[[j]]$parameters$weights
    ix <- findInterval(t,h$q,all.inside=TRUE)
    c(rev(cumsum(rev(w))),0)[ix+1L]+w[ix]*(G(t)-(1-h$u[ix+1L]))/h$b[ix]
  }
  moment <- function(j,t) {
    if(j==4L) return(-expm1(-t)-I(t))
    if(j==5L) return(alpha*(.transfer_piece(t,u,TRUE)-I(t)))
    h <- fits[[j]]$parameters$basis
    d <- fits[[j]]$parameters$weights-h$b
    drop(matrix(.transport_m(t,h),nrow=length(t))%*%d)
  }
  int <- function(f,x,y) integrate(f,x,y,abs.tol=2e-13,rel.tol=1e-10,subdivisions=500L)$value
  res <- list()
  for(i in 1:4) {
    lo <- cut[i]; hi <- cut[i+1L]
    gg <- int(function(t) G(t)^2,lo,hi)
    for(j in seq_along(sg_models)) {
      if(j==5L) {
        cross <- locprod(lo,hi)
        square <- (2*alpha-alpha^2)*gg-alpha^2*cross[1]-2*alpha*(1-alpha)*cross[2]
        cost <- p*alpha^2*(gg+cross[1]-2*cross[2])
      } else {
        knots <- if(j<=3L) fits[[j]]$parameters$basis$q else numeric()
        t <- sort(unique(c(lo,knots[knots>lo & knots<hi],hi)))
        integrate_at_knots <- function(f) sum(vapply(seq_len(length(t)-1L),function(k)
          int(f,t[k],t[k+1L]),numeric(1)))
        square <- integrate_at_knots(function(t) G(t)^2-S(j,t)^2)
        cost <- p*integrate_at_knots(function(t) (S(j,t)-G(t))^2)
      }
      D <- function(z) 2*(moment(j,pmin(z,hi))-moment(j,pmin(z,lo)))
      observed <- D(v)
      H <- sum(wt*observed)/q; H0 <- sum(wt*D(v/m))/q
      gain <- p*square+q*H
      # Signed survival calibration at the band's upper boundary, not a bin count.
      res[[length(res)+1L]] <- data.frame(z[1,c("panel","dataset","series")],
        mode=mode,train=nrow(x),test=nrow(y),train_groups=length(unique(x$group)),
        model=sg_models[j],band=i,from=tail_u[i],to=tail_u[i+1L],
        upper_km=hi*r/p,test_groups=length(size),largest_group=max(size),effective_groups=1/sum(size^2),
        p=p,q=q,train_pos_km=r/p,test_pos_km=m*r/p,mean_ratio=m,shape_k=k,
        env_trust=fits[[1]]$fit$trust,spec_trust=fits[[2]]$fit$trust,local_share=alpha,
        gamma_surv=p*G(hi),model_surv=p*S(j,hi),observed_surv=sum(wt[v>hi]),
        training_surv=sum(a$s$w[x$distance*p/r>hi]),balanced=p*square+sum(balance*observed),
        gain=gain,linear=gain+cost,cost=cost,positive=(q-p)*H,
        scale=p*(H-H0),shape=p*(square+H0),
        positive_sym=(q-p)*(H+H0)/2,scale_sym=(p+q)*(H-H0)/2)
    }
  }
  do.call(rbind,res)
}
sg_run <- function() {
  z <- cohort_data("new")
  stopifnot(nrow(z)==8798L,length(unique(z$dataset))==17L)
  v <- do.call(rbind,lapply(split(z,z$k),function(x)
    rbind(sg_series(x,"fixed"),sg_series(x,"later"))))
  stopifnot(max(abs(v$gain-v$positive-v$scale-v$shape))<1e-10,
            max(abs(v$gain-v$positive_sym-v$scale_sym-v$shape))<1e-10,
            max(abs(v$gain-v$linear+v$cost))<1e-10)
  measures <- c("gain","linear","cost","positive","scale","shape","positive_sym","scale_sym","balanced")
  key <- c("panel","dataset","series","mode")
  old <- subset(read.csv("docs/cohort-new-series.csv"),mode%in%c("fixed","later"))
  q <- merge(aggregate(v[measures],v[c(key,"model")],sum),old,by=key,suffixes=c("",".ref"))
  stopifnot(nrow(q)==245L)
  for(m in sg_models) {
    a <- q[q$model==m,]
    err <- max(abs(a$gain-a$gamma+a[[m]]))
    cat(m,"series error",err,"\n")
    stopifnot(err<1e-8)
  }
  group <- c("panel","dataset","mode","band","from","to")
  d <- aggregate(v[measures],v[c(group,"model")],mean)
  ref <- read.csv("docs/cohort-new-studies.csv")
  d <- merge(d,ref[c("dataset","mode","gamma")],by=c("dataset","mode"))
  env <- subset(d,model=="envelope")
  for(n in measures) d[[paste0("gap_",n)]] <-
    env[[n]][match(combo(d,group),combo(env,group))]-d[[n]]
  fields <- c(measures,paste0("gap_",measures))
  s <- aggregate(d[fields],d[c("panel","dataset","mode","model","gamma")],sum)
  s$denom <- ave(s$gamma,s$mode,s$model,FUN=sum)
  s$pp <- 100*s$gap_gain/s$denom
  s$omit_pp <- 100*(ave(s$gap_gain,s$mode,s$model,FUN=sum)-s$gap_gain)/(s$denom-s$gamma)
  s$gross_loss_share <- ifelse(s$gap_gain<0,-s$gap_gain/
    ave(pmax(0,-s$gap_gain),s$mode,s$model,FUN=sum),0)
  a <- aggregate(d[c("gamma",fields)],d[c("mode","model","band","from","to")],mean)
  a[fields] <- 100*a[fields]/a$gamma
  check <- merge(subset(a,model%in%c("envelope","local")),subset(read.csv("docs/cohort-tail.csv"),
    panel=="all"),by=c("mode","band"))
  stopifnot(max(abs(check$gain-ifelse(check$model=="envelope",check$env_pp,check$local_pp)))<1e-8)
  sg_save(v,"series"); sg_save(d,"bands"); sg_save(s,"studies")
  sg_save(a[order(a$mode,a$model,a$band),],"summary")
  # Recover the pre-shrinkage optimizer along the fitted envelope direction.
  # Its weights are b + (w-b)/trust. All other fitting choices remain fixed.
  t <- subset(v,model=="envelope")
  t$unshrunk <- (t$linear-t$cost/t$env_trust)/t$env_trust
  sub <- aggregate(cbind(gain,unshrunk,linear,cost)~mode+dataset+series,t,sum)
  u <- aggregate(cbind(gain,unshrunk,linear,cost)~mode+dataset,sub,mean)
  u <- merge(u,ref[c("dataset","mode","gamma","envelope","spectral","transport","local","exponential")],
             by=c("dataset","mode"))
  u$change_pp <- 100*(u$unshrunk-u$gain)/ave(u$gamma,u$mode,FUN=sum)
  stopifnot(max(abs(u$gamma-u$envelope-u$gain))<1e-8)
  sg_save(u,"amplitude")
  print(aggregate(cbind(gain,gap_gain,gap_positive,gap_scale,gap_shape)~mode+model,a,sum),
    digits=6,row.names=FALSE)
}
if(sys.nframe()==0L) sg_run()
