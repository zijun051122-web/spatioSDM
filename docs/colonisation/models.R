# Every estimator accepts the training object only. Never inspect a target
# occurrence, count, realised effort or held-region baseline when fitting.
cc_prepare <- function(a) {
  donors <- rowSums(a$visits)>0
  n <- length(donors)
  stopifnot(!any(donors & a$hidden), all(is.na(a$hits[a$hidden,])),
            is.null(a$count) || all(is.na(a$count[a$hidden,])))
  if (is.null(a$xy)) {
    net <- patch_network(links=matrix(0,n,n))
    scale <- NA_real_
  } else {
    d <- as.matrix(stats::dist(a$xy[donors,,drop=FALSE]))
    d[d==0] <- Inf
    scale <- 2*median(apply(d,1,min))
    stopifnot(is.finite(scale),scale>0)
    net <- patch_network(a$xy,scale,donors=donors,max_distance=8*scale)
  }
  h <- patch_habitat(a$hits,a$visits,net,a$features)
  list(a=a,net=net,scale=scale,donors=donors,H=h$habitat,p=h$detection,
       structural=h$baseline)
}

cc_fit <- function(z, network=z$net, survival=c(0,.25,.55,.8,.95),
                   dispersal=if (is.null(z$a$xy)) 0 else c(0,.35,.7),
                   count=z$a$count, H=z$H, detection=NULL, strength=3,
                   source_prior=NULL) {
  a <- z$a
  fit_patch_dynamics(a$hits,network,a$visits,count,H,detection=detection,
                     survival=survival,dispersal=dispersal,strength=strength,
                     source_prior=source_prior)
}

cc_bundle <- function(p,m=NULL,sd=NULL) {
  if (any(!is.finite(p)) || any(p < -1e-9 | p > 1+1e-9) ||
      any(!is.finite(m)) || any(m < 0)) stop("Invalid forecast.")
  list(p=p,m=m,sd=sd)
}

cc_path <- function(f,z,...) {
  a <- predict(f,max(z$a$steps),...)
  keep <- function(x) if (!is.null(x)) x[,z$a$steps,drop=FALSE]
  cc_bundle(keep(a$detection),keep(a$expected_count),keep(a$occupancy_sd))
}

cc_static <- function(z) {
  a <- z$a
  m <- nrow(a$hits)
  n <- rowSums(a$visits)
  h <- rowSums(a$hits,na.rm=TRUE)
  mu <- z$H*z$p
  baseline <- (h+2*mu)/(n+2)
  base <- function(x) matrix(x,m,length(a$steps))
  ref <- if (any(!is.na(a$count))) mean(a$count,na.rm=TRUE) else NULL
  index <- if (!is.null(ref)) {
    s <- rowSums(a$count*a$hits,na.rm=TRUE)
    (s+2*mu*ref)/(n+2)
  }
  constant <- if (!is.null(ref)) base(mu*ref)
  ans <- list(habitat=cc_bundle(base(mu),constant),
              history=cc_bundle(base(baseline),if (!is.null(index)) base(index)))
  if (!is.null(a$xy) && !any(a$visits>1)) {
    # Nearest carried baseline at an unknown receiver. At observed sites,
    # persistence uses that site's own observed baseline.
    b <- ncol(a$hits)
    src <- which(is.finite(a$hits[,b]))
    if (!length(src)) return(ans)
    d <- as.matrix(stats::dist(a$xy))[,src,drop=FALSE]
    best <- src[max.col(-d,ties.method="first")]
    best[src] <- src # retain the observed plot even if public locations tie
    prev <- a$hits[best,b]
    ans$carry <- cc_bundle(base(prev), if (!is.null(ref))
      base(ifelse(prev>0,a$count[best,b],0)))
    # Same unchanged inner implementation as survey_diffusion().
    ij <- which(is.finite(a$hits),arr.ind=TRUE)
    archive <- data.frame(site=ij[,1],cell=ij[,1],year=a$times[ij[,2]],
                          detected=a$hits[ij])
    st <- getFromNamespace(".range_history","spatioSDM")(archive,max(a$times),a$xy,z$scale)
    if (!is.null(st)) {
      prior <- matrix(z$H,m,length(a$steps)+1L)
      for (kernel in c("dual","window")) {
        p <- getFromNamespace(".survey_path","spatioSDM")(st,a$xy,prior,
                      diff(c(0,a$steps)),kernel,seq_len(m),256L)
        ans[[kernel]] <- cc_bundle(p,if (!is.null(ref)) p*ref)
      }
    }
  }
  ans
}

cc_models <- function(z, ablate=TRUE) {
  base <- cc_static(z)
  f <- cc_fit(z)
  out <- c(list(patch=cc_path(f,z)),base)
  if (ablate) {
    if (!is.null(z$a$xy)) {
      out$no_flow <- cc_path(cc_fit(z,dispersal=0),z)
      out$no_spatial <- cc_path(cc_fit(z,dispersal=0,H=z$structural),z)
      expnet <- patch_network(z$a$xy,z$scale,"exponential",donors=z$donors,
                              max_distance=8*z$scale)
      out$exponential <- cc_path(cc_fit(z,network=expnet),z)
    }
    out$no_survival <- cc_path(cc_fit(z,survival=0),z)
    out$no_colonisation <- cc_path(f,z,establishment=0)
    if (any(z$a$visits>1)) {
      out$fixed_p <- cc_path(cc_fit(z,detection=z$p),z)
      # Aggregate visits for a model of naive, per-survey detection.
      v <- z$a$visits
      h <- z$a$hits
      freq <- rowSums(h,na.rm=TRUE)
      out$empirical <- cc_bundle(matrix((freq+1)/(rowSums(v)+2),nrow(h),length(z$a$steps)))
    }
    if (f$counts) {
      no <- cc_path(cc_fit(z,count=NULL),z)
      no$m <- no$p*f$state$reference_count
      out$no_abundance <- no
    }
  }
  out
}

cc_identity <- function(case) data.frame(case$key,taxon=case$taxon,fold=as.character(case$fold))

cc_score <- function(case, preds) {
  a <- case$train
  b <- case$test
  stopifnot(all(vapply(preds,function(x) identical(dim(x$p),dim(b$hits)),logical(1))))
  res <- list()
  for (i in seq_along(a$steps)) for (hidden in c(FALSE,TRUE)) {
    k <- which(a$hidden==hidden & b$visits[,i]>0)
    if (!length(k)) next
    y <- b$hits[k,i]/b$visits[k,i]
    # A replicate is a possible future survey. Average its Brier loss
    # within site first, so frequently visited sites get no extra weight.
    start <- b$start[k]
    single <- !any(a$visits>1) && !any(b$visits[,i]>1)
    eligible <- if (hidden) rep(TRUE,length(k)) else !is.na(start) & start==0
    gain <- !is.na(start) & start==0 & y>0
    count <- if (!is.null(b$count)) ifelse(y==0,0,b$count[k,i]*y)
    scores <- lapply(names(preds),function(nm) {
      q <- preds[[nm]]
      p <- q$p[k,i]
      loss <- p^2 + y*(1-2*p)
      count_loss <- log_loss <- NA_real_
      if (!is.null(q$m) && !is.null(count)) {
        count_loss <- mean((count-q$m[k,i])^2)
        log_loss <- mean((log1p(count)-log1p(q$m[k,i]))^2)
      }
      if (single) {
        flag <- survey_alerts(p,ceiling(.2*sum(eligible)),eligible)
        pos <- sum(flag[gain])
        total <- sum(gain)
        alarms <- sum(flag)
      } else pos <- total <- alarms <- NA_real_
      one <- function(test) if (any(test,na.rm=TRUE)) mean(loss[which(test)]) else NA_real_
      data.frame(model=nm,n=length(k),positive=sum(y),brier=mean(loss),
        count_mse=count_loss,log_count_mse=log_loss,mean_p=mean(p),
        absent_start=if (single) one(start==0) else NA_real_,
        present_start=if (single) one(start==1) else NA_real_,
        top20=alarms,found=pos,gains=total,
        mixture_gain=if (single && !is.null(q$sd)) mean(q$sd[k,i]^2) else NA_real_)
    })
    res[[length(res)+1L]] <- cbind(cc_identity(case)[rep(1,length(scores)),],
      data.frame(zone=if(hidden)"region" else "time", horizon=i, lag=a$steps[i],
                 origin=max(a$times),year=max(a$times)+a$steps[i],do.call(rbind,scores)))
  }
  data.table::rbindlist(res)
}
