# Observation unit for inference is the entire dependence cluster.
# Never resample a site, species, fold or year as an independent study.
cc_bound <- function(gain,cluster,w=rep(1/length(gain),length(gain)),alpha=.05) {
  stopifnot(length(gain)==length(cluster),length(gain)==length(w),length(gain)>0,
            !anyNA(cluster),all(is.finite(gain)),all(abs(gain)<=1+1e-12),
            all(is.finite(w)),all(w>0),abs(sum(w)-1)<1e-10,alpha>0,alpha<1)
  x <- rowsum(cbind(w,w*(1+pmax(-1,pmin(1,gain)))),cluster)
  cap <- 2*x[,1]
  log_product <- sum(log(x[,2]))
  # Product maximum under a given total expectation and unequal upper caps.
  # Root finding over the water level is monotone and deterministic.
  log_max <- function(delta) {
    if (delta<=-1) return(-Inf)
    if (delta>=1) return(sum(log(cap)))
    left <- 0
    right <- max(cap)
    for (i in 1:70) {
      level <- (left+right)/2
      if (sum(pmin(level,cap))>=1+delta) right <- level else left <- level
    }
    sum(log(pmin(right,cap)))
  }
  left <- -1
  right <- 1
  if (is.finite(log_product)) {
    for (i in 1:65) {
      mid <- (left+right)/2
      if (log_max(mid)<log(alpha)+log_product) left <- mid else right <- mid
    }
  }
  data.frame(studies=length(gain),clusters=nrow(x),gain=sum(w*gain),
    lower=left,p=if(is.finite(log_product))exp(min(0,log_max(0)-log_product)) else 1)
}

# Probability of exactly the observed gain vector under an explicit null.
# A lower limit on any valid (non-randomised) p-value using only bounded
# cluster scores, NOT a valid p-value to use for testing.
cc_null_atom <- function(gain,cluster,w=rep(1/length(gain),length(gain))) {
  stopifnot(length(gain)==length(cluster),length(gain)==length(w),length(gain)>0,
            all(is.finite(gain)),all(abs(gain)<=1),!anyNA(cluster),
            all(is.finite(w)),all(w>0),abs(sum(w)-1)<1e-10)
  x <- drop(rowsum(matrix(w*(1+gain)),cluster))
  improvement <- sum(w*gain)
  if (improvement<=0) return(data.frame(equal_probability=1,null_atom=1))
  lo <- 0
  hi <- max(x)
  for (i in 1:70) {
    mid <- (lo+hi)/2
    if (sum(pmin(x,mid))<=1) lo <- mid else hi <- mid
  }
  # With probability s_g the whole cluster takes its observed vector.
  # Otherwise all its elements equal -1. The expected gain is nonpositive.
  keep <- rep(1,length(x))
  keep[x>0] <- pmin(1,lo/x[x>0])
  stopifnot(sum(keep*x)<=1+1e-14)
  data.frame(equal_probability=exp(-length(x)*log1p(improvement)),
             null_atom=prod(keep))
}

cc_summary <- function(d) {
  # Each fold contributes equally to the species, and each species equally
  # to a study. No project receives extra weight from repeated years.
  u <- d[,.(risk=mean(brier)),by=.(project,cluster,model,zone,taxon,fold)]
  v <- u[,.(risk=mean(risk)),by=.(project,cluster,model,zone,taxon)]
  v[,.(risk=mean(risk)),by=.(project,cluster,model,zone)]
}

cc_pairs <- function(aggregated,base,zone_value) {
  a <- aggregated[zone==zone_value & model=="patch",.(project,cluster,patch=risk)]
  b <- aggregated[zone==zone_value & model==base,.(project,cluster,comparison=risk)]
  m <- merge(a,b,by=c("project","cluster"))
  stopifnot(nrow(m)>0,!anyDuplicated(m$project))
  m[,gain:=comparison-patch]
  m
}

cc_test <- function(d) {
  u <- cc_summary(d)
  targets <- c("carry","history","dual","window")
  res <- list()
  for (k in targets) {
    for (s in c("time","region")) {
      v <- cc_pairs(u,k,s)
      stopifnot(nrow(v)==38,uniqueN(v$cluster)==36)
      bound <- cc_bound(v$gain,v$cluster)
      simultaneous <- cc_bound(v$gain,v$cluster,alpha=.05/8)
      res[[length(res)+1L]] <- data.frame(model=k,zone=s,bound,
        simultaneous_lower=simultaneous$lower,win=sum(v$gain>0),
        min_delete_one=min((sum(v$gain)-v$gain)/(nrow(v)-1)),
        min_delete_two=(sum(v$gain)-sum(head(sort(v$gain,decreasing=TRUE),2)))/(nrow(v)-2))
    }
  }
  r <- data.table::rbindlist(res)
  # Intersection-union within comparator, then fixed-sequence across
  # comparators. This requires success on BOTH time and region.
  r[,joint_p:=max(p),by=model]
  r[,gate_p:=cummax(joint_p)]
  r
}
