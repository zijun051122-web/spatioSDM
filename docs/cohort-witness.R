# Construct alternative archives ONLY for a proof, after freezing all scores.
# Each replacement is a distance that actually occurs in that test year.
source("docs/cohort-evaluation.R",encoding="UTF-8")
witness <- function(z,mode) {
  years <- sort(unique(z$year))
  if(mode=="later" && (anyNA(z$year)||length(years)<2L))return(NULL)
  train <- if(mode=="fixed")z$rank%%2==1 else z$year<=years[floor(2*length(years)/3)]
  x <- z[train,]
  y <- z[!train,]
  timed <- mode=="later"&&length(unique(x$year))>1
  a <- .transfer_setup(x$distance,1,if(!timed)x$group,if(timed)x$year,timed,1)
  f <- .envelope_fit(a,timed,timed)
  r <- f$annual_mean
  v <- transport_crps(f,y$distance)$gain/r
  id <- if(mode=="fixed")rep(1,nrow(y)) else y$year
  w <- .block_fit(a,timed,timed)
  H <- f$parameters$basis$H
  d <- f$parameters$weights-f$parameters$basis$b
  cost <- f$parameters$positive*sum(d*(H%*%d))
  # Rescore the unshrunk feasible shape, holding the fitted scale etc. fixed.
  g <- f
  g$parameters$weights <- g$parameters$basis$b+d/f$fit$trust
  raw <- transport_crps(g,y$distance)$gain/r
  stopifnot(max(abs(v-(raw*f$fit$trust+cost*(1/f$fit$trust-1))))<1e-8)
  # Match each series' mean positive scale (diagnostic only, uses test data).
  wt <- 1/as.numeric(table(id)[as.character(id)])/length(unique(id))
  pos <- y$distance>0
  theta <- sum(wt[pos])
  ratio <- sum(wt*y$distance)/theta*a$s$p/r
  v0 <- transport_crps(f,0)$gain/r
  ss <- transport_crps(f,y$distance[pos]/ratio)$gain/r
  qfix <- (1-a$s$p)*v0+a$s$p*weighted.mean(v[pos],wt[pos])
  matchscale <- (1-a$s$p)*v0+a$s$p*weighted.mean(ss,wt[pos])
  do.call(rbind,lapply(split(seq_len(nrow(y)),id),function(i){
    positive <- i[pos[i]]
    new <- y$distance[i]
    if(length(positive))new[new>0] <- y$distance[positive[which.min(v[positive])]]
    bad <- mean(transport_crps(f,new)$gain/r)
    stopifnot(bad<=mean(v[i])+1e-10)
    data.frame(z[1,c("panel","dataset","series")],mode=mode,period=id[i[1]],
       train=nrow(x),test=length(i),p=a$s$p,q=theta,scale_ratio=ratio,
       gain=mean(v[i]),worst=bad,minimum=min(v[i]),raw=mean(raw[i]),trust=f$fit$trust,
       cost=cost,positive_effect=mean(v[i])-qfix,scale_effect=qfix-matchscale,shape=matchscale,
       shared=sum(y$group[i]%in%x$group))
  }))
}
z <- cohort_data()
ans <- do.call(rbind,lapply(split(z,z$k),function(x)
  rbind(witness(x,"fixed"),witness(x,"later"))))
ser <- aggregate(ans[7:ncol(ans)],ans[c("panel","dataset","series","mode")],mean)
stud <- aggregate(ser[5:ncol(ser)],ser[c("panel","dataset","mode")],mean)
ref <- merge(stud,read.csv("docs/cohort-new-studies.csv"),by=c("panel","dataset","mode"))
stopifnot(nrow(ref)==27L,max(abs(ref$gain-ref$gamma+ref$envelope))<1e-9,
  max(abs(stud$gain-stud$positive_effect-stud$scale_effect-stud$shape))<1e-10)
write.csv(ans,"docs/cohort-witness-folds.csv",row.names=FALSE)
write.csv(stud,"docs/cohort-witness.csv",row.names=FALSE)
print(aggregate(cbind(gain,worst,minimum,raw,positive_effect,scale_effect,shape)~mode,stud,mean),digits=5)
print(subset(ans,mode=="later"&shared>0,select=c(dataset,period,shared)),row.names=FALSE)
