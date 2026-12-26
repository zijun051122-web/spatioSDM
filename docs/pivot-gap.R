# Post-hoc decomposition on the archived five studies. No new data.
source("docs/transferable-evaluation.R",encoding="UTF-8")
source("docs/transferable-extra/prepare.R",encoding="UTF-8")
pivot_previous <- function(){
  source("docs/transferable-animal/prepare.R",encoding="UTF-8")
  v <- prepare_transferable_animal()
  z <- rbind(subset(v,!is.na(year)&dataset!="meerkat_settlement"),prepare_transferable_transition(),prepare_transferable_extra())
  z$rank <- ave(seq_len(nrow(z)),z$dataset,FUN=function(i)match(z$group[i],sort(unique(z$group[i]),method="radix")))
  z$batch <- "previous"
  z$k <- combo(z,c("dataset","series"))
  z
}
pv_gap_fold <- function(xy,mode,fold) {
  x <- xy$x;y <- xy$y; t <- xy$timed
  args <- list(distance=x$distance,year=if(t)x$year,group=if(!t)x$group)
  a <- do.call(.transfer_setup,c(args,list(elapsed_years=1,recent=t,power=1)))
  m <- .stable_fit(a,t,t)
  r <- m$annual_mean;p <- a$s$p
  h <- m$parameters$basis
  w <- m$parameters$weights
  v <- p*y$distance/r
  loss <- function(f)transport_crps(f,y$distance)$transport/r
  old <- loss(m)
  l <- do.call(fit_local_kernel,args)
  loc <- transfer_score(l,y$distance,1)[,"transfer"]/r
  ex <- y$distance/r+p/2+2*expm1(-v)
  gm <- transport_crps(m,y$distance)$gamma/r
  remove_stab <- loss(.stable_fit(a,t,t,stability=0))-old
  remove_n <- loss(.stable_fit(a,t,t,shrink=0))-old
  remove_both <- loss(.stable_fit(a,t,t,stability=0,shrink=0))-old
  # Partial moments of the difference in positive survivors.
  I <- function(z)drop(matrix(.transport_m(z,h),nrow=length(z))%*%w)+expm1(-z)
  S <- function(t).transport_cdf(t,m$parameters,p,FALSE)/p
  band <- function(lo,hi) {
    nodes <- sort(unique(c(lo,h$q[h$q>lo&h$q<hi],hi)))
    base <- sum(vapply(seq_len(length(nodes)-1L),function(i)
      integrate(function(z)exp(-2*z)-S(z)^2,nodes[i],nodes[i+1L],
                abs.tol=1e-12,rel.tol=1e-9)$value,numeric(1)))
    p*base+2*(I(pmin(v,hi))-I(pmin(v,lo)))
  }
  cuts <- qexp(c(0,.5,.9,1))
  A <- band(0,cuts[2]); B <- band(cuts[2],cuts[3]); C <- band(cuts[3],Inf)
  stopifnot(max(abs(A+B+C-ex+old))<1e-8)
  data.frame(dataset=x$dataset[1],mode=mode,fold=fold,year=y$year,npos=sum(x$distance>0),
    p=p,k=a$k,trust=m$fit$trust,scale=y$distance/r,exp=ex,gamma=gm,stable=old,local=loc,
    ref=ex-gm,update=gm-old,net=ex-old,near=A,mid=B,far=C,penalty=remove_stab,
    shrink=remove_n,both=remove_both,interaction=remove_both-remove_stab-remove_n)
}
pv_gap <- function() {
  a <- pivot_previous()
  d <- do.call(rbind,lapply(split(a,a$dataset),function(s){
    l <- pv_gap_fold(trans_split(s,"later"),"later",2)
    if(s$dataset[1]=="emperor_goose")return(l)
    rbind(l,do.call(rbind,lapply(1:5,function(j) {
      xy <- trans_split(s,"joint",j,5)
      if(!is.null(xy))pv_gap_fold(xy,"joint",j)
    })))
  }))
  k <- c("dataset","mode","year")
  cols <- names(d)[5:ncol(d)]
  yr <- aggregate(d[cols],d[k],mean)
  yr$n <- aggregate(list(n=d$stable),d[k],length)$n
  u <- aggregate(yr[cols],yr[k[1:2]],mean)
  ref <- rbind(subset(read.csv("docs/transferable-new-studies.csv"),batch=="direct"&mode%in%c("later","joint")),
     read.csv("docs/transferable-extra-studies.csv"))
  q <- merge(u,ref,by=c("dataset","mode"))
  stopifnot(nrow(q)==9L,max(abs(q$stable.x-q$stable.y),abs(q$exp-q$exponential),
      abs(q$penalty+q$stable.x-q$no_stability),abs(q$shrink+q$stable.x-q$no_shrink))<1e-8)
  u$denom <- ave(u$exp,u$mode,FUN=sum)
  u$drop_exp <- 100*(ave(u$net,u$mode,FUN=sum)-u$net)/(u$denom-u$exp)
  u$drop_local <- 100*(ave(u$local-u$stable,u$mode,FUN=sum)-u$local+u$stable)/(ave(u$local,u$mode,FUN=sum)-u$local)
  write.csv(yr,"docs/pivot-gap-years.csv",row.names=FALSE)
  write.csv(u,"docs/pivot-gap-studies.csv",row.names=FALSE)
  for(s in split(u,u$mode)) {
    print(s[c("dataset","mode","npos","k","scale","trust","drop_exp","drop_local")],digits=4,row.names=FALSE)
    print(100*colSums(s[c("ref","update","net","near","mid","far","penalty","shrink","both","interaction")])/sum(s$exp))
  }
}
if(sys.nframe()==0L)pv_gap()
