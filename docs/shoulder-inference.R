source("docs/cohort-test.R",encoding="UTF-8")
# Minimum possible expected score in the two-archive family subject to
# observing this entire panel with probability at least prob > .05.
confidence_ceiling <- function(y,a,m,prob=.0501) {
  v <- pmax(0,m*(y-a))
  if(!any(v>0))return(rep(1,length(v)))
  mass <- function(k)prod(pmin(1,k/v[v>0]))
  k <- uniroot(function(k)mass(k)-prob,c(0,max(v)),tol=1e-15)$root
  ans <- ifelse(v==0,1,pmin(1,k/v))
  stopifnot(prod(ans)>.05,abs(prod(ans)-prob)<1e-8)
  ans
}
run_shoulder_test <- function() {
  scores <- read.csv("docs/shoulder-fresh-studies.csv")
  archive <- unique(scores[c("panel","dataset")])
  archive$cluster <- archive$dataset
  archive$cluster[archive$dataset%in%c("Thompson2014","Bogdziewicz2017")] <- "Quercus"
  archive$cluster[archive$dataset%in%c("steller_sea_lion","arctic_tern")] <- "Colony"
  write.csv(archive,"docs/shoulder-clusters.csv",row.names=FALSE)
  scores <- merge(scores,archive)
  all <- weights <- list()
  for(task in c("fixed","later")) for(scheme in c("primary","separate","exclude_proxy")) {
    d <- subset(scores,mode==task)
    if(scheme=="separate")d$cluster <- d$dataset
    if(scheme=="exclude_proxy")d <- subset(d,!dataset%in%c("arctic_tern","steller_sea_lion","montagus_harrier"))
    cl <- split(d,d$cluster)
    m <- vapply(cl,nrow,integer(1))
    y <- vapply(cl,function(s)mean(s$gamma-s$shoulder),numeric(1))
    bad <- vapply(cl,function(s)mean(s$observed_min),numeric(1))
    B <- .08000001
    N <- sum(m)
    stopifnot(max(bad-y)<1e-9,min(bad)>= -B,abs(weighted.mean(y,m)-mean(d$gamma-d$shoulder))<1e-10)
    q <- atom(y,m,bad)
    r <- confidence_ceiling(y,bad,m)
    b <- cluster_e(y,m,B)
    ceiling <- weighted.mean(r*y+(1-r)*bad,m)
    if(prod(q)>0)stopifnot(weighted.mean(q*y+(1-q)*bad,m)<1e-10)
    loo <- sapply(names(cl),function(j){
      a <- d[d$cluster!=j,]
      c(vs_gamma=1-mean(a$shoulder)/mean(a$gamma),vs_local=1-mean(a$shoulder)/mean(a$local))
    })
    all[[length(all)+1L]] <- data.frame(scheme=scheme,mode=task,N=N,J=length(y),test=sum(d$n),
      delta=weighted.mean(y,m),relative=1-mean(d$shoulder)/mean(d$gamma),
      vs_local=1-mean(d$shoulder)/mean(d$local),wins=sum(d$gamma-d$shoulder>1e-10),
      net_mid=mean(d$band_shoulder)/mean(d$gamma),as.list(b),
      null_prob=prod(q),ceiling=ceiling,prob=prod(r),loo_min=min(loo[1,]),loo_max=max(loo[1,]),
      loo_local_min=min(loo[2,]),loo_local_max=max(loo[2,]))
    weights[[length(weights)+1L]] <- data.frame(scheme=scheme,mode=task,cluster=names(m),
         m=m,w=m/N,y=y,adverse=bad,null_keep=q,ceiling_keep=r,row.names=NULL)
  }
  out <- do.call(rbind,all)
  write.csv(out,"docs/shoulder-inference.csv",row.names=FALSE)
  write.csv(do.call(rbind,weights),"docs/shoulder-weights.csv",row.names=FALSE)
  print(out,row.names=FALSE,digits=6)
}
if(sys.nframe()==0L)run_shoulder_test()
