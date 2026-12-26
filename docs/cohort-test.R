# Independent but not necessarily identical clusters. The estimand retains
# equal weights on studies. This script needs the saved study CSVs only.
cluster_e <- function(y,m,B,threshold=40) {
  J <- length(y)
  N <- sum(m)
  avg <- weighted.mean(y,m)
  stopifnot(all(m>=1),length(m)==J,all(y>= -B),all(is.finite(y)))
  alpha <- c(.2,.4,.6,.8,.95,.95*N/(J*max(m)))
  lognum <- vapply(alpha,function(a) {
    h <- a*J*m/N
    root <- uniroot(function(t)sum(pmax(t,h))-J,c(0,1),tol=1e-14)$root
    offset <- pmax(h,root)
    stopifnot(abs(sum(offset)-J)<1e-9)
    sum(log(offset+h*y/B))
  },numeric(1))
  logE <- function(delta) {
    l <- lognum-J*log1p(alpha*delta/B)
    k <- max(l)
    k+log(mean(exp(l-k)))
  }
  stopifnot(logE(avg)<1e-8)
  lower <- if(logE(-B)<log(threshold)) -B else
    uniroot(function(delta)logE(delta)-log(threshold),c(-B,avg),tol=1e-14)$root
  c(E=exp(logE(0)),p=min(1,exp(-logE(0))),lower=lower)
}
# Null with two possible archives per cluster, maximizing the probability
# of the actual dataset. Not a second p value.
atom <- function(y,m,adverse) {
  stopifnot(length(y)==length(adverse),all(y>=adverse-1e-10))
  if(sum(m*y)<=0)return(rep(1,length(m)))
  u <- pmax(0,m*(y-adverse))
  cap <- -sum(m*adverse)
  if(cap<=0)return(rep(0,length(m)))
  k <- uniroot(function(t)sum(pmin(t,u))-cap,c(0,max(u)),tol=1e-15)$root
  # Round towards a valid null even in finite precision.
  pr <- ifelse(u==0,1,pmin(k*(1-1e-10)/u,1))
  stopifnot(sum(m*(y*pr+adverse*(1-pr)))<=1e-12)
  pr
}
get_clusters <- function() {
  z <- read.csv("docs/cohort-new-studies.csv")
  v <- unique(z[c("panel","dataset")])
  v$cluster <- v$dataset
  v$cluster[v$dataset%in%c("eastern_chipmunk","eastern_grey_kangaroo")] <- "Garant"
  v$wide <- v$cluster
  v$wide[v$dataset%in%c("Ma2026","MartinezBaroja2021","PuenteRuiz2026","Zhang2025")] <- "oak_or_China"
  v
}
calc <- function(a,mode,label,model="envelope") {
  d <- a[a$mode==mode,]
  b <- if(model=="peak").00020001 else .08000001
  d$score <- d$gamma-d[[model]]
  cl <- split(d,d$cluster)
  m <- vapply(cl,nrow,integer(1))
  J <- length(cl)
  N <- nrow(d)
  y <- vapply(cl,function(x)mean(x$score),numeric(1))
  stopifnot(sum(m)==N,abs(weighted.mean(y,m)-mean(d$score))<1e-10)
  gain <- function(x) mean(x$score)/mean(x$gamma)
  loo <- vapply(names(cl),function(i)gain(d[d$cluster!=i,]),numeric(1))
  loo_l <- vapply(names(cl),function(i){
    s <- d[d$cluster!=i,]
    1-mean(s[[model]])/mean(s$local)
  },numeric(1))
  alt <- obs <- p_alt <- p_obs <- rep(NA_real_,J)
  if("worst"%in%names(d)&&model=="envelope") {
    alt <- vapply(cl,function(x)mean(x$worst),numeric(1))
    obs <- vapply(cl,function(x)mean(x$minimum),numeric(1))
    p_alt <- atom(y,m,alt)
    p_obs <- atom(y,m,obs)
  }
  p_b <- atom(y,m,rep(-b,J))
  tab <- data.frame(panel=label,mode=mode,model=model,studies=N,J=J,max_m=max(m),
    delta=mean(d$score),relative=gain(d),vs_local=1-mean(d[[model]])/mean(d$local),
    wins=sum(d$score>1e-10),wins_local=sum(d$local-d[[model]]>1e-10),
    as.list(cluster_e(y,m,b)),support=prod(p_b),same_zero=prod(p_alt),same_year=prod(p_obs),
    loo_min=min(loo),loo_max=max(loo),loo_local_min=min(loo_l),loo_local_max=max(loo_l))
  v <- data.frame(panel=label,mode=mode,model=model,cluster=names(cl),m=m,weight=m/N,y=y,
     same_zero=alt,same_year=obs,r_zero=p_alt,r_year=p_obs,r_support=p_b,row.names=NULL)
  list(tab=tab,cl=v)
}
run_tests <- function() {
  links <- get_clusters()
  write.csv(links,"docs/cohort-clusters.csv",row.names=FALSE)
  new <- merge(merge(read.csv("docs/cohort-new-studies.csv"),links),
    read.csv("docs/cohort-witness.csv")[c("dataset","mode","worst","minimum")])
  dev <- merge(read.csv("docs/cohort-development-studies.csv"),read.csv("docs/block-clusters.csv"))
  stopifnot(nrow(new)==27L,nrow(dev)==123L)
  ans <- list()
  for(mode in c("fixed","later")) {
    for(z in c("primary","wide","no_bbl","new_peak","dev","dev_peak","dev_spectral")) {
      a <- if(startsWith(z,"dev"))dev else new
      if(z=="wide")a$cluster <- a$wide
      if(z=="no_bbl")a <- subset(a,dataset!="NABBP2025")
      model <- if(endsWith(z,"peak"))"peak" else if(z=="dev_spectral")"spectral" else "envelope"
      ans[[length(ans)+1L]] <- calc(a,mode,z,model)
    }
  }
  out <- do.call(rbind,lapply(ans,"[[","tab"))
  vv <- do.call(rbind,lapply(ans,"[[","cl"))
  write.csv(out,"docs/cohort-inference.csv",row.names=FALSE)
  write.csv(vv,"docs/cohort-weights.csv",row.names=FALSE)
  print(out,row.names=FALSE,digits=5)
}
if(sys.nframe()==0L)run_tests()
