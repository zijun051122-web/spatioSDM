# Finite-sample inference from independent entire studies, no within-study
# independence assumption. The downside limit is fixed before training.
source("docs/block-evaluation.R",encoding="UTF-8")
block_test <- function(d,model,alpha=.0125) {
  budget <- (if(model=="spectral") .08 else .0002)+1e-8
  x <- d$gamma-d[[model]]
  n <- length(x)
  stopifnot(all(is.finite(x)),all(x>=-budget),n>=1)
  bet <- c(.1,.25,.5,.75,.95)/budget
  log_num <- vapply(bet,function(b) sum(log1p(b*x)),numeric(1))
  loge <- function(t) {
    z <- log_num-n*log1p(bet*t)
    a <- max(z)
    a+log(mean(exp(z-a)))
  }
  # Largest mean excluded at an e-value of 1/alpha.
  lo <- -budget
  hi <- mean(x)
  if(loge(lo)>= -log(alpha)) {
    for(i in 1:80) {
      mid <- (lo+hi)/2
      if(loge(mid)>= -log(alpha)) lo <- mid else hi <- mid
    }
  }
  # Sensitivity only. Independent deviations symmetric about a COMMON
  # mean are necessary for this conditional randomization calculation.
  # Zeros are retained in x but need no random signs.
  y <- abs(x[x!=0])
  if(length(y)<=18) {
    z <- 0
    for(t in y) z <- c(z-t,z+t)
    p_sym <- mean(z>=sum(x)-1e-12)
  } else {
    set.seed(264591)
    z <- numeric(99999)
    for(t in y) z <- z+t*sample(c(-1,1),length(z),replace=TRUE)
    p_sym <- (1+sum(z>=sum(x)-1e-12))/(length(z)+1)
  }
  data.frame(model=model,studies=n,wins=sum(x>1e-10),ties=sum(abs(x)<=1e-10),
    gamma=mean(d$gamma),loss=mean(d[[model]]),gain=mean(x),relative=mean(x)/mean(d$gamma),
    median=median(x),loo_min=if(n>1)min((sum(x)-x)/(n-1)) else NA,
    loo_max=if(n>1)max((sum(x)-x)/(n-1)) else NA,
    budget=budget,log_e=loge(0),e=exp(loge(0)),p=min(1,exp(-loge(0))),
    lower=lo,p_sym=p_sym,alpha=alpha)
}
components <- function(nodes) {
  # Join overlapping author lists or species transitively.
  gps <- subset(read.csv("docs/block-gps/manifest.csv",fileEncoding="UTF-8",check.names=FALSE),
           status=="included")
  names <- nodes
  for(i in seq_len(nrow(gps))) {
    f <- function(x) tolower(trimws(strsplit(x,"|",fixed=TRUE)[[1]]))
    for(j in seq_len(i-1L)) {
      same <- function(x) length(setdiff(intersect(f(x[i]),f(x[j])),c("",NA)))>0
      if(same(gps$author)||same(gps$species_used)) {
        k <- names[nodes%in%gps$dataset[c(i,j)]]
        if(length(k)) names[names%in%k] <- k[1L]
      }
    }
  }
  data.frame(dataset=nodes,cluster=names)
}
block_inference <- function() {
  get_tab <- function(dat,q) read.csv(paste0("docs/block-",dat,"-",q,".csv"))
  v <- rbind(get_tab("field","studies"),get_tab("gps","studies"))
  w <- rbind(get_tab("field","folds"),get_tab("gps","folds"))
  stopifnot(all(w$lower>=-.08000001),all(w$lower_peak>=-.00020001))
  # Each field dataset must differ from the historic panels and from GPS.
  old <- c(get_tab("fifth","studies")$dataset,get_tab("history","studies")$dataset)
  stopifnot(!any(old%in%v$dataset),!anyDuplicated(unique(v[c("panel","dataset")])$dataset))
  clusters <- components(sort(unique(v$dataset)))
  write.csv(clusters,"docs/block-clusters.csv",row.names=FALSE)
  v <- merge(v,clusters,by="dataset")
  # Recompute per-study scores directly from annual rows. Test records
  # within a year are already averaged, so here every year gets one vote.
  a <- subset(w,mode!="group")
  years <- aggregate(a[block_models]/a$mean_km,a[c("dataset","series","mode")],mean)
  z <- aggregate(years[block_models],years[c("dataset","mode")],mean)
  chk <- merge(z,v,by=c("dataset","mode"))
  for(m in block_models) stopifnot(max(abs(chk[[paste0(m,".x")]]-chk[[paste0(m,".y")]]))<1e-9)
  tests <- list()
  for(mode in c("fixed","later","rolling","group")) {
    s <- v[v$mode==mode,]
    for(layer in c("all","field","gps","cluster")) {
      d <- if(layer=="all")s else if(layer=="cluster")aggregate(s[block_models],s["cluster"],mean) else s[s$panel==layer,]
      for(m in c("spectral","peak")) tests[[length(tests)+1L]] <- data.frame(
        mode=mode,layer=layer,primary=layer=="all"&&mode%in%c("fixed","later"),block_test(d,m))
    }
  }
  results <- do.call(rbind,tests)
  write.csv(results,"docs/block-inference.csv",row.names=FALSE)
  print(subset(results,primary|layer=="cluster"&mode%in%c("fixed","later")),digits=5,row.names=FALSE)
  # Each frozen training set occurs once per test year in the fold table.
  a <- subset(w,mode%in%c("fixed","later"))
  b <- unique(a[c("panel","mode","dataset","series","train")])
  print(merge(aggregate(test~panel+mode,a,sum),aggregate(train~panel+mode,b,sum)))
  invisible(results)
}
if(sys.nframe()==0L) block_inference()
