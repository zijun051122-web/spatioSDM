# Follow-up analysis only. Spread the budget over many peaks instead
# of selecting one. Reuse both time fits and matched Gamma exactly.
source("docs/block-test.R",encoding="UTF-8")
pool_fit <- function(a,t,recent,budget=.0002) {
  h <- .transport_basis(a$k,sort(c(seq(0,1,length.out=33),.99,.998)))
  s <- a$s
  m <- .block_moments(a,t,recent,h)
  n <- length(h$b); b <- h$b
  B <- do.call(cbind,lapply(c(1L,2L,4L),function(r) {
    i <- seq.int(r+1L,n-r)
    v <- (h$mu[i+r]-h$mu[i])/(h$mu[i+r]-h$mu[i-r])
    I <- diag(n)
    I[,i]-sweep(I[,i-r],2,v,"*")-sweep(I[,i+r],2,1-v,"*")
  }))
  A <- drop(crossprod(B,h$H%*%b))
  C <- colSums(B*(h$H%*%B))
  cap <- apply(-B/b,2,max)
  se <- sqrt(colSums((m$e%*%B)^2))
  l <- drop(crossprod(B,m$t))-A
  limit <- budget/(s$p*A+sqrt((s$p*A)^2+s$p*C*budget))
  alpha <- pmin(.99/cap,limit,pmax(0,l/C))
  v <- (2*l*alpha-C*alpha^2)
  q <- v/(1+se/pmax(l,1e-30))
  w <- if(sum(q)>0 && m$ne>1+1e-9 && m$n>=3L) b+drop(B%*%(alpha*q/sum(q))) else b
  .transport_spec(s$m,list(positive=s$p,zero=s$zero,power=s$b,shape=a$k,basis=h,weights=w))
}
pool_run <- function(z) {
  yy <- sort(unique(z$year))
  if(length(yy)<2) return(NULL)
  k <- floor(length(yy)*2/3)
  x <- z[z$year<=yy[k],]
  y <- z[z$year>yy[k],]
  if(!any(x$distance>0)) return(NULL)
  t <- k>1
  a <- .transfer_setup(x$distance,1,if(!t)x$group,if(t)x$year,t,1)
  base <- .block_fit(a,t,t,"peak")
  score <- function(f) {
    d <- transport_crps(f,y$distance)/a$s$m
    stopifnot(min(d$lower)>=-.00020001)
    sum(tapply(d$gain,y$year,mean))/length(unique(y$year))
  }
  g <- mean(tapply(transport_crps(base,y$distance)$gamma/a$s$m,y$year,mean))
  # Reusing the same Gamma, switch the estimate of the empirical moments only.
  # No future groups or years are used by either alternative.
  v <- list(peak=base,pool=pool_fit(a,t,t),static=.block_fit(a,FALSE,t,"peak"),
       static_pool=pool_fit(a,FALSE,t))
  data.frame(z[1,c("panel","dataset","series")],n=nrow(y),gamma=g,
      as.list(g-vapply(v,score,numeric(1))))
}
run_pool <- function() {
  data <- do.call(rbind,lapply(c("gps","field"),function(panel) {
    z <- block_data(panel)
    do.call(rbind,lapply(split(z,z$k),pool_run))
  }))
  study <- aggregate(data[c("gamma","peak","pool","static","static_pool")],data[c("dataset","panel")],mean)
  u <- merge(study,read.csv("docs/block-clusters.csv"),by="dataset")
  tab <- do.call(rbind,lapply(c("all","cluster","field","gps"),function(i) {
    d <- if(i=="all") u else if(i=="cluster")aggregate(u[c("gamma","peak","pool","static","static_pool")],u["cluster"],mean) else u[u$panel==i,]
    do.call(rbind,lapply(c("peak","pool","static","static_pool"),function(v) {
      a <- d
      a$peak <- a[[v]]
      x <- block_test(a,"peak")
      x$model <- v
      data.frame(layer=i,x)
    }))
  }))
  stopifnot(abs(tab$gain[1]-subset(read.csv("docs/block-inference.csv"),primary & mode=="later" & model=="peak")$gain)<1e-10)
  write.csv(study,"docs/block-pool-study.csv",row.names=FALSE)
  write.csv(tab,"docs/block-pool-test.csv",row.names=FALSE)
  print(tab[c("layer","model","studies","wins","gain","relative","log_e","lower")],digits=4,row.names=FALSE)
}
if(sys.nframe()==0L) run_pool()
