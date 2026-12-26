# Exploratory sensitivity, not the prespecified primary test.
# Uniformly over all cluster means whose weighted SD is <= tau.
flip_table <- function(d) {
  stopifnot(nrow(d)<=20L,abs(sum(d$weight)-1)<1e-9)
  u <- w <- 0
  for(i in seq_len(nrow(d))) {
    u <- c(u,u+d$weight[i]*d$y[i])
    w <- c(w,w+d$weight[i])
  }
  w[length(w)] <- 1
  data.frame(u=u,w=w,se=sqrt(w*(1-w)))
}
sensitivity <- function(d,tau,q) {
  J <- nrow(d)
  v <- flip_table(d)
  # Empty flip set always included. Include numerical ties conservatively.
  k <- floor(.05/q^J)
  bump <- 1e-13
  p <- min(1,sum(v$u<=tau*v$se+bump)*q^J)
  lower <- if(k<1) -Inf else sort(((v$u-tau*v$se-bump)/v$w)[-1],partial=k)[k]
  limit <- (v$u-bump)/v$se
  limit[v$se==0&v$u>bump] <- Inf
  maxsd <- if(k<1) -Inf else sort(limit[-1],partial=k)[k]
  data.frame(d[1,c("panel","mode")],J=J,tau=tau,q=q,p=p,limit_sd=maxsd,
    lower=lower,observed_sd=sqrt(weighted.mean((d$y-weighted.mean(d$y,d$weight))^2,d$weight)))
}
run_sensitivity <- function() {
  vv <- subset(read.csv("docs/cohort-weights.csv"),panel%in%c("primary","wide","no_bbl"))
  opt <- expand.grid(tau=c(0,.0001,.00025,.0005,.001,.002,.005),q=c(.5,.505,.51,.52,.55))
  out <- do.call(rbind,lapply(split(vv,list(vv$panel,vv$mode)),function(d)
    do.call(rbind,lapply(seq_len(nrow(opt)),function(i)sensitivity(d,opt$tau[i],opt$q[i])))))
  write.csv(out,"docs/cohort-symmetry.csv",row.names=FALSE)
  print(subset(out,tau==0&q==.5|panel=="primary"&q<=.51&tau<=.0005),row.names=FALSE,digits=6)
}
if(sys.nframe()==0L)run_sensitivity()
