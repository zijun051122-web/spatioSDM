v <- read.csv("docs/shoulder-cv-series.csv")
rr <- rbind(transform(read.csv("docs/cohort-new-studies.csv"),batch="cohort"),
            transform(read.csv("docs/cohort-development-studies.csv"),batch="block"))
id <- paste(v$dataset,v$mode)
k <- match(id,paste(rr$dataset,rr$mode))
stopifnot(!anyNA(k))
pool <- split(unique(k),paste(rr$batch[unique(k)],rr$mode[unique(k)]))
grid <- expand.grid(boost=c(0,1,4),anchor=c(.5,.75,1),penalty=c(.5,1,2,4),B=c(.08,.15,.25,.45),single=0)
grid <- rbind(grid,expand.grid(boost=1,anchor=.75,penalty=1,B=.25,single=1:4))
getscore <- function(i) {
  o <- grid[i,]
  K <- v$Kcv+o$boost*v$Ccv
  L <- v$Lcv+o$boost*v$Acv
  h <- o$penalty*sqrt(v$mass)
  a <- (pmin(1,pmax(0,L/2/pmax(K,1e-20)))+h*o$anchor)/(1+h)
  a[K<=1e-16] <- o$anchor
  gain <- L*a-K*(a^2+h*(a-o$anchor)^2)
  score <- matrix(gain,ncol=4,byrow=TRUE)
  ix <- max.col(score,ties.method="first")
  ix[apply(abs(score),1,max)<1e-14] <- 2L
  if(o$single>0)ix[] <- o$single
  ix <- ix+(seq_along(ix)-1)*4L
  cap <- 2*o$B/pmax(1e-14,v$lo+sqrt(v$lo^2+4*v$K*o$B))
  c1 <- pmin(a,cap)
  d <- cbind((c1*v$L-c1^2*v$K)[ix],(c1*v$A-c1^2*v$C)[ix])
  agg <- rowsum(d,k[ix])/as.numeric(table(k[ix]))
  s <- rr[as.integer(rownames(agg)),]
  s$g <- agg[,1]
  s$m <- agg[,2]
  s$B <- o$B
  setNames(unlist(lapply(split(s,paste0(substr(s$batch,1,1),substr(s$mode,1,1))),function(x){
    c(g=100*mean(x$g)/mean(x$gamma),m=100*mean(x$m)/mean(x$gamma),
      f=100*sum(x$g[x$panel!="gps"])/sum(x$gamma[x$panel!="gps"]),
      wl=sum(x$g>x$gamma-x$local),w=sum(x$g>0))
  })),unlist(lapply(c("bf","bl","cf","cl"),function(k)paste0(k,c("g","m","f","wl","w")))))
}
tab <- cbind(grid,as.data.frame(t(vapply(seq_len(nrow(grid)),getscore,numeric(20)))))
write.csv(tab,"docs/shoulder-cv-grid.csv",row.names=FALSE)
a <- subset(tab,select=c(1:5,bfg,blg,cfg,clg,cfm,clm,cfwl,clwl,cfw,clw,blf))
print(head(a[order(-a$clg),],6),digits=3,row.names=FALSE)
print(head(a[order(-(a$blg+a$clg+a$bfg+a$cfg+.3*a$blf+.04*(a$cfwl+a$clwl))),],6),digits=3,row.names=FALSE)
print(subset(a,boost==1 & anchor==.75 & penalty==1),digits=3,row.names=FALSE)
