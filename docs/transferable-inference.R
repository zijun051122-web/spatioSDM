source("docs/shoulder-inference.R",encoding="UTF-8")
d <- read.csv("docs/transferable-new-studies.csv")
d <- subset(d,batch=="direct"&mode%in%c("later","joint"))
d$cluster <- ifelse(d$dataset%in%c("meerkat_settlement","damaraland_mole_rat"),"Kalahari",d$dataset)
sum_rows <- probs <- list()
for (task in c("later","joint"))for(variant in c("primary","separate","no_loon","no_meerkat")) {
  v <- subset(d,mode==task)
  if(variant=="separate")v$cluster <- v$dataset
  if(variant=="no_loon")v <- subset(v,dataset!="common_loon")
  if(variant=="no_meerkat")v <- subset(v,dataset!="meerkat_settlement")
  blocks <- split(v,v$cluster)
  m <- vapply(blocks,nrow,integer(1));w <- m/sum(m)
  y <- vapply(blocks,function(q)mean(q$gamma-q$stable),numeric(1))
  a <- vapply(blocks,function(q)mean(q$observed_min),numeric(1))
  h <- vapply(blocks,function(q)mean(q$minimum),numeric(1))
  stopifnot(abs(sum(w*y)-mean(v$gamma-v$stable))<1e-10,
            all(h<=a+1e-10),all(a<=y+1e-10),min(h)>=-.08000001)
  tst <- cluster_e(y,m,.08000001)
  # One computable counterexample for each possible adverse archive.
  for(alt in c("within_period","global")) {
    bad <- if(alt=="global") h else a
    keep <- atom(y,m,bad)
    ceiling <- confidence_ceiling(y,bad,m)
    null <- sum(w*(keep*y+(1-keep)*bad))
    stopifnot(prod(keep)==0||null<=1e-10)
    sum_rows[[length(sum_rows)+1L]] <- data.frame(mode=task,variant=variant,alt=alt,
      N=sum(m),J=length(m),test=sum(v$n),gain=sum(w*y),rel=1-mean(v$stable)/mean(v$gamma),
      vs_local=1-mean(v$stable)/mean(v$local),vs_shoulder=1-mean(v$stable)/mean(v$shoulder),
      vs_exp=1-mean(v$stable)/mean(v$exponential),as.list(tst),prob=prod(keep),null=if(prod(keep)==0) NA_real_ else null,
      ceiling=sum(w*(ceiling*y+(1-ceiling)*bad)),row.names=NULL)
    probs[[length(probs)+1L]] <- data.frame(mode=task,variant=variant,alt=alt,cluster=names(w),
      m=m,weight=w,y=y,bad=bad,keep=keep,limit_keep=ceiling,row.names=NULL)
  }
}
out <- do.call(rbind,sum_rows)
write.csv(out,"docs/transferable-inference.csv",row.names=FALSE)
write.csv(do.call(rbind,probs),"docs/transferable-weights.csv",row.names=FALSE)
print(subset(out,variant=="primary"|alt=="global"),digits=6,row.names=FALSE)
