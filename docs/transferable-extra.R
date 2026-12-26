# Two sources were located after the primary evaluation. Do not change it.
# An individual cannot stand in for a site. Estimate the goose time task only.
source("docs/transferable-evaluation.R",encoding="UTF-8")
source("docs/transferable-extra/prepare.R",encoding="UTF-8")
extra_eval <- function() {
  a <- prepare_transferable_extra()
  a$batch <- "additional"
  z <- do.call(rbind,lapply(split(a,a$dataset),function(s) {
    s$rank <- match(s$group,sort(unique(s$group),method="radix"))
    ans <- list(st_eval(trans_split(s,"later",2L),"later",2L))
    if(s$dataset[1]!="emperor_goose")for(i in 1:5) {
      xy <- trans_split(s,"joint",i,5L)
      if(!is.null(xy))ans[[length(ans)+1L]] <- st_eval(xy,"joint",i)
    }
    do.call(rbind,ans)
  }))
  keys <- c("batch","mode","dataset","series","year")
  studies <- st_reduce(st_reduce(z,keys),keys[1:3])
  write.csv(z,"docs/transferable-extra-folds.csv",row.names=FALSE)
  write.csv(studies,"docs/transferable-extra-studies.csv",row.names=FALSE)
  d <- subset(read.csv("docs/transferable-new-studies.csv"),batch=="direct"&mode%in%c("later","joint"))
  out <- rbind(d,studies)
  out$batch <- "extended"
  s <- st_summary(out)
  write.csv(s,"docs/transferable-extended-summary.csv",row.names=FALSE)
  tests <- do.call(rbind,lapply(split(out,out$mode),function(v) {
    k <- ifelse(v$dataset%in%c("meerkat_settlement","damaraland_mole_rat"),"Kalahari",v$dataset)
    b <- split(v,k)
    y <- sapply(b,function(m)mean(m$gamma-m$stable))
    bad <- sapply(b,function(m)mean(m$minimum))
    n <- sapply(b,nrow)
    source("docs/cohort-test.R",encoding="UTF-8")
    data.frame(mode=v$mode[1],N=sum(n),J=length(b),average=sum(n*y)/sum(n),
       as.list(cluster_e(y,n,.08000001)),null_prob=prod(atom(y,n,bad)))
  }))
  write.csv(tests,"docs/transferable-extended-test.csv",row.names=FALSE)
  print(studies[,c("dataset","mode","n","gamma","stable","local","shoulder","exponential")],digits=5,row.names=FALSE)
  print(subset(s,model%in%c("gamma","stable","local","shoulder","exponential")),digits=5,row.names=FALSE)
  print(tests,digits=6)
}
if(sys.nframe()==0L)extra_eval()
