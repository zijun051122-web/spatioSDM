# Repeat group assignments in the untouched panel without reusing outcomes.
source("docs/transfer-evaluation.R",encoding="UTF-8")
d <- subset(transfer_data(),panel=="fresh")
parts <- split(d,combo(d,c("dataset","series")))
parts <- parts[vapply(parts,function(x) length(unique(x$group))>5,logical(1))]
jobs <- unlist(lapply(1:10,function(i) lapply(parts,function(z) list(data=z,i=i))),recursive=FALSE)
base <- subset(read.csv("docs/transfer-folds.csv"),panel=="fresh"&mode=="group"&
               !series%in%unique(do.call(rbind,parts)$series)&model!="adaptive")
z <- transfer_jobs(jobs)
by_source <- do.call(rbind,lapply(1:10,function(i) {
  tmp <- rbind(base,do.call(rbind,z[(i-1)*length(parts)+seq_along(parts)]))
  a <- subset(transfer_summary(tmp)$sources,model=="gamma")
  stopifnot(nrow(a)==8)
  data.frame(iteration=i,dataset=a$dataset,gain=a$improvement)
}))
write.csv(by_source,"docs/transfer-resplit.csv",row.names=FALSE)
print(t(sapply(split(by_source$gain,by_source$iteration),function(z)
  c(mean=mean(z),wins=sum(z>1e-10),ties=sum(abs(z)<=1e-10)))),digits=5)
