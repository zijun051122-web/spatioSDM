source("docs/block-test.R",encoding="UTF-8")
folds <- function(panel) read.csv(paste0("docs/block-",panel,"-folds.csv"))
x <- rbind(folds("field"),folds("gps"))
v <- x
v$panel <- "all_new"
tab <- block_summary(v)
write.csv(tab$summary,"docs/block-overview.csv",row.names=FALSE)
write.csv(tab$studies,"docs/block-new-studies.csv",row.names=FALSE)
old <- rbind(folds("fifth"),folds("history"))
# Compare scores with the original archived studies.
orig <- rbind(read.csv("docs/risk-old-folds.csv"),read.csv("docs/risk-new-folds.csv"))
for(k in c("gamma","local","transport","stabilized")) {
  a <- subset(orig,mode=="group" & model==k)
  b <- merge(subset(old,mode=="group"),a,by=c("dataset","series","fold"))
  stopifnot(nrow(b)==nrow(a),nrow(b)>0,length(b$mean_km.x)==nrow(a),
            max(abs(b$crps-b[[k]])/b$mean_km.x)<1e-8)
}
stopifnot(!anyDuplicated(unique(rbind(x,old)[c("panel","dataset")])$dataset))
print(tab$summary[tab$summary$model=="spectral",],digits=5,row.names=FALSE)
# One line per actual calendar year and project, no duplicated counts for strata.
y <- subset(v,mode=="later")
write.csv(aggregate(test~dataset+test_year,y,sum),"docs/block-test-years.csv",row.names=FALSE)
s <- merge(read.csv("docs/block-field-decomp.csv"),unique(x[c("panel","dataset")]),by=c("panel","dataset"))
s <- rbind(s,read.csv("docs/block-gps-decomp.csv"))
stopifnot(!anyNA(s))
t <- aggregate(cbind(zeros,scale,shape,gain,gamma)~mode+dataset+panel,s,mean)
write.csv(t,"docs/block-terms.csv",row.names=FALSE)
check <- merge(t,tab$studies,by=c("mode","dataset"))
stopifnot(nrow(check)==86,max(abs(check$gain-(check$gamma.y-check$spectral)))<1e-9)
