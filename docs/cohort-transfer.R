# Descriptive stress test only: common calendar cutoff for each archive,
# optionally reserving the even field groups at the same time.
source("docs/cohort-evaluation.R",encoding="UTF-8")
z <- cohort_data()
attempts <- folds <- list()
for(d in split(z,z$dataset)) {
  yy <- sort(unique(d$year))
  if(anyNA(d$year)||length(yy)<2L)next
  cut <- yy[floor(2*length(yy)/3)]
  for(x in split(d,d$k,drop=TRUE)) for(j in c("calendar","both")) {
    a <- subset(x,year<=cut&(j=="calendar"|rank%%2==1))
    b <- subset(x,year>cut&(j=="calendar"|rank%%2==0))
    ready <- nrow(a)>0L&&nrow(b)>0L&&any(a$distance>0)
    if(j=="both")stopifnot(!any(a$group%in%b$group))
    attempts[[length(attempts)+1L]] <- data.frame(x[1,c("panel","dataset","series")],
       mode=j,cut=cut,train=nrow(a),test=nrow(b),ready=ready)
    if(!ready)next
    v <- cohort_fold(a,b,"later",1L)
    v$mode <- j
    folds[[length(folds)+1L]] <- v
  }
}
q <- cohort_summary(do.call(rbind,folds))
stopifnot(length(attempts)==42L,!anyNA(do.call(rbind,attempts)),length(folds)==39L)
write.csv(do.call(rbind,attempts),"docs/cohort-transfer-split.csv",row.names=FALSE)
for(k in names(q))write.csv(q[[k]],paste0("docs/cohort-transfer-",k,".csv"),row.names=FALSE)
print(subset(q$summary,panel=="all"),row.names=FALSE,digits=4)
print(subset(do.call(rbind,attempts),!ready),row.names=FALSE)
print(subset(q$studies,select=c(mode,dataset,n,gamma,envelope,local)),digits=4,row.names=FALSE)
