# Supplement: train, validate and weight by the time an endpoint is known,
# preserving the original test cohorts. An outcome can be released only after
# its cohort year and confirmation year have both passed the forecast origin.
source("docs/transfer-availability.R",encoding="UTF-8")
calendar_one <- function(z,mode) {
  yy <- sort(unique(z$year))
  j <- floor(length(yy)*2/3)
  cut <- yy[j]
  starts <- if(mode=="later") yy[j+1] else yy[-seq_len(j)]
  do.call(rbind,lapply(starts,function(y) {
    origin <- if(mode=="later") cut else y-1
    x <- subset(z,year<=origin & known<=origin)
    u <- if(mode=="later") subset(z,year>origin) else subset(z,year==y)
    stopifnot(max(x$known)<min(u$year),max(x$year)<min(u$year),all(x$known>=x$year))
    # Inner validation now also uses known periods rather than birth periods.
    fit <- fit_transfer_kernel(x$distance,year=x$known)
    a <- transfer_score(fit,u$distance,1)
    b <- fit_adaptive_kernel(x$distance,group=x$known)
    f <- adaptive_law(b,x$distance/b$annual_mean)
    old <- mean(u$distance+b$annual_mean*(f$c0-2*f$M(u$distance/b$annual_mean)))
    data.frame(dataset=x$dataset[1],type=if(x$dataset[1]=="clarkii") "fish" else "bird",
               mode=mode,cut=origin,first_test=y,train=nrow(x),test=nrow(u),
               last_known=max(x$known),share=fit$parameters$share,
               transfer=mean(a[,"transfer"]),gamma=mean(a[,"gamma"]),adaptive=old)
  }))
}
run_calendar <- function() {
  d <- availability_data()
  h <- do.call(rbind,lapply(d,function(z)
    rbind(calendar_one(z,"later"),calendar_one(z,"rolling"))))
  z <- do.call(rbind,lapply(split(h,combo(h,c("dataset","mode"))),function(x) {
    s <- vapply(c("transfer","gamma","adaptive"),function(k) weighted.mean(x[[k]],x$test),numeric(1))
    data.frame(dataset=x$dataset[1],type=x$type[1],mode=x$mode[1],n=sum(x$test),
               gain_gamma=1-s[1]/s[2],gain_adaptive=1-s[1]/s[3],row.names=NULL)
  }))
  stopifnot(sum(z$n[z$type=="bird"])==2*698,all(h$last_known<=h$cut))
  write.csv(h,"docs/transfer-calendar.csv",row.names=FALSE)
  write.csv(z,"docs/transfer-calendar-summary.csv",row.names=FALSE)
  print(z,row.names=FALSE,digits=5)
  print(aggregate(cbind(gain_gamma,gain_adaptive)~type+mode,z,mean))
}
if(sys.nframe()==0L) run_calendar()
