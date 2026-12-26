# All eleven unpooled studies use the original split. This is supplementary.
source("docs/risk-test.R",encoding="UTF-8")
run_each <- function() {
  keys <- read.csv("docs/risk-test-split.csv",colClasses=c("character","character","character","character","integer"))
  dat <- risk_data()
  x <- merge(dat,keys,by=c("dataset","series","group"),sort=FALSE)
  stopifnot(nrow(x)==nrow(dat))
  studies <- unique(x$dataset)
  set.seed(41073)
  tab <- do.call(rbind,lapply(studies,function(st) {
    s <- subset(x,dataset==st)
    s <- s[order(s$year,runif(nrow(s)),na.last=TRUE),]
    l <- split(s,s$series)
    a <- do.call(rbind,lapply(l,function(v) {
      tr <- subset(v,set=="train")
      te <- subset(v,set=="test")
      f <- fit_transport_kernel(tr$distance,group=tr$group)
      v <- transport_crps(f,te$distance)/f$annual_mean
      data.frame(group=te$group,risk_weight(v,rep(1/nrow(v),nrow(v)))/length(l))
    }))
    # Within each field group the observations may be arbitrarily dependent.
    alpha <- .05/(2*length(studies))
    out <- rbind(risk_bound(a,"record",alpha),risk_bound(risk_block(a,"group"),"field_group",alpha))
    names(out)[names(out)=="lower975"] <- "lower_adjusted"
    names(out)[names(out)=="hoeffding975"] <- "hoeffding_adjusted"
    data.frame(dataset=st,alpha=alpha,out)
  }))
  stopifnot(nrow(tab)==22)
  write.csv(tab,"docs/risk-by-study.csv",row.names=FALSE)
  print(tab[c("dataset","level","blocks","relative","lower_adjusted","p")],digits=4,row.names=FALSE)
}
if(sys.nframe()==0L) run_each()
