# Diagnostic only. The per-fold best weight uses outcomes. No test-optimized
# weight is carried to fit_local_kernel or reported as a prospective result.
source("docs/population-evaluation.R",encoding="UTF-8")
shape_diagnosis <- function() {
  x <- read.csv("docs/population-folds.csv")
  ids <- c("panel","dataset","series","mode","fold","test","share")
  z <- reshape(subset(x,model %in% c("new","gamma","local_only"))[c(ids,"model","crps")],
               direction="wide",idvar=ids,timevar="model")
  a <- z$share
  stopifnot(all(a>0 & a<1))
  g <- z$crps.gamma
  q <- g-z$crps.new
  one <- g-z$crps.local_only
  C <- (q-a*one)/(a*(1-a))
  stopifnot(all(C>=-1e-10*g))
  C <- pmax(C,0)
  B2 <- C+one
  z$weight_best <- pmax(0,pmin(1,B2/(2*pmax(C,.Machine$double.xmin))))
  z$alignment <- a*B2
  z$cost <- a^2*C
  z$gain <- q
  z$ceiling <- z$weight_best*B2-z$weight_best^2*C
  z$negative <- as.integer(B2<=0)
  stopifnot(all(abs(z$alignment-z$cost-q)<1e-9*g),all(z$ceiling>=q-1e-10*g))
  nm <- c("alignment","cost","gain","ceiling")
  keys <- c("panel","dataset","series","mode")
  ser <- do.call(rbind,lapply(split(z,combo(z,keys)),function(b)
     cbind(b[1,keys],as.data.frame(as.list(vapply(b[nm],function(v)
        sum(b$test*v)/sum(b$test*b$crps.gamma),numeric(1)))))))
  src <- aggregate(ser[nm],ser[keys[-3]],mean)
  agg <- aggregate(src[nm],src[c("panel","mode")],mean)
  count <- aggregate(cbind(adverse=negative,folds=rep(1,nrow(z)))~panel+mode,z,sum)
  agg <- merge(agg,count)
  orig <- subset(read.csv("docs/population-summary.csv"),model=="gamma")
  stopifnot(max(abs(merge(agg,orig,by=c("panel","mode"))$mean-agg$gain))<1e-10)
  write.csv(z,"docs/population-shape-folds.csv",row.names=FALSE)
  write.csv(src,"docs/population-shape-sources.csv",row.names=FALSE)
  write.csv(agg,"docs/population-shape-summary.csv",row.names=FALSE)
  print(agg,digits=5,row.names=FALSE)
  print(subset(src,panel=="new"&mode=="group"),digits=4,row.names=FALSE)
}
if(sys.nframe()==0L) shape_diagnosis()
