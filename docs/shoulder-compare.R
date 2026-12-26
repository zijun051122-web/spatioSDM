combo <- function(x,keys) do.call(paste,c(x[keys],sep="|"))
pilot <- read.csv("docs/shoulder-pilot-series.csv")
rr <- rbind(transform(read.csv("docs/cohort-new-studies.csv"),batch="cohort"),
            transform(read.csv("docs/cohort-development-studies.csv"),batch="block"))
tabs <- lapply(c(.003,.015,.05,.1,.25,1),function(B) {
  v <- pilot
  # Exact maximal multiplier along the smoothed direction with budget B.
  a <- with(v,pmin(1,2*B/pmax(1e-12,lo+sqrt(lo^2+4*K*B))))
  stopifnot(max(a*v$lo+a^2*v$K)<=B+1e-8)
  v$gain <- a*v$L-a^2*v$K
  v$midgain <- a*v$A-a^2*v$C
  v$harm <- a*v$lo+a^2*v$K
  v$amp <- a
  st <- aggregate(cbind(gain,midgain,harm,amp,gamma)~panel+dataset+mode+width+mid+reg,v,mean)
  d <- merge(st,rr,by=c("panel","dataset","mode"))
  stopifnot(nrow(d)==113L*60L,max(abs(d$gamma.x-d$gamma.y))<1e-8)
  d$gamma <- d$gamma.x
  d$new <- d$gamma-d$gain
  m <- do.call(rbind,lapply(split(d,combo(d,c("batch","mode","mid","width","reg"))),function(s) {
    data.frame(s[1,c("batch","mode","width","reg","mid")],B=B,n=nrow(s),
       gain=100*mean(s$gain)/mean(s$gamma),middle=100*mean(s$midgain)/mean(s$gamma),
       wins=sum(s$new<s$gamma),wins_l=sum(s$new<s$local),
       max_harm=max(s$harm),amp=mean(s$amp),worst=min(s$gain),
       field=100*sum(s$gain[s$panel!="gps"])/sum(s$gamma[s$panel!="gps"]))
  }))
  m
})
out <- do.call(rbind,tabs)
out$task <- paste0(ifelse(out$batch=="cohort","c","b"),ifelse(out$mode=="fixed","f","y"))
write.csv(out,"docs/shoulder-pilot.csv",row.names=FALSE)
tab <- reshape(out[c("B","width","reg","mid","task","gain","middle","wins_l","field")],
    direction="wide",timevar="task",idvar=c("B","width","reg","mid"))
write.csv(tab,"docs/shoulder-tradeoff.csv",row.names=FALSE)
res <- tab[c("B","width","reg","mid",paste0("gain.",c("bf","by","cf","cy")),
        paste0("middle.",c("cf","cy")),paste0("wins_l.",c("cf","cy")),"field.by")]
print(head(res[order(-res$gain.cy),],8),digits=3,row.names=FALSE)
print(head(res[order(-res$gain.cf),],6),digits=3,row.names=FALSE)
print(head(res[order(-apply(res[5:8],1,min)),],6),digits=3,row.names=FALSE)
