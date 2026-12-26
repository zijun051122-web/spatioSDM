# Display only. Neither evaluation nor fitting uses this plotting grid.
source("docs/risk-uniform.R",encoding="UTF-8")
d <- prepare_risk_ladybird()
set.seed(41073)
d <- d[order(d$year,runif(nrow(d))),]
x <- subset(d,year<=2011)
y <- subset(d,year>=2012)$near
v <- x$near[x$year==2011]
fits <- list(full=fit_transport_kernel(x$near,year=x$year),
             recent=fit_transport_kernel(v,group=rep(2011,length(v))))
z <- sort(unique(c(seq(0,8,length.out=401),seq(.95,1.05,length.out=51))))
tab <- do.call(rbind,lapply(names(fits),function(nm) {
  f <- fits[[nm]]
  data.frame(model=nm,km=z,observed=1-ecdf(y)(z),
       gamma=pgamma(z/f$annual_mean,f$parameters$shape,rate=f$parameters$shape,lower.tail=FALSE),
       transport=kernel_survival(z,f,1))
}))
mass <- do.call(rbind,lapply(names(fits),function(nm) {
  h <- fits[[nm]]$parameters$basis
  w <- fits[[nm]]$parameters$weights
  data.frame(model=nm,from=h$u[-length(h$u)],to=h$u[-1],gamma=h$b,transport=w,ratio=w/h$b)
}))
write.csv(tab,"docs/risk-curves.csv",row.names=FALSE)
write.csv(mass,"docs/risk-masses.csv",row.names=FALSE)
print(subset(tab,km%in%1:3),digits=4)
