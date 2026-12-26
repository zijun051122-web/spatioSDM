# Verify the limited random draw empirically, for this specific terra version.
# Supply the work directory produced by atlas-run.R.
source("docs/atlas-input.R")
root <- commandArgs(TRUE)[1]
x <- read.csv("docs/atlas-background.csv")
x <- subset(x,domain=="surveyed_negative"&method=="megaSDM_random")
stopifnot(nrow(x)==36L,all(x$terra_version=="1.9.46"))
x$limited <- x$raster_cells>250*x$requested
x$expected_hits <- NA_real_
RNGkind("Mersenne-Twister","Inversion","Rejection")
for(id in unique(x$project)){
  a <- at_load(id,root)
  for(i in which(x$limited&x$project==id)){
    M <- ncell(a$env$base)
    k <- x$requested[i]
    cells <- cellFromXY(a$env$base,a$panel[[x$species[i]]]$neg)
    set.seed(x$seed[i])
    hit <- sum(sample.int(M,5*k)%in%cells)
    stopifnot(min(k,hit)==x$returned[i],length(cells)==x$eligible[i])
    x$expected_hits[i] <- 5*k*length(cells)/M
  }
}
print(aggregate(cbind(requested,returned)~limited,x,sum))
print(sum(x$expected_hits,na.rm=TRUE))
