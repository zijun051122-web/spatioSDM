# Exploratory: the existing Portal group summaries were already known.
# Fixed before scoring here: one shared odd/even split of the station map,
# equal plots, equal available species within plots, and two one-sided tests.
source("docs/population-support.R",encoding="UTF-8")
portal_alpha <- .05/2

# Keep the previously defined five-lambda e-test unchanged except alpha.
portal_e <- local({
  env <- new.env(parent=globalenv())
  source("docs/population-test.R",local=env,encoding="UTF-8")
  env$pop_alpha <- portal_alpha
  env$pop_test
})

# For independent but not necessarily identical Bernoulli wins, the
# Chernoff upper-tail bound depends only on their average probability.
portal_win <- function(k,n,null=.5,alpha=portal_alpha) {
  stopifnot(k>=0,k<=n,n>0,null>0,null<1)
  r <- k/n
  log_p <- function(p) {
    if(p>=r) return(0)
    if(p<=0) return(-Inf)
    if(k==n) return(n*log(p))
    -n*(r*log(r/p)+(1-r)*log((1-r)/(1-p)))
  }
  a <- 0
  b <- r
  if(k>0) for(i in 1:70) {
    p <- (a+b)/2
    if(log_p(p)<log(alpha)) a <- p else b <- p
  }
  if(k>0) stopifnot(abs(log_p(a)-log(alpha))<1e-9)
  c(p=exp(log_p(null)),lower=a)
}

portal_pair <- function(f,plot,start,y) {
  m <- f$annual_mean
  anchor <- f
  anchor$parameters$share <- 0
  # Only POSITIVE knots enter the projection. Zero is an allowed observation
  # but not a knot. There is no cap or replacement of the original zero atom.
  knots <- portal_support(plot,start)
  values <- c(0,knots)
  stopifnot(length(knots)==48L,all(diff(values)>0))
  g <- observed_kernel(anchor,knots)
  l <- observed_kernel(f,knots)
  G <- g$crps(values)/m
  A <- l$crps(values)/m
  gain <- G-A
  raw <- transfer_score(f,values,1)/m
  err <- max(abs(c(raw[,"gamma"]-G-g$guaranteed_gain/m,
                   raw[,"transfer"]-A-l$guaranteed_gain/m)))
  i <- match(y,values)
  stopifnot(!anyNA(i),all(g$admissible(values)),all(l$admissible(values)),
            abs(g$mean/m-1)<1e-11,abs(l$mean/m-1)<1e-11,
            abs(g$zero-f$parameters$zero)<1e-11,abs(l$zero-g$zero)<1e-11,
            err<1e-8)
  data.frame(start=start,test=length(i),gamma=mean(G[i]),local=mean(A[i]),
             gain=mean(gain[i]),lower=min(gain),upper=max(gain),error=err)
}

portal_series <- function(x,y) {
  stopifnot(!any(x$group %in% y$group))
  fit <- fit_local_kernel(x$distance,group=x$group)
  m <- fit$annual_mean
  stopifnot(abs(m/mean(x$distance)-1)<1e-11,m>0)
  do.call(rbind,lapply(split(y,y$group),function(b) {
    d <- do.call(rbind,lapply(split(b,b$start),function(v)
      portal_pair(fit,v$group[1],v$start[1],v$distance)))
    averages <- vapply(d[c("gamma","local","gain","lower","upper")],
                       weighted.mean,numeric(1),w=d$test)
    stopifnot(sum(d$test)==nrow(b),all(d$lower<=d$gain),all(d$gain<=d$upper))
    data.frame(plot=b$group[1],series=x$series[1],train=nrow(x),test=nrow(b),
               starts=nrow(d),mean_km=m,positive=fit$parameters$positive,
               shape=fit$parameters$shape,bandwidth=fit$parameters$bandwidth,
               share=fit$parameters$share,as.data.frame(as.list(averages)),
               max_error=max(d$error))
  }))
}

portal_experiment <- function() {
  z <- prepare_population_portal()
  grid <- sort(names(.portal_state$support),method="radix")
  ranks <- seq_along(grid)
  split_id <- ifelse(ranks%%2==1,"train","test")
  counts <- table(factor(z$group,levels=grid),z$series)
  manifest <- data.frame(plot=grid,rank=ranks,set=split_id,as.data.frame.matrix(counts),
                         records=rowSums(counts),species=rowSums(counts>0))
  train <- grid[split_id=="train"]
  test <- grid[split_id=="test"]
  stopifnot(length(grid)==21L,all(z$group%in%grid),
            identical(test,c("11","13","15","17","2","21","23","4","6","8")),
            identical(grid[rowSums(counts)==0],c("10","16","23")),
            !any(train%in%test),sum(z$group%in%test)==2586L)
  series <- do.call(rbind,lapply(split(z,z$series),function(v)
    portal_series(v[v$group%in%train,],v[v$group%in%test,])))
  fields <- c("gamma","local","gain","lower","upper")
  plots <- do.call(rbind,lapply(split(series,series$plot),function(d)
    data.frame(plot=d$plot[1],test=sum(d$test),species=nrow(d),starts=sum(d$starts),
               as.data.frame(as.list(colMeans(d[fields]))))))
  n <- nrow(plots)
  N <- length(test)
  k <- sum(plots$gain>0)
  plots$win <- as.integer(plots$gain>0)
  plots$relative_pct <- 100*plots$gain/plots$gamma
  stopifnot(n==9L, sum(plots$test)==2586L,nrow(series)==26L,
            max(abs(plots$gain-(plots$gamma-plots$local)))<1e-12,
            !any(plots$plot%in%train),setequal(plots$plot,setdiff(test,"23")))
  blocks <- plots
  blocks$level <- "plot"
  blocks[fields] <- blocks[fields]/n
  score <- portal_e(blocks)
  names(score) <- sub("lower95$","lower975",names(score))
  # An empty plot has no measured win. Even with an unknown hypothetical
  # probability in [0,1], the N-slot average is >= n/N times the n-plot one.
  win <- portal_win(k,n)
  conservative <- portal_win(k,n,.5*N/n)
  # For a complete sweep, check against the elementary product formula.
  if(k==n) stopifnot(abs(win[["p"]]-.5^n)<1e-13,
                    abs(win[["lower"]]-portal_alpha^(1/n))<1e-13,
                    abs(conservative[["p"]]-(.5*N/n)^n)<1e-13)
  report <- data.frame(alpha=portal_alpha,score,win_rate=k/n,
             p_chernoff=win[["p"]],win_lower975=win[["lower"]],
             assigned=N,min_win_rate_assigned=k/N,
             p_chernoff_assigned=conservative[["p"]],
             win_lower975_assigned=n*win[["lower"]]/N)
  list(split=manifest,series=series,plots=plots,tests=report)
}

if(sys.nframe()==0L) {
  a <- portal_experiment()
  for(key in names(a)) write.csv(a[[key]],paste0("docs/population-portal-test-",key,".csv"),
                                row.names=FALSE)
  print(a$plots,digits=8,row.names=FALSE)
  print(a$tests,digits=10,row.names=FALSE)
}
