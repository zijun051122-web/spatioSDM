# Run from the repository root. One fixed, disjoint holdout per series.
source("docs/transfer-evaluation.R", encoding="UTF-8")
source("R/local_kernel.R", encoding="UTF-8")
source("docs/population-plant/prepare.R", encoding="UTF-8")
source("docs/population-animal/prepare.R", encoding="UTF-8")

# Constants decided without scoring any held-out records.
pop_fractions <- c(.125, .25, .5, .75, 1)
pop_alpha <- .05

pop_split <- function(d) {
  stopifnot(nrow(d)==2931L, !anyNA(d[c("dataset","series","group","distance")]),
            all(is.finite(d$distance)), all(d$distance>=0))
  d$key <- paste(d$dataset,d$series,sep="/")
  # Butler numbers are plant IDs at Cato Ridge and survey years at Cumberland.
  # All Sidhu cache IDs and BenZvi nest IDs are unique across owners/species.
  d$physical <- ifelse(d$dataset=="Butler2023",paste(d$series,d$group,sep="/"),d$group)
  d$block <- paste(d$dataset,d$physical,sep="/")
  d$rank <- as.integer(ave(d$group,d$key,FUN=function(g)
    match(g,sort(unique(g),method="radix"))))
  d$set <- ifelse(d$rank%%2==1,"train","test")
  g <- unique(d[c("dataset","series","group","physical","block","rank","set")])
  shared <- names(which(table(g$block)>1))
  b <- subset(g,dataset=="Burt2022")
  stopifnot(length(unique(d$dataset))==10L, length(unique(d$key))==17L,
            setequal(shared,unique(b$block)),
            all(table(b$series,b$physical)==1L),
            setequal(b$physical[b$set=="train"],c("52","53S")),
            setequal(b$physical[b$set=="test"],c("53N","54S")),
            !any(d$block[d$set=="test"] %in% d$block[d$set=="train"]),
            sum(d$set=="test")==1263L, length(unique(d$block))==421L,
            length(unique(d$block[d$set=="test"]))==209L,
            all(table(d$key,d$set)>0L))
  d
}

# Bound Gamma minus local-kernel CRPS, divided by training mean.
# Between consecutive grid points, both integrated survivors are monotone.
# Beyond the last knot U=1 and G tends to 1. Nothing uses a test distance.
pop_bounds <- function(fit) {
  p <- fit$parameters
  a <- p$share
  cg <- .transfer_gc(p$shape)
  cm <- (1-a)^2*cg+a^2*p$local$c0+2*a*(1-a)*p$cross
  offset <- p$positive*(cg-cm)
  u <- p$local$knots
  z <- sort(unique(c(u,seq(0,max(u),length.out=100001L))))
  U <- .transfer_piece(z,p$local,TRUE)
  G <- .speed_integral(z,p$shape,1)
  stopifnot(min(diff(U))>=-1e-10, min(diff(G))>=-1e-10,
            abs(tail(U,1)-1)<1e-10, max(G)<=1+1e-10, a>0, a<=1)
  lo <- min(0,head(U,-1)-tail(G,-1))
  hi <- max(0,tail(U,-1)-head(G,-1),1-tail(G,1))
  c(offset=offset,lower=offset+2*a*lo-1e-10,upper=offset+2*a*hi+1e-10)
}

pop_fit <- function(d) {
  train <- subset(d,set=="train")
  test <- subset(d,set=="test")
  f <- fit_local_kernel(train$distance,group=train$group)
  m <- f$annual_mean
  par <- f$parameters
  limits <- pop_bounds(f)
  stopifnot(m>0, abs(m-mean(train$distance))<=1e-10*m,
            abs(par$positive-mean(train$distance>0))<=1e-12,
            if (length(unique(train$group))==1L)
              par$share==.5 && par$bandwidth==1 else TRUE)
  list(train=train,test=test,fit=f,bounds=limits)
}

pop_score <- function(obj,studies,series) {
  x <- obj$train
  z <- obj$test
  f <- obj$fit
  p <- f$parameters
  m <- f$annual_mean
  b <- obj$bounds
  y <- z$distance
  q <- transfer_score(f,y,1)[,c("gamma","transfer"),drop=FALSE]/m
  h <- y*p$positive/m
  gain <- b[["offset"]]+2*p$share*(.transfer_piece(h,p$local,TRUE)-
                                     .speed_integral(h,p$shape,1))
  stopifnot(max(abs(gain-(q[,"gamma"]-q[,"transfer"])))<1e-10,
            all(gain>=b[["lower"]]), all(gain<=b[["upper"]]))
  series_weight <- 1/(studies*series)
  w <- series_weight/nrow(z)
  results <- data.frame(dataset=z$dataset[1],series=z$series[1],
      train=nrow(x),test=nrow(z),train_groups=length(unique(x$block)),
      test_groups=length(unique(z$block)),positive=p$positive,mean_km=m,
      train_max_km=max(x$distance),train_max_fraction=max(x$distance)/sum(x$distance),
      train_nonzero=sum(x$distance>0),test_nonzero=sum(y>0),
      test_mean_km=mean(y),test_max_km=max(y),
      gamma_shape=p$shape,bandwidth=p$bandwidth,share=p$share,
      weight=series_weight,gamma=mean(q[,"gamma"]),local=mean(q[,"transfer"]),
      gain=mean(gain),relative_pct=100*mean(gain)/mean(q[,"gamma"]),
      lower=b[["lower"]],upper=b[["upper"]])
  # Contributions below already include ALL final weights. Never average
  # group means further: differently sized test groups need different weights.
  rows <- data.frame(dataset=z$dataset,physical=z$physical,weight=w,
      gamma=w*q[,"gamma"],local=w*q[,"transfer"],gain=w*gain,
      lower=w*b[["lower"]],upper=w*b[["upper"]],test=1L)
  list(series=results,rows=rows)
}

pop_blocks <- function(rows,level) {
  keys <- if(level=="study") "dataset" else c("dataset","physical")
  v <- aggregate(rows[c("test","weight","gamma","local","gain","lower","upper")],
                 rows[keys],sum)
  if(level=="study") v$physical <- NA_character_
  v$level <- level
  stopifnot(abs(sum(v$weight)-1)<1e-12,
            all(v$gain>=v$lower),all(v$gain<=v$upper),
            max(abs(v$gamma-v$local-v$gain))<1e-10)
  v[c("level","dataset","physical","test","weight","gamma","local","gain","lower","upper")]
}

# Products have nonnegative factors on the entire range. Work on the log
# scale, including the final arithmetic mean over the five common lambdas.
pop_test <- function(blocks) {
  x <- blocks$gain
  lo <- blocks$lower
  hi <- blocks$upper
  L <- sum(lo)
  H <- sum(hi)
  n <- length(x)
  V <- sum((hi-lo)^2)
  B <- max(-lo)
  stopifnot(B>0, V>0, L<0, H>0, L > -n*B) # non-degenerate in both analyses
  lambda <- pop_fractions/B
  logs <- function(v) vapply(lambda,function(t) sum(log1p(pmax(-1,t*v))),numeric(1))
  terms <- logs(x)
  mix <- function(z) {
    m <- max(z)
    if(!is.finite(m)) return(m)
    m+log(mean(exp(z-m)))
  }
  log_e <- function(delta) mix(terms-n*log1p(lambda*delta/n))
  target <- log(1/pop_alpha)
  # Left endpoint of the non-rejected interval. Return the conservative
  # (smaller) endpoint of the final bracket rather than rounding a root up.
  a <- L
  b <- H
  if (log_e(a)>target) {
    stopifnot(log_e(b)<target)
    for (j in 1:70) {
      mid <- (a+b)/2
      if (log_e(mid)>target) a <- mid else b <- mid
    }
    stopifnot(abs(log_e(a)-target)<1e-9)
  }
  e <- exp(log_e(0))
  # This upper bound on the e-value uses only the allowable ranges.
  e_upper <- exp(mix(logs(hi)))
  e_direct <- mean(vapply(lambda,function(t) prod(1+t*x),numeric(1)))
  stopifnot(abs(e-e_direct)<1e-9,e<=e_upper)
  radius <- sqrt(log(1/pop_alpha)*V/2)
  data.frame(level=blocks$level[1],blocks=n,positive=sum(x>0),test=sum(blocks$test),
      gamma=sum(blocks$gamma),local=sum(blocks$local),gain=sum(x),
      relative_pct=100*sum(x)/sum(blocks$gamma),range_low=L,range_high=H,
      max_neg_lower=B,lambda_max=max(lambda),e_zero=e,p_e=min(1,1/e),
      e_lower95=a,e_upper_possible=e_upper,hoeffding_radius=radius,
      hoeffding_lower95=max(L,sum(x)-radius),
      p_hoeffding=exp(-2*max(0,sum(x))^2/V))
}

# Post-hoc mathematical counterexamples. These are not observed outcomes
# and are never used to choose a model, range, coefficient or test.
# In each affected study one Bernoulli switch controls all listed series.
pop_counterexample <- function(models,series) {
  S <- sum(series$weight*series$gain)
  construct <- function(meters,q,require_seen) {
    idx <- match(names(meters),series$series)
    stopifnot(!anyNA(idx),!anyDuplicated(series$series))
    drops <- vapply(seq_along(idx),function(i) {
      j <- idx[i]
      f <- models[[j]]$fit
      y <- meters[i]/1000
      stopifnot(series$series[j]==models[[j]]$test$series[1],
                !require_seen || any(abs(models[[j]]$train$distance-y)<1e-12))
      sc <- transfer_score(f,unname(y),1)
      alternative <- (sc[1,"gamma"]-sc[1,"transfer"])/f$annual_mean
      series$weight[j]*(series$gain[j]-alternative)
    },numeric(1))
    k <- length(unique(series$dataset[idx]))
    mu <- S-(1-q)*sum(drops)
    prob <- q^k
    stopifnot(mu<0,prob>pop_alpha)
    data.frame(replacements_from_train=require_seen,switched_studies=k,
               observed=S,all_switched=S-sum(drops),per_study_keep=q,
               null_expectation=mu,prob_observed=prob)
  }
  rbind(construct(c(Messor_arenarius=2),.35,FALSE),
        construct(c(Messor_arenarius=.5,Messor_ebeninus=1.4,
                    "Tamiasciurus hudsonicus grahamensis"=1116.42,
                    "Maculinea teleius"=0,"Rhinella marina"=0),.49,TRUE))
}

population_test <- function() {
  d <- pop_split(rbind(prepare_population_plant(),prepare_population_animal()))
  partition <- aggregate(list(records=rep(1L,nrow(d))),
      d[c("dataset","series","physical","rank","set")],sum)
  partition <- partition[order(partition$dataset,partition$series,partition$rank,
                               method="radix"),]
  models <- lapply(split(d,d$key),pop_fit)
  counts <- table(unique(d[c("dataset","series")])$dataset)
  scored <- lapply(models,function(obj)
    pop_score(obj,length(counts),unname(counts[[obj$test$dataset[1]]])))
  list_bind <- function(field) do.call(rbind,lapply(scored,"[[",field))
  series <- list_bind("series")
  rows <- list_bind("rows")
  sources <- pop_blocks(rows,"study")
  groups <- pop_blocks(rows,"group")
  tests <- rbind(pop_test(sources),pop_test(groups))
  stopifnot(all(abs(sources$weight-.1)<1e-12),all(tests$blocks==c(10L,209L)),
            all(abs(tests$gain-sum(series$weight*series$gain))<1e-12),
            abs(diff(tests$gamma))<1e-12,abs(diff(tests$local))<1e-12,
            sum(groups$dataset=="Burt2022")==2L)
  list(split=partition,series=series,blocks=rbind(sources,groups),tests=tests,
       counterexamples=pop_counterexample(models,series))
}

if (sys.nframe()==0L) {
  ans <- population_test()
  for (key in names(ans)) {
    write.csv(ans[[key]],paste0("docs/population-test-",key,".csv"),row.names=FALSE,na="")
  }
  print(ans$tests,digits=9)
  print(ans$counterexamples,digits=9)
  x <- subset(ans$blocks,level=="study")
  print(data.frame(dataset=x$dataset,test=x$test,gamma=x$gamma/x$weight,
        local=x$local/x$weight,gain=x$gain/x$weight,pct=100*x$gain/x$gamma),digits=8)
}
