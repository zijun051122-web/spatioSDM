source("docs/population-evaluation.R",encoding="UTF-8")
source("R/transport_kernel.R",encoding="UTF-8")
source("docs/population-portal/prepare.R",encoding="UTF-8")

risk_data <- function(fresh=TRUE) {
  if(!fresh) {
    x <- popdata()
    x$panel[x$panel=="new"] <- "fourth"
    p <- prepare_population_portal()[names(x)[names(x)!="panel"]]
    p$panel <- "portal"
    return(rbind(x,p))
  }
  source("docs/risk-animal/prepare.R",encoding="UTF-8")
  source("docs/risk-plant/prepare.R",encoding="UTF-8")
  x <- rbind(prepare_risk_animal(),prepare_risk_plant())
  x$panel <- "fresh"
  x$group <- as.character(x$group)
  stopifnot(!anyNA(x[c("distance","series","dataset","group")]),
    !any(x$dataset%in%c(read.csv("docs/population-sources.csv")$dataset,"Portal")),
    all(is.finite(x$distance)&x$distance>=0))
  x
}
risk_fold <- function(z,train,test,mode,i) {
  if(z$dataset[1]=="whooping_crane") train <- train & !z$group%in%z$group[test]
  x <- z[train,]
  y <- z[test,]
  forward <- mode!="group"
  g <- if(!forward || x$dataset[1]=="whooping_crane") x$group else NULL
  yr <- if(forward) x$year else NULL
  stopifnot(nrow(x)>0,nrow(y)>0,!any(train&test),
    if(forward) max(x$year)<min(y$year) else !any(x$group%in%y$group))
  setup <- .transfer_setup(x$distance,1,g,yr,forward,1)
  fit <- .transport_fit(setup,forward,forward)
  stable <- .transport_fit(setup,forward,forward,TRUE)
  a <- transport_crps(fit,y$distance)
  static <- if(forward) .transport_fit(setup,FALSE,forward) else fit
  old <- fit_local_kernel(x$distance,group=g,year=yr)
  scores <- transfer_score(old,y$distance,1,.transfer_shape(setup$folds,TRUE))
  fixed <- .fit_transfer(x$distance,1,g,yr,forward,1,FALSE,TRUE)
  v <- cbind(transport=a$transport,gamma=a$gamma,local=scores[,"transfer"],
    fixed=transfer_score(fixed,y$distance,1)[,"transfer"],lognormal=scores[,"lognormal"],
    exponential=scores[,"exponential"],static=transport_crps(static,y$distance)$transport,
    stabilized=transport_crps(stable,y$distance)$transport)
  p <- fit$parameters
  r <- fit$annual_mean
  stopifnot(max(abs(scores[,"gamma"]-a$gamma))<1e-8*r,
    max(abs(a$gamma-a$transport-a$gain))<1e-8*r,
    all(a$gain>=a$lower & a$gain<=a$upper),all(is.finite(v)),all(v>=-1e-10*r))
  data.frame(panel=x$panel[1],dataset=x$dataset[1],series=x$series[1],
    mode=mode,fold=i,train=nrow(x),test=nrow(y),groups=fit$fit$groups,
    cutoff=if(forward) max(x$year) else NA,first_test=if(forward) min(y$year) else NA,
    mean_km=r,p_positive=p$positive,shape=p$shape,lambda=fit$fit$lambda,
    effective=stable$fit$calibration_groups,penalty_stable=stable$fit$lambda,
    calibration_n=fit$fit$calibration_n,training_gain=fit$fit$training_gain,
    training_lower=fit$fit$training_lower,model=colnames(v),crps=unname(colMeans(v)),row.names=NULL)
}
risk_run <- function(z) {
  g <- sort(unique(z$group),method="radix")
  f <- 1+(match(z$group,g)-1)%%min(5L,length(g))
  if("common_fold"%in%names(z) && !anyNA(z$common_fold)) f <- z$common_fold
  stopifnot(max(f)>1)
  out <- lapply(seq_len(max(f)),function(i) risk_fold(z,f!=i,f==i,"group",i))
  if(!anyNA(z$year) && length(unique(z$year))>=2) {
    yy <- sort(unique(z$year))
    cut <- floor(2*length(yy)/3)
    out <- c(out,list(risk_fold(z,z$year<=yy[cut],z$year>yy[cut],"later",1L)),
      lapply(yy[-seq_len(cut)],function(y) risk_fold(z,z$year<y,z$year==y,"rolling",y)))
  }
  do.call(rbind,out)
}
risk_jobs <- function(parts,workers) {
  if(workers<=1) return(lapply(parts,risk_run))
  cl <- tryCatch(parallel::makePSOCKcluster(workers,port=sample(17000:38000,1)),error=function(e) NULL)
  if(is.null(cl)) return(risk_jobs(parts,1L))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(root) {
    setwd(root)
    source("docs/risk-evaluation.R",encoding="UTF-8")
    TRUE
  },getwd())
  parallel::parLapplyLB(cl,parts,function(z) risk_run(z),chunk.size=1L)
}
risk_summary <- function(folds) {
  keys <- c("panel","dataset","series","mode")
  ser <- do.call(rbind,lapply(split(folds,combo(folds,keys)),function(z) {
    s <- split(z,z$model)
    l <- vapply(s,function(q) weighted.mean(q$crps,q$test),numeric(1))
    data.frame(z[rep(1,length(l)),keys],test=sum(s$gamma$test),model=names(l),crps=unname(l),
      gain=unname(1-l["transport"]/l),vs_gamma=unname(1-l/l["gamma"]),row.names=NULL)
  }))
  src <- aggregate(cbind(gain,vs_gamma)~panel+dataset+mode+model,ser,mean)
  tab <- do.call(rbind,lapply(split(src,combo(src,c("panel","mode","model"))),function(z) {
    x <- z$gain
    data.frame(z[1,c("panel","mode","model")],n=length(x),wins=sum(x>1e-10),
       ties=sum(abs(x)<=1e-10),mean=mean(x),median=median(x),vs_gamma=mean(z$vs_gamma),
       min_omit=if(length(x)>1) min((sum(x)-x)/(length(x)-1)) else NA,
       max_omit=if(length(x)>1) max((sum(x)-x)/(length(x)-1)) else NA)
  }))
  list(folds=folds,series=ser,sources=src,summary=tab)
}
run_risk <- function(fresh=TRUE,workers=3L) {
  z <- risk_data(fresh)
  if(fresh) {
    # Align outer folds of the six independently fitted Sunyer strata.
    # Keep the original series-wise split as a sensitivity analysis.
    z$common_fold <- NA_integer_
    i <- z$dataset=="Sunyer2013"
    u <- z[i,]
    g <- sort(unique(u$group),method="radix")
    z$common_fold[i] <- 1+(match(u$group,g)-1)%%5L
    v <- do.call(rbind,lapply(split(u,u$series),risk_run))
    write.csv(risk_summary(v)$sources,"docs/risk-sunyer-separate.csv",row.names=FALSE)
  }
  x <- do.call(rbind,risk_jobs(split(z,combo(z,c("dataset","series"))),workers))
  stopifnot(sum(subset(x,mode=="group" & model=="transport")$test)==nrow(z))
  if(!fresh) {
    prev <- subset(read.csv("docs/population-folds.csv"),model%in%c("new","gamma","fixed_width"))
    prev$model[prev$model=="new"] <- "local"
    prev$model[prev$model=="fixed_width"] <- "fixed"
    ref <- merge(prev,x,by=c("dataset","series","mode","model","fold"))
    stopifnot(nrow(ref)==nrow(prev),max(abs(ref$crps.x/ref$crps.y-1))<1e-8)
  }
  ans <- risk_summary(x)
  for(nm in names(ans)) write.csv(ans[[nm]],paste0("docs/risk-",if(fresh)"new-" else "old-",nm,".csv"),row.names=FALSE)
  print(subset(ans$summary,model=="gamma"|mode=="group"&model%in%c("local","fixed")),digits=4,row.names=FALSE)
  invisible(ans)
}
if(sys.nframe()==0L) run_risk(!"old"%in%commandArgs(trailingOnly=TRUE))
