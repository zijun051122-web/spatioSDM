source("docs/transfer-evaluation.R",encoding="UTF-8")
source("R/local_kernel.R",encoding="UTF-8")
source("docs/population-animal/prepare.R",encoding="UTF-8")
source("docs/population-plant/prepare.R",encoding="UTF-8")
# Run at package root. Hold observation scaling, years, mean, zero probability
# and the parametric tuning procedure fixed at every comparison to Gamma.
popdata <- function() {
  u <- rbind(prepare_population_animal(),prepare_population_plant())
  stopifnot(nrow(u)==2931L,length(unique(u$dataset))==10L,sum(u$distance==0)==1197L)
  u$panel <- "new"
  v <- transfer_data()
  v$panel[v$panel=="fresh"] <- "third"
  stopifnot(!any(u$dataset%in%v$dataset))
  rbind(u,v)
}
pop_fit <- function(x,mode,var=TRUE,sym=TRUE) {
  forward <- mode!="group"
  g <- if(!forward || x$dataset[1]=="whooping_crane") x$group else NULL
  year <- if(forward) x$year else NULL
  .fit_transfer(x$distance,1,g,year,forward,1,var,sym)
}
pop_fold <- function(z,train,test,mode,i,quick=FALSE) {
  if (z$dataset[1]=="whooping_crane") train <- train & !z$group%in%z$group[test]
  x <- z[train,]
  u <- z[test,]
  stopifnot(nrow(x)>0,nrow(u)>0,!any(train & test),max(x$distance)>0,
     if(mode=="group") !any(x$group%in%u$group) else max(x$year)<min(u$year))
  mean_time <- mode!="group"
  g <- if(!mean_time || x$dataset[1]=="whooping_crane") x$group else seq_len(nrow(x))
  yr <- if(mean_time) x$year else NULL
  f <- pop_fit(x,mode)
  p <- f$parameters
  r <- f$annual_mean
  y <- u$distance
  ln <- if(!quick) .transfer_shape(.transfer_folds(x$distance,rep(1,nrow(x)),
            match(g,unique(g)),yr,mean_time,1),TRUE) else NULL
  ss <- transfer_score(f,y,1,ln)
  ref <- function(a,b) {
    old <- pop_fit(x,mode,a,b)
    stopifnot(abs(old$annual_mean/r-1)<1e-10,abs(old$parameters$positive-p$positive)<1e-12,
              abs(old$parameters$shape-p$shape)<1e-9)
    transfer_score(old,y,1)[,"transfer"]
  }
  loss <- cbind(new=ss[,"transfer"],gamma=ss[,"gamma"],transfer=ref(FALSE,FALSE))
  if(!quick) {
    loss <- cbind(loss,lognormal=ss[,"lognormal"],exponential=ss[,"exponential"],
       local_only=ss[,"local"])
    if (x$panel[1]=="new" || mode=="group") {
      loss <- cbind(loss,old_penalty=ref(TRUE,FALSE),fixed_width=ref(FALSE,TRUE))
    }
    if(x$panel[1]=="new") {
      a <- fit_adaptive_kernel(x$distance,group=x$group)
      l <- adaptive_law(a,x$distance/a$annual_mean)
      loss <- cbind(loss,adaptive=y+a$annual_mean*(l$c0-2*l$M(y/a$annual_mean)))
    }
  }
  h <- f$fit$cv[f$fit$selected,]
  stopifnot(all(is.finite(loss)),all(loss>=-1e-10*r),
            is.na(h$lower)||h$gain+1e-9*r>=h$lower)
  th <- unname(quantile(x$distance,.9,type=1))
  q0 <- p$positive*pgamma(th*p$positive/r,p$shape,rate=p$shape,lower.tail=FALSE)
  q <- if(th==0) p$positive else kernel_survival(th,f,1)
  data.frame(panel=x$panel[1],dataset=x$dataset[1],series=x$series[1],
    mode=mode,fold=i,train=nrow(x),test=length(y),groups=f$fit$groups,
    cutoff=if(mean_time) max(x$year) else NA_integer_,
    first_test=if(mean_time) min(u$year) else NA_integer_,
    mean_km=r,p_positive=p$positive,shape=p$shape,share=p$share,multiplier=p$bandwidth,
    min_width=p$relative_width[1],max_width=p$relative_width[2],
    inner_vs_half=h$gain,inner_lower=h$lower,
    brier_vs_gamma=mean((q-(y>th))^2-(q0-(y>th))^2),
    model=colnames(loss),crps=unname(colMeans(loss)),row.names=NULL)
}
pop_run <- function(z,iteration=0L) {
  g <- sort(unique(z$group),method="radix")
  if(iteration>0 && length(g)>5) {
    set.seed(32461+iteration*1024+sum(utf8ToInt(as.character(z$series[1]))))
    g <- sample(g)
  }
  f <- 1+(match(z$group,g)-1)%%min(5L,length(g))
  stopifnot(max(f)>1)
  out <- lapply(seq_len(max(f)),function(i) pop_fold(z,f!=i,f==i,"group",i,iteration>0))
  if(iteration==0L && !anyNA(z$year) && length(unique(z$year))>=2) {
    yy <- sort(unique(z$year))
    cut <- floor(2*length(yy)/3)
    out <- c(out,list(pop_fold(z,z$year<=yy[cut],z$year>yy[cut],"later",1L)),
      lapply(yy[-seq_len(cut)],function(y) pop_fold(z,z$year<y,z$year==y,"rolling",y)))
  }
  do.call(rbind,out)
}
pop_jobs <- function(tasks,workers=3L) {
  if(workers==1) return(lapply(tasks,function(j) pop_run(j$d,j$i)))
  cl <- NULL
  for (port in sample(17000:38000,4)) {
    cl <- tryCatch(parallel::makePSOCKcluster(workers,port=port),error=function(e) NULL)
    if(!is.null(cl)) break
  }
  if(is.null(cl)) return(pop_jobs(tasks,1L))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(root) {
    setwd(root)
    source("docs/population-evaluation.R",encoding="UTF-8")
    TRUE
  },getwd())
  parallel::parLapplyLB(cl,tasks,function(j) pop_run(j$d,j$i),chunk.size=1L)
}
pop_interval <- function(v) {
  n <- length(v)
  if(n<=9) return(study_interval(v))
  stopifnot(n==10)
  sep <- combn(2*n-1,n-1)
  w <- rbind(sep,2*n)-rbind(0,sep)-1
  mass <- exp(lgamma(n+1)-colSums(lgamma(w+1))-n*log(n))
  value <- as.vector(crossprod(w,v))/n
  ord <- order(value)
  stopifnot(abs(sum(mass)-1)<1e-10,abs(sum(mass*value)-mean(v))<1e-10)
  value[ord[1+findInterval(c(.025,.975),cumsum(mass[ord]))]]
}
pop_summary <- function(x,ci=TRUE) {
  by_key <- function(d,fields) split(d,combo(d,fields))
  ser <- do.call(rbind,lapply(by_key(x,c("panel","dataset","series","mode")),function(a) {
    v <- split(a,a$model)
    cr <- vapply(v,function(u) weighted.mean(u$crps,u$test),numeric(1))
    stopifnot(all(cr>0))
    data.frame(panel=a$panel[1],dataset=a$dataset[1],series=a$series[1],mode=a$mode[1],
      test=sum(v$new$test),model=names(cr),crps=unname(cr),gain=1-unname(cr["new"])/cr,
      vs_gamma=1-cr/unname(cr["gamma"]),brier_vs_gamma=weighted.mean(v$new$brier_vs_gamma,v$new$test),
      row.names=NULL)
  }))
  src <- aggregate(cbind(gain,vs_gamma,brier_vs_gamma)~panel+dataset+mode+model,ser,mean)
  stats <- do.call(rbind,lapply(by_key(src,c("panel","mode","model")),function(a) {
    v <- a$gain
    q <- if(ci) pop_interval(v) else c(NA,NA)
    w <- sum(v>1e-10)
    t <- sum(abs(v)<=1e-10)
    n <- length(v)
    data.frame(panel=a$panel[1],mode=a$mode[1],model=a$model[1],studies=n,wins=w,ties=t,
       mean=mean(v),median=median(v),lo=q[1],hi=q[2],min_omit=min((sum(v)-v)/(n-1)),
       max_omit=max((sum(v)-v)/(n-1)),sign_p=if(n>t) binom.test(w,n-t)$p.value else NA_real_,
       vs_gamma=mean(a$vs_gamma),brier_vs_gamma=mean(a$brier_vs_gamma))
  }))
  list(folds=x,series=ser,sources=src,summary=stats)
}
run_population <- function(workers=3L) {
  z <- popdata()
  parts <- split(z,combo(z,c("panel","dataset","series")))
  tasks <- lapply(parts,function(d) list(d=d,i=0L))
  x <- do.call(rbind,pop_jobs(tasks,workers))
  old <- subset(read.csv("docs/transfer-folds.csv"),model%in%c("transfer","gamma"))
  review <- merge(old,subset(x,panel!="new"),by=c("dataset","series","mode","fold","model"))
  stopifnot(nrow(review)==nrow(old),max(abs(review$crps.x/review$crps.y-1))<1e-8,
            sum(subset(x,panel=="new"&mode=="group"&model=="new")$test)==2931)
  # Previous adaptive fits are unchanged on historical panels.
  prev <- subset(read.csv("docs/transfer-folds.csv"),model=="adaptive")
  key <- c("dataset","series","mode","fold")
  duplicate <- subset(x,panel!="new" & model=="new")
  copy <- merge(duplicate,prev[c(key,"crps")],by=key,suffixes=c("",".adaptive"))
  stopifnot(nrow(copy)==nrow(duplicate))
  copy$model <- "adaptive"
  copy$crps <- copy$crps.adaptive
  ans <- pop_summary(rbind(x,copy[names(x)]))
  for(nm in names(ans)) write.csv(ans[[nm]],paste0("docs/population-",nm,".csv"),row.names=FALSE)
  print(subset(ans$summary,model=="gamma"|panel=="new"&model=="transfer"),digits=5,row.names=FALSE)
  invisible(ans)
}
if(sys.nframe()==0L) run_population()
