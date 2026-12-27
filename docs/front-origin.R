# Additional diagnostics on fresh projects only. The native reference has
# projected sources, even in the withheld area. No later labels enter forecasts.
source("docs/front-evaluation.R",encoding="UTF-8")
fr_origin <- function(id,a,s,root) {
  path <- file.path(root,id,s)
  yrs <- a$years
  g <- a$panel[[s]]
  idx <- unique(g$test$cell)
  use <- function(y,variant="native",what="ensembled",spread=TRUE) {
    v <- if(y==yrs[1])rast(file.path(path,variant,s,paste0(y,"_",what,".grd")))else
      at_read(path,variant,s,"static",y,what,spread)
    setValues(rast(a$env$base[[1]]),values(v,mat=FALSE))
  }
  H <- rast(lapply(yrs,use,spread=FALSE))
  B <- rast(lapply(yrs[-1],use))
  st <- g$history
  base <- st[st$year==yrs[1],]
  get <- function(k,h=base,b=NULL)survey_diffusion(H,yrs,h,a$rate[s],k,
          cells=idx,reference=b)$scores
  dual <- get("dual")
  window <- get("window")
  M <- values(rast(lapply(yrs[-1],use,variant="matched")))[idx,,drop=FALSE]
  native <- values(B)[idx,,drop=FALSE]
  blinded <- values(use(yrs[1],what="binary"),mat=FALSE)[idx]
  lag <- values(rast(lapply(yrs[-1],use,variant="matched",what="binary")))[idx,,drop=FALSE]
  raw <- values(rast(lapply(yrs[-1],use,what="binary")))[idx,,drop=FALSE]
  p <- list(mega=M,mega_native=native,dual=dual,window=window,habitat=get("habitat"),
            protected=.survey_limit(dual,M,.04),native_limited=get("dual",base,B),
            past_dual=get("dual",st),past_window=get("window",st),
            prior=matrix(mean(g$base$detected),length(idx),2))
  out <- list()
  for(t in 1:2)for(east in c(TRUE,FALSE)){
    v <- g$test[g$test$year==yrs[t+1] & g$test$east==east,]
    i <- match(v$cell,idx)
    can <- if(east)rep(TRUE,nrow(v)) else v$start==0
    y <- v$detected
    gained <- y==1 & v$start==0
    budget <- sum(lag[i,t]*can)
    budget_native <- sum(raw[i,t]*can)
    for(m in names(p)){
      x <- p[[m]][i,t]
      n <- native[i,t]
      z <- x-y
      w <- survey_alerts(x,budget,can)
      w_native <- survey_alerts(x,budget_native,can)
      out[[length(out)+1]] <- data.frame(project=id,species=s,area=if(east)"east"else"west",
          horizon=t,year=yrs[t+1],model=m,n=length(y),positive=sum(y),
          native_start=sum(blinded[i]),predicted=mean(x),mse=mean(z^2),
          bias2=mean(z)^2,centered=mean((z-mean(z))^2),
          penalty=max(pmax(x^2-n^2,(1-x)^2-(1-n)^2)),gains=sum(gained),
          budget=budget,hits=sum(w*gained),gain_recall=mean(w[gained]),
          native_budget=budget_native,native_hits=sum(w_native*gained),
          native_gain_recall=mean(w_native[gained]),
          abs_window=mean(abs(x-window[i,t])),
          abs_prior=mean(abs(x-p$habitat[i,t])))
    }
  }
  do.call(rbind,out)
}
fr_origin_all <- function(root) {
  data <- lapply(fr_fresh,function(id){
    a <- at_load(id,root)
    do.call(rbind,lapply(names(a$panel),function(s)fr_origin(id,a,s,root)))
  })
  x <- do.call(rbind,data)
  stopifnot(nrow(x)==1200,!anyNA(x$mse),max(x$penalty[x$model=="native_limited"])<=.04+1e-10)
  write.csv(x,"docs/front-origin.csv",row.names=FALSE,na="")
}
if(sys.nframe()==0L) {
  pkgload::load_all(".",quiet=TRUE)
  fr_origin_all(commandArgs(TRUE)[1])
}
