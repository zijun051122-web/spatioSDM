# Exploratory only. Select retention inside the original historical folds.
source("docs/relay-evaluation.R",encoding="UTF-8")
ry_adapt <- function(job,root) {
  id <- job$project
  s <- job$species
  message(id," ",s)
  a <- at_load(id,ry_root(id,root))
  d <- readRDS(file.path(root,paste0(id,"-panel.rds")))
  obj <- at_spatio(file.path(root,id),s)
  old <- obj$selection
  yrs <- a$years
  h <- ry_history(d,a,s)
  sel <- fit_range_dynamics(h,a$env$base,yrs[1],diff(yrs),method="maxnet",
    fit_args=list(classes="lq",regmult=1),retention="auto")
  scores <- sel$scores
  stopifnot(!sel$fallback,all.equal(old$state,sel$state),
            isTRUE(all.equal(old$scores,scores[1:4,names(old$scores)],check.attributes=FALSE)))
  best <- function(i)i[which.min(scores$mse[i])]
  choice <- c(adaptive=best(1:8),window_auto=best(which(scores$kernel=="window")),
              off_tuned=best(which(!scores$persistence)))
  stopifnot(sel$persistence==scores$persistence[choice[1]],sel$selected==scores$kernel[choice[1]])
  out <- list()
  for(sc in names(a$paths)){
    x <- obj$runs[[sc]]$suitability
    for(m in names(choice)){
      u <- scores[choice[m],]
      r <- if(m=="adaptive")range_dynamics_series(x,yrs,sel) else
        range_dynamics_series(x,yrs,sel,kernel=u$kernel,weight=u$weight,persistence=u$persistence)
      for(i in 2:3){
        z <- a$panel[[s]]$test
        h <- z[z$year==yrs[i],]
        p <- values(r$invadable[[i-1]],mat=FALSE)[h$cell]
        stopifnot(all(is.finite(p)))
        out[[length(out)+1L]] <- data.frame(batch=if(id%in%ry_old)"legacy"else"new",
            project=id,species=s,scenario=sc,year=yrs[i],horizon=i-1,model=m,
            persistence=u$persistence,kernel=u$kernel,weight=u$weight,cv=u$mse,
            at_score(h$detected,h$start,p,as.integer(p>=.5)))
      }
    }
  }
  do.call(rbind,out)
}
ry_adapt_run <- function(root,workers=1L){
  jobs <- do.call(rbind,lapply(c(ry_new,ry_old),function(id)
     data.frame(project=id,species=names(at_load(id,ry_root(id,root))$panel))))
  tasks <- lapply(seq_len(nrow(jobs)),function(i)jobs[i,])
  if(workers>1L){
    cl <- parallel::makePSOCKcluster(workers,port=sample(31500:39990,1),
                       outfile=file.path(root,"retention.log"))
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl,function(wd) {
      setwd(wd)
      source("docs/relay-retention.R",encoding="UTF-8")
      pkgload::load_all(".",quiet=TRUE)
      TRUE
    },getwd())
    results <- parallel::parLapplyLB(cl,tasks,ry_adapt,root=root,chunk.size=1L)
  }else results <- lapply(tasks,ry_adapt,root=root)
  x <- do.call(rbind,results)
  stopifnot(nrow(x)==552)
  write.csv(x,"docs/relay-retention.csv",row.names=FALSE,na="")
}
if(sys.nframe()==0L){
  pkgload::load_all(".",quiet=TRUE)
  args <- commandArgs(TRUE)
  ry_adapt_run(args[1],if(length(args)>1L)as.integer(args[2])else 1L)
}
