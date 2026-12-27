# Exploratory controls after seeing the primary results. No parameters refitted.
# Give both procedures the same training history, habitat and dynamic filter.
source("docs/relay-evaluation.R",encoding="UTF-8")
ry_equal <- function(id,s,root,a) {
  path <- file.path(ry_root(id,root),id,s)
  obj <- at_spatio(file.path(root,id),s)
  sel <- obj$selection
  st <- sel$state
  g <- a$panel[[s]]
  src <- as.numeric(seq_along(st$visits)%in%st$positive)
  yrs <- a$years
  base <- rast(file.path(path,"native",s,paste0(yrs[1],"_ensembled.grd")))
  base <- values(base,mat=FALSE)
  out <- list()
  for(sc in names(a$paths)){
    resident <- free <- src
    for(i in 2:3) {
      y <- yrs[i]
      h <- g$test[g$test$year==y,]
      H <- values(at_read(path,"native",s,sc,y,"ensembled",FALSE),mat=FALSE)
      B <- values(at_read(path,"matched",s,sc,y,"ensembled",TRUE),mat=FALSE)
      # Actual unmodified official constrained score divided by its input.
      # A zero denominator contains no information on reach.
      stopifnot(all(B<=H+1e-5,na.rm=TRUE))
      reach <- ifelse(H>0,pmin(1,B/H),1)
      p <- .range_propensity(st,H,mean(base[st$cell]))
      r <- st$rho^(y-yrs[i-1])
      resident <- r*resident+(1-r)*p*(resident+(1-resident)*reach)
      free <- r*free+(1-r)*p
      fitted <- free+sel$weight*(resident-free)
      ours <- values(obj$runs[[sc]]$invadable[[i-1]],mat=FALSE)
      frame <- list(mega=B,mega_history=fitted,mega_history_full=resident,
                    common_free=free,relay=ours)
      idx <- h$cell
      stopifnot(all(h$start==src[idx]),all(is.finite(reach[idx])))
      for(m in names(frame)) {
        q <- frame[[m]][idx]
        auc0 <- function(b){
          ix <- h$start==b
          v <- h$detected[ix]
          n <- sum(v)
          if(n==0 || n==length(v))return(NA_real_)
          (sum(rank(q[ix])[v==1])-n*(n+1)/2)/(n*(length(v)-n))
        }
        z <- at_score(h$detected,h$start,q,as.integer(q>=.5))
        out[[length(out)+1L]] <- data.frame(batch=if(id%in%ry_old)"legacy"else"new",
          project=id,species=s,scenario=sc,year=y,horizon=i-1,model=m,
          n=z$n,zero=sum(H[idx]==0),mse=z$mse,error05=z$error,
          auc=z$auc,auc0=auc0(0),auc1=auc0(1),gain05=z$gain_recall,loss05=z$loss_recall)
      }
    }
  }
  do.call(rbind,out)
}
ry_equal_all <- function(root) {
  rows <- lapply(c(ry_new,ry_old),function(id){
    message(id)
    a <- at_load(id,ry_root(id,root))
    do.call(rbind,lapply(names(a$panel),function(s)ry_equal(id,s,root,a)))
  })
  x <- do.call(rbind,rows)
  stopifnot(nrow(x)==920)
  write.csv(x,"docs/relay-equal.csv",row.names=FALSE,na="")
}
if(sys.nframe()==0L){
  pkgload::load_all(".",quiet=TRUE)
  ry_equal_all(commandArgs(TRUE)[1])
}
