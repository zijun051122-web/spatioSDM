# Exploratory alert scores. Run after front-run.R. The prediction target is
# the event (baseline absent, future detected), not future detection alone.
source("docs/front-evaluation.R",encoding="UTF-8")

fr_turnover_all <- function(root) {
  rows <- list()
  for(id in fr_all) {
    a <- at_load(id,root)
    year <- a$years[1]
    for(s in names(a$panel)) {
      g <- a$panel[[s]]
      path <- file.path(root,id,s,"native",s,paste0(year,"_ensembled.grd"))
      H <- setValues(rast(a$env$base[[1]]),values(rast(path),mat=FALSE))
      for(t in 1:2) for(east in c(TRUE,FALSE)) {
        d <- g$test[g$test$year==a$years[t+1L] & g$test$east==east,]
        lag <- a$years[t+1L]-year
        result <- survey_turnover(H,year,lag,g$history,a$rate[s],d$cell,east)
        eligible <- if(east)rep(TRUE,nrow(d)) else d$start==0
        target <- d$start==0 & d$detected==1
        for(model in c("dual","window")) for(rule in c(20L,75L)) {
          w <- survey_alerts(result[[model]],ceiling(rule*sum(eligible)/100),eligible)
          rows[[length(rows)+1L]] <- data.frame(cohort=a$cohort,project=id,species=s,
            area=if(east)"east" else "west",horizon=t,year=year+lag,requested=lag,
            used=result$lag,pairs=result$pairs,sources=result$sources,model=model,
            rule=paste0("top",rule),eligible=sum(eligible),gains=sum(target),
            alerts=sum(w),hits=sum(w[target]),recall=mean(w[target]))
        }
      }
    }
  }
  d <- do.call(rbind,rows)
  stopifnot(nrow(d)==1216L)
  write.csv(d,"docs/front-turnover.csv",row.names=FALSE,na="")
}
if(sys.nframe()==0L) {
  pkgload::load_all(".",quiet=TRUE)
  fr_turnover_all(commandArgs(TRUE)[1])
}
