# Rscript --vanilla docs/colonisation/inventory.R EXTERNAL_DIRECTORY
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
pkgload::load_all(".",quiet=TRUE)
for (x in c("archive","panels","models"))
  source(file.path("docs/colonisation",paste0(x,".R")),encoding="UTF-8")
args <- commandArgs(trailingOnly=TRUE)
run <- if (length(args)>1L) match.arg(args[2],c("fia","south","replay","midwest")) else "fia"
root <- normalizePath(args[1],winslash="/",mustWork=TRUE)
fd <- file.path(root,"work","fia")
out <- file.path(root,"results")
states <- c("CT","DE","MA","MD","ME","NH","NJ","NY","OH","PA","RI","VT","WV")
if (run=="south") states <- c("AL","AR","FL","GA","KY","LA","MS","NC","OK","SC","TN","TX","VA")
if (run=="midwest") states <- c("IA","IL","IN","KS","MI","MN","MO","ND","NE","SD","WI")
offset <- switch(run,midwest=1600,south=1500,1400)
design <- function(st) {
  p <- fread(file.path(fd,paste0(st,"_sites.csv")))
  z <- fread(file.path(fd,paste0(st,"_counts.csv")))
  stopifnot(!anyDuplicated(z[,.(site,wave,taxon)]),identical(p$site,seq_len(nrow(p))))
  counties <- p[,.(x=mean(lon),n=.N),by=county][order(-x,county)]
  h <- which.min(abs(cumsum(counties$n)[-nrow(counties)]/nrow(p)-.25))
  hidden <- p$county %in% counties$county[seq_len(h)]
  xy <- cc_xy(p$lon,p$lat)
  # Distinct plots can share a public (fuzzed) position. They keep their
  # individual identities, and same-county collocations stay on one side.
  stopifnot(all(p[,uniqueN(county),by=.(lon,lat)]$V1==1L))
  gap <- as.matrix(p[,.(year2-year1,year3-year2,year4-year3)])
  stopifnot(all(gap>0))
  base <- z[wave==2 & site %in% p$site[!hidden],.(positive=.N),by=taxon]
  older <- z[wave==1 & site %in% p$site[!hidden],taxon]
  pick <- base[positive>=3 & positive<=sum(!hidden)-2 & taxon %in% older]
  species <- head(pick[order(-positive,taxon)]$taxon,6L)
  make <- function(sp) {
    d <- z[taxon==sp]
    subs <- cbind(d$site,d$wave)
    y <- cc_matrix(p$site,1:4,subs,d$quantity,0)
    links <- cc_matrix(p$site,1:4,subs,d$retained,0)[,2:4,drop=FALSE]
    stopifnot(all(links<=pmin(y[,1:3],y[,2:4])))
    pos <- y
    pos[y==0] <- NA_real_
    u <- cc_split(cc_key(offset+match(st,states),st,"FIA"),sp,1:4,2,3:4,
                  hidden,1*(y>0),matrix(1,nrow(y),4),xy,pos)
    matches <- links[,1,drop=FALSE]
    matches[hidden,] <- NA_real_
    u$train$matches <- matches
    u$train$elapsed <- gap[,1,drop=FALSE]
    u$train$intervals <- gap[,2:3,drop=FALSE]
    u$test$matched <- links[,2:3,drop=FALSE]
    u
  }
  list(cases=lapply(species,make),summary=data.table(state=st,sites=nrow(p),
       calibration=sum(!hidden),held=sum(hidden),counties=nrow(counties),
       held_counties=h,taxa=length(species),min_gap=min(gap),max_gap=max(gap),
       median_train=median(gap[,1]),median_test_1=median(gap[,2]),
       median_test_2=median(gap[,3])))
}

forecast <- function(a,empty_net) {
  z <- cc_prepare(a)
  p <- if (run=="replay") list() else cc_models(z,ablate=FALSE)
  y <- ifelse(a$hits==0,0,a$count)
  s <- a$matches
  stopifnot(all(is.na(s[a$hidden,])),all(is.na(y[a$hidden,])))
  totals <- forecast_patch_counts(y,z$net,2)
  linked <- forecast_patch_counts(y,z$net,2,survivors=s)
  annual <- function(net=z$net,w=NULL)
    forecast_linked_census(y,s,net,elapsed=a$elapsed,intervals=a$intervals,weights=w)
  q <- list(renewal=totals,linked=linked,
            census_wave=forecast_linked_census(y,s,z$net,intervals=c(1,1)),
            census_background=annual(w=c(1,0,0)),census_no_flow=annual(empty_net),
            census=annual())
  if (run!="fia") {
    empirical <- function(net=z$net,proximity=.5,group=1)
      forecast_linked_census(y,s,net,a$elapsed,a$intervals,
                             initial="empirical",proximity=proximity,group_size=group)
    q$census_empirical <- empirical()
    if (run=="midwest") {
      p$no_abundance <- cc_path(cc_fit(z,count=NULL),z)
      q$census_grouped <- empirical(group="estimate")
      for (nm in c("retained","recruitment","expected_count"))
        stopifnot(identical(q$census_grouped[[nm]],q$census_empirical[[nm]]))
      stopifnot(all(q$census_grouped$occupancy<=q$census_empirical$occupancy+1e-12),
                all(q$census_grouped$variance>=q$census_empirical$variance-1e-10))
    }
    q$census_global <- empirical(proximity=0)
    q$empirical_no_flow <- empirical(empty_net,0)
    # Same prior over donor plots as census_empirical, frozen at wave 2.
    # No thinning, immigration, germination or test feedback.
    source <- ifelse(a$hidden,0,y[,2])
    prior <- function(x) {
      w <- z$net$diagnostics$incoming
      m <- .5*drop(patch_pressure(z$net,x))+(1-.5*w)*mean(x[!a$hidden])
      matrix(ifelse(a$hidden,m,x),length(x),2)
    }
    p$empirical_static <- cc_bundle(prior(1*(source>0)),prior(source))
  }
  for (nm in names(q)) {
    if (is.null(q[[nm]]$retained)) {
      q[[nm]]$retained <- q[[nm]]$expected_count-q[[nm]]$recruitment
    }
    p[[nm]] <- cc_bundle(q[[nm]]$occupancy,q[[nm]]$expected_count)
  }
  list(pred=p,details=q)
}

evaluate <- function(u,results) {
  scores <- cc_score(u,results$pred)
  truth <- u$test
  observed_links <- truth$matched
  y <- ifelse(truth$hits>0,truth$count,0)
  for (nm in names(results$details)) {
    p <- results$details[[nm]]
    stopifnot(max(abs(p$retained+p$recruitment-p$expected_count))<1e-8)
    for (h in 1:2) for (held in c(TRUE,FALSE)) {
      k <- u$train$hidden==held
      zone_name <- if(held)"region" else "time"
      scores[model==nm & horizon==h & zone==zone_name,
             c("retained_mse","recruit_mse","retained_obs","added_obs",
               "retained_pred","added_pred"):=list(
        mean((observed_links[k,h]-p$retained[k,h])^2),mean((y[k,h]-observed_links[k,h]-p$recruitment[k,h])^2),
        sum(observed_links[k,h]),sum(y[k,h]-observed_links[k,h]),sum(p$retained[k,h]),sum(p$recruitment[k,h]))]
    }
  }
  if (run=="midwest") {
    high <- results$details$census_empirical$occupancy
    low <- results$details$census_grouped$occupancy
    for (h in 1:2) for (held in c(TRUE,FALSE)) {
      k <- u$train$hidden==held
      zone_name <- if (held) "region" else "time"
      change <- high[k,h]-low[k,h]
      present <- y[k,h]>0
      gain <- change*(high[k,h]+low[k,h]-2*present)
      # Contributions divide by the entire evaluation set. They add up
      # to the paired Brier improvement, even when one class is absent.
      scores[model=="census_grouped" & horizon==h & zone==zone_name,
             c("gain_empty","gain_positive","shift_squared"):=list(
               mean(gain*(!present)),mean(gain*present),mean(change^2))]
    }
  }
  fit <- results$details$census
  params <- data.frame(cc_identity(u),hazard=fit$hazard,rate=fit$baseline_rate,
                       as.list(fit$weights))
  if (run=="midwest") params$group_size <- results$details$census_grouped$group_size
  list(scores=scores,params=params)
}

inventory <- lapply(states,design)
summary <- rbindlist(lapply(inventory,`[[`,"summary"))
stopifnot(nrow(summary)==length(states),all(summary$taxa>0L))
if (run %in% c("fia","replay")) stopifnot(sum(summary$taxa)==77L)
path <- function(x) file.path(out,paste0(run,"-",x,".csv"))
fwrite(summary,path("selection"))
results <- list()
for (state in inventory) {
  n <- state$summary$sites
  empty_net <- patch_network(links=matrix(0,n,n))
  for (u in state$cases) {
    message(Sys.time()," ",u$key$project," ",u$taxon)
    results[[length(results)+1L]] <- evaluate(u,forecast(u$train,empty_net))
  }
  gc(FALSE)
}
fwrite(rbindlist(lapply(results,`[[`,"scores")),path("scores"))
fwrite(rbindlist(lapply(results,`[[`,"params")),path("fits"))
