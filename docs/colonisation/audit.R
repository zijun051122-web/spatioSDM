# Sourced by run.R audit, after report.R. Fail on changed masks, numbers,
# weights or duplicate records. No network calls, no raw data export.
source("docs/colonisation/inference.R",encoding="UTF-8")
tables <- file.path(root,"tables")
read <- function(tag) fread(file.path(tables,paste0(tag,".csv")))
score <- function(tag) fread(file.path(out,paste0(tag,"-scores.csv")),
                             colClasses=list(character="fold"))
records <- list()
verify <- function(name,condition,value) {
  if (!isTRUE(condition)) stop("Failed: ",name)
  records[[length(records)+1L]] <<- data.frame(test=name,value=as.character(value),pass=TRUE)
}
same <- function(x,y,tolerance=1e-10)
  isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=tolerance))
train_check <- function(x) {
  a <- x$train
  b <- x$test
  all(is.na(a$hits[a$hidden,])) && all(a$visits[a$hidden,]==0) &&
    (is.null(a$count) || all(is.na(a$count[a$hidden,]))) &&
    all(is.na(a$hits)==(a$visits==0)) &&
    !any(c("test","start","year","future","target") %in% names(a)) &&
    ncol(a$hits)==length(a$times) && all(diff(a$times)==1) &&
    all(a$steps>0) && all(diff(a$steps)>0) &&
    identical(ncol(b$hits),length(a$steps))
}
programmes <- list(main=readRDS(file.path(work,"main.rds"))$cases,
      first=readRDS(file.path(work,"first.rds"))$cases,
      neon=readRDS(file.path(work,"neonCases.rds"))$cases,
      replication=readRDS(file.path(work,"replication.rds")),
      points=readRDS(file.path(work,"points.rds")),
      other=readRDS(file.path(work,"other.rds")))
for (tag in names(programmes)) {
  cases <- programmes[[tag]]
  verify(paste("blocked labels",tag),all(vapply(cases,train_check,logical(1))),length(cases))
}
verify("same tasks under first-list sensitivity",
  identical(lapply(programmes$main,cc_identity),lapply(programmes$first,cc_identity)),111)
old <- c(67,569,634,642,676,702,784,785,846,214,217,229,242,300,321,372,374,428,555,682,683,781,821)
verify("no overlap with earlier BioTIME lists",!any(cc_manifest()$id %in% old),length(old))
extra <- read("replication-selection")
verify("disjoint count replication",nrow(extra)==19L && sum(extra$taxa)==14L &&
       !any(extra$id %in% c(old,cc_manifest()$id)),nrow(extra))

# Compute the two Brier risks independently from stored programme objects.
# Every patch fit is rebuilt without any official fits or held labels.
for (tag in c("main","neon","replication","points")) {
  cases <- programmes[[tag]]
  original <- score(tag)[model=="patch"]
  max_balance <- max_repeat <- 0
  for (i in seq_along(cases)) {
    u <- cases[[i]]
    z <- if(tag %in% c("main","points")) cc_prepare(u$train) else cc_grid(u$train)
    stopifnot(!any(z$a$hidden[z$net$from]),all(z$net$diagnostics$incoming<=1+1e-10))
    f <- cc_fit(z)
    p <- predict(f,max(z$a$steps))
    old_q <- cbind(f$occupancy,p$occupancy)[,seq_len(max(z$a$steps)),drop=FALSE]
    max_balance <- max(max_balance,abs(p$occupancy-old_q-p$gain+p$loss),
                       abs(old_q*p$persistence+(1-old_q)*p$colonisation-p$occupancy))
    stopifnot(all(u$test$visits<=1))
    for (j in seq_along(z$a$steps)) for (area in c("time","region")) {
      k <- which(z$a$hidden==(area=="region") & u$test$visits[,j]>0)
      loss <- mean((p$detection[k,z$a$steps[j]]-u$test$hits[k,j])^2)
      expected <- original[project==u$key$project & taxon==u$taxon & zone==area & horizon==j]
      stopifnot(nrow(expected)==1L,expected$n==length(k),is.finite(loss))
      max_repeat <- max(max_repeat,abs(loss-expected$brier))
    }
  }
  verify(paste("transition balance",tag),max_balance<1e-10,format(max_balance,digits=4))
  verify(paste("independent Brier recomputation",tag),max_repeat<1e-10,format(max_repeat,digits=4))
}

# Check support, weights, sample sizes, the water-level calculation and
# an exact enumeration of an asymmetric, non-identical finite null.
main <- score("main")
u <- cc_summary(main)
ref <- read("primary-inference")
tests <- cc_test(main)
verify("fixed gates",same(tests$gate_p,ref$gate_p)&same(tests$lower,ref$lower),
       signif(ref$gate_p[1],5))
for (k in unique(ref$model)) for (area in c("time","region")) {
  pair <- cc_pairs(u,k,area)
  stopifnot(nrow(pair)==38L,uniqueN(pair$cluster)==36L)
  d <- pair$gain
  level <- cc_bound(d,seq_along(d))
  exact <- exp((log(.05)+sum(log1p(d)))/length(d))-1
  stopifnot(same(level$lower,exact))
}
verify("equal caps reproduce closed form",TRUE,nrow(ref))
verify("all losses at lower support",cc_bound(c(-1,0),1:2)$p==1,1)
g <- as.matrix(expand.grid(rep(list(c(-1,1)),7L)))
p <- c(.15,.65,.40,.50,.83,.55,.42)
w <- c(1,1,1,1,1,1,2)/8
stopifnot(sum(w*(2*p-1))<=0)
prob <- apply(g,1,function(x) prod(ifelse(x==1,p,1-p)))
pvals <- apply(g,1,function(x)cc_bound(x,1:7,w)$p)
verify("asymmetric heterogeneous null tail",abs(sum(prob)-1)<1e-12 &&
       sum(prob[pvals<=.05])<=.05,sum(prob[pvals<=.05]))
cs <- read("cluster-sensitivity")
verify("null atom lower limit is compatible with the test",
       all(cs$null_atom<=cs$p+1e-12 & cs$null_atom>=cs$equal_probability-1e-12) &&
       same(cc_null_atom(c(.1,.1),1:2)$null_atom,1/1.1^2) &&
       same(cc_null_atom(c(-1,.2),1:2)$null_atom,1),nrow(cs))
diag <- read("official-diagnostics")
final <- diag[branch=="drmr"&retained==TRUE]
dr <- diag[branch=="drmr"]
stopifnot(all(dr[,sum(retained),by=seed]$V1==1),!anyDuplicated(final$seed),
          all(final$attempt %in% 1:2),all(dr[retained==FALSE]$reliable==FALSE),
          all(dr[attempt==2]$samples==1200))
verify("official drmr tasks",nrow(final)==64L,nrow(final))
verify("official mrangr pairs",nrow(diag[branch=="mrangr"])==32L,32)
verify("official geohabnet tasks",nrow(diag[branch=="geo"])==64L,64)
loaded <- cc_load_official(programmes$neon,runs)
verify("official forecasts, both target years for each task",
  all(vapply(loaded$pred,function(x)length(x)==8L && all(vapply(x,function(b)
    ncol(b$p)==2L && all(is.finite(b$p)) && all(b$p>=0 & b$p<=1),logical(1))),logical(1))),64)
repeated <- cc_load_official(programmes$replication,file.path(root,"replication"))
pt <- cc_load_official(programmes$points,file.path(root,"points"),"drmr")
verify("original points, all drmr projections",
       length(pt$pred)==18L && all(vapply(pt$pred,function(p)
       all(is.finite(p$drmr$p)) && ncol(p$drmr$p)==2L,logical(1))),length(pt$pred))
selected <- read("points-selection")
verify("original points have no shared study ID with gridded comparison",
       nrow(selected)==10L && sum(selected$taxa)==18L &&
       !any(selected[taxa>0,id] %in% extra[taxa>0,id]),sum(selected$taxa))
ra <- read("replication-diagnostics")
verify("all three packages in replication",
  nrow(ra[branch=="drmr"&retained==TRUE])==14L && nrow(ra[branch=="geo"])==14L &&
  nrow(ra[branch=="mrangr"])==7L && length(repeated$pred)==14L &&
  all(vapply(repeated$pred,function(x)length(x)==8L && all(vapply(x,function(b)
    ncol(b$p)==2L && all(is.finite(b$p)) && all(b$p>=0 & b$p<=1),logical(1))),logical(1))),14)
z <- read("scores")
w <- read("turnover")
verify("four observed transitions and calibration reproduce paired Brier changes",
       same(w$gain,w$calibration+w$centred) &&
       same(w$gain,w$zero_zero+w$zero_one+w$one_zero+w$one_one) &&
       same(w$share_zero_zero+w$share_zero_one+w$share_one_zero+w$share_one_one,
            rep(1,nrow(w))),nrow(w))
stopifnot(all(z$recall[is.finite(z$recall)]>=0),all(z$recall[is.finite(z$recall)]<=1))
for (tag in c("fia","south","midwest")) {
  panel <- score(tag)
  s <- read(paste0(tag,"-selection"))
  verify(paste("full panel",tag),nrow(s)==ifelse(tag=="midwest",11L,13L) &&
    sum(s$taxa)==uniqueN(panel[,.(project,taxon)]) &&
    all(s$sites==s$held+s$calibration) && all(s$min_gap>0),sum(s$sites))
  stopifnot(all(panel[is.finite(added_pred),retained_pred+added_pred]>=-1e-8))
}
mid <- score("midwest")
m <- merge(mid[model=="census_grouped"],mid[model=="census_empirical"],
           by=c("project","taxon","horizon","zone"))
verify("grouped entry preserves population predictions",
  nrow(m)==4L*sum(read("midwest-selection")$taxa) && all(m$mean_p.x<=m$mean_p.y+1e-12) &&
  same(m$count_mse.x,m$count_mse.y) && same(m$retained_mse.x,m$retained_mse.y) &&
  same(m$recruit_mse.x,m$recruit_mse.y),nrow(m))
contribution <- m$gain_empty.x+m$gain_positive.x
verify("zero and positive contributions reproduce Brier gain",
       same(m$brier.y-m$brier.x,contribution) && all(m$gain_empty.x>=-1e-10) &&
       all(m$gain_positive.x<=1e-10),max(abs(m$brier.y-m$brier.x-contribution)))
for (tag in c("main","other","neon")) {
  a <- fread(file.path(out,paste0(tag,"-weights.csv")))
  t <- a[,.(total=sum(weight)),by=.(project,taxon,fold,zone,outcome)]
  verify(paste("weights",tag),max(abs(t$total-1))<1e-10 && min(a$weight)>=0,nrow(t))
}
for (tag in c("ZHFlow","ZHPassive","ZHNoBank")) {
  scene <- readRDS(file.path(work,paste0(tag,".rds")))
  stopifnot(all(vapply(scene,function(x) nrow(x)==531L*6L,logical(1))))
}
verify("TreeMig official cells per date",TRUE,531)
fwrite(rbindlist(records),file.path(tables,"audit.csv"))
message("Passed ",length(records)," release checks.")
