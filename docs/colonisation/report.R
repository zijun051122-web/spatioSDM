# Sourced by run.R report. All numbers use unrounded paired rows.
# Each row of the source files is already a within-survey-set summary.
source("docs/colonisation/inference.R",encoding="UTF-8")
tables <- file.path(root,"tables")
dir.create(tables,showWarnings=FALSE,recursive=TRUE)
csv <- function(x,name) fwrite(x,file.path(tables,paste0(name,".csv")),na="")
keys <- c("id","project","cluster","taxon","fold","zone","horizon","lag","origin","year")
raw_scores <- function(name) {
  x <- fread(file.path(out,paste0(name,".csv")),colClasses=list(character="fold"))
  stopifnot(!anyDuplicated(x[,c(keys,"model"),with=FALSE]),all(x$n>0),
            all(x$brier>=-1e-12), all(x$brier<=1+1e-12))
  x
}
equal_fields <- function(x,y,fields) {
  a <- merge(x,y,by=c(keys,"model"))
  stopifnot(nrow(a)==nrow(y))
  for (field in fields)
    stopifnot(isTRUE(all.equal(as.numeric(a[[paste0(field,".x")]]),
                               as.numeric(a[[paste0(field,".y")]]),tolerance=1e-10)))
}
load_set <- function(tag) {
  x <- raw_scores(paste0(tag,"-scores"))
  if (tag %in% c("main","neon","replication","points")) {
    cov <- raw_scores(paste0(tag,"-open"))
    equal_fields(x,cov[model=="patch"],c("brier","count_mse","mean_p","found","gains"))
    x <- rbindlist(list(x,cov[model!="patch"]),fill=TRUE)
  }
  if (tag %in% c("main","other","neon")) {
    y <- raw_scores(paste0(tag,"-extension"))
    common <- c("patch","history")
    equal_fields(x,y[model %in% common],c("n","positive","brier","mean_p","found","gains"))
    # A count fit can have no positive training counts in an inner fold.
    # Check all comparable count columns outside those folds.
    if (tag=="neon") equal_fields(x,y[model %in% common],c("count_mse","log_count_mse"))
    x <- merge(x,y[model %in% common,c(keys,"model","found_event"),with=FALSE],
               by=c(keys,"model"),all.x=TRUE)
    x <- rbindlist(list(x,y[!model %in% common]),fill=TRUE)
    if (tag=="neon") {
      z <- raw_scores("neon-stages")
      equal_fields(x,z[model=="stages"],c("brier","mean_p","count_mse","log_count_mse"))
      x <- rbindlist(list(x,z[model!="stages"]),fill=TRUE)
    }
  }
  if (tag=="fia") {
    extra <- raw_scores("replay-scores")
    equal_fields(x,extra[model %in% x$model],c("brier","count_mse","recruit_mse","retained_mse"))
    x <- rbindlist(list(x,extra[!model %in% x$model]),fill=TRUE)
  }
  if (tag %in% c("fia","south","midwest")) {
    a <- x[model=="census_empirical" & zone=="time"]
    a[,model:="census"]
    equal_fields(x,a,c("brier","count_mse","recruit_mse","retained_mse"))
  }
  if (tag=="midwest") {
    a <- x[model=="census_grouped"]
    a[,model:="census_empirical"]
    equal_fields(x,a,c("count_mse","log_count_mse","recruit_mse","retained_mse",
                       "added_pred","retained_pred"))
  }
  if (!"found_event" %in% names(x)) x[,found_event:=NA_real_]
  x[,study:=tag]
  if (tag %in% c("other","wood")) x[,study:=project]
  if (tag=="zurich") x[,study:=paste0("Zurich_",fold)]
  x
}
core <- load_set("main")
csv(cc_test(core),"primary-inference")
audit <- fread(file.path(out,"official-audit.csv"))
dr <- audit[branch=="drmr" & retained==TRUE]
stopifnot(nrow(dr)==64,!anyDuplicated(dr[,.(project,taxon)]))
rep_audit <- fread(file.path(out,"replication-audit.csv"))
dr_rep <- rep_audit[branch=="drmr" & retained==TRUE]
stopifnot(nrow(dr_rep)==14,!anyDuplicated(dr_rep[,.(project,taxon)]))
pts_audit <- fread(file.path(out,"points-audit.csv"))
dr_pts <- pts_audit[branch=="drmr" & retained==TRUE]
stopifnot(nrow(dr_pts)==18,!anyDuplicated(dr_pts[,.(project,taxon)]))
allsets <- rbindlist(c(list(core),lapply(c("first","other","wood","zurich","neon","fia","south","midwest",
                                          "replication","points"),load_set)),
                     use.names=TRUE,fill=TRUE)
checked <- merge(allsets[study=="neon"],dr[reliable==TRUE,.(project,taxon)],by=c("project","taxon"))
checked[,study:="neon_converged"]
rep_checked <- merge(allsets[study=="replication"],dr_rep[reliable==TRUE,.(project,taxon)],
                     by=c("project","taxon"))
rep_checked[,study:="replication_converged"]
pts_checked <- merge(allsets[study=="points"],dr_pts[reliable==TRUE,.(project,taxon)],
                     by=c("project","taxon"))
pts_checked[,study:="points_converged"]
overlap <- fread(file.path(out,"overlap.csv"))
csv(overlap,"overlap")
distinct <- allsets[study=="replication" & !(id %in% overlap[other_source!="points",id])]
stopifnot(setequal(unique(distinct$id),c(466,611,697,778)))
distinct[,study:="replication_distinct"]
pts_distinct <- allsets[study=="points" & !(id %in% overlap$id)]
stopifnot(setequal(unique(pts_distinct$id),c(373,595,640)))
pts_distinct[,study:="points_distinct"]
d <- rbindlist(list(allsets,checked,rep_checked,pts_checked,distinct,pts_distinct),
               use.names=TRUE,fill=TRUE)
# Only these are archived, already pooled across evaluation sites.
# Never save any raw location, individual ID, posterior draw or input archive.
fwrite(allsets,file.path(tables,"fold-scores.csv.gz"),compress="gzip")
fields <- c("brier","count_mse","log_count_mse","retained_mse","recruit_mse","mean_p","absent_start",
            "present_start","mixture_gain","prevalence")
d[,prevalence:=positive/n]
avg <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
macro <- function(x,fields,by_horizon=FALSE) {
  g <- c("study","zone","model",if(by_horizon)"horizon")
  groups <- c(g,"project","cluster")
  a <- x[,lapply(.SD,avg),by=c(groups,"taxon","fold"),.SDcols=fields]
  a <- a[,lapply(.SD,avg),by=c(groups,"taxon"),.SDcols=fields]
  a <- a[,lapply(.SD,avg),by=groups,.SDcols=fields]
  b <- a[,lapply(.SD,avg),by=g,.SDcols=fields]
  totals <- x[,.(projects=uniqueN(project),tasks=uniqueN(.SD,by=c("project","taxon")),
        rows=.N,site_evaluations=sum(n),alarms=sum(top20),new=sum(gains),hits=sum(found),
        recall=sum(found)/sum(gains),event_hits=sum(found_event),
        event_recall=sum(found_event)/sum(gains)),by=g]
  b <- merge(b,totals,by=g)
  list(summary=b,project=a)
}
base <- macro(d,fields)
csv(base$summary,"scores")
csv(macro(d,fields,TRUE)$summary,"by-period")
csv(base$project,"by-project")
ct <- allsets[study=="midwest" & model=="census_grouped"]
part <- macro(ct,c("gain_empty","gain_positive","shift_squared"),TRUE)$summary
csv(part[,.(zone,horizon,gain_empty,gain_positive,shift_squared,
           improvement=gain_empty+gain_positive)],"midwest-attribution")
# A missing legacy forecast never changes just one side of a pair.
# Every head-to-head comparison starts again from the individual rows.
metric <- c("brier","count_mse","log_count_mse","retained_mse","recruit_mse")
pair <- function(x,challenger) {
  first <- x[model==challenger,c("study",keys,"n","positive",metric),with=FALSE]
  if (!nrow(first)) return(NULL)
  opposites <- x[model!=challenger,c("study",keys,"n","positive","model",metric),with=FALSE]
  paired <- merge(first,opposites,by=c("study",keys),suffixes=c("_new","_other"),
                  allow.cartesian=TRUE)
  stopifnot(all(paired$n_new==paired$n_other),all(paired$positive_new==paired$positive_other))
  summary <- rbindlist(lapply(metric,function(h) {
    p <- paired[,.(study,zone,project,taxon,fold,horizon,model,
                    mine=get(paste0(h,"_new")),theirs=get(paste0(h,"_other")))]
    p <- p[is.finite(mine)&is.finite(theirs)]
    if (!nrow(p)) return(NULL)
    g <- c("study","zone","model")
    means <- function(y,groups)
      y[,.(mine=mean(mine),theirs=mean(theirs)),by=groups]
    a <- means(p,c(g,"project","taxon","fold"))
    b <- means(a,c(g,"project","taxon"))
    c <- means(b,c(g,"project"))
    ab <- b[,.(tasks=.N,task_wins=sum(mine<theirs),task_ties=sum(mine==theirs),
               min_after_drop_task=if (.N>1 && uniqueN(project)==1)
                 (sum(theirs-mine)-max(theirs-mine))/(.N-1) else NA_real_),by=g]
    cd <- c[,.(units=.N,wins=sum(mine<theirs),ties=sum(mine==theirs),
           risk=mean(mine),reference=mean(theirs),improvement=mean(theirs-mine),
           relative_pct=if(mean(theirs)>0) 100*mean(theirs-mine)/mean(theirs) else NA_real_,
           min_after_drop=if (.N>1)
                (sum(theirs-mine)-max(theirs-mine))/(.N-1) else NA_real_),by=g]
    ab <- merge(ab,cd,by=g)
    ab[,c("challenger","metric"):=list(challenger,h)]
    ab
  }))
  summary
}
duels <- rbindlist(lapply(c("patch","panel","open","renewal","flow_patch","transport","linked",
                           "census","census_wave","census_empirical","census_grouped","no_abundance"),
                         function(m)pair(d,m)))
setcolorder(duels,c("study","zone","metric","challenger","model","risk","reference",
                  "improvement","relative_pct"))
csv(duels,"paired")
attribution <- fread(file.path(out,"turnover.csv"))
p <- merge(attribution,duels[metric=="brier" & challenger=="patch"],by=c("study","zone","model"))
stopifnot(nrow(p)==nrow(attribution),max(abs(p$improvement-p$gain))<1e-10)
csv(attribution,"turnover")

# Coarser dependence groupings never change original study weights.
groups <- as.data.table(cc_manifest())
groups[,broad:=cluster]
group_ids <- list(NorthwestAtlantic=c(125,128,176,200),Alaska=c(433,645),
  GreatPlains=c(301,755),NorthSeaAndBritain=c(196,500,570,696,786),
  Australia=c(275,295,356,733,883,902),Germany=c(464,768,837),
  Levant=c(505,686),Iberia=c(689,756,783),BalticAndFinland=c(78,604))
for (g in names(group_ids)) groups[id %in% group_ids[[g]],broad:=g]
marine <- c(78,121,125,128,176,196,200,271,295,438,500,505,551,686,692,696,883,902)
groups[,stress:=ifelse(id %in% marine,"Marine",cluster)]
groups[,realm:=ifelse(id %in% marine,"Marine",
                 ifelse(id %in% c(430,433,755,783,870),"Freshwater","Terrestrial"))]
csv(groups,"dependence")
u <- cc_summary(core)
sensitive <- list()
for (zone_name in c("time","region")) for(b in c("carry","history","dual","window")) {
  pa <- cc_pairs(u,b,zone_name)
  for (by in c("cluster","broad","stress","realm")) {
    cluster <- groups[[by]][match(pa$project,groups$project)]
    sensitive[[length(sensitive)+1L]] <- data.frame(comparison=b,zone=zone_name,
      grouping=by,cc_bound(pa$gain,cluster),cc_null_atom(pa$gain,cluster))
  }
}
csv(rbindlist(sensitive),"cluster-sensitivity")
# Primary project-specific comparisons and contributions.
v <- dcast(u[model %in% c("patch","history","carry","window","dual")],
           project+cluster+zone~model,value.var="risk")
v[,c("gain_dual","gain_window","gain_carry","gain_history"):=
      list(dual-patch,window-patch,carry-patch,history-patch)]
csv(v,"gains")
export_diag <- function(audit,prefix) {
  diag <- copy(audit)
  diag[branch=="mrangr",taxon:="paired simulation"]
  csv(diag,paste0(prefix,"-diagnostics"))
  delivery <- audit[,.(fits=uniqueN(seed),attempts=.N,summed_seconds=sum(elapsed[!duplicated(seed)]),
     median_seconds=median(elapsed[!duplicated(seed)])),by=branch]
  csv(delivery,paste0(prefix,"-time"))
}
export_diag(audit,"official")
export_diag(rep_audit,"replication")
export_diag(pts_audit,"points")
for (nm in c("selection","neon-selection","treemig-process","stem-components",
             "zurich-effort","fia-selection","fia-fits","south-selection","south-fits",
             "midwest-selection","midwest-fits","replication-selection","points-selection",
             "open-diagnostics","turnover-by-project","turnover-by-period"))
  csv(fread(file.path(out,paste0(nm,".csv"))),nm)
weights <- rbindlist(lapply(c("main","other","neon"),function(nm) {
  z <- fread(file.path(out,paste0(nm,"-weights.csv")),colClasses=list(character="fold"))
  z[,study:=nm]
  if (nm=="other") z[,study:=project]
  z
}))
fwrite(weights,file.path(tables,"panel-weights.csv.gz"),compress="gzip")
csv(weights[,.(fits=.N,no_history=sum(pairs==0),mean_weight=mean(weight),
               median_weight=median(weight)),by=.(study,zone,outcome,component)],"panel-selection")
# Adverse high-abundance case, inspected after scoring the three forest panels.
wood <- allsets[project=="SCBI"&study=="SCBI"&
                 model %in% c("linked","renewal","history","patch","carry")]
wood[,largest:=taxon=="Lindera benzoin"]
csv(wood[,.(count_mse=mean(count_mse),brier=mean(brier),tasks=uniqueN(taxon)),
         by=.(model,zone,largest)],"stem-sensitivity")
# Relative reported counts per 5-year band, no raw flora records.
z <- allsets[study=="Zurich_min1" & model=="flow_patch"]
csv(z[,.(reported=sum(positive),opportunities=sum(n),prevalence=sum(positive)/sum(n),
         mean_p=sum(mean_p*n)/sum(n)),by=.(year,zone)],"zurich-prevalence")
message("Report written to ",tables)
