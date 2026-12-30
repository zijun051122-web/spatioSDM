# Rscript --vanilla docs/colonisation/replicate.R ROOT PHASE [indices ...]
# Same adapters as NEON. The replication has its own cache and selection.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
pkgload::load_all(".",quiet=TRUE)
for (x in c("archive","panels","models","official"))
  source(file.path("docs/colonisation",paste0(x,".R")),encoding="UTF-8")
args <- commandArgs(trailingOnly=TRUE)
points <- "--points" %in% args
args <- args[args!="--points"]
root <- normalizePath(args[1],winslash="/",mustWork=TRUE)
phase <- match.arg(args[2],c("prepare","drmr","mrangr","geo","score"))
work <- file.path(root,"work")
out <- file.path(root,"results")
tag <- if(points) "points" else "replication"
runs <- file.path(root,tag)
dir.create(runs,showWarnings=FALSE)
file <- file.path(work,paste0(tag,".rds"))
set.seed(20261230)
manifest <- data.frame(
  id=c(367,373,375,377,466,516,550,595,596,597,611,640,679,681,697,731,778,818,917),
  project=c("JapanTidal","Satoyama","JapanBeetle","JapanBird","Rockall","AmazonBat",
            "GeorgiaShell","ChannelFish","ECNButterfly","ECNMoth","StreamJapan",
            "UtilaFish","MexicoFrog","MexicoMammal","FrenchRiver","ECNBat",
            "TrinidadFish","IowaStream","JapanInfauna"))
manifest$cluster <- manifest$project
manifest[manifest$id %in% c(367,373,375,377,917),"cluster"] <- "JapanSurvey"
manifest[manifest$id %in% c(596,597,731),"cluster"] <- "ECN"
manifest[manifest$id %in% c(640,679,681),"cluster"] <- "OpWall"
stopifnot(!any(manifest$id %in% cc_manifest()$id))
if (points) {
  prev <- fread(file.path(out,"replication-selection.csv"))
  ids <- prev[reason=="more than 40 grid spacings",id]
  stopifnot(setequal(ids,c(367,373,375,377,550,595,640,679,681,917)))
  manifest <- manifest[manifest$id %in% ids,]
}
build <- function(key,bt) {
  v <- bt$visits[id==key$id]
  plan <- cc_dates(v)
  status <- data.frame(key,reason="ineligible",taxa=0L,eligible=0L,first=NA_integer_,
    b=NA_integer_,h=NA_integer_,axis=NA_character_,training=0L,region=0L,side=NA_integer_)
  result <- function(reason,cases=list()) {
    status$reason <- reason
    status$taxa <- length(cases)
    list(summary=status,cases=cases)
  }
  if (is.null(plan)) return(result("no temporal design"))
  b <- plan$b
  start <- max(min(v$year),b-6L)
  years <- start:(b+2L*plan$h)
  mask <- plan$east
  sid <- plan$sid
  xy <- v[match(plan$sid,v$sid),cc_xy(lon,lat)]
  attr(xy,"center") <- v[match(plan$sid,v$sid),c(mean(lon),mean(lat))]
  status[c("b","h","axis","first","training","region")] <-
    list(b,plan$h,plan$axis,start,sum(!mask),sum(mask))
  if (plan$h>2) return(result("interval over two years"))
  # Geometry-only feasibility of the common raster. No response is used.
  shifted <- sweep(xy,2,apply(xy,2,min))
  for (side in 7:40) {
    step <- max(shifted)/side
    grid <- round(shifted/step)
    if (!anyDuplicated(as.data.frame(grid))) break
  }
  collision <- anyDuplicated(as.data.frame(grid))>0L
  if (collision && !points) return(result("more than 40 grid spacings"))
  if (points) stopifnot(collision)
  if (!points) status$side <- side
  center <- attr(xy,"center")
  unit <- 111.195*c(cos(center[2]*pi/180),1)
  res <- round(step/unit,5)
  left <- round(center+apply(xy,2,min)/unit,5)-res/2
  if (!points && (any(res<=0) || any(left< -c(180,90)) || any(left+res*(side+1)>c(180,90))))
    return(result("unsupported grid extent"))
  u <- v[sid %in% plan$sid & year %in% years]
  sub <- function(x) cbind(match(x$sid,plan$sid),match(x$year,years))
  obs <- cc_matrix(sid,years,sub(u),1,0)
  w <- bt$species[id==key$id & sid %in% plan$sid & year %in% years & first_sample==TRUE,
                  .(count=sum(value)),by=.(sid,year,name)]
  a <- w[year<=b & sid %in% plan$sid[!mask],.(n=.N,plots=uniqueN(sid),
           integer=all(count==floor(count)),levels=uniqueN(count)),by=name]
  total <- sum(obs[!mask,years<=b])
  a <- a[n>=5 & n<=total-5 & plots>=2 & integer & levels>=2]
  status$eligible <- nrow(a)
  if (nrow(a)<2L) return(result("fewer than two training taxa"))
  taxa <- head(a[order(abs(n/total-.5),name)]$name,2L)
  cases <- lapply(taxa,function(sp) {
    z <- w[name==sp]
    count <- cc_matrix(sid,years,sub(z),z$count)
    hits <- 1*(!is.na(count))
    hits[obs==0] <- NA_real_
    split <- cc_split(key,sp,years,b,b+(1:2)*plan$h,mask,hits,obs,xy,count)
    stopifnot(all(is.na(split$train$count[mask,])),all(is.na(split$train$hits[mask,])),
              points || cc_grid(split$train)$width==side+1L)
    split
  })
  result("retained",cases)
}
if (phase=="prepare") {
  cache <- Sys.getenv("BIOTIME_CACHE",file.path(root,"data"))
  bt <- cc_biotime(cache,manifest$id)
  panels <- lapply(seq_len(nrow(manifest)),function(i)build(manifest[i,],bt))
  summary <- rbindlist(lapply(panels,`[[`,"summary"))
  cases <- do.call(c,lapply(panels,`[[`,"cases"))
  stopifnot(nrow(summary)==nrow(manifest),length(cases)==sum(summary$taxa))
  fwrite(summary,file.path(out,paste0(tag,"-selection.csv")))
  saveRDS(cases,file)
} else {
  cases <- readRDS(file)
  if (phase=="score") {
    ext <- if(points) cc_load_official(cases,runs,"drmr") else cc_load_official(cases,runs)
    fwrite(ext$audit,file.path(out,paste0(tag,"-audit.csv")))
    scores <- lapply(seq_along(cases),function(i) {
      u <- cases[[i]]
      pred <- cc_models(if(points) cc_prepare(u$train) else cc_grid(u$train))
      cc_score(u,c(pred,ext$pred[[i]]))
    })
    fwrite(rbindlist(scores),file.path(out,paste0(tag,"-scores.csv")))
  } else {
    ids <- if(length(args)>2L) as.integer(args[-(1:2)]) else NULL
    cc_official(cases,runs,phase,ids,gridded=!points)
  }
}
