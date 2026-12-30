# Rscript --vanilla docs/colonisation/zurich.R EXTERNAL_DIRECTORY
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
pkgload::load_all(".",quiet=TRUE)
for (x in c("archive","panels","models"))
  source(file.path("docs/colonisation",paste0(x,".R")),encoding="UTF-8")
root <- normalizePath(commandArgs(trailingOnly=TRUE)[1],winslash="/",mustWork=TRUE)
work <- file.path(root,"work")
out <- file.path(root,"results")
years <- seq(2000,2025,5)
species <- c("Abies alba","Picea abies","Pinus sylvestris","Acer platanoides",
             "Acer pseudoplatanus","Betula pendula","Corylus avellana","Fagus sylvatica",
             "Fraxinus excelsior","Quercus robur")
fields <- c("Number","Seeds","Biomass")
cell <- function(x,y) paste(x%/%5000,y%/%5000,sep="_")
read_zh <- function(name) {
  data <- readRDS(file.path(work,paste0(name,".rds")))
  tax <- sub(" ","_",species)
  lapply(data[fields],function(d) {
    d[,sid:=cell(x,y)]
    stopifnot(all(tax %in% names(d)),all(d$year %in% years))
    d[,lapply(.SD,sum),by=.(sid,year),.SDcols=tax]
  })
}
tm <- list(flow=read_zh("ZHFlow"),passive=read_zh("ZHPassive"),no_bank=read_zh("ZHNoBank"))
d <- tm$flow$Number
s <- unique(d[,.(sid)])[order(sid)]
s[,c("x","y"):=lapply(tstrsplit(sid,"_",fixed=TRUE),function(u) as.numeric(u)*5+2.5)]
s[,hidden:=x>=quantile(x,.75,type=1)]
xy <- as.matrix(s[,.(x,y)])
n <- nrow(s)
idx <- function(d) cbind(match(d$sid,s$sid),match(d$year,years))

read_flora <- function(name) {
  obs <- fread(file.path(work,name))
  stopifnot(all(obs$uncertainty<=3540))
  loc <- unique(obs[,.(lon,lat)])
  project <- terra::project(as.matrix(loc),"EPSG:4326","EPSG:21781")
  # Only the coarsened 3535 m records use exact grid centres. Other
  # plants include finer records and are binned into the same grid.
  coarse <- unique(obs[uncertainty==3535,.(lon,lat)])[loc,on=.(lon,lat),which=TRUE]
  stopifnot(all(is.finite(project)),all(abs(project[!is.na(coarse),,drop=FALSE]%%5000-2500)<5))
  loc[,sid:=cell(project[,1],project[,2])]
  z <- merge(obs,loc,by=c("lon","lat"))[sid %in% s$sid]
  z[,year:=5L*ceiling(yr/5)]
  stopifnot(all(z$year %in% years))
  z
}
obs <- read_flora("flora.csv")
stopifnot(setequal(obs$taxon,species))
eff <- read_flora("flora-effort.csv")[,.(total=sum(other_records)),by=.(sid,year)]
effort <- cc_matrix(s$sid,years,idx(eff),eff$total,0)
calibrate <- function(a,scenario,sp) {
  cols <- lapply(scenario,function(z) {
    k <- idx(z)
    stopifnot(!anyDuplicated(as.data.frame(k)),nrow(k)==n*6L,!anyNA(k))
    value <- z[[sub(" ","_",sp)]]
    as.numeric(log1p(cc_matrix(s$sid,years,k,value)))
  })
  y <- matrix(cbind(a$hits,matrix(NA_real_,n,2L)),ncol=1)
  stopifnot(sum(is.finite(y))==sum(a$visits))
  H <- matrix(patch_habitat(y,covariates=do.call(cbind,cols))$habitat,n)
  H
}

predict_zh <- function(a,sp) {
  z <- cc_prepare(a)
  p <- cc_models(z,ablate=FALSE)
  for (name in names(tm)) {
    H <- calibrate(a,tm[[name]],sp)
    h <- H[,5:6,drop=FALSE]
    prior <- (rowSums(a$hits,na.rm=TRUE)+2*h)/(rowSums(a$visits)+2)
    p[[paste0(name,"_calibrated")]] <- cc_bundle(h)
    p[[paste0(name,"_history")]] <- cc_bundle(prior)
    p[[paste0(name,"_patch")]] <- cc_path(cc_fit(z,H=H[,1:4]),z,habitat=h)
  }
  p
}
one <- function(minimum) {
  visits <- 1*(effort>=minimum)
  rbindlist(lapply(species,function(sp) {
    w <- obs[taxon==sp]
    y <- cc_matrix(s$sid,years,idx(w),1,0)
    y[visits==0] <- NA_real_
    case <- cc_split(cc_key(1301,"ZHFlora"),sp,1:6,4,5:6,s$hidden,y,visits,xy,
                     fold=paste0("min",minimum))
    scores <- cc_score(case,predict_zh(case$train,sp))
    scores[,c("year","origin","lag"):=list(years[year],2015,5*lag)]
    scores
  }))
}
z <- rbindlist(lapply(c(1,100),one))
fwrite(z,file.path(out,"zurich-scores.csv"))
fwrite(data.table(year=years,west=colSums(effort[!s$hidden,]>=1),
                   east=colSums(effort[s$hidden,]>=1),
                   west100=colSums(effort[!s$hidden,]>=100),
                   east100=colSums(effort[s$hidden,]>=100),
                   target=as.integer(table(factor(obs$year,levels=years))),
                   other=colSums(effort)),file.path(out,"zurich-effort.csv"))
