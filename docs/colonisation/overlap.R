# Compare archived locations across the previously scored BioTIME lists.
# Only aggregate intersection sizes are written to the external directory.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
root <- normalizePath(commandArgs(trailingOnly=TRUE)[1],winslash="/",mustWork=TRUE)
cache <- Sys.getenv("BIOTIME_CACHE",file.path(root,"data"))
out <- file.path(root,"results")
old <- c(67,569,634,642,676,702,784,785,846,214,217,229,242,300,321,372,374,428,555,682,683,781,821)
main <- fread(file.path(out,"selection.csv"))[taxa>0,id]
extra <- fread(file.path(out,"replication-selection.csv"))[taxa>0,id]
points <- fread(file.path(out,"points-selection.csv"))[taxa>0,id]
ids <- c(old,main,extra,points)
stopifnot(!anyDuplicated(ids))
file <- file.path(cache,"biotime_v2_query_15April25.rds")
stopifnot(unname(tools::md5sum(file))=="2fed9f6c8028d4c44d80769c594be056")
x <- readRDS(file)
setDT(x)
d <- unique(x[STUDY_ID %in% ids & is.finite(ABUNDANCE) & ABUNDANCE>0 &
              is.finite(LATITUDE) & is.finite(LONGITUDE) & is.finite(YEAR),
              .(id=as.integer(STUDY_ID),lon=LONGITUDE,lat=LATITUDE,year=as.integer(YEAR))])
rm(x)
intersections <- function(fields) {
  a <- unique(d[,c("id",fields),with=FALSE])
  b <- merge(a[id %in% c(main,extra,points)],a,by=fields,allow.cartesian=TRUE)
  b[id.x!=id.y,.N,by=.(id=id.x,other=id.y)]
}
loc <- intersections(c("lon","lat"))
period <- intersections(c("lon","lat","year"))
setnames(loc,"N","locations")
setnames(period,"N","site_years")
m <- merge(loc,period,by=c("id","other"),all.x=TRUE)
m[is.na(site_years),site_years:=0L]
origin <- function(id) fcase(id %in% extra,"replication", id %in% points,"points",
                            id %in% old,"older",default="main")
m[,source:=origin(id)]
m[,other_source:=origin(other)]
setorder(m,id,other)
fwrite(m,file.path(out,"overlap.csv"))
print(m)
stopifnot(setequal(unique(m[source=="replication" & other_source!="points",id]),c(596,597,818)),
          !nrow(m[source=="main" & other_source %in% c("main","older")]))
