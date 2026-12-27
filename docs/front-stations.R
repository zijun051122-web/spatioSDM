# Run from the package root, after preparing the original baseline panels.
# Rscript docs/front-stations.R ../full_runs/spatio-front
source("docs/front-input.R",encoding="UTF-8")

fr_strict <- function(raw,r) {
  stopifnot(nrow(r)==1L,r$study%in%c(321,372,682),nrow(raw)>0L,
            all(raw$STUDY_ID==r$study))
  # Frozen species, in the order recorded in each original panel.
  species <- switch(as.character(r$study),
    "321"=c("Dipodomys merriami","Dipodomys ordii"),
    "372"=c("Aegithalos caudatus","Phoenicurus auroreus"),
    "682"=c("Hirundo rustica","Picus viridis"))
  years <- r$base+(0:2)*r$dt
  id <- paste0(r$project,"Strict")
  z <- raw[raw$YEAR>=r$start & raw$YEAR<=years[3] &
             is.finite(raw$LATITUDE) & is.finite(raw$LONGITUDE),]
  z$site <- paste(z$LATITUDE,z$LONGITUDE,sep="_")
  # Build the station-coordinate lookup before selecting species, abundance,
  # the first visit, or the within-cell representative. No label filtering.
  stopifnot(!anyNA(z$SAMPLE_DESC))
  p <- strsplit(as.character(z$SAMPLE_DESC),"_",fixed=TRUE)
  fields <- switch(as.character(r$study),"321"=4:5,"372"=1L,"682"=6L)
  stopifnot(all(lengths(p)==switch(as.character(r$study),"321"=5L,"372"=4L,"682"=6L)))
  z$station <- vapply(p,function(a)paste(a[fields],collapse="_"),character(1))
  lookup <- unique(z[c("site","station")])
  events <- unique(z[c("site","SAMPLE_DESC")])
  repeated <- unique(events$SAMPLE_DESC[duplicated(events$SAMPLE_DESC)])
  bad.xy <- unique(lookup$site[duplicated(lookup$site)])
  bad.id <- unique(lookup$station[duplicated(lookup$station)])
  valid <- lookup[!lookup$site%in%bad.xy & !lookup$station%in%bad.id,]
  stopifnot(!anyDuplicated(valid$site),!anyDuplicated(valid$station))

  # Reproduce fr_assembly's baseline geometry and cell threshold before filtering.
  z <- z[is.finite(z$ABUNDANCE)&z$ABUNDANCE>0,]
  z <- z[order(z$site,z$YEAR,z$MONTH,z$DAY,z$SAMPLE_DESC,method="radix"),]
  z$key <- paste(z$site,z$YEAR)
  v <- z[!duplicated(z$key),]
  d <- data.frame(project=id,site=v$site,lon=v$LONGITUDE,lat=v$LATITUDE,year=v$YEAR)
  ref <- d[d$year==r$base,,drop=FALSE]
  grid <- at_grid(ref,r$base,r$km*1000)
  d$cell <- cellFromXY(grid,crds(project(vect(d,geom=c("lon","lat"),crs="EPSG:4326"),
                                         crs(grid))))
  x <- xyFromCell(grid,d$cell)[,1L]
  cut <- unname(quantile(x[d$year==r$base&!duplicated(data.frame(d$year,d$cell))],
                       .75,type=1))
  cross <- function(use) intersect(v$station[which(use & x<cut)],
                                   v$station[which(use & x>=cut)])
  keep <- d$site%in%valid$site
  stopifnot(!length(cross(keep)),all(valid$station[match(v$site[keep],valid$site)]==
                                      v$station[keep]))
  survey <- r$study==321 | z$SAMPLE_DESC==v$SAMPLE_DESC[match(z$key,v$key)]
  # Compare event IDs for the original coordinate-based station pairs.
  # The annual union has a set of codes, rather than one code, per year.
  by.visit <- split(z$station[survey],z$key[survey])
  b <- which(v$YEAR==r$base)
  b <- b[!duplicated(d$cell[b])]
  future <- which(v$site%in%v$site[b] & v$YEAR%in%years[-1L])
  unmatched <- vapply(future,function(j){
    old <- by.visit[[paste(v$site[j],r$base)]]
    !length(intersect(old,by.visit[[v$key[j]]]))
  },logical(1))
  z <- z[survey & !is.na(z$resolution)&z$resolution=="species",]
  out <- do.call(rbind,lapply(species,function(name){
    ans <- d[keep,,drop=FALSE]
    ans$species <- rep(gsub(" ","",name),nrow(ans))
    ans$detected <- as.integer(v$key[keep]%in%z$key[z$valid_name%in%name])
    ans
  }))
  attr(out,"reference") <- ref
  attr(out,"cut") <- cut
  attr(out,"audit") <- data.frame(project=id,coordinates=length(unique(lookup$site)),
    ids=length(unique(lookup$station)),multi_code=length(bad.xy),
    multi_position=length(bad.id),retained=nrow(valid),cross_after=length(cross(keep)),
    events=length(unique(events$SAMPLE_DESC)),multi_site_events=length(repeated),
    original_visits=length(future),unmatched=sum(unmatched),
    original_east=sum(x[future]>=cut),unmatched_east=sum(unmatched & x[future]>=cut))
  out
}

fr_strict_build <- function(root,relay="../full_runs/spatio-relay") {
  cache <- file.path(root,"subset.rds")
  raw <- if(file.exists(cache)) readRDS(cache) else fr_raw(relay)
  out <- list()
  for(i in which(fr_plan$study%in%c(321,372,682))) {
    r <- fr_plan[i,]
    d <- fr_strict(raw[raw$STUDY_ID==r$study,],r)
    print(attr(d,"audit"))
    a <- at_load(r$project,root)
    stopifnot(attr(d,"cut")==a$cut,
              compareGeom(at_grid(attr(d,"reference"),r$base,r$km*1000),a$env$base))
    if(r$study==321L) {
      stopifnot(nrow(d)==0L)
      next
    }
    stopifnot(identical(unique(d$species),names(a$panel)))
    x <- xyFromCell(a$env$base,d$cell)[,1]
    p <- at_panel(d[which(x<a$cut),],a$env$base,a$years)
    for(s in names(p)){
      b <- d[d$species==s&d$year==r$base,]
      b <- b[!duplicated(b$cell),]
      ix <- d$species==s & d$site%in%b$site
      n <- table(factor(d$year[ix],levels=a$years),factor(x[ix]>=a$cut,levels=c(FALSE,TRUE)))
      stopifnot(all(n>0),all(p[[s]]$proxy$year<=r$base))
      cat(r$project,s,"positive",nrow(p[[s]]$pos),"negative",nrow(p[[s]]$neg),
          "proxy",nrow(p[[s]]$proxy),"west/east",as.integer(n),"\n")
    }
    out[[r$project]] <- d
  }
  saveRDS(out,file.path(root,"strict.rds"))
  invisible(out)
}
if(sys.nframe()==0L) fr_strict_build(commandArgs(TRUE)[1])
