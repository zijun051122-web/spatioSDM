# Independent programmes. Only official aggregates or local data are read.
# Requires archive.R and data.table. No station-level files are published.
cc_key <- function(id, name, cluster=name)
  data.frame(id=id, project=name, cluster=cluster, stringsAsFactors=FALSE)

cc_repeat <- function(y, get_count=FALSE) {
  # sites x replicate visits x calendar time
  n <- apply(!is.na(y), c(1,3), sum)
  h <- apply(y>0, c(1,3), sum, na.rm=TRUE)
  h[n==0] <- NA_real_
  m <- NULL
  if (get_count) {
    m <- apply(y, c(1,3), sum,na.rm=TRUE)/h
    m[!is.finite(m)] <- NA_real_
  }
  list(h=h, n=n, m=m)
}

cc_ahm <- function() {
  data("SwissTits",package="AHMbook",envir=environment())
  data("EurasianLynx",package="AHMbook",envir=environment())
  data("FrenchPeregrines",package="AHMbook",envir=environment())
  cases <- list()
  u <- SwissTits
  xy <- as.matrix(u$sites[,c("coordx","coordy")])
  feats <- as.matrix(u$sites[,c("elev","forest","rlength")])
  for (i in seq_len(dim(u$counts)[4])) {
    y <- u$counts[,,,i]
    y[is.na(u$date)] <- NA_real_
    a <- cc_repeat(y,TRUE)
    cases[[length(cases)+1L]] <- cc_split(cc_key(1001,"SwissTits"),dimnames(u$counts)[[4]][i],
      2004:2013,2011,2012:2013, xy[,1]>=quantile(xy[,1],.75,type=1),
      a$h,a$n,xy,a$m,feats)
  }
  # Only expert-confirmed detections in the Alps. Rotate whole countries.
  l <- as.data.table(EurasianLynx)[type=="certain"][order(site.nr,Year)]
  sites <- l[!duplicated(site.nr)]
  years <- 1994:2016
  stopifnot(all(l$Year==rep(years,nrow(sites))))
  y <- array(NA_real_,c(nrow(sites),3L,length(years)))
  for (j in 1:3) y[,j,] <- matrix(l[[paste0("y.",j)]],nrow(sites),byrow=TRUE)
  a <- cc_repeat(y)
  for (country in c("Italy","Switzerland")) {
    cases[[length(cases)+1L]] <- cc_split(cc_key(1002,"AlpineLynx"),"Lynx lynx",
      years,2014,2015:2016,sites$Cntry==country,a$h,a$n,
      as.matrix(sites[,.(xcoord,ycoord)]),features=as.matrix(sites[,.(forest)]),fold=country)
  }
  # No geographic coordinates are released for French cliff territories.
  f <- FrenchPeregrines
  y <- as.matrix(f[,paste0("yr",1964:2016)])
  for (dep in levels(f$department)) {
    cases[[length(cases)+1L]] <- cc_split(cc_key(1003,"FrenchJura"),"Falco peregrinus",
      1964:2016,2014,2015:2016,f$department==dep,y,1*(!is.na(y)),
      features=stats::model.matrix(~height-1,f),fold=dep)
  }
  cases
}

cc_aargau <- function(raw) {
  files <- file.path(raw,paste0("aarg-",1:3,"-",c("covdata1","covdata2","obsdata"),".csv"))
  stopifnot(all(unname(tools::md5sum(files))==c("516002787b0b0bdb05aa9176f2e9d60c",
    "feff7b9b90380cb43ccfd2477eeb9981","863996544fd57d64a3c9257a1162d3a8")))
  a <- fread(files[1])
  v <- fread(files[2])
  h <- fread(files[3])
  species <- names(h)[6:17]
  a <- a[SiteID %in% v[Year==2016 & Extant==1,SiteID]][order(SiteID)]
  # Future existence governs evaluation eligibility only, never habitat.
  x <- merge(h[Detectable==1 & SiteID %in% a$SiteID],v[Extant==1,.(SiteID,Year)],
             by=c("SiteID","Year"))
  ii <- cbind(match(x$SiteID,a$SiteID),x$Visit,x$Year-1998L)
  stopifnot(!anyDuplicated(as.data.frame(ii)))
  # Exclude time-varying pond size, connectivity after construction and any
  # inputs that would require the undisclosed precise geographic coordinates.
  feats <- as.matrix(a[,.(Elevation_masl,ForestCover100m_percent,AreaRoads1km_m2)])
  cases <- list()
  for (sp in species) {
    y <- array(NA_real_, c(nrow(a),3L,21L))
    y[ii] <- x[[sp]]
    b <- cc_repeat(y)
    for (reg in sort(unique(a$Region))) {
      cases[[length(cases)+1L]] <- cc_split(cc_key(1004,"Aargau"),sp,1999:2019,2016,
        2017:2019,a$Region==reg,b$h,b$n,features=feats,fold=reg)
    }
  }
  cases
}

cc_neon_raw <- function(raw) {
  f <- file.path(raw,"neon_data_bird.rda")
  stopifnot(unname(tools::md5sum(f))=="a876e0bc8b5cb8abdd3e4422bbc0102a")
  load(f,envir=environment())
  setDT(data_bird)
  x <- data_bird[boutNumber==1 & plotType=="distributed"]
  x[,yr:=as.integer(substr(observation_datetime,1,4))]
  x <- x[yr>=2016 & yr<=2024]
  # First bout only. All nine points define a grid visit. Point 21 defines
  # a different protocol. Never mix the two within a fitted field station.
  stopifnot(all(x$release=="RELEASE-2026"))
  a <- x[,.(grid=all(as.character(1:9) %in% pointID) && !any(pointID=="21"),
            point=all(pointID=="21"), lon=median(longitude), lat=median(latitude)),
         by=.(siteID,plotID,yr)]
  a <- a[(grid|point) & is.finite(lon) & is.finite(lat)]
  s <- a[,.(years=sum(yr<=2022),ok=all(2022:2024 %in% yr),
             lon=median(lon[yr<=2022]),lat=median(lat[yr<=2022])),by=.(siteID,plotID,grid)]
  s <- s[years>=4 & ok & is.finite(lon) & is.finite(lat)]
  x <- x[incidental_observation==FALSE & targetTaxaPresent=="Y" & taxon_rank=="species" &
           grepl("^[A-Z][a-z]+ [a-z]+$",taxon_name) & is.finite(value) & value>0,
         .(abundance=sum(value)),by=.(siteID,plotID,yr,taxon_name)]
  list(s=s,a=a,x=x)
}

cc_neon <- function(neon) {
  s <- neon$s
  options <- s[,.N,by=.(siteID,grid)][order(siteID,-N,grid)]
  options <- options[!duplicated(siteID) & N>=8]
  cases <- list()
  status <- list()
  for (k in seq_len(nrow(options))) {
    station <- options$siteID[k]
    style <- options$grid[k]
    z <- s[siteID==station & grid==style][order(plotID)]
    years <- 2016:2024
    xy <- cc_xy(z$lon,z$lat)
    attr(xy,"center") <- c(mean(z$lon),mean(z$lat))
    axis <- which.max(apply(xy,2,function(a)diff(quantile(a,c(.1,.9)))))
    hidden <- xy[,axis] >= quantile(xy[,axis],.75,type=1)
    a <- neon$a[siteID==station & grid==style & plotID %in% z$plotID]
    obs <- cc_matrix(z$plotID, years, cbind(match(a$plotID,z$plotID),match(a$yr,years)),1,0)
    x <- merge(neon$x[siteID==station],a[,.(plotID,yr)],by=c("plotID","yr"))
    t <- x[yr<=2022 & plotID %in% z$plotID[!hidden],
           .(events=.N,plots=uniqueN(plotID)),by=taxon_name]
    n <- sum(obs[!hidden,years<=2022])
    # Historical abundance >0 defines a detection. Require recurrent
    # detections at more than one station and at least five non-detections.
    t <- t[events>=5 & events<=n-5 & plots>=2]
    taxa <- head(t[order(abs(events/n-.5),taxon_name)]$taxon_name,2)
    ok <- length(taxa)==2 && sum(!hidden)>=5 && sum(hidden)>=2 && !anyDuplicated(as.data.frame(xy))
    status[[k]] <- data.frame(station,protocol=if(style)"nine" else "single",
                              plots=nrow(z),observed=sum(!hidden),region=sum(hidden),qualified=ok)
    if (!ok) next
    for (sp in taxa) {
      w <- x[taxon_name==sp]
      count <- cc_matrix(z$plotID,years,cbind(match(w$plotID,z$plotID),match(w$yr,years)),w$abundance)
      h <- 1*(!is.na(count))
      h[obs==0] <- NA_real_
      stopifnot(all(is.na(count) | count>=1), all(is.na(count[obs==0])))
      cases[[length(cases)+1L]] <- cc_split(cc_key(1100+k,station,"NEON"),sp,years,2022,
                                            2023:2024,hidden,h,obs,xy,count)
    }
  }
  list(cases=cases, manifest=do.call(rbind,status))
}
