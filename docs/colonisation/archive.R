# Fixed BioTIME manifest. Run from the repository root.
# External, cache-only files are written to the directory passed by the caller.
cc_manifest <- function() {
  x <- data.frame(id=c(78,121,125,128,176,196,200,221,271,275,295,301,356,430,433,438,464,500,505,551,570,593,604,645,678,686,689,692,696,733,755,756,768,775,783,786,837,870,883,902),
    project=c("BalticIOW","PacificCRED","MARMAP","GeorgesMOC","AZMP",
              "SullomVoe","NEFSCbenthos","BonanzaVeg","SantaBarbara","PerthFire",
              "ReefLife","Konza","QueenslandTrees","NZRiver","Toolik",
              "Aceh","BavariaMoss","BelgianBenthos","MedIsrael","GeorgiaMarsh",
              "UKGround","Bogota","FinMoth","BonanzaTrees","Madagascar",
              "Aqaba","SEMICE","Seychelles","NorthSea","Savanna",
              "Cottonwood","PortugalBird","FarmGermany","Jari","Tordera",
              "NLGround","LightShade","Wisconsin","PhytoAU","PrawnAU"),
    stringsAsFactors=FALSE)
  x$cluster <- x$project
  x$cluster[x$id %in% c(221,645)] <- "Bonanza"
  x$cluster[x$id %in% c(464,837)] <- "Thorn"
  x$cluster[x$id %in% c(883,902)] <- "AUplankton"
  x
}

cc_biotime <- function(cache) {
  # Same archived release as relay, but a disjoint list of study IDs.
  f <- file.path(cache, "biotime_v2_query_15April25.rds")
  stopifnot(file.exists(f), unname(tools::md5sum(f)) == "2fed9f6c8028d4c44d80769c594be056")
  x <- readRDS(f)
  data.table::setDT(x)
  take <- cc_manifest()$id
  x <- x[STUDY_ID %in% take & is.finite(ABUNDANCE) & ABUNDANCE > 0 &
           is.finite(LATITUDE) & is.finite(LONGITUDE) & is.finite(YEAR),
         .(id=as.integer(STUDY_ID), year=as.integer(YEAR),
           lon=LONGITUDE, lat=LATITUDE, name=valid_name, res=resolution,
           value=ABUNDANCE, sample_id=SAMPLE_DESC, month=MONTH, day=DAY)]
  # Site-year list denominator is built before species / taxonomy filters.
  # Repeated samples at the same recorded coordinate are pooled.
  data.table::setorder(x, id, lon, lat, year, month, day, sample_id, na.last=TRUE)
  x[,sid:=.GRP,by=.(id,lon,lat)]
  x[,event:=.GRP,by=.(sid,year)]
  v <- unique(x[,.(id,sid,year,lon,lat,event)])
  x[,first_sample:=sample_id==sample_id[match(event,event)]]
  x <- x[!is.na(res)&res=="species" & !is.na(name) & grepl("^[A-Z][a-z]+ [a-z]+$",name),
          .(id,sid,event,year,name,value,first_sample)]
  # Save an index, never the point-level source table, outside the repository.
  list(visits=v, species=x)
}

cc_dates <- function(v) {
  # Select a temporal origin and a contiguous spatial block by visit availability.
  # No species or species labels are passed to this routine.
  yr <- sort(unique(v$year))
  a <- table(v$sid, factor(v$year, levels=yr)) > 0
  hit <- which(rowSums(a) >= 4)
  if (length(yr) < 5 || length(hit) < 10) return(NULL)
  b <- as.data.frame(v[match(rownames(a),as.character(v$sid)),])
  if (diff(range(b$lon)) > 180) b$lon <- b$lon %% 360 # Pacific antimeridian
  x <- b$lon * cos(mean(b$lat)*pi/180)
  y <- b$lat
  span <- function(x) diff(quantile(x[hit], c(.1,.9)))
  axis <- if (span(x) >= span(y)) "lon" else "lat"
  u <- b[[axis]]
  cand <- vector("list",0)
  for (i in 3:(length(yr)-2)) {
    future <- yr[yr>yr[i]]-yr[i]
    dt <- intersect(future, future/2)
    for (h in dt[dt<=7]) {
      ids <- match(yr[i]+(1:2)*h, yr)
      z <- which(a[,i] & rowSums(a[,seq_len(i),drop=FALSE])>=2 &
                   rowSums(a[,ids,drop=FALSE])>=1)
      if (length(z)<10L) next
      east <- u[z]>=quantile(u[z],.75,type=1)
      nE <- sum(east)
      nW <- sum(!east)
      if (nE<2 || nW<7) next
      np <- min(colSums(a[z[east],ids,drop=FALSE]))
      nw <- min(colSums(a[z[!east],ids,drop=FALSE]))
      if (np<2 || nw<4) next
      prior <- mean(rowSums(a[z,seq_len(i),drop=FALSE]))
      score <- (2*min(3*np,nw)+.25*(nE+nW))*sqrt(min(6,prior))/(h^.2)
      cand[[length(cand)+1L]] <- list(b=yr[i], h=h, axis=axis, sid=b$sid[z],
                                     east=east, score=round(score,2))
    }
  }
  if (!length(cand)) return(NULL)
  getnum <- function(key) vapply(cand, `[[`, numeric(1), key)
  cand[[order(-getnum("score"),-getnum("b"),getnum("h"))[1]]]
}

# Local equirectangular projection. Distances are design scales, not estimates
# of individual dispersal. No masked site enters the fitted source set.
cc_xy <- function(lon, lat) {
  if (diff(range(lon)) > 180) lon <- lon %% 360
  cbind(x=(lon-mean(lon))*cos(mean(lat)*pi/180),y=lat-mean(lat))*111.195
}

cc_matrix <- function(rows, columns, idx, value, default=NA_real_) {
  m <- matrix(default, length(rows), length(columns))
  m[idx] <- value
  m
}

cc_split <- function(key, taxon, years, b, future, mask, hits, visits, xy=NULL,
                     count=NULL, features=NULL, fold=1L) {
  stopifnot(identical(as.numeric(years),as.numeric(seq(min(years),max(years)))),
            all(future>b & future %in% years), b %in% years,
            nrow(hits)==length(mask),ncol(hits)==length(years),
            is.null(xy) || nrow(xy)==length(mask),
            is.null(features) || nrow(features)==length(mask),
            identical(dim(hits),dim(visits)), all(is.na(hits)==(visits==0)),
            any(mask), any(!mask), !anyNA(mask))
  # Strict interface. Evaluation data live in a separate object. Planning a
  # number of visits is allowed only in the explicit effort-matched analysis.
  cut <- function(m) {
    if (is.null(m)) return(NULL)
    z <- m[,years<=b,drop=FALSE]
    z[mask,] <- NA_real_
    z
  }
  target <- function(m) if (!is.null(m)) m[,match(future,years),drop=FALSE]
  n <- cut(visits)
  n[mask,] <- 0
  training <- list(hits=cut(hits), visits=n, count=cut(count), xy=xy,
                   features=features, hidden=mask, times=years[years<=b],
                   steps=future-b)
  list(key=key,taxon=taxon,fold=fold,train=training,
       test=list(start=as.numeric(hits[,years==b]>0),hits=target(hits),
                 visits=target(visits),count=target(count)))
}

cc_archive <- function(bt, first=FALSE) {
  manifest <- cc_manifest()
  cases <- exclusions <- list()
  for (i in seq_len(nrow(manifest))) {
    key <- manifest[i,]
    v <- bt$visits[id==key$id]
    plan <- cc_dates(v)
    reason <- "insufficient geographical overlap"
    k <- 0L
    if (!is.null(plan)) {
      sid <- plan$sid
      b <- plan$b
      future <- b+plan$h*(1:2)
      hidden <- plan$east
      xy <- v[match(plan$sid,v$sid),cc_xy(lon,lat)]
      years <- min(v$year):max(future)
      u <- v[sid %in% plan$sid & year<=max(future)]
      obs <- cc_matrix(sid,years,cbind(match(u$sid,sid),match(u$year,years)),1,0)
      stopifnot(all(obs[,years==b]==1))
      w <- bt$species[id==key$id & sid %in% plan$sid & year<=max(future)]
      # Both species choice and eligibility use only the calibration side.
      a <- unique(w[year<=b & sid %in% plan$sid[!hidden],.(sid,year,name)])
      pick <- a[,.(n=sum(year==b),prior=sum(year<b),det=.N),by=name]
      limit <- max(2,ceiling(.1*sum(!hidden)))
      pick <- pick[n>=limit & n<=sum(!hidden)-limit & prior>0]
      pick[,gap:=abs(det/sum(obs[!hidden,years<=b])-.5)]
      taxa <- head(pick[order(gap,name)]$name,3L)
      if (first) w <- w[first_sample==TRUE]
      for (taxon in taxa) {
        z <- w[name==taxon]
        hits <- obs*0
        hits[obs==0] <- NA_real_
        hits[cbind(match(z$sid,sid),match(z$year,years))] <- 1
        k <- k+1L
        cases[[length(cases)+1L]] <- cc_split(key,taxon,years,b,future,hidden,hits,obs,xy)
      }
      reason <- if (k) "retained" else "no qualifying historical taxon"
    }
    exclusions[[i]] <- data.frame(key,reason=reason,taxa=k,
      b=if (is.null(plan)) NA else plan$b,h=if(is.null(plan)) NA else plan$h,
      axis=if (is.null(plan)) NA else plan$axis,
      training=if(is.null(plan)) NA else sum(!plan$east),
      region=if(is.null(plan)) NA else sum(plan$east))
  }
  list(cases=cases,manifest=do.call(rbind,exclusions))
}
