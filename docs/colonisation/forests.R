# Fixed forest surveys, separate from the preregistered BioTIME panel.
# Response: at least one qualifying record, and number recorded per census.
cc_wood <- function(key,years,b,future,sites,obs,counts,taxa=NULL) {
  stopifnot(!anyDuplicated(sites$sid),all(is.finite(sites$x)),all(is.finite(sites$y)))
  index <- function(x) cbind(match(x$sid,sites$sid),match(x$year,years))
  v <- cc_matrix(sites$sid,years,index(obs),1,0)
  if (is.null(taxa)) {
    rank <- counts[year==b & sid %in% sites$sid[!sites$hidden],
                   .(locations=uniqueN(sid)),by=taxon]
    taxa <- head(rank[locations>=3][order(-locations,taxon)]$taxon,8)
  }
  stopifnot(length(taxa)>0)
  lapply(taxa,function(sp) {
    subset <- counts[taxon==sp]
    stopifnot(!anyDuplicated(subset[,.(sid,year)]))
    m <- cc_matrix(sites$sid,years,index(subset),subset$quantity)
    h <- 1*(!is.na(m))
    stopifnot(all(is.na(m[v==0])))
    h[v==0] <- NA_real_
    cc_split(key,sp,years,b,future,sites$hidden,h,v,as.matrix(sites[,.(x,y)]),m)
  })
}

cc_safe <- function(raw,work) {
  source <- file.path(raw,"gazetteer.geojson")
  stopifnot(unname(tools::md5sum(source))=="96109736d2356752afcfee1dbb385099")
  loc <- as.data.table(jsonlite::fromJSON(source)$features$properties)
  x <- fread(file.path(work,"safe.csv"),na.strings=c("NA",""))
  x <- x[Habit_IND=="T"]
  # Main annual DBH fields only, no second censuses, no imputed records.
  # >=100 mm harmonises two minimum diameter protocols in the archive.
  long <- rbindlist(lapply(2011:2019,function(y) {
    x[get(paste0("Source_DBH",y))=="measured" &
        get(paste0("DBH",y,"_mm_clean"))>=100,
      .(sid=PlotID,Block,year=y,taxon=TaxaName,TaxaLevel)]
  }))
  # Do not add zeros in a plot-year with no eligible field measurement.
  v <- unique(long[,.(sid,year)])
  s <- v[,.(pre=sum(year<=2016),base=2016%in%year,
            post=all(c(2017,2019)%in%year)),by=sid][base & post & pre>=3]
  s <- merge(s,unique(long[,.(sid,Block)]),by="sid")
  s <- merge(s,loc[,.(sid=location,lon=centroid_x,lat=centroid_y)],by="sid",all.x=TRUE)
  xy <- cc_xy(s$lon,s$lat)
  s[,c("x","y"):=list(xy[,1],xy[,2])]
  # Whole spatial blocks. The selection uses site locations, never taxa.
  axis <- which.max(apply(xy,2,function(a)diff(quantile(a,c(.1,.9)))))
  blocks <- s[,.(coord=mean(if(axis==1) x else y)),by=Block]
  hide <- blocks[coord>=quantile(coord,.75,type=1),Block]
  s[,hidden:=Block %in% hide]
  z <- long[sid %in% s$sid & TaxaLevel=="species" &
              grepl("^[A-Z][a-z]+ [a-z]+$",taxon),.(quantity=.N),by=.(sid,year,taxon)]
  cc_wood(cc_key(1201,"SAFE"),2011:2019,2016,c(2017,2019),s,v[sid %in% s$sid],z)
}

cc_bunce <- function(raw,work) {
  get <- function(i,name,md5) {
    path <- unzip(file.path(raw,paste0("uk_",i,".zip")),files=paste0("data/",name),
                  exdir=work,overwrite=TRUE)
    stopifnot(unname(tools::md5sum(path))==md5)
    fread(path,encoding="Latin-1")
  }
  a <- get(3,"Woodlands_Survey_Tree_Diameter_Data_1971_2001.csv","03d0b6f837c3c8521b957d6da4f524ff")
  b <- get(0,"woodlands_survey_tree_data_2022.csv","9437075ebd8b28b91e4d4054b68a984d")
  g <- get(0,"woodlands_survey_sites_2022.csv","0e7170c274d548d28e124d1d2e932688")
  # Common subplots, live stem diameter >15 cm. Count positive subplots
  # once each, regardless of multi-stem records or correction multipliers.
  plots <- rbind(unique(a[,.(sid=Site,j=Plot,t=Yr)]),
                 unique(b[,.(sid=SITE_NO,j=PLOT_NO,t=3L)]))
  common <- plots[j %in% 1:16,.(waves=uniqueN(t)),by=.(sid,j)][waves==3]
  setorder(common,sid,j)
  top <- common[,if (.N>=8) .(j=head(j,8)),by=sid]
  stopifnot(!anyDuplicated(top))
  s <- g[SITE_NUMBER %in% top$sid,.(sid=SITE_NUMBER,x=Easting/1000,y=Northing/1000)]
  stopifnot(setequal(top$sid,s$sid))
  s[,hidden:=y>=quantile(y,.75,type=1)]
  t <- rbind(a[Status=="Live" & DBHclass>=4 & Count>0,
                .(sid=Site,j=Plot,year=Yr,taxon=sub(" \\(.*$","",Amalgam_names))],
             b[(is.na(DEAD)|DEAD!="Yes") & DBH>15,
                .(sid=SITE_NO,j=PLOT_NO,year=3L,taxon=SPECIES)])
  z <- merge(t,top,by=c("sid","j"))[,.(quantity=uniqueN(j)),by=.(sid,year,taxon)]
  v <- CJ(sid=s$sid,year=1:3)
  species <- c("Fraxinus excelsior","Acer pseudoplatanus","Fagus sylvatica",
               "Alnus glutinosa","Pinus sylvestris","Sorbus aucuparia")
  cc_wood(cc_key(1202,"BunceUK"),1:3,2,3,s,v,z,species)
}

cc_scbi <- function(raw) {
  files <- file.path(raw,paste0("scbi.",c("stem1.rdata","stem2.rdata","stem3.rdata",
                                        "stem4.csv","spptable.rdata")))
  stopifnot(all(unname(tools::md5sum(files))==c("1cab0bcd51d9d8262f261cca8f8b5c5d",
    "623b3c3f38d7c9ef641cbf9155de2c88","b52c108bc245fd16236f40363e824040",
    "648e7823ea85f3187bd7175c040d0f95","0c9e31f095a55867a5051dce6b970732")))
  read <- function(file) {
    e <- new.env()
    nm <- load(file,envir=e)
    as.data.table(e[[nm[1]]])
  }
  first <- lapply(1:3,function(i) {
    x <- read(files[i])
    x[status=="A",.(sid=as.integer(as.character(quadrat)),stemID,
                     taxon=as.character(sp),year=i)]
  })
  stopifnot(!anyDuplicated(first[[1]]$stemID),!anyDuplicated(first[[2]]$stemID))
  last <- fread(files[4],select=c("quadrat","sp","status_current","StemTag","tag"))
  stopifnot(!anyDuplicated(last[,.(tag,StemTag)]))
  d <- rbindlist(c(first,list(last[status_current=="LI",.(sid=as.integer(quadrat),
                          taxon=sp,year=4L)])),fill=TRUE)
  s <- CJ(col=1:20,row=1:32)
  s[,sid:=100*col+row]
  s[,c("x","y","hidden"):=list(.02*col,.02*row,row>24)]
  stopifnot(setequal(s$sid,unique(d$sid)))
  z <- d[,.(quantity=.N),by=.(sid,year,taxon)]
  sp <- read(files[5])
  spec <- sp[grepl("^[A-Z][a-z]+ [a-z]+$",Latin),.(taxon=as.character(sp),Latin)]
  cases <- cc_wood(cc_key(1203,"SCBI"),1:4,2,3:4,s,CJ(sid=s$sid,year=1:4),
                  z[taxon %in% spec$taxon])
  # Link only the three identically formatted census tables. The fourth uses
  # different field identifiers and is used for total abundance only.
  matching <- function(i) merge(first[[i]][,.(sid,taxon,stemID)],
                                first[[i+1]][,.(sid,taxon,stemID)],
                                by=c("sid","taxon","stemID"))
  linked <- lapply(1:2,matching)
  lapply(cases,function(k) {
    code <- k$taxon
    matches <- lapply(linked,function(x)tabulate(match(x[taxon==code,sid],s$sid),nrow(s)))
    k$matches <- matrix(matches[[1]],nrow(s))
    k$matches[s$hidden,] <- NA_real_
    k$test$matches <- matches[[2]]
    k$taxon <- spec$Latin[match(code,spec$taxon)]
    k
  })
}

cc_forest_test <- function(cases) {
  results <- list()
  mechanism <- list()
  for (i in seq_along(cases)) {
    u <- cases[[i]]
    a <- u$train
    z <- cc_prepare(a)
    predictions <- cc_models(z,ablate=TRUE)
    ext <- cc_extension(u)
    if (!is.null(u$matches)) {
      raw <- ifelse(a$hits==0,0,a$count)
      extra <- forecast_patch_counts(raw,z$net,2,survivors=u$matches)
      predictions$linked <- cc_bundle(extra$occupancy,extra$expected_count)
      standard <- forecast_patch_counts(raw,z$net,2)
      observed <- !a$hidden
      initial <- raw[observed,2]
      survivors <- u$test$matches[observed]
      ending <- ifelse(u$test$hits[observed,1]==0,0,u$test$count[observed,1])
      stopifnot(all(survivors<=pmin(initial,ending)))
      for (kind in c("totals","linked")) {
        fit <- if (kind=="totals") standard else extra
        s <- unname(fit$coefficients[1])
        mechanism[[length(mechanism)+1L]] <- data.frame(taxon=u$taxon,model=kind,
          initial=sum(initial),matched=sum(survivors),added=sum(ending-survivors),
          retention=s, predicted_old=sum(initial)*s,
          predicted_added=sum(fit$recruitment[observed,1]),
          mse_old=mean((survivors-initial*s)^2),
          mse_added=mean((ending-survivors-fit$recruitment[observed,1])^2))
      }
    }
    base <- cc_score(u,predictions)
    more <- ext$scores[model %in% c("panel","renewal")]
    results[[i]] <- rbindlist(list(base,more),fill=TRUE)
  }
  list(scores=rbindlist(results,fill=TRUE),mechanism=rbindlist(mechanism))
}
