# Public field records only. Run from the package root. No scoring.
.transferable_cache <- function() file.path(dirname(tempdir()), "spatioSDM-transferable-other")

.transferable_fetch <- function(cache_dir, id, name, sha) {
  if (!dir.exists(cache_dir) && !dir.create(cache_dir, recursive = TRUE))
    stop("Cannot create cache directory.")
  checksum <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE)) stop("Please install digest.")
    function(file) digest::digest(file = file, algo = "sha256")
  }
  target <- file.path(cache_dir, paste0(id, "_", name))
  if (file.exists(target)) {
    if (checksum(target) != sha) stop("Checksum failed: ", target)
    return(target)
  }
  opts <- options(timeout = max(getOption("timeout"), 120L))
  tmp <- tempfile(tmpdir = cache_dir)
  on.exit({ options(opts); unlink(tmp) })
  urls <- sprintf(c("https://zenodo.org/api/records/%s/files/%s/content",
                    "https://zenodo.org/records/%s/files/%s?download=1"),
                  id, utils::URLencode(name, reserved = TRUE))
  for (url in urls) {
    rc <- tryCatch(suppressWarnings(utils::download.file(url, tmp, mode = "wb", quiet = TRUE)),
                   error = function(e) 1L)
    if (rc == 0L && file.exists(tmp) && checksum(tmp) == sha) {
      if (!file.rename(tmp, target)) stop("Cannot cache ", target)
      return(target)
    }
  }
  stop("Could not obtain the verified file: ", name)
}

.transferable_rows <- function(dataset, series, group, year, distance) {
  stopifnot(length(group)==length(year),length(group)==length(distance), !anyNA(group),
            length(unique(group))>1L, all(nzchar(group)), !anyNA(year),
            length(unique(year))>1L, all(is.finite(distance) & distance>=0), any(distance>0))
  data.frame(dataset,series,group=as.character(group),year=as.integer(year),
             distance=as.numeric(distance), stringsAsFactors=FALSE, row.names=NULL)
}

prepare_transferable_other <- function(cache_dir = .transferable_cache()) {
  fetch <- function(...) .transferable_fetch(cache_dir,...)
  path <- fetch("6763856","Peck_Ranch_Collared_Lizard_Data.xlsx",
                "8d90aec492412ee9672fd3e87e3d5673f780bd0b991b009ea34a049b4f097fe3")
  gps <- fetch("15557864","Peck_Glade_GPS_Waypoints.txt",
               "62475b761c4805b4d756ceacd5d6c4007f47312dce2f781d2935d3a04db2bdaf")
  d <- as.data.frame(readxl::read_excel(path,range="A1:L6746",col_types="text"))
  z <- utils::read.delim(gps,header=FALSE,skip=2L,stringsAsFactors=FALSE)
  stopifnot(nrow(d)==6745L,nrow(z)==219L,all(z$V1=="W"),all(z$V7=="Waypoint"),
            !anyDuplicated(z$V2), all(z$V5>36 & z$V5<38),all(z$V6> -92 & z$V6< -90))
  # Spatial resolution: whole numbered glade. Give every archived waypoint
  # in the same glade the same weight, whether a section or a general point.
  center <- stats::aggregate(z[c("V5","V6")],
                  list(group=sub("[A-Z]+$","",z$V2)),mean)
  label <- toupper(d$Glade)
  numeric_glade <- grepl("^[0-9]+$",label)
  label[numeric_glade] <- paste0("SM",label[numeric_glade])
  d$gl <- match(label,center$group)
  d$id <- d[[5L]]
  d$year <- as.integer(d$Year)
  d$day <- as.Date(suppressWarnings(as.numeric(d$Date)),origin="1899-12-30")
  d$code <- toupper(gsub(" ","",d$Capture,fixed=TRUE))
  d <- d[grepl("^[0-9]+([.][0-9]+)?$",d$id),]
  d <- d[order(d$day),]
  stopifnot(!anyNA(d$code))
  # Preserve the decimal suffix distinguishing reused toe-clip numbers.
  # Require a single new hatchling marking and a matching recapture code.
  a <- which(d$code=="NEWH")
  a <- a[!duplicated(d$id)[a]]
  # Check repeats only through the end of the hatch year.
  first_year <- paste(d$id,d$year)
  repeated_h <- first_year[d$code=="NEWH" & duplicated(first_year)]
  a <- a[!first_year[a] %in% repeated_h]
  stopifnot(nrow(d)==4939L,length(a)==498L)
  b <- match(paste(d$id[a],d$year[a]+1L),paste(d$id,d$year))
  keep <- !is.na(b)
  a <- a[keep]
  b <- b[keep]
  marks <- sprintf("%02d",d$year[a]%%100L)
  code_ok <- d$code[b]==paste0(marks,"R") | d$code[b]==paste0(marks,"HR")
  day_ok <- !is.na(d$day) & as.integer(format(d$day,"%Y"))==d$year
  doubt <- grepl("[?]",d$notes)
  tied <- duplicated(d[c("id","day")],fromLast=TRUE)
  use <- code_ok & day_ok[a] & day_ok[b] & !doubt[a] & !doubt[b] & !tied[a] & !tied[b] &
         !is.na(d$gl[a]) & !is.na(d$gl[b])
  a <- a[use]
  b <- b[use]
  stopifnot(!anyDuplicated(d$id[a]),all(d$id[a]==d$id[b]),all(d$year[b]==d$year[a]+1L))
  i <- d$gl[a]
  j <- d$gl[b]
  lat <- center$V5*pi/180
  lon <- center$V6*pi/180
  h <- sin((lat[i]-lat[j])/2)^2 + cos(lat[i])*cos(lat[j])*sin((lon[i]-lon[j])/2)^2
  km <- 12742*asin(sqrt(h))
  stopifnot(length(a)==158L,sum(km==0)==125L,all((i==j)==(km==0)),
            length(unique(i))==34L,identical(unname(as.integer(table(d$year[b]))),c(33L,49L,43L,7L,23L,1L,2L)))
  .transferable_rows("peck_ranch_lizard","Crotaphytus collaris",center$group[i],d$year[b],km)
}

prepare_transferable_boards <- function(cache_dir = .transferable_cache()) {
  fetch <- function(name,sha) .transferable_fetch(cache_dir,"4953309",
                                 paste0("Hernandez-Pacheco_et_al_",name,".csv"),sha)
  d <- utils::read.csv(fetch("edf","cac7ccea5d2b16c73d0b3ebe4f8f200e63ff8f9907bd236f99ca69a29b96d1b2"))
  p <- utils::read.csv(fetch("tdf1","51ee9614bdd31837f6ca4ad6db6e47aeabd6d5d6f197d0798c18b51689affaf5"))
  d$day <- as.Date(d$date,"%m/%d/%y")
  b <- match(d$board,p$Board)
  stopifnot(nrow(d)==1516L, !anyNA(d$id), !anyNA(d$day),!anyNA(b),!anyDuplicated(p$Board),
            all(p$Board==paste0(LETTERS[p$x+1L],p$y+1L)),
            !anyDuplicated(d[c("id","day")]),length(unique(d$id))==863L,
            length(unique(d[c("id","plot")])$id)==863L)
  # First observed recapture after marking. Keep returns to the same board.
  d$x <- p$x[b]
  d$y <- p$y[b]
  d <- d[order(d$day),]
  i <- which(!duplicated(d$id))
  j <- which(duplicated(d$id))
  j <- j[!duplicated(d$id[j])]
  i <- i[match(d$id[j],d$id[i])]
  gap <- as.numeric(d$day[j]-d$day[i])
  stopifnot(all(d$plot[i]==d$plot[j]),min(gap)==14L,max(gap)==391L)
  metres <- sqrt((d$x[j]-d$x[i])^2+(d$y[j]-d$y[i])^2)
  stopifnot(length(i)==320L,sum(metres==0)==107L,
            sum(table(unique(d[c("id","board")])$id)>1L)==252L)
  .transferable_rows("virginia_boards","Plethodon cinereus",d$plot[i],format(d$day[j],"%Y"),metres/1000)
}

prepare_transferable_hel <- function(cache_dir = .transferable_cache()) {
  path <- .transferable_fetch(cache_dir,"4967409","microsat_location_Hacuminata.xlsx",
                 "63db1deb00827c167cb0faa226eda36cf5fd27ddb712f5ed289e8ea306fa5f1e")
  read <- function(i) as.data.frame(readxl::read_excel(path,sheet=i,col_types="text"))
  a <- read(1L)
  s <- read(2L)
  yr <- read(3L)
  stopifnot(nrow(s)==700L,nrow(a)==459L, !anyDuplicated(s$PopID), !anyDuplicated(a$PopID),
            !anyDuplicated(yr$PopID),setequal(a$PopID,yr$PopID),
            identical(names(a)[8:27],names(s)[7:26]))
  ag <- as.matrix(a[8:27])
  sg <- as.matrix(s[7:26])
  yr <- yr[match(a$PopID,yr$PopID),]
  stopifnot(!anyNA(ag), !anyNA(sg),all(yr$pop==a$pop))
  first <- seq(1,19,by=2L)
  years <- as.integer(names(yr)[4:15])
  flowering <- as.matrix(yr[4:15])=="1"
  stopifnot(identical(years,1998:2009),!anyNA(flowering))
  # A candidate shares an allele with the recruit at every complete locus.
  # Missing adult alleles do not exclude potential competing parents.
  complete <- rowSums(ag=="0")==0L
  si <- which(rowSums(sg=="0")==0L)
  parent <- vapply(si,function(i) {
    cand <- which(a$pop==s$pop[i] & a$PopID!=s$PopID[i] &
                  rowSums(flowering[,years<as.integer(s$year[i]),drop=FALSE])>0L)
    for (l in first) {
      present <- sg[i,l+c(0L,1L)]
      cand <- cand[ag[cand,l] %in% c("0",present) | ag[cand,l+1L] %in% c("0",present)]
      if (!length(cand)) break
    }
    if (length(cand)==1L && complete[cand]) cand else NA_integer_
  },integer(1))
  i <- si[!is.na(parent)]
  j <- parent[!is.na(parent)]
  dist <- sqrt((as.numeric(s$X[i])-as.numeric(a$X[j]))^2+
               (as.numeric(s$Y[i])-as.numeric(a$Y[j]))^2)
  stopifnot(length(si)==549L,sum(complete)==389L,length(i)==68L,
            length(unique(j))==55L,!any(s$PopID[i]%in%a$PopID[j]))
  .transferable_rows("amazon_hel_parent","Heliconia acuminata",s$pop[i],s$year[i],dist/1000)
}

# Auxiliary outcomes only. Keep these separate from juvenile dispersal.
prepare_transferable_proxy <- function(cache_dir = .transferable_cache()) {
  rbind(prepare_transferable_boards(cache_dir),prepare_transferable_hel(cache_dir))
}
