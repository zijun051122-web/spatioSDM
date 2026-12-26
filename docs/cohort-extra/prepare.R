# Original archived measurements only. No scoring, imputation or model selection.
.cohort_extra_get <- function(cache,record,name,md5) {
  if(!dir.exists(cache) && !dir.create(cache,recursive=TRUE)) stop("Cannot create ",cache)
  path <- file.path(cache,name)
  if(!file.exists(path)) {
    tmp <- tempfile(tmpdir=cache)
    old <- options(timeout=max(120L,getOption("timeout")))
    on.exit({options(old); unlink(tmp)})
    urls <- sprintf(c("https://zenodo.org/records/%s/files/%s?download=1",
                      "https://zenodo.org/api/records/%s/files/%s/content"),
                    record,utils::URLencode(name,reserved=TRUE))
    for(url in urls) {
      ok <- tryCatch(suppressWarnings(utils::download.file(url,tmp,mode="wb",quiet=TRUE)),
                     error=function(e) 1L)
      if(ok==0L && file.exists(tmp) && tools::md5sum(tmp)==md5) {
        if(!file.rename(tmp,path)) stop("Could not cache ",name)
        break
      }
    }
  }
  if(!file.exists(path) || tools::md5sum(path)!=md5) stop("File absent or checksum failed: ",name)
  path
}

prepare_cohort_extra <- function(cache_dir=file.path(dirname(tempdir()),"spatioSDM-cohort-extra")) {
  # One sex to avoid counting a pair's movement twice. Exclude broods,
  # require the same female identity at both nests, then take her first pair.
  dn <- .cohort_extra_get(cache_dir,"18769181","dispersal_between_final.csv",
                         "2b9e0b896e5c63a4faea72f4e37c5c32")
  x <- utils::read.csv(dn,stringsAsFactors=FALSE)
  stopifnot(nrow(x)==423L,all(x$year2==x$year1+1L))
  x <- subset(x,sex=="F" & nest.brood.y1==0 & nest.brood.y2==0 &
                ring==female.ID.y1 & ring==female.ID.y2)
  stopifnot(nrow(x)==184L,!anyDuplicated(x[c("year2","ring")]))
  x <- x[order(x$year2,x$ring,method="radix"),]
  x <- x[!duplicated(x$ring),]
  stopifnot(nrow(x)==91L,!anyDuplicated(x$last.nest.year1),
            !anyDuplicated(x$first.nest.year2),sum(x$distance.nests==0)==3L,
            length(unique(x$year2))==20L)
  dunlin <- data.frame(dataset="baltic_dunlin",series="Calidris alpina schinzii",
        group=as.character(x$year2),year=as.integer(x$year2),distance=x$distance.nests/1000)

  # Family identity connects both siblings and cross-fostered juveniles.
  fn <- .cohort_extra_get(cache_dir,"4034531",
    "2019_Fattebert_Experimentally_disentangling_intrinsic_extrinsic_drivers_natal_dispersal_Data1.csv",
    "2c88d7ffbfc8f4a2c362179ba99bc9a5")
  x <- utils::read.csv(fn,skip=7L,fileEncoding="latin1",stringsAsFactors=FALSE)
  stopifnot(nrow(x)==160L,!anyDuplicated(x$ring),!anyNA(x[c("fam_hatch","fam_foster")]),
            all(is.na(x$net_dist)==is.na(x$datesettle)),
            all(!is.na(x$net_dist)==(x$transfer%in%"completed")))
  id <- sort(unique(c(x$fam_hatch,x$fam_foster)),method="radix")
  link <- setNames(seq_along(id),id)
  for(i in seq_len(nrow(x))) {
    js <- link[c(x$fam_hatch[i],x$fam_foster[i])]
    link[link==max(js)] <- min(js)
  }
  stopifnot(all(link[x$fam_hatch]==link[x$fam_foster]))
  x <- x[x$transfer%in%"completed",]
  day <- as.Date(x$datesettle,"%d.%m.%Y")
  hatched <- as.Date(x$date_hatch,"%m/%d/%Y")
  yy <- as.integer(format(day,"%Y"))
  xy <- sqrt((x$x_box_foster-x$x_settle)^2+(x$y_box_foster-x$y_settle)^2)
  stopifnot(nrow(x)==89L,all(day>hatched),all(abs(xy-x$net_dist)<=.5),
     all(yy==as.integer(format(hatched+x$agesettle,"%Y"))),
     identical(as.integer(table(yy)),c(5L,31L,49L,4L)),sum(yy!=x$year_hatch)==5L)
  owl <- data.frame(dataset="little_owl",series="Athene noctua",
      group=sprintf("family%03d",unname(link[x$fam_hatch])),year=yy,distance=x$net_dist/1000)
  z <- rbind(dunlin,owl)
  stopifnot(nrow(z)==180L,!anyNA(z),all(is.finite(z$distance) & z$distance>=0))
  rownames(z) <- NULL
  z
}
