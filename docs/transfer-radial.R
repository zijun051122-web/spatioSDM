# Data: De Bona et al., NeoBiota 86 (2023), CC BY 4.0, lydemapr v4.1.0.
# Only aggregate scores are written. The two endpoints use overlapping cells.
source("docs/transfer-evaluation.R",encoding="UTF-8")
read_lyde <- function(cache=file.path(dirname(tempdir()),"spatioSDM-radial")){
  dir.create(cache,showWarnings=FALSE,recursive=TRUE)
  archive <- file.path(cache,"lyde_data_v4.1.0.zip")
  old <- options(timeout=max(300,getOption("timeout")))
  on.exit(options(old))
  expected <- "473c9a3ba18d1a0425941b3c561c3692"
  if(!file.exists(archive)) {
    dest <- tempfile(tmpdir=cache)
    utils::download.file(paste0("https://raw.githubusercontent.com/ieco-lab/lydemapr/",
      "main/download_data/v4.1.0_2025/lyde_data_v4.1.0.zip"),dest,quiet=TRUE,mode="wb")
    stopifnot(tools::md5sum(dest)==expected,file.copy(dest,archive))
  }
  stopifnot(tools::md5sum(archive)==expected)
  csv <- utils::unzip(archive,files="lyde_data_v4.1.0/lyde_10k.csv",exdir=cache)
  stopifnot(tools::md5sum(csv)=="6b0740cc3f2d99aa88199386343d103c")
  x <- read.csv(csv)
  stopifnot(!anyDuplicated(x[,c("longitude","latitude","bio_year")]))
  x
}
radial_events <- function(z,endpoint) {
  x <- z[z[[endpoint]]%in%TRUE,]
  x <- x[order(x$bio_year),]
  x <- x[!duplicated(x[,c("longitude","latitude")]),]
  orig <- subset(x,bio_year==2014)
  stopifnot(nrow(orig)==4L)
  x <- subset(x,bio_year>2014)
  # Great-circle distance to the centroid of the four first-year cells.
  r <- pi/180
  a <- mean(orig$latitude)
  b <- mean(orig$longitude)
  v <- sin((x$latitude-a)*r/2)^2+cos(x$latitude*r)*cos(a*r)*sin((x$longitude-b)*r/2)^2
  data.frame(year=x$bio_year,t=x$bio_year-2014,d=12742*asin(sqrt(v)))
}
score_radial <- function(data,cut,mode,endpoint,power,recent=TRUE) {
  x <- subset(data,year<=cut)
  y <- subset(data,year>cut)
  if(mode=="rolling") y <- subset(y,year==min(year))
  fit <- fit_transfer_kernel(x$d,x$t,year=x$year,recent=recent,power=power)
  folds <- .transfer_folds(x$d,x$t,seq_len(nrow(x)),x$year,recent,power)
  vals <- transfer_score(fit,y$d,y$t,.transfer_shape(folds,TRUE))
  ans <- lapply(split(seq_len(nrow(y)),y$year),function(j)
    data.frame(endpoint=endpoint,mode=mode,power=as.character(power),recent=recent,
         train=nrow(x),test=length(j),cut=cut,year=y$year[j[1]],beta=fit$parameters$power,
         share=fit$parameters$share,projected=fit$annual_mean*y$t[j[1]]^fit$parameters$power,
         observed=mean(y$d[j]),as.data.frame(as.list(colMeans(vals[j,,drop=FALSE])))))
  do.call(rbind,ans)
}
run_radial <- function() {
  z <- read_lyde()
  jobs <- expand.grid(endpoint=c("lyde_established","lyde_present"),cut=2021:2024,
       mode=c("frozen","rolling"),power=c("linear","estimate"),recent=c(TRUE,FALSE),
       stringsAsFactors=FALSE)
  jobs <- subset(jobs,mode=="rolling"|cut==2021)
  us <- do.call(rbind,lapply(seq_len(nrow(jobs)),function(i) {
    a <- jobs[i,]
    data <- radial_events(z,a$endpoint)
    stopifnot(nrow(data)==if(a$endpoint=="lyde_established") 1989 else 2601)
    score_radial(data,a$cut,a$mode,a$endpoint,if(a$power=="linear") 1 else "estimate",a$recent)
  }))
  args <- commandArgs(trailingOnly=TRUE)
  path <- if(length(args)) args[1] else "../analysis/metrioptera/data/Roeselii_invasion_data.xlsx"
  s <- as.data.frame(readxl::read_excel(path,sheet="Data for all years"))
  s <- data.frame(year=s[[1]],d=s[[3]]/1000)
  s <- subset(s,year%in%c(1989:1990,2008:2010))
  s$t <- ifelse(s$year<=1990,10,30)
  sw <- do.call(rbind,lapply(c(.5,.75,1),function(b)
        score_radial(s,1990,"frozen","sweden",b,FALSE)))
  out <- rbind(sw,us)
  write.csv(out,"docs/transfer-radial.csv",row.names=FALSE)
  cols <- c("endpoint","mode","power","recent")
  ana <- do.call(rbind,lapply(split(out,combo(out,cols)),function(z) {
    score <- function(nm) weighted.mean(z[[nm]],z$test)
    s <- vapply(c("projected","observed","transfer","gamma","exponential","lognormal"),
                score,numeric(1))
    cbind(z[1,cols],n=sum(z$test),as.data.frame(as.list(s)))
  }))
  write.csv(ana,"docs/transfer-radial-summary.csv",row.names=FALSE)
  print(ana,digits=5,row.names=FALSE)
}
if(sys.nframe()==0L) run_radial()
