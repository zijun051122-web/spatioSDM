# Public field records only. Run from the package root. No scoring.
.pivot_cache <- function() file.path(dirname(tempdir()), "spatioSDM-pivot-other")

.pivot_fetch <- function(cache_dir, id, name, sha) {
  if (!dir.exists(cache_dir) && !dir.create(cache_dir, recursive = TRUE))
    stop("Cannot create cache directory.")
  checksum <- if ("sha256sum" %in% getNamespaceExports("tools")) {
    getExportedValue("tools", "sha256sum")
  } else {
    if (!requireNamespace("digest", quietly = TRUE)) stop("Please install digest.")
    function(file) digest::digest(file = file, algo = "sha256")
  }
  target <- file.path(cache_dir, paste0(id, "_", gsub("/", "_", name, fixed = TRUE)))
  if (file.exists(target)) {
    if (checksum(target) != sha) stop("Checksum failed: ", target)
    return(target)
  }
  opts <- options(timeout = max(getOption("timeout"), 120L))
  tmp <- tempfile(tmpdir = cache_dir)
  on.exit({ options(opts); unlink(tmp) })
  urls <- sprintf(c("https://zenodo.org/api/records/%s/files/%s/content",
                    "https://zenodo.org/records/%s/files/%s?download=1"),
                  id, name)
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

.pivot_rows <- function(dataset, series, group, year, distance) {
  stopifnot(length(group)==length(year),length(group)==length(distance), !anyNA(group),
            length(unique(group))>1L, all(nzchar(group)), !anyNA(year),
            length(unique(year))>1L, all(is.finite(distance) & distance>=0), any(distance>0))
  data.frame(dataset,series,group=as.character(group),year=as.integer(year),
             distance=as.numeric(distance), stringsAsFactors=FALSE, row.names=NULL)
}

# First observed breeding sites of an adult in adjacent years.
prepare_pivot_spotted <- function(cache_dir = .pivot_cache()) {
  archive <- .pivot_fetch(cache_dir, "7271953", "CourtneyLDavis/MultistateCMR_Spotteds-v1.0.zip",
      "e2200a1d7bee1ef42396baecec0650b2c7530f36c958add0b69e4014d9daad9f")
  read <- function(name, sep = "") {
    f <- paste0("CourtneyLDavis-MultistateCMR_Spotteds-359a21e/Data/", name)
    con <- unz(archive, f)
    on.exit(close(con))
    open(con)
    as.matrix(utils::read.table(con, header = FALSE, sep = sep))
  }
  metre <- read("DistanceMatrix_AMMACMR.csv", ",")
  stopifnot(identical(dim(metre), c(12L,12L)), all(diag(metre) == 0),
            all(metre == t(metre)), all(metre[upper.tri(metre)] > 0),
            abs(max(metre) - 582.2914152) < 1e-6)
  records <- function(sex,n) {
    a <- read(paste0("attendance_12ponds_primarymove_",sex,".txt"))
    stopifnot(nrow(a)==n, ncol(a)==6L, all(a %in% 0:12), all(a[,1] %in% c(0,7:9)))
    count <- 0L
    for (i in 1:6) {
      suffix <- if(sex=="males") "12ponds_males" else "females"
      days <- read(sprintf("state%d_%s.txt",2013L+i,suffix))
      stopifnot(nrow(days)==n, ncol(days)==c(6,15,17,15,21,10)[i])
      count <- count + sum(days>0)
      site <- days[cbind(seq_len(n),max.col(days>0,ties.method="first"))]
      # Daily male encounters store pond IDs. Female encounters are binary.
      if(sex=="males") stopifnot(all(site==a[,i])) else
        stopifnot(all(days %in% 0:1),all(site==(a[,i]>0)))
    }
    list(a=a,count=count)
  }
  male <- records("males",3627L)
  female <- records("females",1132L)
  stopifnot(male$count+female$count==15249L)
  hist <- rbind(male$a,female$a)
  # Rows, not distinct capture patterns, index marked individuals.
  pair <- hist[,-1L]>0 & hist[,-6L]>0
  id <- which(rowSums(pair)>0L)
  i <- max.col(pair,ties.method="first")[id]
  from <- hist[cbind(id,i)]
  to <- hist[cbind(id,i+1L)]
  dist <- metre[cbind(from,to)]
  stopifnot(!anyDuplicated(id),sum(id<=3627)==1666L,length(id)==1765L,
            all(from>0L & to>0L), all((from==to)==(dist==0)),
            sum(dist==0)==1400L, length(unique(from))==12L,
            identical(tabulate(i),c(252L,504L,468L,321L,220L)))
  .pivot_rows("davis_spotted","Ambystoma maculatum",from,2014L+i,dist/1000)
}

# Artificial nest at zero. The signed coordinate in September is relative
# to this nest. The movement column instead starts at the June recapture.
prepare_pivot_masu <- function(cache_dir = .pivot_cache()) {
  path <- .pivot_fetch(cache_dir, "4939015", "data.csv",
      "9db8fe6d0799c88d8f4314b4beeee0fc12a2eaf2e049beebfb46375bd5a02a8e")
  x <- utils::read.csv(path,stringsAsFactors=FALSE)
  yr <- as.integer(sub("^Y","",x$year))
  stopifnot(nrow(x)==352L, !anyNA(x[c("id1","id","ID_Sep")]),
            !anyDuplicated(x$id1), !anyDuplicated(x$id), !anyDuplicated(x$ID_Sep),
            all(yr %in% c(2010,2015,2016)),
            identical(as.integer(table(yr)),c(116L,91L,145L)),
            all(substr(x$ID_Sep,1L,6L)==paste0(yr,"09")),
            all(substr(sub("^nae","",x$id1),1L,6L)==paste0(yr,"06")),
            all(x$Location_Sep - x$Location_June == x$movement),
            all(x$Location_Sep %% 50==0),all(x$Location_June %% 50==0),
            max(x$Location_June)<=50L,max(x$Location_Sep)==700L,
            min(x$Location_Sep)== -1400L,sum(x$Location_Sep==0)==9L)
  origin <- ifelse(yr==2016L,"Bishabetsu","Atsuta")
  .pivot_rows("yamamoto_masu","Oncorhynchus masou",origin,yr,abs(x$Location_Sep)/1000)
}

prepare_pivot_other <- function(cache_dir = .pivot_cache()) {
  rbind(prepare_pivot_spotted(cache_dir),prepare_pivot_masu(cache_dir))
}
