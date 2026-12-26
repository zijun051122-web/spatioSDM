# Catalano et al., Molecular Ecology, https://doi.org/10.1111/mec.15732
# Source file fixed to a public repository commit. The original script
# code/process_colony_dyad_2.0.R takes the first row per offspring for distances.
prepare_new_fish <- function(average_parents = FALSE,
                             cache = file.path(dirname(tempdir()), "spatioSDM-new-fish")) {
  if (!dir.exists(cache)) dir.create(cache, recursive = TRUE)
  name <- "parentage_results_allyears.csv"
  check <- "ea7c21ca1230cd22d9e3cd8499623e50"
  file <- file.path(cache,name)
  if (!file.exists(file)) {
    temp <- tempfile(tmpdir=cache)
    on.exit(unlink(temp))
    url <- paste0("https://raw.githubusercontent.com/pinskylab/DispersalVariation/",
                  "11ec77157e33b371766734c3b4dcce805d37b42e/data/", name)
    urls <- c(url, paste0("https://cdn.jsdelivr.net/gh/pinskylab/DispersalVariation@",
                "11ec77157e33b371766734c3b4dcce805d37b42e/data/",name),
              paste0("https://raw.githubusercontent.com/pinskylab/DispersalVariation/master/data/",name))
    for (u in urls) {
      try(suppressWarnings(utils::download.file(u,temp,mode="wb",quiet=TRUE)),silent=TRUE)
      if (file.exists(temp) && tools::md5sum(temp)==check) break
    }
    if (!file.exists(temp) || tools::md5sum(temp)!=check) {
      if (!requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite for the fallback.")
      url <- paste0("https://api.github.com/repos/pinskylab/DispersalVariation/git/blobs/",
                    "ea784d8f3acc8abb79b4d49bb10306993af4a45f")
      utils::download.file(url,temp,mode="wb",quiet=TRUE,headers=c("User-Agent"="spatioSDM-data"))
      blob <- jsonlite::fromJSON(temp)
      writeBin(jsonlite::base64_dec(blob$content), temp)
    }
    stopifnot(tools::md5sum(temp)==check, file.copy(temp,file))
  }
  stopifnot(tools::md5sum(file)==check)
  d <- read.csv(file)
  rad <- pi/180
  h <- sin((d$offs_lat-d$par_lat)*rad/2)^2+cos(d$offs_lat*rad)*cos(d$par_lat*rad)*
       sin((d$offs_lon-d$par_lon)*rad/2)^2
  stopifnot(nrow(d)==86, !anyNA(d$offs_fish_indiv), all(d$dist_par_km>=0),
            max(abs(d$dist_par_km-12742*asin(sqrt(h))))<1e-5,
            all(tapply(d$year,d$offs_fish_indiv,function(y) length(unique(y)))==1))
  if (average_parents) d$dist_par_km <- ave(d$dist_par_km,d$offs_fish_indiv)
  d <- d[!duplicated(d$offs_fish_indiv),]
  stopifnot(nrow(d)==62, length(unique(d$year))==7)
  data.frame(dataset="clarkii", series="Amphiprion clarkii",
             group=as.character(d$year), distance=d$dist_par_km)
}
