# Read only the supplied Zurich inputs. No observation files or occurrence
# probabilities are passed to TreeMig. See tree_inputs.py for extraction.
cc_tree <- function(raw,work,out) {
  pool <- file.path(raw,"ExampleApplicationsTreeMig","TMEnvironmentExampleAppl")
  files <- c("C/ZH_LU.txt","P/TreePars.txt","E/ZH_withLU.txt")
  stopifnot(all(unname(tools::md5sum(file.path(pool,files)))==c(
    "d9ae2492c2582092339b4a38e6a480aa","ce5a66be93d850d4c5d7bcefba47209a",
    "5b2a1f014d1662996c0c42721e3a0a4d")))
  wd <- file.path(work,"treemig")
  for (d in c("C","P","R","S","E"))
    dir.create(file.path(wd,d),recursive=TRUE,showWarnings=FALSE)
  for (file in files)
    stopifnot(file.copy(file.path(pool,file),file.path(wd,file),overwrite=TRUE))
  platform <- tolower(Sys.info()[["sysname"]])
  exe <- switch(platform,windows="TM.exe",linux="TM_Linux",darwin="TM_Mac")
  binary <- system.file(file.path("extdata/TMTemplate",exe),package="TreeMig",mustWork=TRUE)
  if (platform=="windows")
    stopifnot(unname(tools::md5sum(binary))=="b8a28598f3dbde6e84cff910eae49677")
  stopifnot(file.copy(binary,file.path(wd,exe),overwrite=TRUE))
  run <- function(sim,active,bank=TRUE) {
    ctr <- TreeMig::newConfig(wd)
    ctr$loadConfig("C/ZH_LU.txt")
    set <- function(k,x) ctr$setOption(k,x)
    set("simulationID",sim)
    set("speciesParsFile","TreePars.txt")
    set("startYear",1600)
    set("numYears",426)
    set("reportIntervals",c(5))
    set("stateOutputDist",500)
    set("stateOutputYears",c(2025))
    set("disturbances",FALSE)
    set("mastSeeding",FALSE)
    set("activeSeedDisp",active)
    set("seedBank",bank)
    set("writeNumbers",TRUE)
    set("writeSeeds",TRUE)
    set("writeSpecIngrowth",TRUE)
    status <- TreeMig::runTreeMig(sim,ctr)
    stopifnot(status==0)
    fields <- c("Number","Seeds","Biomass","InGr")
    panel <- list()
    summary <- list()
    ref <- fread(file.path(wd,"E","ZH_withLU.txt"),nrows=531)
    for (f in fields) {
      d <- fread(file.path(wd,"R",sim,paste0(f,".txt")))
      sp <- setdiff(names(d),c("lat","lon","year","all_species"))
      d[,year:=year+1600L]
      stopifnot(length(sp)==30L,all(seq(2000,2025,5)%in%d$year),
                !anyDuplicated(d[,.(lat,lon,year)]))
      d[,x:=(lon+677)*1000]
      d[,y:=(lat+206)*1000]
      stopifnot(nrow(merge(ref[,.(x=lon,y=lat)],d[year==1600,.(x,y)],by=c("x","y")))==531L)
      z <- d[year>=2000]
      m <- as.matrix(z[,..sp])
      stopifnot(all(is.finite(m)),all(m >= 0))
      panel[[f]] <- z
      summary[[f]] <- data.table(scenario=sim,field=f,year=z$year,
                                  total=rowSums(m),positive=rowSums(m>0))[
        ,.(cells=.N,positive_species_cells=sum(positive),sum_index=sum(total)),
        by=.(scenario,field,year)]
    }
    saveRDS(panel,file.path(work,paste0(sim,".rds")))
    rbindlist(summary)
  }
  a <- run("ZHFlow",TRUE)
  # The second setting is passive dispersal, not absence of dispersal.
  b <- run("ZHPassive",FALSE)
  # Post hoc mechanism diagnostic. Keep both original settings above.
  c <- run("ZHNoBank",TRUE,bank=FALSE)
  fwrite(rbind(a,b,c),file.path(out,"treemig-process.csv"))
}
cc_tree(raw,work,out)
