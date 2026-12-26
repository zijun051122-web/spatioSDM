# Run unmodified upstream code in an isolated working directory. Input and
# output file names are fixed by megaSDM. No alteration of the Java model.
at_java <- function() {
  j <- "../R_runtime/jdk-17.0.20.1+1/bin"
  if(!nzchar(Sys.which("java")) && dir.exists(j))
    Sys.setenv(PATH=paste(normalizePath(j),Sys.getenv("PATH"),sep=.Platform$path.sep))
  stopifnot(nzchar(Sys.which("java")),as.character(packageVersion("megaSDM"))=="2.0.0",
    tools::md5sum(system.file("extdata","maxent.jar",package="megaSDM"))=="0c5f7b7c97597bc47c749d8257eeb429")
  ref <- Sys.getenv("ATLAS_MEGA","../reference_packages/megaSDM")
  if(dir.exists(ref))for(n in c("MaxEntModel","MaxEntProj","createTimeMaps","dispersalRate")){
    e <- new.env();source(file.path(ref,"R",paste0(n,".R")),local=e)
    stopifnot(identical(body(e[[n]]),body(getExportedValue("megaSDM",n)),ignore.srcref=TRUE))
  }
}
at_official <- function(a,root) {
  at_java()
  stopifnot(!dir.exists(root),dir.create(root,recursive=TRUE))
  old <- setwd(root);on.exit(setwd(old))
  yr <- a$years;sc <- names(a$paths)
  dirs <- vapply(names(a$env),function(n){
    f <- a$env[[n]]
    dir.create(n)
    for (k in names(f)){
      r <- f[[k]]
      writeRaster(r,file.path(n,paste0(k,".grd")),NAflag=as.numeric(max(values(r),na.rm=TRUE)+1),
                  datatype="FLT4S")
    }
    n
  },character(1))
  dir.create("occ");dir.create("bg")
  species <- names(a$panel)
  stopifnot(all(grepl("^[A-Za-z0-9]+$",species)))
  for(s in species){
    g <- a$panel[[s]]
    write_set <- function(x,dir){
      v <- terra::extract(a$env$base,x)
      stopifnot(all(complete.cases(v)))
      write.csv(data.frame(Species=s,x=x[,1],y=x[,2],v),file.path(dir,paste0(s,".csv")),row.names=FALSE)
    }
    write_set(g$pos,"occ")
    write_set(g$neg,"bg")
  }
  t <- proc.time()[3]
  megaSDM::MaxEntModel(file.path("occ",paste0(species,".csv")),
    file.path("bg",paste0(species,".csv")),"models",ncores=1,nrep=1,alloutputs=FALSE,
    features=c("linear","quadratic"),regularization=1,test_percent=0)
  stopifnot(all(file.exists(file.path("models",species,paste0(species,".lambdas")))))
  megaSDM::MaxEntProj(input="models",time_periods=yr,scenarios=sc,study_dir="base",
    predict_dirs=lapply(a$paths,function(z)unname(dirs[z])),output="native",
    ThreshMethod="Maximum.training.sensitivity.plus.specificity",ncores=1)
  t1 <- proc.time()[3]
  run <- function(dir){
    megaSDM::createTimeMaps(dir,time_periods=yr,scenarios=sc,dispersal=FALSE,ncores=1)
    megaSDM::dispersalRate(dir,data.frame(Species=species,Rate=unname(a$rate)),
      time_periods=yr,scenarios=sc,ncores=1)
    for(s in species)for(p in sc)for(y in yr[-1]){
      expected <- file.path(dir,s,p,paste0(y,"_",p,"_",c("binary","ensembled"),"_dispersalRate.grd"))
      stopifnot(all(file.exists(expected)))
    }
  }
  run("native")
  t2 <- proc.time()[3]
  # A second run with observed starting cells shared by both packages.
  for(s in species) {
    for(p in c("",sc)){
      from <- file.path("native",s,p)
      to <- file.path("matched",s,p)
      dir.create(to,recursive=TRUE)
      files <- list.files(from,pattern="_(binary|ensembled)\\.gr[di]$",full.names=TRUE)
      if(p=="")files <- files[!grepl("_binary\\.",files)]
      stopifnot(length(files)>0,all(file.copy(files,to)))
    }
    z <- a$env$base[[1]]*0
    z[cellFromXY(z,a$panel[[s]]$pos)] <- 1
    writeRaster(z,file.path("matched",s,paste0(yr[1],"_binary.grd")))
  }
  run("matched")
  times <- c(fit_project=t1-t,native_spread=t2-t1,matched_spread=proc.time()[3]-t2)
  saveRDS(unname(times),"seconds.rds")
  print(times)
}
at_read <- function(root,variant,id,scenario,y,type="ensembled",spread=TRUE) {
  suffix <- if(spread)"_dispersalRate"else ""
  rast(file.path(root,variant,id,scenario,paste0(y,"_",scenario,"_",type,suffix,".grd")))
}
at_dispatch <- function(root,workers=4L) {
  root <- normalizePath(root,winslash="/",mustWork=TRUE)
  sets <- c("france","HubbardBrook","NAAMP_MN")
  jobs <- do.call(rbind,lapply(sets,function(id)
    data.frame(project=id,species=names(at_load(id,root)$panel))))
  cl <- parallel::makePSOCKcluster(workers,port=sample(21000:31000,1),
                                   outfile=file.path(root,"official.log"))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,function(wd){
    setwd(wd)
    source("docs/atlas-input.R",encoding="UTF-8")
    source("docs/atlas-official.R",encoding="UTF-8")
    options(warn=1)
    Sys.setenv(JAVA_TOOL_OPTIONS="-XX:ActiveProcessorCount=2")
    TRUE
  },getwd())
  r <- parallel::parLapplyLB(cl,seq_len(nrow(jobs)),function(i,jobs,root) {
    id <- jobs$project[i];s <- jobs$species[i]
    dir <- file.path(root,id,s)
    message("Start ",id," ",s," ",Sys.time())
    a <- at_load(id,root)
    a$panel <- a$panel[s];a$rate <- a$rate[s]
    if(file.exists(file.path(dir,"seconds.rds")))return("complete")
    tryCatch({
      at_official(a,dir)
      message("Done ",id," ",s," ",Sys.time())
      "complete"
    },error=function(e)paste(id,s,conditionMessage(e)))
  },jobs,root,chunk.size=1L)
  print(data.frame(jobs,result=unlist(r)))
  stopifnot(all(unlist(r)=="complete"))
}
