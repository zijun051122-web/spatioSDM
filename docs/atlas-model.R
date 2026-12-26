# Run from the repository root. No post-baseline detections enter either fit.
source("docs/atlas-input.R",encoding="UTF-8")
source("docs/atlas-official.R",encoding="UTF-8")
at_model <- function(a,dir,workers=1L) {
  jobs <- lapply(a$panel,function(g){
    list(occ=g$pos,bg=g$neg,source=g$pos,distances=c(as.list(g$proxy),list(recent=FALSE)))
  })
  th <- proc.time()[3]
  fit <- run_sdm_batch(jobs,a$env,a$paths,a$years[1],method="maxnet",
           fit_args=list(classes="lq",regmult=1),workers=workers)
  sec <- proc.time()[3]-th
  print(c(project=a$project,seconds=sec))
  saveRDS(unname(sec),file.path(dir,a$project,"time.rds"))
  for(id in names(jobs)){
    obj <- fit$species[[id]]
    stopifnot(obj$method=="maxnet",abs(obj$kernel$annual_mean-a$rate[id])<1e-8,
              obj$projections==3L)
    message(id," ",obj$selected," threshold ",obj$threshold)
    obj$runs <- lapply(obj$runs,function(g){
      for(k in c("binary","invadable","suitability"))g[[k]] <- wrap(g[[k]])
      g
    })
    saveRDS(obj,file.path(dir,a$project,paste0(id,"-spatio.rds")))
  }
}
at_spatio <- function(root,id) {
  obj <- readRDS(file.path(root,paste0(id,"-spatio.rds")))
  obj$runs <- lapply(obj$runs,function(g){
    for(k in c("binary","invadable","suitability"))g[[k]] <- unwrap(g[[k]])
    g
  })
  obj
}
at_fit_all <- function(dir){
  for(j in c("france","HubbardBrook","NAAMP_MN")){
    if(!dir.exists(file.path(dir,j)))dir.create(file.path(dir,j))
    at_model(at_load(j,dir),dir)
  }
}
if(sys.nframe()==0L) {
  pkgload::load_all(".",quiet=TRUE)
  at_fit_all(commandArgs(TRUE)[1])
}
