source("docs/relay-input.R",encoding="UTF-8")
source("docs/relay-biotime.R",encoding="UTF-8")
ry_old <- c("france","HubbardBrook","NAAMP_MN")
ry_new <- c("CzechJPSP","BBS_CO","UKBBS","FinnWBC","Austria",ry_bt_plan$project)
ry_root <- function(id,root) if(id%in%ry_old)at_cache() else root
ry_history <- function(d,a,s){
  h <- d[gsub(" ","",d$species)==s & d$year<=a$years[1],]
  sites <- unique(h[c("site","lon","lat")])
  pts <- project(vect(sites,geom=c("lon","lat"),crs="EPSG:4326"),crs(a$env$base))
  sites$cell <- cellFromXY(a$env$base,crds(pts))
  h$cell <- sites$cell[match(h$site,sites$site)]
  keep <- complete.cases(values(a$env$base))
  h[!is.na(h$cell) & keep[h$cell],c("site","year","cell","detected")]
}
ry_model <- function(id,root){
  a <- at_load(id,ry_root(id,root))
  d <- readRDS(file.path(root,paste0(id,"-panel.rds")))
  jobs <- lapply(names(a$panel),function(s){
    g <- a$panel[[s]]
    h <- ry_history(d,a,s)
    list(occ=g$pos,bg=g$neg,source=g$pos,history=h)
  })
  names(jobs) <- names(a$panel)
  cat(id,format(Sys.time()),"fitting\n")
  fit <- run_sdm_batch(jobs,a$env,a$paths,a$years[1],method="maxnet",
           fit_args=list(classes="lq",regmult=1),workers=1L)
  for(s in names(jobs)){
    obj <- fit$species[[s]]
    stopifnot(obj$method=="maxnet",abs(obj$kernel$annual_mean-a$rate[s])<1e-7,
              obj$projections==3L)
    sel <- obj$selection
    cat(id,s,sel$selected,round(sel$weight,4),"rho",round(sel$state$rho,4),
        "origins",length(unique(sel$folds$origin)),"skipped",length(sel$skipped),"\n")
    obj$runs <- lapply(obj$runs,function(g){
      for(k in c("binary","invadable","suitability"))g[[k]] <- wrap(g[[k]])
      g
    })
    saveRDS(obj,file.path(root,id,paste0(s,"-spatio.rds")))
  }
  invisible(TRUE)
}
ry_old_inputs <- function(root) {
  old <- at_inputs()
  for(id in names(old)){
    dir.create(file.path(root,id),showWarnings=FALSE)
    saveRDS(old[[id]]$d,file.path(root,paste0(id,"-panel.rds")))
  }
}
if(sys.nframe()==0L){
  pkgload::load_all(".",quiet=TRUE)
  arg <- commandArgs(TRUE)
  root <- arg[1]
  ids <- if(length(arg)>1L)arg[-1] else c(ry_old,ry_new)
  if(any(ids%in%ry_old))ry_old_inputs(root)
  for(id in ids)ry_model(id,root)
}
