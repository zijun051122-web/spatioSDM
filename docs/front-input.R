source("docs/relay-model.R",encoding="UTF-8")
fr_old <- c(ry_new,ry_old)
fr_split <- function(d,env,years) {
  g <- d
  p <- project(vect(g,geom=c("lon","lat"),crs="EPSG:4326"),crs(env))
  g$cell <- cellFromXY(env,crds(p))
  g <- g[!is.na(g$cell),]
  g$x <- xyFromCell(env,g$cell)[,1]
  base <- g[g$year==years[1],]
  cut <- unname(quantile(base$x[!duplicated(base$cell)],.75,type=1))
  g$east <- g$x>=cut
  g <- g[complete.cases(values(env))[g$cell],]
  list(data=g,cut=cut)
}
fr_prepare <- function(root,d,env,years,cohort,original_cut=NULL) {
  id <- unique(d$project)
  stopifnot(length(id)==1L)
  e <- fr_split(d,env,years)
  if (!is.null(original_cut)) {
    e$cut <- original_cut
    e$data$east <- e$data$x>=original_cut
  }
  g <- e$data
  # Only the western archive is passed to at_panel for source and rate estimation.
  w <- g[!g$east,]
  p <- at_panel(w,env,years)
  for(s in names(p)) {
    z <- g[gsub(" ","",g$species)==s,]
    b <- z[z$year==years[1],]
    b <- b[order(as.character(b$site),method="radix"),]
    b <- b[!duplicated(b$cell),]
    j <- z[z$site%in%b$site & z$year%in%years[-1],]
    j$start <- b$detected[match(j$site,b$site)]
    p[[s]]$test <- j
    h <- w[w$year<=years[1] & gsub(" ","",w$species)==s,c("site","cell","year","detected")]
    stopifnot(!any(h$cell%in%j$cell[j$east]),all(j$x[j$east]>=e$cut),
              all(j$x[!j$east]<e$cut),nrow(h)>0)
    p[[s]]$history <- h
    cat(id,s,nrow(p[[s]]$base),nrow(p[[s]]$pos),nrow(p[[s]]$proxy),
        as.integer(table(factor(j$year,levels=years[-1]),factor(j$east,levels=c(FALSE,TRUE)))),"\n")
  }
  a <- list(years=years,env=list(base=env),panel=p,project=id,cut=e$cut,cohort=cohort,
            rate=sapply(p,function(x)mean(x$proxy$distance)),
            paths=list(static=setNames(rep("base",2),years[-1])))
  at_save(a,root)
  invisible(a)
}
fr_previous <- function(root,relay,ids=fr_old) {
  for(id in ids){
    a <- at_load(id,ry_root(id,relay))
    d <- readRDS(file.path(relay,paste0(id,"-panel.rds")))
    fr_prepare(root,d,a$env$base,a$years,if(id%in%ry_old)"atlas"else "relay")
  }
}

source("docs/front-biotime.R",encoding="UTF-8")
fr_new_env <- function(d,row) {
  g <- at_grid(d,row$base,row$km*1000)
  # Land-climate proxies at the coast, never individual ocean measurements.
  w <- project(at_world(),g,method="bilinear")
  xy <- xyFromCell(g,seq_len(ncell(g)))
  v <- values(w)
  good <- complete.cases(v)
  if(any(!good)&&any(good)){
    near <- FNN::get.knnx(xy[good,,drop=FALSE],xy[!good,,drop=FALSE],k=1L)$nn.index[,1]
    v[!good,] <- v[which(good)[near],]
  }
  v <- v[,apply(v,2,function(z)all(is.finite(z))&&diff(range(z))>1e-5),drop=FALSE]
  # Geographic gradients are available identically in both models.
  v <- cbind(v,easting=xy[,1]/1000,northing=xy[,2]/1000)
  out <- setValues(rast(g,nlyrs=ncol(v)),v)
  names(out) <- colnames(v)
  out
}
fr_current <- function(root,d,row) {
  y <- row$base+(0:2)*row$dt
  env <- fr_new_env(d,row)
  fr_prepare(root,d,env,y,"fresh")
}
fr_ids <- setdiff(fr_plan$project,c("Cascade","Islands"))
fr_bio <- function(root,relay,ids=fr_ids) {
  raw <- fr_raw(relay)
  for(id in ids) {
    r <- fr_plan[fr_plan$project==id,]
    d <- fr_assembly(raw[raw$STUDY_ID==r$study,],r)
    fr_current(root,d,r)
  }
}
