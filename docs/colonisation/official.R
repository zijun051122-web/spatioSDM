# NEON comparison. In each fitted panel the same 2016--2022 plot histories
# and coordinates are available; only the 2023/24 scoring function sees truth.
cc_grid <- function(a) {
  xy <- a$xy
  center <- attr(xy,"center")
  stopifnot(length(center)==2)
  offset <- apply(xy,2,min)
  shifted <- sweep(xy,2,offset)
  span <- max(shifted)
  for (side in 7:100) {
    step <- span/side
    grid <- round(shifted/step)
    if (!anyDuplicated(as.data.frame(grid))) break
  }
  stopifnot(!anyDuplicated(as.data.frame(grid)))
  a$xy <- grid
  z <- cc_prepare(a)
  z$origin <- center+offset/(111.195*c(cos(center[2]*pi/180),1))
  z$km <- step
  z$width <- side+1L
  z$cell <- as.integer(1+grid[,1]+(side-grid[,2])*(side+1L))
  z$history <- cc_static(z)$history
  z
}

cc_adjacency <- function(z) {
  d <- as.matrix(stats::dist(z$a$xy))
  diag(d) <- Inf
  adj <- 1L*(d<=z$scale)
  # Add the nearest edge for isolated patches, always in both directions.
  for (i in which(rowSums(adj)==0)) adj[i,which.min(d[i,])] <- 1L
  pmax(adj,t(adj))
}

cc_drmr <- function(z, seed, warmup=700, samples=700, delta=.98) {
  a <- z$a
  n <- nrow(a$hits)
  y <- a$count
  y[which(a$hits==0)] <- 0
  stopifnot(all(is.na(y)==is.na(a$hits)))
  # A historical smooth is an empirical training covariate, calculated once
  # and frozen. Original masked sites have no count in any training year.
  cov <- qlogis(pmin(.99,pmax(.01,z$history$p[,1])))
  frame <- function(times) {
    t <- expand.grid(site=seq_len(n),year=times,KEEP.OUT.ATTRS=FALSE)
    t$habitat <- cov[t$site]
    t
  }
  dat <- frame(a$times)
  dat$y <- as.vector(y)
  fut <- frame(max(a$times)+seq_len(max(a$steps)))
  fit <- drmr::fit_drm(dat,"y","year","site",family="gamma",
    formula_rec=~habitat,formula_zero=~habitat,seed=seed,
    n_ages=2,areas=rep(1,n),adj_mat=cc_adjacency(z),
    .toggles=list(movement=1,rec_dd="bh"),algorithm="nuts",
    algo_args=list(chains=4,parallel_chains=1,iter_warmup=warmup,
                   iter_sampling=samples,adapt_delta=delta,max_treedepth=13))
  stopifnot(fit$data$movement==1, sum(fit$data$y==-99)==sum(is.na(y)))
  dg <- fit$stanfit$diagnostic_summary()
  st <- fit$stanfit$summary()
  valid <- is.finite(st$rhat) & st$sd>0 & is.finite(st$ess_bulk)
  check <- data.frame(divergences=sum(dg$num_divergent),depth=sum(dg$num_max_treedepth),
                      ebfmi=min(dg$ebfmi),rhat=max(st$rhat[valid]),
                      bulk=min(st$ess_bulk[valid]),tail=min(st$ess_tail[valid]),
                      missing_diagnostic=sum(!valid & st$sd>0),samples=samples,delta=delta)
  check$reliable <- with(check, divergences==0 & depth==0 & ebfmi>=.3 &
                          rhat<=1.01 & bulk>=400 & tail>=400 & missing_diagnostic==0)
  project <- function(type,seed) {
    u <- predict(fit,newdata=fut,type=type,seed=seed,cores=1)
    draws <- u$gq$draws(variables="y_proj",format="matrix")
    index <- cbind(as.integer(as.character(u$spt$site)),u$spt$year-max(a$times))
    stopifnot(!anyDuplicated(as.data.frame(index)), nrow(index)==ncol(draws),
              nrow(draws)==4*samples,all(is.finite(draws)),all(draws>=0))
    point <- matrix(NA_real_,n,max(a$steps))
    point[index] <- if(type=="expected") colMeans(draws) else colMeans(draws>0)
    point[,a$steps,drop=FALSE]
  }
  q <- project("predictive",seed+1L)
  m <- project("expected",seed+2L)
  list(prediction=cc_bundle(q,m),check=check)
}

cc_geohabnet <- function(z) {
  n <- z$width
  # Pixel centres rounded to exactly five decimals, as in geohabnet's
  # geodesic distance routine. Unobserved interstitial pixels are not nodes.
  delta <- round(z$km/(111.195*c(cos(z$origin[2]*pi/180),1)),5)
  origin <- round(z$origin,5)-delta/2
  stopifnot(all(delta>0))
  r <- terra::rast(nrows=n,ncols=n,xmin=origin[1],xmax=origin[1]+n*delta[1],
                   ymin=origin[2],ymax=origin[2]+n*delta[2],crs="EPSG:4326")
  val <- rep(NA_real_,n*n)
  val[z$cell] <- z$history$p[,1]
  terra::values(r) <- val
  # distGeo is divided by the length of one equatorial degree by sean().
  gamma <- 111.31949/(z$km*z$scale)
  model <- geohabnet::sean(r,global=FALSE,res=1,agg_methods="mean",
    neg_exp=geohabnet::neg_expo(NULL,gammas=gamma,mets="NODE_STRENGTH",
                               we=100,linkcutoff=-1),
    inv_pl=geohabnet::inv_powerlaw(NULL,betas=1,mets="NODE_STRENGTH",
                                  we=100,linkcutoff=-1))
  extract <- function(m) {
    index <- terra::values(terra::unwrap(m@index),mat=FALSE)[z$cell]
    stopifnot(length(index)==length(z$cell), all(is.finite(index)),max(index)>0)
    index
  }
  X <- vapply(model$rasters,extract,numeric(length(z$cell)))
  stopifnot(ncol(X)==2)
  # 'sean' estimates connectivity, not detection probabilities. The ridge
  # calibration and time extension below are explicit comparator adapters.
  h <- patch_habitat(z$a$hits,z$a$visits,covariates=X)$habitat
  p <- (rowSums(z$a$hits,na.rm=TRUE)+2*h)/(rowSums(z$a$visits)+2)
  p <- matrix(p,length(p),length(z$a$steps))
  mean_count <- mean(z$a$count,na.rm=TRUE)
  out <- list(geo_calibrated=cc_bundle(p,p*mean_count))
  for (m in model$rasters) {
    key <- if (is.finite(m@gamma)) "geo_exp_patch" else "geo_power_patch"
    # Matrix rows correspond to the retained cells in raster order.
    idx <- match(z$cell,sort(z$cell))
    w <- m@amatrix[idx,idx]
    stopifnot(nrow(m@amatrix)==length(idx))
    diag(w) <- 0
    net <- patch_network(links=w,donors=z$donors)
    out[[key]] <- cc_path(cc_fit(z,network=net),z)
  }
  out
}

cc_mrangr <- function(zs, seed, reps=128, interaction=0) {
  stopifnot(length(zs)==2L,identical(zs[[1]]$cell,zs[[2]]$cell))
  set.seed(seed)
  z <- zs[[1]]
  n <- z$width
  steps <- z$a$steps
  r <- terra::rast(nrows=n,ncols=n,nlyrs=2L,xmin=0,xmax=n,ymin=0,ymax=n,crs="local")
  names(r) <- c("taxon1","taxon2")
  xy <- sweep(terra::xyFromCell(r,seq_len(n*n)),2,c(.5,.5))
  stopifnot(max(abs(xy[z$cell,]-z$a$xy))<1e-8)
  # Interstitial pixels get a prior from the same training plots only.
  d <- sqrt(outer(xy[,1],z$a$xy[,1],"-")^2+outer(xy[,2],z$a$xy[,2],"-")^2)
  w <- exp(-d[,z$donors,drop=FALSE]/z$scale)
  mean_map <- vapply(zs,function(q) {
    v <- q$history$m[,1]
    fit <- (mean(v[q$donors])+drop(w %*% v[q$donors]))/(1+rowSums(w))
    fit[q$cell] <- v
    fit
  },numeric(n*n))
  capacity <- terra::setValues(r,pmax(mean_map,1))
  start <- vapply(zs,function(q) {
    t <- ncol(q$a$hits)
    ifelse(q$a$hits[,t]>0,q$a$count[,t],0)
  },numeric(length(z$cell)))
  coeff <- matrix(c(NA_real_,interaction,interaction,NA_real_),2)
  sum_n <- sum_p <- array(0,c(nrow(start),length(steps),2L))
  dlist <- NULL
  for (i in seq_len(reps)) {
    v <- matrix(rpois(length(mean_map),mean_map),ncol=2)
    v[z$cell[z$donors],] <- start[z$donors,]
    sim <- mrangr::initialise_com(n1_map=terra::setValues(r,v),K_map=capacity,
             r=.5,a=coeff,kernel_fun="rexp",rate=1/z$scale,max_dist=ceiling(5*z$scale),
             dlist=dlist,progress_bar=FALSE,quiet=TRUE)
    if (is.null(dlist)) dlist <- sim$dlist
    m <- mrangr::sim_com(sim,time=1L+max(steps))$N_map
    for (j in 1:2) {
      stopifnot(all(as.numeric(t(m[,,1,j]))==v[,j]))
      for (h in seq_along(steps)) {
        if (dim(m)[3]<1+steps[h]) next # joint extinction stops sim_com
        number <- as.numeric(t(m[,,1+steps[h],j]))[z$cell]
        sum_n[,h,j] <- sum_n[,h,j]+number
        sum_p[,h,j] <- sum_p[,h,j]+(number>0)
      }
    }
  }
  lapply(1:2,function(j)cc_bundle(sum_p[,,j]/reps,sum_n[,,j]/reps))
}
# An explicitly parameterised mechanistic scenario, separate from the
# observation filter. Initialise unsurveyed plots with their training prior.
cc_community <- function(zs, interaction=.1, mode="pressure", dormancy=.5) {
  z <- zs[[1]]
  capacity <- do.call(cbind,lapply(zs,function(q) pmax(1,q$history$m[,1])))
  adults <- do.call(cbind,lapply(zs,function(q) {
    b <- ncol(q$a$hits)
    y <- ifelse(q$a$hits[,b]>0,q$a$count[,b],0)
    ifelse(q$donors,y,q$history$m[,1])
  }))
  H <- do.call(cbind,lapply(zs,function(q) q$H))
  # The same 2x2 interaction coefficients across all stations.
  a <- matrix(c(1,interaction,interaction,1),2)
  sim <- project_patch_community(z$net,adults,2,habitat=H,competition=a,
    capacity=capacity,external=capacity,juveniles=.5*capacity*H,mode=mode,dormancy=dormancy)
  lapply(1:2,function(j) {
    m <- sim$adults[,j,]+sim$juveniles[,j,]
    cc_bundle(-expm1(-m),m)
  })
}

cc_official <- function(cases, out, branch=c("drmr","mrangr","geo"), ids=NULL,
                        gridded=TRUE) {
  branch <- match.arg(branch)
  if (!gridded && branch!="drmr") stop("Only drmr can use original points here.")
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  if (is.null(ids)) ids <- if(branch=="mrangr") seq(1L,length(cases),2L) else seq_along(cases)
  for (i in ids) {
    path <- file.path(out,sprintf("%s_%03d.rds",branch,i))
    if (file.exists(path)) next
    message(Sys.time()," ",branch," ",i," ",cases[[i]]$key$project," ",cases[[i]]$taxon)
    keys <- if (branch=="mrangr") c(i,i+1L) else i
    zs <- lapply(cases[keys],function(x){
      if (gridded) return(cc_grid(x$train))
      z <- cc_prepare(x$train)
      z$history <- cc_static(z)$history
      z
    })
    seed <- 410000L+100L*i
    set.seed(seed)
    diagnostics <- NULL
    timing <- system.time(pred <- switch(branch,
      drmr={
        fit <- cc_drmr(zs[[1]],seed)
        diagnostics <- fit$check
        # A single diagnostic-only escalation. Never choose a run by test fit.
        if (!isTRUE(fit$check$reliable)) {
          fit <- cc_drmr(zs[[1]],seed+10L,warmup=1200,samples=1200,delta=.995)
          diagnostics <- rbind(diagnostics,fit$check)
        }
        list(list(drmr=fit$prediction))
      },
      mrangr={
        solo <- cc_mrangr(zs,seed,reps=128)
        mix <- cc_mrangr(zs,seed,reps=128,interaction=-.1)
        stages <- cc_community(zs)
        control <- cc_community(zs,interaction=0)
        lapply(1:2,function(j)list(mrangr=solo[[j]],mrangr_competition=mix[[j]],
                                   stages=stages[[j]],stages_no_competition=control[[j]]))
      },
      geo=list(cc_geohabnet(zs[[1]]))
    ))
    result <- list(pred=pred,diagnostics=diagnostics,keys=keys,seed=seed,
                   elapsed=unname(timing["elapsed"]),
                   identity=lapply(cases[keys],cc_identity))
    tmp <- tempfile(tmpdir=out)
    saveRDS(result,tmp)
    stopifnot(file.rename(tmp,path))
    gc(FALSE)
  }
}

cc_load_official <- function(cases,out,branches=c("drmr","mrangr","geo")) {
  preds <- vector("list",length(cases))
  audit <- list()
  for (branch in branches) {
    ids <- if(branch=="mrangr") seq(1L,length(cases),2L) else seq_along(cases)
    for (i in ids) {
      result <- readRDS(file.path(out,sprintf("%s_%03d.rds",branch,i)))
      stopifnot(identical(lapply(cases[result$keys],cc_identity),result$identity))
      for (j in seq_along(result$keys)) {
        k <- result$keys[j]
        preds[[k]] <- c(preds[[k]],result$pred[[j]])
      }
      row <- data.frame(cc_identity(cases[[i]]),branch=branch,elapsed=result$elapsed,
                        seed=result$seed)
      if (!is.null(result$diagnostics)) {
        n <- nrow(result$diagnostics)
        row <- cbind(row[rep(1,n),],attempt=seq_len(n),retained=seq_len(n)==n,
                     result$diagnostics)
      }
      audit[[length(audit)+1L]] <- row
    }
  }
  list(pred=preds,audit=data.table::rbindlist(audit,fill=TRUE))
}
