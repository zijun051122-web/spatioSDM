# Only history through the origin and the public baseline suitability enter.
# In an unsurveyed region, the denominator is ALL paired station surveys.
# With known baseline negatives, restrict the denominator to negative starts.
#' Rank new detections using historical survey pairs
#' @export
survey_turnover <- function(suitability, year, lag, history, rate_km, cells,
                            unknown = TRUE) {
  H <- suitability
  if (!is.logical(unknown) || length(unknown)!=1L || is.na(unknown))
    stop("unknown must be TRUE or FALSE.")
  if (!.positive_scalar(rate_km)) stop("Supply a positive rate_km.")
  lag <- .range_count(lag, "lag")
  xy <- .range_grid(H)
  h <- .range_archive(history,year,nrow(xy))
  h <- h[!duplicated(h[c("year","cell")]),]
  b <- h[h$year==year,]
  h <- h[h$site%in%b$site,]
  if (!is.numeric(cells) || !length(cells) || !is.null(dim(cells)) ||
      any(!is.finite(cells)) || any(cells<1 | cells!=floor(cells) | cells>nrow(xy)))
    stop("Supply valid target cells.")
  if (if (unknown) any(cells%in%history$cell) else !all(cells%in%b$cell))
    stop("Use hidden sites or baseline stations in separate calls.")
  if (terra::nlyr(H)!=1L) stop("Supply a single baseline suitability layer.")
  v <- terra::values(H,mat=FALSE)
  selected <- v[c(cells,b$cell)]
  if (any(!is.finite(selected)) || any(selected<0 | selected>1))
    stop("Require finite suitability in [0, 1] at stations and targets.")
  key <- paste(h$site,h$year)
  yrs <- sort(unique(h$year))
  lags <- sort(unique(as.numeric(unlist(lapply(yrs, function(y) y-yrs[yrs<y])))))
  use <- integer()
  for (dt in lags[order(abs(lags-lag),lags)]) {
    j <- match(paste(h$site,h$year+dt),key)
    use <- which(!is.na(j) & (unknown | h$detected==0))
    if(length(use))break
  }
  if (!length(use)) return(list(lag=NA_integer_,pairs=0L,sources=0L,
                dual=rep(.5,length(cells)),window=rep(.5,length(cells))))
  paired <- h[use,]
  gain <- as.integer(paired$detected==0 & h$detected[j[use]]==1)
  src <- unique(paired$cell)
  id <- match(paired$cell,src)
  n <- tabulate(id,length(src))
  y <- tabulate(id[gain==1],length(src))
  prior <- (sum(y)+.5)/(sum(n)+1)
  # A long series refines a site's proportion but gets one spatial vote.
  ratio <- y/n
  near <- match(cells,src,nomatch=length(src)+1L)
  score <- matrix(NA_real_,length(cells),2)
  block <- max(1L,min(256L,floor(1e6/length(src))))
  for (first in seq(1L,length(cells),by=block)) {
    k <- first:min(first+block-1L,length(cells))
    i <- cells[k]
    d <- sqrt(outer(xy[i,1],xy[src,1],"-")^2+outer(xy[i,2],xy[src,2],"-")^2)
    d[d==0] <- Inf
    x <- d*(1+2*abs(outer(v[i],v[src],"-")))/(rate_km*lag)
    score[k,] <- vapply(c("dual","window"),function(shape){
      w <- .survey_tail(x,shape,lag)
      local <- (prior+as.numeric(w%*%ratio))/(1+rowSums(w))
      (c(y,0)[near[k]]+2*local)/(c(n,0)[near[k]]+2)
    },numeric(length(k)))
  }
  stopifnot(all(is.finite(score)),all(score>=0 & score<=1))
  list(lag=dt,pairs=sum(n),sources=length(n),dual=score[,1],window=score[,2])
}
