# Post-hoc paired diagnostics for the original population folds.
# No outcome-dependent choices are returned to any fitted model.
source("docs/population-evaluation.R",encoding="UTF-8")
source("docs/transfer-radial.R",encoding="UTF-8")
source("R/observed_kernel.R",encoding="UTF-8")

risk_models <- function(d,t=1,g=NULL,year=NULL,recent=FALSE,power=1) {
  f <- function(v,s) .fit_transfer(d,t,g,year,recent,power,v,s)
  a <- list(V=f(TRUE,TRUE),F=f(FALSE,TRUE),V0=f(TRUE,FALSE),F0=f(FALSE,FALSE))
  for(m in a) {
    keys <- c("shape","power","positive","zero")
    stopifnot(identical(m$annual_mean,a$V$annual_mean),
              identical(m$parameters[keys],a$V$parameters[keys]))
  }
  a
}
risk_weight <- function(fit,a) {
  fit$parameters$share <- a
  fit
}
risk_info <- function(fit) {
  row <- fit$fit$cv[fit$fit$selected,]
  a <- fit$parameters$share
  lam <- fit$fit$penalty
  fallback <- fit$fit$groups<2L || row$separation<=0
  u <- if(fallback) 0 else min(1,max(0,row$alignment/row$separation))
  floor <- if(fallback) .5 else .5*lam/(1+lam)
  b <- u/(1+lam)
  stopifnot(abs(b+floor-a)<1e-12)
  list(a=a,b=b,u=u,floor=floor,lam=lam,fallback=fallback,
       inner=if(fallback) NA_real_ else row$alignment/row$separation)
}

# Threshold bands in multiples of the predicted positive mean m/p.
# M(q)=integral_0^q S and H(q)=integral_0^q S^2 on the m scale.
# Integrate E[(S-1{Y>x})^2] separately in each band, including the tail.
risk_bands <- function(f,y,m) {
  f$annual_mean <- m
  q <- c(0,.25,.5,1,1.5,2,3,Inf)/f$parameters$positive
  r <- .observed_base(f,1)
  loss <- m*vapply(q,function(b) {
    ym <- pmin(b,y/m)
    r$H(b)-2*mean(r$M(ym))+mean(ym)
  },numeric(1))
  out <- diff(loss)
  stopifnot(min(out)>-1e-8*m,
            abs(sum(out)-mean(transfer_score(f,y,1)[,"transfer"]))<1e-9*m)
  out
}

# Gain is Gamma minus model CRPS. At a fixed shape Q(a)=a*A-a^2*C.
# A and C are obtained independently of any nonzero fitted share.
risk_curve <- function(f,y,m) {
  par <- f$parameters
  a <- par$share
  k <- par$shape
  p <- par$positive
  z <- y*p/m
  M <- .speed_integral(z,k,1)
  U <- .transfer_piece(z,par$local,TRUE)
  gg <- .transfer_gc(k)
  C <- m*p*(gg+par$local$c0-2*par$cross)
  A <- 2*m*(mean(U-M)+p*(gg-par$cross))
  G <- mean(y)+m*(p*gg-2*mean(M))
  stopifnot(C>=-1e-9*m)
  C <- max(0,C)
  Q <- function(w) w*(A-w*C)
  best <- if(C>0) min(1,max(0,A/(2*C))) else 0
  list(A=A,C=C,G=G,Q=Q,best=best,gain=Q(a))
}
risk_pair <- function(fits,y,t=1) {
  v <- fits$V
  f <- fits$F
  m <- v$annual_mean*t^v$parameters$power
  a <- risk_info(v)
  b <- risk_info(f)
  V <- risk_curve(v,y,m)
  F <- risk_curve(f,y,m)
  q <- V$gain
  h <- F$gain
  v0 <- risk_curve(fits$V0,y,m)$gain
  f0 <- risk_curve(fits$F0,y,m)$gain
  shape <- (V$Q(a$a)-F$Q(a$a)+V$Q(b$a)-F$Q(b$a))/2
  weight <- (V$Q(a$a)-V$Q(b$a)+F$Q(a$a)-F$Q(b$a))/2
  stopifnot(abs(shape+weight-(q-h))<1e-9*m)
  matched <- if(mean(y)>0) risk_curve(v,y,mean(y)) else NULL
  G <- risk_bands(risk_weight(v,0),y,m)
  L <- risk_bands(v,y,m)
  U <- risk_bands(f,y,m)
  P <- risk_bands(risk_weight(v,1),y,m)
  cost <- a$a*(G-P-(G-L)/a$a)/(a$a-1)
  # (G-L) = a*(G-P) + a*(1-a)*C; cost=a^2*C.
  cost <- a$a*cost
  stopifnot(abs(sum(G)-V$G)<1e-8*m,abs(sum(G-L)-q)<1e-8*m,
            abs(sum(U-L)-q+h)<1e-8*m,abs(sum(cost)-a$a^2*V$C)<1e-8*m,
            min(cost)>-1e-8*m)
  bands <- data.frame(band=c("0-.25",".25-.5",".5-1","1-1.5","1.5-2","2-3","3-inf"),
                     gamma=G,new=L,fixed=U,gain=G-L,vs_fixed=U-L,
                     alignment=G-L+cost,cost=cost)
  # Additional signed area contrasts. On a finite band divide by its width
  # to recover average changes in predicted and observed exceedance probability.
  actual <- v
  actual$annual_mean <- m
  gamma <- risk_weight(actual,0)
  qgrid <- c(0,.25,.5,1,1.5,2,3,Inf)/v$parameters$positive
  mg <- .observed_base(gamma,1)$M(qgrid)
  mn <- .observed_base(actual,1)$M(qgrid)
  ef <- vapply(qgrid,function(z) mean(pmin(z,y/m)),numeric(1))
  bands$area_shift <- m*diff(mn-mg)
  bands$area_residual <- m*diff(ef-mg)
  bands$span <- m*diff(qgrid)
  stopifnot(abs(sum(bands$area_shift))<1e-10*m,
            abs(sum(bands$area_residual)-mean(y)+m)<1e-10*m)
  z <- data.frame(test=length(y),train=v$fit$n,groups=v$fit$groups,
    projected=m,observed=mean(y),positive=v$parameters$positive,
    power_fit=v$parameters$power,shape=v$parameters$shape,
    width=v$parameters$bandwidth,fixed_width=f$parameters$bandwidth,
    width_min=min(v$parameters$relative_width),width_max=max(v$parameters$relative_width),
    lambda=a$lam,share=a$a,uniform_share=b$a,inner_ratio=a$inner,inner_clipped=a$u,
    fallback=a$fallback,floor=a$floor,no_floor_share=a$b,floor_only=(a$b==0),
    gamma=V$G,new=V$G-q,fixed=V$G-h,old_penalty=V$G-v0,transfer=V$G-f0,
    gain=q,fixed_gain=h,vs_fixed=q-h,by_width=shape,by_weight=weight,
    old_gain=v0,transfer_gain=f0,no_floor_gain=V$Q(a$b),
    floor_effect=q-V$Q(a$b),reselection=V$Q(a$b)-v0,
    uniform_floor=h-F$Q(b$b),alignment=a$a*V$A,cost=a$a^2*V$C,
    adverse=V$A<=0,overshoot=V$A>0 && q<0,oracle_share=V$best,
    oracle_gain=V$Q(V$best),oracle_fixed=F$Q(F$best),
    matched_gamma=if(is.null(matched)) NA_real_ else matched$G,
    matched_gain=if(is.null(matched)) NA_real_ else matched$gain,
    matched_align=if(is.null(matched)) NA_real_ else a$a*matched$A)
  list(row=z,bands=bands)
}

risk_metrics <- c("gain","fixed_gain","vs_fixed","by_width","by_weight","old_gain",
  "transfer_gain","no_floor_gain","floor_effect","reselection","uniform_floor",
  "alignment","cost","oracle_gain","oracle_fixed","matched_gain","matched_align")
risk_rbind <- function(x) do.call(rbind,x)
risk_parts <- function(x,key) split(x,combo(x,key))
risk_collect <- function(x) {
  lapply(c("row","bands"),function(field) risk_rbind(lapply(x,"[[",field)))
}
risk_add <- function(obj,meta) {
  rownames(meta) <- NULL
  list(row=cbind(meta,obj$row),bands=cbind(meta,test=obj$row$test,obj$bands))
}

risk_direct <- function() {
  d <- rbind(prepare_population_animal(),prepare_population_plant())
  records <- risk_parts(d,c("dataset","series"))
  pairs <- risk_collect(do.call(c,lapply(records,function(z) {
    g <- sort(unique(z$group),method="radix")
    fold <- 1+(match(z$group,g)-1)%%min(5L,length(g))
    lapply(seq_len(max(fold)),function(i) {
      x <- z[fold!=i,]
      u <- z[fold==i,]
      stopifnot(!any(x$group%in%u$group))
      risk_add(risk_pair(risk_models(x$distance,g=x$group),u$distance),
               data.frame(dataset=z$dataset[1],series=z$series[1],fold=i))
    })
  })))
  z <- pairs[[1]]
  b <- pairs[[2]]
  ref <- subset(read.csv("docs/population-folds.csv"),panel=="new"&mode=="group")
  for(mod in c("new","gamma","fixed_width","old_penalty","transfer")) {
    a <- merge(z,ref[ref$model==mod,c("dataset","series","fold","crps")],
               by=c("dataset","series","fold"))
    nm <- if(mod=="fixed_width") "fixed" else mod
    stopifnot(nrow(a)==74L,max(abs(a[[nm]]/a$crps-1))<1e-8)
  }
  stopifnot(sum(z$test)==2931L,!anyNA(z$matched_gain))
  # The original denominator is total test Gamma loss WITHIN each series.
  series <- risk_rbind(lapply(risk_parts(z,c("dataset","series")),function(r) {
    scaled <- vapply(r[risk_metrics],function(x) sum(r$test*x)/sum(r$test*r$gamma),numeric(1))
    cbind(r[1,c("dataset","series")],as.data.frame(as.list(scaled)))
  }))
  sources <- aggregate(series[risk_metrics],series["dataset"],mean)
  src <- subset(read.csv("docs/population-sources.csv"),panel=="new"&mode=="group"&model=="gamma")
  check <- merge(sources,src[c("dataset","gain")],by="dataset")
  stopifnot(nrow(check)==10,max(abs(check$gain.x-check$gain.y))<1e-10)
  s <- interaction(z$dataset,z$series,drop=TRUE)
  denom <- ave(z$test*z$gamma,s,FUN=sum)
  ns <- table(series$dataset)
  z$factor <- z$test/denom/as.numeric(ns[z$dataset])/10
  b <- merge(b,z[c("dataset","series","fold","factor")],by=c("dataset","series","fold"))
  stopifnot(max(abs(colSums(z[risk_metrics]*z$factor)-colMeans(sources[risk_metrics])))<1e-10,
            abs(sum(b$gain*b$factor)-mean(sources$gain))<1e-10)
  fields <- c("gain","fixed_gain","vs_fixed","by_width","by_weight","no_floor_gain",
              "floor_effect","alignment","cost")
  category <- ifelse(z$fallback,"one_group",ifelse(z$floor_only,"floor_only","inner_positive"))
  parts <- aggregate(z[fields]*z$factor,list(category=category),sum)
  parts$folds <- as.integer(table(category)[parts$category])
  parts$adverse <- as.integer(tapply(z$adverse,category,sum)[parts$category])
  parts$overshoot <- as.integer(tapply(z$overshoot,category,sum)[parts$category])
  list(folds=z,series=series,sources=sources,bands=b,parts=parts)
}

risk_us <- function() {
  raw <- read_lyde()
  ref <- subset(read.csv("docs/population-radial.csv"),endpoint!="sweden")
  series <- c("endpoint","mode","power","recent")
  jobs <- unique(ref[c("endpoint","recent","power","cut")])
  data <- lapply(unique(jobs$endpoint),function(e) radial_events(raw,e))
  names(data) <- unique(jobs$endpoint)
  # Reuse identical fits in frozen and rolling scenarios.
  results <- lapply(seq_len(nrow(jobs)),function(i) {
    a <- jobs[i,]
    z <- data[[a$endpoint]]
    x <- z[z$year<=a$cut,]
    fits <- risk_models(x$d,x$t,NULL,x$year,a$recent,if(a$power=="1") 1 else "estimate")
    stopifnot(all(x$t==x$year-2014))
    match_rows <- which(ref$endpoint==a$endpoint & ref$cut==a$cut &
                          ref$power==a$power & ref$recent==a$recent)
    pieces <- lapply(match_rows,function(k) {
      u <- ref[k,]
      y <- z$d[z$year==u$year]
      ans <- risk_pair(fits,y,u$year-2014)
      stopifnot(length(y)==u$test,abs(ans$row$gamma-u$gamma)<1e-8,
                abs(ans$row$new-u$local)<1e-8,abs(ans$row$transfer-u$transfer)<1e-8,
                abs(ans$row$projected-u$projected)<1e-8)
      risk_add(ans,u[c(series,"cut","year")])
    })
    list(pieces=pieces,v=fits$V)
  })
  pairs <- risk_collect(do.call(c,lapply(results,"[[","pieces")))
  z <- pairs[[1]]
  b <- pairs[[2]]
  summary <- risk_rbind(lapply(risk_parts(z,series),function(r) {
    fields <- c("projected","observed","share","floor","gamma","new","fixed",
                "old_penalty","transfer",risk_metrics,"matched_gamma")
    values <- vapply(r[fields],weighted.mean,numeric(1),w=r$test)
    cbind(r[1,series],test=sum(r$test),bad_years=sum(r$adverse),
          floor_only_years=sum(r$floor_only),as.data.frame(as.list(values)))
  }))
  stopifnot(nrow(z)==64,nrow(summary)==16,nrow(jobs)==32)
  # Mean of eight settings per endpoint, with the original year weights.
  k <- match(b$endpoint,summary$endpoint)
  b$factor <- b$test/summary$test[k]/8
  # Exchange shape and scale between linear/frozen and estimated/rolling.
  changes <- risk_rbind(lapply(risk_parts(z,c("endpoint","recent")),function(r) {
    ep <- r$endpoint[1]
    recent <- r$recent[1]
    annual <- risk_rbind(lapply(2022:2025,function(y) {
      index <- function(power,cut) which(jobs$endpoint==ep & jobs$recent==recent &
                                          jobs$power==power & jobs$cut==cut)
      A <- results[[index("1",2021)]]$v
      B <- results[[index("estimate",y-1)]]$v
      d <- data[[ep]]
      target <- d$d[d$year==y]
      R <- function(shape,scale) {
        q <- risk_curve(shape,target,scale$annual_mean*(y-2014)^scale$parameters$power)
        q$G-q$gain
      }
      aa <- R(A,A)
      bb <- R(B,B)
      ab <- R(A,B)
      ba <- R(B,A)
      data.frame(n=length(target),start=aa,end=bb,start_new_scale=ab,end_old_scale=ba,
                 gain=aa-bb,scale=(aa-ab+ba-bb)/2,shape=(aa-ba+ab-bb)/2)
    }))
    avg <- vapply(annual[-1],weighted.mean,numeric(1),w=annual$n)
    stopifnot(abs(avg["gain"]-avg["scale"]-avg["shape"])<1e-9)
    data.frame(endpoint=ep,recent=recent,test=sum(annual$n),as.data.frame(as.list(avg)))
  }))
  list(us_years=z,us=summary,us_bands=b,scale=changes)
}

risk_band_summary <- function(d,u) {
  collect <- function(x,label) {
    fields <- c("gain","vs_fixed","alignment","cost","area_shift","area_residual")
    out <- aggregate(x[fields]*x$factor,x["band"],sum)
    ix <- match(unique(x$band),out$band)
    data.frame(panel=label,out[ix,])
  }
  o <- rbind(collect(d$bands,"direct"),collect(subset(d$bands,dataset=="MolinaMorales2023"),"walnut_contribution"),
             collect(subset(u$us_bands,endpoint=="lyde_established"),"lyde_established"),
             collect(subset(u$us_bands,endpoint=="lyde_present"),"lyde_present"))
  for(ep in unique(u$us$endpoint)) {
    stopifnot(abs(sum(o$gain[o$panel==ep])-mean(u$us$gain[u$us$endpoint==ep]))<1e-8)
  }
  o
}

if(sys.nframe()==0L) {
  d <- risk_direct()
  for(k in names(d)) write.csv(d[[k]],paste0("docs/risk-gap-",k,".csv"),row.names=FALSE)
  print(d$sources,digits=4,row.names=FALSE)
  print(colMeans(d$sources[risk_metrics]),digits=5)
  u <- risk_us()
  u$segments <- risk_band_summary(d,u)
  for(k in names(u)) write.csv(u[[k]],paste0("docs/risk-gap-",k,".csv"),row.names=FALSE)
  print(u$us,digits=5,row.names=FALSE)
  print(u$scale,digits=5,row.names=FALSE)
}
