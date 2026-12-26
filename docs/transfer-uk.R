# 英国首次检出时间外推。根据外层训练站点 1-10 年的内部验证收缩核形修正。
# Rscript --vanilla docs/transfer-uk.R [arrivalsforstats.csv] [output.csv]
# https://doi.org/10.5061/dryad.dr7sqvb1k
source("R/arrival.R", encoding="UTF-8")
source("R/speed_kernel.R", encoding="UTF-8")
args <- commandArgs(trailingOnly=TRUE)
path <- if (length(args)) args[1] else "../analysis/moth_transition_screen/data/arrivalsforstats.csv"
out <- if (length(args)>=2) args[2] else "docs/transfer-uk.csv"
d <- read.csv(path, stringsAsFactors=FALSE)
stopifnot(nrow(d)==2029L, sum(d$didarr)==192L, length(unique(d$latin))==54L,
          length(unique(d$OSGridref))==66L, !anyDuplicated(d[c("latin","OSGridref")]))
schedule <- ave(d$timetoevent, d$OSGridref, FUN=max)
stopifnot(all(schedule[!d$didarr]==d$timetoevent[!d$didarr]),
          all(d$OSGridref %in% d$OSGridref[!d$didarr]))
u <- floor(d$x / 1e5)
v <- floor(d$y / 1e5)
fold <- 1+(u+2*v) %% 5
block <- paste(u,v,sep="/")
X <- data.frame(distance=d$min3dist/1000, species=d$latin,
                height=d$elevnzonemean, relief=log(d$elevnzonevar))
basis <- .speed_basis()
sdlog <- rep(c(.08, .16, .32, .64, 1.28),7)
stopifnot(max(abs(colSums(basis$A)-1))<1e-12,
          max(abs(drop(crossprod(basis$mu,basis$A))-1))<1e-12)
candidates <- c("lognormal","erlang")
vertices <- function(z) {
  raw <- vapply(seq_along(basis$mu), function(j)
    pgamma(z,basis$shape[j],scale=basis$mu[j]/basis$shape[j],lower.tail=FALSE), numeric(length(z)))
  logn <- vapply(seq_along(basis$mu), function(j)
    plnorm(z,log(basis$mu[j])-sdlog[j]^2/2,sdlog[j],lower.tail=FALSE), numeric(length(z)))
  stopifnot(max(abs(raw[,1]-exp(-z)))<1e-13)
  list(lognormal=cbind(exp(-z),logn %*% basis$A), erlang=raw %*% basis$A)
}

# 只接收训练窗内的资料。生成两个连续窗口的预测时不传测试结局。
fit_window <- function(training, y, time, coverage, h, geo, nd) {
  vars <- if (geo) c("height","relief") else character()
  fit <- fit_arrival(data.frame(training, event=y, time=time),vars,model="exponential",
                     penalty=1,species_penalty=1)
  beta <- unname(fit$coefficients["reach.linear"] / fit$static$scale["reach.linear"])
  stopifnot(beta>0, all(time<=h), max(coverage)<=h, all(coverage>=time))
  G <- vapply(seq_len(h),function(t) mean(coverage>=t),numeric(1))
  w <- (y==1 | time==h) / G[ifelse(y==1,time,h)]
  w <- w/sum(w)
  lambda <- 1/sqrt(sum(y))
  xx <- rbind(training, nd)
  S <- vertices(beta*xx$distance)
  # C(t) 是同一记录在零距离时的累计强度。
  zero <- xx
  zero$distance <- 0
  C <- -log1p(-predict(fit, zero, horizon=c(h,2*h)))
  check <- predict(fit, xx, horizon=c(h,2*h))
  stopifnot(all(is.finite(C)), all(C[,2]>=C[,1]))
  tr <- seq_len(nrow(training))
  test <- nrow(training) + seq_len(nrow(nd))
  pred <- data.frame(exponential=(check[test,2]-check[test,1])/(1-check[test,1]))
  for (j in candidates) {
    P <- -expm1(-C[,1] * S[[j]])
    stopifnot(max(abs(P[,1]-check[,1])) < 1e-12)
    x <- P[tr,]
    Gm <- crossprod(x, w*x)
    b <- drop(crossprod(x,w*y))
    opt <- .speed_simplex(Gm,(b+lambda*Gm[,1])/(1+lambda),tol=1e-9)
    alpha <- opt$w
    stopifnot(min(alpha)>=0, abs(sum(alpha)-1)<1e-12)
    gain <- sum(w*((x[,1]-y)^2 - (drop(x %*% alpha)-y)^2))
    change <- sum(w*(drop(x %*% alpha)-x[,1])^2)
    stopifnot(gain+(1+lambda)*opt$gap+1e-12>=(1+2*lambda)*change)
    F1 <- drop(P[test,] %*% alpha)
    P2 <- -expm1(-C[test,2]*S[[j]][test,])
    stopifnot(max(abs(P2[,1]-check[test,2])) < 1e-12)
    F2 <- drop(P2 %*% alpha)
    pred[[j]] <- (F2-F1)/(1-F1)
    # 直接按未检出概率更新每条记录的候选权重，独立核对条件预测。
    post <- sweep(1-P[test,],2,alpha,"*")
    nextp <- -expm1(-(C[test,2]-C[test,1])*S[[j]][test,])
    alt <- rowSums(post*nextp)/rowSums(post)
    stopifnot(max(abs(alt-pred[[j]]))<1e-12)
  }
  stopifnot(all(is.finite(as.matrix(pred))),min(pred)>=0,max(pred)<=1)
  pred
}

# 当 h=5 时留出两折，一折作外层测试，另一折作内层验证。
# 两折对调后训练集相同，只缓存训练相同的结果。提取验证折时显式剔除外层行。
predict_pair <- function(omit, h, geo) {
  train <- !(fold %in% omit)
  stopifnot(!any(d$OSGridref[train] %in% d$OSGridref[!train]))
  fields <- if (geo) names(X) else "distance"
  y <- as.numeric(d$didarr[train] & d$timetoevent[train] <= h)
  time <- pmin(h,d$timetoevent[train])
  coverage <- pmin(h,schedule[train])
  p <- fit_window(X[train,fields,drop=FALSE],y,time,coverage,h,geo,X[!train,fields,drop=FALSE])
  row <- which(!train)
  eligible <- schedule[row]>=2*h & !(d$didarr[row] & d$timetoevent[row]<=h)
  hit <- d$didarr[row] & d$timetoevent[row]>h & d$timetoevent[row]<=2*h
  z <- data.frame(row=row,fold=fold[row],block=block[row],y=as.numeric(hit),p)
  z[eligible,]
}
choose_weight <- function(q,p,y) {
  d <- p-q
  a <- sum(d*(y-q))
  b <- sum(d^2)
  s <- if (b>0) min(1,max(0,a/b)) else 0
  hard <- as.numeric(2*a>b)
  base <- mean((q-y)^2)
  full <- mean((p-y)^2)
  selected <- mean((q+s*d-y)^2)
  stopifnot(selected<=min(base,full)+1e-12,
            abs(selected-base-(s*s*b-2*s*a)/length(y))<1e-12)
  c(s=s, hard=hard, base=base, full=full, selected=selected,
    raw=if(b>0) a/b else NA_real_, cost=b/length(y), align=2*a/length(y))
}
run_model <- function(model) {
  geo <- model=="geo_exponential"
  pair <- combn(5L,2L,simplify=FALSE)
  nested <- lapply(pair,predict_pair,h=5L,geo=geo)
  lapply(1:5,function(k) {
    idx <- which(vapply(pair,function(x) k %in% x,logical(1)))
    inner <- do.call(rbind,lapply(nested[idx],function(z) z[z$fold!=k,]))
    intended <- fold!=k & schedule>=10 & !(d$didarr & d$timetoevent<=5)
    stopifnot(!anyDuplicated(inner$row), setequal(inner$row,which(intended)),
              length(unique(inner$fold))==4, !any(inner$fold==k))
    weights <- lapply(candidates,function(j)
      choose_weight(inner$exponential,inner[[j]],inner$y))
    names(weights) <- candidates
    # 权重在最终外折模型拟合之前固定。
    outer <- predict_pair(k,10L,geo)
    stopifnot(all(outer$fold==k), !any(outer$row %in% inner$row))
    do.call(rbind,lapply(candidates,function(j) {
      fit <- weights[[j]]
      p <- outer[[j]]
      q <- outer$exponential
      s <- unname(fit["s"])
      data.frame(model=model, candidate=j, fold=k, row=outer$row, block=outer$block, y=outer$y,
        exp=q, full=p, shrink=(1-s)*q+s*p, gate=if(fit["hard"]==1) p else q,
        inner_n=nrow(inner),inner_events=sum(inner$y),s=unname(fit["s"]),hard=unname(fit["hard"]),
        raw=unname(fit["raw"]),cost=unname(fit["cost"]),align=unname(fit["align"]),
        inner_base=unname(fit["base"]),inner_full=unname(fit["full"]),inner_best=unname(fit["selected"]))
    }))
  })
}
oof <- do.call(rbind, c(run_model("geo_exponential"),run_model("dist_exponential")))
# 所有折外概率固定后才核实旧档案。
prior <- subset(read.csv("docs/adaptive-uk.csv"),setting=="forward")
set.seed(20261227)
pick <- rmultinom(4000L,length(unique(oof$block)),rep(1,length(unique(oof$block))))
logloss <- function(p,y) -ifelse(y==1,log(pmax(p,1e-15)),log(pmax(1-p,1e-15)))
report <- function(z) {
  model <- z$model[1]
  j <- z$candidate[1]
  z <- z[order(z$fold,z$row),]
  stopifnot(nrow(z)==962L,sum(z$y)==47L,!anyDuplicated(z$row))
  base <- (z$exp-z$y)^2
  full <- (z$full-z$y)^2
  a <- prior[prior$baseline==model,]
  err <- max(abs(c(mean(base)-a$brier_exp,mean(full)-a[[paste0("brier_",j)]],
                   mean(logloss(z$exp,z$y))-a$log_exp,mean(logloss(z$full,z$y))-a[[paste0("log_",j)]])))
  stopifnot(nrow(a)==1L,err<1e-8)
  boot <- function(gap) {
    b <- crossprod(pick,rowsum(cbind(1,gap),z$block))
    quantile(b[,2]/b[,1],c(.025,.975),names=FALSE)
  }
  items <- lapply(c("exp","full","shrink","gate"),function(method) {
    p <- z[[method]]
    l <- (p-z$y)^2
    delta <- l-base
    delta_full <- l-full
    ci <- boot(delta)
    ci2 <- boot(delta_full)
    n <- nrow(z)
    make <- function(i,k) {
      data.frame(model=model,candidate=j,method=method,fold=k,n=length(i),events=sum(z$y[i]),
         inner_n=if(k>0) z$inner_n[i[1]] else NA, inner_events=if(k>0) z$inner_events[i[1]] else NA,
         inner_base=if(k>0) z$inner_base[i[1]] else NA,inner_full=if(k>0) z$inner_full[i[1]] else NA,
         inner_best=if(k>0) z$inner_best[i[1]] else NA,
         inner_raw=if(k>0) z$raw[i[1]] else NA,inner_cost=if(k>0) z$cost[i[1]] else NA,
         inner_align=if(k>0) z$align[i[1]] else NA,
         weight=if(k>0) switch(method,exp=0,full=1,shrink=z$s[i[1]],gate=z$hard[i[1]]) else NA,
         brier=mean(l[i]),log_loss=mean(logloss(p[i],z$y[i])),mean_p=mean(p[i]),
         outer_cost=mean((p[i]-z$exp[i])^2),
         outer_align=2*mean((p[i]-z$exp[i])*(z$y[i]-z$exp[i])),
         delta_exp=mean(delta[i]),improvement_pct=-100*mean(delta[i])/mean(base[i]),
         delta_full=mean(delta_full[i]),contribution=sum(delta[i])/n,
         event_delta=sum(delta[i]*z$y[i])/n,nonevent_delta=sum(delta[i]*(1-z$y[i]))/n,
         lo=if(k==0) ci[1] else NA,hi=if(k==0) ci[2] else NA,
         lo_full=if(k==0) ci2[1] else NA,hi_full=if(k==0) ci2[2] else NA,archive_error=err)
    }
    z0 <- make(seq_len(n),0)
    rows <- do.call(rbind,lapply(1:5,function(k) make(which(z$fold==k),k)))
    stopifnot(abs(sum(rows$contribution)-z0$delta_exp)<1e-12,
              max(abs(rows$inner_full-rows$inner_base-rows$inner_cost+rows$inner_align))<1e-12,
              max(abs(rows$delta_exp-rows$outer_cost+rows$outer_align))<1e-12)
    rbind(z0,rows)
  })
  do.call(rbind,items)
}
outcomes <- do.call(rbind,lapply(split(oof,interaction(oof$model,oof$candidate,drop=TRUE)),report))
print(subset(outcomes,fold==0,select=c(model,candidate,method,brier,log_loss,delta_exp,improvement_pct,
   lo,hi,delta_full,lo_full,hi_full,archive_error)),row.names=FALSE,digits=7)
print(subset(outcomes,method=="shrink"&fold>0,select=c(model,candidate,fold,inner_n,inner_events,
  inner_base,inner_full,weight,delta_exp,contribution)),row.names=FALSE,digits=6)
write.csv(outcomes,out,row.names=FALSE)
