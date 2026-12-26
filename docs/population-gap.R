# 对上一轮 8 个新的事件距离来源及时间外推的独立诊断。只写 population-gap-*.csv。
# 在源码根目录执行 Rscript --vanilla docs/population-gap.R [瑞典原始 xlsx]
source("docs/transfer-radial.R", encoding="UTF-8")
record <- rbind(prepare_transfer_animal(), prepare_transfer_plant())
record$panel <- "fresh"
stopifnot(nrow(record)==5602L, length(unique(record$dataset))==8L,
          length(unique(record$series))==16L, sum(record$distance==0)==209L)
archive <- subset(read.csv("docs/transfer-folds.csv"),panel=="fresh")
# Gamma 与局部均匀混合的积分平方距离为每条观测相同的常数。
# 残差对齐按留出个体计算，既可求平均，也可直接查负方向。
one_fold <- function(z, test, id) {
  x <- z[!test,]
  y <- z$distance[test]
  stopifnot(!any(x$group %in% z$group[test]))
  f <- fit_transfer_kernel(x$distance,group=x$group)
  sc <- transfer_score(f,y,1)
  v <- f$parameters
  m <- f$annual_mean
  p <- v$positive
  t <- y*p/m
  k <- v$shape
  C <- m*p*(.transfer_gc(k) + v$local$c0 - 2*v$cross)
  A <- 2*m*(.transfer_piece(t,v$local,TRUE) - .speed_integral(t,k,1) +
             p*(.transfer_gc(k)-v$cross))
  s <- v$share
  gain <- function(a) a*A - a*a*C
  stopifnot(C>=0, max(abs(gain(s)-sc[,"gamma"]+sc[,"transfer"]))<1e-10*m,
            max(abs(gain(1)-sc[,"gamma"]+sc[,"local"]))<1e-10*m)
  # 折外标签只给事后上限用。固定该折在训练资料上选择的局部宽度。
  cap <- 1/(1+f$fit$penalty)
  star <- if(C>0) min(1,max(0,mean(A)/(2*C))) else 0
  limited <- min(cap,star)
  stopifnot(s<=cap+1e-12,mean(gain(limited))>=mean(gain(s))-1e-10*m)
  a <- fit_adaptive_kernel(x$distance,group=x$group)
  b <- adaptive_law(a,x$distance/a$annual_mean)
  stopifnot(abs(a$annual_mean-m)<1e-10*m,abs(a$parameters$positive-p)<1e-10)
  ad <- y+m*(b$c0-2*b$M(y/m))
  joint <- cbind(sc,adaptive=ad)
  ref <- archive[archive$mode=="group" & archive$series==z$series[1] & archive$fold==id,]
  ref <- ref[match(colnames(joint),ref$model),]
  err <- max(abs(colMeans(joint)-ref$crps))
  stopifnot(err<1e-8*m, all(ref$test==length(y)),all(abs(ref$share-s)<1e-8))
  # 事后统一测试均值。保持训练给出的正值概率、归一化形状、宽度、组合权重。
  label_m <- mean(y)
  aligned <- f
  aligned$annual_mean <- label_m
  yy <- transfer_score(aligned,y,1)
  aa <- y+label_m*(b$c0-2*b$M(y/label_m))
  fold <- data.frame(dataset=z$dataset[1],series=z$series[1],fold=id,train=nrow(x),n=length(y),
     groups=f$fit$groups,effective_groups=f$fit$effective_groups,mean_km=m,test_mean=mean(y),
     h=v$bandwidth,s=s,cap=cap,oracle_weight=star,local_cost=C,local_align=mean(A),
     cost=s*s*C,align=s*mean(A),transfer=mean(sc[,"transfer"]),gamma=mean(sc[,"gamma"]),
     adaptive=mean(ad),local=mean(sc[,"local"]),no_shrink=mean(sc[,"no_shrink"]),
     limited_gain=mean(gain(limited)),oracle_gain=mean(gain(star)),
     aligned_transfer=mean(yy[,"transfer"]),aligned_gamma=mean(yy[,"gamma"]),
     aligned_adaptive=mean(aa),archive_error=err)
  # 只保留每组统计量，不输出个体标识或坐标。
  bygroup <- rowsum(cbind(n=rep(1,length(y)),gain_gamma=gain(s),gain_adaptive=ad-sc[,"transfer"],
                          gamma=sc[,"gamma"],adaptive=ad,transfer=sc[,"transfer"],
                          wins_gamma=as.numeric(gain(s)>1e-12*m),
                          wins_adaptive=as.numeric(ad-sc[,"transfer"]>1e-12*m)),z$group[test])
  list(fold=fold, groups=bygroup)
}
run_series <- function(z) {
  g <- match(z$group,sort(unique(z$group),method="radix"))
  fold <- 1+(g-1)%%min(5,max(g))
  ff <- lapply(sort(unique(fold)),function(k) one_fold(z,fold==k,k))
  f <- do.call(rbind,lapply(ff,"[[","fold"))
  ag <- do.call(rbind,lapply(ff,"[[","groups"))
  stopifnot(!anyDuplicated(rownames(ag)),sum(ag[,"n"])==nrow(z))
  E <- function(x) weighted.mean(x,f$n)
  G <- E(f$gamma)
  A <- E(f$adaptive)
  T <- E(f$transfer)
  # 只删除整组在固定预测中的评分贡献，保留其余折的拟合。
  omit <- function(name) 1-(sum(ag[,"transfer"])-ag[,"transfer"])/(sum(ag[,name])-ag[,name])
  info <- data.frame(dataset=z$dataset[1],series=z$series[1],n=sum(f$n),
    gain_gamma=1-T/G,align=E(f$align)/G,cost=E(f$cost)/G,
    local_vs_gamma=1-E(f$local)/G,noshrink_vs_gamma=1-E(f$no_shrink)/G,
    capped_oracle=E(f$limited_gain)/G,unrestricted_oracle=E(f$oracle_gain)/G,
    gain_adaptive=1-T/A,anchor_vs_adaptive=1-G/A,increment_vs_adaptive=(G-T)/A,
    aligned_gain_gamma=E(f$aligned_gamma-f$aligned_transfer)/G,
    aligned_gain_adaptive=E(f$aligned_adaptive-f$aligned_transfer)/A,
    min_omit_a=min(omit("adaptive")),max_omit_a=max(omit("adaptive")),
    min_omit_g=min(omit("gamma")),max_omit_g=max(omit("gamma")),
    groups=nrow(ag),groupwins_a=sum(ag[,"gain_adaptive"]>1e-12*A),
    groupwins_g=sum(ag[,"gain_gamma"]>1e-12*G),
    pointwins_a=sum(ag[,"wins_adaptive"]),pointwins_g=sum(ag[,"wins_gamma"]))
  list(fold=f,summary=info)
}
res <- lapply(split(record,record$series),run_series)
folds <- do.call(rbind,lapply(res,"[[","fold"))
series <- do.call(rbind,lapply(res,"[[","summary"))
fields <- names(series)[match("gain_gamma",names(series)):match("aligned_gain_adaptive",names(series))]
sources <- aggregate(series[fields],series["dataset"],mean)
sources$leave1_g <- (sum(sources$gain_gamma)-sources$gain_gamma)/7
sources$leave1_a <- (sum(sources$gain_adaptive)-sources$gain_adaptive)/7
for (model in c("gamma","adaptive")) {
  ref <- subset(read.csv("docs/transfer-sources.csv"),panel=="fresh" & mode=="group")
  check <- merge(sources,ref[ref$model==model,],by="dataset")
  stopifnot(nrow(check)==8,max(abs(check[[paste0("gain_",model)]]-check$improvement))<1e-8)
}
stopifnot(nrow(folds)==77L,sum(folds$n)==5602L,
          max(abs(sources$gain_gamma-sources$align+sources$cost))<1e-10,
          max(abs(sources$gain_adaptive-sources$anchor_vs_adaptive-sources$increment_vs_adaptive))<1e-10)
write.csv(folds,"docs/population-gap-folds.csv",row.names=FALSE)
write.csv(series,"docs/population-gap-series.csv",row.names=FALSE)
write.csv(sources,"docs/population-gap-sources.csv",row.names=FALSE)
cat("Source means in percentage points\n")
print(100*colMeans(sources[fields]),digits=7)
print(cbind(sources[1],100*sources[fields]),digits=5,row.names=FALSE)
cat("Maximum archive error (km)",max(folds$archive_error),"\n")
print(with(folds,table(s>1e-10,local_align>0)))
print(with(folds,table(s>1e-10,local_align>2*cap*local_cost)))
print(with(folds,table(abs(s-cap)<1e-10,oracle_weight>cap)))
sizes <- transform(folds, size=cut(train,c(0,50,200,Inf)))
print(with(sizes,table(size,s==0)))
print(aggregate(cbind(cap,s,oracle_weight)~size,sizes,mean))
print(aggregate(cbind(pointwins_a,pointwins_g,n,groups,groupwins_a,groupwins_g)~dataset,series,sum))
cat("Mean gamma gain excluding owl and salamander for influence only:",
    mean(subset(sources,!dataset%in%c("northern_spotted_owl","spring_salamander"))$gain_gamma),"\n")
cat("Mean adaptive gain excluding Ruzi for influence only:",
    mean(subset(sources,dataset!="Ruzi2022")$gain_adaptive),"\n")
cat("Konecna pooled by test count rather than equal series, sensitivity only:",
    with(subset(folds,dataset=="Konecna2023"),1-sum(n*transfer)/sum(n*adaptive)),"\n")
print(aggregate(cbind(s,cap,oracle_weight)~dataset,folds,mean),digits=4)
print(subset(series,dataset%in%c("Ruzi2022","Konecna2023")),digits=4)

# 相同目标年度、相同近期加权。对累计半径分别调换形状和预测尺度。
# FL、FE：只用至 2021 年的历史。RL、RE：逐年更新。L 线性，E 估计幂次。
rad_archive <- subset(read.csv("docs/transfer-radial.csv"),recent | endpoint=="sweden")
raw_radial <- read_lyde()
radial_run <- function(endpoint) {
  d <- radial_events(raw_radial,endpoint)
  params <- function(cut,beta) {
    x <- d[d$year<=cut,]
    fit_transfer_kernel(x$d,x$t,year=x$year,recent=TRUE,power=beta)
  }
  fixed <- list(FL=params(2021,1), FE=params(2021,"estimate"))
  do.call(rbind,lapply(2022:2025,function(y) {
    fits <- c(fixed, if(y==2022) list(RL=fixed$FL,RE=fixed$FE) else
              list(RL=params(y-1,1),RE=params(y-1,"estimate")))
    events <- d$d[d$year==y]
    m <- vapply(fits,function(f)f$annual_mean*(y-2014)^f$parameters$power,numeric(1))
    m <- c(m,test=mean(events))
    do.call(rbind,lapply(names(fits),function(i) {
      f <- fits[[i]]
      out <- do.call(rbind,lapply(names(m),function(j) {
        # 持有原标准化的形状、零比例、局部权重，以 t=1 直接传入目标尺度。
        tmp <- f
        tmp$annual_mean <- unname(m[j])
        sc <- transfer_score(tmp,events,1)
        data.frame(endpoint=endpoint,year=y,n=length(events),shape_from=i,mean_from=j,
          shape=f$parameters$shape,local_weight=f$parameters$share,beta=f$parameters$power,
          mean_km=unname(m[j]),observed=mean(events),transfer=mean(sc[,"transfer"]),
          gamma=mean(sc[,"gamma"]),local=mean(sc[,"local"]),exponential=mean(sc[,"exponential"]))
      }))
      a <- rad_archive[rad_archive$endpoint==endpoint & rad_archive$year==y &
            rad_archive$mode==ifelse(substr(i,1,1)=="F","frozen","rolling") &
            rad_archive$power==ifelse(substr(i,2,2)=="L","1","estimate"),]
      same <- out[out$mean_from==i,]
      stopifnot(nrow(a)==1, a$test==same$n, abs(a$transfer-same$transfer)<1e-8,
                abs(a$gamma-same$gamma)<1e-8,abs(a$projected-same$mean_km)<1e-8)
      out
    }))
  }))
}
rad <- rbind(radial_run("lyde_established"),radial_run("lyde_present"))
rad_results <- do.call(rbind,lapply(split(rad,combo(rad,c("endpoint","shape_from","mean_from"))),function(d) {
  avg <- function(nm) weighted.mean(d[[nm]],d$n)
  cbind(d[1,c("endpoint","shape_from","mean_from")],n=sum(d$n),
        as.data.frame(as.list(vapply(c("mean_km","observed","transfer","gamma","local","exponential"),
                                    avg,numeric(1)))))
}))
split_change <- function(z,a,b) {
  R <- function(i,j)z$transfer[z$shape_from==i & z$mean_from==j]
  scale <- ((R(a,a)-R(a,b))+(R(b,a)-R(b,b)))/2
  shape <- ((R(a,a)-R(b,a))+(R(a,b)-R(b,b)))/2
  gain <- R(a,a)-R(b,b)
  stopifnot(abs(gain-scale-shape)<1e-9)
  data.frame(endpoint=z$endpoint[1],start=a,end=b,before=R(a,a),after=R(b,b),gain=gain,
             scale=scale,shape=shape,share=scale/gain)
}
rad_parts <- do.call(rbind,lapply(split(rad_results,rad_results$endpoint),function(z)
  do.call(rbind,lapply(list(c("FL","FE"),c("RL","RE"),c("FL","RL"),c("FE","RE"),c("FL","RE")),
                       function(u)split_change(z,u[1],u[2])))))
write.csv(rad,"docs/population-gap-radial.csv",row.names=FALSE)
write.csv(rad_parts,"docs/population-gap-change.csv",row.names=FALSE)
print(rad_parts,row.names=FALSE,digits=7)
print(subset(rad_results,endpoint=="lyde_established"),row.names=FALSE,digits=7)

# 五个较晚队列。相同测试记录上，从上一版等权 adaptive，依次换核、前推调参、近期加权。
# 仅将两个历史权重引出的尺度和归一化形状交叉，避免把重新加权误当纯核形状。
cohort_series <- function(z) {
  if(anyNA(z$year)) return(NULL)
  yrs <- sort(unique(z$year))
  cut <- floor(2*length(yrs)/3)
  job <- function(train,test,mode,id) {
    x <- z[train,]
    y <- z$distance[test]
    stopifnot(max(x$year)<min(z$year[test]))
    rec <- archive[archive$series==z$series[1] & archive$mode==mode & archive$fold==id,]
    get <- function(m) rec$crps[match(m,rec$model)]
    fit <- fit_transfer_kernel(x$distance,year=x$year)
    flat <- fit_transfer_kernel(x$distance,year=x$year,recent=FALSE)
    static <- fit_transfer_kernel(x$distance,group=x$group)
    sc <- function(f,m=f$annual_mean) {
      f$annual_mean <- m
      mean(transfer_score(f,y,1)[,"transfer"])
    }
    stat <- sc(static)
    base <- sc(flat)
    actual <- sc(fit)
    stopifnot(all(rec$train==nrow(x)),all(rec$test==length(y)),
              max(abs(c(stat-get("static_transfer"),base-get("flat_transfer"),
                        actual-get("transfer")))) < 1e-8*mean(x$distance))
    scale_only <- sc(flat,fit$annual_mean)
    shape_only <- sc(fit,flat$annual_mean)
    scale <- (base-scale_only+shape_only-actual)/2
    shape <- (base-shape_only+scale_only-actual)/2
    data.frame(dataset=x$dataset[1],mode=mode,fold=id,n=length(y),
       adaptive=get("adaptive"),static=stat,flat=base,transfer=actual,
       kernel_step=get("adaptive")-stat,forward_step=stat-base,
       recent_scale=scale,recent_shape=shape)
  }
  rbind(job(z$year<=yrs[cut],z$year>yrs[cut],"later",1),
        do.call(rbind,lapply(yrs[-seq_len(cut)],function(y) job(z$year<y,z$year==y,"rolling",y))))
}
cohort <- do.call(rbind,lapply(split(record,record$series),cohort_series))
ctab <- do.call(rbind,lapply(split(cohort,combo(cohort,c("dataset","mode"))),function(z) {
  base <- sum(z$adaptive*z$n)
  vals <- cbind(z$kernel_step,z$forward_step,z$recent_scale,z$recent_shape)
  components <- colSums(z$n*vals)/base
  gain <- 1-sum(z$n*z$transfer)/base
  stopifnot(abs(sum(components)-gain)<1e-10)
  data.frame(dataset=z$dataset[1],mode=z$mode[1],n=sum(z$n),gain=gain,
             kernel=components[1],forward=components[2],scale=components[3],shape=components[4])
}))
stopifnot(all(aggregate(n~mode,ctab,sum)$n==764L),nrow(ctab)==10L)
write.csv(ctab,"docs/population-gap-cohorts.csv",row.names=FALSE)
print(ctab,digits=6,row.names=FALSE)
print(aggregate(100*cbind(gain,kernel,forward,scale,shape)~mode,ctab,mean),digits=6)

# 瑞典只有单一训练时长。固定标准化形状改变期限幂次，与各自重拟合核验。
args <- commandArgs(trailingOnly=TRUE)
path <- if(length(args)) args[1] else "../analysis/metrioptera/data/Roeselii_invasion_data.xlsx"
sw <- as.data.frame(readxl::read_excel(path,sheet="Data for all years"))
x <- sw[sw[[1]] %in% 1989:1990,]
y <- sw[sw[[1]] %in% 2008:2010,3] / 1000
stopifnot(nrow(x)==108L,length(y)==233L)
swfit <- function(b)fit_transfer_kernel(x[[3]]/1000,10,year=x[[1]],power=b,recent=FALSE)
swbase <- swfit(1)
swcheck <- t(vapply(c(.5,.75,1),function(b) {
  f <- swfit(b)
  sc <- transfer_score(f,y,30)
  F0 <- swbase
  F0$annual_mean <- f$annual_mean*30^b
  check <- transfer_score(F0,y,1)
  rows <- rad_archive[rad_archive$endpoint=="sweden" & rad_archive$power==as.character(b),]
  stopifnot(abs(weighted.mean(rows$transfer,rows$test)-mean(sc[,"transfer"]))<1e-8,
            max(abs(sc[,"transfer"]-check[,"transfer"]))<1e-5)
  c(beta=b,forecast=F0$annual_mean,transfer=mean(sc[,"transfer"]),gamma=mean(sc[,"gamma"]),
    fixed_shape=mean(check[,"transfer"]), maxdiff=max(abs(sc[,"transfer"]-check[,"transfer"])))
},numeric(6)))
print(swcheck,digits=8)
