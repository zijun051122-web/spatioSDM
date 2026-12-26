# A single alternative archive per cluster, used in BOTH prediction tasks.
# Each individual's replacement is chosen from that same target year and fold.
source("docs/transferable-evaluation.R",encoding="UTF-8")
st_counter <- function(z=st_data()){
  z <- subset(z,batch=="direct")
  fit <- function(x)fit_stable_kernel(x$distance,year=if(length(unique(x$year))>1)x$year,
                                 group=if(length(unique(x$year))==1)x$group)
  G <- function(f,y) transport_crps(f,y)$gain/f$annual_mean
  col <- do.call(rbind,lapply(split(z,z$k,drop=TRUE),function(s){
    train <- trans_split(s,"later")$x
    m <- fit(train)
    do.call(rbind,lapply(1:5,function(i){
      xy <- trans_split(s,"joint",i,5L)
      if(is.null(xy))return(NULL)
      a <- fit(xy$x)
      do.call(rbind,lapply(split(xy$y,xy$y$year),function(w){
        r <- G(m,w$distance);q <- G(a,w$distance)
        # Preserve tested values as options. For both jobs choose an adverse
        # outcome picked once from a common set, not separate outcomes.
        do.call(rbind,lapply(c("same","nonnegative"),function(kind) {
          candidates <- if(kind=="same")w$distance else
            c(0,w$distance,exp(seq(-8,8,length.out=801))*m$annual_mean)
          v <- G(m,candidates);u <- G(a,candidates)
          j <- if(kind=="same")c(which.min(u+.1*v),which.min(u+v))else which.min(v+u)
          # A common random choice of complete alternative archive within
          # the cluster, averaged here for calculating its two expectations.
          wgt <- if(kind=="same")c(.76,.24)else 1
          data.frame(dataset=s$dataset[1],year=w$year[1],fold=i,n=nrow(w),
                     kind=kind,later=mean(r),joint=mean(q),
                     alt_later=sum(wgt*v[j]),alt_joint=sum(wgt*u[j]),
                     first_later=v[j[1]],first_joint=u[j[1]],
                     second_later=v[j[length(j)]],second_joint=u[j[length(j)]])
        }))
      }))
    }))
  }))
  years <- do.call(rbind,lapply(split(col,combo(col,c("dataset","year","kind"))),function(d)
    data.frame(d[1,c("dataset","year","kind")],as.list(vapply(d[c("later","joint","alt_later","alt_joint",
       "first_later","first_joint","second_later","second_joint")],
      weighted.mean,numeric(1),w=d$n)))))
  study <- aggregate(cbind(later,joint,alt_later,alt_joint,first_later,first_joint,
                          second_later,second_joint)~dataset+kind,years,mean)
  actual <- subset(read.csv("docs/transferable-new-studies.csv"),batch=="direct")
  for(task in c("later","joint")){
    a <- subset(actual,mode==task)
    stopifnot(max(abs(study[[task]]-(a$gamma-a$stable)[match(study$dataset,a$dataset)]))<1e-9)
  }
  study$cluster <- ifelse(study$dataset=="common_loon","Wisconsin","Kalahari")
  z <- do.call(rbind,lapply(split(study,study$kind),function(s){
    # Explicit post-hoc witnesses to impossibility, not estimated probabilities.
    v <- if(s$kind[1]=="same").25 else .84
    u <- if(s$kind[1]=="same").21 else .68
    rr <- ifelse(s$cluster=="Wisconsin",v,u)
    risk <- function(col)mean(rr*s[[col]]+(1-rr)*s[[paste0("alt_",col)]])
    data.frame(kind=s$kind[1],Wisconsin=v,Kalahari=u,
       probability=v*u,later=risk("later"),joint=risk("joint"))
  }))
  print(study,digits=5,row.names=FALSE)
  print(z,digits=8,row.names=FALSE)
  stopifnot(all(z$probability>.05),all(z$later<0),all(z$joint<0))
  write.csv(study,"docs/transferable-joint-alternatives.csv",row.names=FALSE)
  write.csv(z,"docs/transferable-joint-null.csv",row.names=FALSE)
}
if(sys.nframe()==0L)st_counter()
