# Development screens, using prior data only. These are exploratory,
# before the final all-outcome cap and exact scale derivative.
# D and T below are averages of sums of paired differences (km)
# across the 16 simple and 8 trend scenarios, respectively.
source("docs/block-evaluation.R");z<-block_data("fifth")
out<-list()
opts<-expand.grid(l=c(.003,.01,.03),wt=c(0,.25,1),group=c(.125,1,2),n=c(10,30),grid=c(13,34))
for(x in split(z,z$k)){
 g<-1+(x$rank-1)%%min(5,max(x$rank))
 for(i in c(0,sort(unique(g)))){
 tr<-if(i==0)x$rank%%2==1 else g!=i
 y<-x$distance[!tr];a<-.transfer_setup(x$distance[tr],1,x$group[tr],NULL,FALSE,1)
 gam<-transport_crps(.transport_fit(a,F,F),y)
 for(n in c(13,34)){
 h<-if(n==13).transport_basis(a$k) else .transport_basis(a$k,sort(c(seq(0,1,length.out=33),.99,.998)))
 b<-h$b;m<-.block_moments(a,F,F,h);o<-opts[opts$grid==n,]
 v<-sqrt(b); A<-qr.Q(qr(cbind(v,v*h$mu)),complete=T)[,-(1:2)]*v;B<-A%*%eigen(crossprod(A,h$H%*%A),symmetric=T)$vectors
 G<-drop(h$H%*%b);pj<-drop(crossprod(B,m$t-G));vv<-colSums((m$e%*%B)^2)
 M<-matrix(.transport_m(y*a$s$p/a$s$m,h),nrow=length(y));ne<-m$ne
 val<-sapply(seq_len(nrow(o)),function(j){
 sh<-pj^2/pmax(1e-30,pj^2+o$wt[j]*vv)
 d<-.transport_opt(h,G+drop(B%*%(pj*sh))/b,o$l[j]*(1+1/sqrt(ne))/sqrt(m$n))-b
 dh<-d*(ne-1)/(ne-1+o$group[j])*m$n/(m$n+o$n[j])
 sum(2*drop(M%*%dh)-a$s$p*sum(dh*(h$H%*%(2*b+dh))))
 })
 out[[length(out)+1]]<-data.frame(dataset=x$dataset[1],series=x$series[1],mode=if(i==0)'fixed' else 'cv',opt=as.integer(rownames(o)),gamma=if(i==0)mean(gam$gamma)/a$s$m else sum(gam$gamma),gain=if(i==0)val/length(y) else val*a$s$m)
 }
 }}
v<-aggregate(cbind(gamma,gain)~dataset+series+mode+opt,do.call(rbind,out),sum);v$x<-v$gain/v$gamma
u<-aggregate(cbind(gamma,gain,x)~dataset+mode+opt,v,mean)
ans<-do.call(rbind,lapply(split(u,u$opt),function(b){
 y<-subset(b,mode=='fixed');z<-subset(b,mode=='cv');data.frame(opts[b$opt[1],],cv=mean(z$x)*100,test=100*sum(y$gain)/sum(y$gamma),worst=min(y$x)*100)}))
print(head(ans[order(-ans$cv),],12),row.names=F);print(head(ans[order(-ans$test),],8),row.names=F);write.csv(ans,"docs/block-dev-grid.csv",row.names=F)
source("docs/block-time.R");a<-read_lyde()
jobs<-expand.grid(endpoint=c('lyde_present','lyde_established'),recent=c(T,F),cut=2021:2024,power=c("trend","estimate","1"),stringsAsFactors=FALSE)
lst<-lapply(seq_len(nrow(jobs)),function(i){
 j<-jobs[i,];d<-radial_events(a,j$endpoint);x<-d[d$year<=j$cut,];y<-d[d$year>j$cut,]
 trend<-j$power=="trend"
 a<-if(trend) trend_setup(x,j$recent) else .transfer_setup(x$d,x$t,NULL,x$year,j$recent,if(j$power=="1")1 else j$power)
 r<-if(trend)cohort_scale(x,y$t) else a$s$m*y$t^a$s$b
 h<-.transport_basis(a$k,sort(c(seq(0,1,length.out=33),.99,.998)))
 if(trend){z<-a$s$center;id<-a$id;w<-a$s$wt}else{z<-unlist(lapply(a$folds,'[[','z'));id<-rep(seq_along(a$folds),sapply(a$folds,function(s)length(s$z)));w<-.transfer_period(z,rep(1,length(z)),id,j$recent,1)$wt}
 mm<-ave(z,id,FUN=mean)
 y$z<-y$d/r
 M<-matrix(.transport_m(y$z,h),nrow=nrow(y)); b<-h$b;G<-drop(h$H%*%b)
 opts<-expand.grid(cen=c(0,.5,1,-.5),wt=c("equal","base","inv","size"),l=c(.008,.03),type=c("spec","emp"))
 u<-sapply(seq_len(nrow(opts)),function(k){
 o<-opts[k,];zz<-z/(1+(mm-1)*o$cen)
 ww<-switch(as.character(o$wt),equal=w/ave(w,id,FUN=sum),base=w,inv=w/ave(w,id,FUN=sum)^1.5,size=w*ave(w,id,FUN=sum))
 ww<-ww/sum(ww)
 g<-drop(rowsum(ww,id));R<-rowsum(.transport_m(zz,h)*ww,id)/g; t<-drop(crossprod(g,R));ne<-1/sum(g^2)
 e<-(R-rep(t,each=length(g)))*g/sqrt(1-1/ne); m<-list(t=t,e=e,n=length(z)*(.008/o$l)^2,ne=ne)
 dh<-if(o$type=="spec") {v<-sqrt(b);U<-qr.Q(qr(cbind(v,v*h$mu)),complete=TRUE)[,-(1:2)]*v;B<-U%*%eigen(crossprod(U,h$H%*%U),symmetric=TRUE)$vectors;pj<-drop(crossprod(B,t-G));noise<-colSums((e%*%B)^2);sh<-pj^2/pmax(1e-30,pj^2+noise);.transport_opt(h,G+drop(B%*%(pj*sh))/b,.008*(1+1/sqrt(ne))/sqrt(m$n))-b} else .transport_opt(h,t,o$l*(1+1/sqrt(ne))/sqrt(length(z)))-b
 dh<-dh*(ne-1)/(ne+1)*length(z)/(length(z)+12)
 gain<-r*(2*drop(M%*%dh)-sum(dh*(h$H%*%(2*b+dh))))
 c(frozen=if(j$cut==2021)sum(gain) else 0,roll=sum(gain[y$year==j$cut+1]))
 })
 data.frame(j,opts,t(u),row.names=NULL)
})
z<-do.call(rbind,lst)
v<-aggregate(cbind(roll,frozen)~endpoint+recent+power+cen+wt+l+type,z,sum)
out<-do.call(rbind,lapply(split(v,combo(v,c('cen','wt','l','type'))),function(x){b<-x$power=='trend';rr<-c(x$roll[b],x$frozen[b]);d<-c(x$roll[!b],x$frozen[!b]);data.frame(x[1,c('cen','wt','l','type')],n=sum(d>0),D=mean(d),nT=sum(rr>0),T=mean(rr))}))
print(head(out[order(-out$nT,-out$n),],14),row.names=FALSE);print(head(out[order(-out$n,-out$nT),],7),row.names=FALSE);write.csv(out,"docs/block-dev-time1.csv",row.names=FALSE)
source("docs/block-time.R");a<-read_lyde()
jobs<-expand.grid(endpoint=c('lyde_present','lyde_established'),recent=c(T,F),cut=2021:2024,power=c("trend","estimate","1"),stringsAsFactors=FALSE)
lst<-lapply(seq_len(nrow(jobs)),function(i){
 j<-jobs[i,];d<-radial_events(a,j$endpoint);x<-d[d$year<=j$cut,];y<-d[d$year>j$cut,]
 trend<-j$power=="trend"
 a<-if(trend) trend_setup(x,j$recent) else .transfer_setup(x$d,x$t,NULL,x$year,j$recent,if(j$power=="1")1 else j$power)
 r<-if(trend)cohort_scale(x,y$t) else a$s$m*y$t^a$s$b
 h<-.transport_basis(a$k,sort(c(seq(0,1,length.out=33),.99,.998)))
 if(trend){z<-a$s$center;id<-a$id;w<-a$s$wt}else{z<-unlist(lapply(a$folds,'[[','z'));id<-rep(seq_along(a$folds),sapply(a$folds,function(s)length(s$z)));w<-.transfer_period(z,rep(1,length(z)),id,j$recent,1)$wt}
 mm<-ave(z,id,FUN=mean)
 y$z<-y$d/r
 M<-matrix(.transport_m(y$z,h),nrow=nrow(y)); b<-h$b;G<-drop(h$H%*%b)
 opts<-expand.grid(weight=c('flat','base'),eta=c(0,1,2,4),trend=c(0,1),nuis=c("none","scale","both","disp"),type=c("spec","emp"))
 u<-sapply(seq_len(nrow(opts)),function(k){
 o<-opts[k,];zz<-z
 ww<-if(o$weight=="base")w else w/ave(w,id,FUN=sum)
 ww<-ww*2^((id-max(id))*o$trend)
  ww<-ww/sum(ww)
 g<-drop(rowsum(ww,id));R<-rowsum(.transport_m(zz,h)*ww,id)/g; t<-drop(crossprod(g,R));ne<-1/sum(g^2)
 e<-(R-rep(t,each=length(g)))*g/sqrt(1-1/ne); sig<-a$k
 gamma1<-function(k,g)diff(pgamma(h$q,k,rate=k/g))
 ds<-(gamma1(sig,1.001)-gamma1(sig,.999))/.002
 dk<-(gamma1(1.001*sig,1)-gamma1(.999*sig,1))/.002
 v<-sqrt(b);mat<-cbind(v,v*h$mu)
 if(o$nuis%in%c('scale','both'))mat<-cbind(mat,v*drop(h$H%*%ds))
 if(o$nuis%in%c('disp','both'))mat<-cbind(mat,v*drop(h$H%*%dk))
 U<-qr.Q(qr(mat),complete=T)[,-seq_len(ncol(mat))]*v
 B<-U%*%eigen(crossprod(U,h$H%*%U),symmetric=T)$vectors
 pj<-drop(crossprod(B,t-G));vv<-colSums((e%*%B)^2)
 sh<-pj^2/pmax(1e-30,pj^2+vv)
 pj<-sign(pj)*pmax(0,abs(pj)-o$eta*sqrt(vv))
 if(o$type=='spec')pj<-pj*sh
 dh<-.transport_opt(h,G+drop(B%*%pj)/b,.008*(1+1/sqrt(ne))/sqrt(length(z)))-b
  dh<-dh*(ne-1)/(ne+1)*length(z)/(length(z)+12)
 gain<-r*(2*drop(M%*%dh)-sum(dh*(h$H%*%(2*b+dh))))
 c(frozen=if(j$cut==2021)sum(gain) else 0,roll=sum(gain[y$year==j$cut+1]))
 })
 data.frame(j,opts,t(u),row.names=NULL)
})
z<-do.call(rbind,lst)
v<-aggregate(cbind(roll,frozen)~endpoint+recent+power+weight+eta+trend+nuis+type,z,sum)
out<-do.call(rbind,lapply(split(v,combo(v,c('weight','eta','trend','nuis','type'))),function(x){b<-x$power=='trend';rr<-c(x$roll[b],x$frozen[b]);d<-c(x$roll[!b],x$frozen[!b]);data.frame(x[1,c('weight','eta','trend','nuis','type')],n=sum(d>0),D=mean(d),nT=sum(rr>0),T=mean(rr))}))
print(head(out[order(-out$nT,-out$n),],14),row.names=FALSE);print(head(out[order(-out$n,-out$nT),],7),row.names=FALSE);write.csv(out,"docs/block-dev-time2.csv",row.names=FALSE)
