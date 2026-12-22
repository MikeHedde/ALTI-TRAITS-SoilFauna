# Weighted empirical distributions, exact distances and explicitly gated higher moments.
suppressPackageStartupMessages(library(data.table))
tr_median <- function(x) if(any(is.finite(x))) median(x[is.finite(x)]) else NA_real_
tr_mean <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
tr_quantile <- function(x,w,p) {
 if(!length(x)||sum(w)<=0)return(rep(NA_real_,length(p)))
 if(is.unsorted(x)){o<-order(x);x<-x[o];w<-w[o]};keep<-w>0;x<-x[keep];w<-w[keep]
 cs<-cumsum(w)/sum(w); cs[length(cs)]<-1
 x[pmin(length(x),findInterval(p,cs,left.open=TRUE)+1L)]
}
tr_scale <- function(x,w=rep(1,length(x))) {
 ok<-is.finite(x)&is.finite(w)&w>0; x<-x[ok];w<-w[ok]
 if(!length(x))return(list(scale=NA_real_,cuts=c(-Inf,Inf)))
 # This scale is inverse-ECDF IQR; keep it labelled, not the legacy type-8 IQR.
 q<-tr_quantile(x,w,seq(0,1,.1)); iq<-diff(tr_quantile(x,w,c(.25,.75)))
 list(scale=as.numeric(iq),cuts=c(-Inf,sort(unique(q[2:10])),Inf))
}
# Weighted empirical transport (inverse-CDF integral); KS via CDF.
tr_dist <- function(x,a,b,scale) {
 if(sum(a)<=0||sum(b)<=0)return(c(w1=NA_real_,w2=NA_real_,ks=NA_real_,w1_native=NA_real_,w2_native=NA_real_))
 aa<-a/sum(a);bb<-b/sum(b)
 if(identical(aa,bb))return(c(w1=if(is.finite(scale)&&scale>0)0 else NA_real_,w2=if(is.finite(scale)&&scale>0)0 else NA_real_,ks=0,w1_native=0,w2_native=0))
 ca<-cumsum(aa);cb<-cumsum(bb);ca[length(ca)]<-cb[length(cb)]<-1
 w1<-if(length(x)>1)sum(diff(x)*abs(head(ca-cb,-1)))else 0
 # Remove duplicate CDF steps before quantile interval integration; midpoint avoids endpoints.
 ia<-which(aa>0);ib<-which(bb>0);qa<-ca[ia];qb<-cb[ib]
 br<-sort(unique(c(0,qa,qb,1)));dx<-diff(br);mid<-head(br,-1)+dx/2
 u<-x[ia[pmin(length(ia),findInterval(mid,qa)+1L)]]
 v<-x[ib[pmin(length(ib),findInterval(mid,qb)+1L)]]
 w2<-sqrt(sum(dx*(u-v)^2))
 c(w1=if(is.finite(scale)&&scale>0)w1/scale else NA_real_,
   w2=if(is.finite(scale)&&scale>0)w2/scale else NA_real_,ks=max(abs(ca-cb)),
   w1_native=w1,w2_native=w2)
}
# Pearson moments (not excess kurtosis, no finite-sample bias correction).
tr_mom <- function(x,w,n,min_n=10L) {
 keep<-w>0; z<-x[keep];p<-w[keep];levels<-length(z)
 if(!levels)return(c(skew=NA_real_,kurt=NA_real_,gap=NA_real_,mean=NA_real_,sd=NA_real_,levels=0))
 p<-p/sum(p);mu<-sum(p*z);v<-sum(p*(z-mu)^2)
 # Empirical moments for inference screened separately; 2-level degeneracy not evidence.
 if(!is.finite(v)||v<=0||n<min_n||levels<3L)
  return(c(skew=NA_real_,kurt=NA_real_,gap=NA_real_,mean=mu,sd=sqrt(v),levels=levels))
 q<-(z-mu)/sqrt(v);s<-sum(p*q^3);k<-sum(p*q^4)
 c(skew=s,kurt=k,gap=max(0,k-s*s-1),mean=mu,sd=sqrt(v),levels=levels)
}
# Grid sorted unique log traits, weights from real observed units or S4 prediction.
tr_matrix <- function(value,unit,weight,nom) {
 ok<-is.finite(value)&weight>0&is.finite(weight)&unit>=1&unit<=nom
 x<-sort(unique(value[ok])); M<-matrix(0,length(x),nom)
 if(length(x)){
   a<-data.table(v=value[ok],u=unit[ok],w=weight[ok])[,.(w=sum(w)),by=.(v,u)]
   M[cbind(match(a$v,x),a$u)]<-a$w
 }
 list(grid=x,mat=M)
}
tr_align <- function(a,b) {
 grid<-sort(unique(c(a$grid,b$grid)))
 mm<-function(z){M<-matrix(0,length(grid),ncol(z$mat));if(length(z$grid))M[match(z$grid,grid),]<-z$mat;M}
 list(grid=grid,a=mm(a),b=mm(b))
}
tr_pair <- function(grid,a,b,scale,cuts,n_a=sum(a),n_b=sum(b),min_n=10L) {
 A<-tr_mom(grid,a,n_a,min_n); B<-tr_mom(grid,b,n_b,min_n)
 AR<-tr_mom(exp(grid),a,n_a,min_n); BR<-tr_mom(exp(grid),b,n_b,min_n)
 d<-tr_dist(grid,a,b,scale); q<-tr_quantile(grid,a,c(.05,.1,.25,.5,.75,.9,.95));r<-tr_quantile(grid,b,c(.05,.1,.25,.5,.75,.9,.95))
 good<-sum(a)>0&&sum(b)>0
 functional<-if(good){
  bin<-findInterval(grid,cuts,all.inside=TRUE)
  covered<-unique(bin[a>0]);ref<-unique(bin[b>0])
  c(bin_weight_recovered=sum(b[bin%in%covered])/sum(b),bin_incidence_recovered=length(intersect(covered,ref))/length(ref),
    range_weight_recovered=sum(b[grid>=min(grid[a>0])&grid<=max(grid[a>0])])/sum(b),
    low_tail_fraction=sum(b[grid<min(grid[a>0])])/sum(b),high_tail_fraction=sum(b[grid>max(grid[a>0])])/sum(b))
 }else setNames(rep(NA_real_,5),c("bin_weight_recovered","bin_incidence_recovered","range_weight_recovered","low_tail_fraction","high_tail_fraction"))
 c(d,functional,n_a=n_a,n_b=n_b,levels_a=A["levels"],levels_b=B["levels"],
   ref_skew=B["skew"],ref_kurt=B["kurt"],ref_gap=B["gap"],
   skew=A["skew"],kurt=A["kurt"],gap=A["gap"],skew_error=A["skew"]-B["skew"],kurt_error=A["kurt"]-B["kurt"],gap_error=A["gap"]-B["gap"],
   skew_raw_error=AR["skew"]-BR["skew"],kurt_raw_error=AR["kurt"]-BR["kurt"],
   med_error=abs(q[4]-r[4]),iqr_error=abs(diff(q[c(3,5)])-diff(r[c(3,5)])),q10_error=abs(q[2]-r[2]),q90_error=abs(q[6]-r[6]),
   q05_error=abs(q[1]-r[1]),q95_error=abs(q[7]-r[7]))
}
# remove name concatenation from named scalar values in R c().
tr_names <- function(v) {names(v)<-sub("\\..*$","",names(v)); v}
tr_draws <- function(nom,ref,B,seed) {
 set.seed(seed);t(replicate(B,sample.int(nom,ref)))
}
# Direct site-excluded species empirical distributions, observed individuals only.
# Species absence in training is unresolved, never silently filled. Exclude all
# records of the held-out spatial station, not just its year.
tr_train <- function(pool,held) {
 train<-pool[block!=held]
 split(train$mass,train$taxon)
}
tr_s4_matrix <- function(site,train,nom) {
 stopifnot(all(site$taxon%in%names(train)))
 # Histogram each species once; exact empirical support and probability.
 a<-site[,.(n=.N),by=.(taxon,unit)]
 species<-unique(a$taxon)
 h<-lapply(species,function(t){v<-log(train[[t]]);x<-sort(unique(v));list(grid=x,p=tabulate(match(v,x),nbins=length(x))/length(v))})
 grid<-sort(unique(unlist(lapply(h,`[[`,"grid"),use.names=FALSE)))
 M<-matrix(0,length(grid),nom)
 for(i in seq_along(species)){
  x<-h[[i]];idx<-match(x$grid,grid);u<-a[taxon==species[i]]
  for(j in seq_len(nrow(u)))M[idx,u$unit[j]]<-M[idx,u$unit[j]]+u$n[j]*x$p
 }
 list(grid=grid,mat=M)
}
# Representative unit outcomes; shared nested random permutations across k.
tr_curve <- function(a,b,perms,scale,cuts,countsA=NULL,countsB=NULL) {
 z<-tr_align(a,b);nom<-ncol(z$a);B<-nrow(perms);ref<-ncol(perms)
 if(is.null(countsA))countsA<-colSums(z$a)
 if(is.null(countsB))countsB<-colSums(z$b)
 # Cache exact evaluated subsets (only 63 nonempty subsets for six units).
 cache<-new.env(hash=TRUE,parent=emptyenv())
 bits<-2^(seq_len(nom)-1);rr<-vector("list",ref*B);i<-0L
 for(j in seq_len(B)){
  r<-perms[j,];rb<-sum(bits[r]);wb<-rowSums(z$b[,sort(r),drop=FALSE]);nb<-sum(countsB[r]);sa<-0
  for(k in seq_len(ref)){
   u<-r[k];sa<-sa+bits[u];i<-i+1L
   key<-paste0(sa,"_",rb)
   if(exists(key,envir=cache,inherits=FALSE)){v<-get(key,envir=cache,inherits=FALSE)}else{
    idx<-sort(r[seq_len(k)]);wa<-rowSums(z$a[,idx,drop=FALSE]);na<-sum(countsA[idx])
    v<-tr_names(tr_pair(z$grid,wa,wb,scale,cuts,na,nb));assign(key,v,envir=cache)
   }
   rr[[i]]<-c(k=k,draw=j,v)
  }
 }
 as.data.table(do.call(rbind,rr))
}
tr_skr <- function(r,min_sites=10L) {
 # Same evaluable stations for both curves in each draw; estimates not causal
 # (Pearson inequality mechanically couples S^2 and K).
 r[,{
  a<-is.finite(skew)&is.finite(kurt)&is.finite(ref_skew)&is.finite(ref_kurt)
  n<-sum(a); b1<-b0<-c(NA_real_,NA_real_)
  if(n>=min_sites&&uniqueN(skew[a]^2)>=3L&&uniqueN(ref_skew[a]^2)>=3L){
   b1<-coef(lm(kurt[a]~I(skew[a]^2)));b0<-coef(lm(ref_kurt[a]~I(ref_skew[a]^2)))
  }
  .(n_pairs=n,n_reference_informative=sum(is.finite(ref_skew)&is.finite(ref_kurt)),intercept=unname(b1[1]),slope=unname(b1[2]),ref_intercept=unname(b0[1]),ref_slope=unname(b0[2]),delta_intercept=unname(b1[1]-b0[1]),delta_slope=unname(b1[2]-b0[2]))
 },by=.(group,method,frame,reference,support,scenario,comparison,k,draw)]
}
tr_allocate <- function(N,n,priority) {
 if(n<length(N)||n>sum(N))return(NULL)
 size<-rep(1L,length(N))
 for(j in seq_len(n-length(N))){
  p<-priority/(size+1);p[size>=N]<- -Inf
  if(!any(is.finite(p)))stop("allocation exhausted")
  ix<-which.max(p);size[ix]<-size[ix]+1L
 }
 size
}
tr_measure <- function(site,train,n_draws=25L,seed=1L,scale,cuts) {
 set.seed(seed);N<-nrow(site);if(N<30)return(NULL)
 idx<-split(seq_len(N),site$taxon);Ns<-lengths(idx);sds<-sapply(names(idx),function(t){v<-train[[t]];if(length(v)>=5)sd(log(v))else NA_real_})
 sds[!is.finite(sds)|sds<=0]<-1 # explicit proportional fallback for sparse training
 grid<-sort(unique(log(site$mass)));ref<-tabulate(match(log(site$mass),grid),nbins=length(grid))
 out<-list()
 for(n in c(5L,10L,20L,30L)){
  for(st in c("random","stratified_proportional","stratified_training_SD")){
   if(st!="random"&&n<length(Ns))next
   if(st!="random")alloc<-tr_allocate(Ns,n,if(st=="stratified_proportional")Ns else Ns*sds)
   for(b in seq_len(n_draws)){
    if(st=="random"){sel<-sample.int(N,n);weights<-rep(1,n)}else{
     sel<-unlist(Map(function(x,m)x[sample.int(length(x),m)],idx,alloc),use.names=FALSE)
     weights<-rep(Ns/alloc,alloc)
    }
    a<-numeric(length(grid));v<-match(log(site$mass[sel]),grid);x<-rowsum(weights,v,reorder=FALSE);a[as.integer(rownames(x))]<-x[,1]
    out[[length(out)+1L]]<-c(n=n,draw=b,matched_feasible=as.integer(n>=length(Ns)),tr_names(tr_pair(grid,a,ref,scale,cuts,n,N)))
    names(out)[length(out)]<-st
   }
  }
 }
 rbindlist(lapply(seq_along(out),function(j)cbind(data.table(strategy=names(out)[j]),as.data.table(as.list(out[[j]])))))
}
# Zero-truncated binomial repeat detection among observed taxon-positive
# sites. This conditions on recorded positivity; no occupancy/abundance claim.
tr_detection_fit <- function(y,n,min_sites=7L) {
 if(length(y)<min_sites||sum(y>=2)<2||any(y<=0|y>n))return(c(p=NA_real_,logit=NA_real_,se=NA_real_))
 fun<-function(l){p<-plogis(l);-sum(dbinom(y,n,p,log=TRUE)-log(-expm1(n*log1p(-p))))}
 fit<-optimize(fun,c(-8,8)); l<-fit$minimum;h<-.001
 curv<-(fun(l+h)+fun(l-h)-2*fun(l))/h^2
 if(!is.finite(curv)||curv<=0||abs(l)>7.8||1/sqrt(curv)>3)return(c(p=NA_real_,logit=NA_real_,se=NA_real_))
 c(p=plogis(l),logit=l,se=1/sqrt(curv))
}
