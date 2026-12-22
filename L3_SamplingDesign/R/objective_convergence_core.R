# Exact nested-unit diagnostics across objectives; no station records exported.
oc_thresholds<-c(Hill_q0=.1,Hill_q1=.1,Hill_q2=.1,bin_coverage=.1,
 W1=.1,W2=.1,KS=.1,W1_count_scale=.1,mean_log=.1,var_log=.1,
 skew_log=.25,kurt_log=.5,SK_log=1,skew_raw=.25,kurt_raw=.5,SK_raw=1)
oc_rank_metrics<-c("Hill_q0","Hill_q1","Hill_q2","mean_log","var_log","skew_log","kurt_log","skew_raw","kurt_raw")
oc_masks<-function(n){
 stopifnot(n>=1,n<=10)
 m<-seq_len(2^n-1L);b<-sapply(seq_len(n),function(i)bitwAnd(m,2^(i-1L))>0)
 storage.mode(b)<-"double";list(mask=m,select=t(b),k=rowSums(b))
}
oc_matrix<-function(x,nom){
 tr_matrix(log(x$trait),x$unit,x$count,nom)
}
oc_hill<-function(M){
 N<-colSums(M);p<-sweep(M,2,pmax(N,1),"/")
 L<-p;L[p>0]<-log(p[p>0]);L[p==0]<-0
 q<-rbind(Hill_q0=colSums(M>0),Hill_q1=exp(-colSums(p*L)),Hill_q2=1/pmax(colSums(p*p),.Machine$double.eps))
 q[,N==0]<-NA_real_;q
}
oc_site<-function(counted,trait,nom,scale,count_scale,masks){
 # counted = observed identified/unidentified counts; trait can be a distinct
 # measured-only or BETSI-matched stream, but always same sampled units.
 A<-oc_matrix(trait,nom);P<-A$mat%*%masks$select
 tx<-copy(counted[!is.na(taxon)&taxon!=""])
 X<-tr_matrix(match(tx$taxon,sort(unique(tx$taxon))),tx$unit,tx$count,nom)
 tax<-oc_hill(X$mat%*%masks$select)
 n<-colSums(P);cnt<-colSums(A$mat);q<-as.data.table(tc_eval_pairs(A$grid,A$mat,A$mat,masks$mask,rep.int(tail(masks$mask,1),length(masks$mask)),cnt,cnt,scale$scale,scale$cuts,TRUE))
 w<-sweep(P,2,pmax(n,1),"/");mu<-as.numeric(crossprod(A$grid,w))
 va<-pmax(0,as.numeric(crossprod(A$grid^2,w))-mu^2);mu[n==0]<-NA_real_;va[n==0]<-NA_real_
 vals<-rbind(tax,mean_log=mu,var_log=va,skew_log=q$skew,kurt_log=q$kurt,skew_raw=q$skew_raw,kurt_raw=q$kurt_raw)
 e<-matrix(NA_real_,length(oc_thresholds),nrow(q),dimnames=list(names(oc_thresholds),NULL))
 full<-nrow(q);ref<-vals[,full]
 for(v in rownames(tax))if(is.finite(ref[v])&&ref[v]>0)e[v,]<-abs(vals[v,]/ref[v]-1)
 informative<-q$ref_levels[1]>=2
 if(informative){
  e["bin_coverage",]<-1-q$bin_weight;e["W1",]<-q$w1;e["W2",]<-q$w2;e["KS",]<-q$ks
  if(is.finite(count_scale)&&count_scale>0)e["W1_count_scale",]<-q$w1_native/count_scale
  if(is.finite(scale$scale)&&scale$scale>0){
   e["mean_log",]<-abs(mu-ref["mean_log"])/scale$scale;e["var_log",]<-abs(va-ref["var_log"])/scale$scale^2
  }
 }
 for(v in c("skew_log","kurt_log","skew_raw","kurt_raw"))e[v,]<-abs(vals[v,]-ref[v])
 e["SK_log",]<-pmax(e["skew_log",]/.25,e["kurt_log",]/.5)
 e["SK_raw",]<-pmax(e["skew_raw",]/.25,e["kurt_raw",]/.5)
 # Lower moments are rank-evaluable even if the local reference is degenerate,
 # but rank requires>=3 distinct values across sites; distance excludes such refs.
 list(error=e,values=vals,ref=ref,ref_ok=is.finite(e[,full]),n_ref=tail(n,1),n_identified=sum(tx$count),n_count=sum(counted$count))
}
oc_site_summary<-function(result,masks,multipliers=c(.5,1,2)){
 n<-length(masks$k);nm<-names(oc_thresholds)
 d<-data.table(metric=rep(nm,each=n),k=rep(masks$k,length(nm)),v=as.vector(t(result$error)),ref_ok=rep(result$ref_ok,each=n))
 d[,{
  th<-oc_thresholds[metric[1]]*multipliers;ok<-ref_ok[1]
  list(multiplier=multipliers,threshold=unname(th),ref_ok=ok,valid=mean(is.finite(v)),error=tr_median(v),
    p=if(ok)vapply(th,function(t)mean(is.finite(v)&v<=t+1e-12),numeric(1))else NA_real_)
 },by=.(metric,k)]
}
oc_boot_weights<-function(block,B,seed){
 set.seed(seed);u<-unique(block);ix<-match(block,u)
 W<-vapply(seq_len(B),function(i)tabulate(sample.int(length(u),length(u),TRUE),nbins=length(u)),integer(length(u)))
 # vapply drops dimensions for one block
 matrix(W,nrow=length(u))[ix,,drop=FALSE]
}
oc_ci<-function(x,W){
 ok<-is.finite(x);if(sum(ok)<10)return(c(NA_real_,NA_real_))
 den<-colSums(W[ok,,drop=FALSE]);p<-as.numeric(crossprod(x[ok],W[ok,,drop=FALSE]))/den
 if(!any(is.finite(p)))return(c(NA_real_,NA_real_))
 unname(quantile(p[is.finite(p)],c(.025,.975)))
}
oc_aggregate<-function(s,site_ids,blocks,B,seed){
 W<-oc_boot_weights(blocks,B,seed);s[,site_index:=match(site,site_ids)]
 s[,{
  x<-rep(NA_real_,length(site_ids));x[site_index]<-p
  ci<-oc_ci(x,W);ok<-is.finite(x)
  list(n_sites=.N,n_ref=sum(ref_ok),n_blocks=uniqueN(blocks[site_index]),n_ref_blocks=uniqueN(blocks[site_index][ref_ok]),p_success=tr_mean(p),
   p_success_all=sum(p,na.rm=TRUE)/.N,p_valid=mean(valid),median_error=tr_median(error),site_q25=if(any(ok))unname(quantile(x[ok],.25))else NA_real_,
   site_q75=if(any(ok))unname(quantile(x[ok],.75))else NA_real_,
   boot_low=ci[1],boot_high=ci[2])
 },by=.(metric,k,multiplier,threshold)]
}
oc_rank_summary<-function(bank,refs,nom,B){
 # Each column is a common replicate of independent nested whole-unit draws.
 # rank and dispersion evaluated on exactly the common finite station pairs.
 out<-list()
 for(m in names(bank))for(k in seq_len(nom)){
  M<-bank[[m]][,seq(k,ncol(bank[[m]]),by=nom),drop=FALSE];r<-refs[,m]
  z<-vapply(seq_len(ncol(M)),function(b){
   x<-M[,b];ok<-is.finite(x)&is.finite(r);n<-sum(ok)
   if(n<10||length(unique(x[ok]))<3||length(unique(r[ok]))<3)return(c(n,NA_real_,NA_real_))
   c(n,cor(x[ok],r[ok],method="spearman"),sd(x[ok])/sd(r[ok]))
  },numeric(3))
  valid<-is.finite(z[2,]);q<-if(any(valid))quantile(z[2,valid],c(.25,.75))else c(NA_real_,NA_real_)
  out[[length(out)+1L]]<-data.table(metric=m,k=k,draws=B,informative_draws=sum(valid),median_pairs=median(z[1,]),
    median_rho=tr_median(z[2,]),rho_q25=unname(q[1]),rho_q75=unname(q[2]),median_sd_ratio=tr_median(z[3,]))
 }
 rbindlist(out)
}
