# Consolidated design, exact subset recovery and streaming paired SKR.
# Requires trait_robustness_core.R and the compiled kernel.
tc_design<-function(nom,ref,B,seed){
 perm<-tr_draws(nom,ref,B,seed);bits<-2^(seq_len(nom)-1L)
 # apply above returns ref x B; as.integer(t(.)) would be column-major;
 # use row-wise flattened prefix masks, with draw as outer index.
 prefix<-t(apply(matrix(bits[perm],nrow=B,ncol=ref),1,cumsum))
 sel<-as.integer(as.vector(t(prefix)));r<-rep(as.integer(rowSums(matrix(bits[perm],nrow=B))),each=ref)
 dk<-rep(seq_len(ref),B)
 if(nom==ref){
  ma<-seq_len(2^nom-1L);mb<-rep(2^nom-1L,length(ma))
  k<-rowSums(sapply(seq_len(nom),function(j)bitwAnd(ma,as.integer(bits[j]))>0))
  list(a=ma,b=as.integer(mb),k=k,eval=seq_along(ma),eval_k=k,draw=match(sel,ma),draw_k=dk,perm=perm,design="exact_subsets")
 }else{
  key<-sel+r*(2^nom);u<-!duplicated(key);ix<-match(key,key[u])
  list(a=sel[u],b=r[u],k=dk[u],eval=ix,eval_k=dk,draw=ix,draw_k=dk,perm=perm,design="random_nested")
 }
}
tc_metrics<-function(q){
 # Signed and absolute moment errors; exact distances/coverage and feasibility.
 q[, `:=`(skew_error=skew-ref_skew,kurt_error=kurt-ref_kurt,gap_error=gap-ref_gap,
  skew_raw_error=skew_raw-ref_skew_raw,kurt_raw_error=kurt_raw-ref_kurt_raw)]
 q[, `:=`(skew_MAE=abs(skew_error),kurt_MAE=abs(kurt_error),gap_MAE=abs(gap_error),skew_raw_MAE=abs(skew_raw_error),kurt_raw_MAE=abs(kurt_raw_error))]
 q
}
tc_metric_names<-c("w1","w2","ks","w1_native","w2_native","bin_weight","bin_inc","range_weight","low_tail","high_tail","skew_error","kurt_error","gap_error","skew_raw_error","kurt_raw_error","skew_MAE","kurt_MAE","gap_MAE","skew_raw_MAE","kurt_raw_MAE","med_error","iqr_error","q10_error","q90_error","q05_error","q95_error","n","n_ref","levels")
tc_summary_site<-function(q,by="k",extra=character()){
 # Per-site median conditional on finite values; probabilities on every draw.
 q[,c(lapply(.SD,tr_median),list(p_valid=mean(is.finite(w1_native)),p_w1=mean(is.finite(w1)&w1<=.1),p_w2=mean(is.finite(w2)&w2<=.1),p_ks=mean(is.finite(ks)&ks<=.1),p_SK=mean(is.finite(skew_error)&abs(skew_error)<=.25&is.finite(kurt_error)&abs(kurt_error)<=.5),p_SK_raw=mean(is.finite(skew_raw_error)&abs(skew_raw_error)<=.25&is.finite(kurt_raw_error)&abs(kurt_raw_error)<=.5),p_moments=mean(is.finite(skew)&is.finite(ref_skew)),p_ref_moments=mean(is.finite(ref_skew)),evaluations=.N)),by=by,.SDcols=c(tc_metric_names,extra)]
}
tc_summary_aggregate<-function(q,by){
 cols<-intersect(names(q),c(tc_metric_names,"available","requested","actual","taxa","pair_delta_w1","pair_delta_w2","pair_delta_ks","pair_delta_skew_MAE","pair_delta_kurt_MAE","pair_delta_skew_raw_MAE","pair_delta_kurt_raw_MAE","matched_random_w1","matched_random_kurt_MAE","matched_prop_w1","matched_prop_kurt_MAE"))
 probs<-grep("^p_",names(q),value=TRUE)
 q[,c(list(n_sites=.N),lapply(as.list(.SD)[cols],tr_median),lapply(as.list(.SD)[probs],tr_mean),list(median_evaluations=as.numeric(median(evaluations)))),by=by,.SDcols=c(cols,probs)]
}
# Streaming sufficient statistics for paired regressions K ~ S^2, same
# informative stations in both fits. Tracks >=3 distinct x values as well.
tc_new_skr<-function()new.env(hash=TRUE,parent=emptyenv())
tc_add_skr<-function(env,meta,q,k,scale){
 stopifnot(nrow(q)==length(k))
 key<-paste(c(unlist(meta,use.names=FALSE),scale),collapse="\037")
 if(scale=="log"){s<-q$skew;kurt<-q$kurt;rs<-q$ref_skew;rk<-q$ref_kurt}
 else{s<-q$skew_raw;kurt<-q$kurt_raw;rs<-q$ref_skew_raw;rk<-q$ref_kurt_raw}
 valid<-is.finite(s)&is.finite(kurt)&is.finite(rs)&is.finite(rk)
 x<-s*s;y<-kurt;rx<-rs*rs;ry<-rk
 if(!exists(key,env,inherits=FALSE)){
  n<-length(k);a<-list(meta=meta,k=k,scale=scale,sums=matrix(0,n,10),first=matrix(NA_real_,n,2),second=matrix(NA_real_,n,2),third=matrix(FALSE,n,2))
 }else a<-get(key,env,inherits=FALSE)
 stopifnot(identical(a$k,k))
 a$sums[,10]<-a$sums[,10]+as.integer(is.finite(rs)&is.finite(rk))
 ix<-which(valid)
 if(length(ix)){
  a$sums[ix,1:9]<-a$sums[ix,1:9,drop=FALSE]+cbind(1,x[ix],y[ix],x[ix]^2,x[ix]*y[ix],rx[ix],ry[ix],rx[ix]^2,rx[ix]*ry[ix])
  for(j in 1:2){
   z<-if(j==1)x else rx
   n1<-ix[is.na(a$first[ix,j])];a$first[n1,j]<-z[n1]
   different<-ix[z[ix]!=a$first[ix,j]]
   n2<-different[is.na(a$second[different,j])];a$second[n2,j]<-z[n2]
   n3<-different[!is.na(a$second[different,j])&z[different]!=a$second[different,j]];a$third[n3,j]<-TRUE
  }
 }
 assign(key,a,env)
}
tc_skr_output<-function(env){
 quant<-function(x,p)if(any(is.finite(x)))unname(quantile(x[is.finite(x)],p))else NA_real_
 rbindlist(lapply(ls(env,all.names=TRUE),function(key){
  a<-get(key,env);m<-a$sums;n<-m[,1];b<-r<-i<-ri<-rep(NA_real_,length(n))
  dx<-m[,4]-m[,2]^2/pmax(n,1);dr<-m[,8]-m[,6]^2/pmax(n,1)
  ok<-n>=10&a$third[,1]&a$third[,2]&dx>1e-14&dr>1e-14
  b[ok]<-(m[ok,5]-m[ok,2]*m[ok,3]/n[ok])/dx[ok];r[ok]<-(m[ok,9]-m[ok,6]*m[ok,7]/n[ok])/dr[ok]
  i[ok]<-(m[ok,3]-b[ok]*m[ok,2])/n[ok];ri[ok]<-(m[ok,7]-r[ok]*m[ok,6])/n[ok]
  q<-data.table(k=a$k,n_pairs=n,n_ref=m[,10],slope=b,ref_slope=r,delta=b-r,intercept=i,ref_intercept=ri,delta_intercept=i-ri)
  ans<-q[,.(draws=.N,n_valid=sum(is.finite(delta)),median_pairs=median(n_pairs),median_ref_informative=median(n_ref),median_slope=tr_median(slope),median_reference_slope=tr_median(ref_slope),median_delta_slope=tr_median(delta),p25_delta_slope=quant(delta,.25),p75_delta_slope=quant(delta,.75),median_intercept=tr_median(intercept),median_ref_intercept=tr_median(ref_intercept),median_delta_intercept=tr_median(delta_intercept)),by=k]
  ans[,scale:=a$scale];for(nm in names(a$meta))ans[,(nm):=a$meta[[nm]]];ans
 }),fill=TRUE)
}
tc_eval_curve<-function(a,b,design,sc,metadata,acc,countsA=NULL,countsB=NULL,same=FALSE){
 z<-tr_align(a,b)
 if(is.null(countsA))countsA<-colSums(z$a);if(is.null(countsB))countsB<-colSums(z$b)
 q<-tc_metrics(as.data.table(tc_eval_pairs(z$grid,z$a,z$b,design$a,design$b,countsA,countsB,sc$scale,sc$cuts,same)))
 q$k<-design$k
 summary<-tc_summary_site(q[design$eval],by="k")
 for(nm in names(metadata))summary[,(nm):=metadata[[nm]]]
 summary[,design:=design$design]
 dr<-q[design$draw]
 for(s in c("log","raw"))tc_add_skr(acc,metadata,dr,design$draw_k,s)
 summary
}
# Species-specific training distributions, held-out spatial block excluded.
tc_train_weighted<-function(pool,held){
 z<-copy(pool[block!=held,.(block,taxon,mass)])
 z[,nw:=.N,by=.(taxon,block)]
 split(z,by="taxon",keep.by=FALSE)
}
tc_train_eligible<-function(train,minimum){
 names(train)[vapply(train,function(z)nrow(z)>=minimum&&uniqueN(z$block)>=2,logical(1))]
}
tc_predict<-function(site,train,nom,weighting){
 if(!nrow(site))return(list(S2=tr_matrix(numeric(),integer(),numeric(),nom),S4=tr_matrix(numeric(),integer(),numeric(),nom)))
 taxa<-unique(site$taxon);h<-lapply(taxa,function(t){
  z<-train[[t]];w<-if(weighting=="station")1/z$nw else rep(1,nrow(z));w<-w/sum(w)
  g<-data.table(x=log(z$mass),p=w)[,.(p=sum(p)),by=x][order(x)]
  list(grid=g$x,p=g$p,mean=sum(z$mass*w))
 })
 a<-site[,.(n=.N),by=.(taxon,unit)]
 grid<-sort(unique(unlist(lapply(h,`[[`,"grid"),use.names=FALSE)));M<-matrix(0,length(grid),nom)
 for(i in seq_along(taxa)){
  x<-h[[i]];idx<-match(x$grid,grid);u<-a[taxon==taxa[i]]
  for(j in seq_len(nrow(u)))M[idx,u$unit[j]]<-M[idx,u$unit[j]]+u$n[j]*x$p
 }
 S2<-tr_matrix(log(vapply(h,`[[`,numeric(1),"mean")[match(site$taxon,taxa)]),site$unit,rep(1,nrow(site)),nom)
 S4<-list(grid=grid,mat=M)
 cnt<-tabulate(site$unit,nbins=nom);stopifnot(max(abs(colSums(S4$mat)-cnt))<1e-8,max(abs(colSums(S2$mat)-cnt))<1e-8)
 list(S2=S2,S4=S4)
}
tc_full_pair<-function(a,b,sc,counts){
 z<-tr_align(a,b);mask<-as.integer(2^ncol(z$a)-1)
 tc_metrics(as.data.table(tc_eval_pairs(z$grid,z$a,z$b,mask,mask,counts,counts,sc$scale,sc$cuts,FALSE)))
}
# Matched comparisons vs random and proportional within identical capture
# draws and feasible design. Store comparisons conditional, feasibility separately.
tc_joint_summary<-function(q){
 q<-tc_metrics(as.data.table(q))
 by<-c("k","budget_id","strategy_id")
 ref<-q[strategy_id==1,.(draw,k,budget_id,r_w1=w1,r_w2=w2,r_ks=ks,r_sk=skew_MAE,r_ku=kurt_MAE,r_sr=skew_raw_MAE,r_kr=kurt_raw_MAE)]
 pro<-q[strategy_id==2,.(draw,k,budget_id,pr_w1=w1,pr_ku=kurt_MAE)]
 q[ref,on=.(draw,k,budget_id),`:=`(matched_random_w1=fifelse(feasible==1,i.r_w1,NA_real_),matched_random_kurt_MAE=fifelse(feasible==1,i.r_ku,NA_real_),
 pair_delta_w1=w1-i.r_w1,pair_delta_w2=w2-i.r_w2,pair_delta_ks=ks-i.r_ks,pair_delta_skew_MAE=skew_MAE-i.r_sk,pair_delta_kurt_MAE=kurt_MAE-i.r_ku,pair_delta_skew_raw_MAE=skew_raw_MAE-i.r_sr,pair_delta_kurt_raw_MAE=kurt_raw_MAE-i.r_kr)]
 q[pro,on=.(draw,k,budget_id),`:=`(matched_prop_w1=fifelse(feasible==1,i.pr_w1,NA_real_),matched_prop_kurt_MAE=fifelse(feasible==1,i.pr_ku,NA_real_))]
 a<-tc_summary_site(q,by,extra=c("available","requested","actual","taxa","pair_delta_w1","pair_delta_w2","pair_delta_ks","pair_delta_skew_MAE","pair_delta_kurt_MAE","pair_delta_skew_raw_MAE","pair_delta_kurt_raw_MAE","matched_random_w1","matched_random_kurt_MAE","matched_prop_w1","matched_prop_kurt_MAE"))
 b<-q[,.(p_feasible=mean(feasible),p_budget_used=mean(feasible==1&actual==requested),p_census=mean(feasible==1&actual==available),p_random_better=if(any(is.finite(pair_delta_w1)))mean(pair_delta_w1[is.finite(pair_delta_w1)]>0)else NA_real_),by=by]
 list(summary=merge(a,b,by=by),draws=q)
}
