# OLS sufficient statistics, paired finite support, explicitly descriptive.
ei_fit_bank<-function(x,y,ok,min_n=20L,min_levels=5L){
 stopifnot(identical(dim(x),dim(y)),identical(dim(x),dim(ok)))
 n<-colSums(ok);x0<-x;y0<-y;x0[!ok]<-0;y0[!ok]<-0
 sx<-colSums(x0);sy<-colSums(y0);xx<-colSums(x0*x0)-sx*sx/pmax(n,1)
 xy<-colSums(x0*y0)-sx*sy/pmax(n,1);yy<-colSums(y0*y0)-sy*sy/pmax(n,1)
 valid<-n>=min_n&xx>1e-12
 valid[valid]<-vapply(which(valid),function(i)length(unique(x[ok[,i],i]))>=min_levels,logical(1))
 b<-a<-rmse<-rep(NA_real_,length(n))
 b[valid]<-xy[valid]/xx[valid];a[valid]<-(sy[valid]-b[valid]*sx[valid])/n[valid]
 rmse[valid]<-sqrt(pmax(0,yy[valid]-b[valid]*xy[valid])/n[valid])
 list(n=n,b=b,a=a,rmse=rmse,valid=valid)
}
ei_stat<-function(x,f=median)if(any(is.finite(x)))as.numeric(f(x[is.finite(x)]))else NA_real_
ei_effect<-function(M,ref,pred,tol=.10,min_n=20L){
 B<-ncol(M);nr<-sum(is.finite(ref)&is.finite(pred));S<-nrow(M)
 full<-is.finite(ref)&is.finite(pred)
 sy<-sd(ref[full]);sx<-sd(pred[full])
 empty<-data.table::data.table(n_ref=nr,n_stations=S,draws=B,valid_draws=0L,median_pairs=NA_real_,
   beta_full=NA_real_,beta_paired=NA_real_,beta_sample=NA_real_,median_delta=NA_real_,q05_delta=NA_real_,q95_delta=NA_real_,
   p_error_le_tol=NA_real_,p_error_full_le_tol=NA_real_,p_same_sign=NA_real_,p_support=NA_real_,p_success_all=NA_real_)
 if(nr<min_n||!is.finite(sx)||sx<=0||!is.finite(sy)||sy<=0||length(unique(pred[full]))<5L)return(empty)
 x<-(pred-mean(pred[full]))/sx;y<-(ref-mean(ref[full]))/sy
 X<-matrix(x,S,B);Y<-matrix(y,S,B);F<-(M-mean(ref[full]))/sy
 ok<-is.finite(F)&is.finite(Y)&is.finite(X)
 a<-ei_fit_bank(X,F,ok,min_n);r<-ei_fit_bank(X,Y,ok,min_n)
 f<-ei_fit_bank(matrix(x,S,1),matrix(y,S,1),matrix(full,S,1),min_n)
 d<-a$b-r$b;df<-a$b-f$b;good<-is.finite(d);support<-a$n>=.8*nr
 data.table::data.table(n_ref=nr,n_stations=S,draws=B,valid_draws=sum(good),median_pairs=median(a$n),
   beta_full=f$b,beta_paired=ei_stat(r$b),beta_sample=ei_stat(a$b),median_delta=ei_stat(d),q05_delta=ei_stat(d,function(x)quantile(x,.05)),q95_delta=ei_stat(d,function(x)quantile(x,.95)),
   p_error_le_tol=ei_stat(abs(d)<=tol,mean),p_error_full_le_tol=ei_stat(abs(df)<=tol,mean),
   p_same_sign=if(is.finite(f$b)&&abs(f$b)>=.2)ei_stat(sign(a$b)==sign(f$b),mean)else NA_real_,
   p_support=mean(support),p_success_all=mean((good&support&abs(df)<=tol)%in%TRUE))
}
ei_skr<-function(S,K,rs,rk,scale){
 B<-ncol(S);n<-nrow(S);X<-S^2;R<-matrix(rs^2,n,B);Y<-matrix(rk,n,B)
 ok<-is.finite(X)&is.finite(K)&is.finite(R)&is.finite(Y);refok<-is.finite(rs)&is.finite(rk);nr<-sum(refok)
 a<-ei_fit_bank(X,K,ok,10,3);r<-ei_fit_bank(R,Y,ok,10,3);f<-ei_fit_bank(matrix(rs^2,n,1),matrix(rk,n,1),matrix(refok,n,1),10,3)
 ds<-a$b-r$b;di<-a$a-r$a;dr<-a$rmse-r$rmse;valid<-is.finite(ds)&is.finite(di)&is.finite(dr)
 support<-a$n>=.8*nr
 # Absolute illustrative tolerances on Pearson K ~ S^2:
 # slope 0.1, intercept 0.25, residual RMSE 0.5. No claim universal.
 ans<-lapply(c(.5,1,2),function(t){
   pass<-valid&support&is.finite(f$b)&abs(a$b-f$b)<=.1*t&abs(a$a-f$a)<=.25*t&abs(a$rmse-f$rmse)<=.5*t
   data.table::data.table(scale=scale,multiplier=t,draws=B,n_ref=nr,n_sites=n,valid_draws=sum(valid),median_pairs=median(a$n),
    reference_slope=f$b,reference_intercept=f$a,reference_rmse=f$rmse,
    paired_slope=ei_stat(r$b),sample_slope=ei_stat(a$b),sample_intercept=ei_stat(a$a),sample_rmse=ei_stat(a$rmse),
    delta_slope=ei_stat(ds),delta_intercept=ei_stat(di),delta_rmse=ei_stat(dr),
    abs_delta_slope=ei_stat(abs(ds)),abs_delta_intercept=ei_stat(abs(di)),abs_delta_rmse=ei_stat(abs(dr)),
    p_slope=ei_stat(abs(ds)<=.1*t,mean),p_intercept=ei_stat(abs(di)<=.25*t,mean),p_dispersion=ei_stat(abs(dr)<=.5*t,mean),
    p_support=mean(support),p_joint=if(is.finite(f$b))mean(pass%in%TRUE)else NA_real_)
 })
 data.table::rbindlist(ans)
}
# Reuse the compiled empirical moments, but compute only sampled masks.
ei_moment_bank<-function(z,nom,B,efforts,seed){
 n<-B*length(efforts);names0<-c("mean_log","var_log","skew_log","kurt_log","skew_raw","kurt_raw")
 if(!nrow(z))return(matrix(NA_real_,nrow=length(names0),ncol=n,dimnames=list(names0,NULL)))
 a<-tr_matrix(log(z$trait),z$unit,z$count,nom);p<-tr_draws(nom,nom,B,seed)
 bits<-2^(seq_len(nom)-1);idx<-t(apply(matrix(bits[p],B,nom),1,cumsum));ms<-as.integer(idx[,efforts,drop=FALSE])
 unique_ms<-unique(ms);sel<-t(sapply(unique_ms,function(x)as.numeric(bitwAnd(x,bits)>0)))
 weights<-a$mat%*%t(sel);N<-colSums(weights);w<-sweep(weights,2,pmax(N,1),"/")
 mu<-as.numeric(crossprod(a$grid,w));va<-pmax(0,as.numeric(crossprod(a$grid^2,w))-mu^2);mu[N==0]<-NA;va[N==0]<-NA
 sc<-tr_scale(a$grid,rowSums(a$mat));cnt<-colSums(a$mat)
 q<-as.data.table(tc_eval_pairs(a$grid,a$mat,a$mat,unique_ms,rep.int(2^nom-1L,length(unique_ms)),cnt,cnt,sc$scale,sc$cuts,TRUE))
 vals<-rbind(mean_log=mu,var_log=va,skew_log=q$skew,kurt_log=q$kurt,skew_raw=q$skew_raw,kurt_raw=q$kurt_raw)
 vals[,match(ms,unique_ms),drop=FALSE]
}
