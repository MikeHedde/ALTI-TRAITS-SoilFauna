# Spatial occupancy pilot; all sites have K genuinely sampled spatial units.
# y is the number of positive monoliths, not an individual-abundance count.
# The likelihood is the single-season occupancy likelihood for exchangeable
# binary monolith histories (combinatorial constants cancel).
worm_occ_fit <- function(y,K=6L,X=matrix(1,length(y),1),Z=matrix(1,length(y),1)){
 stopifnot(length(y)==nrow(X),length(y)==nrow(Z),all(y%in%0:K),
           all(is.finite(X)),all(is.finite(Z)))
 nX<-ncol(X);nZ<-ncol(Z);pos<-y>0
 if(sum(pos)<5L||sum(y>=2L)<2L)return(list(status="too_few_repeated"))
 nll<-function(b){
   e<-drop(X%*%b[seq_len(nX)]);v<-drop(Z%*%b[nX+seq_len(nZ)])
   lp<-plogis(e,log.p=TRUE);lq<-plogis(e,lower.tail=FALSE,log.p=TRUE)
   ldet<-plogis(v,log.p=TRUE);lnodet<-plogis(v,lower.tail=FALSE,log.p=TRUE)
   z1<-lq[!pos];z2<-lp[!pos]+K*lnodet[!pos];m<-pmax(z1,z2)
   -sum(lp[pos]+y[pos]*ldet[pos]+(K-y[pos])*lnodet[pos])-sum(m+log(exp(z1-m)+exp(z2-m)))
 }
 pp<-max(.04,min(.95,mean(y[pos])/K-.06))
 psi<-max(.01,min(.95,mean(pos)/(-expm1(K*log1p(-pp)))))
 b0<-c(qlogis(psi),rep(0,nX-1),qlogis(pp),rep(0,nZ-1))
 fit<-tryCatch(optim(b0,nll,method="BFGS",hessian=TRUE,control=list(maxit=1000,reltol=1e-10)),error=function(e)NULL)
 if(is.null(fit)||fit$convergence!=0||any(!is.finite(fit$par)))return(list(status="failed"))
 H<-(fit$hessian+t(fit$hessian))/2
 v<-tryCatch(if(all(is.finite(H))&&min(eigen(H,symmetric=TRUE,only.values=TRUE)$values)>1e-6)solve(H)else NULL,error=function(e)NULL)
 if(is.null(v)||any(abs(fit$par)>10)||any(!is.finite(diag(v)))||any(diag(v)<=0)||
    sqrt(v[nX+1,nX+1])>3)return(list(status="unstable"))
 b<-fit$par; p<-plogis(drop(Z%*%b[nX+seq_len(nZ)])); psi<-plogis(drop(X%*%b[seq_len(nX)]))
 list(status="ok",b=b,V=v,logit_p=b[nX+1],se=sqrt(v[nX+1,nX+1]),
      p=p,psi=psi,p_reference=plogis(b[nX+1]),npar=length(b),
      nll=fit$value)
}
# Distribution over all k-of-K subsets in already observed positive stations.
# This is not occupancy-adjusted, and conditions on the full K-unit detection.
worm_observed_recovery<-function(r,k,K=6L){
 stopifnot(all(r%in%1:K),all(k%in%1:K))
 1-choose(K-r,k)/choose(K,k)
}
# Sensitivity: occupied-site encounter probabilities vary as Beta(alpha,beta).
# With six units, separation of occupancy and low availability can be weak.
# Return boundary fits explicitly and do not claim a precise rho or psi.
worm_bb_fit<-function(y,K=6L){
  f<-worm_occ_fit(y,K)
  if(f$status!="ok")return(list(status="constant_not_stable"))
  h<-tabulate(y+1L,nbins=K+1L);r<-0:K
  nll<-function(b){
    psi<-plogis(b[1]);p<-plogis(b[2]);rho<-plogis(b[3])
    a<-p*(1-rho)/rho;bb<-(1-p)*(1-rho)/rho
    prob<-lchoose(K,r)+lbeta(a+r,bb+K-r)-lbeta(a,bb)
    pr<-psi*exp(prob);pr[1]<-pr[1]+1-psi
    -sum(h*log(pmax(pr,1e-300)))
  }
  lo<-c(-8,-8,qlogis(1e-4));hi<-c(8,8,qlogis(.95))
  starts<-lapply(c(.02,.15,.4),function(rho)c(qlogis(mean(f$psi)),f$logit_p,qlogis(rho)))
  fits<-lapply(starts,function(st)tryCatch(optim(pmin(hi,pmax(lo,st)),nll,
    method="L-BFGS-B",lower=lo,upper=hi,hessian=TRUE),error=function(e)NULL))
  fits<-Filter(function(x)!is.null(x)&&x$convergence==0&&is.finite(x$value),fits)
  if(!length(fits))return(list(status="failed"))
  fit<-fits[[which.min(vapply(fits,function(x)x$value,numeric(1)))]]
  b<-fit$par;psi<-plogis(b[1]);p<-plogis(b[2]);rho<-plogis(b[3])
  near_bound<-any(abs(b-lo)<.02|abs(b-hi)<.02)
  V<-tryCatch(if(min(eigen((fit$hessian+t(fit$hessian))/2,symmetric=TRUE,only.values=TRUE)$values)>1e-6)solve(fit$hessian)else NULL,error=function(e)NULL)
  # AIC uses binomial count likelihood in both representations.
  l_const<-f$nll-sum(h*lchoose(K,r))
  status<-if(near_bound)"boundary"else if(is.null(V)||any(!is.finite(diag(V)))||any(diag(V)<=0)||sqrt(V[1,1])>3||sqrt(V[2,2])>3||sqrt(V[3,3])>3)"weakly_identified"else"ok"
  alpha<-p*(1-rho)/rho;beta<-(1-p)*(1-rho)/rho
  list(status=status,p=p,psi=psi,rho=rho,p_const=f$p_reference,psi_const=mean(f$psi),
       delta_aic=2*(fit$value-l_const)+2,
       cumulative=vapply(1:K,function(k)-expm1(lbeta(alpha,beta+k)-lbeta(alpha,beta)),numeric(1)))
}
