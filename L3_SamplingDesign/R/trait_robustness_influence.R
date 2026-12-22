#!/usr/bin/env Rscript
# Targeted sensitivity to highly influential observed station moments.
# Influence is reported, not used to censor the main analysis.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]);here<-dirname(normalizePath(script))
args<-commandArgs(TRUE);stopifnot(length(args)==2L)
src<-normalizePath(args[1]);out<-args[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
B<-as.integer(Sys.getenv("TR_DRAWS","200"));stopifnot(B>=5)
source(file.path(here,"trait_robustness_core.R"));source(file.path(here,"trait_robustness_consolidated_core.R"))
Rcpp::sourceCpp(file.path(here,"trait_robustness_kernel.cpp"),cacheDir=Sys.getenv("TR_CPP_CACHE",tempdir()))
tmp<-tempfile("ti-prepare");dir.create(tmp)
prep<-new.env(parent=globalenv());prep$commandArgs<-function(...)c(src,tmp)
sys.source(file.path(here,"prepare.R"),envir=prep)
d<-copy(prep$d);nom<-prep$complete
d[,block:=ifelse(cohort=="Carabidae_RMQS",sub("^[0-9]{4}::","",site),site)]
ref_audit<-list();drop_ids<-NULL;acc<-tc_new_skr()
for(g in unique(d$cohort)){
 p<-d[cohort==g&complete&is.finite(mass)&mass>0&!is.na(taxon),.(site,block,unit,taxon,mass)]
 for(nomx in unique(nom[cohort==g,nominal])){
  sites<-nom[cohort==g&nominal==nomx,site]
  for(s in c("raw","log")){
   a<-p[site%chin%sites,as.list(tr_mom(if(s=="raw")mass else log(mass),rep(1,.N),.N)),by=site][is.finite(skew)&is.finite(kurt)]
   if(nrow(a)<10||uniqueN(a$skew^2)<3)next
   fit<-lm(kurt~I(skew^2),a);slope<-unname(coef(fit)[2])
   loo<-vapply(seq_len(nrow(a)),function(i)unname(coef(lm(kurt~I(skew^2),a[-i]))[2]),numeric(1))
   ranked<-order(abs(loo-slope),decreasing=TRUE)
   ref_audit[[length(ref_audit)+1L]]<-data.table(group=g,reference=nomx,scale=s,n_sites=nrow(a),slope=slope,loo_min=min(loo),loo_max=max(loo),max_slope_shift=max(abs(loo-slope)),second_slope_shift=abs(loo[ranked[2]]-slope),max_leverage=max(hatvalues(fit)),max_Cook=max(cooks.distance(fit)),slope_without_top2=unname(coef(lm(kurt~I(skew^2),a[-ranked[1:2]]))[2]))
   if(g=="Carabidae_RMQS"&&nomx==10L&&s=="raw")drop_ids<-a$site[ranked[1:2]]
  }
 }
}
fwrite(rbindlist(ref_audit),file.path(out,"14_reference_SKR_influence.csv"))
stopifnot(length(drop_ids)==2L)
g<-"Carabidae_RMQS";p<-d[cohort==g&complete&is.finite(mass)&mass>0&!is.na(taxon),.(site,block,unit,taxon,mass)]
sc<-tr_scale(log(p$mass));sites<-nom[cohort==g&nominal==10L,site];bud<-c(30,50,100);strategy<-c("random","proportional","training_SD","rare_census_2","rare_census_3","rare_census_5")
for(i in seq_along(sites)){
 z<-p[site==sites[i]];if(!nrow(z))next
 if(i%%10L==0L)message("Influence sensitivity: ",i)
 tr<-tc_train_weighted(p,z$block[1]);tx<-sort(unique(z$taxon));sd0<-vapply(tx,function(t){x<-tr[[t]];if(!is.null(x)&&nrow(x)>=5)sd(log(x$mass))else NA_real_},numeric(1))
 sd0[!is.finite(sd0)|sd0<=0]<-1
 value<-log(z$mass);grid<-sort(unique(value));perm<-tr_draws(10,10,B,202901L+i)
 q<-as.data.table(tc_joint(grid,match(value,grid),match(z$taxon,tx),as.integer(z$unit),sd0,perm,10L,bud,rep(FALSE,length(bud)),sc$scale,sc$cuts,202902L+i))
 modes<-c("all",if(!z$site[1]%in%drop_ids[1])"exclude_top1",if(!z$site[1]%in%drop_ids)"exclude_top2")
 for(mode in modes)for(bi in seq_along(bud))for(si in seq_along(strategy)){
  zz<-q[budget_id==bi&strategy_id==si]
  md<-list(group=g,reference=10L,support=mode,budget=bud[bi],strategy=strategy[si])
  for(s in c("raw","log"))tc_add_skr(acc,md,zz,as.integer(zz$k),s)
 }
}
fwrite(tc_skr_output(acc),file.path(out,"15_measurement_SKR_influence.csv"),na="")
cat("SKR INFLUENCE SUCCESS\n")
