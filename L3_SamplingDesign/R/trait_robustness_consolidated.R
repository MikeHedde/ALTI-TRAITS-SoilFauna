#!/usr/bin/env Rscript
# Consolidation of S1–S4, not a new scenario. Aggregate outputs only.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]);here<-dirname(normalizePath(script))
args<-commandArgs(TRUE);stopifnot(length(args)==3L)
src<-normalizePath(args[1]);registry<-normalizePath(args[2]);out<-args[3];dir.create(out,recursive=TRUE,showWarnings=FALSE)
B<-as.integer(Sys.getenv("TR_DRAWS","200"));J<-as.integer(Sys.getenv("TR_JOINT_DRAWS",as.character(B)));stopifnot(B>=5,J>=5)
source(file.path(here,"trait_robustness_core.R"));source(file.path(here,"s3_capture_core.R"))
source(file.path(here,"trait_robustness_consolidated_core.R"))
Rcpp::sourceCpp(file.path(here,"trait_robustness_kernel.cpp"),cacheDir=Sys.getenv("TR_CPP_CACHE",tempdir()))
save_t<-function(x,n)fwrite(x,file.path(out,paste0(n,".csv")),na="")
temp<-tempfile("tc-prepare-");dir.create(temp)
prep<-new.env(parent=globalenv());prep$commandArgs<-function(...)c(src,temp)
sys.source(file.path(here,"prepare.R"),envir=prep)
inputs<-unique(c(prep$bf,prep$tf,prep$cf,prep$worm_input_files,registry))
save_t(data.table(input=basename(inputs),md5=unname(tools::md5sum(inputs))),"INPUT_MD5")
writeLines(capture.output(sessionInfo()),file.path(out,"SESSION_INFO.txt"))
d<-copy(prep$d);nom<-prep$complete
d[,block:=ifelse(cohort=="Carabidae_RMQS",sub("^[0-9]{4}::","",site),site)]
method_name<-function(g)if(g=="Earthworms")"monolith"else"pitfall-trap"
scenarios<-c(mass="S1",emp="S2",betsi="S3")
budgets<-data.table(budget_id=1:10,budget_type=c(rep("absolute",6),rep("fraction",4)),budget=c(5,10,20,30,50,100,.25,.5,.75,1))
strategies<-data.table(strategy_id=1:6,strategy=c("random","proportional","training_SD","rare_census_2","rare_census_3","rare_census_5"))
save_t(budgets,"00_budgets");save_t(strategies,"00_strategies")
# All positive measured individuals with identified taxon; no imputed local mass.
# Build capture curves, full-effort calibration sensitivity, and joint capture/weighing.
if(Sys.getenv("TR_REGISTER_ONLY","0")!="1")for(g in unique(d$cohort)){
 message("Measured cohort: ",g)
 pool<-d[cohort==g&complete&is.finite(mass)&mass>0&!is.na(taxon),.(site,block,unit,taxon,mass,emp,betsi)]
 common<-pool[is.finite(emp)&is.finite(betsi)&betsi>0]
 scl<-lapply(c("mass","emp","betsi"),function(j)tr_scale(log(common[[j]])));names(scl)<-c("mass","emp","betsi")
 base_scale<-tr_scale(log(pool$mass));nom0<-nom[cohort==g]
 cc<-list();cal<-list();audit<-list();joint<-list();acc<-tc_new_skr();jacc<-tc_new_skr()
 for(i in seq_len(nrow(nom0))){
  if(i%%20L==0L)message("  ",i," / ",nrow(nom0))
  m<-nom0[i];st<-m$site;z<-pool[site==st];if(!nrow(z))next
  z0<-common[site==st];train<-tc_train_weighted(pool,z$block[1]);eligible<-lapply(c(5L,10L,20L,30L),function(h)tc_train_eligible(train,h));names(eligible)<-c("5","10","20","30")
  z4<-z[taxon%chin%eligible[["5"]]]
  # Full-effort sensitivity with varying eligible support. The >=30 pool
  # is also a shared support for weighting across thresholds: threshold
  # alone cannot change a prediction for a species already eligible.
  for(h in c(5L,10L,20L,30L)){
   zz<-z[taxon%chin%eligible[[as.character(h)]]]
   audit[[length(audit)+1L]]<-data.table(group=g,station=st,nominal=m$nominal,minimum=h,n_measured=nrow(z),n_supported=nrow(zz),n_taxa=uniqueN(z$taxon),n_taxa_supported=uniqueN(zz$taxon))
   if(!nrow(zz))next
   target<-tr_matrix(log(zz$mass),zz$unit,rep(1,nrow(zz)),m$nominal);cnt<-tabulate(zz$unit,nbins=m$nominal)
   for(w in c("individual","station")){
    pred<-tc_predict(zz,train,m$nominal,w)
    for(s in names(pred)){
     q<-tc_full_pair(pred[[s]],target,base_scale,cnt)
     q[, `:=`(group=g,station=st,nominal=m$nominal,minimum=h,weighting=w,scenario=paste0(s,"_LOSO"),support="threshold_specific",n_all=nrow(z))]
     cal[[length(cal)+1L]]<-q
    }
   }
  }
  mx<-if(nrow(z0))lapply(c("mass","emp","betsi"),function(s)tr_matrix(log(z0[[s]]),z0$unit,rep(1,nrow(z0)),m$nominal))else list()
  names(mx)<-if(length(mx))c("mass","emp","betsi")else NULL
  if(nrow(z4)){
   l1<-tr_matrix(log(z4$mass),z4$unit,rep(1,nrow(z4)),m$nominal)
   pred<-tc_predict(z4,train,m$nominal,"individual");cnt<-tabulate(z4$unit,nbins=m$nominal)
  }
  for(ref in if(m$nominal==10L)c(6L,10L)else 6L){
   des<-tc_design(m$nominal,ref,B,20261222L+1000L*i+ref+if(g=="Earthworms")100000L else 0L)
   add<-function(a,b,sc,support,scenario,comparison,counts=NULL,same=FALSE){
    md<-list(group=g,method=method_name(g),frame=if(ref==6L)"common6"else"extended10",reference=ref,support=support,scenario=scenario,comparison=comparison)
    q<-tc_eval_curve(a,b,des,sc,md,acc,counts,counts,same)
    cc[[length(cc)+1L]]<<-q
   }
   for(s in names(mx))add(mx[[s]],mx[[s]],scl[[s]],"S1_S2_S3_common",scenarios[[s]],"within_scenario",same=TRUE)
   if(nrow(z4)){
    add(l1,l1,base_scale,"LOSO_common","S1","heldout_S1",cnt,TRUE)
    add(pred$S2,l1,base_scale,"LOSO_common","S2_LOSO","heldout_S1",cnt)
    add(pred$S4,l1,base_scale,"LOSO_common","S4_LOSO","heldout_S1",cnt)
    add(pred$S4,pred$S4,base_scale,"LOSO_common","S4_LOSO","within_scenario",cnt,TRUE)
   }
  }
  # Joint capture x weighing: all observed measured station individuals as
  # target, not all captured animals. At budget > available, census the pool;
  # report the actual n, and failure when stratification cannot be afforded.
  efforts<-if(m$nominal==10L)c(2L,4L,6L,8L,10L)else c(2L,4L,6L)
  perm<-tr_draws(m$nominal,m$nominal,J,202701L+i+if(g=="Earthworms")10000L else 0L)
  val<-log(z$mass);grid<-sort(unique(val));taxa<-sort(unique(z$taxon))
  sd0<-vapply(taxa,function(t){x<-train[[t]];if(!is.null(x)&&nrow(x)>=5)sd(log(x$mass))else NA_real_},numeric(1))
  sd0[!is.finite(sd0)|sd0<=0]<-1
  qq<-tc_joint(grid,match(val,grid),match(z$taxon,taxa),as.integer(z$unit),sd0,perm,efforts,budgets$budget,budgets$budget_type=="fraction",base_scale$scale,base_scale$cuts,202801L+i+if(g=="Earthworms")10000L else 0L)
  jq<-tc_joint_summary(qq);sm<-jq$summary;sm[, `:=`(group=g,reference=m$nominal)];joint[[length(joint)+1L]]<-sm
  # Stream paired SKR on each draw, budget, strategy, scale. Never mix
  # 6- and 10-unit references. Site feasibility is reflected in paired n.
  # Subset order is draw, nested effort, budget, strategy.
  nstr<-nrow(strategies);nb<-nrow(budgets)
  for(bi in seq_len(nb))for(si in seq_len(nstr)){
   ix<-seq.int((bi-1L)*nstr+si,nrow(jq$draws),by=nb*nstr)
   qj<-jq$draws[ix];md<-list(group=g,reference=m$nominal,budget_id=bi,strategy_id=si)
   for(s in c("log","raw"))tc_add_skr(jacc,md,qj,as.integer(qj$k),s)
  }
 }
 message("Aggregating measured cohort: ",g)
 groupkey<-g
 cap_site<-rbindlist(cc);cap_key<-c("group","method","frame","reference","support","scenario","comparison","k")
 # A common-six frame combines exact six-unit stations and resampled six-of-ten.
 # Report site design composition separately; metrics weight stations equally.
 save_t(cap_site[,.(n_sites=.N),by=c(cap_key,"design")],paste0("01a_capture_design_",g))
 save_t(tc_summary_aggregate(cap_site,cap_key),paste0("01_capture_",g))
 save_t(tc_skr_output(acc),paste0("02_capture_SKR_",g))
 ca<-rbindlist(audit)
 save_t(ca[,.(sites=.N,sites_supported=sum(n_supported>0),measured=sum(n_measured),supported=sum(n_supported),individual_coverage=sum(n_supported)/sum(n_measured),median_station_coverage=median(n_supported/n_measured),median_species_coverage=median(n_taxa_supported/n_taxa)),by=.(group,nominal,minimum)],paste0("03_calibration_coverage_",g))
 ca<-rbindlist(cal);ck<-c("group","nominal","minimum","weighting","scenario","support")
 cs<-ca[,c(list(n_sites=.N,observed_shared=sum(n_ref),n_moments=sum(is.finite(skew_error))),lapply(.SD,tr_median)),by=ck,.SDcols=c(tc_metric_names)]
 save_t(cs,paste0("04_calibration_fidelity_",g))
 # Paired delta on exactly the same stations/species support per threshold.
 a<-ca[weighting=="individual"];b<-ca[weighting=="station"]
 mm<-merge(a,b,by=c("group","station","nominal","minimum","scenario","support"),suffixes=c("_individual","_station"))
 delta<-c("w1","w2","ks","skew_MAE","kurt_MAE","skew_raw_MAE","kurt_raw_MAE")
 for(v in delta)mm[,(v):=get(paste0(v,"_station"))-get(paste0(v,"_individual"))]
 save_t(mm[,c(list(n_sites=.N),lapply(.SD,tr_median)),by=.(group,nominal,minimum,scenario),.SDcols=delta],paste0("05_calibration_weight_delta_",g))
 # Compare calibration SKR at full effort, both scales, using paired informative stations.
 cs_skr<-tc_new_skr()
 for(h in unique(ca$minimum))for(nomx in unique(ca$nominal))for(w in unique(ca$weighting))for(scn in unique(ca$scenario)){
  zz<-ca[minimum==h&nominal==nomx&weighting==w&scenario==scn]
  if(!nrow(zz))next
  md<-list(group=g,reference=nomx,minimum=h,weighting=w,scenario=scn)
  for(ii in seq_len(nrow(zz)))for(s in c("log","raw"))tc_add_skr(cs_skr,md,zz[ii],as.integer(nomx),s)
 }
 save_t(tc_skr_output(cs_skr),paste0("06_calibration_SKR_",g))
 jj<-rbindlist(joint);jk<-c("group","reference","k","budget_id","strategy_id")
 out_j<-merge(merge(tc_summary_aggregate(jj,jk),budgets,by="budget_id"),strategies,by="strategy_id")
 save_t(out_j,paste0("07_joint_measurement_",g))
 save_t(merge(merge(tc_skr_output(jacc),budgets,by="budget_id"),strategies,by="strategy_id"),paste0("08_joint_SKR_",g))
 rm(cc,cal,audit,joint,cap_site,ca,mm,jj,acc,jacc);gc()
 message("Completed measured cohort: ",g)
}
# Count-register S3 for all groups, separately from measured support.
b<-fread(prep$bf,sep=";",encoding="UTF-8",select=c("class","order","species","rank","raw_trait_value","trait_value","source_name"),colClasses="character")
raw<-fread(registry,sep=";",encoding="Latin-1",colClasses=list(character=c("CD_COLLECTION","code_ech","station")))
reg<-s3_registry(raw,s3_length_reference(b))
save_t(reg$pool_audit,"09_register_pool");save_t(s3_reference_diagnostic(reg$records,reg$meta),"10_register_reference")
valid_worm_count_sites<-prep$worms$registry[eligible_joint&eligible_adult_count_curve,site]
counted<-d[complete&is.finite(count)&count>0&(cohort!="Earthworms"|site%chin%valid_worm_count_sites)]
cm<-counted[,.(n_count_units=uniqueN(unit),n_identified_taxa=uniqueN(taxon,na.rm=TRUE)),by=.(cohort,site)]
cm[nom,on=.(cohort,site),nominal:=i.nominal];cm[nom,on=.(cohort,site),year:=i.year]
cm<-cm[(cohort=="Earthworms"|n_count_units==nominal)&n_identified_taxa>0]
meta0<-cm[,.(group=cohort,site,year,nominal,method=ifelse(cohort=="Earthworms","monolith","pitfall-trap"),frame="V3_count_pool")]
rec0<-counted[cm,on=.(cohort,site),nomatch=0L][,.(group=cohort,site,year,unit,taxon,count,trait=betsi,method=ifelse(cohort=="Earthworms","monolith","pitfall-trap"))]
records<-rbindlist(list(rec0,reg$records),use.names=TRUE);meta<-rbindlist(list(meta0,reg$meta),use.names=TRUE)
cc<-list();acc<-tc_new_skr()
for(g in unique(meta$group))for(meth in unique(meta[group==g,method])){
 message("S3 register: ",g," / ",meth)
 q<-records[group==g&method==meth];have<-q[is.finite(trait)&trait>0];sc<-tr_scale(log(have$trait),have$count);m0<-meta[group==g&method==meth]
 for(i in seq_len(nrow(m0))){
  mm<-m0[i];z<-q[site==mm$site&is.finite(trait)&trait>0];A<-tr_matrix(log(z$trait),z$unit,z$count,mm$nominal)
  for(ref in if(mm$nominal==10L)c(6L,10L)else 6L){
   des<-tc_design(mm$nominal,ref,B,20261222L+10000L*match(g,unique(meta$group))+100L*i+ref)
   md<-list(group=g,method=meth,frame=mm$frame,reference=ref,support="count_register",scenario="S3",comparison="within_scenario")
   cc[[length(cc)+1L]]<-tc_eval_curve(A,A,des,sc,md,acc,same=TRUE)
  }
 }
}
cap_site<-rbindlist(cc);cap_key<-c("group","method","frame","reference","support","scenario","comparison","k")
save_t(cap_site[,.(n_sites=.N),by=c(cap_key,"design")],"11a_register_design")
save_t(tc_summary_aggregate(cap_site,cap_key),"11_register_capture")
save_t(tc_skr_output(acc),"12_register_SKR")
writeLines(c(paste("Capture draws for paired SKR and 6-of-10:",B),paste("Joint capture and measurement draws:",J),"Full-reference station-level capture metrics enumerate every nonempty subset of six or ten units exactly. Six-of-ten is nested Monte Carlo. Station-level medians combined with equal site weight.","S4 external thresholds 5/10/20/30; >=2 other spatial blocks; empirical pooled or equal-population weights. Higher thresholds change eligible support; they cannot change predictions on already eligible taxa. No new scenario.","Joint weighing uses observed measured individuals only, known species and abundances in captured subset; full observed station target. Absolute budgets capped at available n; fraction budgets use ceiling. Rare-census thresholds 2,3,5; all species observed must have >=1 measured in stratified feasible designs. Stratified estimators weighted N_s/n_s. No lab-cost optimum.","SKR K~S^2 on raw and log traits, Pearson moments: n>=10 and >=3 distinct values; regression paired informative stations >=10 and >=3 distinct squared skewness values. IQR of slopes/tails over draws is Monte Carlo variation, not sampling confidence interval."),file.path(out,"RUN_SETTINGS.txt"))
message("CONSOLIDATED TRAIT ROBUSTNESS SUCCESS")
