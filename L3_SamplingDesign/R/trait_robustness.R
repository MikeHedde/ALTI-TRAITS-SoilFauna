#!/usr/bin/env Rscript
# V4: convergence, higher moments, LOSO S4, functional coverage, measurement design,
# conditional repeat detection and spiders. Aggregate outputs only.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
setDTthreads(2)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]);here<-dirname(normalizePath(script))
args<-commandArgs(TRUE);stopifnot(length(args)==3L)
src<-normalizePath(args[1]);registry<-normalizePath(args[2]);out<-args[3];dir.create(out,recursive=TRUE,showWarnings=FALSE)
B<-as.integer(Sys.getenv("TR_DRAWS","20"));stopifnot(B>=5)
source(file.path(here,"trait_robustness_core.R"));source(file.path(here,"s3_capture_core.R"))
source(file.path(here,"detection_model.R"))
save<-function(x,n)fwrite(x,file.path(out,paste0(n,".csv")),na="")
temp<-tempfile("tr-prepare-");dir.create(temp)
prep<-new.env(parent=globalenv());prep$commandArgs<-function(...)c(src,temp)
sys.source(file.path(here,"prepare.R"),envir=prep)
# Private provenance: input basenames and fingerprints, no absolute paths or IDs.
inputs<-c(prep$bf,prep$tf,prep$cf,prep$worm_input_files,registry,Sys.getenv("TR_FDS_MASSES",""))
inputs<-unique(inputs[nzchar(inputs)&file.exists(inputs)])
save(data.table(input=basename(inputs),md5=unname(tools::md5sum(inputs))),"INPUT_MD5")
writeLines(capture.output(sessionInfo()),file.path(out,"SESSION_INFO.txt"))
d<-copy(prep$d);nom<-prep$complete
d[,block:=ifelse(cohort=="Carabidae_RMQS",sub("^[0-9]{4}::","",site),site)]
method_name<-function(g)if(g=="Earthworms")"monolith"else"pitfall-trap"
rr<-list(); meas<-list(); loso_audit<-list(); scales<-list(); ext<-list()
checkpoint<-function(stage){
 path<-Sys.getenv("TR_CHECKPOINT_DIR","")
 if(nzchar(path)){dir.create(path,recursive=TRUE,showWarnings=FALSE);save.image(file.path(path,paste0(stage,".RData")),compress=FALSE)}
}
idx<-0L
# Assemble S1..S3 original matched comparison and a distinct LOSO matched pool.
for(g in unique(d$cohort)){
 message("Measured robustness and LOSO S4: ",g)
 pool<-d[cohort==g&complete&is.finite(mass)&mass>0&!is.na(taxon),.(site,block,unit,taxon,mass,emp,betsi)]
 stopifnot(nrow(pool)>0)
 common<-pool[is.finite(emp)&is.finite(betsi)&betsi>0]
 scl<-lapply(c("mass","emp","betsi"),function(j)tr_scale(log(common[[j]])));names(scl)<-c("mass","emp","betsi")
 base_scale<-tr_scale(log(pool$mass))
 for(s in names(scl))scales[[length(scales)+1L]]<-data.table(group=g,method=method_name(g),support="S1_S2_S3_common",scenario=s,log_ecdf_IQR=scl[[s]]$scale,n_bins=length(scl[[s]]$cuts)-1L)
 scales[[length(scales)+1L]]<-data.table(group=g,method=method_name(g),support="LOSO_common",scenario="mass_anchor",log_ecdf_IQR=base_scale$scale,n_bins=length(base_scale$cuts)-1L)
 for(i in seq_len(nrow(nom[cohort==g]))){
  if(i%%20L==0L)message("  ",i," / ",nrow(nom[cohort==g])," stations")
  m<-nom[cohort==g][i];st<-m$site;z<-pool[site==st];if(!nrow(z))next
  z0<-common[site==st]
  train<-tr_train(pool,z$block[1]);ns<-lengths(train)
  # At least 5 external measurements across >=2 other stations (true distribution support).
  train_sites<-pool[block!=z$block[1],.(n_sites=uniqueN(block)),by=taxon]
  eligible<-names(ns)[ns>=5&names(ns)%in%train_sites[n_sites>=2,taxon]]
  z4<-z[taxon%chin%eligible]
  loso_audit[[length(loso_audit)+1L]]<-data.table(group=g,site=st,year=m$year,n_measured=nrow(z),n_loso=nrow(z4),n_taxa=uniqueN(z$taxon),n_taxa_loso=uniqueN(z4$taxon))
  matrices<-if(nrow(z0))lapply(c("mass","emp","betsi"),function(s)tr_matrix(log(z0[[s]]),z0$unit,rep(1,nrow(z0)),m$nominal))else NULL
  names(matrices)<-if(length(matrices))c("mass","emp","betsi")else NULL
  if(nrow(z4)){
   z4[,emp_loso:=vapply(taxon,function(t)mean(train[[t]]),numeric(1))]
   l1<-tr_matrix(log(z4$mass),z4$unit,rep(1,nrow(z4)),m$nominal)
   l2<-tr_matrix(log(z4$emp_loso),z4$unit,rep(1,nrow(z4)),m$nominal)
   l4<-tr_s4_matrix(z4,train,m$nominal)
   cnt<-tabulate(z4$unit,nbins=m$nominal)
   stopifnot(max(abs(colSums(l4$mat)-cnt))<1e-8)
  }
  for(ref in if(m$nominal==10L)c(6L,10L)else 6L){
   perm<-tr_draws(m$nominal,ref,B,20261222L+1000L*i+ref+if(g=="Earthworms")100000L else 0L)
   add<-function(a,b,sc,support,scenario,comparison,counts=NULL){
    q<-tr_curve(a,b,perm,sc$scale,sc$cuts,counts,counts)
    q[,group:=g];q[,method:=method_name(g)];q[,frame:=if(ref==6L)"common6"else"extended10"];q[,reference:=ref];q[,site:=st]
    q[,support:=support];q[,scenario:=scenario];q[,comparison:=comparison]
    rr[[length(rr)+1L]]<<-q
   }
   for(s in names(matrices))add(matrices[[s]],matrices[[s]],scl[[s]],"S1_S2_S3_common",c(mass="S1",emp="S2",betsi="S3")[[s]],"within_scenario")
   if(nrow(z4)){
    # Held-out S1 as the common target, S2 uses other-station means, S4
    # uses other-station individual mixture. Endpoint for S2/S4 is not tautological.
    add(l1,l1,base_scale,"LOSO_common","S1","heldout_S1",cnt)
    add(l2,l1,base_scale,"LOSO_common","S2_LOSO","heldout_S1",cnt)
    add(l4,l1,base_scale,"LOSO_common","S4_LOSO","heldout_S1",cnt)
    add(l4,l4,base_scale,"LOSO_common","S4_LOSO","within_scenario",cnt)
   }
  }
  if(nrow(z)>=30){
   q<-tr_measure(z,train,n_draws=B,seed=20261222L+i,scale=base_scale$scale,cuts=base_scale$cuts)
   if(!is.null(q)){q[,group:=g];q[,site:=st];q[,site_n:=nrow(z)];q[,site_taxa:=uniqueN(z$taxon)];meas[[length(meas)+1L]]<-q}
  }
 }
 message("Completed measured group: ",g)
}
checkpoint("measured")
# S3 COUNT REGISTER: same eligible physical units as previous register;
# add Araneae, use positive numeric body length; S3 assigned sizes are not
# stage-level measurements. All positive recorded stages count as previous S3.
b<-fread(prep$bf,sep=";",encoding="UTF-8",select=c("class","order","species","rank","raw_trait_value","trait_value","source_name"),colClasses="character")
raw<-fread(registry,sep=";",encoding="Latin-1",colClasses=list(character=c("CD_COLLECTION","code_ech","station")))
ref_other<-s3_length_reference(b)
reg<-s3_registry(raw,ref_other)
save(reg$pool_audit,"01_register_pool")
save(s3_reference_diagnostic(reg$records,reg$meta),"02_register_reference_diagnostic")
# audit raw spider data & matches on ALL positive counts, separate from eligible frame.
sp<-raw[project=="RMQS"&order=="Araneae"];sp[,count:=s3_num(tot_abund)];sp[,taxon:=fifelse(rank=="S",s3_key(valid_name),NA_character_)]
sp[,trait:=ref_other[group=="Araneae",trait][match(taxon,ref_other[group=="Araneae",taxon])]]
save(sp[is.finite(count)&count>0,.(rows=.N,stations=uniqueN(station),individuals=sum(count),species=uniqueN(taxon,na.rm=TRUE),matched_species=uniqueN(taxon[is.finite(trait)],na.rm=TRUE),matched_individuals=sum(count[is.finite(trait)])),by=.(yr,method)],"03_spider_raw_coverage")
# Include V3 count frames for carabids / worms separately from measured curves.
valid_worm_count_sites<-prep$worms$registry[eligible_joint&eligible_adult_count_curve,site]
counted<-d[complete&is.finite(count)&count>0&(cohort!="Earthworms"|site%chin%valid_worm_count_sites)]
cm<-counted[,.(n_count_units=uniqueN(unit),n_identified_taxa=uniqueN(taxon,na.rm=TRUE)),by=.(cohort,site)]
cm[nom,on=.(cohort,site),nominal:=i.nominal];cm[nom,on=.(cohort,site),year:=i.year]
cm<-cm[(cohort=="Earthworms"|n_count_units==nominal)&n_identified_taxa>0]
meta0<-cm[,.(group=cohort,site,year,nominal,method=ifelse(cohort=="Earthworms","monolith","pitfall-trap"),frame="V3_count_pool")]
rec0<-counted[cm,on=.(cohort,site),nomatch=0L][,.(group=cohort,site,year,unit,taxon,count,trait=betsi,method=ifelse(cohort=="Earthworms","monolith","pitfall-trap"))]
records<-rbindlist(list(rec0,reg$records),use.names=TRUE);meta<-rbindlist(list(meta0,reg$meta),use.names=TRUE)
for(g in unique(meta$group))for(meth in unique(meta[group==g,method])){
 message("S3 count-register robustness: ",g," / ",meth)
 q<-records[group==g&method==meth];have<-q[is.finite(trait)&trait>0]
 sc<-tr_scale(log(have$trait),have$count)
 scales[[length(scales)+1L]]<-data.table(group=g,method=meth,support="count_register",scenario="S3",log_ecdf_IQR=sc$scale,n_bins=length(sc$cuts)-1L)
 m0<-meta[group==g&method==meth]
 for(i in seq_len(nrow(m0))){
  mm<-m0[i];z<-q[site==mm$site&is.finite(trait)&trait>0]
  A<-tr_matrix(log(z$trait),z$unit,z$count,mm$nominal)
  for(ref in if(mm$nominal==10L)c(6L,10L)else 6L){
   perm<-tr_draws(mm$nominal,ref,B,20261222L+10000L*match(g,unique(meta$group))+100L*i+ref)
   a<-tr_curve(A,A,perm,sc$scale,sc$cuts)
   a[,group:=g];a[,method:=meth];a[,frame:=mm$frame];a[,reference:=ref];a[,site:=mm$site]
   a[,support:="count_register"];a[,scenario:="S3"];a[,comparison:="within_scenario"]
   rr[[length(rr)+1L]]<-a
  }
 }
}
checkpoint("all_curves")
save(rbindlist(scales),"04_scales")
save(rbindlist(loso_audit)[,.(sites=.N,sites_with_loso=sum(n_loso>0),measured=sum(n_measured),loso_matched=sum(n_loso),median_site_fraction=median(n_loso/n_measured),median_taxon_fraction=median(n_taxa_loso/n_taxa)),by=group],"05_loso_support")
r<-rbindlist(rr);rm(rr);gc()
# Remove location-level outputs from delivery. Median within station then across
# stations; moments and threshold denominators retained (empty draws fail).
keys<-c("group","method","frame","reference","support","scenario","comparison","k")
metrics<-c("w1","w2","ks","w1_native","w2_native","bin_weight_recovered","bin_incidence_recovered","range_weight_recovered","low_tail_fraction","high_tail_fraction","skew_error","kurt_error","gap_error","skew_raw_error","kurt_raw_error","med_error","iqr_error","q10_error","q90_error","q05_error","q95_error")
message("Summarizing convergence & SKR")
# moment errors signed and absolute: retain bias separately.
stat_site<-r[,c(lapply(.SD,tr_median),list(p_valid=mean(is.finite(w1_native)),p_w1=mean(is.finite(w1)&w1<=.1),p_w2=mean(is.finite(w2)&w2<=.1),p_ks=mean(is.finite(ks)&ks<=.1),p_moments=mean(is.finite(skew)&is.finite(ref_skew)),p_ref_moments=mean(is.finite(ref_skew)),n_median=median(n_a),n_ref_median=median(n_b),levels_median=median(levels_a))),by=c(keys,"site"),.SDcols=metrics]
# Median of signed station biases, and median absolute error over draws by station.
abs_site<-r[,lapply(.SD,function(v)tr_median(abs(v))),by=c(keys,"site"),.SDcols=c("skew_error","kurt_error","gap_error","skew_raw_error","kurt_raw_error")]
v<-stat_site[,c(list(n_sites=.N),lapply(.SD,tr_median),list(mean_p_valid=mean(p_valid),mean_p_w1=mean(p_w1),mean_p_w2=mean(p_w2),mean_p_ks=mean(p_ks),mean_p_moments=mean(p_moments),mean_p_ref_moments=mean(p_ref_moments))),by=keys,.SDcols=c(metrics,"n_median","n_ref_median","levels_median")]
save(v,"06_convergence")
save(abs_site[,lapply(.SD,tr_median),by=keys,.SDcols=c("skew_error","kurt_error","gap_error","skew_raw_error","kurt_raw_error")],"07_absolute_moment_errors")
sk<-tr_skr(r);save(sk[,.(draws=.N,n_valid=sum(is.finite(slope)),median_pairs=median(n_pairs),median_ref_informative=median(n_reference_informative),median_slope=tr_median(slope),median_reference_slope=tr_median(ref_slope),median_delta_slope=tr_median(delta_slope),p25_delta_slope=if(any(is.finite(delta_slope)))quantile(delta_slope,.25,na.rm=TRUE)else NA_real_,p75_delta_slope=if(any(is.finite(delta_slope)))quantile(delta_slope,.75,na.rm=TRUE)else NA_real_,median_intercept=tr_median(intercept),median_ref_intercept=tr_median(ref_intercept),median_delta_intercept=tr_median(delta_intercept)),by=keys],"08_SKR_paired")
# Per-draw probabilities with transparent thresholds, rather than joint success.
t<-r[,.(p_W1=mean(is.finite(w1)&w1<=.1),p_W2=mean(is.finite(w2)&w2<=.1),p_KS=mean(is.finite(ks)&ks<=.1),p_ref_moments=mean(is.finite(ref_skew)),p_SK=mean(is.finite(skew_error)&abs(skew_error)<=.25&is.finite(kurt_error)&abs(kurt_error)<=.5)),by=c(keys,"site")]
save(t[,.(sites=.N,p_W1=mean(p_W1),p_W2=mean(p_W2),p_KS=mean(p_KS),p_SK=mean(p_SK),p_ref_moments=mean(p_ref_moments)),by=keys],"09_metric_thresholds")
# Count-register trait positivity support; include all eligible site-methods,
# including references with no matched trait (new convergence skipped those).
save(meta[,.(eligible_sites=.N),by=.(group,method,frame,nominal)],"10_register_eligible")
rm(r,stat_site,abs_site,sk);gc()
checkpoint("summarized")
# Measurement allocation strategies, fair comparison only where all feasible.
if(length(meas)){
 m<-rbindlist(meas);ms<-m[,.(w1=tr_median(w1),w2=tr_median(w2),ks=tr_median(ks),skew_MAE=tr_median(abs(skew_error)),kurt_MAE=tr_median(abs(kurt_error)),p_moments=mean(is.finite(skew)&is.finite(ref_skew)),p_w1=mean(is.finite(w1)&w1<=.1),coverage=tr_median(bin_weight_recovered)),by=.(group,site,strategy,n,matched_feasible)]
 save(ms[,.(n_sites=.N,w1=tr_median(w1),w2=tr_median(w2),ks=tr_median(ks),skew_MAE=tr_median(skew_MAE),kurt_MAE=tr_median(kurt_MAE),p_moments=mean(p_moments),p_w1=mean(p_w1),coverage=tr_median(coverage)),by=.(group,strategy,n,matched_feasible)],"11_measurement_strategies")
}
# Detection: adjusted for differing numbers of represented physical units
# via zero-truncated binomial on observed taxon-positive site-methods only.
message("Conditional repeat-detection with traits")
de<-unique(records[!is.na(taxon),.(group,site,method,unit,taxon,trait)])
dy<-de[,.(detected=uniqueN(unit),trait=first(trait)),by=.(group,site,method,taxon)]
dy[meta,on=.(group,site,method),nominal:=i.nominal];dy[meta,on=.(group,site,method),year:=i.year]
stopifnot(all(dy$detected<=dy$nominal))
df<-dy[,{
 a<-tr_detection_fit(detected,nominal)
 .(n_detected=.N,n_repeat=sum(detected>=2),trait=first(trait),p=unname(a[1]),logit=unname(a[2]),se=unname(a[3]))
 },by=.(group,method,taxon)]
save(df[,.(taxa=.N,candidates=sum(n_detected>=7&n_repeat>=2),stable=sum(is.finite(p)),trait_matched_stable=sum(is.finite(p)&is.finite(trait)&trait>0),median_conditional_p=tr_median(p)),by=.(group,method)],"12_detection_audit")
# species log2 trait meta-regression; add S2 empirical masses for V3 cohorts.
emp<-unique(d[is.finite(emp)&n_mass>=5,.(group=cohort,taxon,emp)])
df[emp,on=.(group,taxon),emp:=i.emp]
meta_fits<-list()
for(g in unique(df$group))for(meth in unique(df[group==g,method]))for(tr in c("trait","emp"))for(th in c(7L,10L)){
 zz<-df[group==g&method==meth&n_detected>=th&is.finite(p)&is.finite(get(tr))&get(tr)>0]
 if(nrow(zz)<5)next
 z<-log2(zz[[tr]]);fit<-tryCatch(meta_reml(zz$logit,zz$se,z-median(z)),error=function(e)NULL)
 if(is.null(fit))next
 slope<-fit$b[2];err<-sqrt(fit$V[2,2]);crit<-qt(.975,fit$df)
 meta_fits[[length(meta_fits)+1L]]<-data.table(group=g,method=meth,trait=if(tr=="trait")"S3"else"S2",min_detected_sites=th,n_species=fit$n,slope_logit=slope,OR_per_doubling=exp(slope),OR_low=exp(slope-crit*err),OR_high=exp(slope+crit*err),tau2=fit$tau2)
}
if(length(meta_fits))save(rbindlist(meta_fits),"13_detection_trait_meta")
checkpoint("detection")
# Complementarity on the expanded multi-taxon register, including spiders.
source(file.path(here,"method_complementarity_core.R"))
bmc<-fread(prep$bf,sep=";",encoding="UTF-8",select=c("class","order","family","species","rank","raw_trait_value","trait_value","source_name"),colClasses="character")
mp<-mc_prepare(raw,mc_reference(bmc))
res<-mc_run(mp);save(res$scenarios,"14_method_complementarity");save(res$incremental,"15_method_incremental")
# FDS external carabid calibration, optional, not silently pooled with RMQS.
# Compare distribution transfer vs in-domain on the SAME RMQS measured support.
fds_path<-Sys.getenv("TR_FDS_MASSES","")
if(nzchar(fds_path)&&file.exists(fds_path)){
 message("External FDS S4 transfer sensitivity (Carabidae only)")
 f<-fread(fds_path)
 f<-f[taxon_group=="Carabidae"&candidate_clean_mass==TRUE&duplicate_visible_row==FALSE&campaign_plot_site_disagree==FALSE&is.finite(mass_fresh_mg)&mass_fresh_mg>0]
 f[,taxon:=prep$key(`binome latin`)]
 f<-f[!is.na(taxon)]
 extpool<-f[,.(mass=mass_fresh_mg,block=paste(ResearchProject,plot_site_id,sep="::"),taxon)]
 ext_keep<-extpool[,.(n=.N,n_blocks=uniqueN(block)),by=taxon][n>=5&n_blocks>=2,taxon]
 pool<-d[cohort=="Carabidae_RMQS"&complete&is.finite(mass)&mass>0&!is.na(taxon),.(site,block,unit,taxon,mass)]
 scl<-tr_scale(log(pool$mass))
 ex<-list()
 et<-split(extpool[taxon%chin%ext_keep,mass],extpool[taxon%chin%ext_keep,taxon])
 for(st in unique(pool$site)){
  z<-pool[site==st];train<-tr_train(pool,z$block[1]);ns<-lengths(train)
  trs<-pool[block!=z$block[1],.(n_sites=uniqueN(block)),by=taxon]
  keep<-intersect(names(et),names(ns)[ns>=5&names(ns)%in%trs[n_sites>=2,taxon]])
  z0<-z[taxon%chin%keep];if(!nrow(z0))next
  # all captured/weighted site individuals; identical support in all models.
  nom1<-nom[site==st&cohort=="Carabidae_RMQS",nominal][1]
  S1<-tr_matrix(log(z0$mass),z0$unit,rep(1,nrow(z0)),nom1)
  for(model in c("S4_in_domain_LOSO","S4_FDS_external")){
   pred<-tr_s4_matrix(z0,if(model=="S4_FDS_external")et else train,nom1)
   z1<-tr_align(pred,S1)
   ex[[length(ex)+1L]]<-cbind(data.table(site=st,model=model,n_total=nrow(z),n_shared=nrow(z0)),as.data.table(as.list(tr_names(tr_pair(z1$grid,rowSums(z1$a),rowSums(z1$b),scl$scale,scl$cuts,nrow(z0),nrow(z0))))))
  }
 }
 if(length(ex)){
  ex<-rbindlist(ex);save(ex[,.(n_sites=.N,n_shared=sum(n_shared),n_total=sum(n_total),median_fraction=median(n_shared/n_total),median_w1=tr_median(w1),median_w2=tr_median(w2),median_ks=tr_median(ks),skew_MAE=tr_median(abs(skew_error)),kurt_MAE=tr_median(abs(kurt_error)),n_moments=sum(is.finite(skew_error))),by=model],"16_FDS_transfer")
 }
}
writeLines(c(paste("Draws per station and effort:",B),"S4 training: >=5 individuals across >=2 other spatial stations; no held-out measurements; pooled empirical distribution by species; calibration complete sites only.","SKR: Pearson empirical moments; gates n>=10 and >=3 distinct positive trait values; regress K on S^2 on paired informative sites with >=10 stations. Raw/log moment-error sensitivity.","Register: provisional group-negative units; eligible positive station-methods; Diplopoda 2025 excluded; adult species body length assigned also to stage-unresolved counts.","No unverified elevation or environmental inference. FDS transfer separate, no source pooling; costs not evaluated."),file.path(out,"RUN_SETTINGS.txt"))
source(file.path(here,"trait_robustness_figures.R"))
tr_plot(out)
message("TRAIT ROBUSTNESS SUCCESS")
