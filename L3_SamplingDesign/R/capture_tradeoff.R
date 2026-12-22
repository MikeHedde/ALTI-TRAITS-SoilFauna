#!/usr/bin/env Rscript
# Frozen S1/S3 complementarity x captured counts x weighing.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]);here<-dirname(normalizePath(script))
args<-commandArgs(TRUE);stopifnot(length(args)==3L)
src<-normalizePath(args[1]);registry<-normalizePath(args[2]);out<-args[3];dir.create(out,recursive=TRUE,showWarnings=FALSE)
B<-as.integer(Sys.getenv("CT_DRAWS","200"));stopifnot(B>=5)
source(file.path(here,"trait_robustness_core.R"));source(file.path(here,"trait_robustness_consolidated_core.R"))
source(file.path(here,"s3_capture_core.R"));source(file.path(here,"method_complementarity_core.R"));source(file.path(here,"capture_tradeoff_core.R"))
Rcpp::sourceCpp(file.path(here,"trait_robustness_kernel.cpp"),cacheDir=Sys.getenv("TR_CPP_CACHE",tempdir()))
save_t<-function(x,n)fwrite(x,file.path(out,paste0(n,".csv")),na="")
temp<-tempfile("ct-prepare-");dir.create(temp)
prep<-new.env(parent=globalenv());prep$commandArgs<-function(...)c(src,temp)
sys.source(file.path(here,"prepare.R"),envir=prep)
inputs<-unique(c(prep$bf,prep$tf,prep$cf,prep$worm_input_files,registry))
input_hashes<-data.table(input=basename(inputs),md5=unname(tools::md5sum(inputs)))
stage<-Sys.getenv("CT_STAGE","full");stopifnot(stage%chin%c("full","protocol_mass"))
if(stage=="protocol_mass"){
  # Resume only after complete stages 1–2 on identical frozen inputs and B.
  checkpoint<-file.path(out,c("01_count_mass_support.csv","02_capture_count_weighing.csv","03_capture_units_weighing.csv",
   "04_protocol_unit_audit.csv","05_protocol_pool.csv","06_protocol_scales.csv","07_equal_capture_S3.csv","08_equal_capture_S3_SKR.csv"))
  stopifnot(all(file.exists(checkpoint)),identical(input_hashes,fread(file.path(out,"INPUT_MD5.csv"))),
   all(fread(checkpoint[8],select="draws")$draws==B),
   all(fread(checkpoint[3],select=c("n_sites","draw_effort_evaluations"))[,draw_effort_evaluations==n_sites*B]))
}else{
  save_t(input_hashes,"INPUT_MD5")
  writeLines(capture.output(sessionInfo()),file.path(out,"SESSION_INFO.txt"))
}
budgets<-c(5,10,20,30,50,100);tags<-data.table(budget_id=seq_along(budgets),budget=budgets)
strategies<-data.table(strategy_id=1:2,strategy=c("random","proportional"))
tag<-function(x)merge(merge(x,tags,by="budget_id"),strategies,by="strategy_id")
if(stage=="full"){
# 1. Counted individuals in the same captured units, not number with weights.
# Keep the measured support as the S1 target; do not impute unweighed masses.
d<-prep$d;nom<-prep$complete
band<-list();eff<-list();au<-list()
for(g in unique(d$cohort)){
 message("Capture-count x weighing: ",g)
 z0<-d[cohort==g&complete];n0<-nom[cohort==g]
 mass0<-z0[is.finite(mass)&mass>0&!is.na(taxon)]
 sc<-tr_scale(log(mass0$mass))
 for(i in seq_len(nrow(n0))){
  if(i%%50L==0L)message("  ",i," / ",nrow(n0))
  mm<-n0[i];s<-mm$site;n<-mm$nominal
  dd<-z0[site==s];z<-mass0[site==s]
  invalid_count<-any(is.finite(dd$count)&(dd$count<0|dd$count!=floor(dd$count)))
  count<-numeric(n);x<-dd[is.finite(count)&count>0,.(total=sum(count)),by=unit];count[x$unit]<-x$total
  n_measure<-tabulate(z$unit,nbins=n)
  eligible<-!invalid_count&&nrow(z)>0&&all(count>=n_measure)
  if(g=="Earthworms")eligible<-eligible&&s%chin%prep$worms$registry[eligible_joint&eligible_adult_count_curve,site]
  au[[length(au)+1L]]<-data.table(group=g,nominal=n,site=s,count=sum(count),mass=nrow(z),eligible=eligible,contradiction=any(count<n_measure),invalid_count=invalid_count)
  if(!eligible)next
  effort<-seq_len(n);p<-tr_draws(n,n,B,20261223L+i+if(g=="Earthworms")100000L else 0L)
  v<-log(z$mass);grid<-sort(unique(v));sp<-match(z$taxon,sort(unique(z$taxon)))
  q<-as.data.table(tc_joint(grid,match(v,grid),sp,as.integer(z$unit),rep(1,max(sp)),p,effort,budgets,rep(FALSE,length(budgets)),sc$scale,sc$cuts,20261225L+i,2L))
  q<-ct_add_counts(q,p,effort,count)
  a<-ct_joint_site(q,g,n,s,if(g=="Earthworms")"monolith"else"PB",sum(count))
  band[[length(band)+1L]]<-a$band;eff[[length(eff)+1L]]<-a$effort
 }
}
u<-rbindlist(au)
save_t(u[,.(n_station_records=.N,n_measured=sum(mass>0),n_eligible=sum(eligible),n_count_mass_contradiction=sum(contradiction),n_invalid_count=sum(invalid_count),
      count_total_eligible=sum(count[eligible]),mass_total_eligible=sum(mass[eligible]),median_captured_eligible=tr_median(count[eligible]),median_measured_eligible=tr_median(mass[eligible])),by=.(group,nominal)],"01_count_mass_support")
save_t(tag(ct_aggregate_joint(rbindlist(band),"band")),"02_capture_count_weighing")
save_t(tag(ct_aggregate_joint(rbindlist(eff),"effort")),"03_capture_units_weighing")
rm(band,eff,au,u);gc()
# 2. Equal-N comparison of complete method portfolios in the count register.
# Targets draw from captured counts including unidentifiable/non-BETSI animals.
message("S3: equal captured counts across protocols")
b<-fread(prep$bf,sep=";",encoding="UTF-8",select=c("class","order","family","species","rank","raw_trait_value","trait_value","source_name"),colClasses="character")
r<-fread(registry,sep=";",encoding="Latin-1",colClasses=list(character=c("CD_COLLECTION","code_ech","station")))
p<-mc_prepare(r,mc_reference(b));save_t(p$audit,"04_protocol_unit_audit");save_t(p$pool,"05_protocol_pool")
setkey(p$records,group,year,site)
rr<-list();acc<-tc_new_skr();sa<-list();num_site<-0L
P<-mc_methods[1];T<-mc_methods[2];G<-mc_methods[3];D<-mc_methods[4]
for(g in mc_groups)for(y in c(2024L,2025L)){
 if(g=="Diplopoda"&&y==2025L)next
 frames<-if(y==2024L)list(core=c(P,T))else list(core=c(P,T),PB_GPD=c(P,G),all4=c(P,T,G,D))
 for(f in names(frames)){
  meth<-frames[[f]];sites<-mc_sites(p$meta,g,y,meth)
  if(!length(sites))next
  message("  ",g," ",y," ",f," (",length(sites),")")
  if(f=="core") {ports<-list(PB=P,PB_TM=c(P,T));contrasts<-list(c("PB","PB_TM"))}
  else if(f=="PB_GPD"){ports<-list(PB=P,PB_GPD=c(P,G));contrasts<-list(c("PB","PB_GPD"))}
  else {ports<-list(PB=P,PB_TM=c(P,T),PB_GPD=c(P,G),PB_TM_GPD=c(P,T,G),PB_TM_DVAC=c(P,T,D),all4=meth)
    contrasts<-list(c("PB","PB_TM"),c("PB","PB_GPD"),c("PB_TM","PB_TM_GPD"),c("PB_TM","PB_TM_DVAC"),c("PB_TM","all4"))}
  pool<-p$records[group==g&year==y&site%chin%sites&method%chin%meth]
  # Species-unweighted IQR: a declared scale, not a fallback selected from data.
  # The abundance-weighted IQR can be zero (dominant small trait species).
  spec<-unique(pool[is.finite(trait)&trait>0&!is.na(taxon),.(taxon,trait)])
  sc<-tr_scale(log(spec$trait))
  scl_count<-tr_scale(log(pool$trait),pool$count)$scale
  sa[[length(sa)+1L]]<-data.table(group=g,year=y,frame=f,n_sites=length(sites),target_scale="species_IQR",iqr_species=sc$scale,iqr_count=scl_count)
  for(s in sites){
   num_site<-num_site+1L;x<-p$records[.(g,y,s),nomatch=0L][method%chin%meth]
   q<-ct_rare_call(x,meth,ports,c(5,10,20,30,50,100,200),B,sc,202701L+num_site)
   for(ab in contrasts){
    md<-list(group=g,year=y,frame=f,contrast=paste(ab,collapse=" -> "),support="S3_all_captured",site=s)
    rr[[length(rr)+1L]]<-ct_pair_rare(q,ab[1],ab[2],md,acc)
   }
  }
 }
}
save_t(rbindlist(sa),"06_protocol_scales")
save_t(ct_aggregate_rare(rbindlist(rr)),"07_equal_capture_S3")
save_t(tc_skr_output(acc),"08_equal_capture_S3_SKR")
rm(rr,acc,p,r,b);gc()
}
# 3. Strict measured PB+GPD 2025 support. Parse explicit sample labels. No
# pairing by fuzzy name or proximity, and no global replacement of unknown units.
message("S1: strict PB+GPD support")
raw<-fread(prep$cf,sep=";",encoding="Latin-1",colClasses="character",select=c("PROJET","METHODE","NOM_STATION","ID_ECHANTILLON","RANG","NOM_VALIDE","ABONDANCE_TOTALE","MASSE (mg)","CD_COLLECTION"))
raw<-raw[PROJET=="RMQS_2025"&METHODE%chin%c("Pitfall","GPD")]
raw[, `:=`(site_name=trimws(NOM_STATION),sample=trimws(ID_ECHANTILLON),method=ifelse(METHODE=="Pitfall","PB","GPD"),
  count=prep$num(ABONDANCE_TOTALE),mass=prep$num(`MASSE (mg)`),
  taxon=fifelse(RANG=="ES",prep$key(NOM_VALIDE),NA_character_),collection=trimws(CD_COLLECTION))]
raw[,c("suffix","site","unit","unit_ok"):=ct_parse_rmqs_units(sample,method)]
raw[,mass_ok:=is.finite(mass)&mass>0&is.finite(count)&count==1&!is.na(taxon)]
raw[,count_ok:=is.finite(count)&count>=0&count==floor(count)]
raw[,dup:=!is.na(collection)&collection!=""&(duplicated(collection)|duplicated(collection,fromLast=TRUE))]
stopifnot(any(raw$unit_ok&raw$method=="PB"),any(raw$unit_ok&raw$method=="GPD"))
sitebad<-unique(raw[!unit_ok|!count_ok|dup,site_name])
pm<-raw[unit_ok&count_ok,.(nominal=if(first(method)=="PB")10L else 4L,units=uniqueN(unit),captured=sum(count),measured=sum(mass_ok),n_names=uniqueN(site_name),
             bad=any(site_name%chin%sitebad)|any(dup)),by=.(site,method)]
pm[,eligible:=units==nominal&n_names==1&!bad]
m<-dcast(pm,site~method,value.var=c("eligible","captured","measured"),fill=0)
m[,eligible_pair:=eligible_PB==1&eligible_GPD==1]
m[,measured_pair:=eligible_pair&measured_PB>0&measured_GPD>0]
raw_pool_audit<-raw[,.(records=.N,positive_count=sum(count[count_ok]),measured=sum(mass_ok),invalid_units=sum(!unit_ok),duplicate_rows=sum(dup)),by=method]
save_t(raw_pool_audit,"09a_mass_method_raw_audit")
save_t(m[,.(n_sites=.N,n_both_documented=sum(eligible_pair),n_both_measured=sum(measured_pair),
 n_each_ge5=sum(measured_pair&measured_PB>=5&measured_GPD>=5),n_each_ge10=sum(measured_pair&measured_PB>=10&measured_GPD>=10),
 n_each_ge20=sum(measured_pair&measured_PB>=20&measured_GPD>=20),
 PB_count=sum(captured_PB[measured_pair]),PB_measured=sum(measured_PB[measured_pair]),
 GPD_count=sum(captured_GPD[measured_pair]),GPD_measured=sum(measured_GPD[measured_pair]))],"09b_mass_method_pair_audit")
sites<-m[measured_pair==TRUE,site]
if(length(sites)){
 sc<-tr_scale(log(raw[site%chin%sites&unit_ok&mass_ok,mass]))
 acc<-tc_new_skr();rr<-list();band<-list();eff<-list();incs<-list();jacc<-tc_new_skr()
 for(i in seq_along(sites)){
  s<-sites[i];x<-raw[site==s&unit_ok&count_ok];z<-x[mass_ok==TRUE]
  z[,unit_all:=ifelse(method=="PB",unit,unit+10L)]
  ct<-numeric(14);ct0<-x[,.(captured=sum(count)),by=.(unit_all=ifelse(method=="PB",unit,unit+10L))];ct[ct0$unit_all]<-ct0$captured
  stopifnot(all(ct>=tabulate(z$unit_all,nbins=14)))
  # Equal number of available weights: a distinct diagnostic from equal
  # captured count, because weighing probability differs by method.
  q<-ct_rare_call(z[,.(trait=mass,taxon,method,count=1L)],c("PB","GPD"),list(PB="PB",PB_GPD=c("PB","GPD")),budgets,B,sc,202809L+i)
  md<-list(group="Carabidae",year=2025L,frame="PB_GPD_measured",contrast="PB -> PB_GPD",support="S1_measured_only",site=s)
  rr[[length(rr)+1L]]<-ct_pair_rare(q,"PB","PB_GPD",md,acc)
  pb<-tr_draws(10L,10L,B,202901L+i)
  # GPD arms stay as one entire protocol. PB subsets are identical for the
  # two portfolios at the same k (arms represented only as data columns).
  pa<-cbind(pb,matrix(rep(11:14,each=B),B,4));pg<-cbind(matrix(rep(11:14,each=B),B,4),pb)
  v<-log(z$mass);grid<-sort(unique(v));sp<-match(z$taxon,sort(unique(z$taxon)))
  jj<-list()
  for(port in c("PB","PB_GPD")){
   plus<-port=="PB_GPD";p0<-if(plus)pg else pa;eff0<-c(2,4,6,8,10)+if(plus)4L else 0L
   qj<-as.data.table(tc_joint(grid,match(v,grid),sp,as.integer(z$unit_all),rep(1,max(sp)),p0,as.integer(eff0),budgets,rep(FALSE,length(budgets)),sc$scale,sc$cuts,202910L+i,2L))
   qj<-ct_add_counts(qj,p0,eff0,ct)
   a<-ct_joint_site(qj,"Carabidae_RMQS",10L,s,port,sum(ct),if(plus)4L else 0L)
   band[[length(band)+1L]]<-a$band;eff[[length(eff)+1L]]<-a$effort
   jj[[port]]<-a$draws
  }
  # Paired delta by the SAME Barber subset and weighing budget
  keys<-c("draw","pb_effort","budget_id","strategy_id")
  cols<-c(keys,"captured","available","actual","feasible","w1","distribution_ok","log_moments_ok","raw_moments_ok",
    "skew","kurt","ref_skew","ref_kurt","skew_raw","kurt_raw","ref_skew_raw","ref_kurt_raw")
  a<-jj$PB[,..cols];b<-jj$PB_GPD[,..cols];q<-merge(a,b,by=keys,suffixes=c("_PB","_combo"))
  stopifnot(all(q$captured_combo>=q$captured_PB))
  incs[[length(incs)+1L]]<-q[,.(median_extra_captured=tr_median(captured_combo-captured_PB),median_extra_available=tr_median(available_combo-available_PB),
    median_captured_PB=tr_median(captured_PB),median_captured_combo=tr_median(captured_combo),
    median_actual_PB=tr_median(actual_PB),median_actual_combo=tr_median(actual_combo),
    median_delta_w1=tr_median(w1_combo-w1_PB),p_both_valid=mean(is.finite(w1_PB)&is.finite(w1_combo)),
    p_w1_PB=mean(distribution_ok_PB),p_w1_combo=mean(distribution_ok_combo),
    p_log_PB=mean(log_moments_ok_PB),p_log_combo=mean(log_moments_ok_combo),
    p_raw_PB=mean(raw_moments_ok_PB),p_raw_combo=mean(raw_moments_ok_combo),
    delta_w1_success=mean(distribution_ok_combo)-mean(distribution_ok_PB)),by=.(pb_effort,budget_id,strategy_id)]
  # Paired SKR across common evaluable station-draws, same reference union.
  for(bi in seq_along(budgets))for(si in 1:2)for(k in c(2,4,6,8,10)){
   a<-q[budget_id==bi&strategy_id==si&pb_effort==k][order(draw)]
   for(ss in c("raw","log")){
    vnames<-if(ss=="log")c("skew","kurt","ref_skew","ref_kurt")else c("skew_raw","kurt_raw","ref_skew_raw","ref_kurt_raw")
    valid<-a$feasible_PB==1&a$feasible_combo==1&Reduce(`&`,lapply(c(paste0(vnames,"_PB"),paste0(vnames,"_combo")),function(nm)is.finite(a[[nm]])))
    for(pf in c("PB","combo")){
     nm<-paste0(vnames,"_",pf);h<-copy(a[,..nm]);setnames(h,vnames);h[!valid,(vnames[1:2]):=NA_real_]
     tc_add_skr(jacc,list(portfolio=pf,pb_effort=k,budget_id=bi,strategy_id=si),h,rep(as.integer(k),nrow(h)),ss)
    }
   }
  }
 }
 save_t(ct_aggregate_rare(rbindlist(rr)),"10_equal_measured_S1")
 save_t(tc_skr_output(acc),"11_equal_measured_S1_SKR")
 save_t(tag(ct_aggregate_joint(rbindlist(band),"band")),"12_protocol_capture_count_weighing")
 save_t(tag(ct_aggregate_joint(rbindlist(eff),"effort")),"13_protocol_capture_units_weighing")
 z<-rbindlist(incs);ps<-grep("^p_|^delta_w1_success",names(z),value=TRUE);ms<-grep("^median_",names(z),value=TRUE)
 save_t(tag(z[,c(list(n_sites=.N),lapply(.SD[,ms,with=FALSE],tr_median),lapply(.SD[,ps,with=FALSE],tr_mean)),by=.(pb_effort,budget_id,strategy_id),.SDcols=c(ms,ps)]),"14_protocol_paired_delta")
 save_t(tag(tc_skr_output(jacc)),"15_protocol_joint_SKR")
}else message("  No strictly eligible paired-support station: no S1 protocol outputs")
writeLines(c(paste("Draws:",B),"Frozen RMQS 2024-2025 and #Vers2022; no provisional 2026 data. New analysis uses actual counted adults (worms) or all count records (carabids), not only available weights. Measured reference restricted to available identified positive individual masses.",
 "Capture bands are post-stratifications of whole-unit nested draws, pooling observed effort levels within each station; site medians/probabilities then aggregated equally. Band contrasts are descriptive, not interventions on N. Report station and draw support, infeasibility and actual budget.",
 "S3 equal exact captured N includes unidentified/unmatched individuals, no capping; paired feasible stations only for fidelity/gain, feasibility denominators include all documented stations. Full portfolios are rarefied as realized collections, not a new field design. Coupled random ranks, nested N. S3 primary W1 normalization species-unweighted inverse-ECDF IQR; abundance-weighted IQR reported separately, no fallback. W1 gated to >=2 reference trait levels. Balanced weights are method-equal among represented methods with matched trait: sensitivity, not abundance correction.",
 "In S1 cross-method analysis PB and GPD are strictly paired by exact sample prefix and complete observed unit labels (10+4). GPD arms always sampled together as one protocol. Exclude ambiguous/duplicated/count-invalid sites. S1 reference is the observed weighed union, not the full captured population. Equal-measured-N comparison draws from that pool (not equal captured N). Capture x weighing retains whole units and known count totals; paired PB vs PB+GPD uses identical PB subset and effort but GPD adds unstandardized effort. Report actual weighed n and infeasibility; sparse selective weighing limits inference.",
 "SKR K~S^2 Pearson raw/log; >=10 measured/matched individuals and >=3 distinct values; regression >=10 common valid station pairs and >=3 distinct S^2. Both candidate regressions use common informative stations. Monte Carlo quartiles not population IC. W1<=0.1; |delta S|<=.25 and |delta K|<=.5 are exploratory. No field/lab costs, no density correction, no qualitative earthworm merging."),file.path(out,"RUN_SETTINGS.txt"))
message("CAPTURE TRADEOFF SUCCESS")
