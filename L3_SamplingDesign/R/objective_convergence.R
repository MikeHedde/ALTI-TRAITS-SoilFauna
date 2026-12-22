#!/usr/bin/env Rscript
# Exact subset calculations plus targeted Monte Carlo ranks/paired complements.
suppressPackageStartupMessages(library(data.table));setDTthreads(2)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]);here<-dirname(normalizePath(script))
args<-commandArgs(TRUE);stopifnot(length(args)==3L)
src<-normalizePath(args[1]);registry<-normalizePath(args[2]);out<-args[3];dir.create(out,recursive=TRUE,showWarnings=FALSE)
B<-as.integer(Sys.getenv("OC_DRAWS","500"));stopifnot(B>=50L)
for(f in c("trait_robustness_core.R","trait_robustness_consolidated_core.R","s3_capture_core.R","method_complementarity_core.R","capture_tradeoff_core.R","objective_convergence_core.R"))source(file.path(here,f))
Rcpp::sourceCpp(file.path(here,"trait_robustness_kernel.cpp"),cacheDir=Sys.getenv("TR_CPP_CACHE",tempdir()))
save_t<-function(x,n)fwrite(x,file.path(out,paste0(n,".csv")),na="")
temp<-tempfile("oc-prepare-");dir.create(temp)
prep<-new.env(parent=globalenv());prep$commandArgs<-function(...)c(src,temp)
sys.source(file.path(here,"prepare.R"),envir=prep)
inputs<-unique(c(prep$bf,prep$tf,prep$cf,prep$worm_input_files,registry))
save_t(data.table(input=basename(inputs),md5=unname(tools::md5sum(inputs))),"INPUT_MD5")
d<-copy(prep$d);nom<-prep$complete
worms_ok<-prep$worms$registry[eligible_joint&eligible_adult_count_curve,site]
# Same conservative count+weight eligibility as capture tradeoff.
d<-d[complete&(cohort!="Earthworms"|site%chin%worms_ok)]
valid<-d[,.(count_ok=!any(is.finite(count)&(count<0|count!=floor(count))),n_bad=sum(is.finite(count)&count<0)),by=.(cohort,site)]
a<-d[,.(n_count=sum(count[is.finite(count)&count>0]),n_mass=sum(is.finite(mass)&mass>0&!is.na(taxon))),by=.(cohort,site,unit)]
v<-a[,.(mass_count_ok=all(n_count>=n_mass),measured=sum(n_mass),counted=sum(n_count)),by=.(cohort,site)]
v<-merge(v,valid,by=c("cohort","site"));v<-v[count_ok&counted>0]
c0<-d[v,on=.(cohort,site),nomatch=0L][is.finite(count)&count>0,.(group=cohort,site,year,unit,taxon,count,trait=betsi)]
m0<-d[v[mass_count_ok&measured>0],on=.(cohort,site),nomatch=0L][is.finite(mass)&mass>0&!is.na(taxon),.(group=cohort,site,year,unit,taxon,count=1,trait=mass)]
n0<-nom[v,on=.(cohort,site),nomatch=0L][,.(group=cohort,site,year,nominal,method=ifelse(cohort=="Earthworms","monolith","pitfall-trap"))]
c0[,method:=ifelse(group=="Earthworms","monolith","pitfall-trap")]
m0[,method:=ifelse(group=="Earthworms","monolith","pitfall-trap")]
# Independent S3 registry of other taxa, preserving declared exclusions.
b<-fread(prep$bf,sep=";",encoding="UTF-8",select=c("class","order","family","species","rank","raw_trait_value","trait_value","source_name"),colClasses="character")
r<-fread(registry,sep=";",encoding="Latin-1",colClasses=list(character=c("CD_COLLECTION","code_ech","station")))
reg<-s3_registry(r,s3_length_reference(b))
rec<-rbindlist(list(c0,reg$records),use.names=TRUE);meta<-rbindlist(list(n0,reg$meta[,.(group,site,year,nominal,method)]),use.names=TRUE)
setkey(rec,group,method,site);setkey(m0,group,method,site)
keys<-unique(meta[,.(group,method,nominal)])
all<-list();rank_out<-list();scales<-list();si<-0L
for(ii in seq_len(nrow(keys))){
 f<-keys[ii];g<-f$group;met<-f$method;nn<-f$nominal
 sites<-meta[group==g&method==met&nominal==nn,site]
 for(scenario in if(g%chin%c("Earthworms","Carabidae_RMQS")) c("S1","S3")else"S3"){
  tr<-if(scenario=="S1")m0 else rec
  if(scenario=="S1")sites0<-intersect(sites,tr[group==g&method==met,site])else sites0<-sites
  if(!length(sites0))next
  # Declared group/method scale: S1 individual-mass IQR; S3 equal-species IQR.
  pp<-tr[group==g&method==met&site%chin%sites0&is.finite(trait)&trait>0]
  sc_count<-tr_scale(log(pp$trait),pp$count)
  sc<-if(scenario=="S1")sc_count else tr_scale(log(unique(pp[,.(taxon,trait)])$trait))
  si<-si+1L;message("Objectives ",g," ",met," ",nn," ",scenario," (",length(sites0),")")
  md<-list(group=g,method=met,nominal=nn,scenario=scenario)
  scales[[si]]<-as.data.table(c(md,list(n_sites=length(sites0),scale=sc$scale,count_scale=sc_count$scale)))
  masks<-oc_masks(nn);S<-length(sites0);bank<-setNames(lapply(oc_rank_metrics,function(x)matrix(NA_real_,S,B*nn)),oc_rank_metrics)
  refs<-matrix(NA_real_,S,length(oc_rank_metrics),dimnames=list(NULL,oc_rank_metrics));summ<-vector("list",S)
  blocks<-if(g=="Earthworms")sites0 else sub("^[0-9]{4}::","",sites0)
  for(i in seq_len(S)){
   s<-sites0[i];a<-rec[.(g,met,s),nomatch=0L];z<-tr[.(g,met,s),nomatch=0L][is.finite(trait)&trait>0]
   o<-oc_site(a,z,nn,sc,sc_count$scale,masks)
   q<-oc_site_summary(o,masks);q[,site:=s];summ[[i]]<-q
   p<-tr_draws(nn,nn,B,112200L+si*1000L+i);bits<-2^(seq_len(nn)-1);sel<-t(apply(matrix(bits[p],B,nn),1,cumsum));idx<-as.integer(as.vector(t(sel)))
   for(m in oc_rank_metrics){bank[[m]][i,]<-o$values[m,idx];refs[i,m]<-o$ref[m]}
  }
  z<-oc_aggregate(rbindlist(summ),sites0,blocks,B,33000L+si)
  ro<-oc_rank_summary(bank,refs,nn,B)
  for(nm in names(md)){z[,(nm):=md[[nm]]];ro[,(nm):=md[[nm]]]}
  all[[si]]<-z;rank_out[[si]]<-ro
  # Aggregate-only checkpoints after each frame.
  save_t(rbindlist(all),"01_objective_convergence");save_t(rbindlist(rank_out),"02_intercommunity_rank");save_t(rbindlist(scales),"03_objective_scales")
 }
}
# Targeted equal-N complementarity: 500 coupled draws, signed gain estimates,
# station bootstrap intervals, two weighting targets; no re-run of bulk SKR.
p<-mc_prepare(r,mc_reference(b));comp<-list();si<-0L
for(g in c("Carabidae","Araneae"))for(frame in c("PB_GPD","all4")){
 methods<-if(frame=="PB_GPD")mc_methods[c(1,3)]else mc_methods
 ports<-if(frame=="PB_GPD")list(PB=mc_methods[1],PB_GPD=methods)else list(PB_TM=methods[1:2],PB_TM_GPD=methods[1:3],PB_TM_DVAC=methods[c(1,2,4)],all4=methods)
 base<-names(ports)[1];aug<-names(ports)[-1];sites<-mc_sites(p$meta,g,2025L,methods)
 if(!length(sites))next
 pool<-p$records[group==g&year==2025L&site%chin%sites&method%chin%methods]
 sp<-unique(pool[is.finite(trait)&trait>0,.(taxon,trait)]);sc<-tr_scale(log(sp$trait))
 message("Paired complements ",g," ",frame," (",length(sites),")")
 rows<-list()
 for(i in seq_along(sites)){
  x<-pool[site==sites[i]];q<-ct_rare_call(x,methods,ports,c(20L,50L,100L),B,sc,90000L+i+1000L*si)
  for(k in aug){
   a<-q[portfolio==base];bb<-q[portfolio==k]
   stopifnot(identical(a[,.(draw,target,weighting)],bb[,.(draw,target,weighting)]))
   a[, `:=`(both=feasible==1&bb$feasible==1,ref_info=ref_traits>=2,
      gain=bb$trait_recovery-trait_recovery,delta_w1=bb$w1-w1,
      delta_success=as.integer(is.finite(bb$w1)&bb$w1<=.1)-as.integer(is.finite(w1)&w1<=.1))]
   z<-a[,.(paired=all(both),informative=all(ref_info),p_gain=tr_mean((gain>1e-12)[both]),p_loss=tr_mean((gain< -1e-12)[both]),
     net=tr_mean(sign(gain[both])),delta_w1=tr_median(delta_w1[both]),
     delta_success=if(all(both&ref_info&scale_defined))mean(delta_success)else NA_real_),by=.(target,weighting)]
   z[,`:=`(site=sites[i],contrast=paste(base,k,sep=" -> "))];rows[[length(rows)+1L]]<-z
  }
 }
 a<-rbindlist(rows);W<-oc_boot_weights(sub("^[0-9]{4}::","",sites),B,77700L+si)
 for(nm in c("net","delta_success"))a[,(nm):=as.numeric(get(nm))]
 a[,idx:=match(site,sites)]
 z<-a[,{
  f<-function(nm){x<-rep(NA_real_,length(sites));x[idx]<-get(nm);oc_ci(x,W)}
  c(list(n_sites_frame=.N,n_paired=sum(paired),n_ref=sum(paired&informative),n_gain=sum(is.finite(net)),n_success=sum(is.finite(delta_success)),
    p_gain=tr_mean(p_gain),p_loss=tr_mean(p_loss),net=tr_mean(net),delta_w1=tr_median(delta_w1),delta_success=tr_mean(delta_success)),
    setNames(as.list(f("net")),c("net_low","net_high")),setNames(as.list(f("delta_success")),c("delta_low","delta_high")))
 },by=.(contrast,target,weighting)]
 z[,`:=`(group=g,frame=frame,draws=B)];si<-si+1L;comp[[si]]<-z;save_t(rbindlist(comp),"04_complementarity_bootstrap")
}
writeLines(c(paste("Draws and station bootstrap:",B),"Exact subsets at each site and nominal effort; full observed reference. S1 weights only already measured, taxonomic metrics on identified counted animals at the same stations; S3 on matched counted animals, no new measurement data. Samples with no matched reference or one-level reference for distance metrics are not informative. Success conditional on estimable reference, failures retained; also unconditional across sites. Thresholds illustrative, W1/W2/KS same numerical tolerances not common biological loss. Rank and dispersion on common finite sites per draw, not environmental gradient. Bootstrap samples spatial station blocks, descriptive uncertainty, not a population survey CI or spatial model. Equal-N complement uses 20/50/100 captured animals including unidentified/unmatched; sensitivity equal method weights, not density correction. PB+GPD or four-method references distinct. No S5 or new data."),file.path(out,"RUN_SETTINGS.txt"))
message("OBJECTIVE CONVERGENCE SUCCESS")
