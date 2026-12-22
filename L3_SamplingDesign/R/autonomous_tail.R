#!/usr/bin/env Rscript
# A feasible post-identification strategy: prioritize species with extreme
# externally trained mean log mass; no actual focal animal masses in priority.
suppressPackageStartupMessages(library(data.table));setDTthreads(2)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]);here<-dirname(normalizePath(script))
args<-commandArgs(TRUE);stopifnot(length(args)==3L)
src<-normalizePath(args[1]);registry<-normalizePath(args[2]);out<-args[3];dir.create(out,recursive=TRUE,showWarnings=FALSE)
B<-as.integer(Sys.getenv("OC_DRAWS","500"));stopifnot(B>=50L)
for(f in c("trait_robustness_core.R","trait_robustness_consolidated_core.R","objective_convergence_core.R"))source(file.path(here,f))
Rcpp::sourceCpp(file.path(here,"trait_robustness_kernel.cpp"),cacheDir=Sys.getenv("TR_CPP_CACHE",tempdir()))
temp<-tempfile("tail-prepare-");dir.create(temp)
prep<-new.env(parent=globalenv());prep$commandArgs<-function(...)c(src,temp)
sys.source(file.path(here,"prepare.R"),envir=prep)
inputs<-unique(c(prep$bf,prep$tf,prep$cf,prep$worm_input_files,registry))
stopifnot(identical(data.table(input=basename(inputs),md5=unname(tools::md5sum(inputs))),fread(file.path(out,"INPUT_MD5.csv"))))
d<-copy(prep$d);nom<-prep$complete
d[,block:=ifelse(cohort=="Carabidae_RMQS",sub("^[0-9]{4}::","",site),site)]
pool<-d[complete&is.finite(mass)&mass>0&!is.na(taxon),.(group=cohort,site,block,taxon,unit,mass)]
all<-list();kk<-0L
for(g in unique(pool$group)){
 p<-pool[group==g];sc<-tr_scale(log(p$mass));n0<-nom[cohort==g&site%chin%p$site]
 for(nn in unique(n0$nominal)){
  sites<-n0[nominal==nn,site];bud<-if(g=="Earthworms")c(10L,20L,30L,50L)else c(20L,30L,50L,100L)
  ss<-list();message("Tail-priority simulation: ",g," ",nn," (",length(sites),")")
  for(i in seq_along(sites)){
   x<-p[site==sites[i]];tr<-p[block!=x$block[1]]
   # Held-out spatial block excluded even when sampled again in another year.
   # Weights 1+|species mean log mass - training median|/training IQR.
   # If calibration inadequate (minimum 5 individuals in >=2 blocks), use 1.
   center<-median(log(tr$mass));spread<-tr_scale(log(tr$mass))$scale
   stats<-tr[,.(n=.N,n_blocks=uniqueN(block),m=mean(log(mass))),by=taxon]
   tx<-sort(unique(x$taxon));z<-stats[match(tx,taxon)]
   eligible<-!is.na(z$n)&z$n>=5&z$n_blocks>=2&is.finite(spread)&spread>0
   w<-rep(1,length(tx));w[eligible]<-1+abs(z$m[eligible]-center)/spread
   vals<-log(x$mass);grid<-sort(unique(vals));per<-matrix(rep(seq_len(nn),each=B),B,nn)
   q<-tc_metrics(as.data.table(tc_joint(grid,match(vals,grid),match(x$taxon,tx),as.integer(x$unit),w,per,as.integer(nn),bud,rep(FALSE,length(bud)),sc$scale,sc$cuts,92800L+1000L*kk+i,3L)))
   q[, `:=`(w1_ok=is.finite(w1)&w1<=.1,w2_ok=is.finite(w2)&w2<=.1,ks_ok=is.finite(ks)&ks<=.1,
     log_ok=is.finite(skew_error)&abs(skew_error)<=.25&is.finite(kurt_error)&abs(kurt_error)<=.5,
     raw_ok=is.finite(skew_raw_error)&abs(skew_raw_error)<=.25&is.finite(kurt_raw_error)&abs(kurt_raw_error)<=.5)]
   z<-q[,.(p_feasible=mean(feasible),actual=tr_median(actual),w1=mean(w1_ok),w2=mean(w2_ok),ks=mean(ks_ok),log=mean(log_ok),raw=mean(raw_ok),
     p_ref_moments=mean(is.finite(ref_skew)&is.finite(ref_kurt))),by=.(budget_id,strategy_id)]
   z[, `:=`(site=sites[i],block=x$block[1],calibrated_fraction=mean(x$taxon%chin%tx[eligible]))];ss[[i]]<-z
  }
  a<-rbindlist(ss);a[,budget:=bud[budget_id]];a[,strategy:=c("random","proportional","LOSO_tail_species")[strategy_id]]
  m<-a[strategy_id==2];a[m,on=.(site,budget_id),`:=`(delta_w1=w1-i.w1,delta_log=log-i.log,delta_raw=raw-i.raw)]
  blocks<-a[budget_id==1&strategy_id==1,block];W<-oc_boot_weights(blocks,B,99900+kk)
  a[,idx:=match(site,sites)]
  o<-a[,{
   f<-function(nm){x<-rep(NA_real_,length(sites));x[idx]<-get(nm);oc_ci(x,W)}
   c(list(n_sites=.N,draws=B,median_actual=tr_median(actual),p_feasible=mean(p_feasible),p_w1=mean(w1),p_w2=mean(w2),p_ks=mean(ks),p_log=mean(log),p_raw=mean(raw),p_ref_moments=mean(p_ref_moments),median_training_coverage=median(calibrated_fraction),delta_w1=mean(delta_w1),delta_log=mean(delta_log),delta_raw=mean(delta_raw)),
   setNames(as.list(f("delta_w1")),c("w1_low","w1_high")),setNames(as.list(f("delta_log")),c("log_low","log_high")),setNames(as.list(f("delta_raw")),c("raw_low","raw_high")))
  },by=.(budget,strategy)]
  o[, `:=`(group=g,nominal=nn)];kk<-kk+1L;all[[kk]]<-o
  fwrite(rbindlist(all),file.path(out,"11_tail_priority.csv"))
 }
}
writeLines(c(paste("Draws:",B),"At fixed maximum reference effort, compare random, proportional and a new allocation criterion (not a scenario S5). Priority multiplier 1+absolute difference from median log mass of held-out block-excluded training / training IQR. Require >=5 masses, >=2 other blocks for focal species; unsupported priority=1. Selection uniformly random within species, reconstructed with N_s/n_s weights. No actual held-out mass used to prioritize; no within-species oracle. At least one measure/species or infeasible, budget capped by available. Data restricted to known measured individuals; bootstrap station blocks on site-level differences from proportional."),file.path(out,"TAIL_SETTINGS.txt"))
message("TAIL PRIORITY SUCCESS")
