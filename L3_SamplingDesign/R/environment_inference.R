#!/usr/bin/env Rscript
# Targeted robustness of descriptive environmental slopes and SKR after capture
# subsampling. Not a causal model or validation on an independent gradient.
suppressPackageStartupMessages(library(data.table));setDTthreads(2)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]);here<-dirname(normalizePath(script))
args<-commandArgs(TRUE);stopifnot(length(args)==4L)
src<-normalizePath(args[1]);registry<-normalizePath(args[2]);envdir<-normalizePath(args[3]);out<-args[4];dir.create(out,recursive=TRUE,showWarnings=FALSE)
B<-as.integer(Sys.getenv("EI_DRAWS","200"));stopifnot(B>=50L)
for(f in c("trait_robustness_core.R","s3_capture_core.R","environment_inference_core.R"))source(file.path(here,f))
Rcpp::sourceCpp(file.path(here,"trait_robustness_kernel.cpp"),cacheDir=Sys.getenv("TR_CPP_CACHE",tempdir()))
tmp<-tempfile("ei-prep-");dir.create(tmp)
prep<-new.env(parent=globalenv());prep$commandArgs<-function(...)c(src,tmp)
sys.source(file.path(here,"prepare.R"),envir=prep)
inputs<-unique(c(prep$bf,prep$tf,prep$cf,prep$worm_input_files,registry))
hash<-data.table(input=basename(inputs),md5=unname(tools::md5sum(inputs)))
eh<-fread(file.path(envdir,"INPUT_MD5.csv"));stopifnot(nrow(merge(eh,hash,by=c("input","md5")))==nrow(eh))
ef<-file.path(envdir,"station_covariates_PRIVATE.csv");env<-fread(ef,colClasses=list(character=c("site","register_site")))
stopifnot(!anyDuplicated(env[,.(cohort,site)]),!anyDuplicated(env[!is.na(register_site)&register_site!="",register_site]))
fwrite(rbindlist(list(hash,data.table(input=basename(ef),md5=unname(tools::md5sum(ef))))),file.path(out,"INPUT_MD5.csv"))
d<-copy(prep$d);nom<-prep$complete
worms_ok<-prep$worms$registry[eligible_joint&eligible_adult_count_curve,site]
d<-d[complete&(cohort!="Earthworms"|site%chin%worms_ok)]
valid<-d[,.(count_ok=!any(is.finite(count)&(count<0|count!=floor(count)))),by=.(cohort,site)]
a<-d[,.(n_count=sum(count[is.finite(count)&count>0]),n_mass=sum(is.finite(mass)&mass>0&!is.na(taxon))),by=.(cohort,site,unit)]
v<-a[,.(mass_count_ok=all(n_count>=n_mass),measured=sum(n_mass),counted=sum(n_count)),by=.(cohort,site)]
v<-merge(v,valid,by=c("cohort","site"))[count_ok&counted>0]
c0<-d[v,on=.(cohort,site),nomatch=0L][is.finite(count)&count>0,.(group=cohort,site,year,unit,taxon,count,trait=betsi)]
m0<-d[v[mass_count_ok&measured>0],on=.(cohort,site),nomatch=0L][is.finite(mass)&mass>0&!is.na(taxon),.(group=cohort,site,year,unit,taxon,count=1,trait=mass)]
n0<-nom[v,on=.(cohort,site),nomatch=0L][,.(group=cohort,site,year,nominal,method=ifelse(cohort=="Earthworms","monolith","pitfall-trap"))]
c0[,method:=ifelse(group=="Earthworms","monolith","pitfall-trap")];m0[,method:=ifelse(group=="Earthworms","monolith","pitfall-trap")]
b<-fread(prep$bf,sep=";",encoding="UTF-8",select=c("class","order","family","species","rank","raw_trait_value","trait_value","source_name"),colClasses="character")
r<-fread(registry,sep=";",encoding="Latin-1",colClasses=list(character=c("CD_COLLECTION","code_ech","station")))
reg<-s3_registry(r,s3_length_reference(b))
rec<-rbindlist(list(c0,reg$records),use.names=TRUE);meta<-rbindlist(list(n0,reg$meta[,.(group,site,year,nominal,method)]),use.names=TRUE)
setkey(rec,group,method,site);setkey(m0,group,method,site)
# Predeclared small univariate panel; no variable search or p-value screening.
# 5–15 cm primary for harmonized comparison; preserve others in extract.
preds<-c("altitude","chelsa_bio1","chelsa_bio4","chelsa_bio12","chelsa_bio15","chelsa_bio17","sg_phh2o_5_15cm","sg_soc_5_15cm","sg_clay_5_15cm")
em<-c("mean_log","var_log","skew_log","kurt_log")
res0<-list();skr0<-list();support<-list();corr<-list();i0<-0L
keys<-unique(meta[,.(group,method,nominal)])
for(ii in seq_len(nrow(keys))){
 g<-keys$group[ii];met<-keys$method[ii];nn<-keys$nominal[ii];sites<-meta[group==g&method==met&nominal==nn,site]
 ks<-seq(2L,nn,by=2L);if(tail(ks,1)!=nn)ks<-c(ks,nn)
 for(scn in if(g%chin%c("Carabidae_RMQS","Earthworms"))c("S1","S3")else"S3"){
  tr<-if(scn=="S1")m0 else rec
  ss<-if(scn=="S1")intersect(sites,tr[group==g&method==met,site])else sites
  if(!length(ss))next
  e<-if(g%chin%c("Carabidae_RMQS","Earthworms"))env[cohort==g][match(ss,site)]else env[!is.na(register_site)&register_site!=""][match(ss,register_site)]
  md<-list(group=g,method=met,nominal=nn,scenario=scn);i0<-i0+1L;message("Environmental inference ",g," ",met," ",nn," ",scn," (",length(ss),")")
  nb<-B*length(ks);metrics<-c(em,"skew_raw","kurt_raw");bank<-setNames(lapply(metrics,function(x)matrix(NA_real_,length(ss),nb)),metrics)
  for(i in seq_along(ss)){
    z<-tr[.(g,met,ss[i]),nomatch=0L][is.finite(trait)&trait>0]
    q<-ei_moment_bank(z,nn,B,ks,230001L+1000L*i0+i)
    for(m in metrics)bank[[m]][i,]<-q[m,]
  }
  fullidx<-(length(ks)-1L)*B+1L;refs<-lapply(bank,function(x)x[,fullidx])
  srow<-data.table(n_sites=length(ss),n_environment=sum(is.finite(e$chelsa_bio1)),n_soil=sum(is.finite(e$sg_phh2o_5_15cm)),n_moments=sum(is.finite(refs$skew_log)))
  for(nm in names(md))srow[,(nm):=md[[nm]]];support[[i0]]<-srow
  cor0<-suppressWarnings(cor(as.matrix(e[,..preds]),use="pairwise.complete.obs",method="spearman"))
  cor0<-as.data.table(as.table(cor0));setnames(cor0,c("predictor_a","predictor_b","rho"));for(nm in names(md))cor0[,(nm):=md[[nm]]];corr[[i0]]<-cor0
  z0<-list();s0<-list()
  for(j in seq_along(ks)){
    ix<-((j-1L)*B+1L):(j*B)
    for(m in em)for(p in preds){
      rr<-ei_effect(bank[[m]][,ix,drop=FALSE],refs[[m]],e[[p]])
      rr[, `:=`(k=ks[j],metric=m,predictor=p,tol=.1)];z0[[length(z0)+1L]]<-rr
    }
    for(scale in c("log","raw")){
      sm<-paste0("skew_",scale);km<-paste0("kurt_",scale)
      rr<-ei_skr(bank[[sm]][,ix,drop=FALSE],bank[[km]][,ix,drop=FALSE],refs[[sm]],refs[[km]],scale);rr[,k:=ks[j]];s0[[length(s0)+1L]]<-rr
    }
  }
  rr<-rbindlist(z0);sr<-rbindlist(s0);for(nm in names(md)){rr[,(nm):=md[[nm]]];sr[,(nm):=md[[nm]]]}
  res0[[i0]]<-rr;skr0[[i0]]<-sr
  fwrite(rbindlist(res0),file.path(out,"environment_effect_stability.csv"),na="")
  fwrite(rbindlist(skr0),file.path(out,"SKR_capture_stability.csv"),na="")
  fwrite(rbindlist(support),file.path(out,"analysis_support.csv"))
  fwrite(rbindlist(corr),file.path(out,"predictor_correlations.csv"),na="")
 }
}
writeLines(c(paste("Draws:",B),"Fixed reference standardization at each frame/predictor/metric; linear descriptive slopes on paired informative sites. Reference = full observed units, not ecological truth. Minimum n=20 and >=5 distinct predictor values; support criterion >=80% of reference pairs.",
 "Success all = abs(sample slope - complete reference slope) <=0.1 SD outcome per SD predictor plus support. Conditional paired error separately. Sign only for |beta full|>=0.2. No significance screening, multivariable or causal claims. Capture only; no new weighing grid.",
 "SKR K~S^2 Pearson kurtosis, >=10 common informative sites and >=3 distinct observed S^2 values. Joint reference tolerance slope 0.1/intercept 0.25/residual RMSE 0.5 and 80% support; multipliers 0.5/1/2 for sensitivity. Report paired and complete reference estimates. S3 length not numerically equated to mass.",
 "Existing 200-draw weighing and LOSO results remain separate. SoilGrids depth 5–15 cm declared primary; other depths retained for sensitivity. No extrapolation to ORCHAMP altitude."),file.path(out,"SETTINGS.txt"))
message("ENVIRONMENT INFERENCE SUCCESS")
