#!/usr/bin/env Rscript
# Size-class complementarity and comparison of external length proxy with
# observed masses, no new bulk simulation and no new scenario.
suppressPackageStartupMessages(library(data.table));setDTthreads(2)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1]);here<-dirname(normalizePath(script))
args<-commandArgs(TRUE);stopifnot(length(args)==4)
src<-normalizePath(args[1]);registry<-normalizePath(args[2]);envdir<-normalizePath(args[3]);out<-args[4];dir.create(out,recursive=TRUE,showWarnings=FALSE)
for(f in c("trait_robustness_core.R","s3_capture_core.R","method_complementarity_core.R","functional_profile_core.R"))source(file.path(here,f))
tmp<-tempfile("fp-prepare-");dir.create(tmp)
prep<-new.env(parent=globalenv());prep$commandArgs<-function(...)c(src,tmp)
sys.source(file.path(here,"prepare.R"),envir=prep)
inputs<-unique(c(prep$bf,prep$tf,prep$cf,prep$worm_input_files,registry))
hf<-data.table(input=basename(inputs),md5=unname(tools::md5sum(inputs)))
eh<-fread(file.path(envdir,"INPUT_MD5.csv"));stopifnot(nrow(merge(eh,hf,by=c("input","md5")))==nrow(eh))
ef<-file.path(envdir,"station_covariates_PRIVATE.csv");env<-fread(ef,colClasses=list(character=c("site","register_site")))
fwrite(rbindlist(list(hf,data.table(input=basename(ef),md5=unname(tools::md5sum(ef))))),file.path(out,"INPUT_MD5.csv"))
b<-fread(prep$bf,sep=";",encoding="UTF-8",select=c("class","order","family","species","rank","raw_trait_value","trait_value","source_name"),colClasses="character")
r<-fread(registry,sep=";",encoding="Latin-1",colClasses=list(character=c("CD_COLLECTION","code_ech","station")))
p<-mc_prepare(r,mc_reference(b))
rows<-list();i0<-0L
# Same strict documented sites. Whole observed capture portfolios, same exact N
# using hypergeometric probability, including unmatched individuals.
for(g in mc_groups)for(y in c(2024L,2025L)){
 if(g=="Diplopoda"&&y==2025L)next
 pairs<-list(PB_to_PB_TM=list(base=mc_methods[1],aug=mc_methods[1:2]))
 if(y==2025L){pairs$PB_to_PB_GPD<-list(base=mc_methods[1],aug=mc_methods[c(1,3)]);pairs$PB_TM_GPD_to_all4<-list(base=mc_methods[1:3],aug=mc_methods)}
 for(con in names(pairs)){
 a<-pairs[[con]];sites<-mc_sites(p$meta,g,y,a$aug);if(!length(sites))next
 z<-p$records[group==g&year==y&site%chin%sites&method%chin%a$aug]
 v<-unique(z[is.finite(trait)&trait>0,.(taxon,trait)])
 if(nrow(v)<3||uniqueN(v$trait)<3)next
 cuts<-as.numeric(quantile(v$trait,c(.25,.75),type=1));if(cuts[1]>=cuts[2])next
 z[,class:=fcase(!is.finite(trait)|trait<=0,"non_apparie",trait<=cuts[1],"petites",trait>cuts[2],"grandes",default="intermediaires")]
 cl<-c("petites","intermediaires","grandes","non_apparie")
 sx<-rbindlist(lapply(sites,function(s){
  x<-z[site==s]
  aa<-sum(x[method%chin%a$base,count]);bb<-sum(x$count)
  A<-vapply(cl,function(k)sum(x[method%chin%a$base&class==k,count]),numeric(1));B<-vapply(cl,function(k)sum(x[class==k,count]),numeric(1))
  rbindlist(lapply(c(20,50,100),function(k)data.table(site=s,target=k,class=cl,eligible=aa>=k&bb>=k,
   base_share=if(aa>=k)A/aa else NA_real_,aug_share=if(bb>=k)B/bb else NA_real_,
   base_presence=vapply(A,function(n)fp_presence(aa,n,k),numeric(1)),aug_presence=vapply(B,function(n)fp_presence(bb,n,k),numeric(1)))))
 }))
 sx[, `:=`(delta_share=aug_share-base_share,delta_presence=aug_presence-base_presence)]
 q<-sx[,{
  x<-delta_share[eligible];z<-delta_presence[eligible];ci<-fp_ci(x,200,500+i0);cj<-fp_ci(z,200,600+i0)
  list(n_frame=.N,n_paired=sum(eligible),p_base=tr_mean(base_presence[eligible]),p_aug=tr_mean(aug_presence[eligible]),delta_presence=tr_mean(z),
    presence_low=cj[1],presence_high=cj[2],share_base=tr_mean(base_share[eligible]),share_aug=tr_mean(aug_share[eligible]),delta_share=tr_mean(x),share_low=ci[1],share_high=ci[2])
 },by=.(target,class)]
 q[, `:=`(group=g,year=y,contrast=con,lower_cut=cuts[1],upper_cut=cuts[2],n_species_ref=nrow(v))]
 i0<-i0+1L;rows[[i0]]<-q
 }
}
fwrite(rbindlist(rows),file.path(out,"size_class_complementarity.csv"),na="")
# Common measured individuals across representations. Strict counted/weight
# frame and LOSO training with both years of focal spatial block excluded.
d<-prep$d[cohort=="Carabidae_RMQS"&complete]
v<-d[,.(n_count=sum(count[is.finite(count)&count>0]),n_mass=sum(is.finite(mass)&mass>0&!is.na(taxon)),ok=!any(is.finite(count)&(count<0|count!=floor(count)))),by=.(site,unit)]
v<-v[,.(ok=all(ok&n_count>=n_mass)&sum(n_mass)>0),by=site][ok==TRUE]
m<-d[v,on="site",nomatch=0L][is.finite(mass)&mass>0&!is.na(taxon),.(site,taxon,mass,betsi)]
m[,block:=sub("^[0-9]{4}::","",site)]
tot<-m[,.(nt=.N,st=sum(mass),bt=uniqueN(block)),by=taxon]
held<-m[,.(nh=.N,sh=sum(mass)),by=.(taxon,block)]
h<-merge(held,tot,by="taxon");h[,loso_mean:=fifelse(nt-nh>=5&bt-1>=2,(st-sh)/(nt-nh),NA_real_)]
m[h,on=.(taxon,block),loso_mean:=i.loso_mean]
meta<-prep$complete[cohort=="Carabidae_RMQS"&site%chin%m$site,.(site,nominal)]
co<-merge(meta,m[,.(n_all=.N,n_length=sum(is.finite(betsi)),n_common=sum(is.finite(betsi)&is.finite(loso_mean))),by=site],by="site")
fwrite(co[,.(n_sites=.N,measured=sum(n_all),length_available=sum(n_length),common=sum(n_common),median_station_coverage=median(n_common/n_all)),by=nominal],file.path(out,"mass_length_support.csv"))
z<-m[is.finite(betsi)&is.finite(loso_mean)]
q<-rbindlist(lapply(c("mass","loso_mean","betsi"),function(col)z[,as.list(fp_mom(get(col))),by=site][,representation:=col]))
q<-merge(q,meta,by="site");q<-melt(q,id.vars=c("site","nominal","representation"),measure.vars=c("mean","sd","skew","kurt"))
w<-dcast(q,site+nominal+variable~representation,value.var="value")
out1<-w[,{ok<-is.finite(mass)&is.finite(loso_mean)&is.finite(betsi);list(n_sites=.N,n_common=sum(ok),
 rho_mass_LOSO=fp_rho(mass[ok],loso_mean[ok]),rho_mass_length=fp_rho(mass[ok],betsi[ok]),rho_LOSO_length=fp_rho(loso_mean[ok],betsi[ok]))},by=.(nominal,variable)]
fwrite(out1,file.path(out,"mass_length_rank.csv"),na="")
# Standardized environmental slopes separately per representation, on the same
# informative sites (raw units cannot be compared). Descriptive Pearson r.
preds<-c("chelsa_bio1","chelsa_bio17","sg_phh2o_5_15cm","sg_soc_5_15cm","sg_clay_5_15cm","altitude")
w<-merge(w,env[cohort=="Carabidae_RMQS",c("site",preds),with=FALSE],by="site",all.x=TRUE)
eff<-rbindlist(lapply(preds,function(pr)w[,{
 x<-get(pr);ok<-is.finite(x)&is.finite(mass)&is.finite(loso_mean)&is.finite(betsi);n<-sum(ok)
 fit<-function(z)if(n>=20&&uniqueN(x[ok])>=5&&sd(z[ok])>0)cor(x[ok],z[ok])else NA_real_
 list(n_common=n,measured=fit(mass),species_mean_LOSO=fit(loso_mean),external_length=fit(betsi))
},by=.(nominal,variable)][,predictor:=pr]))
fwrite(eff,file.path(out,"mass_length_environment.csv"),na="")
writeLines(c("Trait classes: species-unweighted Q25/Q75 body-length cuts within each strict paired frame. All captured animals are denominator including unmatched; presence probability computed exactly using hypergeometric sampling of the realized captures. Not a detection probability for true community or a comparison at equal field costs. 200 site bootstrap replicates of paired differences (descriptive).",
 "Mass vs length: S1 individual log mass, S2 arithmetic species-mean mass trained excluding all records from the focal labelled spatial block, min5 animals and 2 other blocks, S3 BETSI body length, same actually measured individuals with both external and training support. No conversion. Higher moment support >=10 observations and >=3 distinct values; compare ranks and standardized descriptive slopes. No individual observed length is available in RMQS. Historic morphology BW not assumed comparable."),file.path(out,"SETTINGS.txt"))
message("FUNCTIONAL PROFILE SUCCESS")
