#!/usr/bin/env Rscript
# VDT adult/subadult detection/availability; separate from individual trait
# measurement and independent of qualitative sampling.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
setDTthreads(2)
args<-commandArgs(TRUE);stopifnot(length(args)==2)
src<-normalizePath(args[1]);out<-normalizePath(args[2],mustWork=FALSE)
dir.create(file.path(out,"tables"),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,"figures"),recursive=TRUE,showWarnings=FALSE)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
rdir<-dirname(normalizePath(script));source(file.path(rdir,"earthworm_detection_model.R"))
source(file.path(rdir,"detection_model.R"));source(file.path(rdir,"effort_design.R"))
save_t<-function(x,n)fwrite(x,file.path(out,"tables",paste0(n,".csv")),na="")
tmp<-tempfile("worm-detection-prep-");dir.create(tmp)
prep<-new.env(parent=globalenv());prep$commandArgs<-function(...)c(src,tmp)
sys.source(file.path(rdir,"prepare.R"),envir=prep)
stopifnot(prep$published_worm)
# Use all eligible positive and all-zero stations from the confirmed registry.
s<-prep$worms$registry[eligible_joint&eligible_adult_count_curve,.(site)]
setorder(s,site)
counts<-prep$worms$adult_counts[site%chin%s$site]
stopifnot(!anyNA(counts$unit))
taxa<-sort(unique(counts[!is.na(taxon),taxon]))
rr<-unique(counts[!is.na(taxon),.(site,unit,taxon)])
# Covariate sensitivity: state forest and altitude; p seasonal spring vs autumn.
# Restrict sensitivity to valid month/altitude/forest; primary uses all stations.
st<-fread(prep$sf,sep=";",encoding="Latin-1",colClasses="character")
st<-st[source=="Vers2022",.(site=id_station,month=prep$num(month),altitude=prep$num(altitude),
                           forest=as.integer(eunis_1=="G"))]
stopifnot(!anyDuplicated(st$site))
s<-merge(s,st,by="site",all.x=TRUE,sort=TRUE)
s[,spring:=fcase(month%in%2:5,1,month%in%10:12,0,default=NA_real_)]
s[,cov_ok:=is.finite(altitude)&is.finite(forest)&is.finite(spring)]
s[,alt_z:=(altitude-median(altitude,na.rm=TRUE))/max(1,IQR(altitude,na.rm=TRUE))]
save_t(data.table(n_sites=nrow(s),n_any_adult=uniqueN(counts$site),
                  n_any_identified=uniqueN(rr$site),n_cov_ok=sum(s$cov_ok),
                  n_spring=sum(s$cov_ok&s$spring==1),n_autumn=sum(s$cov_ok&s$spring==0),
                  n_analytical_taxa=length(taxa)),"vdt_detection_pool")
Y<-matrix(0L,nrow(s),length(taxa))
zz<-rr[,.(r=.N),by=.(site,taxon)]
Y[cbind(match(zz$site,s$site),match(zz$taxon,taxa))]<-zz$r
traits<-unique(prep$d[cohort=="Earthworms"&!is.na(taxon),.(taxon,emp,betsi,n_mass)])
stopifnot(!anyDuplicated(traits$taxon))
fits<-list(); recover<-list(); check<-list()
pools<-list(all=seq_len(nrow(s)),season=s[cov_ok==TRUE,which=TRUE])
for(model in c("constant","matched_constant","state","seasonal")){
 i<-if(model=="constant")pools$all else pools$season
 x<-if(model%chin%c("state","seasonal"))model.matrix(~forest+alt_z+spring,data=s[i])else matrix(1,length(i),1)
 z<-if(model=="seasonal")model.matrix(~spring,data=s[i])else matrix(1,length(i),1)
 for(j in seq_along(taxa)){
   y<-Y[i,j]; n_obs<-sum(y>0); n_rep<-sum(y>=2)
   if(n_obs<5L)next
   row<-data.table(model=model,taxon=taxa[j],n_sites=length(i),n_detected=n_obs,n_repeated=n_rep,
        positive_units=sum(y),status="too_few_repeated",p=NA_real_,logit_p=NA_real_,se=NA_real_,
        p_lwr=NA_real_,p_upr=NA_real_,mean_psi=NA_real_,season_or=NA_real_,season_or_lwr=NA_real_,season_or_upr=NA_real_)
   # More complex state/season models need more observed sites; flag rather than force.
   if(model%chin%c("state","seasonal")&&n_obs<10L){row[,status:="too_few_covariate_sites"]}
   else {
    f<-worm_occ_fit(y,6L,x,z)
    row[,status:=f$status]
    if(f$status=="ok"){
     row[, `:=`(p=f$p_reference,logit_p=f$logit_p,se=f$se,
                  p_lwr=plogis(f$logit_p-1.96*f$se),p_upr=plogis(f$logit_p+1.96*f$se),mean_psi=mean(f$psi))]
     if(model=="seasonal"){
       b<-tail(f$b,1); se<-sqrt(tail(diag(f$V),1))
       row[, `:=`(season_or=exp(b),season_or_lwr=exp(b-1.96*se),season_or_upr=exp(b+1.96*se))]
     }
     if(model=="constant"){
       p<-f$p_reference
       check[[length(check)+1L]]<-data.table(taxon=taxa[j],n_detected=n_obs,
         observed_repeat_fraction=mean(y[y>0]>=2),
         model_repeat_fraction=(1-dbinom(0,6,p)-dbinom(1,6,p))/cumulative_p(p,6))
     }
    }
   }
   fits[[length(fits)+1L]]<-row
   if(model=="constant")recover[[length(recover)+1L]]<-data.table(taxon=taxa[j],k=1:6,
      observed_recovery=vapply(1:6,function(k)mean(worm_observed_recovery(y[y>0],k)),numeric(1)))
 }
}
fits<-merge(rbindlist(fits),traits,by="taxon",all.x=TRUE)
save_t(fits,"vdt_detection_taxon_fits")
save_t(fits[,.(candidates=.N,stable=sum(status=="ok"),with_emp=sum(status=="ok"&is.finite(emp)&n_mass>=5),
 with_betsi=sum(status=="ok"&is.finite(betsi))),by=.(model,threshold=ifelse(n_detected>=7,"7_or_more","5_to_6"))],"vdt_detection_fit_audit")
main<-fits[model=="constant"&status=="ok"&n_detected>=7]
stopifnot(nrow(main)>=5)
curve<-rbindlist(lapply(1:6,function(k)main[,.(taxon,k,probability=cumulative_p(p,k),
 lower=cumulative_p(p_lwr,k),upper=cumulative_p(p_upr,k))]))
curve<-merge(curve,rbindlist(recover),by=c("taxon","k"))
save_t(curve,"vdt_detection_taxon_effort")
save_t(curve[,.(n_taxa=.N,median=as.numeric(median(probability)),
 p25=quantile(probability,.25),p75=quantile(probability,.75),
 n_p80=sum(probability>=.8),n_p90=sum(probability>=.9),
 observed_recovery_median=as.numeric(median(observed_recovery))),by=k],"vdt_detection_cumulative")
save_t(rbindlist(check)[taxon%chin%main$taxon],"vdt_detection_repeat_check")
save_t(data.table(n_taxa_observed=length(taxa),n_taxa_modelled=nrow(main),
 n_counted=sum(counts$count),n_identified=sum(counts[!is.na(taxon),count]),
 count_modelled=sum(counts[taxon%chin%main$taxon,count]),
 count_modelled_betsi=sum(counts[taxon%chin%main[is.finite(betsi),taxon],count])),
 "vdt_detection_model_coverage")
# Meta-regression: association per doubling of taxon mean body mass.
# These are taxa, not individual-level detection estimates.
meta<-list();pred<-list()
for(md in c("constant","matched_constant","state"))for(thr in c(5L,7L,10L))for(tr in c("emp","betsi")){
 a<-fits[model==md&status=="ok"&n_detected>=thr&is.finite(get(tr))]
 if(tr=="emp")a<-a[n_mass>=5]
 if(nrow(a)<5)next
 x<-log2(a[[tr]]);center<-median(x);f<-meta_reml(a$logit_p,a$se,x-center)
 if(is.null(f))next
 b<-f$b[2];se<-sqrt(f$V[2,2]);crit<-qt(.975,f$df)
 meta[[length(meta)+1L]]<-data.table(model=md,threshold=thr,trait=tr,n_taxa=f$n,
    odds_ratio=exp(b),or_lwr=exp(b-crit*se),or_upr=exp(b+crit*se),
    p_value=2*pt(-abs(b/se),f$df),tau2=f$tau2)
 if(md=="constant"&&thr==7L){
  grid<-seq(min(x),max(x),length.out=100);X<-cbind(1,grid-center)
  yh<-drop(X%*%f$b);eh<-sqrt(rowSums((X%*%f$V)*X))
  pred[[tr]]<-data.table(trait=tr,value=2^grid,p=plogis(yh),lower=plogis(yh-crit*eh),upper=plogis(yh+crit*eh))
 }
}
save_t(rbindlist(meta),"vdt_detection_trait_meta")
pred<-rbindlist(pred);save_t(pred,"vdt_detection_trait_prediction")
# Signed size shift from observed sampling subsets, with shared taxon/individual
# support across all 3 scenarios. No inverse-p correction from species occupancy.
sel<-prep$d[cohort=="Earthworms"&complete&common&is.finite(mass)]
bias<-list()
for(i in seq_len(nrow(s))){
 sub<-sel[site==s$site[i]]
 if(!nrow(sub))next
 obs<-as.matrix(sub[,.(mass=log(mass),emp=log(emp),betsi=log(betsi))])
 labs<-colnames(obs);ref<-colMeans(obs);draws<-design_draws(6,6,i)
 for(k in 1:6){
   vals<-vapply(draws[[k]],function(a){
    idx<-sub$unit%in%a$selected
    if(!any(idx))return(rep(NA_real_,3))
    colMeans(obs[idx,,drop=FALSE])-ref
   },numeric(3))
   for(j in 1:3){
     v<-vals[j,];valid<-is.finite(v)
     bias[[length(bias)+1L]]<-data.table(k=k,scenario=labs[j],valid_fraction=mean(valid),
       median_shift=if(any(valid))median(v[valid])else NA_real_,
       median_abs_shift=if(any(valid))median(abs(v[valid]))else NA_real_,
       within_factor_1_10=mean(valid&abs(v)<=log(1.1),na.rm=TRUE))
   }
 }
}
bi<-rbindlist(bias)[,.(n_sites=.N,mean_valid_fraction=mean(valid_fraction),
 median_ratio=exp(median(median_shift,na.rm=TRUE)),median_abs_factor=exp(median(median_abs_shift,na.rm=TRUE)),
 p25_ratio=exp(quantile(median_shift,.25,na.rm=TRUE)),p75_ratio=exp(quantile(median_shift,.75,na.rm=TRUE)),
 mean_within_factor_1_10=mean(within_factor_1_10)),by=.(scenario,k)]
save_t(bi,"vdt_observed_size_shift")
summ<-fread(file.path(out,"tables","vdt_detection_cumulative.csv"))
p<-ggplot(summ,aes(k,median))+geom_ribbon(aes(ymin=p25,ymax=p75),fill="#193E71",alpha=.16)+
 geom_line(color="#193E71",linewidth=1)+geom_point(color="#193E71")+
 geom_line(aes(y=observed_recovery_median),linetype=2,color="#D17B29",linewidth=.9)+
 scale_x_continuous(breaks=1:6)+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+
 labs(x="Monoliths",y="Probability",title="Earthworm taxon availability with spatial sampling effort",
      subtitle="Occupancy model median and IQR (blue); recovery conditional on six-unit detection (dashed)")+
 theme_bw(base_size=12)
ggsave(file.path(out,"figures","VDT04_detection_effort.png"),p,width=9,height=5,dpi=180)
a<-rbindlist(lapply(c("emp","betsi"),function(tr)main[is.finite(get(tr))&if(tr=="emp")n_mass>=5 else TRUE,
 .(trait=tr,value=get(tr),p,p_lwr,p_upr)]))
if(nrow(pred)){
 p<-ggplot(a,aes(value,p))+geom_linerange(aes(ymin=p_lwr,ymax=p_upr),alpha=.3)+geom_point(color="#193E71")+
 geom_ribbon(data=pred,aes(ymin=lower,ymax=upper),fill="#27836B",alpha=.15)+
 geom_line(data=pred,color="#27836B",linewidth=1)+
 scale_x_log10()+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+
 facet_wrap(~trait,scales="free_x",labeller=as_labeller(c(emp="Observed mean ethanol mass",betsi="BETSI historical weight")))+
 labs(x="Native mass scale (log axis)",y="Availability per monolith",title="Is taxon availability associated with body mass?",
      subtitle="Logit random-effects meta-regression; point and Wald CI per taxon")+theme_bw(base_size=12)
 ggsave(file.path(out,"figures","VDT05_detection_mass.png"),p,width=10,height=5,dpi=180)
}
p<-ggplot(bi,aes(k,median_ratio,color=scenario,fill=scenario))+geom_hline(yintercept=1,linetype=2,color="gray50")+
 geom_ribbon(aes(ymin=p25_ratio,ymax=p75_ratio),alpha=.12,color=NA)+geom_line(linewidth=.9)+geom_point()+
 scale_x_continuous(breaks=1:6)+scale_color_manual(values=c(mass="#193E71",emp="#D17B29",betsi="#27836B"))+
 scale_fill_manual(values=c(mass="#193E71",emp="#D17B29",betsi="#27836B"))+
 labs(x="Monoliths",y="Geometric mean / six-monolith mean",title="Observed directional shift in sampled body dimensions",
 subtitle="Shared measured individuals; median and interquartile range across sites",color=NULL,fill=NULL)+theme_bw(base_size=12)+theme(legend.position="bottom")
ggsave(file.path(out,"figures","VDT06_directional_size_shift.png"),p,width=9,height=5,dpi=180)
unlink(tmp,recursive=TRUE);message("VDT DETECTION SUCCESS")
