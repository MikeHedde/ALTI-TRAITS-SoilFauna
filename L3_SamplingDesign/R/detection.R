#!/usr/bin/env Rscript
# ALTI-TRAITS RMQS pooled Carabidae: provisional detection analysis.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(unmarked)})
setDTthreads(2)
args <- commandArgs(TRUE); stopifnot(length(args)==2)
src <- normalizePath(args[1]); out <- normalizePath(args[2],mustWork=FALSE)
dir.create(file.path(out,"tables"),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,"figures"),recursive=TRUE,showWarnings=FALSE)
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
rdir <- dirname(normalizePath(script))
source(file.path(rdir,"detection_model.R"))
save_t <- function(x,n) fwrite(x,file.path(out,"tables",paste0(n,".csv")),na="")
# Reuse EXACT shared taxonomy, individual mass eligibility and pooled BETSI values,
# but quarantine preparation diagnostics in a temporary directory.
temp <- tempfile("alti-detection-prepare-"); dir.create(temp)
prep <- new.env(parent=globalenv())
prep$commandArgs <- function(...) c(src,temp)
sys.source(file.path(rdir,"prepare.R"),envir=prep)
d <- prep$d[cohort=="Carabidae_RMQS"&is.finite(count)&count>0]
traits <- unique(d[!is.na(taxon),.(taxon,emp,betsi,n_mass)])
stopifnot(!anyDuplicated(traits$taxon))
units <- unique(d[,.(site,year,unit)])
sites <- units[,.(n_units=.N,year=first(year)),by=site]
sites[,nominal:=ifelse(year==2024L,6L,10L)]
sites[,complete:=n_units==nominal]
# Use dates only when a unique, valid pair is recorded for the site-year.
# Never infer a missing deployment or the validity of a non-recorded trap.
dates <- fread(prep$cf,sep=";",encoding="Latin-1",colClasses="character",
  select=c("PROJET","METHODE","NOM_STATION","ID_ECHANTILLON","DATE","DATE_FIN"))
dates <- dates[PROJET %chin% c("RMQS_2024","RMQS_2025") & METHODE=="Pitfall"]
dates[,year:=as.integer(sub("RMQS_","",PROJET))]
dates[,suffix:=gsub("[[:space:]\u00a0]","",sub(".*_","",toupper(ID_ECHANTILLON)))]
dates[,unit:=ifelse(grepl("^PB[0-9]+$",suffix),prep$num(sub("^PB","",suffix)),NA_real_)]
dates[,site:=paste(year,trimws(NOM_STATION),sep="::")]
dates <- unique(dates[units,on=.(site,year,unit),nomatch=0L,.(site,year,unit,DATE,DATE_FIN)])
dates[,start:=as.IDate(DATE,format="%d/%m/%Y")]
dates[,end:=as.IDate(DATE_FIN,format="%d/%m/%Y")]
dates <- unique(dates[!is.na(start)&!is.na(end),.(site,year,start,end)])
dateqc <- dates[,.(n_pairs=.N,start=first(start),end=first(end)),by=.(site,year)]
sites[dateqc,on=.(site,year),`:=`(n_pairs=i.n_pairs,start=i.start,end=i.end)]
sites[,days:=as.integer(end-start)]
sites[,doy:=as.integer(format(start,"%j"))]
sites[,date_ok:=!is.na(n_pairs)&n_pairs==1L&is.finite(days)&days>=1&days<=60&format(start,"%Y")==as.character(year)&format(end,"%Y")==as.character(year)]
sites[is.na(date_ok),date_ok:=FALSE]
sites[, `:=`(year25=as.integer(year==2025L),doy_z=(doy-110)/30,log_days=log(pmax(days,1)/28))]
save_t(sites[,.(station_years=.N,represented_traps=sum(n_units),date_valid=sum(date_ok),date_missing=sum(is.na(n_pairs)),date_conflict=sum(n_pairs>1,na.rm=TRUE),date_implausible=sum(!date_ok&n_pairs==1,na.rm=TRUE)),by=.(year,complete)],"detection_pool_audit")
save_t(sites[date_ok&n_units>=2,.(n_sites=.N,median_days=median(days),min_days=min(days),max_days=max(days),median_doy=median(doy)),by=.(year,complete)],"detection_duration_audit")
det <- unique(d[!is.na(taxon),.(site,unit,taxon)])
taxa <- sort(unique(det$taxon))
# Main: date-valid complete represented units, species seen at >=7 stations.
# Sensitivities: all date-valid represented units (>=2); exposure duration
# and campaign as detection covariates; thresholds 5 and 10 (same fitted model).
pools <- list(complete=sites[complete&date_ok],represented=sites[n_units>=2&date_ok])
fits <- list()
# Fit >=5 sites to make threshold sensitivity possible; report >=7 primary.
# Repeat detections at >=2 sites are needed to constrain p.
for(pool in names(pools)){
 s <- pools[[pool]][order(site)]
 if(nrow(s)<8L)next
 forms <- if(pool=="complete") c("constant","duration","year") else "constant"
 for(sp in taxa){
  y <- build_history(s,units,det,sp)
  n_occ <- sum(rowSums(y,na.rm=TRUE)>0)
  n_repeat <- sum(rowSums(y,na.rm=TRUE)>=2)
  if(n_occ<5L)next
  for(model in forms){
   res <- data.table(pool=pool,model=model,taxon=sp,n_sites=nrow(s),
     n_detected=n_occ,n_repeated=n_repeat,n_positive_traps=sum(y,na.rm=TRUE),status="too_few_repeated_sites",n_warnings=0L,
     logit_p=NA_real_,se=NA_real_,p=NA_real_,p_lwr=NA_real_,p_upr=NA_real_,det_slope=NA_real_,slope_se=NA_real_)
   if(n_repeat>=2L){
    umf <- unmarkedFrameOccu(y=y,siteCovs=as.data.frame(s[,.(year25,doy_z,log_days)]))
    f <- switch(model,constant=~1~year25+doy_z,duration=~log_days~year25+doy_z,year=~year25~year25+doy_z)
    warnings <- character()
    fit <- tryCatch(withCallingHandlers(occu(f,data=umf,engine="C",se=TRUE),
      warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e)NULL)
    res[,`:=`(status="fit_failed",n_warnings=length(warnings))]
    if(!is.null(fit)){
     b <- tryCatch(coef(fit,type="det"),error=function(e)NA_real_)
     V <- tryCatch(vcov(fit,type="det"),error=function(e)matrix(NA_real_,1,1))
     # Scope stability criterion to detection, and reject nonpositive full covariance.
     allV <- tryCatch(vcov(fit),error=function(e)matrix(NA_real_,1,1))
     pd <- tryCatch(all(is.finite(allV))&&all(eigen(allV,symmetric=TRUE,only.values=TRUE)$values>0),error=function(e)FALSE)
     err <- if(length(V)>0&&is.finite(V[1,1])&&V[1,1]>0)sqrt(V[1,1])else NA_real_
     conv <- fit@opt$convergence
     good <- length(conv)==1L&&conv==0L&&pd&&all(is.finite(b))&&is.finite(err)&&err>0&&err<3&&abs(b[1])<8
     res[,status:=if(good)"ok"else"unstable"]
     if(good)res[, `:=`(logit_p=unname(b[1]),se=err,p=plogis(b[1]),p_lwr=plogis(b[1]-1.96*err),p_upr=plogis(b[1]+1.96*err))]
     if(good&&length(b)>1L&&is.finite(V[2,2])&&V[2,2]>0)
       res[,`:=`(det_slope=unname(b[2]),slope_se=sqrt(V[2,2]))]
    }
   }
   fits[[length(fits)+1L]] <- res
  }
 }
}
if(!length(fits))stop("No candidate species for detection analysis")
fits <- merge(rbindlist(fits),traits,by="taxon",all.x=TRUE)
save_t(fits,"detection_species_fits")
save_t(fits[,.(candidates=.N,stable=sum(status=="ok"),with_betsi=sum(status=="ok"&is.finite(betsi)),with_emp_mass5=sum(status=="ok"&is.finite(emp)&n_mass>=5)),by=.(pool,model,n_min=ifelse(n_detected>=7,"7_or_more","5_to_6"))],"detection_fit_audit")
main <- fits[pool=="complete"&model=="constant"&status=="ok"&n_detected>=7]
if(nrow(main)<5L)stop("Too few stable primary detection fits")
cum <- rbindlist(lapply(1:10,function(k)main[,.(taxon,k,p_cumulative=cumulative_p(p,k),lower=cumulative_p(p_lwr,k),upper=cumulative_p(p_upr,k))]))
save_t(cum,"detection_species_cumulative")
summ <- cum[,.(n_species=.N,median=median(p_cumulative),p25=quantile(p_cumulative,.25),p75=quantile(p_cumulative,.75),
 n_p80=sum(p_cumulative>=.8),n_p90=sum(p_cumulative>=.9)),by=k]
save_t(summ,"detection_cumulative_summary")
# Species-level random-effects meta-regression. S2 mean mass only when >=5
# individual measurements; S3 length from BETSI. No S1 individual p is inferred.
meta <- list();pred <- list()
for(pp in unique(fits$pool))for(mm in unique(fits[pool==pp,model]))for(thr in c(5L,7L,10L))for(tr in c("betsi","emp")){
 a <- fits[pool==pp&model==mm&status=="ok"&n_detected>=thr&is.finite(get(tr))]
 if(tr=="emp")a<-a[n_mass>=5L]
 a <- a[is.finite(log2(get(tr)))]
 if(nrow(a)<5L)next
 x <- log2(a[[tr]]); center <- median(x)
 fit <- meta_reml(a$logit_p,a$se,x-center)
 if(is.null(fit))next
 b<-fit$b[2];err<-sqrt(fit$V[2,2]);crit<-qt(.975,fit$df)
 meta[[length(meta)+1L]]<-data.table(pool=pp,model=mm,n_min=thr,trait=tr,n_species=fit$n,
   slope=b,se=err,lower=b-crit*err,upper=b+crit*err,odds_ratio=exp(b),or_lwr=exp(b-crit*err),or_upr=exp(b+crit*err),
   p_value=2*pt(-abs(b/err),fit$df),tau2=fit$tau2)
 if(pp=="complete"&&mm=="constant"&&thr==7L){
  grid <- seq(min(x),max(x),length.out=100);X<-cbind(1,grid-center); yh<-drop(X%*%fit$b)
  eh<-sqrt(rowSums((X%*%fit$V)*X))
  pred[[tr]]<-data.table(trait=tr,value=2^grid,p=plogis(yh),lower=plogis(yh-crit*eh),upper=plogis(yh+crit*eh))
  qs<-as.numeric(quantile(x,c(.25,.5,.75))); Xq<-cbind(1,qs-center); yq<-drop(Xq%*%fit$b)
  eq<-sqrt(rowSums((Xq%*%fit$V)*Xq))
  pred[[paste0(tr,"_effort")]]<-rbindlist(lapply(seq_along(qs),function(i)data.table(
      trait=tr,size_class=c("Q25","Q50","Q75")[i],value=2^qs[i],k=1:10,
      p=cumulative_p(plogis(yq[i]),1:10),lower=cumulative_p(plogis(yq[i]-crit*eq[i]),1:10),upper=cumulative_p(plogis(yq[i]+crit*eq[i]),1:10))))
 }
}
meta<-rbindlist(meta);save_t(meta,"detection_trait_meta_regression")
pr<-rbindlist(pred[c("betsi","emp")],fill=TRUE);save_t(pr,"detection_trait_prediction")
pe<-rbindlist(pred[c("betsi_effort","emp_effort")],fill=TRUE);save_t(pe,"detection_trait_effort")
# Same-species comparison of complete versus represented pools. This
# separates a change in species composition from sensitivity to sites/effort.
matched <- list(); matched_eff <- list()
base <- fits[model=="constant"&status=="ok"&n_detected>=7]
for(tr in c("betsi","emp")){
 a <- base[is.finite(get(tr))]
 if(tr=="emp")a<-a[n_mass>=5]
 keep <- a[,.(n_pool=uniqueN(pool)),by=taxon][n_pool==2L,taxon]
 for(pp in c("complete","represented")){
  z <- a[pool==pp&taxon%chin%keep]
  if(nrow(z)<5L)next
  x<-log2(z[[tr]])
  m<-meta_reml(z$logit_p,z$se,x-median(x))
  if(is.null(m))next
  b<-m$b[2];err<-sqrt(m$V[2,2]);crit<-qt(.975,m$df)
  matched[[length(matched)+1L]]<-data.table(trait=tr,pool=pp,n_species=m$n,
    odds_ratio=exp(b),or_lwr=exp(b-crit*err),or_upr=exp(b+crit*err),
    p_value=2*pt(-abs(b/err),m$df))
  matched_eff[[length(matched_eff)+1L]]<-rbindlist(lapply(1:10,function(k)
    data.table(trait=tr,pool=pp,k=k,n_species=nrow(z),median=median(cumulative_p(z$p,k)),
      p25=quantile(cumulative_p(z$p,k),.25),p75=quantile(cumulative_p(z$p,k),.75))))
 }
}
save_t(rbindlist(matched),"detection_matched_species_meta")
save_t(rbindlist(matched_eff),"detection_matched_species_effort")
# Species selection: quantify how much of the actual counted/identified
# assemblage is represented (not a correction to individual abundance).
all_cap<-d[site %in% pools$complete$site]
coverage_summary <- function(z)z[,.(captured=sum(count),identified=sum(count[!is.na(taxon)]),
  identified_taxa=uniqueN(taxon,na.rm=TRUE),captured_modelled=sum(count[taxon%chin%main$taxon]),
  modelled_taxa=uniqueN(taxon[taxon%chin%main$taxon]),captured_modelled_betsi=sum(count[taxon%chin%main[is.finite(betsi),taxon]]))]
coverage<-rbindlist(list(cbind(data.table(campaign="pooled"),coverage_summary(all_cap)),
  rbindlist(lapply(c(2024L,2025L),function(yr)cbind(data.table(campaign=as.character(yr)),coverage_summary(all_cap[year==yr]))))))
save_t(coverage,"detection_model_coverage")
# Observed direction of bias: compare size location (not just W1) with
# paired six-unit reference, applying the identical common support/draws.
source(file.path(rdir,"effort_design.R"))
g <- "Carabidae_RMQS"
allometric_slope <- rbindlist(prep$cal)[cohort==g,slope]
stopifnot(length(allometric_slope)==1L,is.finite(allometric_slope),allometric_slope>0)
group_meta <- prep$complete[cohort==g]
bias <- list(); sel <- d[complete&common]
for(st in unique(sel$site)){
 i<-match(st,group_meta$site); nom<-group_meta$nominal[i]
 xx<-sel[site==st]
 if(!nrow(xx))next
 by_unit<-xx[,.(n=.N,mass=sum(log(mass)),emp=sum(log(emp)),betsi=sum(log(betsi))),by=unit]
 unit_n<-numeric(nom);unit_n[by_unit$unit]<-by_unit$n
 sums<-matrix(0,nrow=nom,ncol=3,dimnames=list(NULL,c("mass","emp","betsi")))
 sums[by_unit$unit,]<-as.matrix(by_unit[,.(mass,emp,betsi)])
 for(reference in if(nom==10L)c(6L,10L)else 6L){
  design<-if(reference==6L)"common6"else"extended10"
  dr<-design_draws(nom,reference,site_seed(g,i,reference))
  for(k in seq_len(reference)){
   for(tr in c("mass","emp","betsi")){
    vv<-vapply(dr[[k]],function(pair){
     a<-pair$selected;b<-pair$reference
     na<-sum(unit_n[a]);nb<-sum(unit_n[b])
     if(na==0||nb==0)return(NA_real_)
     sum(sums[a,tr])/na-sum(sums[b,tr])/nb
    },numeric(1))
    bias[[length(bias)+1L]]<-data.table(design=design,site=st,trait=tr,k=k,
      mean_log_shift=if(any(is.finite(vv)))median(vv,na.rm=TRUE)else NA_real_,
      abs_log_shift=if(any(is.finite(vv)))median(abs(vv),na.rm=TRUE)else NA_real_,
      within_factor_1_10=mean(is.finite(vv)&abs(vv)<=log(1.1)),
      within_mass_equiv_factor_1_10=mean(is.finite(vv)&abs(vv)*(if(tr=="betsi")allometric_slope else 1)<=log(1.1)),
      valid=mean(is.finite(vv)))
   }
  }
 }
}
bb<-rbindlist(bias)
bs<-bb[,.(n_sites=.N,n_valid=sum(is.finite(mean_log_shift)),median_ratio=exp(median(mean_log_shift,na.rm=TRUE)),
  p25_ratio=exp(quantile(mean_log_shift,.25,na.rm=TRUE)),p75_ratio=exp(quantile(mean_log_shift,.75,na.rm=TRUE)),
  median_abs_factor=exp(median(abs_log_shift,na.rm=TRUE)),
  p25_abs_factor=exp(quantile(abs_log_shift,.25,na.rm=TRUE)),p75_abs_factor=exp(quantile(abs_log_shift,.75,na.rm=TRUE)),
  median_fraction_within_factor_1_10=median(within_factor_1_10),
  median_fraction_within_mass_equiv_factor_1_10=median(within_mass_equiv_factor_1_10),
  median_valid_fraction=median(valid)),by=.(design,trait,k)]
bs[,allometric_scale:=ifelse(trait=="betsi",allometric_slope,1)]
for(col in c("median_ratio","p25_ratio","p75_ratio","median_abs_factor","p25_abs_factor","p75_abs_factor")){
 bs[,(paste0(col,"_mass_equiv")):=get(col)^allometric_scale]
}
save_t(bs,"detection_observed_size_shift")
# Figures, no raw station histories or identifiers.
theme_set(theme_bw(base_size=12))
if(nrow(pr)){
 points<-melt(main[,.(taxon,p,betsi,emp,n_mass)],id.vars=c("taxon","p","n_mass"),variable.name="trait",value.name="value")
 points<-points[is.finite(value)&(trait!="emp"|n_mass>=5)]
 labels<-c(betsi="BETSI body length",emp="Empirical mean mass (>=5 measurements)")
 gg<-ggplot(pr,aes(value,p))+geom_ribbon(aes(ymin=lower,ymax=upper),fill="#78B7A7",alpha=.32)+
  geom_point(data=points,alpha=.72,color="#193E71")+geom_line(linewidth=1,color="#27836B")+
  facet_wrap(~trait,scales="free_x",labeller=as_labeller(labels))+scale_x_log10()+coord_cartesian(ylim=c(0,1))+
  labs(x="Species body dimension (native scale, log axis)",y="Per represented trap detection probability",title="Body dimension and detection",subtitle="Species-level occupancy fits, date-valid complete site-years; conditional pilot")
 ggsave(file.path(out,"figures","09_detectability_body_dimension.png"),gg,width=10,height=4.8,dpi=180)
}
gg<-ggplot(summ,aes(k,median))+geom_ribbon(aes(ymin=p25,ymax=p75),fill="#9CBCD9",alpha=.5)+
 geom_line(color="#193E71",linewidth=1)+geom_point(color="#193E71")+geom_hline(yintercept=.8,linetype=2,color="gray45")+
 scale_x_continuous(breaks=1:10)+coord_cartesian(ylim=c(0,1))+labs(x="Number of comparable represented traps",y="Cumulative detection probability",title="Detection gain with trap effort",subtitle="Median and interquartile range across stable species; conditional independence assumed")
ggsave(file.path(out,"figures","10_detection_effort.png"),gg,width=8,height=4.8,dpi=180)
if(nrow(pe)){
 gg<-ggplot(pe[trait=="betsi"],aes(k,p,color=size_class,fill=size_class))+geom_ribbon(aes(ymin=lower,ymax=upper),alpha=.16,color=NA)+geom_line(linewidth=1)+
 scale_x_continuous(breaks=1:10)+coord_cartesian(ylim=c(0,1))+scale_color_manual(values=c(Q25="#D17B29",Q50="#193E71",Q75="#27836B"))+
 scale_fill_manual(values=c(Q25="#D17B29",Q50="#193E71",Q75="#27836B"))+
 labs(x="Number of comparable represented traps",y="Predicted cumulative detection probability",color="BETSI length",fill="BETSI length",
 title="Does trap effort reduce size-dependent detection?",subtitle="Species-length quartiles within modelled subset; confidence intervals for meta-regression mean")
 ggsave(file.path(out,"figures","11_detection_size_effort.png"),gg,width=8.5,height=4.8,dpi=180)
}
plot_bs<-rbindlist(list(
 bs[design=="common6",.(trait,k,metric="Signed ratio",median=median_ratio_mass_equiv,p25=p25_ratio_mass_equiv,p75=p75_ratio_mass_equiv)],
 bs[design=="common6",.(trait,k,metric="Absolute factor error",median=median_abs_factor_mass_equiv,p25=p25_abs_factor_mass_equiv,p75=p75_abs_factor_mass_equiv)]))
plot_bs[,metric:=factor(metric,levels=c("Signed ratio","Absolute factor error"))]
gg<-ggplot(plot_bs,aes(k,median,color=trait,fill=trait))+geom_hline(yintercept=1,linetype=2)+
 geom_ribbon(aes(ymin=p25,ymax=p75),alpha=.12,color=NA)+geom_line(linewidth=.9)+geom_point()+
 facet_wrap(~metric,scales="free_y")+scale_x_continuous(breaks=1:6)+
 scale_color_manual(values=c(mass="#193E71",emp="#D17B29",betsi="#27836B"),labels=c(mass="S1 individual",emp="S2 empirical",betsi="S3 BETSI"))+
 scale_fill_manual(values=c(mass="#193E71",emp="#D17B29",betsi="#27836B"),labels=c(mass="S1 individual",emp="S2 empirical",betsi="S3 BETSI"))+
 labs(x="Number of traps",y="Mass-scale ratio to paired 6-trap reference",color=NULL,fill=NULL,title="Observed direction and precision of body-dimension location",subtitle="Common measured support; BETSI log shifts rescaled allometrically; median and IQR")+
 theme(legend.position="bottom")
ggsave(file.path(out,"figures","12_observed_directional_size_shift.png"),gg,width=11,height=5.1,dpi=180)
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
writeLines(paste(tools::md5sum(c(prep$cf,prep$bf)),c("carabidae.csv","betsi_all.csv")),file.path(out,"input_md5.txt"))
unlink(temp,recursive=TRUE)
message("DETECTION PILOT SUCCESS")
