#!/usr/bin/env Rscript
# ALTI-TRAITS - three trait representations, matched effort resampling.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
setDTthreads(2)
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
src <- normalizePath(args[1]); out <- normalizePath(args[2],mustWork=FALSE)
dir.create(file.path(out,"tables"),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,"figures"),recursive=TRUE,showWarnings=FALSE)
save_t <- function(x,n) fwrite(x,file.path(out,"tables",paste0(n,".csv")),na="")
num <- function(x) suppressWarnings(as.numeric(sub(",",".",trimws(as.character(x)),fixed=TRUE)))
key <- function(x) {
 x <- trimws(gsub("\\([^)]*\\)"," ",x)); x <- gsub("[[:space:]]+"," ",x)
 x <- tolower(sub("^([A-Za-z-]+ [a-z-]+).*$","\\1",x))
 x[is.na(x)|!grepl("^[a-z-]+ [a-z-]+$",x)|grepl(" (sp|spp|indet)$",x)] <- NA_character_
 x
}
# Strictly positive numerical records, species rank only (no unlabeled subsp pooling).
bf <- file.path(src,"data/external/betsi/full_dump/betsi_all.csv")
b <- fread(bf,sep=";",encoding="UTF-8",select=c("family","species","subspecies","rank","raw_trait_value","trait_value","source_name","taxon_id"), colClasses=list(character=c("family","species","subspecies","rank","raw_trait_value","trait_value","source_name","taxon_id")))
b[,taxon:=key(species)]; b[,val:=num(trait_value)]
b <- b[!is.na(taxon)&is.finite(val)&val>0&rank %chin% c("Species","Subspecies")]
b[,source_name:=fifelse(is.na(source_name)|source_name=="","unknown",source_name)]
bt <- b[rank=="Species" & family=="Carabidae" & raw_trait_value %chin% c("Body_length","Fresh_body_weight")]
bw <- b[raw_trait_value=="Fresh_body_weight" & grepl("Lombriciens de France",source_name,fixed=TRUE)]
bw_original <- copy(bw)
# Earthworm bridge: use the supplied #Vers2022 crosswalk; allow
# subspecies-level records only when the observed binomial resolves to one
# analysis taxon. Keep analysis names intact (including infraspecific labels).
tf <- file.path(src,"data/external/betsi/full_dump/VERS2022_taxonomy.csv")
tax <- fread(tf,sep=";",encoding="Latin-1",colClasses="character")
tax_full <- copy(tax)
af <- file.path(src,"data/external/earthworms/published/VERS2022_assemblages.csv")
sf <- file.path(src,"data/external/earthworms/published/VERS2022_stations.csv")
stopifnot(file.exists(af)==file.exists(sf))
published_worm <- file.exists(af)
source(file.path(dirname(normalizePath(script)),"earthworm_published.R"),local=TRUE)

fullkey <- function(x) {
 y <- trimws(gsub("\\([^)]*\\)"," ",x))
 y <- gsub("[[:space:]]+"," ",y)
 y <- sub("^([A-Za-z-]+ [a-z-]+( [a-z-]+)?).*$","\\1",y)
 y <- sub(" (var|typique|groupe|sensu)$","",y)
 tolower(y)
}
if(published_worm){
  bw <- map_published_betsi(bw_original,tax_full,fullkey,key,save_t)
  save_t(tax_full[,.(original_id_taxon,name_for_analysis,species_for_analysis)],"earthworm_taxonomy_resolution")
} else {
tax[, `:=`(old=fullkey(bouche72_name),drilo_full=fullkey(drilobase_name),drilo=key(drilobase_name),analysis=trimws(name_for_analysis))]
tax <- tax[!is.na(drilo)&!is.na(analysis)&analysis!=""&analysis!="NA"]
obsmap <- tax[,.(n_analysis=uniqueN(analysis),analysis=first(analysis)),by=drilo]
# BETSI historical names may already be Drilobase names, or original Bouché names.
aliases <- unique(rbindlist(list(tax[,.(alias=drilo_full,analysis)],tax[,.(alias=old,analysis)])))
aliases <- aliases[!is.na(alias)&alias!=""&alias!="na"]
amap <- aliases[,.(n_analysis=uniqueN(analysis),analysis=first(analysis)),by=alias]
safe_alias <- amap[n_analysis==1]
bw[,alias:=fullkey(fifelse(rank=="Subspecies"&!is.na(subspecies)&subspecies!="",subspecies,species))]
bw <- merge(bw,safe_alias[,.(alias,analysis)],by="alias",all.x=TRUE)
# Fallback only if ALL compatible Drilobase binomials map to one analysis taxon.
bw[is.na(analysis)&rank=="Species",analysis:=obsmap[n_analysis==1]$analysis[match(taxon,obsmap[n_analysis==1]$drilo)]]
bw <- bw[!is.na(analysis)]
# Map back to observed names with an unambiguous species-level mapping.
bw <- merge(bw[,!"taxon"],obsmap[n_analysis==1,.(analysis,taxon=drilo)],by="analysis",allow.cartesian=TRUE)
save_t(obsmap,"earthworm_taxonomy_resolution")
}
# Equal weight to each source; deduplicate exact repeated source/trait values.
make_trait <- function(x,trait) {
 y <- unique(x[raw_trait_value==trait,.(taxon,source_name,val)])
 if(!nrow(y)) return(data.table(taxon=character(),betsi=numeric(),n_sources=integer(),n_values=integer()))
 yy <- y[,.(source_mean=mean(val),n=.N),by=.(taxon,source_name)]
 yy[,.(betsi=mean(source_mean),n_sources=.N,n_values=sum(n)),by=taxon]
}
lengths <- make_trait(bt,"Body_length"); carmass <- make_trait(bt,"Fresh_body_weight"); wormmass <- make_trait(bw,"Fresh_body_weight")
# Alternate exact synonym for widespread carabid genera is deliberately NOT inferred.
save_t(rbindlist(list(
 lengths[,.(group="Carabidae",trait="Body_length",taxon,betsi,n_sources,n_values)],
 carmass[,.(group="Carabidae",trait="Fresh_body_weight",taxon,betsi,n_sources,n_values)],
 wormmass[,.(group="Earthworms",trait="Fresh_body_weight",taxon,betsi,n_sources,n_values)])), "betsi_species_values")
# Prepare observations; never export private station IDs.
cf <- file.path(src,"data/raw/carabidae/carabidae.csv")
c <- fread(cf,sep=";",encoding="Latin-1",colClasses="character",select=c("PROJET","METHODE","NOM_STATION","ID_ECHANTILLON","RANG","NOM_VALIDE","ABONDANCE_TOTALE","MASSE (mg)"))
c <- c[PROJET %chin% c("RMQS_2024","RMQS_2025") & METHODE=="Pitfall"]
c[, `:=`(year=as.integer(sub("RMQS_","",PROJET)),cohort="Carabidae_RMQS")]
c[,suffix:=gsub("[[:space:]\u00a0]","",sub(".*_","",toupper(ID_ECHANTILLON)))]
c[,unit:=fifelse(grepl("^PB[0-9]+$",suffix),num(sub("^PB","",suffix)),NA_real_)]
c[, `:=`(site=trimws(NOM_STATION),taxon=fifelse(RANG=="ES",key(NOM_VALIDE),NA_character_),count=num(ABONDANCE_TOTALE),mass=num(`MASSE (mg)`))]
c[is.na(count)|count!=1|!is.finite(mass)|mass<=0,mass:=NA_real_]
c[,nominal:=fifelse(year==2024L,6L,10L)]
c[,valid_unit:=!is.na(unit)&unit>=1&unit<=nominal&!is.na(site)&site!=""]
audit_c <- c[,.(records=.N,abundance=sum(count,na.rm=TRUE),measured=sum(is.finite(mass))),by=.(cohort,year,valid_unit)]
save_t(audit_c,"carabidae_unit_audit")
# Complete *observed* unit labels; additional unknown units retained only in audit.
car <- c[valid_unit==TRUE,.(cohort,year,site,unit,taxon,count,mass)]
# Check whether station labels join distinct site codes (do not collapse).
c[valid_unit==TRUE,site_code:=sub("_[^_]+$","",trimws(ID_ECHANTILLON))]
collisions <- c[valid_unit==TRUE,.(n_code=uniqueN(site_code)),by=.(cohort,year,site)][n_code>1]
save_t(collisions[,.(ambiguous_site_labels=.N),by=.(cohort,year)],"carabidae_site_code_audit")
if(nrow(collisions)) car <- car[!collisions,on=.(cohort,year,site)]
# Keep repeated geographic names separate by campaign; retain year for audits.
site_overlap <- unique(car[,.(year,site)])[,.(years=uniqueN(year)),by=site]
save_t(data.table(labels_in_both_years=sum(site_overlap$years==2L)),"carabidae_site_year_overlap")
car[,site:=paste(year,site,sep="::")]
wf <- file.path(src,"data/processed/earthworms/earthworms_raw_clean.rds")
mf <- file.path(src,"data/processed/earthworms/earthworms_mass_individual_adult_subadult.rds")
# User-confirmed design and separate count/mass streams for #Vers2022.
source(file.path(dirname(normalizePath(script)),"earthworm_units.R"),local=TRUE)
if(published_worm){
  pub <- read_published_worms(af,sf,tax_full,num,save_t)
  worm_raw <- pub$raw; worm_individual <- pub$individual
  worm_key <- function(x) as.character(x)
  worm_input_files <- c(af,sf)
} else {
  worm_raw <- as.data.table(readRDS(wf)); worm_individual <- as.data.table(readRDS(mf))
  worm_key <- key
  worm_input_files <- c(wf,mf)
}
worms <- prepare_worm_units(worm_raw,worm_individual,worm_key,num)
reg <- worms$registry
save_t(reg[,.(n_sites=.N,represented_all6=sum(represented_labels==6L),
 eligible_all_count=sum(eligible_all_count),eligible_adult_count=sum(eligible_adult_count),
 eligible_mass=sum(eligible_mass),eligible_joint=sum(eligible_joint),
 eligible_adult_count_curve=sum(eligible_adult_count_curve),eligible_all_count_curve=sum(eligible_all_count_curve),
 joint_adult_count_curve=sum(eligible_joint&eligible_adult_count_curve),
 joint_adult_contradictory_sites=sum(eligible_joint&adult_contradictory_units>0),
 joint_adult_zero_with_mass_units=sum(adult_zero_with_mass[eligible_joint]),
 joint_with_mass=sum(eligible_joint&n_mass>0),joint_with_fewer_than6_labels=sum(eligible_joint&represented_labels<6L),
 unallocated_count_all=sum(unallocated_all),unallocated_count_adult=sum(unallocated_adult),
 unallocated_mass=sum(unallocated_mass))],"earthworm_unit_audit_v2")
save_t(reg[,.(stations=.N,count_all=sum(n_all),count_adult=sum(n_adult),measured=sum(n_mass),
  unallocated_count_all=sum(unallocated_all),unallocated_count_adult=sum(unallocated_adult),unallocated_mass=sum(unallocated_mass)),
  by=.(eligible_joint,eligible_all_count)],"earthworm_mass_audit")
d <- rbindlist(list(car,worms$records[,.(cohort,year,site,unit,taxon,count,mass)]))
u <- unique(rbindlist(list(car[,.(cohort,year,site,unit)],worms$units[,.(cohort,year,site,unit)]),use.names=TRUE))
u[,nominal:=fifelse(cohort=="Carabidae_RMQS"&!is.na(year)&year==2025L,10L,6L)]
complete <- u[,.(n_units=uniqueN(unit),nominal=first(nominal),year=first(year)),by=.(cohort,site)][n_units==nominal]
d[,complete:=FALSE]; d[complete,on=.(cohort,site),complete:=TRUE]
save_t(complete[,.(n_site_years=.N),by=.(cohort,year,nominal)],"site_year_protocol_audit")
# Earthworm review table: expose why the strict crosswalk omits named taxa.
# No direct-name or complex-level alternative is silently assigned a trait.
wr <- d[cohort=="Earthworms"&!is.na(taxon),.(n_counted=sum(count,na.rm=TRUE),n_mass=sum(is.finite(mass))),by=taxon]
if(published_worm){
  wr[,strict_betsi:=wormmass$betsi[match(taxon,wormmass$taxon)]]
  wr[,status:=fifelse(is.finite(strict_betsi),"mapped","no_strict_betsi_value")]
} else {
wr <- merge(wr,tax[,.(candidate_analysis=paste(sort(unique(analysis)),collapse=" | "),n_candidates=uniqueN(analysis)),by=.(taxon=drilo)],by="taxon",all.x=TRUE)
wr[,strict_betsi:=wormmass$betsi[match(taxon,wormmass$taxon)]]
direct <- bw_original[rank=="Species",.(direct_n_values=uniqueN(val),direct_central_value=mean(unique(val))),by=taxon]
wr <- merge(wr,direct,by="taxon",all.x=TRUE)
wr[,status:=fifelse(is.finite(strict_betsi),"mapped",fifelse(is.na(n_candidates),"no_crosswalk",fifelse(n_candidates>1,"ambiguous_crosswalk","no_strict_betsi_value")))]
}
save_t(wr[order(-n_counted)],"earthworm_betsi_review")
# Empirical species means from all eligible measured individuals pooled across RMQS years,
# including incomplete sites but not non-individual pooled masses.
emp <- d[is.finite(mass)&!is.na(taxon),.(emp=mean(mass),n_mass=.N),by=.(cohort,taxon)]
d[emp,on=.(cohort,taxon),`:=`(emp=i.emp,n_mass=i.n_mass)]
d[cohort!="Earthworms",betsi:=lengths$betsi[match(taxon,lengths$taxon)]]
d[cohort=="Earthworms",betsi:=wormmass$betsi[match(taxon,wormmass$taxon)]]
d[cohort!="Earthworms",betsi_mass_alt:=carmass$betsi[match(taxon,carmass$taxon)]]
d[cohort=="Earthworms",betsi_mass_alt:=betsi]
d[,common:=is.finite(mass)&is.finite(emp)&is.finite(betsi)]
save_t(d[,.(sites=uniqueN(site),records=.N,captured=sum(count,na.rm=TRUE),measured=sum(is.finite(mass)),
 taxa=uniqueN(taxon,na.rm=TRUE),taxa_emp=uniqueN(taxon[is.finite(emp)],na.rm=TRUE),
 taxa_betsi=uniqueN(taxon[is.finite(betsi)],na.rm=TRUE),
 taxa_betsi_mass=uniqueN(taxon[is.finite(betsi_mass_alt)],na.rm=TRUE),
 captured_emp=sum(count[is.finite(emp)],na.rm=TRUE),captured_betsi=sum(count[is.finite(betsi)],na.rm=TRUE),
 captured_betsi_mass=sum(count[is.finite(betsi_mass_alt)],na.rm=TRUE),
 measured_emp=sum(is.finite(mass)&is.finite(emp)),measured_common=sum(common)),
 by=.(cohort,complete)],"coverage")
save_t(d[,.(sites=uniqueN(site),records=.N,captured=sum(count,na.rm=TRUE),measured=sum(is.finite(mass)),measured_common=sum(common),captured_emp=sum(count[is.finite(emp)],na.rm=TRUE),captured_betsi=sum(count[is.finite(betsi)],na.rm=TRUE)),by=.(cohort,year,complete)],"coverage_year_audit")
save_t(d[!is.na(taxon),.(n_captured=sum(count,na.rm=TRUE),n_measured=sum(is.finite(mass)),emp=first(emp),betsi=first(betsi),betsi_mass_alt=first(betsi_mass_alt)),by=.(cohort,taxon)],"observed_species_coverage")
year_emp <- d[cohort=="Carabidae_RMQS"&is.finite(mass)&!is.na(taxon),.(year_mean=mean(mass),n_mass=.N),by=.(taxon,year)]
ye <- dcast(year_emp[n_mass>=5],taxon~year,value.var="year_mean")
if(all(c("2024","2025")%in%names(ye))){
 ye <- ye[is.finite(`2024`)&is.finite(`2025`)]
 save_t(data.table(n_shared_species=nrow(ye),rho=if(nrow(ye)>1L)cor(ye$`2024`,ye$`2025`,method="spearman")else NA_real_,
 median_abs_mass_factor=if(nrow(ye))exp(median(abs(log(ye$`2025`/ye$`2024`))))else NA_real_), "empirical_year_sensitivity")
}
# Distinct captured vs weighed denominators. For beetles only, both refer to the
# same capture table; length proxy comparison is on available trait support.
proxy <- d[cohort!="Earthworms"&complete&is.finite(betsi),.(
 captured=sum(count,na.rm=TRUE),measured=sum(is.finite(mass)),
 cwm_capture=weighted.mean(log(betsi),count,na.rm=TRUE),
 cwm_measured=if(any(is.finite(mass)))mean(log(betsi[is.finite(mass)])) else NA_real_
),by=.(cohort,site)]
save_t(proxy[,.(n_sites=.N,n_paired=sum(is.finite(cwm_measured)&is.finite(cwm_capture)),
 median_ratio_measured_to_capture=exp(median(cwm_measured-cwm_capture,na.rm=TRUE)),
 median_absolute_factor=exp(median(abs(cwm_measured-cwm_capture),na.rm=TRUE)),
 rho=cor(cwm_measured,cwm_capture,method="spearman",use="complete.obs")),by=cohort],"mass_selection_proxy")
# Leave-one-site-out empirical species means, as a diagnostic of data reuse.
pool_emp <- d[is.finite(mass)&!is.na(taxon),.(sum_mass=sum(mass),n_total=.N),by=.(cohort,taxon)]
site_emp <- d[is.finite(mass)&!is.na(taxon),.(site_sum=sum(mass),site_n=.N),by=.(cohort,site,taxon)]
site_emp <- merge(site_emp,pool_emp,by=c("cohort","taxon"))
site_emp[,loso:=fifelse(n_total>site_n,(sum_mass-site_sum)/(n_total-site_n),NA_real_)]
d[site_emp,on=.(cohort,site,taxon),loso:=i.loso]
los <- d[complete&is.finite(mass)&is.finite(emp),.(n=.N,n_loso=sum(is.finite(loso)),rho=if(sum(is.finite(loso))>=3&&uniqueN(emp[is.finite(loso)])>1&&uniqueN(loso[is.finite(loso)])>1)cor(emp[is.finite(loso)],loso[is.finite(loso)],method="spearman")else NA_real_,abs_log_shift=if(any(is.finite(loso)))median(abs(log(emp[is.finite(loso)])-log(loso[is.finite(loso)])))else NA_real_),by=.(cohort,site)]
save_t(los[,.(n_sites=.N,coverage_loso=sum(n_loso)/sum(n),median_abs_log_shift=median(abs_log_shift,na.rm=TRUE),median_rank_correlation=median(rho,na.rm=TRUE)),by=cohort],"empirical_loso")
# Species-level cross-validated allometry. No conversion used in main scenario.
cal <- list(); cal_pred <- list()
for(g in unique(d$cohort)){
 x <- unique(d[cohort==g&is.finite(emp)&is.finite(betsi),.(taxon,emp,betsi,n_mass)])
 # exclude rare empirical estimates from calibration only
 x <- x[n_mass>=5]
 if(nrow(x)<5||length(unique(x$betsi))<3) next
 fit <- lm(log(emp)~log(betsi),data=x)
 x[,pred_log:=sapply(seq_len(.N),function(i)predict(lm(log(emp)~log(betsi),data=x[-i]),newdata=x[i]))]
 x[,cohort:=g]; cal_pred[[g]] <- x
 cal[[g]] <- data.table(cohort=g,n_species=nrow(x),slope=unname(coef(fit)[2]),rho=cor(x$emp,x$betsi,method="spearman"),loo_rmse_log=sqrt(mean((log(x$emp)-x$pred_log)^2)),loo_median_factor=exp(median(abs(log(x$emp)-x$pred_log))),loo_rho=cor(log(x$emp),x$pred_log,method="spearman"))
}
save_t(rbindlist(cal),"calibration_diagnostic");save_t(rbindlist(cal_pred),"calibration_species_loo")
