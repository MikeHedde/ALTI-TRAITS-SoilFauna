#!/usr/bin/env Rscript
# Aggregate-only comparison: no station histories exported.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
groups <- c(Carabidae_RMQS="Carabidés (Barber)",Earthworms="Vers de terre (monolithes)")
scenarios <- c(mass="S1 Masse individuelle",emp="S2 Moyenne spécifique observée",betsi="S3 BETSI")
goals <- c(relative_richness=.9,reference_abundance_represented=.95,incidence_coverage=.9)
metrics <- c(relative_richness="Richesse observée récupérée",reference_abundance_represented="Abondance de référence des taxons détectés",incidence_coverage="Couverture estimée (incidence)")
require_cols <- function(d, cols) {
  miss <- setdiff(cols,names(d)); if(length(miss)) stop("Missing columns: ",paste(miss,collapse=", "))
}
validate_grid <- function(d, ids, effort, levels) {
  require_cols(d,c(ids,effort))
  if(anyDuplicated(d[,c(ids,effort),with=FALSE])) stop("Duplicate effort row")
  if(!all(d[,.(ok=setequal(get(effort),levels)),by=ids]$ok)) stop("Incomplete effort grid")
}
first_goal <- function(k,x,target) {
  hits <- k[k<6 & is.finite(x) & x>=target]
  if(length(hits)) min(hits) else NA_integer_
}
audit_other <- function(d) {
  require_cols(d,c("project","yr","station","method","rep","code_ech","class","order","rank","valid_name","tot_abund"))
  z <- copy(d[project=="RMQS"])
  z[,group:=fcase(class=="Diplopoda","Diplopoda",order=="Isopoda","Isopoda",default=NA_character_)]
  z[,tot_abund:=suppressWarnings(as.numeric(tot_abund))]
  # Positive identified records only. Absence of group rows is NOT a verified zero.
  a <- z[!is.na(group), .(
    n_rows=.N,n_positive_units=uniqueN(code_ech[is.finite(tot_abund)&tot_abund>0]),
    n_positive_stations=uniqueN(station[is.finite(tot_abund)&tot_abund>0]),
    individuals=sum(tot_abund[is.finite(tot_abund)&tot_abund>0]),
    n_species=uniqueN(valid_name[rank %chin% c("S","sS")&is.finite(tot_abund)&tot_abund>0],na.rm=TRUE),
    n_species_level_individuals=sum(tot_abund[rank %chin% c("S","sS")&is.finite(tot_abund)&tot_abund>0]),
    n_invalid_count=sum(!is.finite(tot_abund)|tot_abund<0)
  ),by=.(group,yr,method)]
  a[,species_level_fraction:=fifelse(individuals>0,n_species_level_individuals/individuals,NA_real_)]
  setorder(a,group,yr,method); a
}
# Restrict exact binomial matching to explicit species-rank records in both
# sources; no genus means, fuzzy names, or subspecies merged via truncation.
species_key <- function(x) {
  x <- tolower(trimws(gsub("[[:space:]]+"," ",x)))
  x <- sub("^([a-z-]+ [a-z-]+)( |$).*","\\1",x)
  x[is.na(x)|!grepl("^[a-z-]+ [a-z-]+$",x)|grepl(" (sp|spp|indet)$",x)] <- NA_character_
  x
}
audit_length <- function(d,b) {
  require_cols(b,c("class","order","species","rank","raw_trait_value","trait_value"))
  z<-copy(d[project=="RMQS"])
  z[,group:=fcase(class=="Diplopoda","Diplopoda",order=="Isopoda","Isopoda",default=NA_character_)]
  z[,count:=suppressWarnings(as.numeric(tot_abund))]
  z<-z[!is.na(group)&is.finite(count)&count>0]
  z[,taxon:=fifelse(rank=="S",species_key(valid_name),NA_character_)]
  b<-copy(b[rank=="Species"&raw_trait_value=="Body_length"])
  b[,group:=fcase(class=="Diplopoda","Diplopoda",order=="Isopoda","Isopoda",default=NA_character_)]
  b[,value:=suppressWarnings(as.numeric(sub(",",".",as.character(trait_value),fixed=TRUE)))]
  b[,taxon:=species_key(species)]
  keys<-unique(b[!is.na(group)&is.finite(value)&value>0&!is.na(taxon),.(group,taxon)])
  z[,matched:=FALSE];z[keys,on=.(group,taxon),matched:=TRUE]
  a<-z[,.(n_individuals=sum(count),n_individuals_species=sum(count[!is.na(taxon)]),
          n_species=uniqueN(taxon,na.rm=TRUE),n_species_matched=uniqueN(taxon[matched],na.rm=TRUE),
          n_individuals_matched=sum(count[matched])),by=.(group,yr,method)]
  a[, `:=`(species_coverage=fifelse(n_species>0,n_species_matched/n_species,NA_real_),
          overall_abundance_coverage=n_individuals_matched/n_individuals,
          identified_abundance_coverage=fifelse(n_individuals_species>0,n_individuals_matched/n_individuals_species,NA_real_))]
  setorder(a,group,yr,method);a
}
run_comparison <- function(src, det, out, other=NULL, betsi=NULL) {
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  read <- function(f) fread(file.path(src,paste0(f,".csv")))
  save <- function(d,n) fwrite(d,file.path(out,paste0(n,".csv")))
  cov <- read("intermediate_coverage_curves")[design=="common6"&metric%chin%names(metrics)&cohort%chin%names(groups)]
  w <- read("effort_curves")[design=="common6"&scope=="common"&cohort%chin%names(groups)]
  anchor <- read("effort_curves_mass_scale_sensitivity")[design=="common6"&scope=="common"&cohort%chin%names(groups)]
  abundant <- read("effort_curves_min20")[scope=="common"&cohort%chin%names(groups)]
  indiv <- read("individual_curves")[scope=="common"&cohort%chin%names(groups)]
  stopifnot(setequal(cov$cohort,names(groups)),setequal(w$scenario,names(scenarios)),setequal(w$cohort,names(groups)))
  validate_grid(cov,c("cohort","metric"),"k",1:6)
  for(d in list(w,anchor,abundant)) validate_grid(d,c("cohort","scenario"),"k",1:6)
  stopifnot(all(w[k==6,abs(median_w1)<1e-8]),all(cov[k==6&metric!="incidence_coverage",abs(median-1)<1e-8]))
  stopifnot(all(w$mean_p_w1_le_0_1<=w$mean_valid_fraction+1e-8))
  cov[, threshold:=unname(goals[metric])]
  decisions <- cov[,.(n_sites=first(n_sites),target=first(threshold),first_k_before6=first_goal(k,median,first(threshold)),at_k6=median[k==6]),by=.(cohort,metric)]
  trait_decisions <- w[,.(n_sites=first(n_sites),target=.8,first_k_before6=first_goal(k,mean_p_w1_le_0_1,.8),at_k6=mean_p_w1_le_0_1[k==6]),by=.(cohort,scenario)]
  save(cov,"01_community_recovery");save(w,"02_distribution_effort_native");save(anchor,"03_distribution_effort_mass_anchor");save(abundant,"04_distribution_effort_min20");save(indiv,"05_individual_measurement")
  save(decisions,"06_goal_community");save(trait_decisions,"07_goal_distribution")
  for(n in c("analysis_pool","distribution_fidelity","site_rank_agreement","intermediate_trait_availability"))save(read(n),paste0("support_",n))
  ca <- fread(file.path(det,"detection_cumulative_summary.csv"))[k<=6,.(k,n_taxa=n_species,median,p25,p75,model="Carabidés : modèle de détection")]
  vd <- read("vdt_detection_cumulative")[,.(k,n_taxa,median,p25,p75,model="VDT : disponibilité constante")]
  bb <- read("vdt_detection_heterogeneity_summary")[,.(k,n_taxa,median=median_bb,p25=p25_bb,p75=p75_bb,model="VDT : disponibilité hétérogène")]
  b <- rbindlist(list(ca,vd,bb));save(b,"08_detection_models_separate");save(read("vdt_detection_heterogeneity_summary"),"09_vdt_detection_matched")
  if(!is.null(other)) {
    other_data<-fread(other,sep=";",encoding="Latin-1")
    save(audit_other(other_data),"10_other_taxa_positive_records")
    if(!is.null(betsi))save(audit_length(other_data,fread(betsi,sep=";",encoding="UTF-8",select=c("class","order","species","rank","raw_trait_value","trait_value"))),"11_other_taxa_BETSI_length_coverage")
  } else if(!is.null(betsi))stop("BETSI comparison requires the RMQS register")
  cov[,metric:=factor(metric,levels=names(metrics))]
  for(d in list(w,anchor,indiv))d[,scenario:=factor(scenario,levels=names(scenarios))]
  theme_set(theme_bw(base_size=12)+theme(legend.position="bottom",panel.grid.minor=element_blank(),plot.title=element_text(face="bold"),strip.background=element_rect(fill="#F0F0F0",colour=NA)))
  group_scale <- scale_color_manual(values=c(Carabidae_RMQS="#447D9B",Earthworms="#BC8150"),labels=groups,name=NULL)
  pct <- scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))
  plot_save <- function(p,n,h=5,w=10) ggsave(file.path(out,paste0(n,".png")),p,width=w,height=h,dpi=180)
  p <- ggplot(cov[is.finite(median)],aes(k,median,color=cohort))+geom_ribbon(aes(ymin=p25,ymax=p75,fill=cohort),alpha=.12,colour=NA,show.legend=FALSE)+geom_line(linewidth=.9)+geom_point()+facet_wrap(~metric,labeller=as_labeller(metrics))+group_scale+scale_fill_manual(values=c(Carabidae_RMQS="#447D9B",Earthworms="#BC8150"))+pct+scale_x_continuous(breaks=1:6)+labs(title="Complétude taxonomique et couverture",subtitle="Référence observée : 6 unités ; médianes et quartiles entre stations",x="Nombre d’unités (pièges ou monolithes)",y=NULL)
  plot_save(p,"01_community_recovery",5.5,12)
  p <- ggplot(w,aes(k,median_w1,color=cohort))+geom_line(linewidth=.9)+geom_point()+geom_hline(yintercept=.1,linetype=2,colour="grey50")+facet_wrap(~scenario,labeller=as_labeller(scenarios))+group_scale+scale_x_continuous(breaks=1:6)+labs(title="Convergence de la distribution des tailles",subtitle="Support commun S1–S3 ; W1 / IQR du log-trait de chaque scénario",x="Nombre d’unités",y="Distance W1 normalisée (médiane)")
  plot_save(p,"02_distribution_effort",5,12)
  p <- ggplot(anchor,aes(k,median_w1,color=cohort))+geom_line(linewidth=.9)+geom_point()+facet_wrap(~scenario,labeller=as_labeller(scenarios))+group_scale+scale_x_continuous(breaks=1:6)+labs(title="Sensibilité à la normalisation des distances",subtitle="Ancrage IQR de masse observée ; S3 converti via pente diagnostique (pas une estimation de masse)",x="Nombre d’unités",y="Distance W1, échelle masse commune")
  plot_save(p,"03_mass_anchor",5,12)
  p <- ggplot(w,aes(k,mean_p_w1_le_0_1,color=cohort))+geom_hline(yintercept=.8,linetype=2,colour="grey50")+geom_line(linewidth=.9)+geom_point()+facet_wrap(~scenario,labeller=as_labeller(scenarios))+group_scale+pct+scale_x_continuous(breaks=1:6)+labs(title="Fiabilité de la distribution reconstruite",subtitle="Fraction moyenne de tirages avec W1 normalisé ≤ 0,10 ; tirages vides inclus",x="Nombre d’unités",y="Probabilité de respecter la tolérance")
  plot_save(p,"04_reliability",5,12)
  p <- ggplot(indiv,aes(n,median_w1,color=cohort))+geom_line(linewidth=.9)+geom_point()+facet_wrap(~scenario,labeller=as_labeller(scenarios))+group_scale+geom_hline(yintercept=.1,linetype=2,colour="grey50")+labs(title="Effort de mesure au laboratoire",subtitle="Tirage d'individus mesurés ; uniquement stations avec ≥ 30 mesures communes",x="Nombre d’individus tirés",y="Distance W1 normalisée (médiane)")
  plot_save(p,"05_individual_measurement",5,12)
  p <- ggplot(b,aes(k,median,color=model))+geom_line(linewidth=.9)+geom_point()+pct+scale_color_manual(values=c("#447D9B","#BC8150","#7B5597"))+scale_x_continuous(breaks=1:6)+labs(title="Détection et disponibilité spatiale",subtitle="Modèles et pools différents ; comparaison descriptive, non équivalence des probabilités",x="Nombre d’unités",y="Probabilité cumulée médiane",color=NULL)
  plot_save(p,"06_detection",5.5,10)
  invisible(out)
}
if(sys.nframe()==0L) {
  a<-commandArgs(TRUE);if(length(a)<3L||length(a)>5L)stop("Usage: compare_groups.R V3_tables detection_tables output [RMQS_all_clean_sp.csv] [BETSI_dump.csv]")
  run_comparison(a[1],a[2],a[3],if(length(a)>=4L)a[4]else NULL,if(length(a)==5L)a[5]else NULL)
}
