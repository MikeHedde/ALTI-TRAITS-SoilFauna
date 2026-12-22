#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),"decision_grid_core.R"))
args<-commandArgs(TRUE);stopifnot(length(args)%in%c(2L,3L))
root<-args[1]; out<-args[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
save<-function(x,n)fwrite(x,file.path(out,paste0(n,".csv")),na="")
cap<-dg_capture(root);save(cap,"01_capture_curves")
by<-c("group","frame","scope","scenario","metric")
# Separate count-register curves: heterogeneous denominators and sparse references.
th<-rbindlist(lapply(c(.6,.8,.9),function(t)
 dg_threshold(cap[scope!="count_register"],by,t)))
save(th,"02_capture_thresholds")
save(dg_read(root,"s3_capture_v1/s3/10_new_group_reference_diagnostic.csv"),"03_S3_reference_diagnostic")
mc<-dg_combinations(dg_read(root,"method_complementarity_v1/04_scenarios.csv"))
save(mc,"04_protocol_grid")
save(dg_screen(mc),"05_protocol_threshold_sensitivity")
save(dg_read(root,"method_complementarity_v1/05_incremental.csv"),"06_marginal_gains")
save(dg_read(root,"method_complementarity_v1/06_barber_tri.csv"),"07_barber_tri_complementarity")
cost<-if(length(args)==3L)fread(args[3],na.strings=c("","NA"))else dg_default_cost()
save(cost,"08_cost_inputs")
ce<-dg_cost(mc,cost);save(ce,"09_protocol_costs");save(dg_pareto(mc,ce),"10_cost_pareto")
save(dg_read(root,"comparative_v1/05_individual_measurement.csv"),"11_individual_measurement")
# Separate linear workload for replicated monoliths / pitfall traps.
save(dg_repeat_cost(cap,cost),"12_capture_costs")
save(data.table(group=c("Carabidae_RMQS","Earthworms"),measurement="individual_mass",
  person_min_per_individual=NA_real_),"13_measurement_cost_inputs")
theme_grid<-theme_minimal(base_size=12)+theme(legend.position="bottom",panel.grid.minor=element_blank(),
  plot.title=element_text(face="bold"),strip.text=element_text(face="bold"))
p<-cap[scope!="count_register"&((group=="Earthworms"&frame=="common6")|(group=="Carabidae_RMQS"&frame=="extended10"))]
p[,group_label:=fifelse(group=="Earthworms","Vers de terre | 6 monolithes","Carabidés | 10 Barber")]
p[,criterion:=fcase(metric=="relative_richness","Richesse relative",metric=="reference_abundance_represented","Abondance représentée",
  metric=="incidence_coverage","Couverture d'incidence",scenario=="S1_mass","S1 | masse individuelle",
  scenario=="S2_species_mean_mass","S2 | moyenne spécifique",default="S3 | BETSI")]
p[,objective:=factor(fifelse(scenario=="inventory","Inventaire (médiane)","Distribution (P[W1 ≤ 0,10])"),levels=c("Inventaire (médiane)","Distribution (P[W1 ≤ 0,10])"))]
fig<-ggplot(p,aes(k,value,colour=criterion,shape=criterion))+
 geom_hline(yintercept=.8,linetype=2,colour="grey55")+geom_line(na.rm=TRUE)+geom_point(size=2,na.rm=TRUE)+
 facet_grid(objective~group_label,scales="free_x")+scale_x_continuous(breaks=1:10)+scale_y_continuous(limits=c(0,1),labels=scales::percent)+
 labs(x="Nombre d’unités",y=NULL,colour=NULL,shape=NULL,title="Effort de capture : deux objectifs distincts",
 subtitle="Référence observée au dernier point ; seuil de 80 % illustratif.")+theme_grid
ggsave(file.path(out,"F01_capture_vs_traits.png"),fig,width=11,height=7,dpi=160)
q<-mc[year==2025&frame=="all4"&combination%chin%c("PB+TM","PB+TM+GPD","PB+TM+DVAC","PB+TM+GPD+DVAC")]
q[,combination:=factor(combination,levels=c("PB+TM","PB+TM+GPD","PB+TM+DVAC","PB+TM+GPD+DVAC"))]
z<-melt(q,id.vars=c("group","combination"),measure.vars=c("median_richness_recovery","p_ge20","p_ge2traits"),variable.name="metric")
z[,criterion:=factor(as.character(metric),levels=c("median_richness_recovery","p_ge20","p_ge2traits"),
 labels=c("Richesse récupérée\n(médiane)","≥20 individus BETSI\n(part des sites positifs)","≥2 valeurs de trait\n(part des sites positifs)"))]
fig2<-ggplot(z,aes(combination,value,fill=group))+geom_col(position=position_dodge(width=.82),width=.72)+
 geom_hline(yintercept=.8,linetype=2,colour="grey45")+facet_wrap(~criterion,ncol=1)+
 scale_y_continuous(limits=c(0,1),labels=scales::percent)+scale_fill_manual(values=c(Carabidae="#226B93",Isopoda="#CA741A"))+
 labs(x=NULL,y=NULL,fill=NULL,title="Complémentarité RMQS 2025 : richesse et rendement",
 subtitle=paste0("Cadres appariés par groupe ; ",paste(unique(q[,paste0(group,": ",n_paired," stations (",n_union_positive," positives)")]),collapse=" ; ")))+theme_grid
ggsave(file.path(out,"F02_protocol_objectives.png"),fig2,width=10,height=8,dpi=160)
message("DECISION GRID SUCCESS")
