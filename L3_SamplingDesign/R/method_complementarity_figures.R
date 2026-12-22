#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
mc_plot<-function(dest){
 p<-list(pool=fread(file.path(dest,"02_group_pool.csv")))
 core<-fread(file.path(dest,"06_barber_tri.csv"))
 res<-list(scenarios=fread(file.path(dest,"04_scenarios.csv")),incremental=fread(file.path(dest,"05_incremental.csv")))
sty<-theme_bw(base_size=12)+theme(legend.position="bottom",panel.grid.minor=element_blank(),plot.title=element_text(face="bold"),strip.background=element_rect(fill="#F0F0F0",colour=NA))
pal<-c(Carabidae="#447D9B",Isopoda="#338568",Diplopoda="#9266A3",Araneae="#A16D31")
labels<-c(Carabidae="Carabidés",Isopoda="Isopodes",Diplopoda="Diplopodes",Araneae="Araignées")
a<-melt(core,id.vars=c("group","year","n_paired"),measure.vars=c("p_gain_b_species","p_gain_b_trait"),variable.name="metric",value.name="proportion")
a[,metric:=factor(metric,levels=c("p_gain_b_species","p_gain_b_trait"),labels=c("Au moins une espèce supplémentaire","Au moins une valeur BETSI supplémentaire"))]
a[,label:=paste0(labels[group]," · ",year," (n=",n_paired,")")]
unresolved<-p$pool[method=="hand-sorting"&n_eligible_positive>0&n_eligible_identified==0,.(group,year)]
a[unresolved,on=.(group,year),proportion:=NA_real_]
a[, `:=`(label_text=ifelse(is.na(proportion),"Non évalué",scales::percent(proportion,accuracy=1)),label_x=fifelse(is.na(proportion),0,proportion))]
p<-ggplot(a,aes(proportion,label,fill=group))+geom_col(width=.65,na.rm=TRUE)+geom_text(aes(x=label_x,label=label_text),hjust=-.12,size=3.5)+facet_wrap(~metric,ncol=1)+scale_fill_manual(values=pal,guide="none")+scale_x_continuous(labels=scales::label_percent(),limits=c(0,1.12),breaks=seq(0,1,.25))+labs(title="Ce qu’ajoute le tri manuel aux pièges Barber",subtitle="Stations appariées, conditionnel à une union identifiée / avec trait ; registre non validé par groupe",x="Proportion des stations positives pour le critère",y=NULL)+sty
ggsave(file.path(dest,"01_barber_tri_gains.png"),p,width=10,height=7,dpi=180)
a<-res$scenarios[frame=="all4"&combination%chin%c("PB","TM","GPD","DVAC","PB+TM","PB+TM+GPD","PB+TM+DVAC","PB+TM+GPD+DVAC")]
a[,combination:=factor(combination,levels=c("PB","TM","GPD","DVAC","PB+TM","PB+TM+GPD","PB+TM+DVAC","PB+TM+GPD+DVAC"))]
z<-melt(a,id.vars=c("group","combination","n_paired"),measure.vars=c("p_ge20","p_ge2traits"),variable.name="metric",value.name="proportion")
z[,metric:=factor(metric,levels=c("p_ge20","p_ge2traits"),labels=c("Au moins 20 individus avec trait","Au moins 2 valeurs BETSI distinctes"))]
z[,panel:=paste0(labels[group]," (n=",n_paired,")")]
p<-ggplot(z,aes(proportion,combination,fill=metric))+geom_col(position=position_dodge(width=.8),width=.72)+facet_wrap(~panel)+scale_fill_manual(values=c("#447D9B","#BC8150"),name=NULL)+scale_x_continuous(labels=scales::label_percent(),limits=c(0,1),breaks=seq(0,1,.25))+labs(title="Rendement et diversité des valeurs de trait",subtitle="2025 · mêmes stations, 4 méthodes ; tri manuel carabidés non identifié à l’espèce",x="Proportion de stations positives",y=NULL)+sty
ggsave(file.path(dest,"02_four_method_yield.png"),p,width=10,height=5.5,dpi=180)
z<-melt(a,id.vars=c("group","combination","n_paired"),measure.vars=c("median_richness_recovery","median_trait_recovery"),variable.name="metric",value.name="proportion")
z[,metric:=factor(metric,levels=c("median_richness_recovery","median_trait_recovery"),labels=c("Richesse identifiée","Valeurs BETSI distinctes"))]
z[,panel:=paste0(labels[group]," (n=",n_paired,")")]
p<-ggplot(z,aes(proportion,combination,fill=metric))+geom_col(position=position_dodge(width=.8),width=.72)+facet_wrap(~panel)+scale_fill_manual(values=c("#447D9B","#338568"),name=NULL)+scale_x_continuous(labels=scales::label_percent(),limits=c(0,1),breaks=seq(0,1,.25))+labs(title="Fraction médiane de l’union observée récupérée",subtitle="2025 · union non exhaustive ; tri manuel carabidés non identifié à l’espèce",x="Fraction de l’union observée",y=NULL)+sty
ggsave(file.path(dest,"03_four_method_recovery.png"),p,width=10,height=5.5,dpi=180)
z<-melt(res$incremental,id.vars=c("group","combination","n_paired"),measure.vars=c("p_gain_species","p_gain_trait"),variable.name="metric",value.name="proportion")
z[,metric:=factor(metric,levels=c("p_gain_species","p_gain_trait"),labels=c("Une espèce supplémentaire","Une valeur BETSI supplémentaire"))]
z[,panel:=paste0(labels[group]," (n=",n_paired,")")]
p<-ggplot(z,aes(proportion,combination,fill=metric))+geom_col(position=position_dodge(width=.8),width=.72)+facet_wrap(~panel)+scale_fill_manual(values=c("#447D9B","#338568"),name=NULL)+scale_x_continuous(labels=scales::label_percent(),limits=c(0,1),breaks=seq(0,1,.25))+labs(title="Gain marginal au-delà du socle Barber + tri manuel",subtitle="2025 · mêmes stations ; tri manuel carabidés non identifié à l’espèce",x="Proportion des stations avec gain",y=NULL)+sty
ggsave(file.path(dest,"04_marginal_gains.png"),p,width=10,height=4.8,dpi=180)


z<-a[is.finite(median_w1_raw)]
z[,panel:=paste0(labels[group]," (référence informative : ",n_informative_ref," stations)")]
p<-ggplot(z,aes(median_w1_raw,combination,fill=group))+geom_col(width=.65)+facet_wrap(~panel,scales="free_x")+scale_fill_manual(values=pal,guide="none")+labs(title="Écart de distribution à l’union des quatre méthodes",subtitle="W1 brut sur log-longueur BETSI ; uniquement références avec ≥2 valeurs distinctes et sélection non vide",x="Médiane W1 (log-longueur), conditionnelle",y=NULL)+sty
ggsave(file.path(dest,"05_distribution_distance.png"),p,width=10,height=5.5,dpi=180)

}
if(sys.nframe()==0L){a<-commandArgs(TRUE);stopifnot(length(a)==1L);mc_plot(a[1])}
