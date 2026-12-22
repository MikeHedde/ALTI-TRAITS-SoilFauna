#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
s3_plot_outputs<-function(dest){
# Interpretable visual comparisons: separate method and reference; conditional
# register curves visibly distinguished (dashed); structural endpoints noted.
labs_group<-c(Carabidae_RMQS="Carabidés · Barber",Earthworms="VDT · monolithes",Isopoda="Isopodes",Diplopoda="Diplopodes (2024)",Araneae="Araignées")
pal<-c(Carabidae_RMQS="#447D9B",Earthworms="#BC8150",Isopoda="#338568",Diplopoda="#9266A3",Araneae="#A16D31")
q<-fread(file.path(dest,"05_capture_curves.csv"))
old_w<-fread(file.path(dest,"07_carabid_10trap_measured.csv"))
q[,panel:=fcase(method=="pitfall-trap","Pièges Barber",method=="hand-sorting","Tri manuel",default="Monolithes VDT")]
q[,reference_label:=paste(reference,"unités de référence")]
sty<-theme_bw(base_size=12)+theme(legend.position="bottom",panel.grid.minor=element_blank(),plot.title=element_text(face="bold"),strip.background=element_rect(fill="#F0F0F0",colour=NA))
gp<-function(dt,y,title,sub,ylab,pc=FALSE){
 p<-ggplot(dt,aes(k,.data[[y]],color=group,linetype=frame))+geom_line(linewidth=.9,na.rm=TRUE)+geom_point(size=1.6,na.rm=TRUE)+facet_wrap(~panel+reference_label,scales="free_x",ncol=2)+scale_color_manual(values=pal,labels=labs_group,name=NULL)+scale_linetype_manual(values=c(V3_count_pool=1,conditional_register=2),labels=c(V3_count_pool="Pool V3",conditional_register="Registre : zéros provisoires"),name=NULL)+scale_x_continuous(breaks=1:10)+labs(title=title,subtitle=sub,x="Nombre d’unités",y=ylab)+sty
 if(pc)p<-p+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))
 p
}
ggsave(file.path(dest,"01_s3_w1.png"),gp(q,"median_w1","Distribution des valeurs spécifiques BETSI","Pondération par tous les effectifs attribuables ; IQR log du trait propre au groupe/méthode","W1 normalisé")+geom_hline(yintercept=.1,linetype=3,colour="grey50"),width=11,height=7,dpi=180)
ggsave(file.path(dest,"02_s3_reliability.png"),gp(q,"p_success","Probabilité d’approcher la distribution de référence","Tirages sans trait inclus ; référence observée et non vérité écologique","P(W1 ≤ 0,10)",TRUE)+geom_hline(yintercept=.8,linetype=3,colour="grey50"),width=11,height=7,dpi=180)
ggsave(file.path(dest,"03_richness.png"),gp(q,"median_richness","Récupération de la richesse identifiée","Référence observée ; médianes entre stations positives au plein effort","Richesse récupérée",TRUE)+geom_hline(yintercept=.9,linetype=3,colour="grey50"),width=11,height=7,dpi=180)
ggsave(file.path(dest,"04_coverage.png"),gp(q,"median_coverage","Couverture de l’échantillon par incidences","Non estimable avec une seule unité ; zéros provisoires pour les nouveaux groupes","Couverture estimée",TRUE),width=11,height=7,dpi=180)
ggsave(file.path(dest,"05_trait_availability.png"),gp(q,"median_trait_fraction","Couverture des effectifs par BETSI","Proportion des effectifs de chaque tirage ayant une valeur spécifique ; tirages sans captures exclus","Effectifs avec trait",TRUE),width=11,height=7,dpi=180)
ggsave(file.path(dest,"06_trait_yield.png"),gp(q,"p_ge20","Rendement : vingt individus attribuables à BETSI","Vingt individus ne garantissent pas la fidélité de la distribution","P(n ≥ 20)",TRUE),width=11,height=7,dpi=180)
p<-ggplot(old_w,aes(k,mean_p_w1_le_0_1,color=scenario))+geom_line(linewidth=.9)+geom_point()+geom_hline(yintercept=.8,linetype=2,colour="grey50")+scale_x_continuous(breaks=1:10)+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+scale_color_manual(values=c(mass="#193E71",emp="#D17B29",betsi="#27836B"),labels=c(mass="S1 Masse",emp="S2 Moyenne spécifique",betsi="S3 BETSI"),name=NULL)+labs(title="Carabidés : référence à dix pièges",subtitle="Support commun mesuré S1–S3 ; stations-années 2025 avec protocole complet",x="Nombre de pièges",y="P(W1 normalisé ≤ 0,10)")+sty
ggsave(file.path(dest,"07_carabid_10trap.png"),p,width=9,height=5.1,dpi=180)
a<-fread(file.path(dest,"10_new_group_reference_diagnostic.csv"))
a[,label:=paste0(group," · ",year," · ",ifelse(method=="pitfall-trap","Barber","tri manuel")," · ",nominal," unités")]
a[,label:=factor(label,levels=rev(unique(label)))]
p<-ggplot(a,aes(p_ref_lt2_traits,label,fill=group))+geom_col(width=.65)+geom_text(aes(label=scales::percent(p_ref_lt2_traits,accuracy=1)),hjust=-.12,size=3.5)+scale_fill_manual(values=pal,labels=labs_group,guide="none")+scale_x_continuous(labels=scales::label_percent(),limits=c(0,1.1),breaks=seq(0,1,.25))+labs(title="Références avec moins de deux valeurs BETSI distinctes",subtitle="Stations du registre retenues ; une distribution dégénérée peut donner W1 = 0",x="Proportion de stations à effort nominal complet",y=NULL)+sty
ggsave(file.path(dest,"08_reference_degeneracy.png"),p,width=10,height=5.5,dpi=180)

}
if(sys.nframe()==0L){a<-commandArgs(TRUE);stopifnot(length(a)==1L);s3_plot_outputs(a[1])}
