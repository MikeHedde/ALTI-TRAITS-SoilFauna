#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(data.table)})
args<-commandArgs(TRUE);stopifnot(length(args)==1L);out<-args[1]
rd<-function(n)fread(file.path(out,paste0(n,".csv")))
theme0<-theme_minimal(base_size=14)+theme(plot.title=element_text(face="bold",size=21,colour="#173344"),
 plot.subtitle=element_text(size=12,colour="#526873"),plot.caption=element_text(size=9,hjust=0),
 legend.position="bottom",panel.grid.minor=element_blank(),strip.text=element_text(face="bold",size=14),plot.margin=margin(14,18,14,18))
col<-c("Moyenne log"="#168579","Variance log"="#8DBCA2","Skewness log"="#D27A33","Kurtosis log"="#993E68")
lab<-c(mean_log="Moyenne log",var_log="Variance log",skew_log="Skewness log",kurt_log="Kurtosis log")
d<-rd("environment_effect_stability")[scenario=="S1"&((group=="Carabidae_RMQS"&nominal==10)|(group=="Earthworms"&nominal==6))&is.finite(beta_full)]
d[,cohort:=ifelse(group=="Carabidae_RMQS","Carabidés · 24 stations","Vers de terre · 320 stations")]
q<-d[,.(med=median(p_success_all),lo=min(p_success_all),hi=max(p_success_all)),by=.(cohort,metric,k)]
q[,indicator:=factor(lab[metric],levels=names(col))]
p<-ggplot(q,aes(k,med,colour=indicator))+geom_hline(yintercept=.8,linetype=2,colour="grey50")+
 geom_line(linewidth=1.2)+geom_point(size=3)+facet_wrap(~cohort,scales="free_x")+scale_colour_manual(values=col,name=NULL)+
 scale_x_continuous(breaks=seq(2,10,2))+scale_y_continuous(limits=c(0,1),labels=scales::percent)+
 labs(title="Les réponses à l'environnement ne sont pas toutes robustes",
 subtitle="Médiane sur neuf covariables : probabilité de retrouver la pente standardisée de la référence",
 x="Unités prélevées (Barber ou monolithes)",y="Succès des tirages",
 caption="200 tirages emboîtés. Critère : écart de pente ≤0,1 écart-type pour un écart-type du prédicteur et ≥80 % du support informatif de référence.\nMinimum 20 stations et 5 valeurs distinctes du prédicteur. Pentes univariées descriptives, pas d'inférence causale. Médiane sur les prédicteurs, pas une probabilité conjointe ; référence maximale = identité.")+theme0
ggsave(file.path(out,"F01_environment_slopes.png"),p,width=13.33,height=7.5,dpi=180,bg="white")
d<-rd("SKR_capture_stability")[scenario=="S1"&multiplier==1&((group=="Carabidae_RMQS"&nominal==10)|(group=="Earthworms"&nominal==6))]
d[,cohort:=ifelse(group=="Carabidae_RMQS","Carabidés · 24/24 réf. informatives","Vers de terre · 184/320 réf. informatives")]
d[,echelle:=factor(scale,levels=c("log","raw"),labels=c("Log-masses","Masses brutes"))]
p<-ggplot(d,aes(k,p_joint,colour=echelle))+geom_hline(yintercept=.8,linetype=2,colour="grey50")+
 geom_line(linewidth=1.2)+geom_point(size=3)+facet_wrap(~cohort,scales="free_x")+scale_colour_manual(values=c("#168579","#C37A31"),name=NULL)+
 scale_x_continuous(breaks=seq(2,10,2))+scale_y_continuous(limits=c(0,1),labels=scales::percent)+
 labs(title="La fidélité de la SKR dépend fortement de l'échelle",
 subtitle="Régression de la kurtosis de Pearson sur la skewness au carré",
 x="Unités prélevées",y="Succès conjoint des tirages",
 caption="200 tirages. Écarts absolus à la référence maximale observée : pente ≤0,1, intercept ≤0,25, RMSE résiduelle ≤0,5 ; ≥80 % du support.\nLes deux échelles se superposent chez les VdT. Tolérances illustratives ; effort maximal = identité de référence.")+theme0
ggsave(file.path(out,"F02_SKR_joint.png"),p,width=13.33,height=7.5,dpi=180,bg="white")
message("ENVIRONMENT FIGURES SUCCESS")
