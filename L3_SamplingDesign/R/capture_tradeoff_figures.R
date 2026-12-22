#!/usr/bin/env Rscript
# Presentation-style summaries from aggregate capture_tradeoff outputs only.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
args<-commandArgs(TRUE);stopifnot(length(args)==1);out<-normalizePath(args[1])
rd<-function(n)fread(file.path(out,paste0(n,".csv")))
save<-function(p,n,w=13.33,h=7.5)ggsave(file.path(out,paste0(n,".png")),p,width=w,height=h,dpi=190,bg="white")
navy<-"#173344";teal<-"#168579";grey<-"#77848D";orange<-"#C37A31";lite<-"#E8EEEE"
th<-theme_minimal(base_size=15)+theme(plot.title=element_text(face="bold",size=23,colour=navy),
 plot.subtitle=element_text(size=12.5,colour="#576C76"),plot.caption=element_text(size=9,hjust=0,colour="#576C76"),
 plot.title.position="plot",plot.caption.position="plot",panel.grid=element_blank(),strip.text=element_text(face="bold",size=15,colour=navy),
 axis.title=element_text(size=13),axis.text=element_text(size=12,colour=navy),legend.position="bottom",plot.margin=margin(15,18,14,18))
tr<-function(g){lab<-c(Carabidae_RMQS="Carabidés",Carabidae="Carabidés",Earthworms="Vers de terre",Araneae="Araignées",Isopoda="Isopodes",Diplopoda="Diplopodes"); z<-unname(lab[g]); z[is.na(z)]<-g[is.na(z)];z}
rd0<-rd("02_capture_count_weighing")
for(g in unique(rd0$group)){
 nom<-if(g=="Earthworms")6L else 10L
 d<-rd0[group==g&nominal==nom&strategy=="proportional"]
 if(!nrow(d))next
 d[,band:=ifelse(is.infinite(capture_high),paste0("≥ ",capture_low),paste0(capture_low,"–",capture_high-1))]
 d[,band:=paste0(band,"  (",n_sites," st.)")]
 levels<-unique(d[order(capture_low),band]);d[,band:=factor(band,levels=rev(levels))]
 d<-melt(d,id.vars=c("budget","band","n_sites","median_actual"),measure.vars=c("p_distribution","p_log_moments","p_raw_moments"),variable.name="metric",value.name="success")
 d[,metric:=factor(metric,levels=c("p_distribution","p_log_moments","p_raw_moments"),labels=c("Distribution (W1)","Moments log","Moments bruts"))]
 d[,label:=ifelse(n_sites<10,paste0("n<10\n",sprintf("%.0f",100*success),"%"),paste0(sprintf("%.0f",100*success),"%\n",sprintf("%.0f",median_actual)))]
 d[,display:=ifelse(n_sites<10,NA_real_,success)]
 d[,label_col:=ifelse(!is.na(display)&display>=.64,"white",navy)]
 p<-ggplot(d,aes(factor(budget),band,fill=display))+geom_tile(colour="white",linewidth=.65)+
    geom_text(aes(label=label,colour=label_col),size=3.45,lineheight=.94)+scale_colour_identity()+
    scale_fill_gradientn(colours=c("#F0F3F4","#B7DCD4",teal,"#115C53"),limits=c(0,1),na.value="#DADFE0",name="Réussite",labels=scales::percent,guide=guide_colourbar(barwidth=grid::unit(3,"in")))+
    facet_wrap(~metric,nrow=1)+labs(title=paste0(tr(g)," : individus capturés × budget de pesées"),
    subtitle=paste0("S1 · support à ",nom,if(g=="Earthworms")" monolithes"else" pièges"," · stratification proportionnelle · sous-ensembles entiers"),
    x="Budget maximal de pesées",y=if(g=="Earthworms")"Adultes/subadultes comptés (stations)"else"Individus comptés (stations)",
    caption="Pourcentage moyen par station, 200 réplications ; nombre réellement pesé médian sous chaque pourcentage. Gris : moins de 10 stations contributrices.\nClasses d’effectifs observées (efforts mélangés), non un seuil causal. 0 pesée si aucun individu disponible ou budget incompatible avec ≥1 pesée/espèce.\nRéférence = masses déjà observées au maximum ; tolérances exploratoires.")+th
 save(p,paste0("F01_capture_count_",g))
}
# Directly compare complete unit subsets at each weighing budget.
d<-rd("03_capture_units_weighing")[strategy=="proportional"&((group=="Earthworms"&nominal==6)|(group=="Carabidae_RMQS"&nominal==10))]
d[,cohort:=paste0(tr(group)," · ",n_sites," stations")]
d<-melt(d,id.vars=c("cohort","pb_effort","budget","median_actual"),measure.vars=c("p_distribution","p_log_moments","p_raw_moments"),variable.name="metric",value.name="success")
d[,metric:=factor(metric,levels=c("p_distribution","p_log_moments","p_raw_moments"),labels=c("Distribution W1","Moments log","Moments bruts"))]
d[,label:=paste0(sprintf("%.0f",100*success),"%\n",sprintf("%.0f",median_actual))]
d[,label_col:=ifelse(success>=.64,"white",navy)]
p<-ggplot(d,aes(factor(budget),factor(pb_effort),fill=success))+geom_tile(colour="white",linewidth=.65)+
 geom_text(aes(label=label,colour=label_col),size=3.35,lineheight=.94)+scale_colour_identity()+
 scale_fill_gradientn(colours=c("#F0F3F4","#B7DCD4",teal,"#115C53"),limits=c(0,1),name="Réussite",labels=scales::percent,guide=guide_colourbar(barwidth=grid::unit(3,"in")))+
 facet_grid(cohort~metric,scales="free_y",space="free_y",switch="y")+labs(title="Combien d’unités de prélèvement et de pesées ?",
 subtitle="S1 · mêmes stations à chaque effort · sélection proportionnelle par espèce",
 x="Budget maximal de pesées",y="Unités prélevées (Barber ou monolithes)",
 caption="Réussite moyenne par station ; nombre réellement pesé médian sous chaque pourcentage. 200 réplications.\n0 pesée si aucun individu disponible ou budget incompatible avec ≥1 pesée/espèce.\nRéférences : masses disponibles au maximum observé (10 Barber ou 6 monolithes), pas communauté réelle. Tolérances exploratoires.")+th+
 theme(strip.placement="outside",strip.text.y.left=element_text(angle=0,face="bold",size=11,colour=navy))
save(p,"F06_unit_effort_weighing",13.33,9.5)
# S3 exact equal-N comparison; keep two-method reference frames distinct.
d<-rd("07_equal_capture_S3")[weighting=="capture_count"&frame%chin%c("core","PB_GPD")]
d[,row:=paste0(tr(group)," · ",year," · ",ifelse(frame=="core","PB → PB+TM","PB → PB+GPD"))]
d[,row:=factor(row,levels=rev(unique(row)))]
d[,display:=ifelse(n_paired_informative>=10,100*(p_w1_aug-p_w1_base),NA_real_)]
d[,lab:=ifelse(n_paired_informative<10,paste0("n=",n_paired_informative),paste0(sprintf("%+.1f",display)," pts\n",n_paired_informative," st."))]
d[,label_col:=ifelse(is.finite(display)&abs(display)>12,"white",navy)]
lim<-max(12,abs(d$display[is.finite(d$display)]),na.rm=TRUE)
p<-ggplot(d,aes(factor(target),row,fill=display))+geom_tile(colour="white",linewidth=.7)+
 geom_text(aes(label=lab,colour=label_col),size=3.7,lineheight=.94)+scale_colour_identity()+
 scale_fill_gradient2(low=orange,mid="#F7F9F9",high=teal,midpoint=0,limits=c(-lim,lim),na.value="#DADFE0",name="Δ réussite (points)",guide=guide_colourbar(barwidth=grid::unit(3,"in")))+
 labs(title="La complémentarité persiste-t-elle à effectif capturé égal ?",
 subtitle="S3 · référence = union observée des deux méthodes · mêmes stations et même nombre total d’individus",
 x="Nombre d’individus capturés (incluant non identifiés / non appariés)",y=NULL,
 caption="Écart de fréquence de réussite (W1/IQR ≤ 0,1), combinaison − Barber, en points de pourcentage. IQR log-trait par espèce.\nGris : <10 stations faisables, référence avec ≥2 niveaux de trait. N égalisé après capture ; coûts et densité écologique non égalisés.")+th
save(p,"F02_S3_complementarity_equal_capture")
# Additional methods on same all4 station frame.
d<-rd("07_equal_capture_S3")[weighting=="capture_count"&frame=="all4"&contrast%chin%c("PB_TM -> PB_TM_GPD","PB_TM -> PB_TM_DVAC","PB_TM -> all4")]
d[,row:=paste0(tr(group)," · ",fcase(contrast=="PB_TM -> PB_TM_GPD","+ GPD",contrast=="PB_TM -> PB_TM_DVAC","+ DVAC",default="+ GPD + DVAC"))]
d[,row:=factor(row,levels=rev(unique(row)))]
d[,display:=ifelse(n_paired>=10,p_trait_gain,NA_real_)]
d[,lab:=ifelse(n_paired<10,paste0("n=",n_paired),ifelse(is.finite(display),paste0(sprintf("%.0f",100*display),"%\n",n_paired," st."),"NA"))]
d[,label_col:=ifelse(is.finite(display)&display>.6,"white",navy)]
p<-ggplot(d,aes(factor(target),row,fill=display))+geom_tile(colour="white",linewidth=.7)+geom_text(aes(label=lab,colour=label_col),size=3.8,lineheight=.94)+scale_colour_identity()+
 scale_fill_gradientn(colours=c("#F0F3F4","#B7DCD4",teal,"#115C53"),limits=c(0,1),na.value="#DADFE0",name="Gain",labels=scales::percent,guide=guide_colourbar(barwidth=grid::unit(3,"in")))+
 labs(title="Que gagnent les protocoles complémentaires à nombre égal ?",
 subtitle="S3 · RMQS 2025, cadre des quatre méthodes · ajout relatif à Barber + tri manuel",
 x="Nombre total d’individus capturés",y=NULL,
 caption="Fréquence appariée de retrouver davantage de valeurs distinctes de BETSI après ajout d’une méthode et raréfaction au même N.\n200 rangs aléatoires communs par station ; gris : moins de 10 stations faisables ou gain indéfini. Référence = union observée.")+th
save(p,"F03_S3_marginal_gain_equal_capture")
# SKR: uncertainty across Monte Carlo draws, paired common valid stations.
d<-rd("08_equal_capture_S3_SKR")[frame=="PB_GPD"&weighting=="capture_count"&group%chin%c("Carabidae","Araneae")&
 n_valid>=draws/2&median_pairs>=10]
d[,cohort:=tr(group)]
d[,transformation:=factor(scale,levels=c("log","raw"),labels=c("Taille log","Taille brute"))]
d[,portfolio:=ifelse(candidate=="base","PB","PB + GPD")]
pd<-position_dodge(width=.45)
p<-ggplot(d,aes(factor(target),median_delta_slope,colour=portfolio,group=portfolio))+geom_hline(yintercept=0,colour=grey,linetype=2)+
 geom_linerange(aes(ymin=p25_delta_slope,ymax=p75_delta_slope),position=pd,linewidth=.9)+
 geom_point(position=pd,size=3)+geom_line(position=pd,linewidth=.7)+
 scale_colour_manual(values=c(PB=grey,`PB + GPD`=teal),name=NULL)+
 facet_grid(cohort~transformation,scales="free_y")+labs(title="La complémentarité ne garantit pas la restitution de la SKR",
 subtitle="S3 · RMQS 2025 · écart de pente K ~ S² à la référence observée de l’union",
 x="Effectif exact capturé",y="Écart de pente à la référence",
 caption="Médiane et intervalle interquartile entre réplications (pas un IC). Au moins 10 stations communes informatives, ≥100/200 ajustements valides.\nMême support par comparaison à chaque effectif ; le support et la pente de référence peuvent varier entre effectifs.")+th+
 theme(panel.grid.major.y=element_line(colour=lite))
save(p,"F07_S3_SKR_equal_capture")
if(file.exists(file.path(out,"14_protocol_paired_delta.csv"))){
 d<-rd("14_protocol_paired_delta")[strategy=="proportional"&pb_effort==10]
 q<-melt(d,id.vars=c("budget","n_sites"),measure.vars=c("p_w1_PB","p_w1_combo","p_log_PB","p_log_combo","p_raw_PB","p_raw_combo"),variable.name="key",value.name="success")
 q[,portfolio:=ifelse(grepl("combo$",key),"PB + GPD","PB")]
 q[,metric:=factor(sub("_PB$|_combo$","",key),levels=c("p_w1","p_log","p_raw"),labels=c("Distribution W1","Moments log","Moments bruts"))]
 p<-ggplot(q,aes(factor(budget),success,colour=portfolio,group=portfolio))+geom_hline(yintercept=.8,colour=grey,linetype=2)+geom_line(linewidth=1.1)+geom_point(size=3)+
  scale_colour_manual(values=c(PB=grey,`PB + GPD`=teal),name=NULL)+scale_y_continuous(limits=c(0,1),labels=scales::percent)+facet_wrap(~metric,nrow=1)+
  labs(title="L’ajout de GPD augmente-t-il la fidélité des masses ?",
   subtitle=paste0("S1 · ",first(d$n_sites)," stations strictement appariées · 10 Barber identiques avec/sans GPD entier · stratification par espèce"),
   x="Budget maximal de pesées",y="Réussite",
   caption="Référence = masses déjà mesurées de l’union PB+GPD. L’ajout de GPD augmente l’effort, sans égalisation du nombre capturé.\nSupport limité et pesées sélectives selon méthode ; 200 tirages, budget plafonné à ce qui est disponible, impossibilités incluses.")+th+theme(panel.grid.major.y=element_line(colour=lite))
 save(p,"F04_S1_protocol_capture_weighing")
 d<-rd("10_equal_measured_S1")[weighting=="capture_count"]
 d[,label:=paste0("n=",n_paired)]
 p<-ggplot(d,aes(factor(target),delta_w1,group=1))+geom_hline(yintercept=0,linetype=2,colour=grey)+
 geom_line(colour=teal,na.rm=TRUE)+geom_point(aes(colour=n_paired>=10),size=4,na.rm=TRUE)+geom_text(aes(label=label),vjust=-1,size=4,na.rm=TRUE)+
 scale_colour_manual(values=c(`TRUE`=teal,`FALSE`=grey),guide="none")+labs(title="PB + GPD : comparaison à nombre de masses identique",
 subtitle="S1 · individus déjà pesés seulement · mêmes stations et référence mesurée de l’union",
 x="Nombre exact de masses sélectionnées",y="Δ W1 (PB+GPD − PB)",
 caption="Médiane des écarts signés appariés, à taille de sélection identique ; négatif = rapprochement de l’union mesurée.\nPoints gris : moins de 10 stations appariées, exploratoire. Les masses non mesurées ne sont pas imputées.")+th+theme(panel.grid.major.y=element_line(colour=lite))
 save(p,"F05_S1_equal_measured")
}
message("CAPTURE TRADEOFF FIGURES SUCCESS")
