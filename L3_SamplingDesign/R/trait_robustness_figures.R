tr_plot<-function(out){
 read<-function(n)fread(file.path(out,paste0(n,".csv")),na.strings=c("","NA"))
 gname<-c(Carabidae_RMQS="Carabidés",Earthworms="Vers de terre",Araneae="Araignées",Isopoda="Isopodes",Diplopoda="Diplopodes",Carabidae="Carabidés")
 sty<-theme_minimal(base_size=12)+theme(legend.position="bottom",panel.grid.minor=element_blank(),plot.title=element_text(face="bold"),strip.text=element_text(face="bold"))
 p_save<-function(p,n,w=11,h=6)ggsave(file.path(out,paste0(n,".png")),p,width=w,height=h,dpi=150)
 lab<-function(d){d[,group_label:=unname(gname[group])];d}
 d<-lab(read("09_metric_thresholds"));a<-d[support=="S1_S2_S3_common"&scenario=="S1"&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
 v<-melt(a,id.vars=c("group_label","k"),measure.vars=c("p_W1","p_W2","p_KS","p_SK"),variable.name="metric")
 v[,metric:=factor(metric,levels=c("p_W1","p_W2","p_KS","p_SK"),labels=c("W1 ≤ 0,1","W2 ≤ 0,1","KS ≤ 0,1","|ΔS| ≤ 0,25 et |ΔK| ≤ 0,5"))]
 p<-ggplot(v,aes(k,value,colour=metric))+geom_line()+geom_point()+facet_wrap(~group_label,scales="free_x")+scale_x_continuous(breaks=1:10)+scale_y_continuous(limits=c(0,1),labels=scales::percent)+geom_hline(yintercept=.8,linetype=2,colour="grey50")+labs(title="Fidélité : la décision dépend-elle du critère ?",subtitle="S1 · seuils exploratoires, non équivalents entre métriques ; échecs de calcul inclus",x="Unités de capture",y="Proportion de répétitions",colour=NULL)+sty
 p_save(p,"F01_metric_sensitivity")
 z<-lab(read("06_convergence"));s<-z[support=="LOSO_common"&comparison=="heldout_S1"&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
 p<-ggplot(s,aes(k,w1,colour=scenario))+geom_line()+geom_point()+facet_wrap(~group_label,scales="free_x")+scale_x_continuous(breaks=1:10)+geom_hline(yintercept=.1,linetype=2,colour="grey50")+labs(title="S4 : validation sur stations exclues",subtitle="W1 par rapport à S1 observée, même support LOSO ; S2 et S4 calibrés sans la station cible",x="Unités de capture",y="W1 / IQR de log-masse",colour=NULL)+sty
 p_save(p,"F02_S4_heldout")
 s<-lab(read("08_SKR_paired"));s<-s[support=="LOSO_common"&comparison=="heldout_S1"&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
 p<-ggplot(s,aes(k,median_delta_slope,colour=scenario,fill=scenario))+geom_hline(yintercept=0,linetype=2,colour="grey50")+geom_ribbon(aes(ymin=p25_delta_slope,ymax=p75_delta_slope),alpha=.12,colour=NA)+geom_line(na.rm=TRUE)+geom_point(na.rm=TRUE)+facet_wrap(~group_label,scales="free_x")+scale_x_continuous(breaks=1:10)+labs(title="SKR : biais de pente sur des stations appariées",subtitle="K de Pearson ~ S², écart à S1 ; au moins 10 stations informatives par tirage",x="Unités de capture",y="Δ pente",colour=NULL,fill=NULL)+sty
 p_save(p,"F03_SKR_paired")
 s<-z[support=="count_register"&((method=="pitfall-trap"&reference==6)|(method=="monolith"&reference==6))]
 v<-melt(s,id.vars=c("group_label","k"),measure.vars=c("bin_weight_recovered","range_weight_recovered","mean_p_valid","mean_p_moments"),variable.name="metric")
 v[,metric:=factor(metric,levels=c("bin_weight_recovered","range_weight_recovered","mean_p_valid","mean_p_moments"),labels=c("Poids des classes récupérées","Poids dans la gamme observée","Distribution calculable","Moments calculables"))]
 p<-ggplot(v,aes(k,value,colour=group_label))+geom_line(na.rm=TRUE)+geom_point(na.rm=TRUE)+facet_wrap(~metric)+scale_x_continuous(breaks=1:6)+scale_y_continuous(limits=c(0,1),labels=scales::percent)+labs(title="Couverture fonctionnelle des captures",subtitle="S3 sur registre ; déciles groupés du log-trait, références de six unités ; couverture conditionnelle et taux de calcul (tous tirages)",x="Unités de capture",y="Proportion",colour=NULL)+sty
 p_save(p,"F04_functional_coverage",11,8)
 s<-lab(read("11_measurement_strategies"))[matched_feasible==1]
 s[,strategy:=factor(strategy,levels=c("random","stratified_proportional","stratified_training_SD"),labels=c("Aléatoire","Stratifié proportionnel","Stratifié selon variance externe"))]
 p<-ggplot(s,aes(n,w1,colour=strategy))+geom_line()+geom_point()+facet_wrap(~group_label)+scale_x_continuous(breaks=c(5,10,20,30))+labs(title="Sélection des individus à peser",subtitle="Même support entre stratégies à chaque budget ; stations éligibles variables selon le budget",x="Individus mesurés",y="W1 / IQR de log-masse",colour=NULL)+sty
 p_save(p,"F05_measurement_strategy")
 f<-file.path(out,"13_detection_trait_meta.csv")
 if(file.exists(f)){
  s<-lab(read("13_detection_trait_meta"))[min_detected_sites==7]
  s[,label:=paste(group_label,method,trait,sep=" · ")]
  p<-ggplot(s,aes(OR_per_doubling,reorder(label,OR_per_doubling),colour=trait))+geom_vline(xintercept=1,linetype=2)+geom_errorbar(aes(xmin=OR_low,xmax=OR_high),orientation="y",width=.18)+geom_point()+scale_x_log10()+labs(title="Taille et répétition des captures",subtitle="Méthode conditionnelle sur taxon détecté ; association, pas détection individuelle ni occupation",x="Rapport de cotes par doublement du trait (IC 95 %)",y=NULL,colour=NULL)+sty
  p_save(p,"F06_conditional_detection",11,max(5,.35*nrow(s)+2))
 }
 s<-read("03_spider_raw_coverage");s[,coverage:=matched_individuals/individuals];s[,label:=paste(yr,method)]
 p<-ggplot(s,aes(reorder(label,coverage),coverage))+geom_col(fill="#A16D31")+coord_flip()+scale_y_continuous(limits=c(0,1),labels=scales::percent)+labs(title="Araignées : rattachement aux longueurs BETSI",subtitle="Registre brut RMQS positif, avant filtre de complétude",x=NULL,y="Part des individus avec un trait assigné")+sty
 p_save(p,"F07_spider_trait_coverage",10,5.5)
 # Moment fidelity separately: joint tolerance can hide which moment fails.
 s<-lab(read("07_absolute_moment_errors"))[support=="LOSO_common"&comparison=="heldout_S1"&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
 v<-melt(s,id.vars=c("group_label","k","scenario"),measure.vars=c("skew_error","kurt_error","gap_error","skew_raw_error","kurt_raw_error"),variable.name="metric")
 v[,metric:=factor(metric,levels=c("skew_error","kurt_error","gap_error","skew_raw_error","kurt_raw_error"),labels=c("Skewness (log)","Kurtosis (log)","Écart à K = S² + 1 (log)","Skewness (brut)","Kurtosis (brut)"))]
 p<-ggplot(v,aes(k,value,colour=scenario))+geom_line(na.rm=TRUE)+geom_point(na.rm=TRUE)+facet_grid(metric~group_label,scales="free")+scale_x_continuous(breaks=1:10)+labs(title="Convergence des moments de la distribution",subtitle="Médianes des erreurs absolues par station ; S1 tenue à l'écart pour S2/S4",x="Unités de capture",y="Erreur absolue",colour=NULL)+sty
 p_save(p,"F08_moment_errors",11,12)
 # All three distances as continuous errors, not only threshold percentages.
 s<-z[support=="LOSO_common"&comparison=="heldout_S1"&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
 v<-melt(s,id.vars=c("group_label","k","scenario"),measure.vars=c("w1","w2","ks"),variable.name="metric")
 v[,metric:=factor(metric,levels=c("w1","w2","ks"),labels=c("Wasserstein-1 / IQR","Wasserstein-2 / IQR","Kolmogorov-Smirnov"))]
 p<-ggplot(v,aes(k,value,colour=scenario))+geom_line(na.rm=TRUE)+geom_point(na.rm=TRUE)+facet_grid(metric~group_label,scales="free")+scale_x_continuous(breaks=1:10)+labs(title="Fidélité hors station selon trois distances",subtitle="Mêmes stations et individus de référence ; les unités des distances diffèrent",x="Unités de capture",y="Distance médiane",colour=NULL)+sty
 p_save(p,"F09_distance_curves",11,9)

}
