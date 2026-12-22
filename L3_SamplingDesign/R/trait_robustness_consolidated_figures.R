#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
args<-commandArgs(TRUE);stopifnot(length(args)==1L)
out<-args[1];stopifnot(dir.exists(out))
read<-function(stem)rbindlist(lapply(list.files(out,paste0("^",stem,".*[.]csv$"),full.names=TRUE),fread),fill=TRUE)
lab<-function(x){x[,cohort_label:=fcase(group=="Carabidae_RMQS","Carabidés",group=="Earthworms","Vers de terre",group=="Araneae","Araignées",group=="Isopoda","Isopodes",group=="Diplopoda","Diplopodes",default=NA_character_)];x}
theme_tc<-theme_minimal(base_size=12)+theme(legend.position="bottom",panel.grid.minor=element_blank(),plot.title=element_text(face="bold"),strip.text=element_text(face="bold"))
savep<-function(p,n,w=12,h=7)ggsave(file.path(out,paste0(n,".png")),p,width=w,height=h,dpi=160,bg="white")
pal<-c(S1="#363E45",S2="#D97B24",S3="#3A9188",S2_LOSO="#D97B24",S4_LOSO="#3C72B7")
ref_label<-function(z){z[,frame_label:=paste0(cohort_label," · ",reference," unités")];z}
c0<-ref_label(lab(read("01_capture_")));s0<-ref_label(lab(read("02_capture_SKR_")))
c<-c0[support=="LOSO_common"&comparison=="heldout_S1"&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
v<-melt(c,id.vars=c("frame_label","k","scenario"),measure.vars=c("w1","w2","ks"),variable.name="metric")
v[,metric:=factor(metric,levels=c("w1","w2","ks"),labels=c("Wasserstein-1 / IQR","Wasserstein-2 / IQR","Kolmogorov-Smirnov"))]
p<-ggplot(v,aes(k,value,colour=scenario))+geom_line()+geom_point()+facet_grid(metric~frame_label,scales="free")+scale_colour_manual(values=pal)+scale_x_continuous(breaks=1:10)+labs(title="Reconstruire la distribution observée",subtitle="Validation hors station · médianes de site, sous-ensembles exacts à référence complète",x="Unités de capture",y="Distance",colour=NULL)+theme_tc
savep(p,"F01_capture_distances",12,9)
v<-melt(c,id.vars=c("frame_label","k","scenario"),measure.vars=c("skew_MAE","kurt_MAE","skew_raw_MAE","kurt_raw_MAE"),variable.name="metric")
v[,metric:=factor(metric,levels=c("skew_MAE","kurt_MAE","skew_raw_MAE","kurt_raw_MAE"),labels=c("Skewness log","Kurtosis log","Skewness brute","Kurtosis brute"))]
p<-ggplot(v,aes(k,value,colour=scenario))+geom_line()+geom_point()+facet_grid(metric~frame_label,scales="free")+scale_colour_manual(values=pal)+scale_x_continuous(breaks=1:10)+labs(title="Convergence des moments supérieurs",subtitle="Erreurs absolues médianes, comparaisons sur support LOSO",x="Unités de capture",y="Erreur absolue",colour=NULL)+theme_tc
savep(p,"F02_capture_moments",12,10)
s<-s0[support=="LOSO_common"&comparison=="heldout_S1"&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
p<-ggplot(s,aes(k,median_delta_slope,colour=scenario,fill=scenario))+geom_hline(yintercept=0,linetype=2)+geom_ribbon(aes(ymin=p25_delta_slope,ymax=p75_delta_slope),alpha=.12,colour=NA)+geom_line()+geom_point()+facet_grid(scale~frame_label,scales="free")+scale_colour_manual(values=pal)+scale_fill_manual(values=pal)+scale_x_continuous(breaks=1:10)+labs(title="SKR : écart de pente par rapport à S1",subtitle="Relations K ~ S², mêmes stations informatives par contraste ; ruban = IQR des tirages",x="Unités de capture",y="Différence de pente",colour=NULL,fill=NULL)+theme_tc
savep(p,"F03_capture_SKR",12,8)
cov<-lab(read("03_calibration_coverage_"));cov[,frame_label:=paste0(cohort_label," · ",nominal," unités")]
p<-ggplot(cov,aes(minimum,individual_coverage,colour=frame_label))+geom_line()+geom_point()+scale_y_continuous(limits=c(0,1),labels=scales::percent)+scale_x_continuous(breaks=c(5,10,20,30))+labs(title="Coût taxonomique d'une calibration S4 plus exigeante",subtitle="Part des individus observés dont l'espèce reste éligible hors station ; au moins deux autres stations",x="Minimum de mesures par espèce dans la calibration",y="Couverture des individus",colour=NULL)+theme_tc
savep(p,"F04_calibration_coverage",11,6)
x<-lab(read("04_calibration_fidelity_"));x[,frame_label:=paste0(cohort_label," · ",nominal," unités")]
x<-x[scenario=="S4_LOSO"]
v<-melt(x,id.vars=c("frame_label","minimum","weighting"),measure.vars=c("w1","w2","skew_MAE","kurt_MAE","skew_raw_MAE","kurt_raw_MAE"),variable.name="metric")
v[,metric:=factor(metric,levels=c("w1","w2","skew_MAE","kurt_MAE","skew_raw_MAE","kurt_raw_MAE"),labels=c("W1","W2","Skewness log","Kurtosis log","Skewness brute","Kurtosis brute"))]
p<-ggplot(v,aes(minimum,value,colour=weighting))+geom_line()+geom_point()+facet_grid(metric~frame_label,scales="free_y")+scale_x_continuous(breaks=c(5,10,20,30))+labs(title="S4 : sensibilité de la fidélité aux exigences de calibration",subtitle="Supports différents entre seuils (voir F04) ; pondérations comparées sur un support identique à chaque seuil",x="Minimum de mesures par espèce",y="Distance ou erreur absolue",colour="Pondération")+theme_tc
savep(p,"F05_calibration_fidelity",14,12)
j<-ref_label(lab(read("07_joint_measurement_")));js<-ref_label(lab(read("08_joint_SKR_")))
main<-c("random","proportional","training_SD","rare_census_3")
j[,strategy:=factor(strategy,levels=c("random","proportional","training_SD","rare_census_2","rare_census_3","rare_census_5"))]
js[,strategy:=factor(strategy,levels=levels(j$strategy))]
a<-j[budget_type=="absolute"&strategy%in%main&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
v<-melt(a,id.vars=c("frame_label","k","budget","strategy"),measure.vars=c("p_w1","p_SK","p_SK_raw","p_feasible"),variable.name="criterion")
v[,criterion:=factor(criterion,levels=c("p_w1","p_SK","p_SK_raw","p_feasible"),labels=c("W1 ≤ 0,1","Moments log","Moments bruts","Stratégie réalisable"))]
v[,budget_f:=factor(budget,levels=sort(unique(budget)))];v[,k_f:=factor(k,levels=sort(unique(k)))]
p<-ggplot(v,aes(budget_f,k_f,fill=value))+geom_tile(colour="white",linewidth=.4)+facet_grid(frame_label+criterion~strategy,scales="free_y",space="free_y")+scale_fill_viridis_c(limits=c(0,1),labels=scales::percent,na.value="grey90")+labs(title="Capturer davantage ou peser davantage ?",subtitle="Taux sur tous tirages ; moments : |ΔS| ≤ 0,25 et |ΔK| ≤ 0,5 ; seuils exploratoires",x="Budget de pesée (individus, plafonné à ce qui est capturé)",y="Unités de capture",fill=NULL)+theme_tc
savep(p,"F06_joint_decision",15,15)
b<-j[k==reference&budget_type=="absolute"&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
v<-melt(b,id.vars=c("frame_label","budget","strategy"),measure.vars=c("pair_delta_w1","pair_delta_kurt_MAE","pair_delta_kurt_raw_MAE","p_feasible"),variable.name="metric")
v[,metric:=factor(metric,levels=c("pair_delta_w1","pair_delta_kurt_MAE","pair_delta_kurt_raw_MAE","p_feasible"),labels=c("Δ W1 vs aléatoire","Δ erreur kurtosis log","Δ erreur kurtosis brute","Faisabilité"))]
p<-ggplot(v,aes(budget,value,colour=strategy))+geom_hline(yintercept=0,linetype=2,colour="grey60")+geom_line(na.rm=TRUE)+geom_point(na.rm=TRUE)+facet_grid(metric~frame_label,scales="free_y")+scale_x_continuous(breaks=c(5,10,20,30,50,100))+labs(title="Pesées stratifiées : gain et limite de faisabilité",subtitle="Deltas appariés par tirage face au tirage aléatoire ; effort de capture maximal",x="Budget de pesée (individus)",y="Delta ou proportion",colour=NULL)+theme_tc
savep(p,"F07_selection_fidelity",13,11)
b<-js[k==reference&budget_type=="absolute"&strategy%in%main&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
p<-ggplot(b,aes(budget,median_delta_slope,colour=strategy,fill=strategy))+geom_hline(yintercept=0,linetype=2)+geom_ribbon(aes(ymin=p25_delta_slope,ymax=p75_delta_slope),alpha=.10,colour=NA)+geom_line(na.rm=TRUE)+geom_point(na.rm=TRUE)+facet_grid(scale~frame_label,scales="free_y")+scale_x_continuous(breaks=c(5,10,20,30,50,100))+labs(title="SKR : sensibilité au nombre d'individus pesés",subtitle="À effort de capture maximal ; mêmes stations informatives pour estimation et référence",x="Budget absolu d'individus",y="Δ pente",colour=NULL,fill=NULL)+theme_tc
savep(p,"F08_selection_SKR",13,8)
r<-ref_label(lab(read("11_register_capture")))
r<-r[reference==6&method%chin%c("pitfall-trap","monolith")]
v<-melt(r,id.vars=c("cohort_label","k"),measure.vars=c("bin_weight","range_weight","p_valid","p_moments"),variable.name="metric")
v[,metric:=factor(metric,levels=c("bin_weight","range_weight","p_valid","p_moments"),labels=c("Poids classes récupérées","Poids dans gamme observée","Distribution calculable","Moments calculables"))]
p<-ggplot(v,aes(k,value,colour=cohort_label))+geom_line()+geom_point()+facet_wrap(~metric)+scale_y_continuous(limits=c(0,1),labels=scales::percent)+scale_x_continuous(breaks=1:6)+labs(title="S3 : couverture fonctionnelle et faisabilité",subtitle="Tous groupes · référence de six unités ; médianes conditionnelles et taux incluant les échecs",x="Unités de capture",y="Proportion",colour=NULL)+theme_tc
savep(p,"F09_S3_coverage",12,8)
s3<-ref_label(lab(read("12_register_SKR")))
s3<-s3[reference==6&method%chin%c("pitfall-trap","monolith")]
p<-ggplot(s3,aes(k,median_delta_slope,colour=cohort_label))+geom_hline(yintercept=0,linetype=2)+geom_line(na.rm=TRUE)+geom_point(na.rm=TRUE)+facet_wrap(~scale,scales="free_y")+scale_x_continuous(breaks=1:6)+labs(title="S3 : récupération de la pente SKR",subtitle="Seuls les groupes avec assez de stations à moments calculables contribuent",x="Unités de capture",y="Δ pente",colour=NULL)+theme_tc
savep(p,"F10_S3_SKR",12,6)
cs<-ref_label(lab(read("06_calibration_SKR_")))[scenario=="S4_LOSO"]
p<-ggplot(cs,aes(minimum,median_delta_slope,colour=weighting))+geom_hline(yintercept=0,linetype=2)+geom_line(na.rm=TRUE)+geom_point(na.rm=TRUE)+facet_grid(scale~frame_label,scales="free_y")+scale_x_continuous(breaks=c(5,10,20,30))+labs(title="S4 : pente SKR selon le support de calibration",subtitle="Validation à plein effort ; supports différents entre seuils, appariés par contraste",x="Minimum de mesures par espèce",y="Δ pente",colour="Pondération")+theme_tc
savep(p,"F11_calibration_SKR",13,8)
if(file.exists(file.path(out,"15_measurement_SKR_influence.csv"))){
 h<-fread(file.path(out,"15_measurement_SKR_influence.csv"))[budget==50&strategy%in%main]
 h[,support:=factor(support,levels=c("all","exclude_top1","exclude_top2"),labels=c("Toutes les stations","Sans la plus influente","Sans les deux plus influentes"))]
 p<-ggplot(h,aes(median_delta_slope,support,colour=strategy))+geom_vline(xintercept=0,linetype=2)+geom_errorbar(aes(xmin=p25_delta_slope,xmax=p75_delta_slope),orientation="y",width=.15,position=position_dodge(width=.55))+geom_point(position=position_dodge(width=.55))+facet_wrap(~scale,scales="free_x")+labs(title="L'avantage de la pesée des rares dépend-il des stations influentes ?",subtitle="Carabidés · 10 pièges · 50 pesées · influence classée sur la SKR brute observée ; IQR des tirages",x="Δ pente",y=NULL,colour=NULL)+theme_tc
 savep(p,"F12_influence_sensitivity",12,7)
}
b<-j[k==reference&budget_type=="fraction"&strategy%in%main&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
v<-melt(b,id.vars=c("frame_label","budget","strategy"),measure.vars=c("p_w1","p_SK","p_SK_raw","p_feasible"),variable.name="metric")
v[,metric:=factor(metric,levels=c("p_w1","p_SK","p_SK_raw","p_feasible"),labels=c("W1 ≤ 0,1","Moments log","Moments bruts","Faisabilité"))]
p<-ggplot(v,aes(budget,value,colour=strategy))+geom_line()+geom_point()+facet_grid(metric~frame_label)+scale_x_continuous(breaks=c(.25,.5,.75,1),labels=scales::percent)+scale_y_continuous(limits=c(0,1),labels=scales::percent)+labs(title="Quelle fraction des captures faut-il peser ?",subtitle="Effort de capture maximal ; échecs de calcul inclus ; référence mesurée",x="Fraction des individus",y="Proportion",colour=NULL)+theme_tc
savep(p,"F13_fraction_weighed",13,10)
b<-c0[comparison=="within_scenario"&((group=="Earthworms"&reference==6)|(group=="Carabidae_RMQS"&reference==10))]
b[,support_label:=fifelse(support=="S1_S2_S3_common","S1, S2, S3 : support commun","S4 : support LOSO")]
p<-ggplot(b,aes(k,w1,colour=scenario))+geom_line()+geom_point()+facet_grid(support_label~frame_label,scales="free_x")+scale_colour_manual(values=pal)+scale_x_continuous(breaks=1:10)+labs(title="Stabilité interne des représentations",subtitle="Chaque scénario est comparé à sa propre distribution à plein effort ; S3 longueur et masse ne sont pas équivalentes",x="Unités de capture",y="W1 / IQR du trait",colour=NULL)+theme_tc
savep(p,"F14_within_scenario",12,8)
cat("CONSOLIDATED FIGURES SUCCESS\n")
