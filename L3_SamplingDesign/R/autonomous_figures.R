#!/usr/bin/env Rscript
# Private presentation graphics from aggregates only.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
args<-commandArgs(TRUE);stopifnot(length(args)==1);out<-args[1]
rd<-function(n)fread(file.path(out,paste0(n,".csv")))
save<-function(p,n,w=13.33,h=7.5)ggsave(file.path(out,paste0(n,".png")),p,width=w,height=h,dpi=180,bg="white")
navy<-"#173344";teal<-"#168579";grey<-"#829098";orange<-"#C37A31";lite<-"#E8EEEE"
tr<-function(g){lab<-c(Carabidae_RMQS="Carabidés",Carabidae="Carabidés",Earthworms="Vers de terre",Araneae="Araignées",Isopoda="Isopodes",Diplopoda="Diplopodes");z<-unname(lab[g]);z[is.na(z)]<-g[is.na(z)];z}
th<-theme_minimal(base_size=15)+theme(plot.title=element_text(face="bold",size=23,colour=navy),plot.title.position="plot",plot.subtitle=element_text(size=12.5,colour="#576C76"),plot.caption=element_text(size=9,hjust=0,colour="#576C76"),plot.caption.position="plot",panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour=lite),strip.text=element_text(face="bold",size=14),legend.position="bottom",plot.margin=margin(14,18,14,18))
labs0<-c(Hill_q0="Richesse (q0)",Hill_q1="Hill q1",Hill_q2="Hill q2",mean_log="Moyenne log",var_log="Variance log",W1="Wasserstein 1",W2="Wasserstein 2",KS="KS",bin_coverage="Couverture des classes",SK_log="S et K (log)",SK_raw="S et K (brut)",skew_log="Skewness log",kurt_log="Kurtosis log")
d<-rd("01_objective_convergence")[scenario=="S1"&((group=="Carabidae_RMQS"&nominal==10)|(group=="Earthworms"&nominal==6))]
d[,cohort:=paste0(tr(group)," · ",n_sites," stations")]
q<-d[multiplier==1&metric%chin%c("Hill_q0","Hill_q1","mean_log","var_log","W1","SK_log")]
q[,indicator:=factor(labs0[metric],levels=unname(labs0[c("Hill_q0","Hill_q1","mean_log","var_log","W1","SK_log")]))]
p<-ggplot(q,aes(k,p_success_all,colour=indicator))+geom_hline(yintercept=.8,colour=grey,linetype=2)+geom_line(linewidth=1.15)+geom_point(size=2.5)+
 facet_wrap(~cohort,scales="free_x",nrow=1)+scale_x_continuous(breaks=1:10)+scale_y_continuous(limits=c(0,1),labels=scales::percent)+
 scale_colour_manual(values=c("#557A96","#829BB0","#168579","#88B9A1","#C37A31","#993E68"),name=NULL)+
 labs(title="Les objectifs ne convergent pas au même rythme",subtitle="S1 · tous les individus déjà pesés dans le sous-ensemble · taxonomie sur les captures identifiées aux mêmes stations",x="Unités prélevées (Barber ou monolithes)",y="Réussite sur toutes les stations",caption="Sous-ensembles exacts du maximum observé. Critères illustratifs : erreur relative Hill ≤10 %, moyenne/IQR et variance/IQR² ≤0,1, W1/IQR ≤0,1 ; S/K ≤0,25/0,5.\nLes références inestimables comptent comme échecs (VdT : 184/320 pour S/K ; 298/320 avec ≥2 masses distinctes pour W1).") +th
save(p,"F01_objectives")
q<-rd("02_intercommunity_rank")[scenario=="S1"&((group=="Carabidae_RMQS"&nominal==10)|(group=="Earthworms"&nominal==6))&metric%chin%c("Hill_q0","mean_log","var_log","skew_log","kurt_log")]
q<-q[informative_draws>=draws/2];q[,cohort:=tr(group)]
q[,indicator:=factor(labs0[metric],levels=unname(labs0[c("Hill_q0","mean_log","var_log","skew_log","kurt_log")]))]
p<-ggplot(q,aes(k,median_rho,colour=indicator))+geom_line(linewidth=1.15)+geom_point(size=2.5)+geom_hline(yintercept=.8,colour=grey,linetype=2)+
 facet_wrap(~cohort,scales="free_x",nrow=1)+scale_x_continuous(breaks=1:10)+scale_y_continuous(limits=c(0,1))+scale_colour_manual(values=c("#557A96","#168579","#88B9A1","#C37A31","#993E68"),name=NULL)+
 labs(title="Le classement des communautés se stabilise plus tôt",subtitle="S1 · corrélation de rang avec la référence observée sur les mêmes stations informatives",x="Unités prélevées",y="Médiane de Spearman ρ",caption="500 permutations indépendantes par station. Au moins 10 paires et 3 valeurs distinctes dans chaque vecteur ; ≥250 tirages valides.\nNombre de stations informatives et rapport des écarts-types dans la table 02. Ce n'est pas une validation d'un gradient environnemental.")+th
save(p,"F02_rank")
q<-d[metric%chin%c("W1","W2","KS")&multiplier%in%c(.5,1,2)]
q[,tolerance:=factor(multiplier,levels=c(.5,1,2),labels=c("0,05","0,10","0,20"))]
q[,distance:=factor(metric,levels=c("W1","W2","KS"))]
p<-ggplot(q,aes(k,p_success_all,colour=tolerance))+geom_line(linewidth=1)+geom_point(size=2)+
 facet_grid(cohort~distance,scales="free_x")+scale_x_continuous(breaks=1:10)+scale_y_continuous(limits=c(0,1),labels=scales::percent)+
 scale_colour_manual(values=c("#C37A31","#168579","#557A96"),name="Tolérance")+labs(title="Le choix de la distance et du seuil change la décision",
 subtitle="S1 · mêmes communautés, même référence, mêmes sous-ensembles d'unités",x="Unités prélevées",y="Réussite sur toutes les stations",
 caption="W1/IQR et W2/IQR sur log(masse) ; KS = écart de CDF. Même seuil numérique, mais pas même perte biologique.\nLes références à une seule valeur et les distributions non évaluables comptent comme échecs.")+th
save(p,"F03_distance_sensitivity")
z<-rd("04_complementarity_bootstrap")[weighting=="capture_count"&frame=="PB_GPD"&n_paired>=10]
z[,cohort:=tr(group)]
q<-melt(z,id.vars=c("cohort","target","n_paired"),measure.vars=c("p_gain","p_loss"),variable.name="metric",value.name="prob")
q[,prob:=ifelse(metric=="p_loss",-prob,prob)];q[,metric:=factor(metric,levels=c("p_gain","p_loss"),labels=c("Gain","Perte"))]
p<-ggplot(q,aes(factor(target),prob,fill=metric))+geom_col(width=.58)+geom_hline(yintercept=0,colour=grey)+
 geom_point(data=z,aes(factor(target),net),inherit.aes=FALSE,shape=21,size=3.1,fill=navy,colour="white")+
 geom_errorbar(data=z,aes(factor(target),ymin=net_low,ymax=net_high),inherit.aes=FALSE,width=.15,colour=navy,linewidth=.7)+
 facet_wrap(~cohort,nrow=1)+scale_fill_manual(values=c(Gain=teal,Perte=orange),name=NULL)+scale_y_continuous(labels=scales::percent)+
 labs(title="Le gain de couverture doit être comparé aux pertes",subtitle="S3 · PB + GPD vs PB seul · raréfaction exacte au même effectif capturé",x="Nombre total d'individus capturés",y="Fréquence de gain (+) / perte (−)",caption="Gain : davantage de valeurs distinctes BETSI ; perte : moins. Point noir = gain − perte ; intervalle = bootstrap 500 stations par blocs.\nUnions observées, animaux non appariés comptés dans N. Pas d'égalisation des coûts ni estimation de densité.")+th
save(p,"F04_complementarity_gain_loss")
z<-rd("10_strategy_full_effort")[reference==10&group=="Carabidae_RMQS"&budget%in%c(20,30,50,100)]
z[,strategy:=factor(strategy,levels=c("random","proportional","training_SD","rare_census_2","rare_census_3","rare_census_5"),labels=c("Aléatoire","Proportionnelle","SD externe","Rare ≤2","Rare ≤3","Rare ≤5"))]
q<-melt(z,id.vars=c("strategy","budget"),measure.vars=c("W1","log_moments","raw_moments","p_feasible"),variable.name="metric",value.name="prob")
q[,metric:=factor(metric,levels=c("W1","log_moments","raw_moments","p_feasible"),labels=c("Distribution W1","Moments log","Moments bruts","Faisabilité"))]
q[,cl:=ifelse(prob>=.65,"white",navy)]
p<-ggplot(q,aes(factor(budget),strategy,fill=prob))+geom_tile(colour="white")+
 geom_text(aes(label=sprintf("%.0f%%",100*prob),colour=cl),size=4)+scale_colour_identity()+
 scale_fill_gradientn(colours=c("#F0F3F4","#B7DCD4",teal,"#115C53"),limits=c(0,1),labels=scales::percent,name="Fréquence",guide=guide_colourbar(barwidth=grid::unit(2.5,"in")))+facet_wrap(~metric,nrow=1)+
 labs(title="Stratifier les pesées plutôt que peser au hasard",subtitle="Carabidés · dix Barber · 24 stations · simulations existantes (200 tirages)",x="Budget maximal de pesées",y=NULL,caption="Rare ≤n : peser tous les individus des espèces comptant ≤n individus, puis allocation proportionnelle pondérée.\nLes estimateurs sont pondérés par N_s/n_s ; les budgets incompatibles avec une pesée par espèce comptent comme échecs.")+th+theme(panel.grid=element_blank())
save(p,"F05_weighing_strategy")
z<-rd("08_LOSO_support_tradeoff")[weighting=="individual"];z[,cohort:=paste0(tr(group)," · ",nominal," unités")]
p<-ggplot(z,aes(individual_coverage,delta_w1,colour=cohort))+geom_hline(yintercept=0,colour=grey,linetype=2)+geom_path(linewidth=1)+geom_point(size=3)+geom_text(aes(label=minimum),vjust=-1,size=4)+
 scale_colour_manual(values=c("#168579","#557A96","#C37A31"),name=NULL)+scale_x_continuous(labels=scales::percent,expand=expansion(mult=.08))+
 labs(title="S4 : gain de fidélité et coût en couverture",subtitle="Validation LOSO, masses individuelles contre moyenne spécifique et distribution spécifique",x="Part des masses de test avec calibration admissible",y="W1(S4) − W1(S2)",caption="Étiquettes = 5, 10, 20, 30 masses d'entraînement minimum, ≥2 autres stations. Valeur négative : amélioration.\nLe changement de seuil modifie le support de test ; il ne rend pas les prédictions déjà admissibles intrinsèquement meilleures.")+th
save(p,"F06_calibration")
if(file.exists(file.path(out,"11_tail_priority.csv"))){
 z<-rd("11_tail_priority")[strategy=="LOSO_tail_species" & ((group=="Carabidae_RMQS"&nominal==10)|(group=="Earthworms"&nominal==6))]
 z[,cohort:=tr(group)]
 q<-rbindlist(lapply(c("w1","log","raw"),function(m)z[,.(cohort,budget,metric=m,value=get(paste0("delta_",m)),low=get(paste0(m,"_low")),high=get(paste0(m,"_high")))]))
 q[,metric:=factor(metric,levels=c("w1","log","raw"),labels=c("Distribution W1","Moments log","Moments bruts"))]
 p<-ggplot(q,aes(budget,value,colour=cohort))+geom_hline(yintercept=0,colour=grey,linetype=2)+geom_errorbar(aes(ymin=low,ymax=high),width=2)+geom_point(size=3)+geom_line(linewidth=.9)+
 facet_wrap(~metric,nrow=1)+scale_colour_manual(values=c("Carabidés"=teal,"Vers de terre"=orange),name=NULL)+scale_y_continuous(labels=scales::percent)+
 labs(title="Prioriser les espèces extrêmes : amélioration ou compromis ?",subtitle="500 tirages au maximum observé · priorité issue d'une calibration indépendante de la station",x="Budget maximal de pesées",y="Gain vs proportionnelle (points)",caption="Priorité = 1 + distance du trait moyen calibré à la médiane / IQR de l'entraînement ; ≥5 masses et ≥2 stations externes, sinon priorité neutre.\nSélection aléatoire dans chaque espèce, poids N_s/n_s. Bootstrap apparié par station ; masses non mesurées non imputées.")+th
 save(p,"F07_tail_priority")
}
message("AUTONOMOUS FIGURES SUCCESS")
