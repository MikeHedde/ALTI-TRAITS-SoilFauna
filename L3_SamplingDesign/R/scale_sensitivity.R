#!/usr/bin/env Rscript
# Use identical log mass IQR for S1/S2; rescale S3 via the fitted log-log slope.
# This tests sensitivity of distance normalization, not absolute mass reconstruction.
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),"prepare.R"))
cd <- rbindlist(cal)
sc <- list()
for(g in unique(d$cohort)){
 for(scope in c("measured","common")){
  z <- d[cohort==g&complete&is.finite(mass)&is.finite(emp)]
  if(scope=="common") z <- z[common==TRUE]
  scen <- if(scope=="common")c("mass","emp","betsi")else c("mass","emp")
  anchor <- IQR(log(z$mass),type=8)
  for(s in scen){
   native <- IQR(log(z[[s]]),type=8)
   slope <- if(s=="betsi")cd[cohort==g,slope]else 1
   sc[[length(sc)+1L]] <- data.table(cohort=g,scope=scope,scenario=s,log_iqr=native,observed_log_mass_iqr=anchor,diagnostic_slope=slope,factor=native*slope/anchor)
  }
 }
}
sc<-rbindlist(sc);save_t(sc,"scale_audit")
for(n in c("effort_curves","effort_curves_10trap_sensitivity","effort_curves_min20","individual_curves")){
 z<-merge(fread(file.path(out,"tables",paste0(n,".csv"))),sc,by=c("cohort","scope","scenario"))
 for(v in intersect(c("median_w1","p25_w1","p75_w1","median_median_error","median_mean_log_error","median_q10_error","median_q90_error","median_iqr_error"),names(z))){
  z[,(v):=get(v)*factor]
 }
 # Threshold fractions were calculated with the original scale and cannot be rescaled.
 z[,mean_p_w1_le_0_1:=NULL]
 save_t(z,paste0(n,"_mass_scale_sensitivity"))
}
z<-fread(file.path(out,"tables","effort_curves_mass_scale_sensitivity.csv"))
p<-ggplot(z[scope=="common"],aes(k,median_w1,color=scenario))+geom_line(linewidth=.9)+geom_point(size=1.7)+facet_wrap(~cohort,scales="free_x")+scale_color_manual(values=c(mass="#193E71",emp="#D17B29",betsi="#27836B"),labels=c(mass="S1 Individual mass",emp="S2 Empirical species mean",betsi="S3 BETSI"))+labs(x="Number of sampling units",y="Log-mass-equivalent W1 / observed log-mass IQR",color=NULL,title="Sensitivity to distance normalization",subtitle="S3 log distances rescaled using a diagnostic fitted slope; not absolute mass estimation")+theme_bw(base_size=12)+theme(legend.position="bottom")
ggsave(file.path(out,"figures","03_effort_mass_scale_sensitivity.png"),p,width=11,height=5.1,dpi=180)
message("SENSITIVITY SUCCESS")
