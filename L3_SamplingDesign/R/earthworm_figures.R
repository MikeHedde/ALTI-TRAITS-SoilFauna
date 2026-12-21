# Render the documented VDT tables; can re-render without resampling.
plot_earthworm_diagnostics <- function(out){
 read_t<-function(n)fread(file.path(out,"tables",paste0(n,".csv")))
 target<-file.path(out,"figures");dir.create(target,recursive=TRUE,showWarnings=FALSE)
 curves<-read_t("earthworm_count_effort_by_stage")
 p<-ggplot(curves[metric%chin%c("richness_recovered","abundance_represented","incidence_coverage")&is.finite(median)],aes(k,median,color=metric))+
  geom_line(linewidth=.9)+geom_point()+facet_wrap(~population,labeller=as_labeller(c(all_individuals="All whole individuals",adults_subadults="Adults and subadults")))+
  scale_x_continuous(breaks=1:6)+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+
  scale_color_manual(values=c(richness_recovered="#193E71",abundance_represented="#D17B29",incidence_coverage="#27836B"),
  labels=c(richness_recovered="Reference richness",abundance_represented="Reference abundance of detected taxa",incidence_coverage="Incidence coverage"))+
  labs(x="Monoliths",y="Relative completeness / coverage",color=NULL,title="Earthworm taxonomic completeness by target population",
       subtitle="Six actual monoliths; count-allocated, consistency-screened sites; distinct stage support")+
  theme_bw(base_size=12)+theme(legend.position="bottom")+guides(color=guide_legend(nrow=2))
 ggsave(file.path(target,"VDT01_count_effort_by_stage.png"),p,width=11,height=5,dpi=180)
 vv<-read_t("earthworm_log_mass_partition")
 lev<-c("species","stage_within_species","site_within_species_stage","residual_within_site_species_stage")
 labs_v<-c("Between species","Stage within species","Station within species × stage","Within station × species × stage")
 vv[,component:=factor(component,levels=rev(lev),labels=rev(labs_v))]
 p<-ggplot(vv,aes(fraction,component,fill=component))+geom_col(width=.7)+
   scale_x_continuous(labels=scales::label_percent(),limits=c(0,1.05),breaks=seq(0,1,.25))+
   geom_text(aes(label=scales::percent(fraction,accuracy=.1)),hjust=-.12,size=3.5)+
   scale_fill_manual(values=c("#27836B","#D17B29","#7795B2","#193E71"))+
   labs(x="Share of observed log-mass variance",y=NULL,title="Where does measured body-mass variation occur?",
        subtitle="Quantitative #Vers2022 only, identified adults/subadults; ordered descriptive partition")+
   theme_bw(base_size=12)+theme(legend.position="none")
 ggsave(file.path(target,"VDT02_log_mass_partition.png"),p,width=9,height=4.8,dpi=180)
 if(file.exists(file.path(out,"tables","earthworm_within_population_measurement_effort.csv"))){
   es<-read_t("earthworm_within_population_measurement_effort")
   min_n<-max(es$min_ref_n)
   gg<-ggplot(es[min_ref_n==min_n],aes(n,median_abs_mean_factor,color=scope,fill=scope))+
     geom_hline(yintercept=1.1,linetype=2,color="gray50")+geom_ribbon(aes(ymin=p25_abs_mean_factor,ymax=p75_abs_mean_factor),alpha=.15,color=NA)+
     geom_line(linewidth=1)+geom_point()+scale_x_continuous(breaks=sort(unique(es[min_ref_n==min_n,n])))+
     scale_color_manual(values=c(site_species="#193E71",site_species_stage="#27836B"),labels=c(site_species="Site × species",site_species_stage="Site × species × stage"))+
     scale_fill_manual(values=c(site_species="#193E71",site_species_stage="#27836B"),labels=c(site_species="Site × species",site_species_stage="Site × species × stage"))+
     labs(x="Individuals measured per stratum",y="Absolute geometric-mean error factor",color=NULL,fill=NULL,
          title="Within-population measurement effort",subtitle=paste0("Fixed strata with >=",min_n," observed measurements; illustrative factor 1.10 (dashed)"))+
     theme_bw(base_size=12)+theme(legend.position="bottom")
   ggsave(file.path(target,"VDT03_within_population_effort.png"),gg,width=9,height=5,dpi=180)
 }
 invisible(TRUE)
}
