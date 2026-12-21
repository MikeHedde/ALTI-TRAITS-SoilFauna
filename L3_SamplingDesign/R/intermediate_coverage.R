#!/usr/bin/env Rscript
# Capture/measurement/trait-availability diagnostics before distribution fidelity.
# Uses counted records, not only weighed individuals. No occupancy is inferred.
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),"prepare.R"))
source(file.path(dirname(normalizePath(script)),"effort_design.R"))
# Estimated incidence sample coverage (Chao-Jost) for observed selected units:
# first- and second-order incidence frequencies, with bias-corrected case Q2=0.
# NA for k=1: coverage cannot be estimated from a single incidence replicate.
incidence_coverage <- function(y,k){
 U<-sum(y)
 if(k<2L||U==0L)return(NA_real_)
 Q1<-sum(y==1L);Q2<-sum(y==2L)
 Q0<-if(Q2==0L)(k-1)/k*Q1*(Q1-1)/2 else (k-1)/k*Q1^2/(2*Q2)
 A<-if(Q1>0)k*Q0/(k*Q0+Q1) else 1
 1-Q1/U*A
}
if(requireNamespace("iNEXT",quietly=TRUE)){
 for(v in list(c(1,1,2,2,3),c(1,1,1,3),c(2,2,3))){
  stopifnot(abs(incidence_coverage(v,3)-iNEXT::DataInfo(c(3,v),datatype="incidence_freq")$SC)<.000051)
 }
}
# Global observed taxon and captured-abundance coverage, distinct denominators.
# S1 abundance is valid for beetles only, as earthworm count/mass records are separate.
valid_worm_count_sites <- worms$registry[eligible_joint&eligible_adult_count_curve,site]
av <- d[complete==TRUE&(cohort!="Earthworms"|site%chin%valid_worm_count_sites), .(
  n_counted=sum(count[is.finite(count)&count>0],na.rm=TRUE),
  n_identified_taxa=uniqueN(taxon,na.rm=TRUE),
  n_taxa_individual=uniqueN(taxon[is.finite(mass)],na.rm=TRUE),
  n_taxa_emp=uniqueN(taxon[is.finite(emp)],na.rm=TRUE),
  n_taxa_betsi=uniqueN(taxon[is.finite(betsi)],na.rm=TRUE),
  n_taxa_betsi_mass=uniqueN(taxon[is.finite(betsi_mass_alt)],na.rm=TRUE),
  counted_emp=sum(count[is.finite(count)&count>0&is.finite(emp)],na.rm=TRUE),
  counted_betsi=sum(count[is.finite(count)&count>0&is.finite(betsi)],na.rm=TRUE),
  counted_betsi_mass=sum(count[is.finite(count)&count>0&is.finite(betsi_mass_alt)],na.rm=TRUE),
  counted_individual=sum(count[is.finite(count)&count>0&is.finite(mass)],na.rm=TRUE)
),by=cohort]
av[cohort=="Earthworms",counted_individual:=NA_real_]
avail <- rbindlist(lapply(c("individual","emp","betsi","betsi_mass"),function(s)
 av[,.(cohort,representation=s,taxa_fraction=get(paste0("n_taxa_",s))/n_identified_taxa,
       abundance_fraction=get(paste0("counted_",s))/n_counted,n_taxa=n_identified_taxa,n_counted)]))
# External BETSI mass is an alternate contrast only for beetles.
avail <- avail[!(cohort=="Earthworms"&representation=="betsi_mass")]
save_t(avail,"intermediate_trait_availability")
# Carabids: require recorded positive counts per nominal unit as before.
# Earthworms: all six monoliths deployed; zero counts in a stream are allowed
# only for eligible fully allocated joint sites (see earthworm_units.R).
# For taxonomic completeness, denominator is the identified taxa and their
# abundance recorded at full represented effort. For trait availability,
# the denominator includes captured but unidentified individuals.
counted <- d[complete==TRUE&is.finite(count)&count>0&(cohort!="Earthworms"|site%chin%valid_worm_count_sites)]
count_pool <- counted[,.(n_count_units=uniqueN(unit),n_identified_taxa=uniqueN(taxon,na.rm=TRUE)),by=.(cohort,site)]
count_pool[complete,on=.(cohort,site),`:=`(nominal=i.nominal,year=i.year)]
count_pool[,eligible:=(cohort=="Earthworms"|n_count_units==nominal)&n_identified_taxa>0]
eligible <- count_pool[eligible==TRUE]
save_t(merge(complete[,.(n_complete=.N),by=cohort],eligible[,.(n_count_complete=.N),by=cohort],by="cohort",all.x=TRUE),"intermediate_coverage_pool")
counted <- counted[eligible,on=.(cohort,site),nomatch=0L]
set.seed(20261222)
rows <- list()
for(g in unique(eligible$cohort)){
 group_meta <- complete[cohort==g]
 for(st in eligible[cohort==g,site]){
  i<-match(st,group_meta$site); nom<-group_meta$nominal[i]
  x<-counted[cohort==g&site==st]
  taxa<-sort(unique(x$taxon[!is.na(x$taxon)]))
  mat<-matrix(0,nrow=length(taxa),ncol=nom,dimnames=list(taxa,NULL))
  tmp<-x[!is.na(taxon),.(n=sum(count)),by=.(taxon,unit)]
  mat[cbind(match(tmp$taxon,taxa),tmp$unit)]<-tmp$n
  unit_counts <- x[,.(total=sum(count),emp=sum(count[is.finite(emp)]),
                     betsi=sum(count[is.finite(betsi)]),
                     individual=sum(count[is.finite(mass)])),by=unit][order(unit)]
  if(g=="Earthworms"){
    unit_counts<-merge(data.table(unit=seq_len(nom)),unit_counts,by="unit",all.x=TRUE)
    for(n in c("total","emp","betsi","individual"))set(unit_counts,which(is.na(unit_counts[[n]])),n,0)
  }
  stopifnot(identical(as.integer(unit_counts$unit),seq_len(nom)))
  for(reference in if(nom==10L)c(6L,10L)else 6L){
   design<-if(reference==6L)"common6"else"extended10"
   draws<-design_draws(nom,reference,site_seed(g,i,reference))
   for(k in seq_len(reference)){
    summ<-vapply(draws[[k]],function(pair){
     a<-pair$selected; ref<-pair$reference
     nd<-rowSums(mat[,a,drop=FALSE]); fulln<-rowSums(mat[,ref,drop=FALSE])
     present<-nd>0
     inc<-rowSums(mat[,a,drop=FALSE]>0)
     den<-sum(unit_counts$total[a])
     c(relative_richness=if(sum(fulln>0)>0)sum(present)/sum(fulln>0)else NA_real_,
       reference_abundance_represented=if(sum(fulln)>0)sum(fulln[present])/sum(fulln)else NA_real_,
       incidence_coverage=incidence_coverage(inc,k),
       captured_trait_emp=if(den>0)sum(unit_counts$emp[a])/den else NA_real_,
       captured_trait_betsi=if(den>0)sum(unit_counts$betsi[a])/den else NA_real_,
       captured_individual=if(g=="Earthworms"||den==0)NA_real_ else sum(unit_counts$individual[a])/den)
    },numeric(6))
    vals<-apply(summ,1,function(y)if(all(is.na(y)))NA_real_ else median(y,na.rm=TRUE))
    rows[[length(rows)+1L]]<-data.table(cohort=g,design=design,site_index=i,k=k,metric=names(vals),val=unname(vals))
   }
  }
 }
}
rr<-rbindlist(rows)
qfun<-function(x,p)if(all(is.na(x)))NA_real_ else unname(quantile(x,p,na.rm=TRUE))
curves<-rr[,.(n_sites=.N,n_valid=sum(is.finite(val)),median=qfun(val,.5),p25=qfun(val,.25),p75=qfun(val,.75)),by=.(cohort,design,k,metric)]
stopifnot(all(curves[is.finite(median),median>=0&median<=1+1e-10]),
 all(curves[k==ifelse(design=="extended10",10L,6L)&metric %chin% c("relative_richness","reference_abundance_represented"),abs(median-1)<1e-10]))
save_t(curves[design=="common6"],"intermediate_coverage_curves")
save_t(curves[design=="extended10"],"intermediate_coverage_10trap_sensitivity")
# Figure 1: trait coverage. Missing S1 earthworm abundance is not a zero.
plot_av<-melt(avail,id.vars=c("cohort","representation"),measure.vars=c("taxa_fraction","abundance_fraction"),variable.name="denominator",value.name="fraction")
plot_av[,representation:=factor(representation,levels=c("individual","emp","betsi","betsi_mass"),labels=c("S1 Individual mass","S2 Empirical mean","S3 BETSI trait","BETSI mass (alternative)"))]
plot_av[,denominator:=factor(denominator,levels=c("taxa_fraction","abundance_fraction"),labels=c("Species","Counted abundance"))]
p<-ggplot(plot_av[is.finite(fraction)],aes(denominator,fraction,fill=representation))+geom_col(position=position_dodge(width=.83),width=.77)+facet_wrap(~cohort)+scale_fill_manual(values=c("S1 Individual mass"="#193E71","S2 Empirical mean"="#D17B29","S3 BETSI trait"="#27836B","BETSI mass (alternative)"="#9676B2"))+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+labs(x=NULL,y="Trait availability",fill=NULL,title="Availability of body-dimension information",subtitle="Eligible six-unit reference; S1 abundance not identifiable for earthworm count records")+theme_bw(base_size=12)+theme(legend.position="bottom")+guides(fill=guide_legend(nrow=2))
ggsave(file.path(out,"figures","04_trait_availability.png"),p,width=11,height=5.5,dpi=180)
# Figure 2: separate composition recovery from estimated coverage.
p2<-ggplot(curves[design=="common6"&metric %chin% c("relative_richness","reference_abundance_represented","incidence_coverage")&is.finite(median)],aes(k,median,color=metric))+geom_line(linewidth=.9)+geom_point(size=1.6)+facet_wrap(~cohort,scales="free_x")+scale_x_continuous(breaks=1:10)+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+scale_color_manual(values=c(relative_richness="#193E71",reference_abundance_represented="#D17B29",incidence_coverage="#27836B"),labels=c(relative_richness="Observed reference richness recovered",reference_abundance_represented="Reference abundance of detected taxa",incidence_coverage="Estimated incidence sample coverage"))+labs(x="Sampling units",y="Community completeness",color=NULL,title="Taxonomic completeness before trait analysis",subtitle="Pooled RMQS; matched six-unit references; incidence coverage not estimable at k=1")+theme_bw(base_size=12)+theme(legend.position="bottom")+guides(color=guide_legend(nrow=2))
ggsave(file.path(out,"figures","05_taxonomic_completeness.png"),p2,width=11,height=5.5,dpi=180)
p210 <- p2 %+% curves[design=="extended10"&metric %chin% c("relative_richness","reference_abundance_represented","incidence_coverage")&is.finite(median)] + labs(title="Additional effort: ten-trap protocol",subtitle="Conditional 2025 sensitivity; reference is all ten observed units")
ggsave(file.path(out,"figures","08_taxonomic_completeness_10trap_sensitivity.png"),p210,width=8,height=5.5,dpi=180)
p3<-ggplot(curves[design=="common6"&metric %chin% c("captured_trait_emp","captured_trait_betsi","captured_individual")&is.finite(median)],aes(k,median,color=metric))+geom_line(linewidth=.9)+geom_point(size=1.6)+facet_wrap(~cohort,scales="free_x")+scale_x_continuous(breaks=1:10)+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+scale_color_manual(values=c(captured_individual="#193E71",captured_trait_emp="#D17B29",captured_trait_betsi="#27836B"),breaks=c("captured_individual","captured_trait_emp","captured_trait_betsi"),labels=c(captured_individual="S1 Individual mass",captured_trait_emp="S2 Empirical species mean",captured_trait_betsi="S3 BETSI trait"))+labs(x="Sampling units",y="Fraction of counted abundance with trait",color=NULL,title="Functional information with sampling effort",subtitle="Pooled RMQS, common six-unit reference; no claim of distribution fidelity")+theme_bw(base_size=12)+theme(legend.position="bottom")
ggsave(file.path(out,"figures","06_functional_coverage_effort.png"),p3,width=11,height=5.5,dpi=180)
message("INTERMEDIATE COVERAGE SUCCESS")
