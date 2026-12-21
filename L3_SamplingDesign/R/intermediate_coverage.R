#!/usr/bin/env Rscript
# Capture/measurement/trait-availability diagnostics before distribution fidelity.
# Uses counted records, not only weighed individuals. No occupancy is inferred.
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),"prepare.R"))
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
av <- d[complete==TRUE, .(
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
# Conditional rarefaction on counted positive records. A site with any unit
# lacking positive count records is not treated as an observed zero for this pilot.
# For taxonomic completeness, denominator is the identified taxa and their
# abundance recorded at full represented effort. For trait availability,
# the denominator includes captured but unidentified individuals.
counted <- d[complete==TRUE&is.finite(count)&count>0]
count_pool <- counted[,.(n_count_units=uniqueN(unit),n_identified_taxa=uniqueN(taxon,na.rm=TRUE)),by=.(cohort,site)]
count_pool[,nominal:=ifelse(cohort=="Carabidae_2025",10L,6L)]
count_pool[,eligible:=n_count_units==nominal&n_identified_taxa>0]
eligible <- count_pool[eligible==TRUE]
save_t(merge(complete[,.(n_complete=.N),by=cohort],eligible[,.(n_count_complete=.N),by=cohort],by="cohort",all.x=TRUE),"intermediate_coverage_pool")
counted <- counted[eligible,on=.(cohort,site),nomatch=0L]
set.seed(20261222)
rows <- list()
for(g in unique(eligible$cohort)){
 nom <- if(g=="Carabidae_2025")10L else 6L
 for(i in seq_len(nrow(eligible[cohort==g]))){
  st<-eligible[cohort==g,site][i]
  x<-counted[cohort==g&site==st]
  taxa<-sort(unique(x$taxon[!is.na(x$taxon)]))
  mat<-matrix(0,nrow=length(taxa),ncol=nom,dimnames=list(taxa,NULL))
  tmp<-x[!is.na(taxon),.(n=sum(count)),by=.(taxon,unit)]
  mat[cbind(match(tmp$taxon,taxa),tmp$unit)]<-tmp$n
  fulln<-rowSums(mat); full_total<-sum(fulln)
  unit_counts <- x[,.(total=sum(count),emp=sum(count[is.finite(emp)]),
                     betsi=sum(count[is.finite(betsi)]),
                     individual=sum(count[is.finite(mass)])),by=unit][order(unit)]
  stopifnot(identical(as.integer(unit_counts$unit),seq_len(nom)))
  for(k in seq_len(nom)){
   cmb<-combn(nom,k,simplify=FALSE)
   if(length(cmb)>100L)cmb<-cmb[sample.int(length(cmb),100L)]
   summ<-vapply(cmb,function(a){
    nd<-rowSums(mat[,a,drop=FALSE])
    present<-nd>0
    inc<-rowSums(mat[,a,drop=FALSE]>0)
    den<-sum(unit_counts$total[a])
    c(relative_richness=sum(present)/length(taxa),
      reference_abundance_represented=sum(fulln[present])/full_total,
      incidence_coverage=incidence_coverage(inc,k),
      captured_trait_emp=sum(unit_counts$emp[a])/den,
      captured_trait_betsi=sum(unit_counts$betsi[a])/den,
      captured_individual=if(g=="Earthworms")NA_real_ else sum(unit_counts$individual[a])/den)
   },numeric(6))
   vals<-apply(summ,1,function(y)if(all(is.na(y)))NA_real_ else median(y,na.rm=TRUE))
   rows[[length(rows)+1L]]<-data.table(cohort=g,site_index=i,k=k,metric=names(vals),val=unname(vals))
  }
 }
}
rr<-rbindlist(rows)
qfun<-function(x,p)if(all(is.na(x)))NA_real_ else unname(quantile(x,p,na.rm=TRUE))
curves<-rr[,.(n_sites=.N,n_valid=sum(is.finite(val)),median=qfun(val,.5),p25=qfun(val,.25),p75=qfun(val,.75)),by=.(cohort,k,metric)]
stopifnot(all(curves[is.finite(median),median>=0&median<=1+1e-10]),
 all(curves[k==ifelse(cohort=="Carabidae_2025",10L,6L)&metric %chin% c("relative_richness","reference_abundance_represented"),abs(median-1)<1e-10]))
save_t(curves,"intermediate_coverage_curves")
# Figure 1: trait coverage. Missing S1 earthworm abundance is not a zero.
plot_av<-melt(avail,id.vars=c("cohort","representation"),measure.vars=c("taxa_fraction","abundance_fraction"),variable.name="denominator",value.name="fraction")
plot_av[,representation:=factor(representation,levels=c("individual","emp","betsi","betsi_mass"),labels=c("S1 Individual mass","S2 Empirical mean","S3 BETSI trait","BETSI mass (alternative)"))]
plot_av[,denominator:=factor(denominator,levels=c("taxa_fraction","abundance_fraction"),labels=c("Species","Counted abundance"))]
p<-ggplot(plot_av[is.finite(fraction)],aes(denominator,fraction,fill=representation))+geom_col(position=position_dodge(width=.83),width=.77)+facet_wrap(~cohort)+scale_fill_manual(values=c("S1 Individual mass"="#193E71","S2 Empirical mean"="#D17B29","S3 BETSI trait"="#27836B","BETSI mass (alternative)"="#9676B2"))+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+labs(x=NULL,y="Trait availability",fill=NULL,title="Availability of body-dimension information",subtitle="Complete labelled units; S1 abundance not identifiable for earthworm count records")+theme_bw(base_size=12)+theme(legend.position="bottom")+guides(fill=guide_legend(nrow=2))
ggsave(file.path(out,"figures","04_trait_availability.png"),p,width=11,height=5.5,dpi=180)
# Figure 2: separate composition recovery from estimated coverage.
p2<-ggplot(curves[metric %chin% c("relative_richness","reference_abundance_represented","incidence_coverage")&is.finite(median)],aes(k,median,color=metric))+geom_line(linewidth=.9)+geom_point(size=1.6)+facet_wrap(~cohort,scales="free_x")+scale_x_continuous(breaks=1:10)+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+scale_color_manual(values=c(relative_richness="#193E71",reference_abundance_represented="#D17B29",incidence_coverage="#27836B"),labels=c(relative_richness="Observed reference richness recovered",reference_abundance_represented="Reference abundance of detected taxa",incidence_coverage="Estimated incidence sample coverage"))+labs(x="Sampling units",y="Community completeness",color=NULL,title="Taxonomic completeness before trait analysis",subtitle="Conditional on count-complete sites; site medians across unit subsets; coverage not estimable at k=1")+theme_bw(base_size=12)+theme(legend.position="bottom")+guides(color=guide_legend(nrow=2))
ggsave(file.path(out,"figures","05_taxonomic_completeness.png"),p2,width=11,height=5.5,dpi=180)
p3<-ggplot(curves[metric %chin% c("captured_trait_emp","captured_trait_betsi","captured_individual")&is.finite(median)],aes(k,median,color=metric))+geom_line(linewidth=.9)+geom_point(size=1.6)+facet_wrap(~cohort,scales="free_x")+scale_x_continuous(breaks=1:10)+scale_y_continuous(labels=scales::label_percent(),limits=c(0,1))+scale_color_manual(values=c(captured_individual="#193E71",captured_trait_emp="#D17B29",captured_trait_betsi="#27836B"),breaks=c("captured_individual","captured_trait_emp","captured_trait_betsi"),labels=c(captured_individual="S1 Individual mass",captured_trait_emp="S2 Empirical species mean",captured_trait_betsi="S3 BETSI trait"))+labs(x="Sampling units",y="Fraction of counted abundance with trait",color=NULL,title="Functional information with sampling effort",subtitle="Native trait availability among caught individuals; no claim of distribution fidelity")+theme_bw(base_size=12)+theme(legend.position="bottom")
ggsave(file.path(out,"figures","06_functional_coverage_effort.png"),p3,width=11,height=5.5,dpi=180)
message("INTERMEDIATE COVERAGE SUCCESS")
