#!/usr/bin/env Rscript
# #Vers2022 quantitative and qualitative kept separate.
# Additional all-stage count curves and within-population weighing effort.
suppressPackageStartupMessages({library(data.table);library(ggplot2)})
setDTthreads(2)
args<-commandArgs(TRUE);stopifnot(length(args)==2)
src<-normalizePath(args[1]);out<-normalizePath(args[2],mustWork=FALSE)
dir.create(file.path(out,"tables"),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,"figures"),recursive=TRUE,showWarnings=FALSE)
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
rdir<-dirname(normalizePath(script));source(file.path(rdir,"effort_design.R"))
tmp<-tempfile("worm-diagnostic-prep-");dir.create(tmp)
prep<-new.env(parent=globalenv());prep$commandArgs<-function(...)c(src,tmp)
sys.source(file.path(rdir,"prepare.R"),envir=prep)
save_t<-function(x,n)fwrite(x,file.path(out,"tables",paste0(n,".csv")),na="")
w<-prep$worms
qfun<-function(x,p)if(all(is.na(x)))NA_real_ else unname(quantile(x,p,na.rm=TRUE))
# All-stage and adult/subadult counts: different explicit allocation/consistency
# masks. A measured adult supplies contradictory evidence if purported count
# is below measured count in that monolith. Never add counts and masses.
rows<-list(); pool<-list()
for(pop in c("all_individuals","adults_subadults")){
 counts<-if(pop=="all_individuals")w$all_counts else w$adult_counts
 eligible<-if(pop=="all_individuals") w$registry[eligible_all_count_curve==TRUE,site] else w$registry[eligible_adult_count_curve==TRUE,site]
 counts<-counts[site%chin%eligible]
 # Aggregate stage-specific whole counts: species-level resolution explicitly
 # distinguished from all individuals; juveniles are not assigned adult masses.
 nstage<-counts[,.(n_individuals=sum(count),identified=sum(count[!is.na(taxon)]),identified_taxa=uniqueN(taxon,na.rm=TRUE)),by=stade]
 nstage[,population:=pop]
 if(pop=="all_individuals") save_t(nstage,"earthworm_stage_count_coverage")
 pool[[pop]]<-data.table(population=pop,n_eligible_sites=length(eligible),
                        n_sites_with_counts=uniqueN(counts$site),n_sites_identified=uniqueN(counts[!is.na(taxon),site]),
                        n_counted=sum(counts$count),n_identified=sum(counts[!is.na(taxon),count]))
 for(i in seq_along(eligible)){
   st<-eligible[i]; z<-counts[site==st]
   stopifnot(!anyNA(z$unit))
   tt<-sort(unique(z$taxon[!is.na(z$taxon)]))
   mat<-matrix(0,nrow=length(tt),ncol=6)
   nz<-z[!is.na(taxon),.(n=sum(count)),by=.(taxon,unit)]
   if(nrow(nz))mat[cbind(match(nz$taxon,tt),nz$unit)]<-nz$n
   unit_size<-numeric(6);sz<-z[,.(n=sum(count)),by=unit];unit_size[sz$unit]<-sz$n
   total_ref<-sum(unit_size);taxa_ref<-rowSums(mat);nr<-sum(taxa_ref>0)
   dr<-design_draws(6,6,site_seed("Earthworms",i,6))
   for(k in 1:6){
    val<-vapply(dr[[k]],function(a){
     ind<-a$selected; found<-rowSums(mat[,ind,drop=FALSE])>0
     yy<-rowSums(mat[,ind,drop=FALSE]>0); U<-sum(yy); Q1<-sum(yy==1);Q2<-sum(yy==2)
     A<-if(Q1==0)1 else {
       Q0<-if(Q2==0)(k-1)/k*Q1*(Q1-1)/2 else (k-1)/k*Q1^2/(2*Q2)
       k*Q0/(k*Q0+Q1)
     }
     c(richness_recovered=if(nr>0)sum(found)/nr else NA_real_,
       abundance_represented=if(sum(taxa_ref)>0)sum(taxa_ref[found])/sum(taxa_ref)else NA_real_,
       incidence_coverage=if(k>=2&&U>0)1-Q1/U*A else NA_real_,
       count_fraction=if(total_ref>0)sum(unit_size[ind])/total_ref else NA_real_,
       any_individual=as.numeric(sum(unit_size[ind])>0),
       any_identified=as.numeric(any(found)))
    },numeric(6))
    v<-apply(val,1,qfun,.5)
    # For any-individual/identified, mean over combinations is a probability of
    # observing at least one, not median of binary outcomes.
    v[c("any_individual","any_identified")]<-rowMeans(val[c("any_individual","any_identified"),,drop=FALSE])
    rows[[length(rows)+1L]]<-data.table(population=pop,site_index=i,k=k,metric=names(v),value=unname(v))
   }
 }
}
save_t(rbindlist(pool),"earthworm_count_population_pool")
curves<-rbindlist(rows)[,.(n_sites=.N,n_valid=sum(is.finite(value)),median=qfun(value,.5),p25=qfun(value,.25),p75=qfun(value,.75)),by=.(population,k,metric)]
stopifnot(all(curves[is.finite(median),median>=0&median<=1+1e-10]),
          all(curves[k==6&metric%chin%c("richness_recovered","abundance_represented","count_fraction")&n_valid>0,median]==1))
save_t(curves,"earthworm_count_effort_by_stage")
# Separate qualitative and quantitative summaries (not paired or pooled; the
# qualitative trait data never enter empirical or BETSI trait assignments).
rr<-prep$worm_raw[etat=="entier"&(is.na(stade)|stade!="cocon")&is.finite(abondance)&abondance>0]
mm<-prep$worm_individual[etat=="entier"&stade%chin%c("adulte","subadulte")&is.finite(biomasse)&biomasse>0]
rr[,taxon_key:=prep$worm_key(taxon)];mm[,taxon_key:=prep$worm_key(taxon)]
s1<-rr[,.(n_stations=uniqueN(id_station),n_count=sum(abondance),n_count_identified=sum(abondance[!is.na(taxon_key)])),by=.(methode,stade)]
s2<-mm[,.(n_mass_sites=uniqueN(id_station),n_mass=.N,n_named_taxa=uniqueN(taxon_key,na.rm=TRUE),median_mass=median(biomasse),q10_mass=quantile(biomasse,.1),q90_mass=quantile(biomasse,.9)),by=.(methode,stade)]
# Combine aggregate summaries side by side, NOT the sampling records.
save_t(s1,"earthworm_counts_by_method_stage");save_t(s2,"earthworm_masses_by_method_stage")
# Descriptive exact nested variance decomposition on quantitative log masses
# (identified taxa; both spatially allocated and unallocated records). Ordering
# species -> stage within species -> station within species/stage -> residual
# is intentional; this is a distributional partition, not causal inference.
x<-copy(w$mass[!is.na(taxon)])
x[,log_mass:=log(mass)]
x[,mean_sp:=mean(log_mass),by=taxon]
x[,mean_stage:=mean(log_mass),by=.(taxon,stade)]
x[,mean_site:=mean(log_mass),by=.(taxon,stade,site)]
v<-c(species=mean((x$mean_sp-mean(x$log_mass))^2),
     stage_within_species=mean((x$mean_stage-x$mean_sp)^2),
     site_within_species_stage=mean((x$mean_site-x$mean_stage)^2),
     residual_within_site_species_stage=mean((x$log_mass-x$mean_site)^2))
total<-mean((x$log_mass-mean(x$log_mass))^2)
stopifnot(abs(sum(v)-total)<1e-10)
save_t(data.table(component=names(v),variance=unname(v),fraction=unname(v)/total,
                  n_measurements=nrow(x),n_species=uniqueN(x$taxon),n_stations=uniqueN(x$site)),"earthworm_log_mass_partition")
# Within-site/taxon measurement effort. Fixed eligible population at each
# minimum; no spatial assumption, so unlabeled monolith masses can enter.
# Compare the mixed adult/subadult local species population and the explicitly
# stage-stratified population; separate outputs/support. No pooled juvenile masses.
w1<-function(a,b){
 a<-sort(a);b<-sort(b);z<-sort(unique(c(a,b)))
 if(length(z)<2)return(0)
 sum(diff(z)*abs(findInterval(head(z,-1),a)/length(a)-findInterval(head(z,-1),b)/length(b)))
}
anchor<-IQR(x$log_mass,type=8);stopifnot(is.finite(anchor),anchor>0)
eff<-list();set.seed(20261222)
for(scope in c("site_species","site_species_stage")){
 z<-copy(x)
 if(scope=="site_species")z[,stratum:=.GRP,by=.(site,taxon)]else z[,stratum:=.GRP,by=.(site,taxon,stade)]
 groups<-split(z$log_mass,z$stratum)
 for(min_n in c(10L,20L)){
  gs<-groups[lengths(groups)>=min_n]
  ns<-if(min_n==10L)c(2L,3L,5L,7L,10L)else c(5L,10L,15L,20L)
  for(i in seq_along(gs)){
   full<-gs[[i]]
   for(n in ns){
    v<-replicate(100,{
     a<-sample(full,n)
     c(abs_log_mean=abs(mean(a)-mean(full)),
       abs_log_iqr=abs(IQR(a,type=8)-IQR(full,type=8)),
       w1=w1(a,full)/anchor)
    })
    med<-apply(v,1,median)
    eff[[length(eff)+1L]]<-data.table(scope=scope,min_ref_n=min_n,n=n,stratum_index=i,
        n_ref=length(full),abs_mean_factor=exp(med[1]),abs_log_iqr=med[2],w1=med[3],
        within_factor_1_10=mean(v[1,]<=log(1.1)))
   }
  }
 }
}
if(length(eff)){
 e<-rbindlist(eff)
 es<-e[,.(n_strata=.N,median_reference_n=as.numeric(median(n_ref)),median_abs_mean_factor=median(abs_mean_factor),
     p25_abs_mean_factor=quantile(abs_mean_factor,.25),p75_abs_mean_factor=quantile(abs_mean_factor,.75),
     median_abs_log_iqr=median(abs_log_iqr),median_w1=median(w1),
     median_fraction_within_factor_1_10=median(within_factor_1_10)),by=.(scope,min_ref_n,n)]
 save_t(es,"earthworm_within_population_measurement_effort")
}
source(file.path(rdir,"earthworm_figures.R"))
plot_earthworm_diagnostics(out)
unlink(tmp,recursive=TRUE)
message("EARTHWORM DIAGNOSTICS SUCCESS")
