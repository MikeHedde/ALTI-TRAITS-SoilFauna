#!/usr/bin/env Rscript
# Source V3 input preparation, retaining its exact taxonomic and adult-count rules.
script<-sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
here<-dirname(normalizePath(script))
source(file.path(here,"prepare.R"))
source(file.path(here,"effort_design.R"))
source(file.path(here,"s3_capture_core.R"))
registry<-Sys.getenv("RMQS_GROUP_REGISTRY",file.path(src,"data/raw/other_fauna/all_clean_sp.csv"))
stopifnot(file.exists(registry),file.exists(file.path(Sys.getenv("V3_TABLES"),"effort_curves_10trap_sensitivity.csv")),file.exists(file.path(Sys.getenv("V3_TABLES"),"intermediate_coverage_10trap_sensitivity.csv")))
dest<-file.path(out,"s3");dir.create(dest,recursive=TRUE,showWarnings=FALSE)
save<-function(x,n)fwrite(x,file.path(dest,paste0(n,".csv")),na="")
# Existing groups use the exact V3 eligible count stream (not measured support).
valid_worm_count_sites<-worms$registry[eligible_joint&eligible_adult_count_curve,site]
counted<-d[complete&is.finite(count)&count>0&(cohort!="Earthworms"|site%chin%valid_worm_count_sites)]
cm<-counted[,.(n_count_units=uniqueN(unit),n_identified_taxa=uniqueN(taxon,na.rm=TRUE)),by=.(cohort,site)]
cm[complete,on=.(cohort,site),`:=`(nominal=i.nominal,year=i.year)]
cm<-cm[(cohort=="Earthworms"|n_count_units==nominal)&n_identified_taxa>0]
meta0<-cm[,.(group=cohort,site,year,nominal,method=fifelse(cohort=="Earthworms","monolith","pitfall-trap"),frame="V3_count_pool")]
rec0<-counted[cm,on=.(cohort,site),nomatch=0L][,.(group=cohort,site,year,unit,taxon,count,trait=betsi,method=fifelse(cohort=="Earthworms","monolith","pitfall-trap"))]
# Reuse external dump; source-weighting is identical to V3.
b_other<-fread(bf,sep=";",encoding="UTF-8",select=c("class","order","species","rank","raw_trait_value","trait_value","source_name"),colClasses="character")
ref_other<-s3_length_reference(b_other)
reg<-s3_registry(fread(registry,sep=";",encoding="Latin-1",colClasses=list(character=c("CD_COLLECTION","code_ech","station"))),ref_other)
save(reg$registry_audit,"01_registry_code_audit");save(reg$unit_audit,"02_unit_audit");save(reg$pool_audit,"03_group_pool_audit")
save(s3_reference_diagnostic(reg$records,reg$meta),"10_new_group_reference_diagnostic")
records<-rbindlist(list(rec0,reg$records),use.names=TRUE);meta<-rbindlist(list(meta0,reg$meta),use.names=TRUE)
message("S3 resampling ",nrow(meta)," eligible station-method records")
res<-s3_curves(records,meta)
save(res$trait_pool,"04_trait_pool");save(res$curves,"05_capture_curves");save(res$annual,"06_year_sensitivity")
# Existing extended ten-trap measured curves: no extrapolation and no comparison of absolute mass/length.
read_old<-function(n)fread(file.path(Sys.getenv("V3_TABLES"),paste0(n,".csv")))
old_w<-read_old("effort_curves_10trap_sensitivity")[scope=="common"]
old_c<-read_old("intermediate_coverage_10trap_sensitivity")
save(old_w,"07_carabid_10trap_measured");save(old_c,"08_carabid_10trap_completeness")
# Decision thresholds are exploratory, defined before the maximum available effort.
q<-res$curves
decision<-rbindlist(lapply(c("median_richness","median_reference_abundance","median_coverage","p_success"),function(col){
 target<-switch(col,median_richness=.9,median_reference_abundance=.95,median_coverage=.9,p_success=.8)
 q[,.(metric=col,target=target,n_sites=first(n_sites),before_reference=if(any(k<reference&is.finite(get(col))&get(col)>=target))min(k[k<reference&is.finite(get(col))&get(col)>=target])else NA_integer_,value_at_reference=get(col)[k==reference]),by=.(group,method,frame,reference)]
}))
save(decision,"09_decision_grid")
source(file.path(here,"s3_capture_figures.R"))
s3_plot_outputs(dest)
message("S3 CAPTURE SUCCESS")
