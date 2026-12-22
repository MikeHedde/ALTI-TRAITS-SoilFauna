#!/usr/bin/env Rscript
here<-dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(dirname(here),"R","effort_design.R"))
source(file.path(dirname(here),"R","s3_capture_core.R"))
stopifnot(abs(s3_weighted_w1(c(2,0),c(1,1),c(0,2))-1)<1e-10,
          is.na(s3_weighted_w1(c(0,0),c(1,1),c(0,2))),
          s3_weighted_w1(c(2,1),c(4,2),c(0,2))==0,
          is.na(s3_cov(c(1,1),1)))
# Repeated identical values within source do not overweight sources.
b<-data.table(class="Malacostraca",order="Isopoda",species="Fictus alpha",rank="Species",
 raw_trait_value="Body_length",trait_value=c(4,4,8,10),source_name=c("a","a","a","b"))
ref<-s3_length_reference(b)
stopifnot(ref$trait==8,ref$n_sources==2L,ref$n_values==3L)
# Fictional complete station, only 1 unit group-positive and another taxon in
# five units. Alias is a spelling variant; not an additional physical unit.
base<-data.table(project="RMQS",yr=2024L,station="1",method="pitfall-trap",rep=1:6,
 code_ech=paste0("RMQS_2024_FICTIVE_1_pitfall-trap_",1:6),
 class="Insecta",order="Coleoptera",phylum="Arthropoda",tot_abund=1L,rank="S",
 valid_name="Fictus beetle",CD_COLLECTION=paste0("id",1:6))
iso<-copy(base[1]);iso[, `:=`(code_ech="RMQS_24_FICTIVE_1_pitfall-trap_1",class="Malacostraca",order="Isopoda",valid_name="Fictus alpha",tot_abund=2L,CD_COLLECTION="iso")]
a<-s3_registry(rbind(base,iso),ref)
stopifnot(a$unit_audit$n_complete==1L,a$unit_audit$alias_units==1L,nrow(a$meta)==1L,
          nrow(a$records)==1L,a$records$count==2L,a$records$trait==8)
diag<-s3_reference_diagnostic(a$records,a$meta)
stopifnot(diag$p_ref_lt2_traits==1,diag$p_ref_single_trait==1,diag$p_ref_ge20_matched==0)
x<-a$records
r<-s3_site(x,6,6,1,1)
stopifnot(abs(r[k==1,p_valid]-1/6)<1e-10,r[k==6,p_valid]==1,r[k==6,w1]==0,
          r[k==6,richness]==1,r[k==6,median_matched_count]==2)
# Confirm unusable/contradictory samples and duplicate IDs cannot contribute.
q<-copy(base);q[rep==2,phylum:="UNUSABLE"]
stopifnot(nrow(s3_registry(rbind(q,iso),ref)$meta)==0L)
stopifnot(nrow(s3_registry(rbind(base,iso,iso),ref)$meta)==0L)
q<-copy(iso);q[,code_ech:="RMQS_24_FICTIVE_1_pitfall-trap_2"]
stopifnot(s3_registry(rbind(base,q),ref)$registry_audit$n_code_invalid==1L)
# A valid reference with no matched traits is never counted as a successful draw.
x[,trait:=NA_real_]; r<-s3_site(x,6,6,1,1)
stopifnot(all(r$p_success==0),all(r$p_valid==0),all(is.na(r$w1)))
# Araneae: generic length only, no sex-specific proxy and no loss of unmatched counts.
sp<-copy(iso);sp[,`:=`(class="Arachnida",order="Araneae",valid_name="Fictus arachnid",CD_COLLECTION="spider")]
sb<-data.table(class="Arachnida",order="Araneae",species="Fictus arachnid",
 rank="Species",raw_trait_value=c("Body_length","Body_length_female"),trait_value=c(3,30),source_name="x")
sr<-s3_length_reference(sb)
stopifnot(nrow(sr)==1L,sr$group=="Araneae",sr$trait==3)
sreg<-s3_registry(rbind(base,sp),sr)
stopifnot(nrow(sreg$records)==1L,sreg$records$group=="Araneae",sreg$records$count==2L,sreg$records$trait==3)
cat("S3 CAPTURE SMOKE SUCCESS\n")
