# =====================================================================
# ALTI-TRAITS | L2 | 04_ALTI_TRAITS_coverage.R
# Functional information availability in the national TAXREF pool.
# Run from repository root after matching V4. No API calls or imputation.
# All coverage denominators include unmatched species unless specified.
# Zero = no validated information, NOT biological non-applicability.
# =====================================================================
library(dplyr)
library(tidyr)
library(tibble)
library(data.table)

# 1. Inputs and configuration -----------------------------------------
matching_file <- 'data/processed/BETSI_TAXREF/BETSI_TAXREF.rds'
snapshot_file <- 'data/raw/BETSI/BETSI_snapshot_2026-12-02.rds'
review_file <- 'data/processed/BETSI_TAXREF/BETSI_TAXREF_review.csv'
out <- 'L2_FunctionalTraits/outputs/tables'
processed <- 'data/processed/ALTI_TRAITS'
meta <- 'data/metadata'
for (p in c(out,processed,meta)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
stopifnot(file.exists(matching_file),file.exists(snapshot_file),file.exists(review_file))
m <- readRDS(matching_file)
b <- readRDS(snapshot_file)
sp <- as_tibble(m$species) |> mutate(CD_REF=as.character(CD_REF))
st <- as_tibble(m$species_traits) |> transmute(CD_REF=as.character(CD_REF),trait_name=as.character(trait_name))
v <- as_tibble(b$values,.name_repair='unique')
tree <- as_tibble(b$traits)
review <- as_tibble(fread(review_file,colClasses='character'))
inherited <- c('Integument','Mouthpart_type','Respiratory_organ_type')
filled <- function(x) !is.na(x) & nzchar(trimws(as.character(x)))
require_cols <- function(x,cols) stopifnot(all(cols %in% names(x)))
require_cols(sp,c('CD_REF','group','FR','match_status','n_traits','n_other_traits'))
require_cols(v,c('taxon_id','rank','trait_name','raw_trait_value','trait_coded_value'))
require_cols(tree,c('trait_name','path'))
require_cols(review,c('CD_REF','taxon_id'))
stopifnot(all(m$qc$pass),!anyDuplicated(sp$CD_REF),!anyDuplicated(st),all(st$CD_REF %in% sp$CD_REF))
if(nrow(sp)!=4884L) warning('National pool differs from December 2026 baseline (4884).')
write_table <- function(x,name,path=out) fwrite(x,file.path(path,name),na='')
pct <- function(n,d) ifelse(d>0,100*n/d,NA_real_)
records <- v |> filter(filled(trait_name),filled(raw_trait_value)|filled(trait_coded_value))
traits <- sort(unique(as.character(records$trait_name)))
stopifnot(all(st$trait_name %in% traits),all(inherited %in% traits))
if(length(traits)!=71L) warning('Trait catalogue differs from December 2026 baseline (71).')
# Use the actual semantic paths rather than inventing functional categories.
semantics <- tree |> filter(trait_name %in% traits) |> select(trait_name,path) |> distinct()
stopifnot(!anyDuplicated(semantics$trait_name),setequal(semantics$trait_name,traits))
catalogue <- tibble(trait_name=traits,inherited=traits %in% inherited) |> left_join(semantics,by='trait_name')
# Carbon, Nitrogen and Cn_ratio are ecological preferences, not body chemistry.

# 2. Species-level information and coverage ----------------------------
st <- st |> mutate(inherited=trait_name %in% inherited) |> left_join(select(sp,CD_REF,group),by='CD_REF')
counts <- st |> group_by(CD_REF) |> summarise(n_all=n(),n_other=sum(!inherited),.groups='drop')
species <- sp |> left_join(counts,by='CD_REF') |> mutate(across(c(n_all,n_other),~replace_na(.x,0L)),
  matched=match_status=='Matched', documented=n_all>0, documented_other=n_other>0,
  endemic=FR=='E', information_type=case_when(n_all==0~'No validated trait',n_other==0~'Inherited only',
    n_all==n_other~'Other only',TRUE~'Inherited and other'))
den <- species |> group_by(group) |> summarise(n_FR=n(),n_matched=sum(matched),n_documented=sum(documented),
  n_documented_other=sum(documented_other),n_inherited_only=sum(documented & !documented_other),
  n_review=sum(match_status=='Review required'),n_no_candidate=sum(match_status=='No exact candidate'),.groups='drop') |>
  mutate(pct_matched=pct(n_matched,n_FR),pct_documented=pct(n_documented,n_FR),pct_documented_other=pct(n_documented_other,n_FR),
         pct_documented_among_matched=pct(n_documented,n_matched))
groups <- sort(unique(species$group))
coverage <- expand_grid(group=groups,trait_name=traits) |>
  left_join(count(st,group,trait_name,name='n_species'),by=c('group','trait_name')) |>
  mutate(n_species=replace_na(n_species,0L)) |> left_join(den,by='group') |> left_join(catalogue,by='trait_name') |>
  mutate(pct_FR=pct(n_species,n_FR),pct_matched=pct(n_species,n_matched),pct_documented=pct(n_species,n_documented))
# Avoid conflating the group-level percentage matched with trait-specific coverage.
# The previous mutate replaces pct_matched and pct_documented in this table only.
coverage <- coverage |> rename(pct_among_matched=pct_matched,pct_among_documented=pct_documented)
richness <- species |> select(CD_REF,group,n_all,n_other) |> pivot_longer(c(n_all,n_other),names_to='scope',values_to='n_traits')
richness_summary <- richness |> group_by(group,scope) |> summarise(n_FR=n(),mean=mean(n_traits),median=median(n_traits),
  q25=quantile(n_traits,.25),q75=quantile(n_traits,.75),maximum=max(n_traits),.groups='drop')
richness_curve <- bind_rows(lapply(seq_len(max(richness$n_traits)+1L)-1L,function(k) richness |>
  group_by(group,scope) |> summarise(k=k,n_FR=n(),n_at_least=sum(n_traits>=k),.groups='drop'))) |>
  mutate(pct_at_least=pct(n_at_least,n_FR))
inheritance <- expand_grid(group=groups,information_type=c('No validated trait','Inherited only','Other only','Inherited and other')) |>
  left_join(count(species,group,information_type,name='n_species'),by=c('group','information_type')) |>
  mutate(n_species=replace_na(n_species,0L)) |> left_join(select(den,group,n_FR),by='group') |> mutate(pct_FR=pct(n_species,n_FR))

# 3. Joint availability ------------------------------------------------
# All unordered pairs, including diagonal (= marginal availability).
# Jaccard quantifies overlap of documented species, not biological similarity.
# Zero joint coverage does not imply a trait pair is biologically applicable.
pair_index <- which(upper.tri(matrix(0,length(traits),length(traits)),diag=TRUE),arr.ind=TRUE)
# Binary species x trait matrices, retaining all zero-information species.
matrices <- setNames(lapply(groups,function(g){
  ids <- species$CD_REF[species$group==g]
  a <- matrix(0L,length(ids),length(traits),dimnames=list(ids,traits))
  x <- filter(st,group==g)
  if(nrow(x)>0) a[cbind(match(x$CD_REF,ids),match(x$trait_name,traits))] <- 1L
  a
}),groups)
pairwise <- bind_rows(lapply(groups,function(g){
  a <- matrices[[g]]; j <- crossprod(a); marginal <- colSums(a)
  i <- pair_index[,1]; k <- pair_index[,2]
  n1 <- unname(marginal[i]); n2 <- unname(marginal[k]); both <- unname(j[pair_index])
  tibble(group=g,trait1=traits[i],trait2=traits[k],n_FR=nrow(a),n_trait1=n1,n_trait2=n2,n_both=both,
    pct_FR=pct(both,nrow(a)),jaccard=ifelse(n1+n2-both>0,both/(n1+n2-both),NA_real_),
    pct_trait1_with_trait2=pct(both,n1),pct_trait2_with_trait1=pct(both,n2))
}))
# Illustrative bundles, NOT a validated Alti-Traits selection. Exact concepts
# only: no merging of sex-specific lengths or substitution by proxies.
bundles <- list(body_length_diet=c('Body_length','Diet'),
  body_length_diet_humidity=c('Body_length','Diet','Humidity_preference'),
  body_length_diet_microhabitat=c('Body_length','Diet','Microhabitat'),
  body_length_diet_motion=c('Body_length','Diet','Motion_strategies'))
stopifnot(all(unlist(bundles) %in% traits))
bundle_coverage <- bind_rows(lapply(groups,function(g) bind_rows(lapply(names(bundles),function(nm){
  a <- matrices[[g]][,bundles[[nm]],drop=FALSE]; k <- rowSums(a)
  tibble(group=g,bundle=nm,required_traits=paste(bundles[[nm]],collapse='; '),n_required=ncol(a),n_FR=nrow(a),
    n_all=sum(k==ncol(a)),n_any=sum(k>0),pct_all=pct(sum(k==ncol(a)),nrow(a)),pct_any=pct(sum(k>0),nrow(a)))
}))))

# 4. Endemism ----------------------------------------------------------
# E only; S is reported separately in TAXREF and is not merged with E.
# Descriptive comparison within groups; no causal claim or pooled test.
endemic <- species |> group_by(group,endemic) |> summarise(n_FR=n(),n_matched=sum(matched),n_documented=sum(documented),
  n_documented_other=sum(documented_other),mean_traits=mean(n_all),mean_other=mean(n_other),.groups='drop') |>
  mutate(pct_matched=pct(n_matched,n_FR),pct_documented=pct(n_documented,n_FR),pct_documented_other=pct(n_documented_other,n_FR))
endemic_trait <- expand_grid(group=groups,endemic=c(FALSE,TRUE),trait_name=traits) |>
  left_join(st |> left_join(select(species,CD_REF,endemic),by='CD_REF') |> count(group,endemic,trait_name,name='n_species'),by=c('group','endemic','trait_name')) |>
  left_join(select(endemic,group,endemic,n_FR),by=c('group','endemic')) |>
  mutate(n_species=replace_na(n_species,0L),n_FR=replace_na(n_FR,0L),pct_FR=pct(n_species,n_FR))

# 5. Residual matching uncertainty ------------------------------------
# Optimistic candidate envelope: includes ALL reviewed candidate edges,
# even mutually incompatible ones. This is not a validated estimate, nor
# a bound on information absent from the candidate list or snapshot.
# It estimates how much additional documented availability could at most
# be recovered from these specific candidates, independently per trait.
review <- review |> transmute(CD_REF=as.character(CD_REF),taxon_id=as.character(taxon_id)) |> distinct()
stopifnot(all(review$CD_REF %in% species$CD_REF[species$match_status=='Review required']))
review_traits <- records |> filter(tolower(trimws(rank))=='species') |>
  transmute(taxon_id=as.character(taxon_id),trait_name=as.character(trait_name)) |> distinct() |>
  inner_join(review,by='taxon_id',relationship='many-to-many') |> distinct(CD_REF,trait_name) |>
  left_join(select(species,CD_REF,group),by='CD_REF') |> mutate(inherited=trait_name %in% inherited)
review_gain <- review_traits |> group_by(group) |> summarise(n_extra_documented=n_distinct(CD_REF),
  n_extra_other=n_distinct(CD_REF[!inherited]),.groups='drop')
uncertainty <- den |> left_join(review_gain,by='group') |> mutate(across(c(n_extra_documented,n_extra_other),~replace_na(.x,0L)),
  pct_documented_candidate_max=pct(n_documented+n_extra_documented,n_FR),
  pct_other_candidate_max=pct(n_documented_other+n_extra_other,n_FR))
uncertainty_trait <- coverage |> select(group,trait_name,n_FR,n_species,pct_FR) |>
  left_join(count(review_traits,group,trait_name,name='n_extra_candidates'),by=c('group','trait_name')) |>
  mutate(n_extra_candidates=replace_na(n_extra_candidates,0L),pct_candidate_max=pct(n_species+n_extra_candidates,n_FR))

# 6. Quality controls, exports and provenance -------------------------
qc <- tibble(check=c('National denominator preserved','Ten groups retained','Unique species trait pairs','Richness matches V4',
  'No undocumented species assigned traits','Coverage grid complete','Coverage counts within denominators','Pairwise diagonal matches marginals',
  'Joint counts within marginals','Reviewed candidate envelope within national pool','Inherited-only counts reconcile'),
  pass=c(nrow(species)==nrow(sp),length(groups)==10L,!anyDuplicated(st[c('CD_REF','trait_name')]),
  all(species$n_all==species$n_traits & species$n_other==species$n_other_traits),all(!species$documented|species$matched),
  nrow(coverage)==length(groups)*length(traits),all(coverage$n_species<=coverage$n_FR),
  all(pairwise$n_both[pairwise$trait1==pairwise$trait2]==pairwise$n_trait1[pairwise$trait1==pairwise$trait2]),
  all(pairwise$n_both<=pmin(pairwise$n_trait1,pairwise$n_trait2)),
  all(uncertainty$n_extra_documented<=uncertainty$n_review) && all(uncertainty_trait$pct_candidate_max<=100),
  sum(den$n_inherited_only)==sum(species$information_type=='Inherited only')))
write_table(qc,'ALTI_TRAITS_coverage_QC.csv')
if(!all(qc$pass)) stop('Coverage QC failed; inspect ALTI_TRAITS_coverage_QC.csv')
outputs <- list(summary=den,trait_catalogue=catalogue,trait_coverage=coverage,richness_summary=richness_summary,
  richness_curve=richness_curve,inheritance=inheritance,pairwise=pairwise,bundles=bundle_coverage,
  endemism=endemic,endemism_traits=endemic_trait,uncertainty=uncertainty,uncertainty_traits=uncertainty_trait)
for(nm in names(outputs)) write_table(outputs[[nm]],paste0('ALTI_TRAITS_',nm,'.csv'))
write_table(species,'ALTI_TRAITS_species_information.csv',processed)
write_table(review_traits,'ALTI_TRAITS_review_candidate_traits.csv',processed)
saveRDS(c(outputs,list(species=species,species_traits=st,matrices=matrices,qc=qc)),file.path(processed,'ALTI_TRAITS_coverage.rds'))
write_table(tibble(parameter=c('matching input','snapshot input','review input','matching MD5','snapshot MD5','review MD5','run date','denominator','joint bundles'),
  value=c(matching_file,snapshot_file,review_file,unname(tools::md5sum(matching_file)),unname(tools::md5sum(snapshot_file)),unname(tools::md5sum(review_file)),
  as.character(Sys.Date()),'All selected national species; biological applicability not assessed','Illustrative exact concept combinations only')),
  'ALTI_TRAITS_coverage_metadata.csv',meta)
writeLines(capture.output(sessionInfo()),file.path(meta,'ALTI_TRAITS_coverage_sessionInfo.txt'))
print(den,n=Inf,width=Inf)
print(uncertainty |> select(group,n_review,n_extra_documented,n_extra_other,pct_documented_candidate_max),n=Inf,width=Inf)
print(bundle_coverage,n=Inf,width=Inf)
print(qc,n=Inf)
message('Coverage completed: ',nrow(species),' species; ',length(traits),' descriptors; ',nrow(st),' unique species-trait pairs.')
