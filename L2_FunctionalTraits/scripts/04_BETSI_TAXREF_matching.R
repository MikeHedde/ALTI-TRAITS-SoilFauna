# =====================================================================
# ALTI-TRAITS | L2 | 03_BETSI_TAXREF_matching.R
# Species-level, exact nomenclatural matching; run from repository root.
# No API calls, fuzzy matching, higher-rank propagation or imputation.
# V4: several BETSI IDs may map to one TAXREF CD_REF if all edges
# are unambiguous and taxonomically consistent. Conflicts remain for review.
# =====================================================================
library(dplyr)
library(tidyr)
library(data.table)
library(tibble)

# 1. Configuration and inputs -----------------------------------------
taxref_file <- 'data/processed/TAXREF/TAXREF_FR.rds'
betsi_file <- 'data/raw/BETSI/BETSI_snapshot_2026-12-02.rds'
out <- 'data/processed/BETSI_TAXREF'
tables <- 'L2_FunctionalTraits/outputs/tables'
meta <- 'data/metadata'
for (p in c(out, tables, meta)) dir.create(p, recursive=TRUE, showWarnings=FALSE)
stopifnot(file.exists(taxref_file), file.exists(betsi_file))
tr <- readRDS(taxref_file)
bt <- readRDS(betsi_file)
sp <- as_tibble(tr$species)
lookup <- as_tibble(tr$synonyms)
v <- as_tibble(bt$values, .name_repair='unique')
inherited <- c('Integument','Mouthpart_type','Respiratory_organ_type')
require_cols <- function(x, cols) {
  if (!all(cols %in% names(x))) stop('Missing columns: ', paste(setdiff(cols,names(x)),collapse=', '))
}
require_cols(sp,c('CD_REF','LB_NOM','group','PHYLUM','FAMILLE','FR','HABITAT'))
require_cols(lookup,c('CD_REF','LB_NOM','name_type'))
require_cols(v,c('taxon_id','rank','genus','species','phylum','family','trait_name','raw_trait_value','trait_coded_value'))
filled <- function(x) !is.na(x) & nzchar(trimws(as.character(x)))
key <- function(x) tolower(gsub('[[:space:]]+',' ',trimws(as.character(x))))
sp <- sp |> mutate(CD_REF=as.character(CD_REF))
stopifnot(!anyDuplicated(sp$CD_REF), all(lookup$CD_REF %in% sp$CD_REF))

# 2. BETSI species names ------------------------------------------------
# BETSI species names usually contain authorship and sometimes a subgenus.
# Parse the original case before normalizing. The genus in the stored
# species name may differ from the genus in the taxonomic hierarchy
# (e.g. original combinations). Preserve the recorded binomial; do not
# invent a new combination or reject the name for that reason.
# Only recognized authorship particles with a following name and year
# are allowed as lowercase trailing tokens.
parse_binomial <- function(x, genus = rep(NA_character_, length(x))) {
  x <- trimws(gsub('[[:space:]]+', ' ', as.character(x)))
  g <- trimws(as.character(genus))
  g <- sub(' .*$', '', g)
  epithet <- '^[a-z][a-z-]*$'
  single <- !is.na(x) & grepl(epithet, x) & filled(g)
  x[single] <- paste(g[single], x[single])
  # Remove an optional subgenus between genus and specific epithet.
  x <- sub('^([A-Z][A-Za-z-]*) [(][A-Z][A-Za-z-]*[)] ', '\\1 ', x)
  pattern <- '^([A-Z][A-Za-z-]* [a-z][a-z-]*)( |$)'
  ok <- !is.na(x) & grepl(pattern, x)
  result <- rep(NA_character_, length(x))
  candidate <- sub(paste0(pattern, '.*$'), '\\1', x[ok])
  tail <- trimws(sub(pattern, '', x[ok]))
  # Authorship starts with a capital, parenthesis, or year. Reject
  # qualifiers and unexplained lowercase trailing tokens conservatively.
  author_ok <- !nzchar(tail) | grepl('^[[:upper:]0-9(]', tail)
  particle_ok <- grepl("^((de|del|della|da|di|du|van|von|zur|zum|den|ter|ten|v[.])[[:space:]]|d['’])", tail, perl=TRUE) &
    grepl('[[:upper:]]', tail) & grepl('[12][0-9]{3}', tail)
  valid <- (author_ok | particle_ok) & !grepl(' (cf|aff|sp|spp|nr)$', candidate)
  result[which(ok)[which(valid)]] <- key(candidate[which(valid)])
  result
}
stopifnot(identical(parse_binomial(c('Lumbricus terrestris Linnaeus, 1758',
  'Abax (Abax) parallelepipedus (Piller & Mitterpacher, 1783)',
  'Pardosa amentata (Clerck, 1757)', 'terrestris', 'Lumbricus terrestris minor',
  'Aranea hombergi Scopoli, 1763', 'Xenylla xavieri da Gama, 1959',
  'Dasytes x Waltl, 1835'),
  c('Lumbricus','Abax','Pardosa','Lumbricus','Lumbricus','Harpactea','Xenylla','Dasytes')),
  c('lumbricus terrestris','abax parallelepipedus','pardosa amentata',
    'lumbricus terrestris',NA_character_,'aranea hombergi','xenylla xavieri','dasytes x')))
betsi_taxa <- v |> filter(key(rank)=='species',filled(taxon_id)) |>
  transmute(taxon_id=as.character(taxon_id), genus=as.character(genus), species=as.character(species),
            betsi_phylum=key(phylum), betsi_family=key(family)) |> distinct()
if (anyDuplicated(betsi_taxa$taxon_id)) stop('Conflicting BETSI species taxonomy for a taxon_id; inspect taxonomy.')
betsi_taxa <- betsi_taxa |> mutate(
  name_key=parse_binomial(species, genus),
  hierarchy_genus=key(sub(' .*$', '', trimws(genus))),
  recorded_genus=sub(' .*$', '', name_key),
  genus_disagreement=filled(hierarchy_genus) & filled(recorded_genus) &
    hierarchy_genus != recorded_genus)
fwrite(filter(betsi_taxa,genus_disagreement),file.path(out,'BETSI_species_genus_disagreement.csv'),na='')
name_qc <- betsi_taxa |> summarise(n_species=n(), n_usable=sum(filled(name_key)),
                                  pct_usable=100*n_usable/n_species,
                                  n_genus_disagreement=sum(genus_disagreement))
fwrite(name_qc,file.path(tables,'BETSI_TAXREF_name_QC.csv'))
fwrite(filter(betsi_taxa,is.na(name_key)),file.path(out,'BETSI_species_unusable_names.csv'),na='')
print(name_qc)
# Operational guard, not a biological threshold: halt on widespread
# parsing failure rather than publishing a misleading coverage estimate.
if (nrow(betsi_taxa)==0L || name_qc$pct_usable < 90) {
  stop('BETSI name parsing below 90%; inspect BETSI_species_unusable_names.csv before matching.')
}

# 3. Exact accepted-name and synonym candidates -----------------------
# Every candidate is retained, including alternatives. A name shared by
# several selected CD_REFs is never used to assign an automatic link.
# No arbitrary preference for an accepted name over a conflicting synonym.
tr_names <- lookup |> transmute(CD_REF=as.character(CD_REF),name_key=parse_binomial(LB_NOM),name_type) |>
  filter(filled(name_key)) |> distinct() |>
  left_join(sp |> transmute(CD_REF,group,taxref_phylum=key(PHYLUM),taxref_family=key(FAMILLE)),by='CD_REF')
name_counts <- tr_names |> distinct(name_key,CD_REF) |> count(name_key,name='n_taxref_ids')
bt_counts <- betsi_taxa |> filter(filled(name_key)) |> count(name_key,name='n_betsi_ids')
# merge explicitly permits many-to-many links, which are audited below.
candidates <- as_tibble(merge(as.data.frame(tr_names),
    as.data.frame(filter(betsi_taxa,filled(name_key))),by='name_key')) |>
  left_join(name_counts,by='name_key') |> left_join(bt_counts,by='name_key') |>
  mutate(phylum_conflict=filled(taxref_phylum)&filled(betsi_phylum)&taxref_phylum!=betsi_phylum,
         family_conflict=filled(taxref_family)&filled(betsi_family)&taxref_family!=betsi_family)
# Family disagreement is flagged, not treated as proof of non-identity;
# competing classifications and transfers are possible.
# A recorded/hierarchy genus discrepancy alone is not a blocking criterion:
# the recorded name must still match TAXREF exactly and pass all other checks.
edges <- candidates |> group_by(CD_REF,taxon_id) |>
  summarise(accepted_match=any(name_type=='Accepted'),
            ambiguous_key=any(n_taxref_ids>1L | n_betsi_ids>1L),
            phylum_conflict=any(phylum_conflict),family_conflict=any(family_conflict),
            matched_keys=paste(sort(unique(name_key)),collapse='; '),
            genus_disagreement=any(genus_disagreement),.groups='drop') |>
  group_by(CD_REF) |> mutate(n_betsi_candidates=n()) |> ungroup() |>
  group_by(taxon_id) |> mutate(n_taxref_candidates=n()) |> ungroup() |>
  mutate(edge_safe=n_taxref_candidates==1L & !ambiguous_key &
           !phylum_conflict & !family_conflict,
         auto_match_v3=edge_safe & n_betsi_candidates==1L) |>
  group_by(CD_REF) |>
  mutate(auto_match=all(edge_safe)) |> ungroup()
# Conservative all-or-none policy: a species with ANY conflicting edge
# remains in review, even if another edge is individually safe.
links <- edges |> filter(auto_match) |>
  mutate(match_method=if_else(accepted_match,'Exact accepted name','Exact synonym'))
stopifnot(!anyDuplicated(links[c('CD_REF','taxon_id')]),
          !anyDuplicated(links$taxon_id), all(links$edge_safe))

# 4. Functional information on linked species --------------------------
# Keep all original BETSI IDs in the link-level trait table for provenance.
# Species-level richness uses DISTINCT CD_REF x trait_name, not BETSI IDs.
trait_rows <- v |> filter(key(rank)=='species',filled(trait_name),
                          filled(raw_trait_value)|filled(trait_coded_value)) |>
  transmute(taxon_id=as.character(taxon_id),trait_name=as.character(trait_name)) |> distinct()
matched_traits <- trait_rows |> inner_join(select(links,CD_REF,taxon_id),by='taxon_id') |>
  mutate(inherited=trait_name %in% inherited) |> distinct()
species_traits <- matched_traits |> distinct(CD_REF,trait_name,inherited)
trait_counts <- species_traits |> group_by(CD_REF) |>
  summarise(n_traits=n(),n_other_traits=sum(!inherited),.groups='drop')
link_summary <- links |> group_by(CD_REF) |>
  summarise(n_matched_betsi=n_distinct(taxon_id),
            taxon_ids=paste(sort(unique(taxon_id)),collapse='; '),
            match_method=if_else(any(accepted_match),'Exact accepted name','Exact synonym'),
            .groups='drop')
review <- edges |> group_by(CD_REF) |>
  summarise(n_candidates=n_distinct(taxon_id),.groups='drop')
matched_species <- sp |> left_join(link_summary,by='CD_REF') |>
  left_join(review,by='CD_REF') |> left_join(trait_counts,by='CD_REF') |>
  mutate(across(c(n_candidates,n_matched_betsi,n_traits,n_other_traits),~replace_na(.x,0L)),
         match_status=case_when(n_matched_betsi>0~'Matched',n_candidates>0~'Review required',TRUE~'No exact candidate'),
         documented=n_traits>0,documented_other=n_other_traits>0)
# Reconstruct V3 using the same inputs to measure gains without relying
# on previously exported files or changes in the underlying snapshot.
v3_links <- edges |> filter(auto_match_v3) |> select(CD_REF,taxon_id)
v3_traits <- trait_rows |> inner_join(v3_links,by='taxon_id') |>
  distinct(CD_REF,trait_name) |>
  group_by(CD_REF) |> summarise(n_traits_v3=n(),
    n_other_traits_v3=sum(!trait_name %in% inherited),.groups='drop')
matched_species <- matched_species |>
  left_join(v3_traits,by='CD_REF') |>
  mutate(matched_v3=CD_REF %in% v3_links$CD_REF,
         across(c(n_traits_v3,n_other_traits_v3),~replace_na(.x,0L)))
summary <- matched_species |> group_by(group) |>
  summarise(n_FR=n(),n_matched=sum(match_status=='Matched'),
            n_accepted=sum(match_method=='Exact accepted name',na.rm=TRUE),
            n_synonym=sum(match_method=='Exact synonym',na.rm=TRUE),
            n_review=sum(match_status=='Review required'),n_no_candidate=sum(match_status=='No exact candidate'),
            n_documented=sum(documented),n_documented_other=sum(documented_other),
            n_inherited_only=sum(documented & !documented_other),
            pct_matched=100*n_matched/n_FR,pct_documented=100*n_documented/n_FR,
            pct_documented_other=100*n_documented_other/n_FR,
            n_multiple_betsi=sum(n_matched_betsi>1L),n_betsi_links=sum(n_matched_betsi),.groups='drop')
gain <- matched_species |> group_by(group) |>
  summarise(n_FR=n(),matched_v3=sum(matched_v3),matched_v4=sum(n_matched_betsi>0),
    gain_matched=matched_v4-matched_v3,
    documented_v3=sum(n_traits_v3>0),documented_v4=sum(documented),
    gain_documented=documented_v4-documented_v3,
    other_v3=sum(n_other_traits_v3>0),other_v4=sum(documented_other),
    gain_other=other_v4-other_v3,
    species_trait_pairs_v3=sum(n_traits_v3),species_trait_pairs_v4=sum(n_traits),
    gain_species_trait_pairs=species_trait_pairs_v4-species_trait_pairs_v3,.groups='drop')
# Audit remaining candidates with their functional content to prioritize review.
candidate_traits <- trait_rows |> group_by(taxon_id) |>
  summarise(candidate_n_traits=n(),candidate_n_other_traits=sum(!trait_name %in% inherited),.groups='drop')
review_edges <- edges |> filter(!auto_match) |>
  left_join(candidate_traits,by='taxon_id') |>
  mutate(across(c(candidate_n_traits,candidate_n_other_traits),~replace_na(.x,0L)))
qc <- tibble(check=c('National denominator preserved','Unique species rows',
                     'Unique matched CD_REF x BETSI ID pairs','Unique matched BETSI IDs',
                     'All matched edges safe','Counts reconcile','Trait counts nested',
                     'All linked traits assigned to matched species','At least 90% of BETSI species names usable',
                     'All V3 links retained','No loss of V3 species trait richness',
                     'Unique species x trait pairs','Link counts reconcile'),
             pass=c(nrow(matched_species)==nrow(sp),!anyDuplicated(matched_species$CD_REF),
                    !anyDuplicated(links[c('CD_REF','taxon_id')]),!anyDuplicated(links$taxon_id),
                    all(links$edge_safe),
                    all(summary$n_FR==summary$n_matched+summary$n_review+summary$n_no_candidate),
                    all(summary$n_documented_other<=summary$n_documented & summary$n_documented<=summary$n_matched),
                    all(matched_traits$CD_REF %in% links$CD_REF),name_qc$pct_usable >= 90,
                    nrow(anti_join(v3_links,links,by=c('CD_REF','taxon_id')))==0L,
                    all(matched_species$n_traits>=matched_species$n_traits_v3 & matched_species$n_other_traits>=matched_species$n_other_traits_v3),
                    !anyDuplicated(species_traits[c('CD_REF','trait_name')]),
                    sum(matched_species$n_matched_betsi)==nrow(links)))

# 5. Exports and provenance -------------------------------------------
write <- function(x,path,name) fwrite(x,file.path(path,name),na='')
write(qc,tables,'BETSI_TAXREF_QC.csv')
if (!all(qc$pass)) stop('Matching QC failed.')
write(summary,tables,'BETSI_TAXREF_summary.csv')
write(matched_species,out,'BETSI_TAXREF_species.csv')
write(matched_traits,out,'BETSI_TAXREF_traits.csv')
write(candidates,out,'BETSI_TAXREF_name_candidates.csv')
write(review_edges,out,'BETSI_TAXREF_review.csv')
write(links,out,'BETSI_TAXREF_links.csv')
write(species_traits,out,'BETSI_TAXREF_species_traits.csv')
write(gain,tables,'BETSI_TAXREF_gain_V3_V4.csv')
write(filter(matched_species,match_status!='Matched'),out,'BETSI_TAXREF_unmatched.csv')
write(filter(betsi_taxa,is.na(name_key)),out,'BETSI_species_unusable_names.csv')
saveRDS(list(species=matched_species,links=links,traits=matched_traits,species_traits=species_traits,summary=summary,qc=qc,gain=gain),
        file.path(out,'BETSI_TAXREF.rds'))
write(tibble(parameter=c('TAXREF input','BETSI input','TAXREF MD5','BETSI MD5','run date','matching policy'),
             value=c(taxref_file,betsi_file,unname(tools::md5sum(taxref_file)),
                     unname(tools::md5sum(betsi_file)),as.character(Sys.Date()),
                     "V4: multiple BETSI IDs per CD_REF; all edges safe")),meta,'BETSI_TAXREF_metadata.csv')
writeLines(capture.output(sessionInfo()),file.path(meta,'BETSI_TAXREF_sessionInfo.txt'))
print(summary,n=Inf,width=Inf)
print(qc,n=Inf)
print(gain,n=Inf,width=Inf)
message('BETSI species without usable binomial: ',sum(is.na(betsi_taxa$name_key)))
message('Matched species: ',sum(summary$n_matched),' / ',nrow(sp),'; review required: ',sum(summary$n_review))

message('Validated BETSI links: ',nrow(links))
message('Gain in matched species: ',sum(gain$gain_matched),
        '; gain in documented species: ',sum(gain$gain_documented),
        '; gain outside inherited traits: ',sum(gain$gain_other))
