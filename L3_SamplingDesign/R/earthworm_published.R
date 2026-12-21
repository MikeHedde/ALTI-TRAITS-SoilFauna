# Published #Vers2022 data: retain original taxon ID until selecting the
# authors' name_for_analysis (may include subspecies). Never pool Q records.
# Input tables are externally supplied, not distributed with this repository.
read_published_worms <- function(af,sf,tax,num,save_t){
  a <- fread(af,sep=";",encoding="Latin-1",colClasses="character")
  s <- fread(sf,sep=";",encoding="Latin-1",colClasses="character")
  stopifnot(!anyDuplicated(s[,.(source,id_station)]),
            !anyDuplicated(tax$original_id_taxon))
  a <- a[source=="Vers2022"]; s <- s[source=="Vers2022"]
  a[,row_id:=seq_len(.N)]
  a <- merge(a,s[,.(source,id_station,type)],by=c("source","id_station"),all.x=TRUE,sort=FALSE)
  a <- merge(a,tax[,.(original_id_taxon,name_for_analysis,species_for_analysis,
                        tax_abbr=abbreviated_revised_name)],by="original_id_taxon",all.x=TRUE,sort=FALSE)
  stopifnot(!anyNA(a$type),!anyNA(a$name_for_analysis),nrow(a)==uniqueN(a$row_id))
  # Validate replicate ID prefix; suffix and sample area jointly document method.
  prefix <- paste0(a$id_station,"_",a$source,"_")
  stopifnot(all(startsWith(a$replicate_id,prefix)))
  a[,suffix:=substring(replicate_id,nchar(prefix)+1L)]
  a[,area:=num(sample_area)]
  a[,method_record:=fcase(suffix=="Q"&is.na(area),"qualitative",
      suffix%chin%c(as.character(1:6),"NA","allsix")&is.finite(area)&abs(area-.0625)<1e-8,"quantitative",
      default="unresolved")]
  a[,method:=fcase(method_record=="qualitative","qualitatif",
       method_record=="quantitative"&type%chin%c("quantitative","quantitative and qualitative"),"quantitatif",
       default="quarantine")]
  a[,unit:=fifelse(suffix%chin%as.character(1:6),suppressWarnings(as.integer(suffix)),NA_integer_)]
  a[,n:=num(abundance)]; a[,mass:=num(body_mass)]
  a[,stage:=fcase(development_stage=="adult","adulte",development_stage=="subadult","subadulte",
                  development_stage=="juvenile","juvénile",default="indéterminé")]
  # The species field is explicit, so neither group-level nor undetermined
  # records become taxon identities; analysis labels themselves are intact.
  a[,taxon:=fifelse(is.na(species_for_analysis)|tolower(trimws(species_for_analysis))%chin%c("","na","sp","sp.","spp","spp.","undetermined","indeterminate"),NA_character_,name_for_analysis)]
  a[,eligible_mass:=state_of_specimen=="full"&stage%chin%c("adulte","subadulte")&is.finite(n)&n==1&is.finite(mass)&mass>0]
  # Retain exact ID-based mapping; abbreviated names may differ across revisions.
  save_t(a[,.(n_records=.N,n_sites=uniqueN(id_station),n_count=sum(n,na.rm=TRUE),
    n_adults=sum(n[state_of_specimen=="full"&stage%chin%c("adulte","subadulte")],na.rm=TRUE),
    n_mass=sum(eligible_mass,na.rm=TRUE)),
    by=.(station_type=type,method_record,method,suffix)],"earthworm_published_protocol_audit")
  save_t(a[,.(n_records=.N,n_name_disagreements=sum(abbreviated_revised_name!=tax_abbr,na.rm=TRUE),
    n_unidentified=sum(is.na(taxon)),n_taxon_ids=uniqueN(original_id_taxon)),by=method],
    "earthworm_published_taxonomy_audit")
  save_t(a[method=="quantitatif"&state_of_specimen=="full"&stage%chin%c("adulte","subadulte"),
    .(n_records=.N,n_count=sum(n,na.rm=TRUE),n_mass=sum(eligible_mass,na.rm=TRUE),
      n_aggregate_mass=sum(is.finite(mass)&mass>0&n!=1,na.rm=TRUE)),by=.(original_id_taxon,taxon)],
    "earthworm_published_taxon_counts")
  # Station-level protocol metadata and replicate suffixes can disagree.
  # Quant-declared stations with no quantitative records are not invented as
  # all-zero stations. Numbered records at qualitative-only stations quarantined.
  save_t(data.table(n_contemporary_stations=nrow(s),
    n_declared_quant=sum(s$type%chin%c("quantitative","quantitative and qualitative")),
    n_quant_with_records=uniqueN(a[method=="quantitatif",id_station]),
    n_declared_quant_without_quant_records=sum(s$type%chin%c("quantitative","quantitative and qualitative")&!s$id_station%chin%a[method=="quantitatif",id_station]),
    n_quarantined_sites=uniqueN(a[method=="quarantine",id_station])),
    "earthworm_published_station_audit")
  raw <- a[method!="quarantine",.(id_station,replicat=unit,taxon,methode=method,
             stade=stage,etat=fifelse(state_of_specimen=="full","entier","fragment"),
             abondance=n,biomasse=mass,id_indiv=paste0("row_",row_id))]
  individual <- raw[etat=="entier"&stade%chin%c("adulte","subadulte")&abondance==1&
                   is.finite(biomasse)&biomasse>0]
  list(raw=raw,individual=individual)
}
# Map BETSI historical trait entries to the authors' analytical units. A
# binomial may only fall back to the unique analytical unit of that binomial.
# No assignment of a congener, unresolved complex, or unmatched subspecies.
map_published_betsi <- function(bw,tax,fullkey,key,save_t){
  aliases <- unique(rbindlist(list(
    tax[,.(alias=fullkey(drilobase_name),analysis=name_for_analysis)],
    tax[,.(alias=fullkey(bouche72_name),analysis=name_for_analysis)],
    tax[,.(alias=fullkey(qiuandbouche98_name),analysis=name_for_analysis)],
    tax[,.(alias=fullkey(Misirlioglu_name),analysis=name_for_analysis)]
  )))
  # Explicit orthographic variant in BETSI of Bouché's t_068 (feminine genus
  # spelling vs the masculine epithet in the crosswalk). Not a fuzzy match.
  alt <- tax[original_id_taxon=="t_068"&fullkey(drilobase_name)=="aporrectodea caliginosa alternisetosus"]
  if(nrow(alt)==1L)
    aliases <- unique(rbind(aliases,alt[,.(alias="aporrectodea caliginosa alternisetosa",analysis=name_for_analysis)]))
  aliases <- aliases[!is.na(alias)&alias!=""&alias!="na"&!is.na(analysis)&analysis!="Undetermined"]
  alias_map <- aliases[,.(n_candidates=uniqueN(analysis),candidate_names=paste(sort(unique(analysis)),collapse=" | "),analysis=first(analysis)),by=alias]
  bb <- copy(bw)
  bb[,alias:=fullkey(fifelse(rank=="Subspecies"&!is.na(subspecies)&subspecies!="",subspecies,species))]
  bb <- merge(bb,alias_map,by="alias",all.x=TRUE)
  bb[is.na(n_candidates)|n_candidates!=1,analysis:=NA_character_]
  obs <- tax[!is.na(drilobase_name)&!is.na(name_for_analysis),.(drilo=key(drilobase_name),analysis=name_for_analysis)]
  obs <- obs[!is.na(drilo)&analysis!="Undetermined",.(n_analysis=uniqueN(analysis),analysis=first(analysis)),by=drilo]
  bb[,match_rule:=fifelse(!is.na(analysis),"exact_reference_alias","unresolved")]
  bb[is.na(analysis)&is.na(n_candidates)&rank=="Species",
      analysis:=obs[n_analysis==1]$analysis[match(taxon,obs[n_analysis==1]$drilo)]]
  bb[match_rule=="unresolved"&!is.na(analysis),match_rule:="unique_binomial"]
  # An unmatched nominotypical subspecies may use its binomial only where the
  # published table consistently resolves that binomial at species rank.
  species_rank <- unique(tax[is.na(subspecies_for_analysis)|subspecies_for_analysis%chin%c("","NA"),name_for_analysis])
  bb[,nominate:=rank=="Subspecies"&grepl("^[a-z-]+ ([a-z-]+) \\1$",alias)]
  bb[is.na(analysis)&is.na(n_candidates)&nominate,
      analysis:=obs[n_analysis==1&analysis%chin%species_rank]$analysis[match(taxon,obs[n_analysis==1&analysis%chin%species_rank]$drilo)]]
  bb[match_rule=="unresolved"&!is.na(analysis),match_rule:="unique_species_rank_nominate"]
  save_t(bb[,.(n_records=.N,n_distinct_values=uniqueN(val),candidate_names=first(candidate_names),
             analysis=first(analysis),match_rule=first(match_rule)),by=.(source_species=species,source_subspecies=subspecies,rank,alias)],
         "earthworm_published_betsi_alias_audit")
  bb <- bb[!is.na(analysis)]
  bb[,taxon:=analysis]
  bb
}
