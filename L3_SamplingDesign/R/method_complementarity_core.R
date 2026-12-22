# Paired conditional register comparisons. No individual size inference.
suppressPackageStartupMessages(library(data.table))
mc_methods<-c("pitfall-trap","hand-sorting","Xshape-trap","DVAC")
mc_short<-setNames(c("PB","TM","GPD","DVAC"),mc_methods)
mc_groups<-c("Carabidae","Isopoda","Diplopoda","Araneae")
mc_group<-function(class,order,family)fcase(family=="Carabidae","Carabidae",class=="Diplopoda","Diplopoda",order=="Isopoda","Isopoda",order=="Araneae","Araneae",default=NA_character_)
mc_key<-function(x)s3_key(gsub("\\([^)]*\\)"," ",x))
mc_reference<-function(b){
 b<-copy(b[rank=="Species"&raw_trait_value=="Body_length"])
 b[,`:=`(group=mc_group(class,order,family),taxon=mc_key(species),value=s3_num(trait_value))]
 b<-b[!is.na(group)&!is.na(taxon)&is.finite(value)&value>0]
 b[is.na(source_name)|source_name=="",source_name:="unknown"]
 b<-unique(b[,.(group,taxon,source_name,value)])
 b[,.(source_mean=mean(value)),by=.(group,taxon,source_name)][,.(trait=mean(source_mean),n_sources=.N),by=.(group,taxon)]
}
mc_prepare<-function(raw,ref){
 z<-copy(raw[project=="RMQS"])
 z[,`:=`(year=as.integer(yr),station=as.character(station),method=trimws(method),
         unit=as.integer(rep),group=mc_group(class,order,family),count=s3_num(tot_abund))]
 p<-"^RMQS_(2024|2025|24|25)_(.+)_([0-9]+)_[[:space:]]*(pitfall-trap|hand-sorting|Xshape-trap|DVAC|soil-core)[[:space:]]*_([0-9]+)[[:space:]]*$"
 code<-regmatches(z$code_ech,regexec(p,z$code_ech));good<-lengths(code)==6L
 parsed<-matrix(NA_character_,nrow=nrow(z),ncol=5L)
 if(any(good))parsed[good,]<-do.call(rbind,lapply(code[good],function(x)x[-1]))
 py<-as.integer(parsed[,1]);py[!is.na(py)&py<100]<-py[!is.na(py)&py<100]+2000L
 z[,code_ok:=good&!is.na(py)&py==year&as.integer(parsed[,3])==s3_num(station)&parsed[,4]==method&as.integer(parsed[,5])==unit]
 z[is.na(code_ok),code_ok:=FALSE]
 z[,site:=paste(year,station,sep="::")]
 z[,nominal:=fcase(method=="pitfall-trap"&year==2025L,10L,method%chin%c("pitfall-trap","hand-sorting"),6L,method=="Xshape-trap"&year==2025L,4L,method=="DVAC"&year==2025L,1L,default=NA_integer_)]
 x<-z[!is.na(nominal)]
 units<-x[,.(nominal=first(nominal),n_codes=uniqueN(code_ech),bad_code=any(!code_ok),
 unusable=any(phylum=="UNUSABLE",na.rm=TRUE),explicit_empty=any(phylum=="EMPTY",na.rm=TRUE),
 fauna=any(!is.na(phylum)&!phylum%chin%c("UNUSABLE","EMPTY"))),by=.(year,site,method,unit)]
 units[,valid:=!bad_code&!unusable&!(explicit_empty&fauna)&!is.na(unit)&unit>=1L&unit<=nominal&(fauna|explicit_empty)]
 frame<-units[,.(nominal=first(nominal),n_recorded=.N,n_valid=sum(valid),aliases=sum(n_codes>1),n_unusable=sum(unusable),n_contradictory=sum(explicit_empty&fauna),n_bad_code=sum(bad_code),
 complete=all(valid)&setequal(unit,seq_len(first(nominal)))),by=.(year,site,method)]
 audit<-frame[,.(n_station_records=.N,n_complete=sum(complete),units_recorded=sum(n_recorded),units_valid=sum(n_valid),alias_units=sum(aliases),unusable_units=sum(n_unusable),contradictory_units=sum(n_contradictory),bad_code_units=sum(n_bad_code)),by=.(year,method,nominal)]
 g<-x[!is.na(group)];g[,collection:=trimws(as.character(CD_COLLECTION))]
 dup<-g[!is.na(collection)&collection!=""&collection!="NA",.N,by=.(group,collection)][N>1]
 dq<-unique(g[dup,on=.(group,collection),nomatch=0L,.(group,year,site,method)])
 bad<-unique(g[!is.finite(count)|count<0|count!=floor(count)|!code_ok,.(group,year,site,method)])
 g[,taxon:=fifelse(rank=="S",mc_key(valid_name),NA_character_)]
 g[ref,on=.(group,taxon),trait:=i.trait]
 candidates<-rbindlist(lapply(mc_groups,function(gr){a<-copy(frame);a[,group:=gr];a}))
 candidates[, `:=`(duplicate_collection=FALSE,invalid_count_code=FALSE,positive=FALSE,identified=FALSE,matched=FALSE)]
 candidates[dq,on=.(group,year,site,method),duplicate_collection:=TRUE]
 candidates[bad,on=.(group,year,site,method),invalid_count_code:=TRUE]
 pos<-g[is.finite(count)&count>0,.(positive=TRUE,identified=any(!is.na(taxon)),matched=any(is.finite(trait)&trait>0)),by=.(group,year,site,method)]
 candidates[pos,on=.(group,year,site,method),`:=`(positive=i.positive,identified=i.identified,matched=i.matched)]
 candidates[,eligible:=complete&!duplicate_collection&!invalid_count_code&!(group=="Diplopoda"&year==2025L)]
 pool<-candidates[,.(n_register_sites=.N,n_complete=sum(complete),n_positive=sum(positive),n_duplicate_sites=sum(duplicate_collection),n_invalid_count_code_sites=sum(invalid_count_code),n_eligible=sum(eligible),n_eligible_positive=sum(eligible&positive),n_eligible_identified=sum(eligible&identified),n_eligible_matched=sum(eligible&matched)),by=.(group,year,method)]
 meta<-candidates[eligible==TRUE,.(group,year,site,method,nominal)]
 records<-g[meta,on=.(group,year,site,method),nomatch=0L][is.finite(count)&count>0,.(group,year,site,method,taxon,count,trait)]
 list(audit=audit,pool=pool,meta=meta,records=records)
}
# No per-group absence has been validated: use sites with full recorded
# methods, and condition ecological metrics on positive/identified union.
mc_sites<-function(meta,g,y,methods){
 m<-meta[group==g&year==y&method%chin%methods,.(n=uniqueN(method)),by=site]
 sort(m[n==length(methods),site])
}
mc_part<-function(x,methods){
 a<-x[method%chin%methods]
 list(count=sum(a$count),matched=sum(a$count[is.finite(a$trait)&a$trait>0]),
 species=sort(unique(a$taxon[!is.na(a$taxon)])),traits=sort(unique(a$trait[is.finite(a$trait)&a$trait>0])))
}
mc_weights<-function(x,methods,grid,balanced=FALSE){
 a<-x[method%chin%methods&is.finite(trait)&trait>0,.(n=sum(count)),by=.(method,trait)]
 if(balanced&&nrow(a))a[,n:=n/sum(n),by=method]
 v<-numeric(length(grid))
 if(nrow(a)){q<-a[,.(n=sum(n)),by=trait];v[match(log(q$trait),grid)]<-q$n}
 v
}
mc_div<-function(a,b)if(is.finite(b)&&b>0)a/b else NA_real_
mc_one<-function(x,selected,reference,scale,species_scale=NA_real_){
 s<-mc_part(x,selected);r<-mc_part(x,reference)
 grid<-sort(unique(log(r$traits)))
 # Only informative (>=2 distinct trait values) reference distributions
 # are eligible for fidelity comparison. Zero/one excluded and reported.
 wn<-wb<-wr<-wbr<-ws<-wsb<-NA_real_
 if(length(grid)>=2L&&s$matched>0){
   wr<-s3_weighted_w1(mc_weights(x,selected,grid),mc_weights(x,reference,grid),grid)
   wbr<-s3_weighted_w1(mc_weights(x,selected,grid,TRUE),mc_weights(x,reference,grid,TRUE),grid)
   if(is.finite(scale)&&scale>0){wn<-wr/scale;wb<-wbr/scale}
   if(is.finite(species_scale)&&species_scale>0){ws<-wr/species_scale;wsb<-wbr/species_scale}
 }
 data.table(n_count=s$count,n_matched=s$matched,n_species=length(s$species),n_traits=length(s$traits),
 ref_count=r$count,ref_matched=r$matched,ref_species=length(r$species),ref_traits=length(r$traits),
 richness_recovery=mc_div(length(s$species),length(r$species)),
 trait_recovery=mc_div(length(s$traits),length(r$traits)),
 coverage=mc_div(s$matched,s$count),w1=wn,w1_balanced=wb,w1_raw=wr,w1_raw_balanced=wbr,w1_species_scale=ws,w1_species_balanced=wsb,
 informative=length(grid)>=2L,success=is.finite(wn)&&wn<=.1,
 success_balanced=is.finite(wb)&&wb<=.1,success_species=is.finite(ws)&&ws<=.1,success_species_balanced=is.finite(wsb)&&wsb<=.1)
}
mc_pair<-function(x,a,b){
 p<-mc_part(x,a);q<-mc_part(x,b);r<-mc_part(x,c(a,b))
 data.table(n_a=p$count,n_b=q$count,n_union=r$count,matched_a=p$matched,matched_b=q$matched,matched_union=r$matched,
 species_a=length(p$species),species_b=length(q$species),species_union=length(r$species),
 species_a_only=length(setdiff(p$species,q$species)),species_b_only=length(setdiff(q$species,p$species)),
 trait_a=length(p$traits),trait_b=length(q$traits),trait_union=length(r$traits),
 trait_a_only=length(setdiff(p$traits,q$traits)),trait_b_only=length(setdiff(q$traits,p$traits)),
 jaccard=mc_div(length(intersect(p$species,q$species)),length(r$species)))
}
mc_med<-function(x)as.numeric(sm(x))
mc_mean<-function(x)if(!length(x)||all(is.na(x)))NA_real_ else mean(x,na.rm=TRUE)
mc_summary_pair<-function(d){
 d[,.(n_paired=.N,n_union_positive=sum(n_union>0),n_union_identified=sum(species_union>0),n_union_trait=sum(trait_union>0),n_both_positive=sum(n_a>0&n_b>0),
   median_species_a=mc_med(species_a[species_union>0]),median_species_b=mc_med(species_b[species_union>0]),median_species_union=mc_med(species_union[species_union>0]),
   median_gain_b_species=mc_med(species_b_only[species_union>0]),median_gain_a_species=mc_med(species_a_only[species_union>0]),
   p_gain_b_species=mc_mean((species_b_only>0)[species_union>0]),p_gain_a_species=mc_mean((species_a_only>0)[species_union>0]),
   p_gain_b_trait=mc_mean((trait_b_only>0)[trait_union>0]),p_gain_a_trait=mc_mean((trait_a_only>0)[trait_union>0]),
   median_jaccard=mc_med(jaccard),median_matched_a=mc_med(matched_a[n_union>0]),median_matched_b=mc_med(matched_b[n_union>0]),median_matched_union=mc_med(matched_union[n_union>0]),
   p_ge20_a=mc_mean((matched_a>=20)[n_union>0]),p_ge20_b=mc_mean((matched_b>=20)[n_union>0]),p_ge20_union=mc_mean((matched_union>=20)[n_union>0]),
   p_ge2traits_a=mc_mean((trait_a>=2)[n_union>0]),p_ge2traits_b=mc_mean((trait_b>=2)[n_union>0]),p_ge2traits_union=mc_mean((trait_union>=2)[n_union>0])),
   by=.(group,year,method_a,method_b)]
}
mc_run<-function(prep){
 r<-prep$records;m<-prep$meta
 setkey(r,group,year,site)
 pairs<-list();scen<-list()
 for(g in mc_groups)for(y in c(2024L,2025L)){
  if(g=="Diplopoda"&&y==2025L)next
  methods<-if(y==2024L)mc_methods[1:2]else mc_methods
  for(p in combn(methods,2,simplify=FALSE)){
   sites<-mc_sites(m,g,y,p)
   if(!length(sites))next
   for(s in sites){
    x<-r[.(g,y,s),nomatch=0L]
    a<-mc_pair(x,p[1],p[2]);a[,`:=`(group=g,year=y,site=s,method_a=p[1],method_b=p[2])]
    pairs[[length(pairs)+1L]]<-a
   }
  }
  # Separate matched reference sets: 2024 both methods, 2025 all four,
  # plus a larger core PB+TM frame in 2025. Never compare across frames
  # as if the stations were identical.
  refs<-if(y==2024L)list(core=methods)else list(core=methods[1:2],all4=methods)
  for(f in names(refs)){
   ref<-refs[[f]];sites<-mc_sites(m,g,y,ref)
   if(!length(sites))next
   pool<-r[group==g&year==y&site%chin%sites&method%chin%ref&is.finite(trait)&trait>0]
   scale<-if(nrow(pool))IQR(rep(log(pool$trait),pool$count),type=8)else NA_real_
   distinct_species<-unique(pool[,.(taxon,trait)])
   species_scale<-if(nrow(distinct_species))IQR(log(distinct_species$trait),type=8)else NA_real_
   sets<-unlist(lapply(seq_along(ref),function(k)combn(ref,k,simplify=FALSE)),recursive=FALSE)
   for(s in sites){
    x<-r[.(g,y,s),nomatch=0L]
    for(a in sets){
     q<-mc_one(x,a,ref,scale,species_scale)
     q[,`:=`(group=g,year=y,site=s,frame=f,combination=paste(mc_short[a],collapse="+"),n_methods=length(a),scale=scale,species_scale=species_scale)]
     scen[[length(scen)+1L]]<-q
    }
   }
  }
 }
 pr<-rbindlist(pairs);sc<-rbindlist(scen)
 stopifnot(all(sc$n_count<=sc$ref_count),all(sc$n_matched<=sc$ref_matched),all(sc$n_species<=sc$ref_species),all(sc$n_traits<=sc$ref_traits))
 sum_s<-sc[,.(n_paired=.N,n_union_positive=sum(ref_count>0),n_union_identified=sum(ref_species>0),n_union_trait=sum(ref_traits>0),n_informative_ref=sum(informative),n_valid_w1=sum(is.finite(w1)),n_valid_w1_raw=sum(is.finite(w1_raw)),log_iqr=first(scale),species_log_iqr=first(species_scale),
   median_count=mc_med(n_count[ref_count>0]),median_matched=mc_med(n_matched[ref_count>0]),p_positive=mc_mean(n_count[ref_count>0]>0),p_ge20=mc_mean(n_matched[ref_count>0]>=20),p_ge2traits=mc_mean(n_traits[ref_count>0]>=2),
   median_richness_recovery=mc_med(richness_recovery),median_trait_recovery=mc_med(trait_recovery),median_trait_coverage=mc_med(coverage),overall_count_trait_coverage=mc_div(sum(n_matched),sum(n_count)),
   median_w1=mc_med(w1),median_w1_balanced=mc_med(w1_balanced),median_w1_raw=mc_med(w1_raw),median_w1_raw_balanced=mc_med(w1_raw_balanced),median_w1_species_scale=mc_med(w1_species_scale),median_w1_species_balanced=mc_med(w1_species_balanced),p_w1_le01=if(is.finite(first(scale))&&first(scale)>0)mc_mean(success[informative])else NA_real_,
   p_w1_balanced_le01=if(is.finite(first(scale))&&first(scale)>0)mc_mean(success_balanced[informative])else NA_real_,
   p_w1_species_le01=if(is.finite(first(species_scale))&&first(species_scale)>0)mc_mean(success_species[informative])else NA_real_,
   p_w1_species_balanced_le01=if(is.finite(first(species_scale))&&first(species_scale)>0)mc_mean(success_species_balanced[informative])else NA_real_),by=.(group,year,frame,combination,n_methods)]
 # Paired incremental gains relative to the Barber + tri manual core
 # on the very SAME all4 stations. Keep all union-positive denominators.
 a<-sc[frame=="all4"&combination=="PB+TM",.(group,year,site,base_species=n_species,base_traits=n_traits,base_matched=n_matched)]
 b<-sc[frame=="all4"&combination%chin%c("PB+TM+GPD","PB+TM+DVAC","PB+TM+GPD+DVAC")]
 b<-merge(b,a,by=c("group","year","site"))
 b[,`:=`(gain_species=n_species-base_species,gain_traits=n_traits-base_traits,gain_matched=n_matched-base_matched)]
 inc<-b[,.(n_paired=.N,n_union_positive=sum(ref_count>0),n_union_identified=sum(ref_species>0),n_union_trait=sum(ref_traits>0),
  p_gain_species=mc_mean((gain_species>0)[ref_species>0]),p_gain_trait=mc_mean((gain_traits>0)[ref_traits>0]),
  median_gain_species=mc_med(gain_species[ref_species>0]),median_gain_trait=mc_med(gain_traits[ref_traits>0]),median_gain_matched=mc_med(gain_matched[ref_count>0]),
  sum_gain_matched=sum(gain_matched)),
  by=.(group,year,combination)]
 list(pairs=mc_summary_pair(pr),scenarios=sum_s,incremental=inc,raw_pairs=pr,raw_scenarios=sc)
}
