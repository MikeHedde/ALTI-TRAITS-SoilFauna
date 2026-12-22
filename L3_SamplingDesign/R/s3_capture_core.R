# Abundance-weighted S3 on recorded captures, independent of individual weighing.
suppressPackageStartupMessages(library(data.table))
s3_group <- function(class,order) fcase(class=="Diplopoda","Diplopoda",order=="Isopoda","Isopoda",order=="Araneae","Araneae",default=NA_character_)
s3_num <- function(x) suppressWarnings(as.numeric(sub(",",".",trimws(as.character(x)),fixed=TRUE)))
s3_key <- function(x) {
 x<-tolower(trimws(gsub("[[:space:]]+"," ",x)))
 x<-sub("^([a-z-]+ [a-z-]+)( |$).*","\\1",x)
 x[is.na(x)|!grepl("^[a-z-]+ [a-z-]+$",x)|grepl(" (sp|spp|indet)$",x)]<-NA_character_
 x
}
s3_length_reference <- function(b) {
 b<-copy(b[rank=="Species"&raw_trait_value=="Body_length"])
 b[, `:=`(group=s3_group(class,order),taxon=s3_key(species),value=s3_num(trait_value))]
 b<-b[!is.na(group)&!is.na(taxon)&is.finite(value)&value>0]
 b[is.na(source_name)|source_name=="",source_name:="unknown"]
 b<-unique(b[,.(group,taxon,source_name,value)])
 b[,.(source_mean=mean(value),n_values=.N),by=.(group,taxon,source_name)][,
 .(trait=mean(source_mean),n_sources=.N,n_values=sum(n_values)),by=.(group,taxon)]
}
# Cross-taxon register identifies recorded units, NOT group-specific completion.
# Explicitly reject inconsistent code fields and repeated specimen IDs.
s3_registry <- function(raw,ref) {
 z<-copy(raw[project=="RMQS"])
 z[, `:=`(year=as.integer(yr),station=as.character(station),method=trimws(method),
         unit=as.integer(rep),group=s3_group(class,order),count=s3_num(tot_abund))]
 p<-"^RMQS_(2024|2025|24|25)_(.+)_([0-9]+)_[[:space:]]*(pitfall-trap|hand-sorting|Xshape-trap|DVAC|soil-core)[[:space:]]*_([0-9]+)[[:space:]]*$"
 code<-regmatches(z$code_ech,regexec(p,z$code_ech))
 good<-lengths(code)==6L
 parsed<-matrix(NA_character_,nrow=nrow(z),ncol=5L)
 if(any(good))parsed[good,]<-do.call(rbind,lapply(code[good],function(x)x[-1]))
 py<-as.integer(parsed[,1]);py[!is.na(py)&py<100]<-py[!is.na(py)&py<100]+2000L
 z[,code_ok:=good&!is.na(py)&py==year&as.integer(parsed[,3])==s3_num(station)&parsed[,4]==method&as.integer(parsed[,5])==unit]
 z[is.na(code_ok),code_ok:=FALSE]
 z[,site:=paste(year,station,sep="::")]
 z[,nominal:=fcase(method=="pitfall-trap"&year==2025L,10L,method%chin%c("pitfall-trap","hand-sorting"),6L,default=NA_integer_)]
 # All rows audited; analyses are restricted to Barber and hand sorting.
 broad<-z[,.(n_rows=.N,n_unit_keys=uniqueN(paste(site,unit)),n_codes=uniqueN(code_ech),n_code_invalid=sum(!code_ok)),by=.(year,method)]
 x<-z[!is.na(nominal)]
 units<-x[,.(nominal=first(nominal),n_codes=uniqueN(code_ech),bad_code=any(!code_ok),
  unusable=any(phylum=="UNUSABLE",na.rm=TRUE),explicit_empty=any(phylum=="EMPTY",na.rm=TRUE),
  fauna=any(!is.na(phylum)&!phylum%chin%c("UNUSABLE","EMPTY"))),by=.(year,site,method,unit)]
 units[,valid:=!bad_code&!unusable&!(explicit_empty&fauna)&!is.na(unit)&unit>=1L&unit<=nominal&(fauna|explicit_empty)]
 frame<-units[,.(nominal=first(nominal),n_recorded=.N,n_valid=sum(valid),n_alias_units=sum(n_codes>1),n_unusable=sum(unusable),n_empty=sum(explicit_empty&!fauna),n_contradictory=sum(explicit_empty&fauna),n_invalid_code=sum(bad_code),
 complete=all(valid)&setequal(unit,seq_len(first(nominal)))),by=.(year,site,method)]
 audit<-frame[,.(n_sites=.N,n_complete=sum(complete),recorded_units=sum(n_recorded),validated_units=sum(n_valid),alias_units=sum(n_alias_units),unusable_units=sum(n_unusable),explicit_empty_units=sum(n_empty),contradictory_units=sum(n_contradictory),invalid_code_units=sum(n_invalid_code)),by=.(year,method,nominal)]
 g<-x[!is.na(group)]
 g[,collection:=trimws(as.character(CD_COLLECTION))]
 dup<-g[!is.na(collection)&collection!=""&collection!="NA",.N,by=.(group,collection)][N>1]
 # Never arbitrarily choose between duplicate catalog records, even if they look identical.
 dq<-unique(g[dup,on=.(group,collection),nomatch=0L,.(group,year,site,method)])
 bad<-unique(g[!is.finite(count)|count<0|count!=floor(count)|!code_ok,.(group,year,site,method)])
 dq[,duplicate_collection:=TRUE];bad[,invalid_count_or_code:=TRUE]
 g[,taxon:=fifelse(rank=="S",s3_key(valid_name),NA_character_)]
 g[ref,on=.(group,taxon),trait:=i.trait]
 candidates<-rbindlist(lapply(c("Isopoda","Diplopoda","Araneae"),function(gr){a<-copy(frame);a[,group:=gr];a}))
 candidates[, `:=`(duplicate_collection=FALSE,invalid_count_or_code=FALSE,positive=FALSE,identified=FALSE,matched=FALSE)]
 candidates[dq,on=.(group,year,site,method),duplicate_collection:=TRUE]
 candidates[bad,on=.(group,year,site,method),invalid_count_or_code:=TRUE]
 pos<-g[is.finite(count)&count>0,.(positive=TRUE,identified=any(!is.na(taxon)),matched=any(is.finite(trait)&trait>0)),by=.(group,year,site,method)]
 candidates[pos,on=.(group,year,site,method),`:=`(positive=i.positive,identified=i.identified,matched=i.matched)]
 candidates[,eligible:=complete&!duplicate_collection&!invalid_count_or_code&positive]
 candidates[,analysis_year:=!(group=="Diplopoda"&year==2025L)]
 pool<-candidates[,.(n_register_sites=.N,n_complete=sum(complete),n_positive=sum(positive),n_complete_positive=sum(complete&positive),
  n_duplicate_sites=sum(duplicate_collection),n_invalid_count_code_sites=sum(invalid_count_or_code),n_eligible=sum(eligible),
  n_eligible_identified=sum(eligible&identified),n_eligible_matched=sum(eligible&matched),n_analysis=sum(eligible&analysis_year)),by=.(group,year,method,nominal)]
 meta<-candidates[eligible&analysis_year,.(group,year,site,method,nominal,frame="conditional_register")]
 records<-g[meta,on=.(group,year,site,method),nomatch=0L][is.finite(count)&count>0,.(group,year,site,method,unit,taxon,count,trait)]
 list(registry_audit=broad,unit_audit=audit,pool_audit=pool,meta=meta,records=records)
}
s3_cov <- function(inc,k) {
 if(k<2L||sum(inc)==0)return(NA_real_)
 U<-sum(inc);q1<-sum(inc==1L);q2<-sum(inc==2L)
 q0<-if(q2==0L)(k-1)/k*q1*(q1-1)/2 else (k-1)/k*q1^2/(2*q2)
 a<-if(q1>0)k*q0/(k*q0+q1)else 1
 1-q1/U*a
}
s3_weighted_w1 <- function(a,b,grid) {
 if(sum(a)<=0||sum(b)<=0)return(NA_real_)
 stopifnot(length(a)==length(b),length(a)==length(grid))
 if(length(grid)<2L)return(0)
 sum(diff(grid)*abs(head(cumsum(a)/sum(a)-cumsum(b)/sum(b),-1)))
}
sm <- function(x) if(all(!is.finite(x)))NA_real_ else median(x[is.finite(x)])
sq <- function(x,p) if(all(!is.finite(x)))NA_real_ else unname(quantile(x[is.finite(x)],p))
s3_site <- function(x,nom,ref,scale,seed,max_draws=100L){
 taxa<-sort(unique(x$taxon[!is.na(x$taxon)]))
 mat<-matrix(0,length(taxa),nom,dimnames=list(taxa,NULL))
 a<-x[!is.na(taxon),.(n=sum(count)),by=.(taxon,unit)]
 if(nrow(a))mat[cbind(match(a$taxon,taxa),a$unit)]<-a$n
 total<-numeric(nom);v<-x[,.(n=sum(count)),by=unit];total[v$unit]<-v$n
 logs<-sort(unique(log(x$trait[is.finite(x$trait)&x$trait>0])))
 tm<-matrix(0,length(logs),nom)
 a<-x[is.finite(trait)&trait>0,.(n=sum(count)),by=.(trait,unit)]
 if(nrow(a))tm[cbind(match(log(a$trait),logs),a$unit)]<-a$n
 draws<-design_draws(nom,ref,seed,max_draws)
 rows<-lapply(seq_len(ref),function(k){
  v<-vapply(draws[[k]],function(z){
   sel<-z$selected;r<-z$reference
   csel<-sum(total[sel]);cref<-sum(total[r])
   ns<-rowSums(mat[,sel,drop=FALSE]);nr<-rowSums(mat[,r,drop=FALSE])
   ts<-rowSums(tm[,sel,drop=FALSE]);tr<-rowSums(tm[,r,drop=FALSE])
   w<-s3_weighted_w1(ts,tr,logs)
   wn<-if(is.finite(scale)&&scale>0)w/scale else NA_real_
   c(selected_count=csel,reference_count=cref,matched_count=sum(ts),reference_matched=sum(tr),
     richness=if(sum(nr>0)>0)sum(ns>0)/sum(nr>0)else NA_real_,
     abundance=if(sum(nr)>0)sum(nr[ns>0])/sum(nr)else NA_real_,
     coverage=s3_cov(rowSums(mat[,sel,drop=FALSE]>0),k),
     trait_fraction=if(csel>0)sum(ts)/csel else NA_real_,
     w1_native=w,w1=wn,success=as.numeric(is.finite(wn)&&wn<=.1),
     valid=as.numeric(is.finite(wn)),ref_valid=as.numeric(sum(tr)>0),
     ge20=as.numeric(sum(ts)>=20))
  },numeric(14))
  data.table(k=k,n_draws=ncol(v),median_selected_count=sm(v["selected_count",]),median_reference_count=sm(v["reference_count",]),
   median_matched_count=sm(v["matched_count",]),median_reference_matched=sm(v["reference_matched",]),
   richness=sm(v["richness",]),abundance=sm(v["abundance",]),coverage=sm(v["coverage",]),trait_fraction=sm(v["trait_fraction",]),
   w1_native=sm(v["w1_native",]),w1=sm(v["w1",]),
   p_success=if(is.finite(scale)&&scale>0)mean(v["success",])else NA_real_,p_valid=mean(v["valid",]),
   p_ref_valid=mean(v["ref_valid",]),p_ge20=mean(v["ge20",]))
 })
 rbindlist(rows)
}
s3_curves <- function(records,meta) {
 # Group/method scales fixed across years and reference sizes, weighted by ALL
 # matched recorded abundance. No normalization when pooled IQR is zero.
 stopifnot(!anyDuplicated(meta[,.(group,site,method)]))
 if(any(!is.finite(records$count)|records$count<=0|records$count!=floor(records$count)))stop("Non-positive/non-integer counts in analysis pool")
 totals<-records[,.(n_counted=sum(count),n_identified=sum(count[!is.na(taxon)]),n_matched=sum(count[is.finite(trait)&trait>0]),n_species=uniqueN(taxon,na.rm=TRUE),n_species_matched=uniqueN(taxon[is.finite(trait)&trait>0],na.rm=TRUE)),by=.(group,method)]
 scales<-records[is.finite(trait)&trait>0,.(log_iqr=IQR(rep(log(trait),count),type=8)),by=.(group,method)]
 totals<-merge(totals,scales,by=c("group","method"),all.x=TRUE)
 totals[, `:=`(trait_count_fraction=n_matched/n_counted,species_fraction=n_species_matched/n_species)]
 setorder(meta,group,method,year,site,na.last=TRUE)
 rr<-list()
 for(i in seq_len(nrow(meta))){
  m<-meta[i]
  x<-records[m,on=.(group,site,method),nomatch=0L]
  scale<-totals[m,on=.(group,method)]$log_iqr
  if(!length(scale))scale<-NA_real_
  for(ref in if(m$nominal==10L)c(6L,10L)else 6L){
   a<-s3_site(x,m$nominal,ref,scale,20261222L+100L*i+ref)
   a[, `:=`(group=m$group,method=m$method,year=m$year,site=m$site,frame=m$frame,reference=ref)]
   rr[[length(rr)+1L]]<-a
  }
 }
 r<-rbindlist(rr)
 pool<-r[,.(n_sites=uniqueN(site),n_valid_w1=sum(is.finite(w1)),median_w1=sm(w1),p25_w1=sq(w1,.25),p75_w1=sq(w1,.75),
    median_w1_native=sm(w1_native),p_success=mean(p_success,na.rm=TRUE),p_valid=mean(p_valid),p_ref_valid=mean(p_ref_valid),
    median_richness=sm(richness),median_reference_abundance=sm(abundance),median_coverage=sm(coverage),median_trait_fraction=sm(trait_fraction),
    median_count=sm(median_selected_count),median_matched=sm(median_matched_count),p_ge20=mean(p_ge20)),
    by=.(group,method,frame,reference,k)]
 annual<-r[,.(n_sites=uniqueN(site),n_valid_w1=sum(is.finite(w1)),median_w1=sm(w1),p_success=mean(p_success,na.rm=TRUE),p_valid=mean(p_valid),p_ref_valid=mean(p_ref_valid),median_richness=sm(richness),
  median_reference_abundance=sm(abundance),median_coverage=sm(coverage),median_trait_fraction=sm(trait_fraction),median_count=sm(median_selected_count),median_matched=sm(median_matched_count),p_ge20=mean(p_ge20)),by=.(group,method,frame,year,reference,k)]
 stopifnot(all(pool[k==reference&is.finite(median_w1),abs(median_w1)<1e-10]),
           all(pool[is.finite(p_success),p_success<=p_valid+1e-10]))
 list(curves=pool,annual=annual,trait_pool=totals,site_results=r)
}
# Low trait diversity can make W1 artificially reassuring. Describe the
# full nominal reference, not a resampled 6-unit subset of 10.
s3_reference_diagnostic<-function(records,meta){
 r<-records[,.(n_individuals=sum(count),n_matched=sum(count[is.finite(trait)&trait>0]),n_species=uniqueN(taxon,na.rm=TRUE),n_levels=uniqueN(trait[is.finite(trait)&trait>0])),by=.(group,site,method)]
 m<-merge(meta,r,by=c("group","site","method"),all.x=TRUE)
 stopifnot(all(is.finite(m$n_levels)))
 m[,.(n_sites=.N,median_individuals=as.numeric(median(n_individuals)),median_matched=as.numeric(median(n_matched)),median_species=as.numeric(median(n_species)),median_distinct_traits=as.numeric(median(n_levels)),
       p_ref_no_trait=mean(n_levels==0),p_ref_single_trait=mean(n_levels==1),p_ref_lt2_traits=mean(n_levels<2),
       p_ref_ge20_matched=mean(n_matched>=20)),by=.(group,year,method,nominal)]
}
