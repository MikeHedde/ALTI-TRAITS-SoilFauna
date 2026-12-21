# Confirmed #Vers2022 quantitative protocol: six 25 x 25 cm monoliths
# at every quantitative station; qualitative stations separate, never merged.
# An absent label is zero for a stream ONLY if all its positive records are
# allocated to valid units; otherwise the station is ineligible for spatial
# resampling of that stream. No unreported station can be manufactured.
prepare_worm_units <- function(raw, individual, key, num){
 q <- copy(raw[methode=="quantitatif"&!is.na(id_station)&trimws(as.character(id_station))!=""])
 m <- copy(individual[methode=="quantitatif"&!is.na(id_station)&trimws(as.character(id_station))!=""&
             etat=="entier"&stade %chin% c("adulte","subadulte")])
 q[, `:=`(site=as.character(id_station),unit=as.integer(replicat),taxon=key(taxon),count=num(abondance))]
 m[, `:=`(site=as.character(id_station),unit=as.integer(replicat),taxon=key(taxon),mass=num(biomasse))]
 q[!unit%in%1:6,unit:=NA_integer_]; m[!unit%in%1:6,unit:=NA_integer_]
 # Cocoons are not individuals. Indeterminate stage is included in whole-count
 # population, but excluded from individual adult/subadult mass analysis.
 all_counts <- q[etat=="entier"&(is.na(stade)|stade!="cocon")&is.finite(count)&count>0,
                 .(site,unit,taxon,stade,count)]
 adults <- all_counts[stade %chin% c("adulte","subadulte")]
 m <- m[is.finite(mass)&mass>0&!is.na(id_indiv)&id_indiv!=""]
 stopifnot(!anyDuplicated(m[,.(site,id_indiv)]),all(m$site%in%q$site))
 mass <- m[,.(site,unit,taxon,stade,mass,id_indiv)]
 # A station with positive unallocated abundance or masses cannot be interpreted
 # as a set of six fully allocated units. Retain all records for site-level sums
 # and trait references; no random allocation of missing replicate labels.
 registry <- q[,.(represented_labels=uniqueN(unit,na.rm=TRUE)),by=site]
 ac <- all_counts[,.(n_all=sum(count),unallocated_all=sum(count[is.na(unit)])),by=site]
 ad <- adults[,.(n_adult=sum(count),unallocated_adult=sum(count[is.na(unit)])),by=site]
 ma <- mass[,.(n_mass=.N,unallocated_mass=sum(is.na(unit))),by=site]
 registry <- Reduce(function(a,b)merge(a,b,by="site",all.x=TRUE),list(registry,ac,ad,ma))
 for(n in c("n_all","unallocated_all","n_adult","unallocated_adult","n_mass","unallocated_mass"))
   set(registry,which(is.na(registry[[n]])),n,0)
 registry[, `:=`(eligible_all_count=unallocated_all==0,
                 eligible_adult_count=unallocated_adult==0,
                 eligible_mass=unallocated_mass==0)]
 registry[,eligible_joint:=eligible_adult_count&eligible_mass]
 # Positive adult mass rows supply explicit evidence of individuals. If the
 # adult count stream contains fewer individuals than measured, do not infer
 # zero count from absence of a count row. Flag contradictions, never "repair"
 # the counts with masses (which would risk double counting).
 compare <- function(counts){
   a <- counts[!is.na(unit),.(counted=sum(count)),by=.(site,unit)]
   b <- mass[!is.na(unit),.(measured=.N),by=.(site,unit)]
   x <- merge(a,b,by=c("site","unit"),all=TRUE)
   x[is.na(counted),counted:=0];x[is.na(measured),measured:=0]
   x[,.(contradictory_units=sum(measured>counted),zero_count_with_mass=sum(counted==0&measured>0)),by=site]
 }
 a <- compare(adults); b <- compare(all_counts)
 registry[a,on="site",`:=`(adult_contradictory_units=i.contradictory_units,adult_zero_with_mass=i.zero_count_with_mass)]
 registry[b,on="site",`:=`(all_contradictory_units=i.contradictory_units,all_zero_with_mass=i.zero_count_with_mass)]
 for(n in c("adult_contradictory_units","adult_zero_with_mass","all_contradictory_units","all_zero_with_mass"))
   set(registry,which(is.na(registry[[n]])),n,0)
 registry[, `:=`(eligible_adult_count_curve=eligible_adult_count&adult_contradictory_units==0,
                 eligible_all_count_curve=eligible_all_count&all_contradictory_units==0)]
 # Both adult count and mass streams must have complete allocation for shared
 # L3 spatial curves; the extension permits different eligible pools by stream.
 # Count rows and mass rows must not be summed as duplicate individuals.
 records <- rbindlist(list(adults[,.(site,unit,taxon,count,mass=NA_real_)],
                           mass[,.(site,unit,taxon,count=NA_real_,mass)]))
 records[, `:=`(cohort="Earthworms",year=NA_integer_)]
 units <- CJ(site=registry[eligible_joint==TRUE,site],unit=1:6)
 units[, `:=`(cohort="Earthworms",year=NA_integer_)]
 list(registry=registry,records=records,units=units,all_counts=all_counts,adult_counts=adults,mass=mass)
}
