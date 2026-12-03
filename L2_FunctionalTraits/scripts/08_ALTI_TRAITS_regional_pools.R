# ALTI-TRAITS L2 | 07 | Regional species pools | V1
# Reuse L1 GBIF download archives and department polygons. No new extraction.
# Observed in region versus not documented there, NOT presence versus absence.
# Species equally weighted, no occurrence abundance weighting.
library(dplyr); library(tidyr); library(sf); library(data.table); library(ggplot2)
local({
message('START 07 | V1')
tab <- 'L2_FunctionalTraits/outputs/tables'; fig <- 'L2_FunctionalTraits/outputs/figures'; out <- 'data/processed/ALTI_TRAITS'
for(p in c(tab,fig,out)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
write <- function(x,n) {f<-file.path(tab,paste0('ALTI_TRAITS_',n,'.csv'));utils::write.csv(x,f,row.names=FALSE,na='',fileEncoding='UTF-8');stopifnot(file.exists(f),file.info(f)$size>0);message('Written: ',f)}
a <- readRDS('L1_FaunalData/outputs/tables/audit.rds'); tr <- readRDS('data/processed/TAXREF/TAXREF_FR.rds'); v <- readRDS(file.path(out,'ALTI_TRAITS_informativeness.rds'))
sp <- tr$species |> transmute(CD_REF=as.character(CD_REF),group,accepted_name=LB_NOM)
key <- function(x) tolower(trimws(gsub('[[:space:]]+',' ',as.character(x))))
lookup <- tr$synonyms |> transmute(group,CD_REF=as.character(CD_REF),name_key=key(LB_NOM)) |> distinct()
# Reject ambiguities across the entire selected TAXREF pool.
lookup <- lookup |> group_by(name_key) |> filter(n_distinct(CD_REF)==1) |> ungroup()
common <- c('Crassiclitellata','Carabidae','Araneae','Collembola','Diplopoda')
stopifnot(all(common %in% a$trace$Taxon),all(common %in% sp$group))
dep <- sf::st_read('data/processed/L1_GBIF_cache/departements.geojson',quiet=TRUE) |> sf::st_make_valid() |> sf::st_transform(2154) |> select(code) |> filter(code %in% c(sprintf('%02d',1:95),'2A','2B'))
stopifnot(all(c(a$dep_MC,a$dep_Alpes)%in%dep$code))
flags <- 'ZERO_COORDINATE|COORDINATE_OUT_OF_RANGE|COORDINATE_INVALID|COUNTRY_COORDINATE_MISMATCH'
# GBIF SIMPLE_CSV species column is the interpreted species name (not verbatim).
# If archives have been moved, set raw_dir below; never silently download again.
raw_dir <- 'data/raw/GBIF'
get_pool <- function(g) {
 k <- unique(as.character(a$trace$Key[a$trace$Taxon==g]));stopifnot(length(k)==1)
 z <- list.files(raw_dir,pattern='[.]zip$',recursive=TRUE,full.names=TRUE);z <- z[grepl(k,basename(z),fixed=TRUE)]
 if(length(z)!=1) stop('Expected one cached GBIF archive for ',g,' / ',k,'; found ',length(z))
 f <- unzip(z,list=TRUE)$Name; f <- f[grepl('[.](csv|tsv|txt)$',f,ignore.case=TRUE)];if(length(f)!=1)stop('Cannot identify SIMPLE_CSV in ',z)
 tmp <- tempfile();dir.create(tmp);on.exit(unlink(tmp,recursive=TRUE));unzip(z,files=f,exdir=tmp)
 x <- data.table::fread(file.path(tmp,f),sep='\t',quote='',select=c('gbifID','speciesKey','species','occurrenceStatus','decimalLongitude','decimalLatitude','issue'),colClasses=list(character=c('gbifID','speciesKey','species','occurrenceStatus','issue')),showProgress=FALSE) |> tibble::as_tibble()
 x <- x |> distinct(gbifID,.keep_all=TRUE) |> filter(toupper(occurrenceStatus)%in%c('PRESENT','DETECTED'),!is.na(speciesKey),nzchar(speciesKey),!is.na(species),nzchar(species),is.finite(decimalLongitude),is.finite(decimalLatitude),between(decimalLongitude,-7,11),between(decimalLatitude,40,53),!grepl(flags,coalesce(issue,'')))
 if(!nrow(x)) stop('No eligible georeferenced detections for ',g)
 # Match each unique coordinate only once, preserving L1 spatial rules.
 xy <- x |> distinct(decimalLongitude,decimalLatitude); pts <- sf::st_as_sf(xy,coords=c('decimalLongitude','decimalLatitude'),crs=4326) |> sf::st_transform(2154); h <- sf::st_intersects(pts,dep);xy$code<-vapply(h,function(i) if(length(i)==1) as.character(dep$code[i]) else NA_character_,character(1))
 p <- x |> inner_join(xy,by=c('decimalLongitude','decimalLatitude')) |> filter(!is.na(code)) |> transmute(group=g,speciesKey,species,name_key=key(species),MC=code%in%a$dep_MC,Alpes=code%in%a$dep_Alpes) |> group_by(group,speciesKey,species,name_key) |> summarise(MC=any(MC),Alpes=any(Alpes),.groups='drop') |> left_join(lookup,by=c('group','name_key'))
 message(g,': ',n_distinct(p$speciesKey),' GBIF species keys; ',n_distinct(p$CD_REF,na.rm=TRUE),' TAXREF species');p
}
occ <- bind_rows(lapply(common,get_pool)); write(occ,'regional_GBIF_name_audit')
# Retain a unique national species even if several GBIF keys resolve to it.
obs <- occ |> filter(!is.na(CD_REF)) |> group_by(group,CD_REF) |> summarise(MC=any(MC),Alpes=any(Alpes),FR_GBIF=TRUE,.groups='drop')
pools <- sp |> filter(group%in%common) |> left_join(obs,by=c('group','CD_REF')) |> mutate(across(c(MC,Alpes,FR_GBIF),~coalesce(.x,FALSE)))
long <- pools |> pivot_longer(c(MC,Alpes),names_to='region',values_to='observed') |> mutate(status=if_else(observed,'Documented','Not documented'))
write(long,'regional_species_pools'); write(long |> count(group,region,status,FR_GBIF),'regional_pool_summary')
# A priori targeted trait choices, not a scan of all 71 descriptors.
# Exclude altitude preferences to avoid circularity. Wing development only Carabidae.
focus <- c('Body_length','Wing_development','Motion_strategies','Diet','Foraging','Body_shape','Ecomorphosis','Microhabitat','Reproduction_type','Overwintering_life_cycle_stadium','Humidity_preference')
sel <- function(d) d |> filter(trait_name%in%focus,trait_name!='Wing_development'|group=='Carabidae')
# Primary national comparison; sensitivity restricts comparator to species
# documented somewhere in metropolitan France by the SAME GBIF audit.
ll <- bind_rows(mutate(long,comparison='National pool'),filter(long,FR_GBIF) |> mutate(comparison='GBIF documented pool'))
# Keep zero-coverage groups and traits in denominator tables.
den <- ll |> count(group,region,status,comparison,name='n_pool')
qs <- sel(v$numeric_species) |> inner_join(ll,by=c('group','CD_REF'),relationship='many-to-many')
cs <- sel(v$categorical_species) |> inner_join(ll,by=c('group','CD_REF'),relationship='many-to-many')
qn <- qs |> group_by(group,region,status,comparison,trait_name,attribute) |> summarise(n_usable=n_distinct(CD_REF),median=median(value),q25=quantile(value,.25),q75=quantile(value,.75),.groups='drop') |> left_join(den,by=c('group','region','status','comparison')) |> mutate(pct_usable=100*n_usable/n_pool)
cn <- cs |> distinct(group,region,status,comparison,trait_name,CD_REF) |> count(group,region,status,comparison,trait_name,name='n_usable') |> left_join(den,by=c('group','region','status','comparison')) |> mutate(pct_usable=100*n_usable/n_pool)
cm <- cs |> group_by(group,region,status,comparison,trait_name,modality) |> summarise(total=sum(affinity),.groups='drop') |> left_join(cn,by=c('group','region','status','comparison','trait_name')) |> mutate(mean_affinity=total/n_usable)
# Mean-profile TV effect, with zero padding for unlisted modalities; no test.
effect_c <- cm |> select(group,region,comparison,trait_name,modality,status,mean_affinity) |> pivot_wider(names_from=status,values_from=mean_affinity,values_fill=0)
if(!all(c('Documented','Not documented')%in%names(effect_c))) stop('Missing regional comparison category')
effect_c <- effect_c |> group_by(group,region,comparison,trait_name) |> summarise(TV=.5*sum(abs(Documented-`Not documented`)),.groups='drop') |> left_join(cn |> select(group,region,comparison,trait_name,status,n_usable) |> pivot_wider(names_from=status,values_from=n_usable,names_prefix='n_'),by=c('group','region','comparison','trait_name')) |> mutate(TV=if_else(!is.na(n_Documented)&!is.na(`n_Not documented`)&n_Documented>=10&`n_Not documented`>=10,TV,NA_real_))
# Numeric effect: median difference, same BETSI units, within attribute.
effect_q <- qn |> select(group,region,comparison,trait_name,attribute,status,n_usable,median) |> pivot_wider(names_from=status,values_from=c(n_usable,median)) |> mutate(median_difference=if_else(n_usable_Documented>=10&`n_usable_Not documented`>=10,median_Documented-`median_Not documented`,NA_real_))
# Full availability grid: distinguish zero usable values from uncomputed effects.
usable <- bind_rows(qs |> distinct(group,region,status,comparison,trait_name,CD_REF),cs |> distinct(group,region,status,comparison,trait_name,CD_REF)) |> distinct() |> count(group,region,status,comparison,trait_name,name='n_usable')
full_cov <- tidyr::crossing(den,trait_name=focus) |> filter(trait_name!='Wing_development'|group=='Carabidae') |> left_join(usable,by=c('group','region','status','comparison','trait_name')) |> mutate(n_usable=coalesce(n_usable,0L),pct_usable=100*n_usable/n_pool)
write(full_cov,'regional_trait_coverage');write(qn,'regional_numeric_summary');write(cn,'regional_categorical_coverage');write(cm,'regional_fuzzy_modalities');write(effect_c,'regional_categorical_effects');write(effect_q,'regional_numeric_effects')
# Plots restricted to cells with >=10 usable species per comparison arm.
qplot <- qs |> filter(comparison=='National pool',trait_name=='Body_length',attribute=='(none)',value>0) |> group_by(group,region,attribute) |> filter(n_distinct(status)==2,all(table(status)>=10)) |> ungroup()
p <- ggplot(qplot,aes(status,value,fill=status))+geom_boxplot(outlier.size=.5)+scale_y_log10()+facet_grid(group~region)+scale_fill_manual(values=c('Documented'='#397F76','Not documented'='#D49B48'))+labs(title='Body length in regional documented species pools',x=NULL,y='Body length (BETSI units; log scale)',caption='Regional records are not evidence of absence elsewhere. Unweighted species values.')+theme_minimal(base_size=10)+theme(legend.position='none',axis.text.x=element_text(angle=15,hjust=1))
p2 <- effect_c |> filter(comparison=='National pool') |> ggplot(aes(trait_name,group,fill=TV))+geom_tile(colour='white')+facet_wrap(~region)+scale_fill_gradient(low='#edf5f2',high='#155b52',limits=c(0,1),na.value='#dddddd')+labs(title='Regional differences in mean fuzzy trait profiles',x=NULL,y=NULL,caption='Mean-profile total variation distance. Grey: fewer than 10 usable species in either arm.')+theme_minimal(base_size=10)+theme(axis.text.x=element_text(angle=55,hjust=1),panel.grid=element_blank(),legend.position='bottom')
for(ext in c('pdf','png')) {if(nrow(qplot))ggsave(file.path(fig,paste0('ALTI_TRAITS_fig12_regional_body_length.',ext)),p,width=9,height=10,dpi=300,bg='white');ggsave(file.path(fig,paste0('ALTI_TRAITS_fig13_regional_fuzzy_effects.',ext)),p2,width=12,height=6,dpi=300,bg='white')}
saveRDS(list(pools=pools,gbif_audit=occ,numeric=qn,categorical=cn,modalities=cm,numeric_effects=effect_q,categorical_effects=effect_c),file.path(out,'ALTI_TRAITS_regional_pools.rds'))
message('Completed 07 | V1')
})
