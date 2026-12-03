# ALTI-TRAITS L2 | 06 | Inter-specific variation in BETSI traits | V3
# Run from repository root after 03/04. No new coding, matching or unit validation.
# Quantitative: original BETSI scalars, median of distinct values per species.
# Categorical: existing BETSI affinity scores; normalize profiles to unit sum.
# When several sources exist: average normalized source profiles equally.
# Unlisted modalities in a recorded profile are treated as zero affinity;
# absence of an entire profile is missing, never zero. No raw text analysis.
library(dplyr); library(tidyr); library(ggplot2)
local({
message('START 06 | V3')
tab <- 'L2_FunctionalTraits/outputs/tables'; fig <- 'L2_FunctionalTraits/outputs/figures'; out <- 'data/processed/ALTI_TRAITS'
for(p in c(tab,fig,out)) dir.create(p,recursive=TRUE,showWarnings=FALSE)
write <- function(x,n) { f <- file.path(tab,paste0('ALTI_TRAITS_',n,'.csv')); utils::write.csv(x,f,row.names=FALSE,na='',fileEncoding='UTF-8'); stopifnot(file.exists(f),file.info(f)$size>0); message('Written: ',f) }
filled <- function(x) !is.na(x)&nzchar(trimws(as.character(x)))
num <- function(x) suppressWarnings(as.numeric(sub(',','.',trimws(as.character(x)),fixed=TRUE)))
m <- readRDS('data/processed/BETSI_TAXREF/BETSI_TAXREF.rds')
b <- readRDS('data/raw/BETSI/BETSI_snapshot_2026-12-02.rds')
sp <- m$species |> transmute(CD_REF=as.character(CD_REF),group)
lk <- m$links |> transmute(CD_REF=as.character(CD_REF),taxon_id=as.character(taxon_id)) |> distinct()
stopifnot(!anyDuplicated(sp$CD_REF),!anyDuplicated(lk$taxon_id))
v <- tibble::as_tibble(b$values,.name_repair='unique') |> filter(tolower(rank)=='species',filled(trait_name),filled(raw_trait_value)|filled(trait_coded_value))
# Determine encoding from the entire frozen database, not from local coverage.
# Uncoded non-scalar records are reported, not recoded or interpreted.
types <- v |> group_by(trait_name) |> summarise(coded=any(filled(trait_coded_value)),scalar=any(is.finite(num(raw_trait_value))),.groups='drop') |> mutate(type=case_when(coded~'Categorical',scalar~'Quantitative',TRUE~'Other uncoded'))
rows <- v |> mutate(taxon_id=as.character(taxon_id)) |> inner_join(lk,by='taxon_id') |> inner_join(sp,by='CD_REF') |> left_join(types,by='trait_name')
obs <- rows |> distinct(CD_REF,trait_name); expected <- m$species_traits |> transmute(CD_REF=as.character(CD_REF),trait_name) |> distinct()
stopifnot(nrow(anti_join(obs,expected,by=c('CD_REF','trait_name')))==0,nrow(anti_join(expected,obs,by=c('CD_REF','trait_name')))==0)
# Numeric values are already harmonized in BETSI; keep attributes separate.
q <- rows |> filter(type=='Quantitative') |> transmute(group,CD_REF,trait_name,attribute=if_else(filled(attribute_trait),as.character(attribute_trait),'(none)'),value=num(raw_trait_value))
q_audit <- q |> group_by(group,trait_name,attribute) |> summarise(n_recorded=n_distinct(CD_REF),n_scalar=n_distinct(CD_REF[is.finite(value)]),.groups='drop')
qsp <- q |> filter(is.finite(value)) |> distinct() |> group_by(group,CD_REF,trait_name,attribute) |> summarise(value=median(value),n_values=n(),within_range=diff(range(value)),.groups='drop')
qstats <- qsp |> group_by(group,trait_name,attribute) |> summarise(n_species=n(),n_distinct=n_distinct(value),median=median(value),q25=quantile(value,.25),q75=quantile(value,.75),min=min(value),max=max(value),sd=if(n()>1) sd(value) else NA_real_,.groups='drop')
# Existing fuzzy scores are not new categories. Source-balanced profiles:
# one mean of distinct scores per modality/source; normalize then average.
c0 <- rows |> filter(type=='Categorical',filled(attribute_trait),filled(trait_coded_value)) |> transmute(group,CD_REF,trait_name,modality=as.character(attribute_trait),source=if_else(filled(source_name),as.character(source_name),'(unknown source)'),score=num(trait_coded_value))
if(any(!is.finite(c0$score)|c0$score<0)) stop('Invalid BETSI affinity score; inspect coded rows.')
c1 <- c0 |> distinct() |> group_by(group,CD_REF,trait_name,source,modality) |> summarise(score=mean(score),.groups='drop') |> group_by(group,CD_REF,trait_name,source) |> mutate(total=sum(score)) |> ungroup()
zero <- c1 |> filter(total==0) |> distinct(group,CD_REF,trait_name,source)
c1 <- c1 |> filter(total>0) |> mutate(affinity=score/total)
ns <- c1 |> distinct(group,CD_REF,trait_name,source) |> count(group,CD_REF,trait_name,name='n_sources')
# Sum across sources then divide by ALL sources, including unlisted modalities.
csp <- c1 |> group_by(group,CD_REF,trait_name,modality) |> summarise(affinity=sum(affinity),.groups='drop') |> left_join(ns,by=c('group','CD_REF','trait_name')) |> mutate(affinity=affinity/n_sources)
stopifnot(all(abs((csp |> group_by(group,CD_REF,trait_name) |> summarise(s=sum(affinity),.groups='drop'))$s-1)<1e-8))
# Total variation distance between normalized profiles (0 identical, 1 disjoint).
# Mean pairwise TV is calculated directly, without a large distance matrix.
mean_tv <- function(z) { w <- tidyr::pivot_wider(z, id_cols=CD_REF,names_from=modality,values_from=affinity,values_fill=0); if(nrow(w)<2) return(NA_real_); a <- as.matrix(w[,-1,drop=FALSE]); n <- nrow(a); sum(apply(a,2,function(x) sum((2*seq_len(n)-n-1)*sort(x))))/(n*(n-1)) }
cstats <- csp |> group_by(group,trait_name) |> group_modify(~tibble::tibble(n_species=n_distinct(.x$CD_REF),n_modalities=n_distinct(.x$modality[.x$affinity>0]),mean_pairwise_TV=mean_tv(.x))) |> ungroup()
modal <- csp |> group_by(group,trait_name,modality) |> summarise(sum_affinity=sum(affinity),.groups='drop') |> left_join(select(cstats,group,trait_name,n_species),by=c('group','trait_name')) |> mutate(mean_affinity=sum_affinity/n_species)
coverage <- readr::read_csv(file.path(tab,'ALTI_TRAITS_trait_coverage.csv'),show_col_types=FALSE) |> select(group,trait_name,n_FR,n_species,pct_FR,inherited)
cs <- coverage |> left_join(types,by='trait_name') |> left_join(rename(cstats,n_usable=n_species),by=c('group','trait_name')) |> filter(type=='Categorical') |> mutate(n_usable=coalesce(n_usable,0L),pct_usable=100*n_usable/n_FR)
write(types,'trait_encoding'); write(q_audit,'numeric_parse_audit'); write(qstats,'numeric_variability'); write(cs,'categorical_variability'); write(modal,'categorical_modalities'); write(zero,'zero_affinity_sources')
# Targeted figures, no cross-unit comparison of numeric dispersion.
focus <- c('Body_shape','Ecomorphosis','Wing_development','Motion_strategies','Diet','Foraging','Microhabitat','Humidity_preference','Reproduction_type','Overwintering_life_cycle_stadium','Integument','Mouthpart_type','Respiratory_organ_type')
p <- cs |> filter(trait_name %in% focus) |> mutate(tv=if_else(n_usable>=5,mean_pairwise_TV,NA_real_),lab=if_else(is.na(tv),'',sprintf('%.2f',tv))) |> ggplot(aes(group,trait_name,fill=tv))+geom_tile(colour='white')+geom_text(aes(label=lab,colour=tv>.55),size=3,na.rm=TRUE)+scale_colour_manual(values=c('TRUE'='white','FALSE'='#263632'),guide='none')+scale_fill_gradient(low='#edf5f2',high='#155b52',limits=c(0,1),na.value='#dddddd',name='Mean pairwise TV')+labs(title='Inter-specific differentiation of coded traits',subtitle='Existing BETSI fuzzy profiles; within-group comparison',x=NULL,y=NULL,caption='Grey: fewer than five usable species. 0 = identical profiles; 1 = disjoint profiles.')+theme_minimal(base_size=11)+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=45,hjust=1),legend.position='bottom',plot.title=element_text(face='bold'))
p2 <- qsp |> filter(trait_name=='Body_length',attribute=='(none)',value>0) |> ggplot(aes(group,value))+geom_boxplot(fill='#397F76',alpha=.65,outlier.size=.6)+scale_y_log10()+coord_flip()+labs(title='Inter-specific variation in body length',x=NULL,y='Body length (BETSI units; log scale)',caption='One median of distinct recorded values per species and attribute.')+theme_minimal(base_size=11)
for(ext in c('pdf','png')) {ggsave(file.path(fig,paste0('ALTI_TRAITS_fig11_categorical_variability.',ext)),p,width=11,height=7,dpi=300,bg='white');ggsave(file.path(fig,paste0('ALTI_TRAITS_fig11b_body_length.',ext)),p2,width=9,height=5,dpi=300,bg='white')}
f <- file.path(out,'ALTI_TRAITS_informativeness.rds'); saveRDS(list(species=sp,types=types,numeric_species=qsp,categorical_species=csp,numeric_stats=qstats,categorical_stats=cs,modalities=modal),f);stopifnot(file.exists(f),file.info(f)$size>0)
message('Completed 06 | V3: ',nrow(qsp),' numeric species-attribute profiles; ',nrow(ns |> distinct(group,CD_REF,trait_name)),' categorical species profiles.')
})
