# ALTI-TRAITS / Soil fauna - L2 national functional coverage figures
# Run from repository root after 04_ALTI_TRAITS_coverage.R.
# Inputs: CSV audit tables; no API call or matching performed.
# All proportions refer to the national group pool, including unmatched species.
# Zero coverage is NOT evidence of biological non-applicability.
# V2: corrected heatmap labels; combined endemic-status figure; full panels retained.
# Requires ggplot2, dplyr, tidyr, readr, stringr, scales, patchwork.

library(ggplot2)
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(scales)

indir <- 'L2_FunctionalTraits/outputs/tables'
outdir <- 'L2_FunctionalTraits/outputs/figures'
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
read_tab <- function(x) read_csv(file.path(indir, paste0('ALTI_TRAITS_', x, '.csv')), show_col_types = FALSE)
s <- read_tab('summary'); tc <- read_tab('trait_coverage'); r <- read_tab('richness_curve')
e <- read_tab('endemism'); b <- read_tab('bundles'); u <- read_tab('uncertainty')
qc <- read_tab('coverage_QC')
stopifnot(all(qc$pass), nrow(s)==10, nrow(tc)==710, sum(s$n_FR)==4884)
groups <- c('Acari','Collembola','Enchytraeidae','Crassiclitellata','Carabidae','Araneae','Oniscidea','Diplopoda','Chilopoda','Formicidae')
stopifnot(setequal(s$group, groups))
labels_group <- setNames(paste0(groups, ' (n = ', s$n_FR[match(groups,s$group)], ')'), groups)
group_factor <- function(x) factor(x, levels=rev(groups))
col_other <- '#397F76'; col_inherited <- '#D49B48'; col_matched <- '#A3B8C6'; col_missing <- '#DEDEDE'
source_note <- 'Source: BETSI API snapshot, 2026-12-02; TAXREF national pool (L2).'
pretty_trait <- function(x) str_replace_all(x, '_', ' ')
base <- theme_minimal(base_size=11) + theme(panel.grid.minor=element_blank(), panel.grid.major.y=element_blank(), plot.title=element_text(face='bold',size=14), plot.subtitle=element_text(size=10), plot.caption=element_text(hjust=0,size=8,colour='grey40'), legend.position='bottom', legend.title=element_blank(), strip.text=element_text(face='bold'), plot.margin=margin(10,12,10,10))
pct_axis <- function(...) scale_x_continuous(limits=c(0,100), breaks=seq(0,100,25), labels=label_number(suffix='%'), expand=expansion(mult=c(0,0)), ...)
save_fig <- function(p, name, w, h) {
  ggsave(file.path(outdir,paste0(name,'.pdf')),p,width=w,height=h,device=grDevices::pdf,bg='white')
  ggsave(file.path(outdir,paste0(name,'.png')),p,width=w,height=h,dpi=300,bg='white')
}

# Fig. 6: mutually exclusive coverage states, with unresolved and no candidate separated.
states <- c('Other traits available','Inherited traits only','Matched, no trait','Unresolved match','No candidate')
s6 <- s %>% transmute(group=group_factor(group), n_FR, `Other traits available`=n_documented_other, `Inherited traits only`=n_inherited_only, `Matched, no trait`=n_matched-n_documented, `Unresolved match`=n_review, `No candidate`=n_no_candidate) %>% pivot_longer(-c(group,n_FR),names_to='state',values_to='n') %>% mutate(state=factor(state,levels=states),pct=100*n/n_FR)
stopifnot(all(s6 %>% group_by(group) %>% summarise(ok=sum(n)==first(n_FR)) %>% pull(ok)))
p6 <- ggplot(s6,aes(pct,group,fill=state))+geom_col(width=.72,position=position_stack(reverse=TRUE))+pct_axis()+scale_y_discrete(labels=labels_group)+scale_fill_manual(values=setNames(c(col_other,col_inherited,col_matched,'#A28CAB',col_missing),states))+labs(title='Taxonomic and functional coverage',subtitle='Ten soil-faunal groups in metropolitan France',x='Share of national species pool',y=NULL,caption=source_note)+base+guides(fill=guide_legend(nrow=2,byrow=TRUE))
save_fig(p6,'ALTI_TRAITS_fig06_coverage',9,5.5)

# Fig. 7: full descriptor matrix, ordered by the actual T-SITA paths.
# The explicit zero colour is distinct from low positive coverage.
cat_order <- c('Morphology','Physiology','Phenology','Behaviour','Ecological preference','Other')
trait_order <- tc %>% distinct(trait_name,path,inherited) %>% mutate(category=case_when(str_starts(path,'Ecological_preference')~'Ecological preference',str_starts(path,'Trait > ')~word(path,2,sep=fixed(' > ')),TRUE~'Other'),category=if_else(category %in% cat_order,category,'Other'),category=factor(category,levels=cat_order),display=paste0(pretty_trait(trait_name),if_else(inherited,' *',''))) %>% arrange(category,path,trait_name)
heat <- tc %>% select(group,trait_name,n_species,pct_FR) %>% left_join(trait_order,by='trait_name') %>% mutate(group=factor(group,levels=groups),display=factor(display,levels=rev(trait_order$display)),positive=if_else(n_species>0,pct_FR,NA_real_))
heat_plot <- function(d, title, subtitle, annotate=FALSE) {
 p <- ggplot(d,aes(group,display,fill=positive))+geom_tile(colour='white',linewidth=.25)+facet_grid(category~.,scales='free_y',space='free_y',switch='y')+scale_fill_gradientn(colours=c('#E8F3EF','#9ACCC1','#397F76','#124B43'),values=c(0,.25,.65,1),limits=c(0,100),breaks=c(0,25,50,75,100),labels=label_number(suffix='%'),na.value='#DADADA',name='Coverage')+scale_x_discrete(position='bottom')+labs(title=title,subtitle=subtitle,x=NULL,y=NULL,caption=paste(source_note,'\nGrey: no validated record; applicability not assessed. * Inherited descriptor.'))+base+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=45,hjust=1,vjust=1,size=9),axis.text.y=element_text(size=8),strip.placement='outside',strip.text.y.left=element_text(angle=0,size=9),panel.spacing.y=unit(2,'mm'))
 if(annotate) p <- p+geom_text(aes(label=if_else(n_species==0,'–',if_else(pct_FR<1,'<1',as.character(round(pct_FR)))),colour=pct_FR>=50),size=2.7)+scale_colour_manual(values=c('FALSE'='#263632','TRUE'='white'),guide='none')
 p
}
p7 <- heat_plot(heat,'Availability of BETSI descriptors','All 71 descriptors, ordered by semantic category')
save_fig(p7,'ALTI_TRAITS_fig07_trait_coverage',11,17)
# Focused companion: exploratory subset, not a validated priority list.
focus <- c('Body_length','Body_width','Body_diameter','Body_shape','Fresh_body_weight','Dry_body_weight','Integument','Mouthpart_type','Respiratory_organ_type','Motion_strategies','Wing_development','Diet','Foraging','Reproduction_type','Habitat','Microhabitat','Humidity_preference','Altitudinal_distribution','Altitudinal_zone_preference','Soil_texture','Carbon','Nitrogen','Cn_ratio')
p7b <- heat_plot(filter(heat,trait_name %in% focus),'Availability of selected descriptors','Exploratory subset relevant to Alti-Traits',TRUE)
save_fig(p7b,'ALTI_TRAITS_fig07b_selected_descriptors',11,9)

# Fig. 8: empirical survival curves, same denominator including zero-trait species.
p8 <- r %>% mutate(group=factor(group,levels=groups),scope=factor(scope,levels=c('n_all','n_other'),labels=c('All descriptors','Excluding inherited descriptors'))) %>% ggplot(aes(k,pct_at_least,colour=scope,linetype=scope))+geom_step(direction='hv',linewidth=.85)+facet_wrap(~group,ncol=5)+scale_colour_manual(values=c(col_other,col_inherited))+scale_linetype_manual(values=c('solid','22'))+scale_y_continuous(limits=c(0,100),breaks=c(0,50,100),labels=label_number(suffix='%'))+scale_x_continuous(breaks=c(0,5,10,20,30))+labs(title='Richness in functional information',subtitle='Species without validated information are included',x='Minimum number of documented descriptors (k)',y='Species with at least k descriptors',caption=source_note)+base+theme(panel.grid.major.y=element_line(colour='grey90'))
save_fig(p8,'ALTI_TRAITS_fig08_richness',12,6)
save_fig(p8 + coord_cartesian(xlim=c(0,20)) + labs(subtitle='All species included; display restricted to k <= 20'), 'ALTI_TRAITS_fig08b_richness_zoom',12,6)

# Fig. 9: endemic status comparison; no inference of causal effect.
# Sample sizes in strip labels; omit groups without both statuses from comparison.
e9 <- e %>% group_by(group) %>% filter(n_distinct(endemic)==2) %>% ungroup() %>% mutate(status=if_else(endemic,'Endemic (E)','Other statuses'), group=factor(group,levels=groups))
e9lab <- e9 %>% group_by(group) %>% summarise(label=paste0(first(as.character(group)),'\nE: ',n_FR[endemic],'; other: ',n_FR[!endemic]),.groups='drop')
e9 <- left_join(e9,e9lab,by='group') %>% mutate(label=factor(label,levels=e9lab$label))
p9 <- e9 %>% select(label,status,pct_documented,pct_documented_other) %>% pivot_longer(starts_with('pct_'),names_to='metric',values_to='pct') %>% mutate(metric=factor(metric,levels=c('pct_documented','pct_documented_other'),labels=c('Any descriptor','Excluding inherited'))) %>% ggplot(aes(metric,pct,colour=status,shape=status))+geom_point(size=2.8,position=position_dodge(width=.45))+facet_wrap(~label,ncol=5)+scale_colour_manual(values=c('Endemic (E)'=col_inherited,'Other statuses'=col_other))+scale_y_continuous(limits=c(0,100),breaks=c(0,50,100),labels=label_number(suffix='%'))+labs(title='Functional coverage by endemic status',subtitle='Within-group descriptive comparison; small endemic samples require caution',x=NULL,y='Share of species documented',caption=paste(source_note,'\nEnchytraeidae omitted: no endemic species in the selected pool.'))+base+theme(axis.text.x=element_text(angle=35,hjust=1,size=8),panel.grid.major.y=element_line(colour='grey90'))
save_fig(p9,'ALTI_TRAITS_figS02_endemism_all_groups',12,6)
# Fig. 9b: depth of information, not merely presence of one descriptor.
p9b <- ggplot(e9,aes(status,mean_other,colour=status))+geom_point(size=3)+facet_wrap(~label,ncol=5)+scale_colour_manual(values=c('Endemic (E)'=col_inherited,'Other statuses'=col_other))+labs(title='Depth of functional information by endemic status',subtitle='Mean number of descriptors excluding the three inherited descriptors',x=NULL,y='Mean number of descriptors per species',caption=paste(source_note,'\nAll species included, including zero information; descriptive comparison.'))+base+theme(axis.text.x=element_text(angle=30,hjust=1,size=8),panel.grid.major.y=element_line(colour='grey90'))
save_fig(p9b,'ALTI_TRAITS_figS03_endemism_richness_all_groups',12,6)


# Main Fig. 9: descriptive comparison; keep full results in supplementary figures.
# The threshold is for display only, not a significance or sample-size test.
min_endemic_display <- 15L
ed <- e9 |> group_by(group) |> filter(sum(n_FR[endemic]) >= min_endemic_display,
                                     sum(n_documented_other)>0) |> ungroup()
stopifnot(nrow(ed)>0)
ed_labels <- ed |> group_by(group) |> summarise(label=paste0(as.character(first(group)),
    " (E: ", n_FR[endemic], "; other: ", n_FR[!endemic], ")"), .groups='drop')
ed <- ed |> mutate(group=group_factor(as.character(group)))
ed_labels <- setNames(ed_labels$label,as.character(ed_labels$group))
make_endemic_panel <- function(metric, title, xlab, percent=FALSE) {
  dd <- ed |> transmute(group,status,value=.data[[metric]])
  seg <- dd |> group_by(group) |> summarise(lo=min(value),hi=max(value),.groups='drop')
  p <- ggplot(dd,aes(x=value,y=group,colour=status,shape=status)) +
    geom_segment(data=seg,aes(x=lo,xend=hi,y=group,yend=group),inherit.aes=FALSE,colour='grey65',linewidth=.8) +
    geom_point(size=3,position=position_dodge(width=.20)) +
    scale_y_discrete(labels=ed_labels) +
    scale_colour_manual(values=c('Endemic (E)'=col_inherited,'Other statuses'=col_other)) +
    scale_shape_manual(values=c('Endemic (E)'=16,'Other statuses'=17)) +
    labs(title=title,x=xlab,y=NULL) + base
  if(percent) p <- p + scale_x_continuous(limits=c(0,100),breaks=seq(0,100,25),labels=label_number(suffix='%'),expand=expansion(mult=.04))
  else p <- p + scale_x_continuous(limits=c(0,NA),expand=expansion(mult=c(.03,.08)))
  p
}
pa <- make_endemic_panel('pct_documented_other','A | Functional coverage','Species documented (%)',TRUE)
pb <- make_endemic_panel('mean_other','B | Depth of information','Mean descriptors per species')
if (!requireNamespace('patchwork',quietly=TRUE)) stop('Install patchwork to assemble Fig. 9: install.packages("patchwork")')
p9main <- patchwork::wrap_plots(pa,pb,ncol=1,guides='collect') +
  patchwork::plot_annotation(title='Functional knowledge and endemic status',
   subtitle='Excluding the three inherited descriptors; all species included',
   caption=paste(source_note,'\nDisplay: groups with >= 15 endemic species and some non-inherited information. Descriptive comparison.'),
   theme=theme(plot.title=element_text(face='bold',size=15),plot.caption=element_text(hjust=0,size=8)))
p9main <- p9main & theme(legend.position='bottom')
save_fig(p9main,'ALTI_TRAITS_fig09_endemism_combined',10,7.5)

# Fig. 10: joint availability of exploratory bundles (not final trait selection).
bundle_labels <- c(body_length_diet='Length + diet',body_length_diet_humidity='Length + diet + humidity',body_length_diet_microhabitat='Length + diet + microhabitat',body_length_diet_motion='Length + diet + motion')
b10 <- b %>% mutate(group=group_factor(group),bundle=factor(bundle,levels=names(bundle_labels)),positive=if_else(n_all>0,pct_all,NA_real_))
p10 <- ggplot(b10,aes(bundle,group,fill=positive))+geom_tile(colour='white',linewidth=.7)+geom_text(aes(label=if_else(n_all==0,'0',if_else(pct_all<1,'<1',paste0(round(pct_all),'%'))),colour=pct_all>=50),size=3.5)+scale_colour_manual(values=c('FALSE'='#263632','TRUE'='white'),guide='none')+scale_fill_gradientn(colours=c('#E8F3EF','#9ACCC1','#397F76','#124B43'),values=c(0,.25,.65,1),limits=c(0,100),na.value='#DADADA',labels=label_number(suffix='%'))+scale_x_discrete(labels=function(x) stringr::str_wrap(unname(bundle_labels[x]),width=17),position='bottom')+scale_y_discrete(labels=labels_group)+labs(title='Joint availability of functional descriptors',subtitle='All descriptors in each exploratory bundle must be documented for the same species',x=NULL,y=NULL,caption=paste(source_note,'\nZero does not distinguish missing information and non-applicability.'))+base+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=0,hjust=.5,size=10))
save_fig(p10,'ALTI_TRAITS_fig10_joint_availability',10,6)

# Supplementary Fig. S1: optimistic envelope based on unresolved candidates.
# This is not a confidence interval or an estimate of actual coverage.
u1 <- u %>% mutate(group=group_factor(group))
pS1 <- ggplot(u1,aes(y=group))+geom_segment(aes(x=pct_documented_other,xend=pct_other_candidate_max,yend=group),colour=col_inherited,linewidth=2)+geom_point(aes(x=pct_documented_other),colour=col_other,size=2.8)+geom_point(aes(x=pct_other_candidate_max),shape=1,colour=col_inherited,size=3)+pct_axis()+scale_y_discrete(labels=labels_group)+labs(title='Potential gain from unresolved nomenclatural candidates',subtitle='Filled point: validated coverage; open point: optimistic candidate envelope',x='Species with information beyond inherited descriptors',y=NULL,caption=paste(source_note,'\nCandidate envelope includes potentially incompatible links; not a confidence interval.'))+base
save_fig(pS1,'ALTI_TRAITS_figS01_matching_uncertainty',9,5)
message('L2 national coverage figures completed.')
