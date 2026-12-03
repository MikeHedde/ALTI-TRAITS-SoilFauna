# ALTI-TRAITS L2 | Final figures 11-14 | V2
# Run from repository root after scripts 06 and 07 (regional pools).
# Uses exported CSV summaries only; no recalculation of traits or matching.
# Regional status means documented in GBIF, never confirmed absence.
# Dependencies: ggplot2, dplyr, tidyr, scales.
local({
  message('START 07_ALTI_TRAITS_figures.R | V2')
  library(ggplot2); library(dplyr); library(tidyr); library(scales)
  tab <- 'L2_FunctionalTraits/outputs/tables'
  fig <- 'L2_FunctionalTraits/outputs/figures'
  dir.create(fig, recursive=TRUE, showWarnings=FALSE)
  read_tab <- function(n) {
    f <- file.path(tab,paste0('ALTI_TRAITS_',n,'.csv'))
    if(!file.exists(f)) stop('Missing input: ', f)
    utils::read.csv(f, check.names=FALSE, stringsAsFactors=FALSE, na.strings=c('', 'NA'), fileEncoding='UTF-8')
  }
  cv <- read_tab('categorical_variability')
  nv <- read_tab('numeric_variability')
  ns <- read_tab('regional_numeric_summary')
  ce <- read_tab('regional_categorical_effects')
  fm <- read_tab('regional_fuzzy_modalities')
  groups <- c('Acari','Collembola','Enchytraeidae','Crassiclitellata','Carabidae','Araneae','Oniscidea','Diplopoda','Chilopoda','Formicidae')
  regional <- c('Collembola','Crassiclitellata','Carabidae','Araneae','Diplopoda')
  comparisons <- c('National pool','GBIF documented pool')
  region_labels <- c(MC='Massif Central',Alpes='Alps')
  pretty <- function(x) gsub('_',' ',x,fixed=TRUE)
  teal <- '#397F76'; gold <- '#D49B48'; blue <- '#829DB4'
  note <- 'BETSI snapshot: 2 Dec 2026; TAXREF national pool; regional records: L1 GBIF audit.'
  base <- theme_minimal(base_size=11) + theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),plot.title=element_text(face='bold',size=15),plot.subtitle=element_text(size=10),plot.caption=element_text(hjust=0,size=8,colour='grey40'),legend.position='bottom',strip.text=element_text(face='bold'),plot.margin=margin(10,12,10,10))
  written <- character()
  save_fig <- function(p,n,w,h) {
    for(ext in c('pdf','png')) {
      f <- file.path(fig,paste0('ALTI_TRAITS_',n,'.',ext))
      ggsave(f,p,width=w,height=h,units='in',dpi=300,bg='white')
      stopifnot(file.exists(f),file.info(f)$size>0)
      written <<- c(written,f); message('Written: ',f)
    }
  }
  # Assemble independent ggplots using base grid (no additional package).
  # Independent rows allow a shared x scale within a faunal group, not across groups.
  stack_plots <- function(plots, title, subtitle, caption, weights=rep(1,length(plots))) {
    n <- length(plots)
    lay <- grid::grid.layout(n+2,1,heights=grid::unit.c(grid::unit(.65,'in'),grid::unit(weights,'null'),grid::unit(.48,'in')))
    header <- grid::grobTree(
      grid::textGrob(title,x=grid::unit(.12,'in'),y=.72,just='left',gp=grid::gpar(fontface='bold',fontsize=15)),
      grid::textGrob(subtitle,x=grid::unit(.12,'in'),y=.22,just='left',gp=grid::gpar(fontsize=10)),
      vp=grid::viewport(layout.pos.row=1))
    body <- lapply(seq_along(plots),function(i) grid::grobTree(ggplotGrob(plots[[i]]),vp=grid::viewport(layout.pos.row=i+1)))
    footer <- grid::textGrob(caption,x=grid::unit(.12,'in'),y=.5,just='left',gp=grid::gpar(fontsize=8,col='grey40'),vp=grid::viewport(layout.pos.row=n+2))
    grid::gTree(children=do.call(grid::gList,c(list(header),body,list(footer))),vp=grid::viewport(layout=lay))
  }
  status_labels <- c('Documented'='Regional records','Not documented'='No regional records')
  stopifnot(all(cv$pct_usable>=0 & cv$pct_usable<=100), all(cv$mean_pairwise_TV[is.finite(cv$mean_pairwise_TV)]>=0 & cv$mean_pairwise_TV[is.finite(cv$mean_pairwise_TV)]<=1+1e-8))
  # FIG 11: all eligible categorical descriptors, with ecological focus highlighted.
  # Coverage uses usable fuzzy profiles (not merely any raw record).
  focus <- c('Wing_development','Motion_strategies','Diet','Foraging','Body_shape','Ecomorphosis','Microhabitat','Reproduction_type','Overwintering_life_cycle_stadium','Humidity_preference')
  d <- cv |> filter(n_usable>=5,is.finite(mean_pairwise_TV)) |> mutate(group=factor(group,levels=groups),kind=case_when(inherited ~ 'Inherited descriptor',trait_name %in% focus ~ 'Candidate descriptor',TRUE ~ 'Other descriptor'))
  # All ten panels are retained. Empty panels are not evidence of invariance.
  p11 <- ggplot(d,aes(pct_usable,mean_pairwise_TV,colour=kind,shape=kind))+geom_point(size=2.5,alpha=.85)+facet_wrap(~group,ncol=5,drop=FALSE)+scale_colour_manual(values=c('Inherited descriptor'=gold,'Candidate descriptor'=teal,'Other descriptor'='grey65'))+scale_shape_manual(values=c('Inherited descriptor'=17,'Candidate descriptor'=19,'Other descriptor'=1))+scale_x_continuous(breaks=c(0,50,100),labels=label_number(suffix='%'))+scale_y_continuous(breaks=c(0,.5,1))+coord_cartesian(xlim=c(0,100),ylim=c(0,1))+labs(title='Availability and interspecific differentiation',subtitle='Categorical descriptors: at least five species with usable BETSI affinity profiles',x='Species with usable profiles / national group pool',y='Mean interspecific trait dissimilarity',colour=NULL,shape=NULL,caption=paste(note,'\nEmpty panels: no eligible descriptor. Distance zero indicates identical normalised profiles.'))+base+theme(panel.grid.major.y=element_line(colour='grey90'))
  save_fig(p11,'fig11_availability_variability',12,6.6)
  # Companion labelled plot for candidate traits only (group-specific wing focus).
  df <- d |> filter(trait_name %in% focus,trait_name!='Wing_development'|group=='Carabidae') |> mutate(trait=pretty(trait_name))
  p11s <- ggplot(df,aes(pct_usable,mean_pairwise_TV,colour=trait))+geom_point(size=2.8)+facet_wrap(~group,ncol=5,drop=FALSE)+scale_x_continuous(breaks=c(0,50,100),labels=label_number(suffix='%'))+scale_y_continuous(breaks=c(0,.5,1))+coord_cartesian(xlim=c(0,100),ylim=c(0,1))+labs(title='Candidate categorical descriptors',subtitle='Coverage and differentiation within each faunal group',x='Usable profile coverage',y='Mean interspecific trait dissimilarity',colour=NULL,caption=note)+base+theme(panel.grid.major.y=element_line(colour='grey90'))+guides(colour=guide_legend(nrow=3,byrow=TRUE))
  save_fig(p11s,'fig11c_candidate_variability',12,7)
  # FIG 11b: national body length, median and IQR. No unit inferred from CSV.
  q <- nv |> filter(trait_name=='Body_length',attribute=='(none)',q25>0,median>0,q75>0) |> mutate(label=paste0(group,' (n = ',n_species,')'),label=reorder(label,median))
  stopifnot(nrow(q)>0)
  p11b <- ggplot(q,aes(median,label))+geom_segment(aes(x=q25,xend=q75,yend=label),colour=teal,linewidth=1.6)+geom_point(colour='#155B52',size=3)+scale_x_log10()+labs(title='Interspecific body-length variation',subtitle='Median and interquartile range of species-level values',x='Body length (BETSI units; log scale)',y=NULL,caption=note)+base
  save_fig(p11b,'fig11b_body_length',8,5)
  # FIG 12: regional body length summaries, both comparator definitions.
  # Draw actual median/IQR rather than reconstructing distributions from quantiles.
  q <- ns |> filter(trait_name=='Body_length',attribute=='(none)',n_usable>=10,q25>0,median>0,q75>0) |> mutate(group=factor(group,levels=regional),region=factor(region,levels=c('MC','Alpes'),labels=unname(region_labels)),comparison=factor(comparison,levels=comparisons),status=factor(status,levels=c('Documented','Not documented')),label=paste0('n=',n_usable),yy=if_else(status=='Documented',2,1))
  # Separate plots by faunal group; fixed x within each row across both regions.
  # Limits are also shared between the two comparator figures for a given group.
  for(cmp in comparisons) {
    plots <- lapply(seq_along(regional),function(i) {
      g <- regional[i]
      all_g <- filter(q,group==g)
      z <- filter(all_g,comparison==cmp)
      limits_g <- range(c(all_g$q25,all_g$q75),finite=TRUE)
      stopifnot(nrow(z)>0,all(is.finite(limits_g)),all(limits_g>0))
      ggplot(z,aes(median,yy,colour=status))+
        geom_segment(aes(x=q25,xend=q75,yend=yy),linewidth=1.2)+
        geom_point(size=2.8)+
        geom_text(aes(x=q75,label=label),hjust=-.15,size=3,show.legend=FALSE)+
        facet_grid(group~region,drop=TRUE)+
        scale_x_log10(limits=limits_g,expand=expansion(mult=c(.1,.45)))+
        scale_y_continuous(breaks=c(1,2),labels=NULL,limits=c(.5,2.5))+
        scale_colour_manual(values=c('Documented'=teal,'Not documented'=blue),breaks=names(status_labels),labels=unname(status_labels),drop=FALSE)+
        labs(x=if(i==length(regional)) 'Body length (BETSI units; log scale)' else NULL,y=NULL,colour=NULL)+base+
        theme(legend.position=if(i==length(regional)) 'bottom' else 'none',
              strip.text.x=if(i==1) element_text(face='bold') else element_blank(),
              strip.text.y=element_text(face='bold',angle=-90),
              plot.margin=margin(2,12,2,10),panel.spacing=grid::unit(12,'pt'))
    })
    p <- stack_plots(plots,'Body length in regional species pools',paste('Median and interquartile range |',cmp),
      paste(note,'\nSpecies equally weighted; n = species with usable values. Shared x scale within each group. No regional records does not imply absence.'),
      weights=c(1.13,1,1,1,1.35))
    save_fig(p,if(cmp==comparisons[2]) 'fig12_regional_body_length' else 'fig12b_regional_body_length_national',10,10)
  }
  # FIG 13: mean-profile contrasts, same colour scale for both comparators.
  tr <- focus[focus %in% ce$trait_name]
  z <- expand_grid(group=regional,trait_name=tr,region=c('MC','Alpes'),comparison=comparisons) |> left_join(ce,by=c('group','trait_name','region','comparison')) |> mutate(group=factor(group,levels=regional),trait=factor(pretty(trait_name),levels=rev(pretty(tr))),region=factor(region,levels=c('MC','Alpes'),labels=unname(region_labels)),comparison=factor(comparison,levels=comparisons),TV=if_else(!is.na(n_Documented)&!is.na(`n_Not documented`)&n_Documented>=10&`n_Not documented`>=10,TV,NA_real_),lab=if_else(is.na(TV),'',sprintf('%.2f',TV)))
  # Drop only traits with no eligible contrast anywhere, retaining all other grey cells.
  eligible_traits <- z |> group_by(trait) |> summarise(eligible=any(is.finite(TV)),.groups='drop') |> filter(eligible) |> pull(trait)
  z <- z |> filter(trait %in% eligible_traits) |> mutate(trait=droplevels(trait))
  # Common observed-range colour scale, with no truncation if inputs change.
  tv_max <- max(.5,ceiling(max(z$TV,na.rm=TRUE)*10)/10)
  p13 <- ggplot(z,aes(group,trait,fill=TV))+geom_tile(colour='white',linewidth=.5)+geom_text(aes(label=lab,colour=!is.na(TV)&TV>=tv_max*.55),size=3)+facet_grid(comparison~region)+scale_colour_manual(values=c('FALSE'='#263632','TRUE'='white'),guide='none')+scale_fill_gradientn(colours=c('#F0F7F4','#9ACCC1',teal,'#124B43'),limits=c(0,tv_max),breaks=seq(0,tv_max,.1),na.value='#DADADA',name='Total variation')+labs(title='Regional contrasts in categorical traits',subtitle='Distance between mean affinity profiles; at least ten species in each pool',x=NULL,y=NULL,caption=paste(note,'\nGrey: no eligible contrast, including traits not selected for a group. Zero: identical mean profiles.'))+base+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=40,hjust=1),axis.text.y=element_text(size=9))
  save_fig(p13,'fig13_regional_categorical_contrasts',11,9)
  # FIG 14: carabid mean fuzzy affinities. Separate sample sizes for each trait.
  # All modalities are shown, not just flight-related ones.
  z <- fm |> filter(group=='Carabidae',trait_name %in% c('Wing_development','Motion_strategies')) |> mutate(region=factor(region,levels=c('MC','Alpes'),labels=unname(region_labels)),status=factor(status,levels=c('Not documented','Documented')),trait=factor(trait_name,levels=c('Wing_development','Motion_strategies'),labels=c('Wing development','Motion strategies')),modality=pretty(modality),modality=if_else(modality=='Diggingburrowing strategies','Digging / burrowing strategies',modality))
  sums <- z |> group_by(region,status,comparison,trait) |> summarise(total=sum(mean_affinity),n=first(n_usable),.groups='drop')
  stopifnot(all(abs(sums$total-1)<1e-6))
  pal <- c('Apterous'=blue,'Brachypterous'=gold,'Macropterous'=teal,'Active flight strategy'=teal,'Walking strategy'='#8D7966','Digging / burrowing strategies'='#A7A2B5')
  stopifnot(all(z$modality %in% names(pal)))
  for(cmp in comparisons) {
    zz <- filter(z,comparison==cmp); ss <- filter(sums,comparison==cmp)
    traits14 <- c('Wing development','Motion strategies')
    plots <- lapply(seq_along(traits14),function(i) {
      tr14 <- traits14[i]
      zt <- filter(zz,trait==tr14)
      st <- filter(ss,trait==tr14)
      order14 <- if(i==1) c('Apterous','Brachypterous','Macropterous') else c('Active flight strategy','Digging / burrowing strategies','Walking strategy')
      zt <- mutate(zt,modality=factor(modality,levels=order14))
      stopifnot(!anyNA(zt$modality))
      ggplot(zt,aes(mean_affinity,status,fill=modality))+
        geom_col(width=.62)+
        geom_text(data=st,aes(x=1.025,y=status,label=paste0('n=',n)),inherit.aes=FALSE,hjust=0,size=3.1)+
        facet_grid(trait~region,drop=TRUE)+
        scale_fill_manual(values=pal,breaks=order14,drop=TRUE)+
        scale_y_discrete(labels=status_labels)+
        scale_x_continuous(breaks=seq(0,1,.25),labels=label_percent(),limits=c(0,1.22),expand=expansion(mult=0))+
        labs(x=if(i==2) 'Mean normalised affinity' else NULL,y=NULL,fill=NULL)+base+
        guides(fill=guide_legend(nrow=1,byrow=TRUE))+
        theme(panel.grid=element_blank(),strip.text.y=element_text(angle=-90),
              strip.text.x=if(i==1) element_text(face='bold') else element_blank(),
              plot.margin=margin(2,12,2,10),legend.margin=margin(0,0,0,0))
    })
    p <- stack_plots(plots,'Carabid dispersal and movement strategies',paste('Mean BETSI affinities |',cmp),
      paste(note,'\nAffinities are not percentages of exclusively assigned species. Traits may describe different species subsets.'),weights=c(1,1.1))
    save_fig(p,if(cmp==comparisons[2]) 'fig14_carabid_dispersal' else 'fig14b_carabid_dispersal_national',10,6.6)
  }
  stopifnot(length(written)==16,all(file.exists(written)))
  message('Final figures complete | V2: ',length(written),' files verified.')
})
