# ALTI-TRAITS | L2 | BETSI publication figures
# Replacement for section 8 of 01_BETSI_content.R.
# Run from repository root, after sections 1-7; no API requests.
# Requires objects created by the original analytical script.
# Counts describe the exported backbone, not national fauna coverage.
# Figures: PNG (300 dpi), vector PDF. Original CSV outputs unchanged.
# Version 0.2: documentary structure and source concentration added.

message('[8/8] Generating publication figures')
stopifnot(all(vapply(c('coverage_rank','trait_summary','semantic_matching',
                      'completeness','species_trait_content','species_taxonomy',
                      'figure_dir','snapshot_date','records','taxon_traits','table_dir'), exists, logical(1))))
library(ggplot2)
library(dplyr)
library(tidyr)

pal <- c('All traits' = '#216C70', 'Excluding inherited traits' = '#C58732')
mode_pal <- c('Other traits' = '#216C70', 'Phylogenetically inherited traits' = '#C58732')
pretty_name <- function(x) gsub('_', ' ', x, fixed = TRUE)
source_caption <- paste('Source: BETSI API snapshot,', snapshot_date)
count_labels <- scales::label_comma(accuracy = 1)

pub_theme <- theme_minimal(base_size = 11, base_family = 'sans') +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = 'grey90', linewidth = .3),
        axis.title = element_text(colour = '#253238'),
        axis.text = element_text(colour = '#34434B'),
        plot.title = element_text(face = 'bold', size = 14),
        plot.subtitle = element_text(size = 10, colour = '#52616A'),
        plot.caption = element_text(size = 8, colour = 'grey40', hjust = 0),
        plot.title.position = 'plot', plot.caption.position = 'plot',
        legend.position = 'bottom', legend.title = element_blank(),
        strip.text = element_text(face = 'bold', colour = '#253238'),
        panel.spacing = grid::unit(0.7, 'lines'),
        plot.margin = margin(12, 14, 12, 12))

save_figure <- function(p, filename, width = 8, height = 6) {
  for (ext in c('png', 'pdf')) {
    if (ext == 'png' && exists('export_png') && !export_png) next
    if (ext == 'pdf' && exists('export_pdf') && !export_pdf) next
    ggsave(file.path(figure_dir, paste0(filename, '.', ext)), p,
           width = width, height = height, units = 'in', dpi = 300,
           bg = 'white')
  }
}

# 1. Taxonomic resolution. Zero counts cannot appear on a log axis;
# only ranks with documented taxa are included, and zero secondary
# counts are omitted rather than replaced by pseudocounts.
rank_levels <- c('Kingdom','Subkingdom','Phylum','Subphylum','Infraphylum',
                 'Class','Subclass','Infraclass','Superorder','Order','Suborder',
                 'Infraorder','Superfamily','Family','Subfamily','Tribe',
                 'Subtribe','Genus','Subgenus','Species','Subspecies')
rank_plot <- coverage_rank |>
  filter(n_documented > 0) |>
  mutate(rank = factor(rank, levels = rev(rank_levels)))
stopifnot(!anyNA(rank_plot$rank))
rank_long <- rank_plot |>
  pivot_longer(c(n_documented, n_non_inherited), names_to = 'scenario', values_to = 'n') |>
  mutate(scenario = recode(scenario, n_documented = 'All traits',
                            n_non_inherited = 'Excluding inherited traits')) |>
  filter(n > 0)
p1 <- ggplot(rank_plot, aes(y = rank)) +
  geom_segment(data = filter(rank_plot, n_non_inherited > 0),
               aes(x = n_non_inherited, xend = n_documented, yend = rank),
               colour = 'grey72', linewidth = .65) +
  geom_point(data = rank_long, aes(x = n, colour = scenario, shape = scenario),
             size = 2.8, alpha = .95) +
  scale_colour_manual(values = pal, breaks = names(pal)) +
  scale_shape_manual(values = c('All traits' = 16, 'Excluding inherited traits' = 1),
                     breaks = names(pal)) +
  scale_x_log10(breaks = 10^(0:5), labels = count_labels) +
  labs(x = 'Number of documented taxa (log scale)', y = NULL,
       title = 'Taxonomic resolution of trait information',
       subtitle = 'Ranks with at least one documented taxon', caption = source_caption) + pub_theme
save_figure(p1, 'BETSI_fig01_taxonomic_resolution', 7.5, 5.3)

# 2. Semantic ordering: the second level of the actual BETSI hierarchy
# defines biological trait branches. Ecological preferences are grouped
# in one panel while retaining their original hierarchy order.
semantic_plot <- semantic_matching |>
  filter(documented) |>
  mutate(branch = sub('^[^>]+ > ([^>]+).*$', '\\1', path),
         branch = trimws(branch),
         domain = if_else(root_category == 'Ecological_preference',
                          'Ecological preferences', pretty_name(branch))) |>
  select(trait_name, domain, path)
stopifnot(!anyDuplicated(semantic_plot$trait_name),
          all(trait_summary$trait_name %in% semantic_plot$trait_name))
domain_levels <- c('Morphology','Physiology','Phenology','Behaviour','Ecological preferences')
stopifnot(all(semantic_plot$domain %in% domain_levels))
trait_plot <- trait_summary |>
  left_join(semantic_plot, by = 'trait_name') |>
  mutate(domain = factor(domain, levels = domain_levels),
         attribution = if_else(inherited, 'Phylogenetically inherited traits', 'Other traits'),
         trait_label = pretty_name(trait_name)) |>
  arrange(domain, path)
trait_levels <- rev(trait_plot$trait_name)
trait_plot <- trait_plot |> mutate(trait_name = factor(trait_name, levels = trait_levels))
p2 <- ggplot(trait_plot, aes(x = n_taxa, y = trait_name)) +
  geom_point(aes(colour = attribution), size = 2.5) +
  facet_grid(domain ~ ., scales = 'free_y', space = 'free_y', switch = 'y') +
  scale_y_discrete(labels = pretty_name) +
  scale_x_log10(breaks = 10^(0:5), labels = count_labels) +
  scale_colour_manual(values = mode_pal, breaks = names(mode_pal)) +
  labs(x = 'Number of documented taxa (log scale)', y = NULL,
       title = 'Functional content of BETSI',
       subtitle = 'Documented descriptors ordered by semantic hierarchy',
       caption = source_caption) + pub_theme +
  theme(strip.placement = 'outside', strip.text.y.left = element_text(angle = 0, size = 9),
        axis.text.y = element_text(size = 8), panel.grid.major.y = element_line(colour = 'grey94', linewidth = .25))
save_figure(p2, 'BETSI_fig02_trait_content', 10, 16)

# 3-4. Explicit, mutually exclusive groups using the exported taxonomy.
# Acari is a composite of orders observed in this snapshot; residual
# groups are retained to avoid silently dropping any species.
acari_orders <- c('Oribatida','Astigmata','Ixodida','Mesostigmata','Notostigmata','Prostigmata')
fauna_group <- function(phylum, class, order) {
  case_when(
    phylum == 'Nematoda' ~ 'Nematoda',
    class == 'Oligochaeta' ~ 'Oligochaeta',
    class == 'Gastropoda' ~ 'Gastropoda',
    order == 'Collembola' ~ 'Collembola',
    class == 'Arachnida' & order %in% acari_orders ~ 'Acari',
    order == 'Araneae' ~ 'Araneae',
    class == 'Arachnida' ~ 'Other arachnids',
    order == 'Isopoda' ~ 'Isopoda',
    class == 'Chilopoda' ~ 'Chilopoda',
    class == 'Diplopoda' ~ 'Diplopoda',
    order == 'Coleoptera' ~ 'Coleoptera',
    order == 'Hymenoptera' ~ 'Hymenoptera',
    class == 'Insecta' ~ 'Other insects',
    TRUE ~ 'Other taxa')
}
group_levels <- c('Nematoda','Oligochaeta','Gastropoda','Collembola','Acari',
                  'Araneae','Other arachnids','Isopoda','Chilopoda','Diplopoda',
                  'Coleoptera','Hymenoptera','Other insects','Other taxa')
sp_groups <- species_taxonomy |>
  mutate(group = factor(fauna_group(phylum, class, order), levels = group_levels))
stopifnot(!anyNA(sp_groups$group), !anyDuplicated(sp_groups$taxon_id))
# Export the grouping rule as applied, without individual species names.
group_map <- sp_groups |> count(phylum, class, order, group, name = 'n_species')
write.csv(group_map, file.path(table_dir, 'BETSI_figure_taxonomic_groups.csv'), row.names = FALSE)

# 3. Complementary cumulative distribution: proportion of documented
# species with at least k traits. Both curves use the same denominator;
# k=0 is not plotted because it equals 100% by definition.
sp_info <- completeness |> filter(rank == 'Species', n_traits > 0) |>
  select(taxon_id, n_traits, n_non_inherited) |>
  left_join(select(sp_groups, taxon_id, group), by = 'taxon_id')
stopifnot(!anyNA(sp_info$group))
info_long <- sp_info |>
  pivot_longer(c(n_traits, n_non_inherited), names_to = 'scenario', values_to = 'n') |>
  mutate(scenario = recode(scenario, n_traits = 'All traits',
                            n_non_inherited = 'Excluding inherited traits'))
# Compute at integer thresholds for exact interpretation.
thresholds <- seq_len(max(info_long$n))
curve_data <- function(d) {
  d |> group_by(scenario) |>
    summarise(k = list(thresholds), pct = list(vapply(thresholds,
               function(k) 100 * mean(n >= k), numeric(1))), .groups = 'drop') |>
    unnest(c(k, pct))
}
curve_global <- curve_data(info_long)
p3 <- ggplot(curve_global, aes(k, pct, colour = scenario, linetype = scenario)) +
  geom_step(direction = 'hv', linewidth = .9) +
  geom_point(data = filter(curve_global, k %in% c(1,3,5,10,20,30)), size = 1.6) +
  scale_colour_manual(values = pal, breaks = names(pal)) +
  scale_linetype_manual(values = c('All traits' = 'solid', 'Excluding inherited traits' = '22'), breaks = names(pal)) +
  scale_x_continuous(breaks = c(1,5,10,15,20,25,30)) +
  scale_y_continuous(limits = c(0,100), labels = scales::label_percent(scale = 1)) +
  labs(x = 'Minimum number of documented traits per species', y = 'Documented species',
       title = 'Trait information richness',
       subtitle = paste('Common denominator:', count_labels(nrow(sp_info)), 'documented species'),
       caption = paste(source_caption, '| No additional imputation')) + pub_theme +
  theme(panel.grid.major.y = element_line(colour = 'grey90', linewidth = .3))
save_figure(p3, 'BETSI_fig03_trait_information_richness', 7.5, 4.8)
# Supplementary panels by group; groups with no documented species
# have no distribution and are omitted, not represented by zero curves.
group_n <- sp_info |> count(group, name = 'n')
group_labels <- setNames(paste0(group_n$group, ' (n = ', count_labels(group_n$n), ')'), as.character(group_n$group))
curve_group <- info_long |> group_by(group) |> group_modify(~curve_data(.x)) |> ungroup()
p3b <- ggplot(curve_group, aes(k, pct, colour = scenario, linetype = scenario)) +
  geom_step(direction = 'hv', linewidth = .65) +
  facet_wrap(~group, ncol = 3, labeller = as_labeller(group_labels)) +
  scale_colour_manual(values = pal, breaks = names(pal)) +
  scale_linetype_manual(values = c('All traits' = 'solid', 'Excluding inherited traits' = '22'), breaks = names(pal)) +
  scale_y_continuous(limits = c(0,100), labels = scales::label_percent(scale = 1)) +
  scale_x_continuous(breaks = c(1,10,20,30)) +
  labs(x = 'Minimum number of documented traits', y = 'Documented species',
       title = 'Trait information richness across faunal groups', caption = source_caption) + pub_theme +
  theme(panel.grid.major.y = element_line(colour = 'grey90', linewidth = .25))
save_figure(p3b, 'BETSI_fig03b_richness_by_group', 10, 9)

# 4. Heatmap: species-level counts for every documented descriptor.
# Grey = zero observed records, not biological non-applicability.
# Log10 colour scale for positive counts only; no pseudo-counts.
counts <- species_trait_content |>
  select(taxon_id, trait_name) |> distinct() |>
  inner_join(select(sp_groups, taxon_id, group), by = 'taxon_id') |>
  count(group, trait_name, name = 'n_species_with_trait')
heat <- expand_grid(group = factor(group_levels, levels = group_levels),
                    trait_name = as.character(trait_plot$trait_name)) |>
  left_join(counts, by = c('group','trait_name')) |>
  mutate(n_species_with_trait = replace_na(n_species_with_trait, 0L)) |>
  left_join(select(semantic_plot, trait_name, domain), by = 'trait_name') |>
  mutate(domain = factor(domain, levels = domain_levels),
         trait_name = factor(trait_name, levels = trait_levels),
         positive_count = if_else(n_species_with_trait > 0, as.numeric(n_species_with_trait), NA_real_))
stopifnot(sum(heat$n_species_with_trait) == nrow(distinct(species_trait_content, taxon_id, trait_name)))
write.csv(heat |> select(group, trait_name, domain, n_species_with_trait),
          file.path(table_dir, 'BETSI_figure_heatmap_counts.csv'), row.names = FALSE)
inh <- as.character(trait_plot$trait_name[trait_plot$inherited])
heat_label <- function(x) paste0(pretty_name(x), ifelse(x %in% inh, ' *', ''))
p4 <- ggplot(heat, aes(group, trait_name, fill = positive_count)) +
  geom_tile(colour = 'white', linewidth = .3) +
  facet_grid(domain ~ ., scales = 'free_y', space = 'free_y', switch = 'y') +
  scale_x_discrete(position = 'top', drop = FALSE) +
  scale_y_discrete(labels = heat_label) +
  scale_fill_viridis_c(option = 'cividis', trans = 'log10', direction = -1,
                       breaks = 10^(0:5), labels = count_labels, na.value = '#F0F0F0',
                       name = 'Documented species') +
  guides(fill = guide_colourbar(title.position = 'top', barwidth = grid::unit(65,'mm'))) +
  labs(x = NULL, y = NULL, title = 'Distribution of trait information across soil fauna',
       subtitle = 'Species-level records | Absolute counts, not coverage percentages',
       caption = paste0(source_caption, '\nGrey: no documented species; biological applicability not assessed. *: inherited trait.')) +
  pub_theme + theme(panel.grid = element_blank(), strip.placement = 'outside',
                    strip.text.y.left = element_text(angle = 0, size = 9),
                    axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = .5, size = 9),
                    axis.text.y = element_text(size = 8), legend.title = element_text(size = 9))
save_figure(p4, 'BETSI_fig04_cross_taxonomic_content', 12, 16)


# 5. Documentary structure ------------------------------------------------
# A source is an exported source_name label, not a validated publication ID.
# Trim surrounding whitespace only; no bibliographic deduplication.
# Main counting unit: distinct taxon_id x trait_name x source label.
# This avoids overweighting fuzzy-coded modalities and repeated rows.
# Row-based counts are retained for comparison with the original audit.
# Missing source labels are excluded from concentration, but included in
# the denominator of the taxon-trait documentary redundancy analysis.
# Other traits = all descriptors except the three known inherited traits;
# this does not imply that the remaining records are independent measurements.
message('Generating documentary structure figures')
stopifnot(all(c('taxon_id','trait_name','source_name','inherited',
                'publication_date') %in% names(records)))
source_rows <- records |>
  mutate(source_label = trimws(as.character(source_name))) |>
  filter(!is.na(source_label), nzchar(source_label))
source_scenarios <- bind_rows(
  mutate(source_rows, scenario = 'All traits'),
  mutate(filter(source_rows, !inherited), scenario = 'Excluding inherited traits'))
pair_scenarios <- bind_rows(
  mutate(taxon_traits, scenario = 'All traits'),
  mutate(filter(taxon_traits, !inherited), scenario = 'Excluding inherited traits')) |>
  distinct(scenario, taxon_id, trait_name)
source_links <- source_scenarios |>
  distinct(scenario, taxon_id, trait_name, source_label)
source_counts <- source_links |>
  count(scenario, source_label, name = 'n_links') |>
  left_join(count(source_scenarios, scenario, source_label, name = 'n_rows'),
            by = c('scenario','source_label')) |>
  group_by(scenario) |>
  arrange(desc(n_links), source_label, .by_group = TRUE) |>
  mutate(source_rank = row_number(), share = n_links / sum(n_links),
         cumulative_share = cumsum(share), cumulative_sources = source_rank / n()) |>
  ungroup()
stopifnot(nrow(source_counts) > 0)
write.csv(source_counts, file.path(table_dir,'BETSI_documentary_source_counts.csv'), row.names = FALSE)

# Redundancy: include pairs for which no source label is available.
redundancy <- pair_scenarios |>
  left_join(count(source_links, scenario, taxon_id, trait_name, name = 'n_sources'),
            by = c('scenario','taxon_id','trait_name')) |>
  mutate(n_sources = replace_na(n_sources, 0L))
redundancy_summary <- redundancy |>
  count(scenario, n_sources, name = 'n_pairs') |>
  group_by(scenario) |>
  mutate(proportion = n_pairs / sum(n_pairs)) |> ungroup()
write.csv(redundancy_summary, file.path(table_dir,'BETSI_documentary_redundancy.csv'), row.names = FALSE)

# Concentration metrics; Hill q2 is an effective number of source labels
# weighted by their shares of distinct taxon-trait-source links.
concentration <- source_counts |>
  group_by(scenario) |>
  summarise(n_source_labels = n(), n_links = sum(n_links),
            n_sourced_rows = sum(n_rows), top1_share = max(share),
            top5_share = sum(head(share, 5)), top10_share = sum(head(share, 10)),
            n_sources_for_50pct = which(cumulative_share >= .5)[1],
            hill_q2 = 1 / sum(share^2),
            row_top5_share = sum(head(sort(n_rows, decreasing = TRUE), 5)) / sum(n_rows),
            .groups = 'drop') |>
  left_join(redundancy |> group_by(scenario) |>
              summarise(n_pairs = n(), n_unsourced_pairs = sum(n_sources == 0),
                        pct_single_source = 100 * mean(n_sources == 1),
                        pct_single_among_sourced = if (any(n_sources > 0))
                          100 * mean(n_sources[n_sources > 0] == 1) else NA_real_,
                        .groups = 'drop'), by = 'scenario')
write.csv(concentration, file.path(table_dir,'BETSI_documentary_concentration.csv'), row.names = FALSE)
print(concentration)

# Publication years: one year per source label only when unambiguous.
# Exclude missing/implausible years and flag conflicting year labels.
# This is historical depth of publications, NOT database ingestion history.
year_limit <- as.integer(substr(snapshot_date,1,4))
year_labels <- source_scenarios |>
  mutate(year = suppressWarnings(as.integer(as.character(publication_date)))) |>
  group_by(scenario, source_label) |>
  summarise(n_years = n_distinct(year[!is.na(year) & year >= 1000 & year <= year_limit]),
            publication_year = { y <- unique(year[!is.na(year) & year >= 1000 & year <= year_limit]);
                                 if (length(y) == 1L) y else NA_integer_ }, .groups = 'drop')
year_qc <- year_labels |> group_by(scenario) |>
  summarise(n_labels = n(), n_missing_year = sum(n_years == 0),
            n_conflicting_year = sum(n_years > 1), n_valid_year = sum(n_years == 1),
            median_year = if(any(n_years == 1)) median(publication_year, na.rm = TRUE) else NA_real_,
            .groups = 'drop')
write.csv(year_labels, file.path(table_dir,'BETSI_documentary_source_years.csv'), row.names = FALSE)
write.csv(year_qc, file.path(table_dir,'BETSI_documentary_year_QC.csv'), row.names = FALSE)

# 5A. Top 15 sources ranked by distinct links, with other-trait contribution.
# The same labels are shown in both scenarios; zero is meaningful here.
top_sources <- source_counts |> filter(scenario == 'All traits') |> slice_head(n = 15)
top_levels <- rev(top_sources$source_label)
top_plot <- expand_grid(source_label = top_sources$source_label, scenario = names(pal)) |>
  left_join(select(source_counts, source_label, scenario, n_links), by = c('source_label','scenario')) |>
  mutate(n_links = replace_na(n_links, 0L), source_label = factor(source_label, levels = top_levels))
p5a <- ggplot(top_plot, aes(n_links, source_label, colour = scenario, shape = scenario)) +
  geom_point(size = 2.4) + scale_colour_manual(values = pal, breaks = names(pal)) +
  scale_shape_manual(values = c('All traits'=16,'Excluding inherited traits'=1), breaks = names(pal)) +
  scale_x_continuous(labels = count_labels, expand = expansion(mult=c(.02,.08))) +
  scale_y_discrete(labels = scales::label_wrap(36)) +
  labs(x='Distinct taxon–trait–source links', y=NULL, title='A | Main documentary sources',
       subtitle='Top 15 source labels ranked using all traits', caption=source_caption) + pub_theme
save_figure(p5a,'BETSI_fig05a_main_sources',9,7.5)

# 5B. Descending cumulative concentration curve (not a Lorenz curve).
# Each scenario uses its own set of sourced links and source labels.
curve_sources <- bind_rows(source_counts |> select(scenario,cumulative_sources,cumulative_share),
                           tibble(scenario=unique(source_counts$scenario),cumulative_sources=0,cumulative_share=0)) |>
  arrange(scenario,cumulative_sources)
p5b <- ggplot(curve_sources, aes(cumulative_sources,cumulative_share,colour=scenario,linetype=scenario)) +
  geom_abline(slope=1,intercept=0,colour='grey65',linetype='dotted') +
  geom_line(linewidth=.9) + scale_colour_manual(values=pal,breaks=names(pal)) +
  scale_linetype_manual(values=c('All traits'='solid','Excluding inherited traits'='22'),breaks=names(pal)) +
  scale_x_continuous(labels=scales::label_percent(),limits=c(0,1)) +
  scale_y_continuous(labels=scales::label_percent(),limits=c(0,1)) +
  labs(x='Cumulative share of source labels (most frequent first)',y='Cumulative share of links',
       title='B | Documentary concentration',subtitle='Distinct taxon–trait–source links',caption=source_caption) + pub_theme +
  theme(panel.grid.major.y=element_line(colour='grey90',linewidth=.3))
save_figure(p5b,'BETSI_fig05b_documentary_concentration',7.5,5)

# 5C. Redundancy distribution with a pooled tail for readability.
red_plot <- redundancy |> mutate(source_class=if_else(n_sources >= 5,'5+',as.character(n_sources)),
                                  source_class=factor(source_class,levels=c('0','1','2','3','4','5+'))) |>
  count(scenario,source_class) |> group_by(scenario) |> mutate(prop=n/sum(n)) |> ungroup()
p5c <- ggplot(red_plot,aes(source_class,prop,fill=scenario)) +
  geom_col(position=position_dodge(width=.8),width=.72) +
  scale_fill_manual(values=pal,breaks=names(pal)) + scale_y_continuous(labels=scales::label_percent()) +
  scale_x_discrete(drop=FALSE) + labs(x='Distinct source labels per taxon–trait pair',y='Share of pairs',
       title='C | Documentary redundancy',subtitle='Zero denotes no recorded source label',caption=source_caption) + pub_theme +
  theme(panel.grid.major.x=element_blank(),panel.grid.major.y=element_line(colour='grey90',linewidth=.3))
save_figure(p5c,'BETSI_fig05c_documentary_redundancy',7.5,5)

# 5D. Publication decades, counting labels rather than trait records.
year_plot <- year_labels |> filter(n_years==1) |>
  mutate(decade=10L*(publication_year %/% 10L)) |> count(scenario,decade)
p5d <- ggplot(year_plot,aes(decade,n,fill=scenario)) +
  geom_col(position='dodge',width=9) + scale_fill_manual(values=pal,breaks=names(pal)) +
  scale_y_continuous(labels=count_labels) + labs(x='Publication decade',y='Source labels',
       title='D | Historical depth',subtitle='Only source labels with one unambiguous publication year',
       caption=paste(source_caption,'| Missing and conflicting years excluded')) + pub_theme +
  theme(panel.grid.major.y=element_line(colour='grey90',linewidth=.3))
save_figure(p5d,'BETSI_fig05d_historical_depth',7.5,5)

# Combined four-panel figure (optional patchwork dependency).
# Separate panels are always exported, even if patchwork is unavailable.
if (requireNamespace('patchwork',quietly=TRUE)) {
  p5 <- patchwork::wrap_plots(p5a,p5b,p5c,p5d,ncol=2,widths=c(1.2,1),heights=c(1.3,1)) +
    patchwork::plot_annotation(title='Documentary structure of BETSI',
      caption='Source labels are not validated bibliographic identifiers.')
  save_figure(p5,'BETSI_fig05_documentary_structure',16,13)
} else message('Optional package patchwork not installed: Fig. 5 panels saved separately.')

# 6. Documentary dependence by group and trait ----------------------------
# Species-level only, consistent with Fig. 4. Top-source share among
# sourced species-trait-source links; missing-source pairs are tracked.
# A 100% share may reflect a single documented species, not fragility.
# Mask cells with fewer than five sourced species (display rule only).
min_sourced_species <- 5L
sp_source <- source_links |> filter(scenario=='All traits') |>
  inner_join(select(sp_groups,taxon_id,group),by='taxon_id') |>
  distinct(group,trait_name,taxon_id,source_label)
source_group_counts <- sp_source |> count(group,trait_name,source_label,name='n_links')
dependence <- source_group_counts |> group_by(group,trait_name) |>
  summarise(n_source_labels=n(),n_links=sum(n_links),top_source_share=max(n_links)/sum(n_links),
            hill_q2=1/sum((n_links/sum(n_links))^2),.groups='drop') |>
  left_join(sp_source |> group_by(group,trait_name) |> summarise(n_sourced_species=n_distinct(taxon_id),.groups='drop'),
            by=c('group','trait_name'))
dependence_heat <- heat |> select(group,trait_name,domain,n_species_with_trait) |>
  mutate(trait_name=as.character(trait_name)) |>
  left_join(dependence,by=c('group','trait_name')) |>
  mutate(n_sourced_species=replace_na(n_sourced_species,0L),n_source_labels=replace_na(n_source_labels,0L),
         n_links=replace_na(n_links,0L),trait_name=factor(trait_name,levels=trait_levels),
         display_share=if_else(n_sourced_species>=min_sourced_species,top_source_share,NA_real_))
write.csv(dependence_heat |> select(-display_share),file.path(table_dir,'BETSI_documentary_dependence_by_group_trait.csv'),row.names=FALSE)
p6 <- ggplot(dependence_heat,aes(group,trait_name,fill=display_share)) +
  geom_tile(colour='white',linewidth=.3) + facet_grid(domain~.,scales='free_y',space='free_y',switch='y') +
  scale_x_discrete(position='top',drop=FALSE) + scale_y_discrete(labels=heat_label) +
  scale_fill_viridis_c(option='cividis',direction=-1,limits=c(0,1),labels=scales::label_percent(),
                       na.value='#F0F0F0',name='Top source share') +
  guides(fill=guide_colourbar(title.position='top',barwidth=grid::unit(65,'mm'))) +
  labs(x=NULL,y=NULL,title='Documentary dependence across soil fauna',
       subtitle='Share of sourced species–trait–source links attributed to the leading source label',
       caption=paste0(source_caption,'\nGrey: fewer than ',min_sourced_species,' sourced species (including zero). *: inherited trait.')) +
  pub_theme + theme(panel.grid=element_blank(),strip.placement='outside',strip.text.y.left=element_text(angle=0,size=9),
                    axis.text.x.top=element_text(angle=45,hjust=0,vjust=.5,size=9),axis.text.y=element_text(size=8),legend.title=element_text(size=9))
save_figure(p6,'BETSI_fig06_documentary_dependence',12,16)
message('Publication figures saved in ',figure_dir)
