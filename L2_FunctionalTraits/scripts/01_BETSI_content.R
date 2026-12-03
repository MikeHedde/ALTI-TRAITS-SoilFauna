# ======================================================================
# ALTI-TRAITS - Soil Fauna
# PEPR SolsVivants
# PC1 - Soil interaction networks
# WP1.3 - Functional traits of soil organisms
# Task 1.3.3 - Soil fauna functional traits
#
# Deliverable L2:
# Harmonised functional trait reference framework for soil fauna
#
# SCRIPT 01 - Characterisation of BETSI content
#
# Version: 0.1.0
# Date: December 2026
#
# PURPOSE
# -------
# Describe the taxonomic and functional content of BETSI using
# a dated snapshot retrieved through the BETSI API.
#
# This script supports:
#   - ALTI-TRAITS deliverable L2, Part I
#   - BETSI Data Paper (in preparation)
#
# INPUT
# -----
# BETSI snapshot retrieved using the R package betsir.
# See script 00_BETSI_extract.R.
#
# OUTPUTS
# -------
# CSV tables describing:
#   - General database content
#   - Taxonomic resolution
#   - Taxonomic coverage
#   - Functional trait content
#   - Semantic hierarchy
#   - Functional completeness
#   - Contribution of phylogenetically inherited traits
#
# Figures are exported in PNG and PDF formats.
#
# METHODOLOGICAL PRINCIPLES
# -------------------------
# 1. The entire exported BETSI taxonomic backbone is considered.
#    No geographical restriction is applied at this stage.
#
# 2. Exported rows are not equivalent to independent biological
#    measurements.
#
# 3. Taxa are identified using unique BETSI taxon_id values.
#
# 4. A documented taxon-trait combination requires at least one
#    non-missing raw or coded trait value.
#
# 5. Phylogenetically inherited traits are retained but their
#    contribution is also assessed separately.
#
# 6. The exclusion of inherited traits is a sensitivity analysis,
#    not a judgement regarding their ecological relevance.
#
# 7. Taxonomic coverage is relative to the exported BETSI backbone.
#    It does not represent coverage of European or French soil fauna.
#
# 8. Functional completeness refers to the number of documented
#    traits, not to the proportion of biologically applicable traits.
#
# 9. Distinct source names are used as a preliminary indicator
#    of documentary provenance, not as validated bibliographic IDs.
#
# 10. No additional taxonomic or functional imputation is performed.
#
# EXECUTION
# ---------
# Run from the root of the ALTI-TRAITS-SoilFauna repository:
#
# source("L2_FunctionalTraits/scripts/01_BETSI_content.R")
#
# ======================================================================


# ======================================================================
# 0. CONFIGURATION AND DEPENDENCIES
# ======================================================================

required_packages <- c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "scales"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Missing packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them before running this script."
  )
}

library(dplyr)
library(tidyr)
library(ggplot2)

start_time <- Sys.time()

snapshot_date <- "2026-12-02"

snapshot_file <- file.path(
  "data/raw/BETSI",
  paste0("BETSI_snapshot_", snapshot_date, ".rds")
)

table_dir <- "L2_FunctionalTraits/outputs/tables"
figure_dir <- "L2_FunctionalTraits/outputs/figures"

stopifnot(
  dir.exists("L2_FunctionalTraits"),
  file.exists(snapshot_file)
)

dir.create(
  table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Phylogenetically inherited traits
# Original BETSI terminology is preserved.

inherited_traits <- c(
  "Integument",
  "Respiratory_organ_type",
  "Mouthpart_type"
)

# Graphical parameters

colour_other <- "#397F76"
colour_inherited <- "#D49B48"

# Export settings

export_png <- TRUE
export_pdf <- TRUE
figure_dpi <- 300

message("========================================")
message("BETSI content assessment")
message("Snapshot: ", snapshot_date)
message("========================================")


# ======================================================================
# 1. LOAD AND VALIDATE BETSI DATA
# ======================================================================

message("[1/8] Loading and validating BETSI snapshot")

snapshot <- readRDS(snapshot_file)

stopifnot(
  all(c(
    "extraction_date",
    "betsir_version",
    "traits",
    "values"
  ) %in% names(snapshot))
)

traits <- snapshot$traits
values <- snapshot$values

stopifnot(
  is.data.frame(traits),
  is.data.frame(values)
)

n_exported_rows <- nrow(values)
n_exported_columns <- ncol(values)

# Remove unnamed columns generated during export.
# The original snapshot remains unchanged.

valid_columns <- !is.na(names(values)) &
  nzchar(names(values))

values <- values[, valid_columns, drop = FALSE]

values <- as_tibble(values)
traits <- as_tibble(traits)

required_value_columns <- c(
  "taxon_id",
  "taxon_father_id",
  "rank",
  "phylum",
  "class",
  "order",
  "family",
  "genus",
  "species",
  "trait_name",
  "attribute_trait",
  "raw_trait_value",
  "trait_coded_value",
  "source_name"
)

required_trait_columns <- c(
  "trait_id",
  "trait_name",
  "parent_trait_id",
  "parent_trait_name",
  "level",
  "path",
  "label"
)

stopifnot(
  all(required_value_columns %in% names(values)),
  all(required_trait_columns %in% names(traits))
)

# Helper: distinguish missing values from valid zero values.

is_filled <- function(x) {
  !is.na(x) & trimws(as.character(x)) != ""
}

# Helper: count distinct non-missing values.

n_filled_distinct <- function(x) {
  n_distinct(x[is_filled(x)])
}

# Helper: standardised CSV export.

write_table <- function(x, filename) {
  
  readr::write_csv(
    x,
    file = file.path(table_dir, filename),
    na = ""
  )
}

# Check inherited trait labels.

missing_inherited <- setdiff(
  inherited_traits,
  unique(values$trait_name)
)

if (length(missing_inherited) > 0) {
  
  warning(
    "Inherited trait labels absent from snapshot: ",
    paste(missing_inherited, collapse = ", ")
  )
}

# Check consistency of semantic identifiers.

stopifnot(
  !anyNA(traits$trait_id),
  !anyDuplicated(traits$trait_id)
)

message(
  "Exported rows: ",
  format(n_exported_rows, big.mark = ",")
)

message(
  "Semantic entries: ",
  nrow(traits)
)


# ======================================================================
# 2. TAXONOMIC BACKBONE AND FUNCTIONAL RECORDS
# ======================================================================

message("[2/8] Preparing taxonomic and functional data")

# Taxonomic fields are selected explicitly.

taxonomy_cols <- c(
  "kingdom",
  "subkingdom",
  "phylum",
  "subphylum",
  "infraphylum",
  "class",
  "subclass",
  "infraclass",
  "superorder",
  "order",
  "suborder",
  "infraorder",
  "superfamily",
  "family",
  "subfamily",
  "tribe",
  "subtribe",
  "genus",
  "subgenus",
  "species",
  "subspecies",
  "taxon_id",
  "rank",
  "taxonomy_type_id",
  "taxon_father_id"
)

taxonomy_cols <- intersect(
  taxonomy_cols,
  names(values)
)

taxa <- values |>
  select(all_of(taxonomy_cols)) |>
  distinct()

# A taxon_id must identify a unique taxonomic entity.
# Export conflicting records before stopping, if necessary.

taxonomic_conflicts <- taxa |>
  add_count(taxon_id, name = "n_descriptions") |>
  filter(n_descriptions > 1)

if (nrow(taxonomic_conflicts) > 0) {
  
  write_table(
    taxonomic_conflicts,
    "BETSI_QC_taxonomic_conflicts.csv"
  )
  
  stop(
    "Several taxonomic descriptions share a taxon_id. ",
    "See BETSI_QC_taxonomic_conflicts.csv."
  )
}

stopifnot(
  !anyNA(taxa$taxon_id),
  !anyDuplicated(taxa$taxon_id)
)

# Characterise the structure of exported information.

row_structure <- values |>
  transmute(
    has_trait = is_filled(trait_name),
    has_raw = is_filled(raw_trait_value),
    has_coded = is_filled(trait_coded_value)
  ) |>
  count(
    has_trait,
    has_raw,
    has_coded,
    name = "n_rows"
  ) |>
  mutate(
    percentage = 100 * n_rows / sum(n_rows)
  )

write_table(
  row_structure,
  "BETSI_export_structure.csv"
)

# Functional records:
# at least one trait name and one raw or coded value.

records <- values |>
  filter(
    is_filled(trait_name),
    is_filled(raw_trait_value) |
      is_filled(trait_coded_value)
  ) |>
  mutate(
    inherited = trait_name %in% inherited_traits,
    has_raw = is_filled(raw_trait_value),
    has_coded = is_filled(trait_coded_value)
  )

# Rows mentioning a trait but lacking a value.

n_trait_without_value <- sum(
  is_filled(values$trait_name) &
    !is_filled(values$raw_trait_value) &
    !is_filled(values$trait_coded_value)
)

# Rows containing values without a trait name.

n_value_without_trait <- sum(
  !is_filled(values$trait_name) &
    (
      is_filled(values$raw_trait_value) |
        is_filled(values$trait_coded_value)
    )
)

# Unique taxon-trait combinations.

taxon_traits <- records |>
  distinct(
    taxon_id,
    trait_name,
    inherited
  )

# Species-level functional records.

species_records <- records |>
  filter(rank == "Species")

# Taxa with at least one documented trait.

taxa_documented <- taxa |>
  semi_join(
    taxon_traits,
    by = "taxon_id"
  )

# Taxa with at least one trait outside the three
# identified phylogenetically inherited traits.

taxa_non_inherited <- taxa |>
  semi_join(
    filter(taxon_traits, !inherited),
    by = "taxon_id"
  )

# Add documentation status to the taxonomic backbone.

taxa_status <- taxa |>
  mutate(
    documented = taxon_id %in%
      taxa_documented$taxon_id,
    
    non_inherited = taxon_id %in%
      taxa_non_inherited$taxon_id
  )

stopifnot(
  nrow(records) <= nrow(values),
  nrow(taxon_traits) <= nrow(records),
  nrow(taxa_documented) <= nrow(taxa),
  nrow(taxa_non_inherited) <= nrow(taxa_documented)
)

message(
  "Functional records: ",
  format(nrow(records), big.mark = ",")
)

message(
  "Documented taxa: ",
  format(nrow(taxa_documented), big.mark = ",")
)


# ======================================================================
# 3. GENERAL DATABASE STATISTICS
# ======================================================================

message("[3/8] Computing headline statistics")

overview <- tibble(
  indicator = c(
    "Exported rows",
    "Exported columns",
    "Rows without trait name",
    "Rows with trait name but without value",
    "Rows with value but without trait name",
    "Rows with functional information",
    "Rows with raw values",
    "Rows with coded values",
    "Rows with raw values only",
    "Rows with raw and coded values",
    "Rows with coded values only",
    "Taxa in exported taxonomic backbone",
    "Species in exported taxonomic backbone",
    "Taxa with trait information",
    "Species with trait information",
    "Genera with genus-level trait information",
    "Families with family-level trait information",
    "Taxa with non-inherited trait information",
    "Species with non-inherited trait information",
    "Semantic entries",
    "Semantic root categories",
    "Maximum semantic hierarchy depth",
    "Documented traits",
    "Documented traits excluding inherited traits",
    "Distinct taxon-trait combinations",
    "Distinct species-trait combinations",
    "Distinct trait-attribute combinations",
    "Distinct source names"
  ),
  
  value = c(
    n_exported_rows,
    n_exported_columns,
    
    sum(!is_filled(values$trait_name)),
    
    n_trait_without_value,
    n_value_without_trait,
    
    nrow(records),
    
    sum(records$has_raw),
    sum(records$has_coded),
    
    sum(records$has_raw & !records$has_coded),
    sum(records$has_raw & records$has_coded),
    sum(!records$has_raw & records$has_coded),
    
    nrow(taxa),
    sum(taxa$rank == "Species", na.rm = TRUE),
    
    nrow(taxa_documented),
    
    sum(
      taxa_documented$rank == "Species",
      na.rm = TRUE
    ),
    
    sum(
      taxa_documented$rank == "Genus",
      na.rm = TRUE
    ),
    
    sum(
      taxa_documented$rank == "Family",
      na.rm = TRUE
    ),
    
    nrow(taxa_non_inherited),
    
    sum(
      taxa_non_inherited$rank == "Species",
      na.rm = TRUE
    ),
    
    nrow(traits),
    
    sum(traits$level == 0, na.rm = TRUE),
    
    max(traits$level, na.rm = TRUE),
    
    n_distinct(records$trait_name),
    
    n_distinct(
      records$trait_name[!records$inherited]
    ),
    
    nrow(taxon_traits),
    
    nrow(
      distinct(
        species_records,
        taxon_id,
        trait_name
      )
    ),
    
    nrow(
      records |>
        filter(is_filled(attribute_trait)) |>
        distinct(trait_name, attribute_trait)
    ),
    
    n_filled_distinct(records$source_name)
  )
)

print(overview, n = Inf)

write_table(
  overview,
  "BETSI_overview.csv"
)


# ======================================================================
# 4. TAXONOMIC CONTENT AND RESOLUTION
# ======================================================================

message("[4/8] Assessing taxonomic content")

# ----------------------------------------------------------------------
# 4.1 Taxonomic ranks
# ----------------------------------------------------------------------

coverage_rank <- taxa_status |>
  group_by(rank) |>
  summarise(
    n_taxa = n(),
    
    n_documented = sum(documented),
    
    n_non_inherited = sum(non_inherited),
    
    n_inherited_only = sum(
      documented & !non_inherited
    ),
    
    pct_documented = 100 * mean(documented),
    
    pct_non_inherited = 100 * mean(non_inherited),
    
    .groups = "drop"
  ) |>
  arrange(desc(n_documented))

write_table(
  coverage_rank,
  "BETSI_taxonomic_ranks.csv"
)

# ----------------------------------------------------------------------
# 4.2 Species-level taxonomic coverage
#
# Denominator: species included in the exported BETSI backbone.
#
# Taxonomic levels are kept as provided by BETSI.
# Missing taxonomic assignments are retained.
# ----------------------------------------------------------------------

summarise_taxonomy <- function(data, tax_level) {
  
  data |>
    filter(rank == "Species") |>
    group_by(across(all_of(tax_level))) |>
    summarise(
      n_species = n(),
      
      n_documented = sum(documented),
      
      n_non_inherited = sum(non_inherited),
      
      n_inherited_only = sum(
        documented & !non_inherited
      ),
      
      pct_documented = 100 * mean(documented),
      
      pct_non_inherited = 100 * mean(non_inherited),
      
      .groups = "drop"
    ) |>
    arrange(desc(n_documented))
}

coverage_phylum <- summarise_taxonomy(
  taxa_status,
  "phylum"
)

coverage_class <- summarise_taxonomy(
  taxa_status,
  c("phylum", "class")
)

coverage_order <- summarise_taxonomy(
  taxa_status,
  c("phylum", "class", "order")
)

coverage_family <- summarise_taxonomy(
  taxa_status,
  c("phylum", "class", "order", "family")
)

taxonomic_tables <- list(
  phylum = coverage_phylum,
  class = coverage_class,
  order = coverage_order,
  family = coverage_family
)

for (nm in names(taxonomic_tables)) {
  
  write_table(
    taxonomic_tables[[nm]],
    paste0("BETSI_coverage_", nm, ".csv")
  )
}

print(coverage_class, n = Inf)


# ======================================================================
# 5. FUNCTIONAL CONTENT AND SEMANTIC STRUCTURE
# ======================================================================

message("[5/8] Assessing functional content")

# ----------------------------------------------------------------------
# 5.1 Trait-level information
#
# Distinct raw values refer to distinct exported representations.
# They are not equivalent to independent measurements.
# ----------------------------------------------------------------------

trait_summary <- records |>
  group_by(trait_name, inherited) |>
  summarise(
    n_rows = n(),
    
    n_taxa = n_distinct(taxon_id),
    
    n_species = n_distinct(
      taxon_id[rank %in% "Species"]
    ),
    
    n_genera = n_distinct(
      taxon_id[rank %in% "Genus"]
    ),
    
    n_families = n_distinct(
      taxon_id[rank %in% "Family"]
    ),
    
    n_raw_values = n_filled_distinct(
      raw_trait_value
    ),
    
    n_coded_rows = sum(has_coded),
    
    pct_coded_rows = 100 * mean(has_coded),
    
    n_attributes = n_filled_distinct(
      attribute_trait
    ),
    
    n_source_names = n_filled_distinct(
      source_name
    ),
    
    .groups = "drop"
  ) |>
  arrange(desc(n_species))

write_table(
  trait_summary,
  "BETSI_trait_content.csv"
)

# ----------------------------------------------------------------------
# 5.2 Semantic hierarchy
#
# Semantic entries may correspond to categories, traits,
# modalities or sub-modalities.
#
# Terminal nodes are not automatically considered traits.
# ----------------------------------------------------------------------

semantic_matching <- traits |>
  mutate(
    root_category = sub(
      " > .*",
      "",
      path
    ),
    
    documented = trait_name %in%
      trait_summary$trait_name,
    
    terminal_node = !trait_id %in%
      traits$parent_trait_id,
    
    inherited = trait_name %in%
      inherited_traits
  )

unmatched_traits <- setdiff(
  trait_summary$trait_name,
  traits$trait_name
)

message(
  "Documented trait names absent from semantic tree: ",
  length(unmatched_traits)
)

if (length(unmatched_traits) > 0) {
  
  print(unmatched_traits)
  
  warning(
    "Some documented traits could not be matched ",
    "to the semantic hierarchy."
  )
}

write_table(
  tibble(trait_name = unmatched_traits),
  "BETSI_QC_unmatched_traits.csv"
)

# Check whether documented labels correspond
# to several semantic identifiers.

semantic_ambiguities <- semantic_matching |>
  filter(documented) |>
  add_count(trait_name, name = "n_semantic_ids") |>
  filter(n_semantic_ids > 1)

write_table(
  semantic_ambiguities,
  "BETSI_QC_semantic_ambiguities.csv"
)

if (nrow(semantic_ambiguities) > 0) {
  
  warning(
    "Some documented trait labels correspond to ",
    "several semantic identifiers."
  )
}

write_table(
  semantic_matching,
  "BETSI_semantic_tree.csv"
)

# Summary by root category.
# Counts refer to semantic nodes, not independent traits.

semantic_summary <- semantic_matching |>
  group_by(root_category) |>
  summarise(
    n_semantic_entries = n(),
    
    n_terminal_nodes = sum(terminal_node),
    
    n_documented_nodes = sum(documented),
    
    n_documented_labels = n_distinct(
      trait_name[documented]
    ),
    
    max_depth = max(level),
    
    .groups = "drop"
  ) |>
  arrange(desc(n_documented_nodes))

write_table(
  semantic_summary,
  "BETSI_semantic_categories.csv"
)

print(semantic_summary, n = Inf)


# ======================================================================
# 6. FUNCTIONAL COMPLETENESS AND PHYLOGENETIC INHERITANCE
# ======================================================================

message("[6/8] Assessing functional completeness")

# ----------------------------------------------------------------------
# 6.1 Number of documented traits per taxon
# ----------------------------------------------------------------------

completeness <- taxon_traits |>
  group_by(taxon_id) |>
  summarise(
    n_traits = n(),
    
    n_inherited = sum(inherited),
    
    n_non_inherited = sum(!inherited),
    
    .groups = "drop"
  )

completeness <- taxa |>
  left_join(
    completeness,
    by = "taxon_id"
  ) |>
  mutate(
    across(
      c(
        n_traits,
        n_inherited,
        n_non_inherited
      ),
      ~ replace_na(.x, 0L)
    )
  )

stopifnot(
  all(
    completeness$n_traits ==
      completeness$n_inherited +
      completeness$n_non_inherited
  )
)

# ----------------------------------------------------------------------
# 6.2 Completeness by taxonomic rank
#
# Only documented taxa are included in this summary.
# Taxa documented exclusively by inherited traits
# are retained, with zero other traits.
# ----------------------------------------------------------------------

completeness_rank <- completeness |>
  filter(n_traits > 0) |>
  group_by(rank) |>
  summarise(
    n_taxa = n(),
    
    mean_traits = mean(n_traits),
    
    median_traits = median(n_traits),
    
    q25 = quantile(n_traits, 0.25),
    
    q75 = quantile(n_traits, 0.75),
    
    max_traits = max(n_traits),
    
    mean_non_inherited = mean(n_non_inherited),
    
    median_non_inherited = median(n_non_inherited),
    
    n_inherited_only = sum(
      n_non_inherited == 0
    ),
    
    pct_inherited_only = 100 * mean(
      n_non_inherited == 0
    ),
    
    .groups = "drop"
  ) |>
  arrange(desc(n_taxa))

write_table(
  completeness_rank,
  "BETSI_completeness.csv"
)

# ----------------------------------------------------------------------
# 6.3 Completeness by taxonomic class
# ----------------------------------------------------------------------

completeness_class <- completeness |>
  filter(
    rank == "Species",
    n_traits > 0
  ) |>
  group_by(phylum, class) |>
  summarise(
    n_species = n(),
    
    mean_traits = mean(n_traits),
    
    median_traits = median(n_traits),
    
    q25 = quantile(n_traits, 0.25),
    
    q75 = quantile(n_traits, 0.75),
    
    max_traits = max(n_traits),
    
    mean_non_inherited = mean(n_non_inherited),
    
    median_non_inherited = median(n_non_inherited),
    
    n_inherited_only = sum(
      n_non_inherited == 0
    ),
    
    .groups = "drop"
  ) |>
  arrange(desc(n_species))

write_table(
  completeness_class,
  "BETSI_completeness_class.csv"
)

# ----------------------------------------------------------------------
# 6.4 Contribution of inherited traits
#
# Denominator: all species in the exported taxonomic backbone.
# ----------------------------------------------------------------------

inheritance_summary <- completeness |>
  filter(rank == "Species") |>
  mutate(
    information_type = case_when(
      
      n_traits == 0 ~
        "No trait information",
      
      n_non_inherited == 0 ~
        "Inherited traits only",
      
      n_inherited == 0 ~
        "Other traits only",
      
      TRUE ~
        "Inherited and other traits"
    )
  ) |>
  count(
    information_type,
    name = "n_species"
  ) |>
  mutate(
    percentage = 100 * n_species /
      sum(n_species)
  )

write_table(
  inheritance_summary,
  "BETSI_inheritance.csv"
)

# Detailed information for the three inherited traits.

inherited_summary <- trait_summary |>
  filter(inherited)

write_table(
  inherited_summary,
  "BETSI_inherited_traits.csv"
)

print(inheritance_summary)
print(completeness_rank, n = Inf)


# ======================================================================
# 7. CROSS-TAXONOMIC FUNCTIONAL CONTENT
# ======================================================================

message("[7/8] Computing cross-taxonomic trait content")

# This section generates the numerical basis for future
# multi-taxon figures.
#
# Only species-level taxon-trait combinations are considered.
#
# Taxonomic classes and orders are taken directly from BETSI.
#
# Zero coverage means no information was identified.
# It does not distinguish missing from biologically
# non-applicable traits.

species_taxonomy <- taxa |>
  filter(rank == "Species") |>
  select(
    taxon_id,
    phylum,
    class,
    order,
    family
  )

species_trait_content <- taxon_traits |>
  inner_join(
    species_taxonomy,
    by = "taxon_id"
  )

# ----------------------------------------------------------------------
# 7.1 Cross-taxonomic content by class
# ----------------------------------------------------------------------

trait_class <- species_trait_content |>
  group_by(
    phylum,
    class,
    trait_name,
    inherited
  ) |>
  summarise(
    n_species_with_trait = n_distinct(taxon_id),
    
    .groups = "drop"
  ) |>
  left_join(
    coverage_class |>
      select(
        phylum,
        class,
        n_species,
        n_documented
      ),
    
    by = c("phylum", "class")
  ) |>
  mutate(
    pct_all_species = 100 *
      n_species_with_trait / n_species,
    
    pct_documented_species = if_else(
      n_documented > 0,
      100 * n_species_with_trait / n_documented,
      NA_real_
    )
  )

write_table(
  trait_class,
  "BETSI_traits_by_class.csv"
)

# ----------------------------------------------------------------------
# 7.2 Cross-taxonomic content by order
# ----------------------------------------------------------------------

trait_order <- species_trait_content |>
  group_by(
    phylum,
    class,
    order,
    trait_name,
    inherited
  ) |>
  summarise(
    n_species_with_trait = n_distinct(taxon_id),
    
    .groups = "drop"
  ) |>
  left_join(
    coverage_order |>
      select(
        phylum,
        class,
        order,
        n_species,
        n_documented
      ),
    
    by = c(
      "phylum",
      "class",
      "order"
    )
  ) |>
  mutate(
    pct_all_species = 100 *
      n_species_with_trait / n_species,
    
    pct_documented_species = if_else(
      n_documented > 0,
      100 * n_species_with_trait / n_documented,
      NA_real_
    )
  )

write_table(
  trait_order,
  "BETSI_traits_by_order.csv"
)

# Only observed combinations are exported at this stage.
# Unobserved combinations will be added when defining
# biologically relevant taxonomic groups for the heatmap.


# ======================================================================
# 8. FINAL QUALITY CONTROLS
# ======================================================================

message("Running final quality controls")

qc <- tibble(
  check = c(
    "Unique taxonomic identifiers",
    "Unique semantic identifiers",
    "No trait without value",
    "No value without trait name",
    "All documented trait names matched to semantic tree",
    "No ambiguous documented semantic labels",
    "Taxon-trait counts consistent",
    "Functional completeness counts consistent"
  ),
  
  passed = c(
    !anyDuplicated(taxa$taxon_id),
    
    !anyDuplicated(traits$trait_id),
    
    n_trait_without_value == 0,
    
    n_value_without_trait == 0,
    
    length(unmatched_traits) == 0,
    
    nrow(semantic_ambiguities) == 0,
    
    nrow(taxon_traits) <= nrow(records),
    
    all(
      completeness$n_traits ==
        completeness$n_inherited +
        completeness$n_non_inherited
    )
  )
)

write_table(
  qc,
  "BETSI_quality_controls.csv"
)

print(qc, n = Inf)

if (any(!qc$passed)) {
  
  warning(
    "Some quality controls were not passed. ",
    "Inspect BETSI_quality_controls.csv."
  )
}


# ======================================================================
# 10. SOFTWARE ENVIRONMENT AND EXECUTION TRACE
# ======================================================================

end_time <- Sys.time()

execution_time <- as.numeric(
  difftime(
    end_time,
    start_time,
    units = "secs"
  )
)

run_metadata <- tibble(
  snapshot_date = snapshot_date,
  
  snapshot_file = snapshot_file,
  
  extraction_date = format(
    snapshot$extraction_date,
    tz = "UTC",
    usetz = TRUE
  ),
  
  betsir_version = as.character(
    snapshot$betsir_version
  ),
  
  analysis_date = format(
    end_time,
    tz = "UTC",
    usetz = TRUE
  ),
  
  r_version = R.version.string,
  
  script_version = "0.1.0",
  
  execution_time_seconds = round(
    execution_time,
    2
  )
)

write_table(
  run_metadata,
  "BETSI_analysis_metadata.csv"
)

writeLines(
  capture.output(sessionInfo()),
  
  con = file.path(
    table_dir,
    "BETSI_sessionInfo.txt"
  )
)


# ======================================================================
# 11. FINAL SUMMARY
# ======================================================================

message("")
message("========================================")
message("BETSI content assessment completed")
message("========================================")

message(
  "Exported rows: ",
  format(n_exported_rows, big.mark = ",")
)

message(
  "Taxonomic entities: ",
  format(nrow(taxa), big.mark = ",")
)

message(
  "Documented taxa: ",
  format(nrow(taxa_documented), big.mark = ",")
)

message(
  "Documented species: ",
  format(
    sum(taxa_documented$rank == "Species"),
    big.mark = ","
  )
)

message(
  "Documented traits: ",
  n_distinct(records$trait_name)
)

message(
  "Taxon-trait combinations: ",
  format(nrow(taxon_traits), big.mark = ",")
)

message(
  "Execution time: ",
  round(execution_time, 1),
  " seconds"
)

message("Tables: ", table_dir)
message("Figures: ", figure_dir)

message("========================================")

# End of script
