# ======================================================================
# ALTI-TRAITS - Soil Fauna | L2 Functional Traits
# 02_TAXREF_FR.R | National species pool and nomenclatural lookup
# Run from repository root. No network access or BETSI matching required.
# Scope: metropolitan France (FR), accepted species, ten target groups.
# The pool is an operational terrestrial/continental taxonomic reference,
# not an exhaustive inventory of soil-dwelling or mountain species.
# ======================================================================

library(data.table)
library(dplyr)
library(tidyr)
library(tibble)

# 1. Configuration -----------------------------------------------------
taxref_file <- "data/raw/TAXREF/TAXREFv40.txt"
processed_dir <- "data/processed/TAXREF"
table_dir <- "L2_FunctionalTraits/outputs/tables"
metadata_dir <- "data/metadata"
for (p in c(processed_dir, table_dir, metadata_dir))
  dir.create(p, recursive = TRUE, showWarnings = FALSE)

# Deliberately restricted set of presence statuses agreed for this audit.
status_FR <- c("P", "E", "S", "I", "J", "C")
# 1 marine; 2 freshwater; 4 marine + freshwater; 6 brackish.
# Retain 3 terrestrial, 5 marine + terrestrial, 7 terrestrial and/or
# freshwater, 8 terrestrial + freshwater, and missing/unknown habitat.
# Code 7 does not demonstrate terrestrial ecology.
excluded_habitats <- c("1", "2", "4", "6")
known_habitats <- as.character(1:8)

roots <- tribble(
  ~group, ~root_name, ~root_id, ~expected_FR,
  "Acari",         "Acarina",       "188567", 483L,
  "Collembola",    "Collembola",    "184571", 644L,
  "Enchytraeidae", "Enchytraeidae", "183803", 69L,
  "Carabidae",     "Carabidae",     "184615", 1050L,
  "Araneae",       "Araneae",       "184348", 1663L,
  "Diplopoda",     "Diplopoda",     "185607", 281L,
  "Chilopoda",     "Chilopoda",     "185587", 123L,
  "Formicidae",    "Formicidae",    "185188", 237L
)
oniscidea_families <- c(
  "Armadillidae", "Armadillidiidae", "Bathytropidae", "Buddelundiellidae",
  "Cylisticidae", "Detonidae", "Halophilosciidae", "Ligiidae", "Oniscidae",
  "Philosciidae", "Platyarthridae", "Porcellionidae", "Scleropactidae",
  "Stenoniscidae", "Styloniscidae", "Tendosphaeridae", "Trachelipodidae",
  "Trichoniscidae", "Tylidae"
)
earthworm_families <- c(
  "Acanthodrilidae", "Ailoscolecidae", "Criodrilidae", "Hormogastridae",
  "Lumbricidae", "Megascolecidae", "Sparganophilidae"
)
group_order <- c("Acari", "Collembola", "Enchytraeidae", "Crassiclitellata",
                 "Carabidae", "Araneae", "Oniscidea", "Diplopoda",
                 "Chilopoda", "Formicidae")
expected <- bind_rows(select(roots, group, expected_FR),
                      tibble(group = c("Oniscidea", "Crassiclitellata"),
                             expected_FR = c(246L, 150L)))

# 2. Import and validate source ---------------------------------------
if (!file.exists(taxref_file)) stop("Missing input: ", taxref_file)
taxref <- fread(taxref_file, sep = "\t", encoding = "UTF-8",
                colClasses = "character", na.strings = c("", "NA")) |>
  as_tibble()
required <- c("REGNE", "PHYLUM", "CLASSE", "ORDRE", "FAMILLE", "RANG",
              "CD_NOM", "CD_REF", "CD_TAXSUP", "LB_NOM", "NOM_VALIDE",
              "FR", "HABITAT")
if (length(setdiff(required, names(taxref))))
  stop("Missing TAXREF columns: ", paste(setdiff(required, names(taxref)), collapse = ", "))
valid <- taxref |> filter(REGNE == "Animalia", CD_NOM == CD_REF)
if (anyDuplicated(valid$CD_NOM)) stop("Duplicate accepted animal CD_NOM; inspect source.")
taxref_species <- valid |> filter(RANG == "ES")
if (!nrow(taxref_species)) stop("No accepted animal species found.")

# 3. Taxonomic assignment ---------------------------------------------
# Follow accepted taxonomic parent links, retaining all descendants.
# A visited set prevents infinite loops if the input contains a cycle.
get_descendants <- function(root, taxonomy) {
  visited <- frontier <- root
  while (length(frontier)) {
    children <- unique(taxonomy$CD_NOM[taxonomy$CD_TAXSUP %in% frontier])
    frontier <- setdiff(children, visited)
    visited <- union(visited, frontier)
  }
  visited
}

parts <- lapply(seq_len(nrow(roots)), function(i) {
  r <- roots[i, ]
  node <- valid |> filter(CD_NOM == r$root_id, LB_NOM == r$root_name)
  if (nrow(node) != 1L) stop("Root ID/name mismatch: ", r$group)
  ids <- get_descendants(r$root_id, valid)
  taxref_species |> filter(CD_REF %in% ids) |>
    mutate(group = r$group, selection_method = "Hierarchy",
           selection_rule = paste0(r$root_name, " [", r$root_id, "]"))
})
parts[[length(parts) + 1L]] <- taxref_species |>
  filter(ORDRE == "Isopoda", FAMILLE %in% oniscidea_families) |>
  mutate(group = "Oniscidea", selection_method = "Order and family",
         selection_rule = paste("Isopoda", FAMILLE, sep = ": "))
parts[[length(parts) + 1L]] <- taxref_species |>
  filter(ORDRE == "Opisthopora", FAMILLE %in% earthworm_families) |>
  mutate(group = "Crassiclitellata", selection_method = "Order and family",
         selection_rule = paste("Opisthopora", FAMILLE, sep = ": "))

candidates <- bind_rows(parts) |>
  mutate(present_FR = FR %in% status_FR,
         habitat_status = case_when(
           HABITAT %in% excluded_habitats ~ "Excluded aquatic habitat",
           is.na(HABITAT) | !HABITAT %in% known_habitats ~ "Unknown habitat retained",
           TRUE ~ "Compatible habitat"),
         retained = present_FR & !HABITAT %in% excluded_habitats)
if (anyDuplicated(candidates$CD_REF)) stop("Target groups overlap; inspect CD_REF assignments.")
if (!setequal(unique(candidates$group), group_order)) stop("At least one target group is absent.")

# 4. National pool and nomenclatural lookup ---------------------------
# Only accepted species enter the denominator. All associated species-rank
# names are retrieved regardless of the status/habitat on synonym rows.
# Non-species-rank names are excluded from automatic species-level matching.
TAXREF_FR_species <- candidates |> filter(retained) |>
  arrange(match(group, group_order), LB_NOM, CD_REF)
lookup <- TAXREF_FR_species |>
  transmute(CD_REF, group, accepted_name = LB_NOM, accepted_full_name = NOM_VALIDE)
TAXREF_FR_synonyms <- taxref |>
  filter(REGNE == "Animalia", RANG == "ES", CD_REF %in% lookup$CD_REF) |>
  select(any_of(c("CD_NOM", "CD_REF", "LB_NOM", "LB_AUTEUR", "NOM_COMPLET",
                  "NOM_VALIDE", "RANG", "VALIDITE"))) |>
  left_join(lookup, by = "CD_REF") |>
  mutate(name_type = if_else(CD_NOM == CD_REF, "Accepted", "Synonym"),
         name_key = tolower(gsub("[[:space:]]+", " ", trimws(LB_NOM)))) |>
  distinct() |> arrange(match(group, group_order), CD_REF, name_type, LB_NOM)
# The name key is for exact comparison only. Ambiguous names must not be
# resolved automatically in the subsequent BETSI matching step.
ambiguous_names <- TAXREF_FR_synonyms |>
  filter(!is.na(name_key), nzchar(name_key)) |>
  distinct(name_key, CD_REF) |> count(name_key, name = "n_CD_REF") |>
  filter(n_CD_REF > 1L)
TAXREF_FR_synonyms <- TAXREF_FR_synonyms |>
  mutate(ambiguous_name_key = name_key %in% ambiguous_names$name_key)

# 5. Audit tables ------------------------------------------------------
summary_FR <- candidates |> group_by(group) |>
  summarise(n_taxref = n(), n_FR_before_habitat = sum(present_FR),
            n_excluded_habitat = sum(present_FR & !retained),
            n_FR = sum(retained),
            n_unknown_habitat = sum(retained & habitat_status == "Unknown habitat retained"),
            n_endemic = sum(retained & FR %in% "E"),
            n_subendemic = sum(retained & FR %in% "S"),
            n_introduced = sum(retained & FR %in% c("I", "J")),
            n_unknown_FR = sum(is.na(FR)), .groups = "drop") |>
  left_join(expected, by = "group") |>
  mutate(difference_from_diagnostic = n_FR_before_habitat - expected_FR) |>
  arrange(match(group, group_order))
biogeography <- candidates |> count(group, FR, present_FR, retained, name = "n_species")
habitats <- candidates |> filter(present_FR) |>
  count(group, HABITAT, habitat_status, retained, name = "n_species")
family_audit <- candidates |> filter(present_FR) |>
  count(group, ORDRE, FAMILLE, retained, name = "n_species")
# Show omitted Opisthopora families if the input changes. Do not silently add.
new_earthworm_families <- taxref_species |>
  filter(ORDRE == "Opisthopora", FR %in% status_FR,
         !FAMILLE %in% earthworm_families) |> count(FAMILLE)
qc <- tibble(
  check = c("Ten target groups", "Unique species IDs", "Accepted species only",
            "All selected species have accepted FR status", "No excluded habitat retained",
            "All selected IDs have accepted name in lookup", "No orphan synonym IDs",
            "Counts reconcile", "Diagnostic counts reproduced", "No new Opisthopora families"),
  pass = c(setequal(unique(TAXREF_FR_species$group), group_order),
           !anyDuplicated(TAXREF_FR_species$CD_REF),
           all(TAXREF_FR_species$RANG == "ES" & TAXREF_FR_species$CD_NOM == TAXREF_FR_species$CD_REF),
           all(TAXREF_FR_species$FR %in% status_FR),
           !any(TAXREF_FR_species$HABITAT %in% excluded_habitats),
           all(lookup$CD_REF %in% TAXREF_FR_synonyms$CD_REF[TAXREF_FR_synonyms$name_type == "Accepted"]),
           all(TAXREF_FR_synonyms$CD_REF %in% lookup$CD_REF),
           sum(summary_FR$n_FR) == nrow(TAXREF_FR_species) &&
             all(summary_FR$n_FR_before_habitat == summary_FR$n_FR + summary_FR$n_excluded_habitat),
           all(summary_FR$difference_from_diagnostic == 0),
           nrow(new_earthworm_families) == 0L)
)
qc$severity <- c(rep("error", 8), "warning", "warning")

# 6. Exports and provenance -------------------------------------------
write_csv <- function(x, directory, filename) {
  fwrite(x, file.path(directory, filename), sep = ",", na = "", bom = FALSE)
}
write_csv(summary_FR, table_dir, "TAXREF_FR_summary.csv")
write_csv(biogeography, table_dir, "TAXREF_FR_biogeography.csv")
write_csv(habitats, table_dir, "TAXREF_FR_habitats.csv")
write_csv(family_audit, table_dir, "TAXREF_FR_families.csv")
write_csv(qc, table_dir, "TAXREF_FR_QC.csv")
write_csv(new_earthworm_families, table_dir, "TAXREF_FR_unlisted_Opisthopora_families.csv")
if (any(!qc$pass[qc$severity == "error"])) stop("Critical QC failed; see TAXREF_FR_QC.csv")
if (any(!qc$pass[qc$severity == "warning"])) warning("Review diagnostic QC warnings.")
write_csv(TAXREF_FR_species, processed_dir, "TAXREF_FR_species.csv")
write_csv(TAXREF_FR_synonyms, processed_dir, "TAXREF_FR_synonyms.csv")
write_csv(candidates, processed_dir, "TAXREF_FR_candidates_audit.csv")
write_csv(ambiguous_names, processed_dir, "TAXREF_FR_ambiguous_names.csv")
saveRDS(list(species = TAXREF_FR_species, synonyms = TAXREF_FR_synonyms,
             summary = summary_FR, qc = qc),
        file.path(processed_dir, "TAXREF_FR.rds"))
metadata <- tibble(
  parameter = c("input_file", "input_md5", "run_date", "territory", "presence_statuses",
                "excluded_habitats", "unknown_habitat", "taxonomic_rank", "version_note"),
  value = c(taxref_file, unname(tools::md5sum(taxref_file)), as.character(Sys.Date()),
            "FR - metropolitan France", paste(status_FR, collapse = ";"),
            paste(excluded_habitats, collapse = ";"), "Retained and flagged", "ES",
            "Local filename retained; official TAXREF release must be checked against archive metadata")
)
write_csv(metadata, metadata_dir, "TAXREF_FR_metadata.csv")
writeLines(capture.output(sessionInfo()), file.path(metadata_dir, "TAXREF_FR_sessionInfo.txt"))

print(summary_FR, n = Inf, width = Inf)
print(qc, n = Inf)
message("National pool: ", nrow(TAXREF_FR_species), " species; ",
        nrow(TAXREF_FR_synonyms), " nomenclatural rows.")
message("Ambiguous name keys: ", nrow(ambiguous_names))
message("TAXREF national pool completed.")
