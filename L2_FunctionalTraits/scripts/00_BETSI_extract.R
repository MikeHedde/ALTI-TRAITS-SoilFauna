# ============================================================
# ALTI-TRAITS - Soil Fauna
# PEPR SolsVivants - Task 1.3.3
# Deliverable L2
#
# 00 - BETSI extraction and data provenance
# ============================================================

# ---- Configuration -----------------------------------------

snapshot_date <- "2026-12-02"
refresh_betsi <- FALSE

raw_dir  <- "data/raw/BETSI"
meta_dir <- "data/metadata"

dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(meta_dir, recursive = TRUE, showWarnings = FALSE)

if (refresh_betsi) {
  snapshot_date <- format(Sys.Date(), "%Y-%m-%d")
}

snapshot_file <- file.path(
  raw_dir,
  paste0("BETSI_snapshot_", snapshot_date, ".rds")
)

# ---- Retrieve BETSI data -----------------------------------

if (refresh_betsi) {
  
  if (file.exists(snapshot_file)) {
    stop("Snapshot already exists: ", snapshot_file)
  }
  
  message("[1/3] Retrieving trait dictionary...")
  
  traits <- betsir::get_traits_tree()
  
  message("[2/3] Retrieving trait values...")
  
  values <- betsir::get_trait_values(verbose = TRUE)
  
  snapshot <- list(
    extraction_date = Sys.time(),
    betsir_version = packageVersion("betsir"),
    traits = traits,
    values = values
  )
  
  message("[3/3] Saving snapshot...")
  
  saveRDS(snapshot, snapshot_file)
  
} else {
  
  message("Loading existing BETSI snapshot...")
  
  if (!file.exists(snapshot_file)) {
    stop("Snapshot not found: ", snapshot_file)
  }
  
  snapshot <- readRDS(snapshot_file)
}

# ---- Validate snapshot -------------------------------------

stopifnot(
  all(c(
    "extraction_date",
    "betsir_version",
    "traits",
    "values"
  ) %in% names(snapshot)),
  is.data.frame(snapshot$values),
  all(c(
    "taxon_id",
    "rank",
    "trait_name",
    "raw_trait_value",
    "trait_coded_value"
  ) %in% names(snapshot$values))
)

traits <- snapshot$traits
values <- snapshot$values

# ---- Data provenance ---------------------------------------

metadata <- data.frame(
  dataset = "BETSI",
  website = "https://websie.cefe.cnrs.fr/betsi/",
  api = "https://websie.cefe.cnrs.fr/betsi-ws/api/",
  extraction_date = format(
    snapshot$extraction_date,
    tz = "UTC",
    usetz = TRUE
  ),
  extraction_method = "REST API via betsir",
  betsir_version = as.character(snapshot$betsir_version),
  exported_rows = nrow(values),
  exported_columns = ncol(values),
  file_size_MB = round(
    file.info(snapshot_file)$size / 1024^2, 2
  ),
  local_file = snapshot_file,
  official_release_doi = NA_character_,
  sha256 = digest::digest(
    file = snapshot_file,
    algo = "sha256"
  )
)

write.csv(
  metadata,
  file.path(
    meta_dir,
    paste0("BETSI_snapshot_", snapshot_date, ".csv")
  ),
  row.names = FALSE
)

# ---- Summary -----------------------------------------------

print(metadata)

message("BETSI snapshot successfully validated.")
message("Exported rows: ", nrow(values))
message("Exported columns: ", ncol(values))
