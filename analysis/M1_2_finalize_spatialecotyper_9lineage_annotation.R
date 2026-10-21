#!/usr/bin/env Rscript

# =============================================================================
# M1_2_finalize_spatialecotyper_9lineage_annotation.R
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
# Module : M1.2 - Finalize 9-lineage Spatial EcoTyper annotation
#
# PURPOSE
#   1) Read the hierarchy audit table from M1.1
#   2) Resolve the reviewed monocyte rows to the Spatial EcoTyper lineage
#      "Macrophage" (because the SE reference groups macrophages + monocytes)
#   3) Append final 9-lineage annotation columns to the master cell metadata
#   4) Write a finalized hierarchy mapping table
#   5) Write an updated master cell metadata table with Spatial EcoTyper fields
#   6) Optionally propagate the new annotation to each by-cancer cell metadata file
#
# INPUT
#   ./SE_metastasis/metadata/harmonized/01_panCancer_LM/cell_metadata_master.tsv.gz
#   ./SE_metastasis/metadata/review/01_panCancer_LM/M1_1_celltype_hierarchy_audit.tsv
#
# OUTPUT
#   ./SE_metastasis/metadata/harmonized/01_panCancer_LM/
#       SpatialEcoTyper_9lineage_hierarchy_mapping.tsv
#       cell_metadata_master_with_SE.tsv.gz
#       SpatialEcoTyper_9lineage_summary.tsv
#
#   ./SE_metastasis/data/standardized/01_panCancer_LM/scRNA/by_cancer/*/
#       <CancerType>_cell_metadata_with_SE.tsv.gz
#
# REQUIRED PACKAGE
#   install.packages("data.table")
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Settings
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"
OVERWRITE <- TRUE

# If TRUE, create per-cancer cell metadata files with the appended SE columns.
PROPAGATE_TO_BY_CANCER <- TRUE

# 9 allowed lineages + NonSE for cells outside the default SE input universe.
allowed_se_levels <- c(
  "B", "CD4T", "CD8T", "NK", "Plasma",
  "Macrophage", "DC", "Fibroblast", "Endothelial", "NonSE"
)


# -----------------------------------------------------------------------------
# 1. Paths
# -----------------------------------------------------------------------------

cell_master_file <- file.path(
  project_dir, "metadata", "harmonized", "01_panCancer_LM",
  "cell_metadata_master.tsv.gz"
)

audit_file <- file.path(
  project_dir, "metadata", "review", "01_panCancer_LM",
  "M1_1_celltype_hierarchy_audit.tsv"
)

harmonized_dir <- file.path(
  project_dir, "metadata", "harmonized", "01_panCancer_LM"
)
dir.create(harmonized_dir, recursive = TRUE, showWarnings = FALSE)

out_mapping_file <- file.path(
  harmonized_dir, "SpatialEcoTyper_9lineage_hierarchy_mapping.tsv"
)

out_cell_master_file <- file.path(
  harmonized_dir, "cell_metadata_master_with_SE.tsv.gz"
)

out_summary_file <- file.path(
  harmonized_dir, "SpatialEcoTyper_9lineage_summary.tsv"
)

report_dir <- file.path(project_dir, "reports")
log_dir <- file.path(project_dir, "logs")
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

report_file <- file.path(report_dir, "M1_2_finalize_spatialecotyper_9lineage_annotation.txt")
log_file <- file.path(log_dir, "M1_2_finalize_spatialecotyper_9lineage_annotation.log")

by_cancer_root <- file.path(
  project_dir, "data", "standardized", "01_panCancer_LM", "scRNA", "by_cancer"
)


# -----------------------------------------------------------------------------
# 2. Checks + helpers
# -----------------------------------------------------------------------------

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop('Package "data.table" is required. Install with install.packages("data.table").')
}

for (p in c(cell_master_file, audit_file)) {
  if (!file.exists(p)) stop("Required input file not found: ", p)
}

if (file.exists(log_file) && OVERWRITE) file.remove(log_file)

log_msg <- function(...) {
  txt <- paste0(...)
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  line <- paste0("[", stamp, "] ", txt)
  message(line)
  cat(line, "\n", file = log_file, append = TRUE)
}

collapse_unique <- function(x) {
  x <- unique(as.character(x[!is.na(x)]))
  x <- x[nzchar(x)]
  if (length(x) == 0) return(NA_character_)
  paste(sort(x), collapse = ";")
}


# -----------------------------------------------------------------------------
# 3. Read files
# -----------------------------------------------------------------------------

log_msg("Reading master cell metadata ...")
cell <- data.table::fread(
  cell_master_file,
  data.table = TRUE,
  showProgress = TRUE,
  na.strings = c("NA", "")
)

log_msg("Reading hierarchy audit table ...")
audit <- data.table::fread(
  audit_file,
  data.table = TRUE,
  showProgress = TRUE,
  na.strings = c("NA", "")
)

required_cell_cols <- c(
  "CellID", "CancerType", "SampleID", "PatientID",
  "MajorCellType", "MinorCellType", "CellSubtype", "CellSubtypeID"
)

required_audit_cols <- c(
  "MajorCellType", "MinorCellType", "CellSubtype", "CellSubtypeID",
  "SpatialEcoTyperCellType_candidate", "SE_eligible_candidate",
  "MappingBasis", "MappingConfidence", "ManualReviewRequired", "ReviewReason"
)

missing_cell <- setdiff(required_cell_cols, names(cell))
missing_audit <- setdiff(required_audit_cols, names(audit))

if (length(missing_cell) > 0) {
  stop("Missing columns in cell metadata:\n", paste(missing_cell, collapse = "\n"))
}
if (length(missing_audit) > 0) {
  stop("Missing columns in audit table:\n", paste(missing_audit, collapse = "\n"))
}


# -----------------------------------------------------------------------------
# 4. Finalize hierarchy mapping
# -----------------------------------------------------------------------------

log_msg("Finalizing hierarchy mapping ...")

mapping <- data.table::copy(audit)

mapping[, SpatialEcoTyperCellType := SpatialEcoTyperCellType_candidate]
mapping[, SE_eligible := SE_eligible_candidate]
mapping[, SpatialEcoTyper_mapping_basis := MappingBasis]
mapping[, SpatialEcoTyper_mapping_confidence := MappingConfidence]

# Resolve all Review rows explicitly.
review_rows <- mapping$SpatialEcoTyperCellType_candidate == "Review"

if (any(review_rows)) {
  log_msg("Resolving review rows ...")

  # Current audit showed the review rows are all monocyte states.
  mono_rows <- review_rows &
    mapping$MajorCellType == "Monocyte" &
    mapping$MinorCellType == "Monocyte"

  mapping[
    mono_rows,
    `:=`(
      SpatialEcoTyperCellType = "Macrophage",
      SE_eligible = TRUE,
      SpatialEcoTyper_mapping_basis = "Manual_resolution_Monocyte_to_Macrophage",
      SpatialEcoTyper_mapping_confidence = "high",
      ManualReviewRequired = FALSE,
      ReviewReason = "Resolved: Spatial EcoTyper macrophage lineage includes monocytes"
    )
  ]

  # If any review rows remain after the explicit resolution, stop.
  unresolved_after <- mapping[
    SpatialEcoTyperCellType_candidate == "Review" & ManualReviewRequired == TRUE
  ]

  if (nrow(unresolved_after) > 0) {
    stop(
      "Unresolved review rows remain after manual-resolution logic.\n",
      "Please inspect these rows before proceeding."
    )
  }
}

# Convert NonSE rows to final form if needed.
mapping[
  SpatialEcoTyperCellType_candidate == "NonSE",
  `:=`(
    SpatialEcoTyperCellType = "NonSE",
    SE_eligible = FALSE
  )
]

# Safety checks.
if (any(is.na(mapping$SpatialEcoTyperCellType))) {
  stop("Some hierarchy rows still have NA SpatialEcoTyperCellType.")
}

bad_levels <- setdiff(unique(mapping$SpatialEcoTyperCellType), allowed_se_levels)
if (length(bad_levels) > 0) {
  stop(
    "Unexpected finalized SpatialEcoTyperCellType values:\n",
    paste(bad_levels, collapse = "\n")
  )
}

if (anyDuplicated(mapping[, .(MajorCellType, MinorCellType, CellSubtype, CellSubtypeID)])) {
  stop("Hierarchy mapping is not unique on Major-Minor-Subtype-SubtypeID.")
}


# -----------------------------------------------------------------------------
# 5. Append final SE fields to master cell metadata
# -----------------------------------------------------------------------------

log_msg("Appending Spatial EcoTyper lineage fields to cell metadata ...")

join_key <- c("MajorCellType", "MinorCellType", "CellSubtype", "CellSubtypeID")

map_keep <- mapping[, .(
  MajorCellType, MinorCellType, CellSubtype, CellSubtypeID,
  SpatialEcoTyperCellType,
  SE_eligible,
  SpatialEcoTyper_mapping_basis,
  SpatialEcoTyper_mapping_confidence
)]

cell2 <- merge(
  cell,
  map_keep,
  by = join_key,
  all.x = TRUE,
  sort = FALSE
)

if (nrow(cell2) != nrow(cell)) {
  stop("Row count changed after joining finalized SE mapping to cell metadata.")
}

if (any(is.na(cell2$SpatialEcoTyperCellType))) {
  bad <- unique(cell2[is.na(SpatialEcoTyperCellType),
                      paste(MajorCellType, MinorCellType, CellSubtype, CellSubtypeID, sep = " | ")])
  stop(
    "Some cells failed to receive a final SpatialEcoTyperCellType mapping.\n",
    "Examples:\n", paste(utils::head(bad, 10), collapse = "\n")
  )
}

# Add a compact eligibility label for convenience.
cell2[, SE_input_status := data.table::fifelse(
  SE_eligible, "Eligible", "NonSE"
)]

# Reorder columns: keep original key biology columns visible, append new SE fields nearby.
preferred_front <- c(
  "CellID", "H5AD_row_1based",
  "Dataset", "PatientID", "SampleID", "SampleAccession",
  "CancerType", "PrimaryOrigin", "TissueSite", "DiseaseStatus",
  "MetastaticOrgan", "PairedStatus",
  "MajorCellType", "MinorCellType", "CellSubtype", "CellSubtypeID",
  "SpatialEcoTyperCellType", "SE_eligible", "SE_input_status",
  "SpatialEcoTyper_mapping_basis", "SpatialEcoTyper_mapping_confidence"
)
preferred_front <- preferred_front[preferred_front %in% names(cell2)]
data.table::setcolorder(cell2, c(preferred_front, setdiff(names(cell2), preferred_front)))


# -----------------------------------------------------------------------------
# 6. Write finalized outputs
# -----------------------------------------------------------------------------

log_msg("Writing finalized hierarchy mapping ...")
data.table::fwrite(
  mapping,
  out_mapping_file,
  sep = "\t",
  na = "NA",
  quote = FALSE
)

log_msg("Writing updated master cell metadata with SE fields ...")
data.table::fwrite(
  cell2,
  out_cell_master_file,
  sep = "\t",
  na = "NA",
  quote = FALSE,
  compress = "gzip"
)

# Summary by final SE lineage
summary_dt <- cell2[
  ,
  .(
    nCells = .N,
    nSamples = data.table::uniqueN(SampleID),
    nPatients = data.table::uniqueN(PatientID),
    nCancerTypes = data.table::uniqueN(CancerType),
    CancerTypes = collapse_unique(CancerType),
    nCells_PT = sum(DiseaseStatus == "PT", na.rm = TRUE),
    nCells_HM = sum(DiseaseStatus == "HM", na.rm = TRUE),
    nCells_PN = sum(DiseaseStatus == "PN", na.rm = TRUE),
    nCells_NT = sum(DiseaseStatus %in% c("NT", "NN"), na.rm = TRUE)
  ),
  by = .(SpatialEcoTyperCellType, SE_eligible)
]

data.table::setorder(summary_dt, -SE_eligible, SpatialEcoTyperCellType)

log_msg("Writing SE lineage summary ...")
data.table::fwrite(
  summary_dt,
  out_summary_file,
  sep = "\t",
  na = "NA",
  quote = FALSE
)


# -----------------------------------------------------------------------------
# 7. Propagate to per-cancer cell metadata
# -----------------------------------------------------------------------------

if (PROPAGATE_TO_BY_CANCER) {
  log_msg("Propagating SE fields to by-cancer cell metadata files ...")

  cancer_dirs <- list.dirs(by_cancer_root, full.names = TRUE, recursive = FALSE)

  for (cdir in cancer_dirs) {
    cancer <- basename(cdir)

    in_file <- file.path(cdir, paste0(cancer, "_cell_metadata.tsv.gz"))
    out_file <- file.path(cdir, paste0(cancer, "_cell_metadata_with_SE.tsv.gz"))

    if (!file.exists(in_file)) {
      log_msg("Skipping ", cancer, ": source file not found -> ", in_file)
      next
    }

    cmeta <- data.table::fread(
      in_file,
      data.table = TRUE,
      showProgress = FALSE,
      na.strings = c("NA", "")
    )

    if (!"CellID" %in% names(cmeta)) {
      stop("CellID is missing in by-cancer metadata file: ", in_file)
    }

    add_cols <- cell2[, .(
      CellID,
      SpatialEcoTyperCellType,
      SE_eligible,
      SE_input_status,
      SpatialEcoTyper_mapping_basis,
      SpatialEcoTyper_mapping_confidence
    )]

    cmeta2 <- merge(
      cmeta,
      add_cols,
      by = "CellID",
      all.x = TRUE,
      sort = FALSE
    )

    if (nrow(cmeta2) != nrow(cmeta)) {
      stop("Row count changed after adding SE columns to: ", in_file)
    }

    if (any(is.na(cmeta2$SpatialEcoTyperCellType))) {
      stop("Some cells in ", cancer, " did not receive SE lineage annotation.")
    }

    data.table::fwrite(
      cmeta2,
      out_file,
      sep = "\t",
      na = "NA",
      quote = FALSE,
      compress = "gzip"
    )

    log_msg("Written: ", out_file)
  }
}


# -----------------------------------------------------------------------------
# 8. Report
# -----------------------------------------------------------------------------

report_lines <- c(
  "M1.2 FINALIZE SPATIALECOTYPER 9-LINEAGE ANNOTATION",
  paste0("Time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "INPUTS",
  paste0("Cell metadata master: ", normalizePath(cell_master_file)),
  paste0("Hierarchy audit table: ", normalizePath(audit_file)),
  "",
  "FINAL DECISIONS",
  "1. All hierarchy rows received a final SpatialEcoTyperCellType.",
  "2. Review rows were resolved by mapping Monocyte states to Macrophage.",
  "3. NonSE rows remain outside the default 9-lineage SE input universe.",
  "",
  "OUTPUTS",
  paste0("Finalized hierarchy mapping: ", out_mapping_file),
  paste0("Updated master cell metadata: ", out_cell_master_file),
  paste0("Lineage summary: ", out_summary_file),
  "",
  "FINAL LINEAGE SUMMARY",
  paste(capture.output(print(summary_dt)), collapse = "\n"),
  "",
  paste0("Propagate to by-cancer metadata: ", PROPAGATE_TO_BY_CANCER),
  "",
  "NOTE",
  "This step creates a finalized nomenclature-harmonized SE lineage field only.",
  "It does not run Spatial EcoTyper yet."
)

writeLines(report_lines, report_file, useBytes = TRUE)

log_msg("M1.2 completed.")
log_msg("Report: ", report_file)
log_msg("Finalized mapping: ", out_mapping_file)
log_msg("Updated master cell metadata: ", out_cell_master_file)
log_msg("Summary: ", out_summary_file)

cat("\nDone.\n")
cat("Finalized hierarchy mapping: ", out_mapping_file, "\n", sep = "")
cat("Updated master cell metadata: ", out_cell_master_file, "\n", sep = "")
cat("Summary: ", out_summary_file, "\n", sep = "")
