#!/usr/bin/env Rscript

# =============================================================================
# M1_1_build_celltype_hierarchy_audit.R
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
# Module : M1.1 - Cell-type hierarchy mapping audit
#
# PURPOSE
#   Build ONE exact audit table from the harmonized scPLM cell metadata.
#   Each row = one unique MajorCellType -> MinorCellType -> CellSubtype ->
#              CellSubtypeID hierarchy.
#
#   The table contains:
#     - hierarchy labels
#     - cell/sample/patient/dataset/cancer counts
#     - PT/HM/PN/NT cell counts
#     - a CONSERVATIVE candidate mapping to the 9 Spatial EcoTyper lineages
#     - mapping basis / confidence / manual-review flag
#
# IMPORTANT
#   - No expression matrix is read.
#   - No H5AD file is read.
#   - No cell annotation is overwritten.
#   - This is an AUDIT table, not the final mapping table.
#   - Ambiguous lineages (notably Monocyte and MAIT) are deliberately marked
#     for manual review rather than forced into a Spatial EcoTyper lineage.
#
# INPUT
#   ./SE_metastasis/metadata/harmonized/01_panCancer_LM/
#       cell_metadata_master.tsv.gz
#
# OUTPUT
#   ./SE_metastasis/metadata/review/01_panCancer_LM/
#       M1_1_celltype_hierarchy_audit.tsv
#
# REQUIRED PACKAGE
#   install.packages("data.table")
# =============================================================================


# -----------------------------------------------------------------------------
# 0. Paths
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

input_file <- file.path(
  project_dir,
  "metadata", "harmonized", "01_panCancer_LM",
  "cell_metadata_master.tsv.gz"
)

output_dir <- file.path(
  project_dir,
  "metadata", "review", "01_panCancer_LM"
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

output_file <- file.path(
  output_dir,
  "M1_1_celltype_hierarchy_audit.tsv"
)

summary_file <- file.path(
  output_dir,
  "M1_1_celltype_hierarchy_audit_summary.txt"
)


# -----------------------------------------------------------------------------
# 1. Checks
# -----------------------------------------------------------------------------

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop('Package "data.table" is required. Install with install.packages("data.table").')
}

if (!file.exists(input_file)) {
  stop(
    "Input file not found:\n", input_file,
    "\nRun from the directory containing the SE_metastasis folder."
  )
}

cat("Reading cell metadata...\n")
cell <- data.table::fread(
  input_file,
  data.table = TRUE,
  showProgress = TRUE,
  na.strings = c("NA", "")
)

required_cols <- c(
  "CellID", "Dataset", "PatientID", "SampleID", "CancerType",
  "DiseaseStatus", "MajorCellType", "MinorCellType",
  "CellSubtype", "CellSubtypeID"
)

missing_cols <- setdiff(required_cols, names(cell))
if (length(missing_cols) > 0) {
  stop(
    "Required columns are missing:\n",
    paste(missing_cols, collapse = "\n")
  )
}


# -----------------------------------------------------------------------------
# 2. Spatial EcoTyper target lineages
# -----------------------------------------------------------------------------

se_lineages <- c(
  "B", "CD4T", "CD8T", "NK", "Plasma",
  "Macrophage", "DC", "Fibroblast", "Endothelial"
)

# Conservative minor-level rescue rules.
# These are used only if MajorCellType itself is not already one of the 9
# Spatial EcoTyper lineages.
minor_to_se <- c(
  # CD8 lineage
  "CD8T"   = "CD8T",
  "CD8Tem" = "CD8T",
  "CD8Trm" = "CD8T",
  "CD8Tex" = "CD8T",

  # CD4 lineage
  "CD4T"  = "CD4T",
  "CD4Tn" = "CD4T",
  "CD4Tm" = "CD4T",
  "Th1"   = "CD4T",
  "Th17"  = "CD4T",
  "Treg"  = "CD4T",

  # B / plasma / NK
  "B"      = "B",
  "Plasma" = "Plasma",
  "NK"     = "NK",

  # Myeloid
  "Macrophage" = "Macrophage",
  "cDC1"       = "DC",
  "cDC2"       = "DC",
  "pDC"        = "DC",

  # Stromal / vascular
  "Endothelial" = "Endothelial",
  "LSEC"        = "Endothelial",
  "Fibroblast"  = "Fibroblast",
  "apCAF"       = "Fibroblast",
  "iCAF"        = "Fibroblast",
  "myCAF"       = "Fibroblast"
)

# Explicitly non-SE lineages in the current default 9-lineage reference.
# They are not biologically unimportant; they are simply outside the default
# Spatial EcoTyper lineage set used for SE recovery.
obvious_nonse_minor <- c(
  "Neutrophil", "Mast",
  "Epithelial", "Hepatocyte", "Endocrine",
  "Pericyte", "Melanocyte", "Acinar", "Photoreceptor"
)

# Deliberately ambiguous for this interface. Do not force-map in the audit step.
manual_review_minor <- c("Monocyte", "MAIT")


# -----------------------------------------------------------------------------
# 3. Aggregate exact hierarchy
# -----------------------------------------------------------------------------

cat("Building unique Major-Minor-Subtype hierarchy...\n")

# Helper for stable collapsed values.
collapse_unique <- function(x) {
  x <- unique(as.character(x[!is.na(x)]))
  x <- x[nzchar(x)]
  if (length(x) == 0) return(NA_character_)
  paste(sort(x), collapse = ";")
}

# Cell counts by disease status are useful for checking whether a subtype is
# represented in both PT and HM rather than being driven by only one context.
audit <- cell[
  ,
  .(
    nCells = .N,
    nSamples = data.table::uniqueN(SampleID),
    nPatients = data.table::uniqueN(PatientID),
    nDatasets = data.table::uniqueN(Dataset),
    nCancerTypes = data.table::uniqueN(CancerType),
    CancerTypes = collapse_unique(CancerType),
    Datasets = collapse_unique(Dataset),

    nCells_PT = sum(DiseaseStatus == "PT", na.rm = TRUE),
    nCells_HM = sum(DiseaseStatus == "HM", na.rm = TRUE),
    nCells_PN = sum(DiseaseStatus == "PN", na.rm = TRUE),
    nCells_NT = sum(DiseaseStatus %in% c("NT", "NN"), na.rm = TRUE),

    nSamples_PT = data.table::uniqueN(SampleID[DiseaseStatus == "PT"]),
    nSamples_HM = data.table::uniqueN(SampleID[DiseaseStatus == "HM"])
  ),
  by = .(
    MajorCellType,
    MinorCellType,
    CellSubtype,
    CellSubtypeID
  )
]


# -----------------------------------------------------------------------------
# 4. Candidate Spatial EcoTyper mapping
# -----------------------------------------------------------------------------

# Initialize audit fields.
audit[, SpatialEcoTyperCellType_candidate := NA_character_]
audit[, SE_eligible_candidate := NA]
audit[, MappingBasis := NA_character_]
audit[, MappingConfidence := NA_character_]
audit[, ManualReviewRequired := FALSE]
audit[, ReviewReason := NA_character_]

# Rule 1: Major itself exactly matches one of the 9 target lineages.
audit[
  MajorCellType %in% se_lineages,
  `:=`(
    SpatialEcoTyperCellType_candidate = MajorCellType,
    SE_eligible_candidate = TRUE,
    MappingBasis = "MajorCellType_exact",
    MappingConfidence = "high"
  )
]

# Rule 2: Major is not directly usable, but Minor has an unambiguous rescue rule.
minor_rescue_rows <- is.na(audit$SpatialEcoTyperCellType_candidate) &
  audit$MinorCellType %in% names(minor_to_se)

audit[
  minor_rescue_rows,
  `:=`(
    SpatialEcoTyperCellType_candidate = unname(minor_to_se[MinorCellType]),
    SE_eligible_candidate = TRUE,
    MappingBasis = "MinorCellType_rescue",
    MappingConfidence = "high"
  )
]

# Rule 3: obvious non-SE compartments.
nonse_rows <- is.na(audit$SpatialEcoTyperCellType_candidate) &
  audit$MinorCellType %in% obvious_nonse_minor

audit[
  nonse_rows,
  `:=`(
    SpatialEcoTyperCellType_candidate = "NonSE",
    SE_eligible_candidate = FALSE,
    MappingBasis = "Outside_default_9_lineages",
    MappingConfidence = "high",
    ManualReviewRequired = FALSE,
    ReviewReason = "Outside the default Spatial EcoTyper 9-lineage reference"
  )
]

# Rule 4: intentionally unresolved lineages.
review_rows <- is.na(audit$SpatialEcoTyperCellType_candidate) &
  audit$MinorCellType %in% manual_review_minor

audit[
  review_rows,
  `:=`(
    SpatialEcoTyperCellType_candidate = "Review",
    SE_eligible_candidate = NA,
    MappingBasis = "Manual_review",
    MappingConfidence = "unresolved",
    ManualReviewRequired = TRUE,
    ReviewReason = data.table::fcase(
      MinorCellType == "Monocyte",
      "Do not automatically collapse Monocyte into Macrophage before checking the Spatial EcoTyper reference/interface",
      MinorCellType == "MAIT",
      "MAIT is not a named lineage in the default 9-lineage reference; do not force into NK or CD8T",
      default = "Manual review required"
    )
  )
]

# Rule 5: anything not covered above remains unresolved.
unresolved_rows <- is.na(audit$SpatialEcoTyperCellType_candidate)

audit[
  unresolved_rows,
  `:=`(
    SpatialEcoTyperCellType_candidate = "Review",
    SE_eligible_candidate = NA,
    MappingBasis = "Manual_review",
    MappingConfidence = "unresolved",
    ManualReviewRequired = TRUE,
    ReviewReason = "No conservative automatic mapping rule matched"
  )
]


# -----------------------------------------------------------------------------
# 5. Additional audit flags
# -----------------------------------------------------------------------------

# Flag very rare subtypes. This does NOT exclude them; it only helps manual QC.
audit[, RareSubtypeFlag := nCells < 100]

# Flag absence from either PT or HM among metastatic comparisons.
audit[, PT_HM_coverage := data.table::fcase(
  nCells_PT > 0 & nCells_HM > 0, "Both_PT_and_HM",
  nCells_PT > 0 & nCells_HM == 0, "PT_only",
  nCells_PT == 0 & nCells_HM > 0, "HM_only",
  default = "Neither_PT_nor_HM"
)]

# Make the hierarchy visually sortable.
se_order <- c(
  "B", "Plasma", "CD4T", "CD8T", "NK",
  "Macrophage", "DC", "Fibroblast", "Endothelial",
  "Review", "NonSE"
)
audit[, SE_sort := match(SpatialEcoTyperCellType_candidate, se_order)]
audit[is.na(SE_sort), SE_sort := 999L]

data.table::setorder(
  audit,
  SE_sort,
  MajorCellType,
  MinorCellType,
  CellSubtype,
  CellSubtypeID
)
audit[, SE_sort := NULL]

# Final column order.
final_cols <- c(
  "MajorCellType", "MinorCellType", "CellSubtype", "CellSubtypeID",
  "SpatialEcoTyperCellType_candidate", "SE_eligible_candidate",
  "MappingBasis", "MappingConfidence", "ManualReviewRequired", "ReviewReason",
  "nCells", "nSamples", "nPatients", "nDatasets", "nCancerTypes",
  "nCells_PT", "nCells_HM", "nCells_PN", "nCells_NT",
  "nSamples_PT", "nSamples_HM", "PT_HM_coverage", "RareSubtypeFlag",
  "CancerTypes", "Datasets"
)
data.table::setcolorder(audit, final_cols)


# -----------------------------------------------------------------------------
# 6. Save the ONE hierarchy audit table
# -----------------------------------------------------------------------------

cat("Writing audit table...\n")
data.table::fwrite(
  audit,
  output_file,
  sep = "\t",
  na = "NA",
  quote = FALSE
)


# -----------------------------------------------------------------------------
# 7. Short summary
# -----------------------------------------------------------------------------

major_n <- data.table::uniqueN(audit$MajorCellType)
minor_n <- data.table::uniqueN(audit$MinorCellType)
subtype_n <- data.table::uniqueN(audit$CellSubtype)
subtype_id_n <- data.table::uniqueN(audit$CellSubtypeID)

mapping_summary <- audit[
  ,
  .(
    nSubtypeRows = .N,
    nCells = sum(nCells),
    nSamples = data.table::uniqueN(unlist(strsplit(
      paste(Datasets, collapse = ";"), ";", fixed = TRUE
    )))
  ),
  by = SpatialEcoTyperCellType_candidate
]

summary_lines <- c(
  "M1.1 CELL-TYPE HIERARCHY AUDIT SUMMARY",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  paste0("Input cells: ", format(nrow(cell), big.mark = ",")),
  paste0("Unique MajorCellType: ", major_n),
  paste0("Unique MinorCellType: ", minor_n),
  paste0("Unique CellSubtype: ", subtype_n),
  paste0("Unique CellSubtypeID: ", subtype_id_n),
  paste0("Hierarchy rows: ", nrow(audit)),
  paste0("Manual-review rows: ", sum(audit$ManualReviewRequired)),
  "",
  "Candidate mapping summary:",
  paste(capture.output(print(mapping_summary)), collapse = "\n"),
  "",
  "IMPORTANT:",
  "This is an audit table only. Do not append these candidate mappings to the",
  "master cell metadata until the manual-review rows have been checked.",
  "",
  paste0("Audit table: ", output_file)
)

writeLines(summary_lines, summary_file, useBytes = TRUE)

cat("\nDone.\n")
cat("Audit table: ", output_file, "\n", sep = "")
cat("Summary: ", summary_file, "\n", sep = "")
cat("Manual-review rows: ", sum(audit$ManualReviewRequired), "\n", sep = "")
