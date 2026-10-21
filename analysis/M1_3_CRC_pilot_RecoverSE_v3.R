#!/usr/bin/env Rscript

# =============================================================================
# M1_3_CRC_pilot_RecoverSE.R
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
# Module : M1.3 - CRC pilot Spatial EcoTyper recovery
#
# PURPOSE
#   Run the official SpatialEcoTyper::RecoverSE() default pretrained models
#   on CRC only, as a pilot before batch-processing the remaining cancer types.
#
# INPUTS
#   ./SE_metastasis/data/standardized/01_panCancer_LM/scRNA/by_cancer/CRC/
#       CRC_expression_X_genes_by_cells.rds
#       CRC_cell_metadata_with_SE.tsv.gz
#
# DESIGN
#   - Use author-processed /X expression AS-IS.
#   - Do NOT re-normalize or create a Seurat object.
#   - Only the 9 Spatial EcoTyper-eligible lineages are sent to RecoverSE().
#   - Non-eligible cells remain outside the recovery input and are preserved
#     separately in the merged metadata.
#   - Use the official default pretrained MERSCOPE models.
#   - Explicitly set min.score = 0.6 for high-confidence recovery.
#   - Keep InitSE, final SE, and PredScore at the cell level.
#
# OFFICIAL DEFAULT LINEAGES
#   B, CD4T, CD8T, NK, Plasma, Macrophage, DC, Fibroblast, Endothelial
#
# OUTPUTS
#   ./SE_metastasis/results/01_panCancer_LM/M1_SE_recovery/CRC/
#       CRC_SE_recovery_celllevel.tsv.gz
#       CRC_SE_recovery_celllevel.rds
#       CRC_cell_metadata_with_SE_recovery.tsv.gz
#       CRC_SE_sample_summary.tsv
#       CRC_SE_lineage_summary.tsv
#       CRC_SE_model_gene_overlap.tsv
#       CRC_SE_recovery_QC.tsv
#
#   ./SE_metastasis/reports/
#       M1_3_CRC_pilot_RecoverSE_report.txt
#
# REQUIRED PACKAGES
#   SpatialEcoTyper, data.table, Matrix
#
# INSTALL SpatialEcoTyper if needed:
#   if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#   BiocManager::install("digitalcytometry/spatialecotyper")
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

CANCER <- "CRC"

# Official tutorial/source uses unit-variance scaling during prediction.
SCALE_INPUT <- TRUE

# Explicit high-confidence threshold.
MIN_SCORE <- 0.60

# Chunk size used by RecoverSE/NMF prediction to control memory.
NCELL_PER_RUN <- 1000L

# Conservative CPU setting for a local workstation.
NCORES <- 4L

# If TRUE, overwrite existing pilot outputs.
OVERWRITE <- TRUE


# -----------------------------------------------------------------------------
# 1. PATHS
# -----------------------------------------------------------------------------

crc_dir <- file.path(
  project_dir,
  "data", "standardized", "01_panCancer_LM", "scRNA",
  "by_cancer", CANCER
)

expr_file <- file.path(
  crc_dir,
  paste0(CANCER, "_expression_X_genes_by_cells.rds")
)

meta_file <- file.path(
  crc_dir,
  paste0(CANCER, "_cell_metadata_with_SE.tsv.gz")
)

result_dir <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M1_SE_recovery", CANCER
)

report_dir <- file.path(project_dir, "reports")
log_dir <- file.path(project_dir, "logs")

dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

celllevel_tsv <- file.path(
  result_dir,
  paste0(CANCER, "_SE_recovery_celllevel.tsv.gz")
)

celllevel_rds <- file.path(
  result_dir,
  paste0(CANCER, "_SE_recovery_celllevel.rds")
)

merged_meta_file <- file.path(
  result_dir,
  paste0(CANCER, "_cell_metadata_with_SE_recovery.tsv.gz")
)

sample_summary_file <- file.path(
  result_dir,
  paste0(CANCER, "_SE_sample_summary.tsv")
)

lineage_summary_file <- file.path(
  result_dir,
  paste0(CANCER, "_SE_lineage_summary.tsv")
)

gene_overlap_file <- file.path(
  result_dir,
  paste0(CANCER, "_SE_model_gene_overlap.tsv")
)

qc_file <- file.path(
  result_dir,
  paste0(CANCER, "_SE_recovery_QC.tsv")
)

report_file <- file.path(
  report_dir,
  paste0("M1_3_", CANCER, "_pilot_RecoverSE_report.txt")
)

log_file <- file.path(
  log_dir,
  paste0("M1_3_", CANCER, "_pilot_RecoverSE.log")
)


# -----------------------------------------------------------------------------
# 2. PACKAGE + FILE CHECKS
# -----------------------------------------------------------------------------

required_pkgs <- c("SpatialEcoTyper", "data.table", "Matrix")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing required R package(s): ",
    paste(missing_pkgs, collapse = ", "),
    "\nIf SpatialEcoTyper is missing, install with:\n",
    'BiocManager::install("digitalcytometry/spatialecotyper")'
  )
}

for (p in c(expr_file, meta_file)) {
  if (!file.exists(p)) {
    stop("Required input file not found:\n", p)
  }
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

pct <- function(x, n) {
  if (n == 0) return(NA_real_)
  100 * x / n
}


# -----------------------------------------------------------------------------
# 3. READ CRC EXPRESSION + METADATA
# -----------------------------------------------------------------------------

log_msg("SpatialEcoTyper version: ",
        as.character(utils::packageVersion("SpatialEcoTyper")))

log_msg("Reading CRC expression matrix ...")
expr <- readRDS(expr_file)

if (!inherits(expr, "Matrix")) {
  stop("CRC expression object is not a Matrix-class sparse matrix.")
}

if (is.null(rownames(expr)) || is.null(colnames(expr))) {
  stop("Expression matrix must have both gene names and CellID column names.")
}

if (anyDuplicated(rownames(expr))) {
  stop("Expression matrix contains duplicated gene names.")
}

if (anyDuplicated(colnames(expr))) {
  stop("Expression matrix contains duplicated CellIDs.")
}

log_msg(
  "Expression matrix: ",
  format(nrow(expr), big.mark = ","), " genes x ",
  format(ncol(expr), big.mark = ","), " cells."
)

log_msg("Reading CRC cell metadata ...")
meta <- data.table::fread(
  meta_file,
  data.table = TRUE,
  showProgress = TRUE,
  na.strings = c("NA", "")
)

required_meta_cols <- c(
  "CellID", "PatientID", "SampleID", "CancerType", "DiseaseStatus",
  "SpatialEcoTyperCellType", "SE_eligible"
)

missing_meta <- setdiff(required_meta_cols, names(meta))
if (length(missing_meta) > 0) {
  stop(
    "Required columns missing from CRC metadata:\n",
    paste(missing_meta, collapse = "\n")
  )
}

if (anyDuplicated(meta$CellID)) {
  stop("CRC metadata contains duplicated CellID values.")
}

if (!all(colnames(expr) %in% meta$CellID)) {
  missing_ids <- setdiff(colnames(expr), meta$CellID)
  stop(
    "Some expression CellIDs are missing from metadata. Examples:\n",
    paste(utils::head(missing_ids, 10), collapse = "\n")
  )
}

# Reorder metadata to EXACT expression-column order.
meta <- meta[match(colnames(expr), CellID)]

if (!identical(meta$CellID, colnames(expr))) {
  stop("Failed to align CRC metadata to expression matrix column order.")
}

if (any(meta$CancerType != CANCER, na.rm = TRUE)) {
  stop("CRC metadata contains cells with CancerType != CRC.")
}

log_msg("Expression and metadata CellIDs aligned exactly.")


# -----------------------------------------------------------------------------
# 4. SELECT THE 9 ELIGIBLE LINEAGES
# -----------------------------------------------------------------------------

se_lineages <- c(
  "B", "CD4T", "CD8T", "NK", "Plasma",
  "Macrophage", "DC", "Fibroblast", "Endothelial"
)

eligible <- !is.na(meta$SE_eligible) &
  meta$SE_eligible &
  meta$SpatialEcoTyperCellType %in% se_lineages

n_total <- nrow(meta)
n_eligible <- sum(eligible)
n_noneligible <- n_total - n_eligible

if (n_eligible == 0) {
  stop("No Spatial EcoTyper-eligible CRC cells were found.")
}

eligible_meta <- meta[eligible]
normdata <- expr[, eligible, drop = FALSE]

ctann <- eligible_meta$SpatialEcoTyperCellType
names(ctann) <- eligible_meta$CellID

if (!identical(colnames(normdata), names(ctann))) {
  stop("Celltype annotation vector is not aligned to expression columns.")
}

lineage_counts_input <- data.table::data.table(
  SpatialEcoTyperCellType = se_lineages,
  nInputCells = vapply(
    se_lineages,
    function(z) sum(ctann == z),
    integer(1)
  )
)

log_msg(
  "CRC cells: total=", format(n_total, big.mark = ","),
  "; eligible=", format(n_eligible, big.mark = ","),
  " (", sprintf("%.1f", pct(n_eligible, n_total)), "%)",
  "; noneligible=", format(n_noneligible, big.mark = ","), "."
)

log_msg(
  "Input lineage counts: ",
  paste(
    paste0(
      lineage_counts_input$SpatialEcoTyperCellType, "=",
      lineage_counts_input$nInputCells
    ),
    collapse = "; "
  )
)


# -----------------------------------------------------------------------------
# 5. AUDIT DEFAULT MODEL + GENE OVERLAP
# -----------------------------------------------------------------------------

log_msg("Inspecting default Spatial EcoTyper MERSCOPE recovery models ...")

extdata_dir <- system.file("extdata", package = "SpatialEcoTyper")
wfiles <- list.files(
  extdata_dir,
  pattern = "MERSCOPE_W_v1.*\\.rds$",
  full.names = TRUE
)

if (length(wfiles) == 0) {
  stop(
    "Default MERSCOPE model files were not found in SpatialEcoTyper/extdata."
  )
}

Ws <- lapply(wfiles, readRDS)
names(Ws) <- gsub(".*v1_|\\.rds$", "", wfiles)

model_lineages <- names(Ws)
missing_default_models <- setdiff(
  unique(ctann),
  model_lineages
)

if (length(missing_default_models) > 0) {
  stop(
    "Eligible cell type(s) lack default model(s): ",
    paste(missing_default_models, collapse = ", ")
  )
}

gene_overlap <- data.table::rbindlist(
  lapply(intersect(se_lineages, model_lineages), function(ct) {
    model_features <- rownames(Ws[[ct]])
    model_genes <- unique(gsub("_.*", "", model_features))
    overlap <- intersect(model_genes, rownames(normdata))

    data.table::data.table(
      CellType = ct,
      ModelFeatures = length(model_features),
      ModelGenes = length(model_genes),
      QueryGenes = nrow(normdata),
      OverlapGenes = length(overlap),
      ModelGeneOverlapPct = 100 * length(overlap) / length(model_genes)
    )
  })
)

data.table::fwrite(
  gene_overlap,
  gene_overlap_file,
  sep = "\t",
  na = "NA",
  quote = FALSE
)

if (any(gene_overlap$OverlapGenes == 0)) {
  stop("At least one required lineage has zero gene overlap with its model.")
}

log_msg("Model/query gene overlap audit written: ", gene_overlap_file)


# -----------------------------------------------------------------------------
# 6. RUN RecoverSE
# -----------------------------------------------------------------------------

log_msg(
  "Running SpatialEcoTyper::RecoverSE() on CRC eligible cells ... ",
  "min.score=", MIN_SCORE,
  "; scale=", SCALE_INPUT,
  "; ncell.per.run=", NCELL_PER_RUN,
  "; ncores=", NCORES
)

start_time <- Sys.time()

sepreds <- SpatialEcoTyper::RecoverSE(
  dat = normdata,
  celltypes = ctann,
  scale = SCALE_INPUT,
  ncell.per.run = NCELL_PER_RUN,
  min.score = MIN_SCORE,
  ncores = NCORES
)

elapsed_min <- as.numeric(
  difftime(Sys.time(), start_time, units = "mins")
)

log_msg(
  "RecoverSE completed in ",
  sprintf("%.2f", elapsed_min),
  " minutes."
)


# -----------------------------------------------------------------------------
# 7. VALIDATE RecoverSE OUTPUT
# -----------------------------------------------------------------------------

required_pred_cols <- c("CID", "CellType", "InitSE", "SE", "PredScore")
missing_pred <- setdiff(required_pred_cols, names(sepreds))

if (length(missing_pred) > 0) {
  stop(
    "RecoverSE output is missing expected columns:\n",
    paste(missing_pred, collapse = "\n")
  )
}

sepreds <- data.table::as.data.table(sepreds)

if (nrow(sepreds) != n_eligible) {
  stop(
    "RecoverSE returned ", nrow(sepreds),
    " cells but ", n_eligible, " eligible cells were supplied."
  )
}

if (anyDuplicated(sepreds$CID)) {
  stop("RecoverSE output contains duplicated CID values.")
}

if (!setequal(sepreds$CID, eligible_meta$CellID)) {
  stop("RecoverSE output CID set does not match eligible CRC CellIDs.")
}

# Put predictions back into exact input order.
sepreds <- sepreds[match(eligible_meta$CellID, CID)]

if (!identical(sepreds$CID, eligible_meta$CellID)) {
  stop("Could not restore RecoverSE output to input cell order.")
}

# Enrich predictions with biological/sample metadata.
keep_meta_cols <- intersect(
  c(
    "CellID", "Dataset", "PatientID", "SampleID", "CancerType",
    "DiseaseStatus", "PairedStatus",
    "MajorCellType", "MinorCellType", "CellSubtype", "CellSubtypeID",
    "SpatialEcoTyperCellType"
  ),
  names(eligible_meta)
)

pred <- cbind(
  eligible_meta[, ..keep_meta_cols],
  sepreds[, .(InitSE, SE, PredScore)]
)

pred[, HighConfidence := PredScore >= MIN_SCORE]
pred[, RecoveredSE_specific := SE %in% paste0("SE", 1:9)]

# Save cell-level output.
data.table::fwrite(
  pred,
  celllevel_tsv,
  sep = "\t",
  na = "NA",
  quote = FALSE,
  compress = "gzip"
)

saveRDS(
  pred,
  celllevel_rds,
  compress = FALSE
)


# -----------------------------------------------------------------------------
# 8. MERGE RECOVERY BACK TO ALL CRC CELLS
# -----------------------------------------------------------------------------

log_msg("Merging SE recovery results back to all CRC cell metadata ...")

pred_for_merge <- pred[, .(
  CellID,
  InitSE,
  SE,
  PredScore,
  HighConfidence,
  RecoveredSE_specific
)]

meta_merged <- merge(
  meta,
  pred_for_merge,
  by = "CellID",
  all.x = TRUE,
  sort = FALSE
)

# Restore exact expression-column order after merge.
meta_merged <- meta_merged[match(colnames(expr), CellID)]

if (!identical(meta_merged$CellID, colnames(expr))) {
  stop("Merged CRC metadata lost expression-column order.")
}

# Distinguish cells that were biologically outside the 9-lineage input
# from eligible cells that RecoverSE classified as NonSE.
meta_merged[
  SE_eligible == FALSE | is.na(SE_eligible),
  `:=`(
    InitSE = NA_character_,
    SE = NA_character_,
    PredScore = NA_real_,
    HighConfidence = NA,
    RecoveredSE_specific = NA
  )
]

data.table::fwrite(
  meta_merged,
  merged_meta_file,
  sep = "\t",
  na = "NA",
  quote = FALSE,
  compress = "gzip"
)


# -----------------------------------------------------------------------------
# 9. LINEAGE-LEVEL QC
# -----------------------------------------------------------------------------

lineage_summary <- pred[
  ,
  .(
    nInputCells = .N,
    nRecoveredSE = sum(RecoveredSE_specific),
    RecoveredSE_pct = 100 * mean(RecoveredSE_specific),
    nFinalNonSE = sum(SE == "NonSE"),
    FinalNonSE_pct = 100 * mean(SE == "NonSE"),
    MedianPredScore = stats::median(PredScore, na.rm = TRUE),
    MeanPredScore = mean(PredScore, na.rm = TRUE),
    P25PredScore = as.numeric(stats::quantile(PredScore, 0.25, na.rm = TRUE)),
    P75PredScore = as.numeric(stats::quantile(PredScore, 0.75, na.rm = TRUE)),
    nSamples = data.table::uniqueN(SampleID),
    nPatients = data.table::uniqueN(PatientID)
  ),
  by = SpatialEcoTyperCellType
]

# Force official lineage order.
lineage_summary[
  ,
  SpatialEcoTyperCellType := factor(
    SpatialEcoTyperCellType,
    levels = se_lineages
  )
]
data.table::setorder(lineage_summary, SpatialEcoTyperCellType)
lineage_summary[
  ,
  SpatialEcoTyperCellType := as.character(SpatialEcoTyperCellType)
]

data.table::fwrite(
  lineage_summary,
  lineage_summary_file,
  sep = "\t",
  na = "NA",
  quote = FALSE
)


# -----------------------------------------------------------------------------
# 10. SAMPLE-LEVEL SE COMPOSITION / QC
# -----------------------------------------------------------------------------

# For each sample, summarize only the 9 eligible input lineages.
# Two denominators are intentionally retained:
#   A. nEligibleCells  -> fraction of all eligible TME cells assigned to each SE
#   B. nRecoveredSE    -> fraction among cells assigned to SE1-SE9 only
#
# This prevents predicted NonSE from being silently discarded.

sample_totals <- pred[
  ,
  .(
    nEligibleCells = .N,
    nRecoveredSE = sum(RecoveredSE_specific),
    nPredictedNonSE = sum(SE == "NonSE"),
    RecoveredSE_pct = 100 * mean(RecoveredSE_specific),
    MedianPredScore = stats::median(PredScore, na.rm = TRUE),
    nSpatialEcoTyperLineages = data.table::uniqueN(SpatialEcoTyperCellType)
  ),
  by = .(
    Dataset,
    PatientID,
    SampleID,
    CancerType,
    DiseaseStatus
  )
]

se_levels <- c(paste0("SE", 1:9), "NonSE")

sample_se_long <- pred[
  ,
  .(nCells = .N),
  by = .(
    Dataset,
    PatientID,
    SampleID,
    CancerType,
    DiseaseStatus,
    SE
  )
]

# Complete missing SE categories with zeros for each sample.
sample_keys <- unique(
  sample_totals[
    ,
    .(Dataset, PatientID, SampleID, CancerType, DiseaseStatus)
  ]
)

# Build the full Sample x SE grid explicitly.
# merge.data.table(..., by = NULL) is not supported by recent data.table
# versions, so expand SE levels within each sample key instead.
complete_grid <- sample_keys[
  ,
  .(SE = se_levels),
  by = .(Dataset, PatientID, SampleID, CancerType, DiseaseStatus)
]

sample_se_long <- merge(
  complete_grid,
  sample_se_long,
  by = c(
    "Dataset", "PatientID", "SampleID",
    "CancerType", "DiseaseStatus", "SE"
  ),
  all.x = TRUE,
  sort = FALSE
)
sample_se_long[is.na(nCells), nCells := 0L]

sample_se_long <- merge(
  sample_se_long,
  sample_totals,
  by = c(
    "Dataset", "PatientID", "SampleID",
    "CancerType", "DiseaseStatus"
  ),
  all.x = TRUE,
  sort = FALSE
)

sample_se_long[, Fraction_allEligible := nCells / nEligibleCells]
sample_se_long[
  ,
  Fraction_amongRecoveredSE := data.table::fifelse(
    SE != "NonSE" & nRecoveredSE > 0,
    nCells / nRecoveredSE,
    NA_real_
  )
]

# Wide sample-level table for downstream PT-HM analyses.
sample_se_wide <- data.table::dcast(
  sample_se_long,
  Dataset + PatientID + SampleID + CancerType + DiseaseStatus ~ SE,
  value.var = "Fraction_allEligible",
  fill = 0
)

sample_summary <- merge(
  sample_totals,
  sample_se_wide,
  by = c(
    "Dataset", "PatientID", "SampleID",
    "CancerType", "DiseaseStatus"
  ),
  all.x = TRUE,
  sort = FALSE
)

data.table::fwrite(
  sample_summary,
  sample_summary_file,
  sep = "\t",
  na = "NA",
  quote = FALSE
)


# -----------------------------------------------------------------------------
# 11. GLOBAL CRC PILOT QC
# -----------------------------------------------------------------------------

observed_final_se <- sort(unique(pred$SE))
observed_specific_se <- sort(
  unique(pred$SE[pred$RecoveredSE_specific])
)

qc <- data.table::data.table(
  Metric = c(
    "SpatialEcoTyper_version",
    "CRC_total_cells",
    "CRC_SE_eligible_cells",
    "CRC_noneligible_cells",
    "Eligible_fraction",
    "Input_genes",
    "Input_lineages_present",
    "RecoverSE_output_cells",
    "Recovered_SE_specific_cells",
    "Recovered_SE_specific_fraction",
    "Final_NonSE_cells_among_eligible",
    "Final_NonSE_fraction_among_eligible",
    "Median_PredScore",
    "MinScore_used",
    "Final_SE_labels_observed",
    "Specific_SE1_to_SE9_observed",
    "Runtime_minutes"
  ),
  Value = c(
    as.character(utils::packageVersion("SpatialEcoTyper")),
    n_total,
    n_eligible,
    n_noneligible,
    sprintf("%.6f", n_eligible / n_total),
    nrow(normdata),
    data.table::uniqueN(ctann),
    nrow(pred),
    sum(pred$RecoveredSE_specific),
    sprintf("%.6f", mean(pred$RecoveredSE_specific)),
    sum(pred$SE == "NonSE"),
    sprintf("%.6f", mean(pred$SE == "NonSE")),
    sprintf("%.6f", stats::median(pred$PredScore, na.rm = TRUE)),
    MIN_SCORE,
    paste(observed_final_se, collapse = ";"),
    paste(observed_specific_se, collapse = ";"),
    sprintf("%.3f", elapsed_min)
  )
)

data.table::fwrite(
  qc,
  qc_file,
  sep = "\t",
  na = "NA",
  quote = FALSE
)


# -----------------------------------------------------------------------------
# 12. TEXT REPORT
# -----------------------------------------------------------------------------

report_lines <- c(
  "M1.3 CRC PILOT SPATIAL ECOTYPER RECOVERY REPORT",
  paste0("Time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "PACKAGE",
  paste0(
    "SpatialEcoTyper version: ",
    as.character(utils::packageVersion("SpatialEcoTyper"))
  ),
  "",
  "INPUT",
  paste0("Expression: ", normalizePath(expr_file)),
  paste0("Metadata: ", normalizePath(meta_file)),
  paste0(
    "Expression dimensions: ",
    format(nrow(expr), big.mark = ","), " genes x ",
    format(ncol(expr), big.mark = ","), " cells"
  ),
  paste0("Total CRC cells: ", format(n_total, big.mark = ",")),
  paste0("SE-eligible CRC cells: ", format(n_eligible, big.mark = ",")),
  paste0(
    "Eligible fraction: ",
    sprintf("%.2f", pct(n_eligible, n_total)), "%"
  ),
  "",
  "RecoverSE SETTINGS",
  paste0("scale = ", SCALE_INPUT),
  paste0("min.score = ", MIN_SCORE),
  paste0("ncell.per.run = ", NCELL_PER_RUN),
  paste0("ncores = ", NCORES),
  paste0("runtime = ", sprintf("%.2f", elapsed_min), " minutes"),
  "",
  "FINAL ASSIGNMENT",
  paste0(
    "SE1-SE9 assigned: ",
    format(sum(pred$RecoveredSE_specific), big.mark = ","),
    " / ", format(n_eligible, big.mark = ","),
    " (", sprintf("%.2f", 100 * mean(pred$RecoveredSE_specific)), "%)"
  ),
  paste0(
    "Final NonSE among eligible cells: ",
    format(sum(pred$SE == "NonSE"), big.mark = ","),
    " (", sprintf("%.2f", 100 * mean(pred$SE == "NonSE")), "%)"
  ),
  paste0(
    "Median PredScore: ",
    sprintf("%.4f", stats::median(pred$PredScore, na.rm = TRUE))
  ),
  paste0(
    "Specific SE labels observed: ",
    paste(observed_specific_se, collapse = ", ")
  ),
  "",
  "LINEAGE QC",
  paste(capture.output(print(lineage_summary)), collapse = "\n"),
  "",
  "MODEL GENE OVERLAP",
  paste(capture.output(print(gene_overlap)), collapse = "\n"),
  "",
  "OUTPUTS",
  paste0("Cell-level TSV: ", celllevel_tsv),
  paste0("Cell-level RDS: ", celllevel_rds),
  paste0("Merged CRC metadata: ", merged_meta_file),
  paste0("Sample summary: ", sample_summary_file),
  paste0("Lineage summary: ", lineage_summary_file),
  paste0("Model gene overlap: ", gene_overlap_file),
  paste0("QC: ", qc_file),
  "",
  "NOTE",
  "Non-eligible cells were not sent to RecoverSE and therefore retain NA",
  "for recovery-specific fields in the merged metadata. This distinguishes",
  "cells outside the default 9-lineage reference from eligible cells that",
  "were predicted as final NonSE."
)

writeLines(report_lines, report_file, useBytes = TRUE)

log_msg("CRC pilot completed.")
log_msg("Report: ", report_file)
log_msg("QC: ", qc_file)
log_msg("Sample summary: ", sample_summary_file)

cat("\nDone.\n")
cat("Report: ", report_file, "\n", sep = "")
cat("QC: ", qc_file, "\n", sep = "")
cat("Sample summary: ", sample_summary_file, "\n", sep = "")
