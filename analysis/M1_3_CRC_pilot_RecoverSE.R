#!/usr/bin/env Rscript

# =============================================================================
# M1_3b_CRC_resume_after_RecoverSE.R
# Resume CRC pilot AFTER RecoverSE has already completed successfully.
#
# This script avoids rerunning RecoverSE. It reads the already-saved
# CRC_SE_recovery_celllevel.rds and continues with:
#   - merge back to all CRC metadata
#   - lineage QC
#   - sample-level SE summary
#   - global CRC QC
#   - final report
# =============================================================================

project_dir <- "./SE_metastasis"
CANCER <- "CRC"
MIN_SCORE <- 0.60

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop('Package "data.table" is required.')
}

crc_dir <- file.path(
  project_dir, "data", "standardized", "01_panCancer_LM", "scRNA",
  "by_cancer", CANCER
)

result_dir <- file.path(
  project_dir, "results", "01_panCancer_LM", "M1_SE_recovery", CANCER
)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

report_dir <- file.path(project_dir, "reports")
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

meta_file <- file.path(crc_dir, "CRC_cell_metadata_with_SE.tsv.gz")
celllevel_rds <- file.path(result_dir, "CRC_SE_recovery_celllevel.rds")
merged_meta_file <- file.path(result_dir, "CRC_cell_metadata_with_SE_recovery.tsv.gz")
sample_summary_file <- file.path(result_dir, "CRC_SE_sample_summary.tsv")
lineage_summary_file <- file.path(result_dir, "CRC_SE_lineage_summary.tsv")
qc_file <- file.path(result_dir, "CRC_SE_recovery_QC.tsv")
report_file <- file.path(report_dir, "M1_3_CRC_pilot_RecoverSE_report.txt")

for (p in c(meta_file, celllevel_rds)) {
  if (!file.exists(p)) stop("Required file not found: ", p)
}

cat("Reading CRC metadata...\n")
meta <- data.table::fread(
  meta_file,
  data.table = TRUE,
  showProgress = TRUE,
  na.strings = c("NA", "")
)

cat("Reading already-completed RecoverSE cell-level result...\n")
pred <- readRDS(celllevel_rds)
pred <- data.table::as.data.table(pred)

required_meta <- c("CellID", "SE_eligible")
required_pred <- c(
  "CellID", "PatientID", "SampleID", "CancerType", "DiseaseStatus",
  "SpatialEcoTyperCellType", "InitSE", "SE", "PredScore",
  "HighConfidence", "RecoveredSE_specific"
)

miss_m <- setdiff(required_meta, names(meta))
miss_p <- setdiff(required_pred, names(pred))
if (length(miss_m)) stop("Missing metadata columns: ", paste(miss_m, collapse=", "))
if (length(miss_p)) stop("Missing prediction columns: ", paste(miss_p, collapse=", "))

if (anyDuplicated(meta$CellID)) stop("Duplicated CellID in metadata.")
if (anyDuplicated(pred$CellID)) stop("Duplicated CellID in prediction result.")

cat("Merging predictions back to all CRC cells...\n")
pred_for_merge <- pred[, .(
  CellID, InitSE, SE, PredScore, HighConfidence, RecoveredSE_specific
)]

meta_merged <- merge(
  meta,
  pred_for_merge,
  by = "CellID",
  all.x = TRUE,
  sort = FALSE
)

# Restore original metadata order.
meta_merged <- meta_merged[match(meta$CellID, CellID)]
if (!identical(meta_merged$CellID, meta$CellID)) {
  stop("Failed to restore original CRC metadata order.")
}

# IMPORTANT PATCH:
# data.table 1.18.x may reject DT[!SE_eligible, ...] because a lone symbol in i
# is interpreted using calling-scope semantics. Use an explicit comparison.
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

cat("Building lineage QC...\n")
se_lineages <- c(
  "B", "CD4T", "CD8T", "NK", "Plasma",
  "Macrophage", "DC", "Fibroblast", "Endothelial"
)

lineage_summary <- pred[
  ,
  .(
    nInputCells = .N,
    nRecoveredSE = sum(RecoveredSE_specific, na.rm = TRUE),
    RecoveredSE_pct = 100 * mean(RecoveredSE_specific, na.rm = TRUE),
    nFinalNonSE = sum(SE == "NonSE", na.rm = TRUE),
    FinalNonSE_pct = 100 * mean(SE == "NonSE", na.rm = TRUE),
    MedianPredScore = stats::median(PredScore, na.rm = TRUE),
    MeanPredScore = mean(PredScore, na.rm = TRUE),
    P25PredScore = as.numeric(stats::quantile(PredScore, 0.25, na.rm = TRUE)),
    P75PredScore = as.numeric(stats::quantile(PredScore, 0.75, na.rm = TRUE)),
    nSamples = data.table::uniqueN(SampleID),
    nPatients = data.table::uniqueN(PatientID)
  ),
  by = SpatialEcoTyperCellType
]

lineage_summary[, SpatialEcoTyperCellType := factor(
  SpatialEcoTyperCellType, levels = se_lineages
)]
data.table::setorder(lineage_summary, SpatialEcoTyperCellType)
lineage_summary[, SpatialEcoTyperCellType := as.character(SpatialEcoTyperCellType)]

data.table::fwrite(
  lineage_summary,
  lineage_summary_file,
  sep = "\t",
  na = "NA",
  quote = FALSE
)

cat("Building sample-level SE summary...\n")
sample_totals <- pred[
  ,
  .(
    nEligibleCells = .N,
    nRecoveredSE = sum(RecoveredSE_specific, na.rm = TRUE),
    nPredictedNonSE = sum(SE == "NonSE", na.rm = TRUE),
    RecoveredSE_pct = 100 * mean(RecoveredSE_specific, na.rm = TRUE),
    MedianPredScore = stats::median(PredScore, na.rm = TRUE),
    nSpatialEcoTyperLineages = data.table::uniqueN(SpatialEcoTyperCellType)
  ),
  by = .(Dataset, PatientID, SampleID, CancerType, DiseaseStatus)
]

se_levels <- c(paste0("SE", 1:9), "NonSE")

sample_se_long <- pred[
  ,
  .(nCells = .N),
  by = .(Dataset, PatientID, SampleID, CancerType, DiseaseStatus, SE)
]

sample_keys <- unique(sample_totals[
  , .(Dataset, PatientID, SampleID, CancerType, DiseaseStatus)
])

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
  by = c("Dataset","PatientID","SampleID","CancerType","DiseaseStatus","SE"),
  all.x = TRUE,
  sort = FALSE
)
sample_se_long[is.na(nCells), nCells := 0L]

sample_se_long <- merge(
  sample_se_long,
  sample_totals,
  by = c("Dataset","PatientID","SampleID","CancerType","DiseaseStatus"),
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

sample_se_wide <- data.table::dcast(
  sample_se_long,
  Dataset + PatientID + SampleID + CancerType + DiseaseStatus ~ SE,
  value.var = "Fraction_allEligible",
  fill = 0
)

sample_summary <- merge(
  sample_totals,
  sample_se_wide,
  by = c("Dataset","PatientID","SampleID","CancerType","DiseaseStatus"),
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

cat("Writing global QC...\n")
n_total <- nrow(meta)
n_eligible <- sum(meta$SE_eligible == TRUE, na.rm = TRUE)
n_noneligible <- n_total - n_eligible

observed_final_se <- sort(unique(pred$SE))
observed_specific_se <- sort(unique(pred$SE[pred$RecoveredSE_specific %in% TRUE]))

qc <- data.table::data.table(
  Metric = c(
    "CRC_total_cells",
    "CRC_SE_eligible_cells",
    "CRC_noneligible_cells",
    "Eligible_fraction",
    "RecoverSE_output_cells",
    "Recovered_SE_specific_cells",
    "Recovered_SE_specific_fraction",
    "Final_NonSE_cells_among_eligible",
    "Final_NonSE_fraction_among_eligible",
    "Median_PredScore",
    "MinScore_used",
    "Final_SE_labels_observed",
    "Specific_SE1_to_SE9_observed"
  ),
  Value = c(
    n_total,
    n_eligible,
    n_noneligible,
    sprintf("%.6f", n_eligible / n_total),
    nrow(pred),
    sum(pred$RecoveredSE_specific, na.rm = TRUE),
    sprintf("%.6f", mean(pred$RecoveredSE_specific, na.rm = TRUE)),
    sum(pred$SE == "NonSE", na.rm = TRUE),
    sprintf("%.6f", mean(pred$SE == "NonSE", na.rm = TRUE)),
    sprintf("%.6f", stats::median(pred$PredScore, na.rm = TRUE)),
    MIN_SCORE,
    paste(observed_final_se, collapse = ";"),
    paste(observed_specific_se, collapse = ";")
  )
)

data.table::fwrite(
  qc,
  qc_file,
  sep = "\t",
  na = "NA",
  quote = FALSE
)

report_lines <- c(
  "M1.3 CRC PILOT SPATIAL ECOTYPER RECOVERY REPORT",
  paste0("Time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "STATUS",
  "RecoverSE had already completed successfully in the prior run.",
  "This resume script completed only the post-processing steps.",
  "",
  paste0("CRC total cells: ", n_total),
  paste0("SE-eligible cells: ", n_eligible),
  paste0("Recovered SE1-SE9 cells: ", sum(pred$RecoveredSE_specific, na.rm = TRUE)),
  paste0(
    "Recovered fraction: ",
    sprintf("%.2f", 100 * mean(pred$RecoveredSE_specific, na.rm = TRUE)), "%"
  ),
  paste0(
    "Final NonSE among eligible: ",
    sum(pred$SE == "NonSE", na.rm = TRUE)
  ),
  paste0(
    "Median PredScore: ",
    sprintf("%.4f", stats::median(pred$PredScore, na.rm = TRUE))
  ),
  paste0(
    "Observed specific SEs: ",
    paste(observed_specific_se, collapse = ", ")
  ),
  "",
  "LINEAGE QC",
  paste(capture.output(print(lineage_summary)), collapse = "\n"),
  "",
  "OUTPUTS",
  paste0("Merged CRC metadata: ", merged_meta_file),
  paste0("Sample summary: ", sample_summary_file),
  paste0("Lineage summary: ", lineage_summary_file),
  paste0("QC: ", qc_file)
)

writeLines(report_lines, report_file, useBytes = TRUE)

cat("\nDone.\n")
cat("No RecoverSE rerun was performed.\n")
cat("Report: ", report_file, "\n", sep = "")
cat("QC: ", qc_file, "\n", sep = "")
cat("Lineage summary: ", lineage_summary_file, "\n", sep = "")
cat("Sample summary: ", sample_summary_file, "\n", sep = "")
