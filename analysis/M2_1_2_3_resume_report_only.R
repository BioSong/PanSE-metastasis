#!/usr/bin/env Rscript

# =============================================================================
# M2_1_2_3_resume_report_only.R
#
# Use this ONLY when M2.1-M2.3 computations and plots finished successfully
# but the final report failed because of a data.table grouped-type mismatch.
#
# It reconstructs the report from already-written output tables.
# It does NOT reread 460,337 cell-level M1 files and does NOT rerun PCA.
# =============================================================================

project_dir <- "./SE_metastasis"

m2_root <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M2_SE_landscape"
)
m21_dir <- file.path(m2_root, "M2_1_quantification")
m22_dir <- file.path(m2_root, "M2_2_landscape")
m23_dir <- file.path(m2_root, "M2_3_ecological_space")
plot_dir <- file.path(m2_root, "plots")
report_dir <- file.path(project_dir, "reports")
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

report_file <- file.path(
  report_dir,
  "M2_1_2_3_panCancer_SE_landscape_report.txt"
)

required_pkgs <- c("data.table", "SpatialEcoTyper")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs) > 0) {
  stop("Missing package(s): ", paste(missing_pkgs, collapse = ", "))
}

suppressPackageStartupMessages(library(data.table))

PCA_MIN_RECOVERED_CELLS <- 20L

safe_median <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(stats::median(x, na.rm = TRUE))
}

required_files <- c(
  file.path(m21_dir, "M2_1_sample_SE_master_long.tsv.gz"),
  file.path(m21_dir, "M2_1_patient_SE_master_long.tsv.gz"),
  file.path(m21_dir, "M2_1_reference_SE_lineages.tsv"),
  file.path(m23_dir, "M2_3_patient_PCA_scores_core_PTHM.tsv"),
  file.path(m23_dir, "M2_3_patient_PCA_variance_core_PTHM.tsv"),
  file.path(m23_dir, "M2_3_paired_PT_HM_PCA_connectors.tsv")
)

missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop(
    "Some M2 outputs are missing, so report-only resume is not appropriate:\n",
    paste(missing_files, collapse = "\n")
  )
}

cat("Reading already-generated M2 outputs...\n")

sample_se <- fread(file.path(m21_dir, "M2_1_sample_SE_master_long.tsv.gz"))
patient_se <- fread(file.path(m21_dir, "M2_1_patient_SE_master_long.tsv.gz"))
reference_se_lineages <- fread(file.path(m21_dir, "M2_1_reference_SE_lineages.tsv"))
core_pca_scores <- fread(file.path(m23_dir, "M2_3_patient_PCA_scores_core_PTHM.tsv"))
core_pca_variance <- fread(file.path(m23_dir, "M2_3_patient_PCA_variance_core_PTHM.tsv"))
paired_connector <- fread(file.path(m23_dir, "M2_3_paired_PT_HM_PCA_connectors.tsv"))

# One row per sample from the repeated sample x SE master table.
sample_qc <- unique(
  sample_se[
    ,
    .(
      SampleID,
      Dataset,
      Study_accession,
      PatientID,
      CancerType,
      TissueSite,
      DiseaseStatus,
      nTotalCells,
      nEligibleCells,
      nRecoveredSE,
      RecoveryPctAmongEligible
    )
  ]
)

# Explicit numeric casting prevents grouped type instability in data.table 1.18+.
sample_qc_summary <- sample_qc[
  ,
  .(
    nSamples = as.integer(.N),
    MedianEligibleCells = as.numeric(stats::median(nEligibleCells, na.rm = TRUE)),
    MinEligibleCells = as.numeric(min(nEligibleCells, na.rm = TRUE)),
    MedianRecoveredSECells = as.numeric(stats::median(nRecoveredSE, na.rm = TRUE)),
    MinRecoveredSECells = as.numeric(min(nRecoveredSE, na.rm = TRUE)),
    MedianRecoveryPct = as.numeric(stats::median(RecoveryPctAmongEligible, na.rm = TRUE))
  ),
  by = .(CancerType, DiseaseStatus)
]

low_recovery_samples <- sample_qc[
  nRecoveredSE < PCA_MIN_RECOVERED_CELLS
]

pc1_pct <- 100 * core_pca_variance[PC == "PC1", VarianceExplained][1]
pc2_pct <- 100 * core_pca_variance[PC == "PC2", VarianceExplained][1]

reference_summary_text <- paste(
  capture.output(
    print(
      reference_se_lineages[
        ,
        .(FinalSE, nExpectedLineages, ExpectedLineages)
      ]
    )
  ),
  collapse = "\n"
)

report_lines <- c(
  "M2.1 + M2.2 + M2.3 PAN-CANCER SE LANDSCAPE REPORT",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0(
    "SpatialEcoTyper version: ",
    as.character(utils::packageVersion("SpatialEcoTyper"))
  ),
  "",
  "SCOPE",
  "M2.1 = sample/patient SE quantification",
  "M2.2 = prevalence, completeness, diversity",
  "M2.3 = CLR/Aitchison ecological space",
  "No PT-vs-HM significance testing was performed.",
  "",
  "REFERENCE ARCHITECTURE",
  paste0(
    "Final SE reference rows: ",
    nrow(reference_se_lineages)
  ),
  reference_summary_text,
  "",
  "M2.1 SUMMARY",
  paste0(
    "Samples: ",
    uniqueN(sample_se$SampleID)
  ),
  paste0(
    "Patient-status units: ",
    uniqueN(patient_se$PatientStatusID)
  ),
  "",
  "SAMPLE QC BY CANCER/STATUS",
  paste(
    capture.output(print(sample_qc_summary)),
    collapse = "\n"
  ),
  "",
  "M2.3 ECOLOGICAL SPACE",
  paste0(
    "Core PT/HM patient-status PCA units: ",
    uniqueN(core_pca_scores$PatientStatusID)
  ),
  paste0(
    "Paired PT-HM connectors: ",
    nrow(paired_connector)
  ),
  paste0(
    "PC1 variance (core): ",
    sprintf("%.2f%%", pc1_pct)
  ),
  paste0(
    "PC2 variance (core): ",
    sprintf("%.2f%%", pc2_pct)
  ),
  "",
  "EXPLORATORY PCA QC FLAG",
  paste0(
    "Flag threshold: nRecoveredSE < ",
    PCA_MIN_RECOVERED_CELLS
  ),
  paste0(
    "Flagged samples: ",
    nrow(low_recovery_samples)
  ),
  if (nrow(low_recovery_samples) > 0) {
    paste(
      capture.output(
        print(
          low_recovery_samples[
            ,
            .(
              CancerType,
              PatientID,
              SampleID,
              DiseaseStatus,
              nEligibleCells,
              nRecoveredSE,
              RecoveryPctAmongEligible
            )
          ]
        )
      ),
      collapse = "\n"
    )
  } else {
    "No samples flagged."
  },
  "",
  "KEY OUTPUTS",
  file.path(m21_dir, "M2_1_sample_SE_master_long.tsv.gz"),
  file.path(m21_dir, "M2_1_patient_SE_master_long.tsv.gz"),
  file.path(m22_dir, "M2_2_group_SE_prevalence.tsv"),
  file.path(m22_dir, "M2_2_group_SE_completeness.tsv"),
  file.path(m22_dir, "M2_2_patient_SE_diversity.tsv"),
  file.path(m23_dir, "M2_3_patient_PCA_scores_core_PTHM.tsv"),
  file.path(m23_dir, "M2_3_group_Aitchison_dispersion_descriptive.tsv"),
  "",
  "DRAFT PLOTS",
  file.path(plot_dir, "M2_2_SE_prevalence_dotplot_draft.png"),
  file.path(plot_dir, "M2_2_SE_diversity_draft.png"),
  file.path(plot_dir, "M2_3_CLR_PCA_core_PTHM_draft.png"),
  "",
  "NOTE",
  "This report was reconstructed from already-generated M2 outputs after a",
  "late report-only data.table grouped-type error. Analytical outputs were not rerun."
)

writeLines(report_lines, report_file, useBytes = TRUE)

# Save reconstructed sample QC table because the original run did not reach
# the patched v3 write step.
fwrite(
  sample_qc,
  file.path(m21_dir, "M2_1_sample_QC.tsv"),
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

cat("Done.\n")
cat("Report: ", report_file, "\n", sep = "")
cat("Sample QC: ", file.path(m21_dir, "M2_1_sample_QC.tsv"), "\n", sep = "")
