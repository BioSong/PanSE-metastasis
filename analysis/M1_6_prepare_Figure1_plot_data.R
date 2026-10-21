#!/usr/bin/env Rscript

# =============================================================================
# M1_6_prepare_Figure1_plot_data.R
# Prepare plotting tables for Figure 1A-C.
# =============================================================================

project_dir <- "./SE_metastasis"

UMAP_N <- 30000L
UMAP_SEED <- 20260812L

cancer_order <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET",
  "HCC", "ICC", "Normal"
)

metastatic_origin_cancers <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

reference_cancers <- c("HCC", "ICC", "Normal")
status_order <- c("PT", "HM", "PN", "NT")

se_lineages <- c(
  "B", "Plasma",
  "CD4T", "CD8T", "NK",
  "DC", "Macrophage",
  "Fibroblast", "Endothelial"
)

final_se_levels <- paste0("SE", 1:9)

REGULAR_CANCER_GAP_DEG <- 2
MAJOR_REFERENCE_GAP_DEG <- 8
CELL_BAR_TRANSFORM <- "log10"

meta_master_file <- file.path(
  project_dir,
  "metadata", "harmonized", "01_panCancer_LM",
  "cell_metadata_master_with_SE.tsv.gz"
)

h5ad_file <- file.path(
  project_dir,
  "data", "source", "01_panCancer_LM", "scPLM",
  "scPLM.h5ad"
)

se_result_root <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M1_SE_recovery"
)

out_dir <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "Figure1_data"
)

report_dir <- file.path(project_dir, "reports")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

report_file <- file.path(
  report_dir,
  "M1_6_Figure1_data_preparation_report.txt"
)

fig1a_sample_file <- file.path(out_dir, "Fig1A_cohort_wheel_sample_table.tsv")
fig1a_cancer_file <- file.path(out_dir, "Fig1A_cohort_wheel_cancer_summary.tsv")
fig1a_pair_file <- file.path(out_dir, "Fig1A_cohort_wheel_pair_connectors.tsv")
fig1a_ring_long_file <- file.path(out_dir, "Fig1A_cohort_wheel_ring_long.tsv")

fig1b_umap_file <- file.path(
  out_dir,
  paste0("Fig1B_UMAP_downsample_", UMAP_N, ".tsv.gz")
)
fig1b_counts_file <- file.path(out_dir, "Fig1B_full_lineage_counts.tsv")

fig1c_sample_file <- file.path(out_dir, "Fig1C_sample_SE_composition.tsv")
fig1c_group_long_file <- file.path(out_dir, "Fig1C_group_SE_landscape_main_long.tsv")
fig1c_group_wide_file <- file.path(out_dir, "Fig1C_group_SE_landscape_main_matrix.tsv")
fig1c_normal_all_file <- file.path(out_dir, "Fig1C_Normal_multitissue_SE_landscape.tsv")

required_pkgs <- c("data.table", "rhdf5")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]
if (length(missing_pkgs) > 0) {
  stop("Missing required package(s): ", paste(missing_pkgs, collapse = ", "))
}

for (p in c(meta_master_file, h5ad_file)) {
  if (!file.exists(p)) stop("Required input not found: ", p)
}

msg <- function(...) cat(paste0(...), "\n")

collapse_unique <- function(x) {
  x <- unique(as.character(x[!is.na(x)]))
  x <- x[nzchar(x)]
  if (length(x) == 0) return(NA_character_)
  paste(sort(x), collapse = ";")
}

msg("Reading master cell metadata ...")
cell <- data.table::fread(
  meta_master_file,
  data.table = TRUE,
  showProgress = TRUE,
  na.strings = c("NA", "")
)

required_meta_cols <- c(
  "CellID", "PatientID", "SampleID", "CancerType",
  "TissueSite", "DiseaseStatus",
  "SpatialEcoTyperCellType", "SE_eligible"
)
missing_cols <- setdiff(required_meta_cols, names(cell))
if (length(missing_cols) > 0) {
  stop("Missing required metadata columns:\n", paste(missing_cols, collapse = "\n"))
}
if (anyDuplicated(cell$CellID)) stop("Duplicated CellID values in master metadata.")

msg("Master metadata: ", format(nrow(cell), big.mark = ","), " cells.")

# =============================================================================
# FIGURE 1A: concentric cohort wheel
# =============================================================================

msg("Preparing Fig.1A cohort wheel data ...")

sample_counts <- cell[
  ,
  .(
    nCells = .N,
    nSEEligibleCells = sum(SE_eligible %in% TRUE),
    SEEligiblePct = 100 * mean(SE_eligible %in% TRUE)
  ),
  by = SampleID
]

sample_meta <- cell[
  ,
  .(
    PatientID = collapse_unique(PatientID),
    CancerType = collapse_unique(CancerType),
    TissueSite = collapse_unique(TissueSite),
    DiseaseStatus = collapse_unique(DiseaseStatus),
    Dataset = if ("Dataset" %in% names(cell)) collapse_unique(Dataset) else NA_character_,
    Study_accession = if ("Study_accession" %in% names(cell)) collapse_unique(Study_accession) else NA_character_
  ),
  by = SampleID
]

sample_tbl <- merge(sample_meta, sample_counts, by = "SampleID", all = TRUE, sort = FALSE)

sample_tbl[, CohortClass := data.table::fcase(
  CancerType %in% metastatic_origin_cancers, "Metastatic_origin",
  CancerType %in% reference_cancers, "Liver_context_reference",
  default = "Other"
)]

sample_tbl[, HealthyLiver := (
  CancerType == "Normal" &
    TissueSite == "Liver" &
    DiseaseStatus == "NT"
)]

pair_patients <- cell[
  CancerType %in% metastatic_origin_cancers &
    DiseaseStatus %in% c("PT", "HM"),
  .(
    HasPT = any(DiseaseStatus == "PT"),
    HasHM = any(DiseaseStatus == "HM"),
    nPTsamples = data.table::uniqueN(SampleID[DiseaseStatus == "PT"]),
    nHMsamples = data.table::uniqueN(SampleID[DiseaseStatus == "HM"])
  ),
  by = .(CancerType, PatientID)
][HasPT & HasHM]

sample_tbl[
  pair_patients,
  on = .(CancerType, PatientID),
  `:=`(
    PairedPT_HM = TRUE,
    nPTsamples_patient = i.nPTsamples,
    nHMsamples_patient = i.nHMsamples
  )
]

sample_tbl[
  is.na(PairedPT_HM),
  `:=`(
    PairedPT_HM = FALSE,
    nPTsamples_patient = 0L,
    nHMsamples_patient = 0L
  )
]

sample_tbl[, CancerOrder := match(CancerType, cancer_order)]
sample_tbl[, StatusOrder := match(DiseaseStatus, status_order)]

data.table::setorder(sample_tbl, CancerOrder, StatusOrder, PatientID, SampleID)
sample_tbl[, SampleOrder := seq_len(.N)]

sample_tbl[, CellBarValue := switch(
  CELL_BAR_TRANSFORM,
  log10 = log10(nCells + 1),
  sqrt = sqrt(nCells),
  nCells
)]

sample_tbl[, CellBarScaled01 := {
  z <- CellBarValue
  if (max(z) == min(z)) rep(0.5, .N) else (z - min(z)) / (max(z) - min(z))
}]

cancer_gap <- data.table::data.table(
  CancerType = cancer_order,
  GapAfterDeg = REGULAR_CANCER_GAP_DEG
)
cancer_gap[
  CancerType == tail(metastatic_origin_cancers, 1),
  GapAfterDeg := MAJOR_REFERENCE_GAP_DEG
]
cancer_gap[CancerType == tail(cancer_order, 1), GapAfterDeg := 0]

sample_tbl <- merge(sample_tbl, cancer_gap, by = "CancerType", all.x = TRUE, sort = FALSE)
data.table::setorder(sample_tbl, CancerOrder, StatusOrder, PatientID, SampleID)

sample_tbl[, IsLastSampleOfCancer := seq_len(.N) == .N, by = CancerType]
sample_tbl[, GapAfterSampleDeg := data.table::fifelse(
  IsLastSampleOfCancer, GapAfterDeg, 0
)]

total_gap <- sum(sample_tbl$GapAfterSampleDeg)
available_angle <- 360 - total_gap
sample_width <- available_angle / nrow(sample_tbl)

theta_start <- numeric(nrow(sample_tbl))
theta_end <- numeric(nrow(sample_tbl))
cursor <- 0

for (i in seq_len(nrow(sample_tbl))) {
  theta_start[i] <- cursor
  theta_end[i] <- cursor + sample_width
  cursor <- theta_end[i] + sample_tbl$GapAfterSampleDeg[i]
}

sample_tbl[, `:=`(
  ThetaStartDeg = theta_start,
  ThetaEndDeg = theta_end,
  ThetaMidDeg = (theta_start + theta_end) / 2
)]

cancer_summary <- sample_tbl[
  ,
  .(
    nPatients = data.table::uniqueN(PatientID),
    nSamples = .N,
    nCells = sum(nCells),
    nSEEligibleCells = sum(nSEEligibleCells),
    SEEligiblePct = 100 * sum(nSEEligibleCells) / sum(nCells),
    nPT = sum(DiseaseStatus == "PT"),
    nHM = sum(DiseaseStatus == "HM"),
    nPN = sum(DiseaseStatus == "PN"),
    nNT = sum(DiseaseStatus == "NT"),
    nPairedPatients = data.table::uniqueN(PatientID[PairedPT_HM]),
    ThetaStartDeg = min(ThetaStartDeg),
    ThetaEndDeg = max(ThetaEndDeg),
    ThetaMidDeg = mean(c(min(ThetaStartDeg), max(ThetaEndDeg))),
    CohortClass = unique(CohortClass)[1]
  ),
  by = CancerType
]
cancer_summary[, CancerOrder := match(CancerType, cancer_order)]
data.table::setorder(cancer_summary, CancerOrder)

pair_connectors <- sample_tbl[
  PairedPT_HM & DiseaseStatus %in% c("PT", "HM"),
  .(
    ThetaPT = mean(ThetaMidDeg[DiseaseStatus == "PT"]),
    ThetaHM = mean(ThetaMidDeg[DiseaseStatus == "HM"]),
    nPTsamples = sum(DiseaseStatus == "PT"),
    nHMsamples = sum(DiseaseStatus == "HM"),
    PTSamples = paste(SampleID[DiseaseStatus == "PT"], collapse = ";"),
    HMSamples = paste(SampleID[DiseaseStatus == "HM"], collapse = ";")
  ),
  by = .(CancerType, PatientID)
]

ring_long <- data.table::rbindlist(
  list(
    sample_tbl[, .(
      SampleID, ThetaStartDeg, ThetaEndDeg, ThetaMidDeg,
      Ring = "TumorType", RingValue = CancerType
    )],
    sample_tbl[, .(
      SampleID, ThetaStartDeg, ThetaEndDeg, ThetaMidDeg,
      Ring = "DiseaseStatus", RingValue = DiseaseStatus
    )],
    sample_tbl[, .(
      SampleID, ThetaStartDeg, ThetaEndDeg, ThetaMidDeg,
      Ring = "Sample", RingValue = SampleID
    )]
  ),
  use.names = TRUE
)

data.table::fwrite(sample_tbl, fig1a_sample_file, sep = "\t", quote = FALSE, na = "NA")
data.table::fwrite(cancer_summary, fig1a_cancer_file, sep = "\t", quote = FALSE, na = "NA")
data.table::fwrite(pair_connectors, fig1a_pair_file, sep = "\t", quote = FALSE, na = "NA")
data.table::fwrite(ring_long, fig1a_ring_long_file, sep = "\t", quote = FALSE, na = "NA")

# =============================================================================
# FIGURE 1B: downsampled UMAP
# =============================================================================

msg("Reading X_umap from H5AD for Fig.1B ...")

obs_ids <- as.character(rhdf5::h5read(h5ad_file, "/obs/_index"))
umap <- as.matrix(rhdf5::h5read(h5ad_file, "/obsm/X_umap"))

if (nrow(umap) == length(obs_ids) && ncol(umap) == 2) {
  # cells x 2
} else if (ncol(umap) == length(obs_ids) && nrow(umap) == 2) {
  umap <- t(umap)
} else {
  stop(
    "Unexpected X_umap dimensions: ", paste(dim(umap), collapse = " x "),
    "; expected ", length(obs_ids), " cells x 2."
  )
}

idx <- match(obs_ids, cell$CellID)
if (anyNA(idx)) stop("Some H5AD CellIDs are missing from master metadata.")
cell_h5 <- cell[idx]
if (!identical(cell_h5$CellID, obs_ids)) {
  stop("Cell metadata could not be aligned exactly to H5AD UMAP rows.")
}

set.seed(UMAP_SEED)
n_plot <- min(UMAP_N, nrow(cell_h5))
plot_idx <- sort(sample.int(nrow(cell_h5), n_plot, replace = FALSE))

umap_plot <- data.table::data.table(
  CellID = cell_h5$CellID[plot_idx],
  UMAP_1 = umap[plot_idx, 1],
  UMAP_2 = umap[plot_idx, 2],
  CancerType = cell_h5$CancerType[plot_idx],
  PatientID = cell_h5$PatientID[plot_idx],
  SampleID = cell_h5$SampleID[plot_idx],
  TissueSite = cell_h5$TissueSite[plot_idx],
  DiseaseStatus = cell_h5$DiseaseStatus[plot_idx],
  SE_eligible = cell_h5$SE_eligible[plot_idx],
  SpatialEcoTyperCellType = cell_h5$SpatialEcoTyperCellType[plot_idx]
)

umap_plot[, PlotCellType := data.table::fifelse(
  SE_eligible %in% TRUE & SpatialEcoTyperCellType %in% se_lineages,
  SpatialEcoTyperCellType,
  "NonSE/Other"
)]

umap_plot[, PlotCellType := factor(
  PlotCellType,
  levels = c(se_lineages, "NonSE/Other")
)]

data.table::fwrite(
  umap_plot,
  fig1b_umap_file,
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)

full_lineage_counts <- cell[
  ,
  .(
    nCells = .N,
    nSamples = data.table::uniqueN(SampleID),
    nPatients = data.table::uniqueN(PatientID)
  ),
  by = .(
    PlotCellType = data.table::fifelse(
      SE_eligible %in% TRUE & SpatialEcoTyperCellType %in% se_lineages,
      SpatialEcoTyperCellType,
      "NonSE/Other"
    )
  )
]
full_lineage_counts[, PctAllCells := 100 * nCells / sum(nCells)]
full_lineage_counts[, PlotOrder := match(PlotCellType, c(se_lineages, "NonSE/Other"))]
data.table::setorder(full_lineage_counts, PlotOrder)

data.table::fwrite(full_lineage_counts, fig1b_counts_file, sep = "\t", quote = FALSE, na = "NA")

# =============================================================================
# FIGURE 1C: pan-cancer SE landscape
# =============================================================================

msg("Preparing Fig.1C sample-level SE composition ...")

sample_se_list <- list()

for (cancer in cancer_order) {

  recovery_file <- file.path(
    se_result_root,
    cancer,
    paste0(cancer, "_cell_metadata_with_SE_recovery.tsv.gz")
  )

  if (!file.exists(recovery_file)) {
    stop("Recovery metadata not found: ", recovery_file)
  }

  msg("  Reading ", cancer, " ...")

  x <- data.table::fread(
    recovery_file,
    data.table = TRUE,
    showProgress = FALSE,
    na.strings = c("NA", "")
  )

  needed <- c(
    "CellID", "PatientID", "SampleID", "CancerType",
    "TissueSite", "DiseaseStatus",
    "SE_eligible", "SE", "PredScore"
  )
  miss <- setdiff(needed, names(x))
  if (length(miss) > 0) {
    stop("Missing columns in ", recovery_file, ": ", paste(miss, collapse = ", "))
  }

  elig <- x[
    SE_eligible %in% TRUE,
    .(
      nEligibleCells = .N,
      MedianPredScore = stats::median(PredScore, na.rm = TRUE)
    ),
    by = .(PatientID, SampleID, CancerType, TissueSite, DiseaseStatus)
  ]

  rec <- x[
    SE %in% final_se_levels,
    .(nSECells = .N),
    by = .(PatientID, SampleID, CancerType, TissueSite, DiseaseStatus, SE)
  ]

  sample_keys <- unique(
    elig[, .(PatientID, SampleID, CancerType, TissueSite, DiseaseStatus)]
  )

  grid <- sample_keys[
    ,
    .(SE = final_se_levels),
    by = .(PatientID, SampleID, CancerType, TissueSite, DiseaseStatus)
  ]

  rec <- merge(
    grid,
    rec,
    by = c("PatientID", "SampleID", "CancerType", "TissueSite", "DiseaseStatus", "SE"),
    all.x = TRUE,
    sort = FALSE
  )
  rec[is.na(nSECells), nSECells := 0L]

  totals <- rec[
    ,
    .(nRecoveredSE = sum(nSECells)),
    by = .(PatientID, SampleID, CancerType, TissueSite, DiseaseStatus)
  ]

  rec <- merge(
    rec,
    totals,
    by = c("PatientID", "SampleID", "CancerType", "TissueSite", "DiseaseStatus"),
    all.x = TRUE,
    sort = FALSE
  )

  rec <- merge(
    rec,
    elig,
    by = c("PatientID", "SampleID", "CancerType", "TissueSite", "DiseaseStatus"),
    all.x = TRUE,
    sort = FALSE
  )

  rec[, Fraction_amongRecoveredSE := data.table::fifelse(
    nRecoveredSE > 0,
    nSECells / nRecoveredSE,
    NA_real_
  )]

  rec[, RecoveryPctAmongEligible := data.table::fifelse(
    nEligibleCells > 0,
    100 * nRecoveredSE / nEligibleCells,
    NA_real_
  )]

  sample_se_list[[cancer]] <- rec
}

sample_se <- data.table::rbindlist(sample_se_list, use.names = TRUE, fill = TRUE)
sample_se[, CancerOrder := match(CancerType, cancer_order)]
sample_se[, StatusOrder := match(DiseaseStatus, status_order)]
data.table::setorder(sample_se, CancerOrder, StatusOrder, PatientID, SampleID, SE)

data.table::fwrite(sample_se, fig1c_sample_file, sep = "\t", quote = FALSE, na = "NA")

main_met <- sample_se[
  CancerType %in% metastatic_origin_cancers & DiseaseStatus %in% c("PT", "HM")
]
main_liver_ref <- sample_se[
  CancerType %in% c("HCC", "ICC") & DiseaseStatus %in% c("PT", "PN")
]
main_healthy_liver <- sample_se[
  CancerType == "Normal" & TissueSite == "Liver" & DiseaseStatus == "NT"
]

main_met[, DisplayGroup := paste(CancerType, DiseaseStatus, sep = "_")]
main_liver_ref[, DisplayGroup := paste(CancerType, DiseaseStatus, sep = "_")]
main_healthy_liver[, DisplayGroup := "HealthyLiver_NT"]

main_for_plot <- data.table::rbindlist(
  list(main_met, main_liver_ref, main_healthy_liver),
  use.names = TRUE,
  fill = TRUE
)

# Equal-weight mean across samples; no cell-count weighting.
group_landscape <- main_for_plot[
  ,
  .(
    MeanFraction = mean(Fraction_amongRecoveredSE, na.rm = TRUE),
    MedianFraction = stats::median(Fraction_amongRecoveredSE, na.rm = TRUE),
    SDFraction = stats::sd(Fraction_amongRecoveredSE, na.rm = TRUE),
    nSamples = data.table::uniqueN(SampleID),
    nPatients = data.table::uniqueN(PatientID),
    MeanRecoveryPct = mean(
      unique(data.table::data.table(SampleID, RecoveryPctAmongEligible))$RecoveryPctAmongEligible,
      na.rm = TRUE
    )
  ),
  by = .(DisplayGroup, CancerType, TissueSite, DiseaseStatus, SE)
]

main_group_order <- c(
  as.vector(rbind(
    paste0(metastatic_origin_cancers, "_PT"),
    paste0(metastatic_origin_cancers, "_HM")
  )),
  "HCC_PT", "HCC_PN",
  "ICC_PT", "ICC_PN",
  "HealthyLiver_NT"
)

group_landscape[, DisplayOrder := match(DisplayGroup, main_group_order)]
group_landscape[, SEOrder := match(SE, final_se_levels)]
data.table::setorder(group_landscape, DisplayOrder, SEOrder)

data.table::fwrite(
  group_landscape,
  fig1c_group_long_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

group_matrix <- data.table::dcast(
  group_landscape,
  DisplayGroup + CancerType + TissueSite + DiseaseStatus +
    nSamples + nPatients + MeanRecoveryPct ~ SE,
  value.var = "MeanFraction"
)
group_matrix[, DisplayOrder := match(DisplayGroup, main_group_order)]
data.table::setorder(group_matrix, DisplayOrder)

data.table::fwrite(
  group_matrix,
  fig1c_group_wide_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

normal_multi <- sample_se[
  CancerType == "Normal" & DiseaseStatus == "NT"
]
normal_multi[, DisplayGroup := paste0("Normal_", TissueSite)]

normal_landscape <- normal_multi[
  ,
  .(
    MeanFraction = mean(Fraction_amongRecoveredSE, na.rm = TRUE),
    MedianFraction = stats::median(Fraction_amongRecoveredSE, na.rm = TRUE),
    nSamples = data.table::uniqueN(SampleID),
    nPatients = data.table::uniqueN(PatientID),
    MeanRecoveryPct = mean(
      unique(data.table::data.table(SampleID, RecoveryPctAmongEligible))$RecoveryPctAmongEligible,
      na.rm = TRUE
    )
  ),
  by = .(DisplayGroup, TissueSite, SE)
]

data.table::setorder(normal_landscape, TissueSite, SE)
data.table::fwrite(normal_landscape, fig1c_normal_all_file, sep = "\t", quote = FALSE, na = "NA")

# =============================================================================
# REPORT
# =============================================================================

n_pairs <- data.table::uniqueN(
  pair_connectors[, paste(CancerType, PatientID, sep = "::")]
)
healthy_liver_samples <- unique(sample_tbl[HealthyLiver == TRUE, SampleID])

report_lines <- c(
  "M1.6 FIGURE 1 DATA PREPARATION REPORT",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "FIGURE 1A - COHORT WHEEL",
  paste0("Patients: ", data.table::uniqueN(sample_tbl$PatientID)),
  paste0("Samples: ", nrow(sample_tbl)),
  paste0("Cells: ", sum(sample_tbl$nCells)),
  paste0("Paired PT-HM patients: ", n_pairs),
  paste0("Healthy liver samples: ", paste(healthy_liver_samples, collapse = ", ")),
  paste0("Regular cancer gap: ", REGULAR_CANCER_GAP_DEG, " degrees"),
  paste0("Reference-section gap: ", MAJOR_REFERENCE_GAP_DEG, " degrees"),
  paste0("Per-sample angular width: ", sprintf("%.4f", sample_width), " degrees"),
  "",
  "FIGURE 1B - UMAP",
  paste0("Full cells: ", nrow(cell_h5)),
  paste0("Cells plotted: ", nrow(umap_plot)),
  paste0("Sampling seed: ", UMAP_SEED),
  "Sampling strategy: uniform random downsampling from all cells.",
  "Downsampling is visualization-only; all downstream analyses use all cells.",
  "",
  "FIGURE 1C - SE LANDSCAPE",
  paste0("Sample-level samples: ", data.table::uniqueN(sample_se$SampleID)),
  "Main metastatic cohorts: PT and HM.",
  "HCC/ICC reference: PT and PN.",
  "Normal in main panel: healthy Liver tissue only.",
  "Group means are equal-weight means of sample-level SE fractions.",
  "SE fractions are normalized among final recovered SE1-SE9 cells.",
  "",
  "OUTPUT FILES",
  paste0("Fig1A sample table: ", fig1a_sample_file),
  paste0("Fig1A cancer summary: ", fig1a_cancer_file),
  paste0("Fig1A pair connectors: ", fig1a_pair_file),
  paste0("Fig1A ring long table: ", fig1a_ring_long_file),
  paste0("Fig1B UMAP downsample: ", fig1b_umap_file),
  paste0("Fig1B full lineage counts: ", fig1b_counts_file),
  paste0("Fig1C sample SE composition: ", fig1c_sample_file),
  paste0("Fig1C main long table: ", fig1c_group_long_file),
  paste0("Fig1C main heatmap matrix: ", fig1c_group_wide_file),
  paste0("Fig1C Normal multi-tissue table: ", fig1c_normal_all_file)
)

writeLines(report_lines, report_file, useBytes = TRUE)

msg("")
msg("Done.")
msg("Report: ", report_file)
msg("Output directory: ", out_dir)
