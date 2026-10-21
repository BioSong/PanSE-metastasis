#!/usr/bin/env Rscript

# =============================================================================
# M1_5_batch_RecoverSE_other_cancers.R
# Batch Spatial EcoTyper recovery for all non-CRC cohorts.
# =============================================================================

project_dir <- "./SE_metastasis"

CANCERS <- c(
  "PDAC", "GC", "UVM", "LUAD", "TNBC",
  "PNET", "SINET", "HCC", "ICC", "Normal"
)

EXPECTED_SPATIALECOTYPER_VERSION <- "1.0.3"
STRICT_VERSION <- TRUE

SCALE_INPUT <- TRUE
MIN_SCORE <- 0.60
NCELL_PER_RUN <- 1000L
NCORES <- 4L
FORCE_RERUN <- FALSE

required_pkgs <- c("SpatialEcoTyper", "data.table", "Matrix")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]
if (length(missing_pkgs) > 0) {
  stop("Missing required package(s): ", paste(missing_pkgs, collapse = ", "))
}

installed_version <- as.character(utils::packageVersion("SpatialEcoTyper"))
if (STRICT_VERSION && installed_version != EXPECTED_SPATIALECOTYPER_VERSION) {
  stop(
    "SpatialEcoTyper version mismatch.\n",
    "Expected: ", EXPECTED_SPATIALECOTYPER_VERSION, "\n",
    "Installed: ", installed_version, "\n",
    "Stopped to avoid mixed software versions."
  )
}

input_root <- file.path(
  project_dir, "data", "standardized", "01_panCancer_LM", "scRNA", "by_cancer"
)
result_root <- file.path(
  project_dir, "results", "01_panCancer_LM", "M1_SE_recovery"
)
report_dir <- file.path(project_dir, "reports")
log_dir <- file.path(project_dir, "logs")

dir.create(result_root, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

batch_summary_file <- file.path(result_root, "M1_batch_other_cancers_summary.tsv")
batch_failure_file <- file.path(result_root, "M1_batch_other_cancers_failures.tsv")
batch_report_file <- file.path(report_dir, "M1_5_batch_RecoverSE_other_cancers_report.txt")
batch_log_file <- file.path(log_dir, "M1_5_batch_RecoverSE_other_cancers.log")

if (file.exists(batch_log_file) && FORCE_RERUN) file.remove(batch_log_file)

log_msg <- function(...) {
  txt <- paste0(...)
  line <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", txt)
  message(line)
  cat(line, "\n", file = batch_log_file, append = TRUE)
}

pct <- function(x, n) ifelse(is.na(n) | n == 0, NA_real_, 100 * x / n)
safe_median <- function(x) if (length(x) == 0 || all(is.na(x))) NA_real_ else stats::median(x, na.rm = TRUE)
safe_mean <- function(x) if (length(x) == 0 || all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

se_lineages <- c(
  "B", "CD4T", "CD8T", "NK", "Plasma",
  "Macrophage", "DC", "Fibroblast", "Endothelial"
)
final_se_levels <- paste0("SE", 1:9)

# Load the default MERSCOPE models once.
extdata_dir <- system.file("extdata", package = "SpatialEcoTyper")
wfiles <- list.files(extdata_dir, pattern = "MERSCOPE_W_v1.*\\.rds$", full.names = TRUE)
if (length(wfiles) == 0) stop("No default MERSCOPE_W_v1 model files found.")
Ws <- lapply(wfiles, readRDS)
names(Ws) <- gsub(".*v1_|\\.rds$", "", wfiles)

missing_models <- setdiff(se_lineages, names(Ws))
if (length(missing_models) > 0) {
  stop("Missing default model(s) for: ", paste(missing_models, collapse = ", "))
}

process_one_cancer <- function(cancer) {

  start_time <- Sys.time()
  log_msg("")
  log_msg("============================================================")
  log_msg("START: ", cancer)
  log_msg("============================================================")

  input_dir <- file.path(input_root, cancer)
  result_dir <- file.path(result_root, cancer)
  dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

  expr_file <- file.path(input_dir, paste0(cancer, "_expression_X_genes_by_cells.rds"))
  meta_file <- file.path(input_dir, paste0(cancer, "_cell_metadata_with_SE.tsv.gz"))

  celllevel_tsv <- file.path(result_dir, paste0(cancer, "_SE_recovery_celllevel.tsv.gz"))
  celllevel_rds <- file.path(result_dir, paste0(cancer, "_SE_recovery_celllevel.rds"))
  merged_meta_file <- file.path(result_dir, paste0(cancer, "_cell_metadata_with_SE_recovery.tsv.gz"))
  lineage_summary_file <- file.path(result_dir, paste0(cancer, "_SE_lineage_summary.tsv"))
  sample_summary_file <- file.path(result_dir, paste0(cancer, "_SE_sample_summary.tsv"))
  sample_lineage_summary_file <- file.path(result_dir, paste0(cancer, "_SE_sample_lineage_summary.tsv"))
  gene_overlap_file <- file.path(result_dir, paste0(cancer, "_SE_model_gene_overlap.tsv"))
  qc_file <- file.path(result_dir, paste0(cancer, "_SE_recovery_QC.tsv"))
  cancer_report_file <- file.path(report_dir, paste0("M1_5_", cancer, "_RecoverSE_report.txt"))

  # Skip completed cohorts.
  if (
    !FORCE_RERUN &&
    file.exists(celllevel_rds) &&
    file.exists(qc_file) &&
    file.exists(sample_summary_file) &&
    file.exists(lineage_summary_file)
  ) {
    log_msg("SKIP completed cohort: ", cancer)
    old_qc <- tryCatch(data.table::fread(qc_file, data.table = TRUE), error = function(e) NULL)
    get_qc <- function(metric) {
      if (is.null(old_qc)) return(NA_character_)
      x <- old_qc[Metric == metric, Value]
      if (length(x) == 0) NA_character_ else as.character(x[1])
    }
    return(data.table::data.table(
      CancerType = cancer,
      Status = "SKIPPED_COMPLETED",
      TotalCells = suppressWarnings(as.numeric(get_qc("Total_cells"))),
      EligibleCells = suppressWarnings(as.numeric(get_qc("SE_eligible_cells"))),
      EligiblePct = suppressWarnings(as.numeric(get_qc("Eligible_pct"))),
      AssignedSE1to9 = suppressWarnings(as.numeric(get_qc("Assigned_SE1_to_SE9_cells"))),
      AssignedPctAmongEligible = suppressWarnings(as.numeric(get_qc("Assigned_pct_among_eligible"))),
      FinalNonSE = suppressWarnings(as.numeric(get_qc("Final_NonSE_cells"))),
      MedianPredScore = suppressWarnings(as.numeric(get_qc("Median_PredScore"))),
      nSamples = suppressWarnings(as.numeric(get_qc("nSamples"))),
      nPatients = suppressWarnings(as.numeric(get_qc("nPatients"))),
      nInputLineages = suppressWarnings(as.numeric(get_qc("nInputLineages"))),
      RuntimeMinutes = NA_real_,
      ErrorMessage = NA_character_
    ))
  }

  for (p in c(expr_file, meta_file)) {
    if (!file.exists(p)) stop("Required input not found: ", p)
  }

  log_msg("Reading expression: ", expr_file)
  expr <- readRDS(expr_file)
  if (!inherits(expr, "Matrix")) stop("Expression object is not a Matrix-class sparse matrix.")
  if (is.null(rownames(expr)) || is.null(colnames(expr))) stop("Expression matrix lacks rownames or colnames.")
  if (anyDuplicated(rownames(expr))) stop("Duplicated gene names in expression matrix.")
  if (anyDuplicated(colnames(expr))) stop("Duplicated CellIDs in expression matrix.")

  log_msg(
    "Expression dims: ",
    format(nrow(expr), big.mark = ","), " genes x ",
    format(ncol(expr), big.mark = ","), " cells"
  )

  log_msg("Reading metadata: ", meta_file)
  meta <- data.table::fread(
    meta_file,
    data.table = TRUE,
    showProgress = TRUE,
    na.strings = c("NA", "")
  )

  required_meta_cols <- c(
    "CellID", "PatientID", "SampleID", "CancerType",
    "DiseaseStatus", "SpatialEcoTyperCellType", "SE_eligible"
  )
  missing_meta <- setdiff(required_meta_cols, names(meta))
  if (length(missing_meta) > 0) {
    stop("Missing metadata columns: ", paste(missing_meta, collapse = ", "))
  }
  if (anyDuplicated(meta$CellID)) stop("Duplicated CellID values in metadata.")
  if (!all(colnames(expr) %in% meta$CellID)) {
    miss_ids <- setdiff(colnames(expr), meta$CellID)
    stop("Expression CellIDs missing from metadata. Example(s): ",
         paste(utils::head(miss_ids, 5), collapse = ", "))
  }

  meta <- meta[match(colnames(expr), CellID)]
  if (!identical(meta$CellID, colnames(expr))) stop("Failed to align metadata to expression columns.")

  eligible <- meta$SE_eligible %in% TRUE &
    meta$SpatialEcoTyperCellType %in% se_lineages

  n_total <- nrow(meta)
  n_eligible <- sum(eligible)
  n_noneligible <- n_total - n_eligible
  if (n_eligible == 0) stop("No SE-eligible cells.")

  eligible_meta <- meta[eligible]
  normdata <- expr[, eligible, drop = FALSE]

  ctann <- eligible_meta$SpatialEcoTyperCellType
  names(ctann) <- eligible_meta$CellID
  if (!identical(colnames(normdata), names(ctann))) {
    stop("Cell type vector is not aligned with expression columns.")
  }

  present_lineages <- intersect(se_lineages, unique(ctann))

  log_msg(
    "Cells: total=", format(n_total, big.mark = ","),
    "; eligible=", format(n_eligible, big.mark = ","),
    " (", sprintf("%.2f", pct(n_eligible, n_total)), "%)",
    "; lineages=", length(present_lineages)
  )

  # Gene-overlap QC.
  gene_overlap <- data.table::rbindlist(
    lapply(present_lineages, function(ct) {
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
  data.table::fwrite(gene_overlap, gene_overlap_file, sep = "\t", quote = FALSE, na = "NA")
  if (any(gene_overlap$OverlapGenes == 0)) stop("At least one lineage has zero model/query gene overlap.")

  # RecoverSE.
  log_msg(
    "Running RecoverSE: scale=", SCALE_INPUT,
    "; min.score=", MIN_SCORE,
    "; ncell.per.run=", NCELL_PER_RUN,
    "; ncores=", NCORES
  )

  sepreds <- SpatialEcoTyper::RecoverSE(
    dat = normdata,
    celltypes = ctann,
    scale = SCALE_INPUT,
    ncell.per.run = NCELL_PER_RUN,
    min.score = MIN_SCORE,
    ncores = NCORES
  )
  sepreds <- data.table::as.data.table(sepreds)

  required_pred_cols <- c("CID", "CellType", "InitSE", "SE", "PredScore")
  missing_pred <- setdiff(required_pred_cols, names(sepreds))
  if (length(missing_pred) > 0) {
    stop("RecoverSE output missing columns: ", paste(missing_pred, collapse = ", "))
  }
  if (nrow(sepreds) != n_eligible) {
    stop("RecoverSE output cell count mismatch: output=", nrow(sepreds),
         "; expected=", n_eligible)
  }
  if (!setequal(sepreds$CID, eligible_meta$CellID)) stop("RecoverSE output CellID set mismatch.")

  sepreds <- sepreds[match(eligible_meta$CellID, CID)]
  if (!identical(sepreds$CID, eligible_meta$CellID)) {
    stop("Failed to restore RecoverSE output order.")
  }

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
  pred[, RecoveredSE_specific := SE %in% final_se_levels]

  data.table::fwrite(
    pred, celllevel_tsv,
    sep = "\t", quote = FALSE, na = "NA", compress = "gzip"
  )
  saveRDS(pred, celllevel_rds, compress = FALSE)

  # Merge back to all cells.
  pred_merge <- pred[, .(
    CellID, InitSE, SE, PredScore, HighConfidence, RecoveredSE_specific
  )]

  meta_merged <- merge(meta, pred_merge, by = "CellID", all.x = TRUE, sort = FALSE)
  meta_merged <- meta_merged[match(meta$CellID, CellID)]
  if (!identical(meta_merged$CellID, meta$CellID)) {
    stop("Failed to restore metadata order after merge.")
  }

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
    meta_merged, merged_meta_file,
    sep = "\t", quote = FALSE, na = "NA", compress = "gzip"
  )

  # Lineage-level QC.
  lineage_summary <- pred[
    ,
    .(
      nInputCells = .N,
      nRecoveredSE = sum(RecoveredSE_specific, na.rm = TRUE),
      RecoveredSE_pct = 100 * mean(RecoveredSE_specific, na.rm = TRUE),
      nFinalNonSE = sum(SE == "NonSE", na.rm = TRUE),
      FinalNonSE_pct = 100 * mean(SE == "NonSE", na.rm = TRUE),
      MedianPredScore = safe_median(PredScore),
      MeanPredScore = safe_mean(PredScore),
      P25PredScore = as.numeric(stats::quantile(PredScore, 0.25, na.rm = TRUE)),
      P75PredScore = as.numeric(stats::quantile(PredScore, 0.75, na.rm = TRUE)),
      nSamples = data.table::uniqueN(SampleID),
      nPatients = data.table::uniqueN(PatientID)
    ),
    by = SpatialEcoTyperCellType
  ]

  lineage_summary[
    ,
    SpatialEcoTyperCellType := factor(
      SpatialEcoTyperCellType,
      levels = se_lineages
    )
  ]
  data.table::setorder(lineage_summary, SpatialEcoTyperCellType)
  lineage_summary[, SpatialEcoTyperCellType := as.character(SpatialEcoTyperCellType)]

  data.table::fwrite(
    lineage_summary, lineage_summary_file,
    sep = "\t", quote = FALSE, na = "NA"
  )

  # Sample-level SE composition among all eligible cells.
  sample_group_cols <- intersect(
    c("Dataset", "PatientID", "SampleID", "CancerType", "DiseaseStatus"),
    names(pred)
  )
  if (!all(c("PatientID", "SampleID", "CancerType", "DiseaseStatus") %in% sample_group_cols)) {
    stop("Required sample grouping fields are unavailable.")
  }

  sample_totals <- pred[
    ,
    .(
      nEligibleCells = .N,
      nRecoveredSE = sum(RecoveredSE_specific, na.rm = TRUE),
      nPredictedNonSE = sum(SE == "NonSE", na.rm = TRUE),
      RecoveredSE_pct = 100 * mean(RecoveredSE_specific, na.rm = TRUE),
      MedianPredScore = safe_median(PredScore),
      nSpatialEcoTyperLineages = data.table::uniqueN(SpatialEcoTyperCellType)
    ),
    by = sample_group_cols
  ]

  sample_se_counts <- pred[
    ,
    .(nCells = .N),
    by = c(sample_group_cols, "SE")
  ]

  sample_keys <- unique(sample_totals[, ..sample_group_cols])

  complete_grid <- sample_keys[
    ,
    .(SE = c(final_se_levels, "NonSE")),
    by = sample_group_cols
  ]

  sample_se_counts <- merge(
    complete_grid,
    sample_se_counts,
    by = c(sample_group_cols, "SE"),
    all.x = TRUE,
    sort = FALSE
  )
  sample_se_counts[is.na(nCells), nCells := 0L]

  sample_se_counts <- merge(
    sample_se_counts,
    sample_totals,
    by = sample_group_cols,
    all.x = TRUE,
    sort = FALSE
  )

  sample_se_counts[, Fraction_allEligible := nCells / nEligibleCells]
  sample_se_counts[
    ,
    Fraction_amongRecoveredSE := data.table::fifelse(
      SE != "NonSE" & nRecoveredSE > 0,
      nCells / nRecoveredSE,
      NA_real_
    )
  ]

  dcast_formula <- stats::as.formula(
    paste0(paste(sample_group_cols, collapse = " + "), " ~ SE")
  )

  sample_se_wide <- data.table::dcast(
    sample_se_counts,
    formula = dcast_formula,
    value.var = "Fraction_allEligible",
    fill = 0
  )

  sample_summary <- merge(
    sample_totals,
    sample_se_wide,
    by = sample_group_cols,
    all.x = TRUE,
    sort = FALSE
  )

  data.table::fwrite(
    sample_summary, sample_summary_file,
    sep = "\t", quote = FALSE, na = "NA"
  )

  # Sample x parent-lineage x SE summary.
  sample_lineage_totals <- pred[
    ,
    .(
      nParentLineageCells = .N,
      nParentLineageRecoveredSE = sum(RecoveredSE_specific, na.rm = TRUE),
      ParentLineageRecoveryPct = 100 * mean(RecoveredSE_specific, na.rm = TRUE),
      MedianPredScore = safe_median(PredScore)
    ),
    by = c(sample_group_cols, "SpatialEcoTyperCellType")
  ]

  sample_lineage_se <- pred[
    ,
    .(nStateCells = .N),
    by = c(sample_group_cols, "SpatialEcoTyperCellType", "SE")
  ]

  lineage_keys <- unique(
    sample_lineage_totals[
      ,
      c(sample_group_cols, "SpatialEcoTyperCellType"),
      with = FALSE
    ]
  )

  lineage_complete_grid <- lineage_keys[
    ,
    .(SE = c(final_se_levels, "NonSE")),
    by = c(sample_group_cols, "SpatialEcoTyperCellType")
  ]

  sample_lineage_se <- merge(
    lineage_complete_grid,
    sample_lineage_se,
    by = c(sample_group_cols, "SpatialEcoTyperCellType", "SE"),
    all.x = TRUE,
    sort = FALSE
  )
  sample_lineage_se[is.na(nStateCells), nStateCells := 0L]

  sample_lineage_se <- merge(
    sample_lineage_se,
    sample_lineage_totals,
    by = c(sample_group_cols, "SpatialEcoTyperCellType"),
    all.x = TRUE,
    sort = FALSE
  )

  sample_lineage_se[
    ,
    Fraction_within_parent_lineage := nStateCells / nParentLineageCells
  ]

  sample_lineage_se[
    ,
    Fraction_among_recovered_parent_lineage := data.table::fifelse(
      SE != "NonSE" & nParentLineageRecoveredSE > 0,
      nStateCells / nParentLineageRecoveredSE,
      NA_real_
    )
  ]

  data.table::fwrite(
    sample_lineage_se, sample_lineage_summary_file,
    sep = "\t", quote = FALSE, na = "NA"
  )

  assigned_n <- sum(pred$RecoveredSE_specific, na.rm = TRUE)
  final_nonse_n <- sum(pred$SE == "NonSE", na.rm = TRUE)
  n_samples <- data.table::uniqueN(pred$SampleID)
  n_patients <- data.table::uniqueN(pred$PatientID)
  n_input_lineages <- data.table::uniqueN(pred$SpatialEcoTyperCellType)
  elapsed_min <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))

  qc <- data.table::data.table(
    Metric = c(
      "SpatialEcoTyper_version",
      "CancerType",
      "Total_cells",
      "SE_eligible_cells",
      "Noneligible_cells",
      "Eligible_pct",
      "Input_genes",
      "nInputLineages",
      "nSamples",
      "nPatients",
      "Assigned_SE1_to_SE9_cells",
      "Assigned_pct_among_eligible",
      "Final_NonSE_cells",
      "Final_NonSE_pct_among_eligible",
      "Median_PredScore",
      "MinScore_used",
      "Scale_input",
      "ncell_per_run",
      "ncores",
      "Observed_final_SEs",
      "Runtime_minutes"
    ),
    Value = c(
      installed_version,
      cancer,
      n_total,
      n_eligible,
      n_noneligible,
      sprintf("%.6f", pct(n_eligible, n_total)),
      nrow(normdata),
      n_input_lineages,
      n_samples,
      n_patients,
      assigned_n,
      sprintf("%.6f", pct(assigned_n, n_eligible)),
      final_nonse_n,
      sprintf("%.6f", pct(final_nonse_n, n_eligible)),
      sprintf("%.6f", safe_median(pred$PredScore)),
      MIN_SCORE,
      SCALE_INPUT,
      NCELL_PER_RUN,
      NCORES,
      paste(sort(unique(pred$SE[pred$SE %in% final_se_levels])), collapse = ";"),
      sprintf("%.3f", elapsed_min)
    )
  )

  data.table::fwrite(qc, qc_file, sep = "\t", quote = FALSE, na = "NA")

  report_lines <- c(
    paste0("M1.5 SPATIAL ECOTYPER RECOVERY REPORT: ", cancer),
    paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "",
    "LOCKED SETTINGS",
    paste0("SpatialEcoTyper version = ", installed_version),
    paste0("scale = ", SCALE_INPUT),
    paste0("min.score = ", MIN_SCORE),
    paste0("ncell.per.run = ", NCELL_PER_RUN),
    paste0("ncores = ", NCORES),
    "",
    "CELL COUNTS",
    paste0("Total cells = ", n_total),
    paste0("SE-eligible cells = ", n_eligible),
    paste0("Eligible percent = ", sprintf("%.2f", pct(n_eligible, n_total)), "%"),
    paste0(
      "Assigned SE1-SE9 = ", assigned_n,
      " (", sprintf("%.2f", pct(assigned_n, n_eligible)), "% of eligible)"
    ),
    paste0(
      "Final NonSE = ", final_nonse_n,
      " (", sprintf("%.2f", pct(final_nonse_n, n_eligible)), "% of eligible)"
    ),
    paste0("Median PredScore = ", sprintf("%.4f", safe_median(pred$PredScore))),
    paste0("Samples = ", n_samples, "; Patients = ", n_patients),
    "",
    "LINEAGE QC",
    paste(capture.output(print(lineage_summary)), collapse = "\n"),
    "",
    "FILES",
    paste0("Cell-level prediction: ", celllevel_tsv),
    paste0("Merged metadata: ", merged_meta_file),
    paste0("Sample summary: ", sample_summary_file),
    paste0("Sample-lineage summary: ", sample_lineage_summary_file),
    paste0("Lineage QC: ", lineage_summary_file),
    paste0("Gene overlap: ", gene_overlap_file),
    paste0("QC: ", qc_file)
  )

  writeLines(report_lines, cancer_report_file, useBytes = TRUE)

  log_msg(
    "DONE: ", cancer,
    "; assigned=", sprintf("%.2f", pct(assigned_n, n_eligible)),
    "% of eligible; runtime=", sprintf("%.2f", elapsed_min), " min"
  )

  out <- data.table::data.table(
    CancerType = cancer,
    Status = "SUCCESS",
    TotalCells = n_total,
    EligibleCells = n_eligible,
    EligiblePct = pct(n_eligible, n_total),
    AssignedSE1to9 = assigned_n,
    AssignedPctAmongEligible = pct(assigned_n, n_eligible),
    FinalNonSE = final_nonse_n,
    MedianPredScore = safe_median(pred$PredScore),
    nSamples = n_samples,
    nPatients = n_patients,
    nInputLineages = n_input_lineages,
    RuntimeMinutes = elapsed_min,
    ErrorMessage = NA_character_
  )

  rm(
    expr, meta, eligible_meta, normdata, ctann, sepreds, pred,
    meta_merged, sample_summary, sample_lineage_se
  )
  invisible(gc())

  out
}

log_msg("")
log_msg("############################################################")
log_msg("M1.5 BATCH START")
log_msg("Cohorts: ", paste(CANCERS, collapse = ", "))
log_msg("############################################################")

batch_results <- vector("list", length(CANCERS))

for (i in seq_along(CANCERS)) {
  cancer <- CANCERS[i]

  batch_results[[i]] <- tryCatch(
    process_one_cancer(cancer),
    error = function(e) {
      log_msg("FAILED: ", cancer, " | ", conditionMessage(e))
      data.table::data.table(
        CancerType = cancer,
        Status = "FAILED",
        TotalCells = NA_real_,
        EligibleCells = NA_real_,
        EligiblePct = NA_real_,
        AssignedSE1to9 = NA_real_,
        AssignedPctAmongEligible = NA_real_,
        FinalNonSE = NA_real_,
        MedianPredScore = NA_real_,
        nSamples = NA_real_,
        nPatients = NA_real_,
        nInputLineages = NA_real_,
        RuntimeMinutes = NA_real_,
        ErrorMessage = conditionMessage(e)
      )
    }
  )

  invisible(gc())
}

batch_summary <- data.table::rbindlist(batch_results, use.names = TRUE, fill = TRUE)

data.table::fwrite(
  batch_summary, batch_summary_file,
  sep = "\t", quote = FALSE, na = "NA"
)

batch_failures <- batch_summary[Status == "FAILED"]
data.table::fwrite(
  batch_failures, batch_failure_file,
  sep = "\t", quote = FALSE, na = "NA"
)

n_success <- sum(batch_summary$Status == "SUCCESS")
n_skipped <- sum(batch_summary$Status == "SKIPPED_COMPLETED")
n_failed <- sum(batch_summary$Status == "FAILED")

batch_report <- c(
  "M1.5 BATCH RECOVERSE REPORT - OTHER CANCERS",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "LOCKED SETTINGS",
  paste0("SpatialEcoTyper version = ", installed_version),
  paste0("scale = ", SCALE_INPUT),
  paste0("min.score = ", MIN_SCORE),
  paste0("ncell.per.run = ", NCELL_PER_RUN),
  paste0("ncores = ", NCORES),
  paste0("FORCE_RERUN = ", FORCE_RERUN),
  "",
  "BATCH STATUS",
  paste0("Requested cohorts = ", length(CANCERS)),
  paste0("Success = ", n_success),
  paste0("Skipped completed = ", n_skipped),
  paste0("Failed = ", n_failed),
  "",
  "SUMMARY",
  paste(capture.output(print(batch_summary)), collapse = "\n"),
  "",
  "OUTPUTS",
  paste0("Batch summary: ", batch_summary_file),
  paste0("Batch failures: ", batch_failure_file),
  paste0("Batch log: ", batch_log_file),
  "",
  "NOTE",
  "CRC is intentionally excluded because it was completed as the pilot.",
  "Sample-lineage summaries use each parent lineage as the denominator."
)

writeLines(batch_report, batch_report_file, useBytes = TRUE)

log_msg("")
log_msg("############################################################")
log_msg("M1.5 BATCH FINISHED")
log_msg("Success=", n_success, "; skipped=", n_skipped, "; failed=", n_failed)
log_msg("Summary: ", batch_summary_file)
log_msg("Report: ", batch_report_file)
log_msg("############################################################")

cat("\nDone.\n")
cat("Batch summary: ", batch_summary_file, "\n", sep = "")
cat("Batch failures: ", batch_failure_file, "\n", sep = "")
cat("Batch report: ", batch_report_file, "\n", sep = "")
