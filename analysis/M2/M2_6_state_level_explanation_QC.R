#!/usr/bin/env Rscript

# =============================================================================
# M2_6_state_level_explanation_QC.R
#
# Project:
#   Pan-cancer spatial ecotype rewiring during metastatic progression
#
# Module:
#   M2.6  SE-specific lineage-state decomposition and conditional completeness
#
# PURPOSE
#   M2.6 is deliberately a compact explanatory/QC layer before M3.
#
#   It asks:
#   1) Does the paired PT->HM reduction in SE compositional diversity persist
#      after accounting for whether the parent lineages were sufficiently
#      sampled?
#   2) Is raw SE completeness loss largely explained by missing/undersampled
#      parent lineages?
#   3) Which official SE-specific lineage states show the most consistent
#      parent-lineage-normalized PT->HM changes?
#
# PRIMARY DEFINITIONS
#   Parent lineage evaluable:
#       n(parent lineage cells in sample) >= 20
#
#   Official SE-specific state observed:
#       n(cells assigned to that final SE within that parent lineage) >= 3
#
#   Conditional completeness:
#       observed official SE-specific states /
#       evaluable official SE-specific states
#
#   State occupancy within parent lineage:
#       n(SE-specific state cells) / n(parent lineage cells)
#
# SENSITIVITY
#   Parent lineage thresholds: 10 / 20 / 50 cells
#   State detection thresholds: 1 / 3 / 5 cells
#
# IMPORTANT
#   - This module does NOT redefine SEs or cell states.
#   - It uses the 38 official SE-specific lineage states frozen in M2.1.
#   - Patient is the inferential unit.
#   - Replicate samples within one patient/status are equal-weight averaged.
#   - State-level tests are secondary/explanatory and BH-corrected across
#     the 38 official states.
#   - M3 host-organ convergence is NOT tested here.
#
# INPUTS
#   M1:
#     ./SE_metastasis/results/01_panCancer_LM/M1_SE_recovery/<Cancer>/
#       <Cancer>_cell_metadata_with_SE_recovery.tsv.gz
#
#   M2.1:
#     ./SE_metastasis/results/01_panCancer_LM/M2_SE_landscape/
#       M2_1_quantification/M2_1_reference_SE_specific_states.tsv
#
#   M2.5:
#     ./SE_metastasis/results/01_panCancer_LM/M2_SE_landscape/
#       M2_5_paired/M2_5_paired_patient_index.tsv
#       M2_5_paired/M2_5_rewiring_magnitude_and_diversity.tsv
#
# OUTPUT ROOT
#   ./SE_metastasis/results/01_panCancer_LM/M2_SE_landscape/M2_6_state_QC/
#
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

M1_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M1_SE_recovery"
)

M2_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M2_SE_landscape"
)

M21_DIR <- file.path(M2_ROOT, "M2_1_quantification")
M25_DIR <- file.path(M2_ROOT, "M2_5_paired")
OUT_DIR <- file.path(M2_ROOT, "M2_6_state_QC")
PLOT_DIR <- file.path(M2_ROOT, "plots")
REPORT_DIR <- file.path(project_dir, "reports")

for (d in c(OUT_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

REPORT_FILE <- file.path(
  REPORT_DIR,
  "M2_6_state_level_explanation_QC_report.txt"
)

METASTATIC_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

FINAL_SES <- paste0("SE", 1:9)

SE_LINEAGES <- c(
  "B", "Plasma", "CD4T", "CD8T", "NK",
  "DC", "Macrophage", "Fibroblast", "Endothelial"
)

PARENT_THRESHOLDS <- c(10L, 20L, 50L)
STATE_THRESHOLDS <- c(1L, 3L, 5L)

PRIMARY_PARENT_MIN <- 20L
PRIMARY_STATE_MIN <- 3L

STATUS_COLORS <- c(
  PT = "#4E79A7",
  HM = "#E15759"
)

LINEAGE_ORDER <- c(
  "B", "Plasma", "CD4T", "CD8T", "NK",
  "DC", "Macrophage", "Fibroblast", "Endothelial"
)


# -----------------------------------------------------------------------------
# 1. PACKAGES
# -----------------------------------------------------------------------------

required_pkgs <- c(
  "data.table",
  "ggplot2",
  "scales"
)

missing_pkgs <- required_pkgs[
  !vapply(
    required_pkgs,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing required package(s): ",
    paste(missing_pkgs, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})


# -----------------------------------------------------------------------------
# 2. HELPERS
# -----------------------------------------------------------------------------

msg <- function(...) {
  cat(paste0(...), "\n")
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  as.numeric(mean(x))
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  as.numeric(stats::median(x))
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  as.numeric(stats::sd(x))
}

safe_wilcox_delta <- function(delta) {
  delta <- delta[is.finite(delta)]

  if (length(delta) < 2 || all(delta == 0)) {
    return(NA_real_)
  }

  out <- tryCatch(
    stats::wilcox.test(
      delta,
      mu = 0,
      exact = FALSE,
      alternative = "two.sided"
    ),
    error = function(e) NULL
  )

  if (is.null(out)) {
    NA_real_
  } else {
    as.numeric(out$p.value)
  }
}

rank_biserial_paired <- function(delta) {
  delta <- delta[is.finite(delta) & delta != 0]

  if (length(delta) == 0) {
    return(NA_real_)
  }

  rr <- rank(
    abs(delta),
    ties.method = "average"
  )

  w_pos <- sum(rr[delta > 0])
  w_neg <- sum(rr[delta < 0])

  as.numeric(
    (w_pos - w_neg) /
      (w_pos + w_neg)
  )
}

sign_test_p <- function(delta) {
  delta <- delta[is.finite(delta) & delta != 0]

  if (length(delta) == 0) {
    return(NA_real_)
  }

  as.numeric(
    stats::binom.test(
      sum(delta > 0),
      length(delta),
      p = 0.5,
      alternative = "two.sided"
    )$p.value
  )
}

safe_spearman <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)

  x <- x[keep]
  y <- y[keep]

  if (
    length(x) < 4 ||
    length(unique(x)) < 2 ||
    length(unique(y)) < 2
  ) {
    return(
      data.table(
        n = as.integer(length(x)),
        rho = NA_real_,
        p = NA_real_
      )
    )
  }

  out <- suppressWarnings(
    stats::cor.test(
      x,
      y,
      method = "spearman",
      exact = FALSE
    )
  )

  data.table(
    n = as.integer(length(x)),
    rho = as.numeric(unname(out$estimate)),
    p = as.numeric(out$p.value)
  )
}

write_tsv <- function(x, path) {
  fwrite(
    x,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
}

write_tsvgz <- function(x, path) {
  fwrite(
    x,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA",
    compress = "gzip"
  )
}

save_plot <- function(
  p,
  basename,
  width,
  height,
  dpi = 320
) {
  ggsave(
    file.path(
      PLOT_DIR,
      paste0(basename, ".pdf")
    ),
    p,
    width = width,
    height = height,
    bg = "white",
    useDingbats = FALSE
  )

  ggsave(
    file.path(
      PLOT_DIR,
      paste0(basename, ".png")
    ),
    p,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
}


# -----------------------------------------------------------------------------
# 3. READ FROZEN REFERENCE + M2.5 PAIRED INDEX
# -----------------------------------------------------------------------------

reference_file <- file.path(
  M21_DIR,
  "M2_1_reference_SE_specific_states.tsv"
)

pair_index_file <- file.path(
  M25_DIR,
  "M2_5_paired_patient_index.tsv"
)

rewiring_div_file <- file.path(
  M25_DIR,
  "M2_5_rewiring_magnitude_and_diversity.tsv"
)

for (f in c(
  reference_file,
  pair_index_file,
  rewiring_div_file
)) {
  if (!file.exists(f)) {
    stop("Required input not found: ", f)
  }
}

msg("Reading frozen SE reference and paired-patient index ...")

reference_states <- fread(
  reference_file,
  na.strings = c("NA", "")
)

required_ref_cols <- c(
  "StateKey",
  "CellType",
  "FinalSE"
)

miss_ref <- setdiff(
  required_ref_cols,
  names(reference_states)
)

if (length(miss_ref) > 0) {
  stop(
    "Reference state file missing columns: ",
    paste(miss_ref, collapse = ", ")
  )
}

reference_states <- unique(
  reference_states[
    FinalSE %in% FINAL_SES &
      CellType %in% SE_LINEAGES,
    .(
      StateKey,
      SE = FinalSE,
      SpatialEcoTyperCellType = CellType
    )
  ]
)

reference_states[
  ,
  `:=`(
    SEOrder = match(SE, FINAL_SES),
    LineageOrder = match(
      SpatialEcoTyperCellType,
      LINEAGE_ORDER
    )
  )
]

setorder(
  reference_states,
  SEOrder,
  LineageOrder
)

if (nrow(reference_states) != 38L) {
  warning(
    "Expected 38 official SE-specific states; observed ",
    nrow(reference_states),
    "."
  )
}

pair_index <- fread(
  pair_index_file,
  na.strings = c("NA", "")
)

rewiring_div <- fread(
  rewiring_div_file,
  na.strings = c("NA", "")
)

pair_index <- pair_index[
  CancerType %in% METASTATIC_CANCERS
]

msg(
  "Official states: ",
  nrow(reference_states),
  "; paired patients: ",
  nrow(pair_index)
)


# =============================================================================
# 4. READ ONLY REQUIRED M1 CELL-LEVEL COLUMNS
# =============================================================================

msg("Reading M1 cell-level recovery metadata for metastatic-origin cancers ...")

cell_list <- vector(
  "list",
  length(METASTATIC_CANCERS)
)

names(cell_list) <- METASTATIC_CANCERS

needed_cols <- c(
  "PatientID",
  "SampleID",
  "CancerType",
  "DiseaseStatus",
  "SE_eligible",
  "SpatialEcoTyperCellType",
  "SE"
)

for (cancer in METASTATIC_CANCERS) {

  f <- file.path(
    M1_ROOT,
    cancer,
    paste0(
      cancer,
      "_cell_metadata_with_SE_recovery.tsv.gz"
    )
  )

  if (!file.exists(f)) {
    stop(
      "M1 recovery metadata not found: ",
      f
    )
  }

  msg("  ", cancer)

  header <- names(
    fread(
      f,
      nrows = 0,
      showProgress = FALSE
    )
  )

  miss <- setdiff(
    needed_cols,
    header
  )

  if (length(miss) > 0) {
    stop(
      cancer,
      " missing required columns: ",
      paste(miss, collapse = ", ")
    )
  }

  z <- fread(
    f,
    select = needed_cols,
    data.table = TRUE,
    showProgress = FALSE,
    na.strings = c("NA", "")
  )

  z <- z[
    DiseaseStatus %in% c("PT", "HM")
  ]

  cell_list[[cancer]] <- z
}

cell <- rbindlist(
  cell_list,
  use.names = TRUE,
  fill = TRUE
)

rm(cell_list)
invisible(gc())

msg(
  "PT/HM cells loaded: ",
  format(
    nrow(cell),
    big.mark = ","
  )
)

sample_meta <- unique(
  cell[
    ,
    .(
      CancerType,
      PatientID,
      SampleID,
      DiseaseStatus
    )
  ]
)

sample_check <- sample_meta[
  ,
  .N,
  by = SampleID
][
  N > 1
]

if (nrow(sample_check) > 0) {
  stop(
    "Some SampleIDs map to multiple patient/status records."
  )
}


# =============================================================================
# 5. SAMPLE-LEVEL PARENT LINEAGE COUNTS + OFFICIAL STATE COUNTS
# =============================================================================

msg("Counting parent lineages and official SE-specific states ...")

parent_counts <- cell[
  SE_eligible == TRUE &
    SpatialEcoTyperCellType %in% SE_LINEAGES,
  .(
    nParentLineageCells = .N
  ),
  by = .(
    CancerType,
    PatientID,
    SampleID,
    DiseaseStatus,
    SpatialEcoTyperCellType
  )
]

state_counts <- cell[
  SE %in% FINAL_SES &
    SpatialEcoTyperCellType %in% SE_LINEAGES,
  .(
    nStateCells = .N
  ),
  by = .(
    CancerType,
    PatientID,
    SampleID,
    DiseaseStatus,
    SE,
    SpatialEcoTyperCellType
  )
]

# Expand every PT/HM sample to the 38 frozen official SE-state units.
expected_grid <- data.table::CJ(
  SampleIndex = seq_len(nrow(sample_meta)),
  RefIndex = seq_len(nrow(reference_states)),
  unique = TRUE
)

expected_grid[
  ,
  `:=`(
    CancerType =
      sample_meta$CancerType[SampleIndex],

    PatientID =
      sample_meta$PatientID[SampleIndex],

    SampleID =
      sample_meta$SampleID[SampleIndex],

    DiseaseStatus =
      sample_meta$DiseaseStatus[SampleIndex],

    StateKey =
      reference_states$StateKey[RefIndex],

    SE =
      reference_states$SE[RefIndex],

    SpatialEcoTyperCellType =
      reference_states$SpatialEcoTyperCellType[RefIndex]
  )
]

expected_grid[
  ,
  c(
    "SampleIndex",
    "RefIndex"
  ) := NULL
]

state_master <- merge(
  expected_grid,
  parent_counts[
    ,
    .(
      SampleID,
      SpatialEcoTyperCellType,
      nParentLineageCells
    )
  ],
  by = c(
    "SampleID",
    "SpatialEcoTyperCellType"
  ),
  all.x = TRUE,
  sort = FALSE
)

state_master <- merge(
  state_master,
  state_counts[
    ,
    .(
      SampleID,
      SE,
      SpatialEcoTyperCellType,
      nStateCells
    )
  ],
  by = c(
    "SampleID",
    "SE",
    "SpatialEcoTyperCellType"
  ),
  all.x = TRUE,
  sort = FALSE
)

state_master[
  is.na(nParentLineageCells),
  nParentLineageCells := 0L
]

state_master[
  is.na(nStateCells),
  nStateCells := 0L
]

state_master[
  ,
  StateOccupancyWithinLineage :=
    data.table::fifelse(
      nParentLineageCells > 0,
      nStateCells /
        nParentLineageCells,
      NA_real_
    )
]

write_tsvgz(
  state_master,
  file.path(
    OUT_DIR,
    "M2_6_sample_official_state_master.tsv.gz"
  )
)


# =============================================================================
# 6. CONDITIONAL COMPLETENESS — THRESHOLD SENSITIVITY
# =============================================================================

msg("Calculating conditional completeness sensitivity grid ...")

sensitivity_list <- list()
counter <- 0L

for (parent_min in PARENT_THRESHOLDS) {

  for (state_min in STATE_THRESHOLDS) {

    counter <- counter + 1L

    z <- copy(
      state_master
    )

    z[
      ,
      `:=`(
        ParentMin = as.integer(
          parent_min
        ),

        StateMin = as.integer(
          state_min
        ),

        Evaluable =
          nParentLineageCells >=
          parent_min,

        Observed =
          (
            nParentLineageCells >=
            parent_min
          ) &
          (
            nStateCells >=
            state_min
          )
      )
    ]

    sensitivity_list[[counter]] <- z[
      ,
      .(
        CancerType,
        PatientID,
        SampleID,
        DiseaseStatus,
        StateKey,
        SE,
        SpatialEcoTyperCellType,
        nParentLineageCells,
        nStateCells,
        StateOccupancyWithinLineage,
        ParentMin,
        StateMin,
        Evaluable,
        Observed
      )
    ]
  }
}

state_sensitivity <- rbindlist(
  sensitivity_list,
  use.names = TRUE,
  fill = TRUE
)

rm(sensitivity_list)
invisible(gc())

write_tsvgz(
  state_sensitivity,
  file.path(
    OUT_DIR,
    "M2_6_state_evaluability_sensitivity.tsv.gz"
  )
)

# Sample x SE conditional completeness.
sample_se_conditional <- state_sensitivity[
  ,
  .(
    nExpectedStates = .N,

    nEvaluableStates =
      sum(
        Evaluable
      ),

    nObservedStates =
      sum(
        Observed
      ),

    ConditionalCompleteness =
      data.table::fifelse(
        sum(Evaluable) > 0,
        sum(Observed) /
          sum(Evaluable),
        NA_real_
      ),

    RawCompleteness =
      sum(Observed) /
        .N
  ),
  by = .(
    CancerType,
    PatientID,
    SampleID,
    DiseaseStatus,
    SE,
    ParentMin,
    StateMin
  )
]

write_tsv(
  sample_se_conditional,
  file.path(
    OUT_DIR,
    "M2_6_sample_SE_conditional_completeness.tsv"
  )
)

# Global sample-level completeness across all 38 official states.
sample_global_conditional <- state_sensitivity[
  ,
  .(
    nExpectedStates = .N,

    nEvaluableStates =
      sum(
        Evaluable
      ),

    nObservedStates =
      sum(
        Observed
      ),

    GlobalConditionalCompleteness =
      data.table::fifelse(
        sum(Evaluable) > 0,
        sum(Observed) /
          sum(Evaluable),
        NA_real_
      ),

    GlobalRawCompleteness =
      sum(Observed) /
        .N
  ),
  by = .(
    CancerType,
    PatientID,
    SampleID,
    DiseaseStatus,
    ParentMin,
    StateMin
  )
]

# Parent-lineage evaluability is a separate QC metric.
lineage_grid <- data.table::CJ(
  SampleID = sample_meta$SampleID,
  SpatialEcoTyperCellType = SE_LINEAGES,
  unique = TRUE
)

lineage_grid <- merge(
  lineage_grid,
  sample_meta,
  by = "SampleID",
  all.x = TRUE,
  sort = FALSE
)

lineage_grid <- merge(
  lineage_grid,
  parent_counts[
    ,
    .(
      SampleID,
      SpatialEcoTyperCellType,
      nParentLineageCells
    )
  ],
  by = c(
    "SampleID",
    "SpatialEcoTyperCellType"
  ),
  all.x = TRUE,
  sort = FALSE
)

lineage_grid[
  is.na(nParentLineageCells),
  nParentLineageCells := 0L
]

lineage_sensitivity <- rbindlist(
  lapply(
    PARENT_THRESHOLDS,
    function(parent_min) {

      zz <- copy(
        lineage_grid
      )

      zz[
        ,
        `:=`(
          ParentMin = as.integer(
            parent_min
          ),

          LineageEvaluable =
            nParentLineageCells >=
            parent_min
        )
      ]

      zz
    }
  ),
  use.names = TRUE,
  fill = TRUE
)

sample_lineage_coverage <- lineage_sensitivity[
  ,
  .(
    nLineages = .N,
    nEvaluableLineages =
      sum(
        LineageEvaluable
      ),
    ParentLineageCoverage =
      mean(
        LineageEvaluable
      )
  ),
  by = .(
    CancerType,
    PatientID,
    SampleID,
    DiseaseStatus,
    ParentMin
  )
]

write_tsv(
  sample_lineage_coverage,
  file.path(
    OUT_DIR,
    "M2_6_sample_parent_lineage_coverage.tsv"
  )
)


# =============================================================================
# 7. PATIENT-STATUS EQUAL-WEIGHT AGGREGATION
# =============================================================================

msg("Aggregating replicate samples to patient-status level ...")

patient_se_conditional <- sample_se_conditional[
  ,
  .(
    nSamples = uniqueN(
      SampleID
    ),

    MeanConditionalCompleteness =
      safe_mean(
        ConditionalCompleteness
      ),

    MedianConditionalCompleteness =
      safe_median(
        ConditionalCompleteness
      ),

    MeanRawCompleteness =
      safe_mean(
        RawCompleteness
      ),

    MeanEvaluableStates =
      safe_mean(
        nEvaluableStates
      )
  ),
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus,
    SE,
    ParentMin,
    StateMin
  )
]

patient_global_conditional <- sample_global_conditional[
  ,
  .(
    nSamples = uniqueN(
      SampleID
    ),

    GlobalConditionalCompleteness =
      safe_mean(
        GlobalConditionalCompleteness
      ),

    GlobalRawCompleteness =
      safe_mean(
        GlobalRawCompleteness
      ),

    MeanEvaluableStates =
      safe_mean(
        nEvaluableStates
      )
  ),
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus,
    ParentMin,
    StateMin
  )
]

patient_lineage_coverage <- sample_lineage_coverage[
  ,
  .(
    nSamples = uniqueN(
      SampleID
    ),

    ParentLineageCoverage =
      safe_mean(
        ParentLineageCoverage
      ),

    MeanEvaluableLineages =
      safe_mean(
        nEvaluableLineages
      )
  ),
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus,
    ParentMin
  )
]

write_tsv(
  patient_se_conditional,
  file.path(
    OUT_DIR,
    "M2_6_patient_SE_conditional_completeness.tsv"
  )
)

write_tsv(
  patient_global_conditional,
  file.path(
    OUT_DIR,
    "M2_6_patient_global_conditional_completeness.tsv"
  )
)

write_tsv(
  patient_lineage_coverage,
  file.path(
    OUT_DIR,
    "M2_6_patient_parent_lineage_coverage.tsv"
  )
)


# =============================================================================
# 8. PAIRED TESTS — GLOBAL CONDITIONAL COMPLETENESS SENSITIVITY
# =============================================================================

msg("Testing paired global conditional completeness across thresholds ...")

global_pair <- merge(
  patient_global_conditional,
  pair_index[
    ,
    .(
      CancerType,
      PatientID,
      PairID,
      PairOrder
    )
  ],
  by = c(
    "CancerType",
    "PatientID"
  ),
  all = FALSE,
  sort = FALSE
)

global_pair_wide <- dcast(
  global_pair,
  CancerType +
    PatientID +
    PairID +
    PairOrder +
    ParentMin +
    StateMin ~ DiseaseStatus,
  value.var = c(
    "GlobalConditionalCompleteness",
    "GlobalRawCompleteness",
    "MeanEvaluableStates"
  )
)

for (nm in c(
  "GlobalConditionalCompleteness_PT",
  "GlobalConditionalCompleteness_HM",
  "GlobalRawCompleteness_PT",
  "GlobalRawCompleteness_HM",
  "MeanEvaluableStates_PT",
  "MeanEvaluableStates_HM"
)) {
  if (!nm %in% names(global_pair_wide)) {
    global_pair_wide[
      ,
      (nm) := NA_real_
    ]
  }
}

global_pair_wide[
  ,
  `:=`(
    DeltaConditionalCompleteness =
      GlobalConditionalCompleteness_HM -
      GlobalConditionalCompleteness_PT,

    DeltaRawCompleteness =
      GlobalRawCompleteness_HM -
      GlobalRawCompleteness_PT,

    DeltaEvaluableStates =
      MeanEvaluableStates_HM -
      MeanEvaluableStates_PT
  )
]

global_sensitivity_tests <- global_pair_wide[
  ,
  .(
    nPaired =
      sum(
        is.finite(
          DeltaConditionalCompleteness
        )
      ),

    PT_MeanConditional =
      safe_mean(
        GlobalConditionalCompleteness_PT
      ),

    HM_MeanConditional =
      safe_mean(
        GlobalConditionalCompleteness_HM
      ),

    MeanDeltaConditional =
      safe_mean(
        DeltaConditionalCompleteness
      ),

    MedianDeltaConditional =
      safe_median(
        DeltaConditionalCompleteness
      ),

    WilcoxonP_Conditional =
      safe_wilcox_delta(
        DeltaConditionalCompleteness
      ),

    RankBiserial_Conditional =
      rank_biserial_paired(
        DeltaConditionalCompleteness
      ),

    SignTestP_Conditional =
      sign_test_p(
        DeltaConditionalCompleteness
      ),

    nConditionalDecrease =
      sum(
        DeltaConditionalCompleteness < 0,
        na.rm = TRUE
      ),

    nConditionalIncrease =
      sum(
        DeltaConditionalCompleteness > 0,
        na.rm = TRUE
      ),

    MeanDeltaRaw =
      safe_mean(
        DeltaRawCompleteness
      ),

    MedianDeltaRaw =
      safe_median(
        DeltaRawCompleteness
      ),

    WilcoxonP_Raw =
      safe_wilcox_delta(
        DeltaRawCompleteness
      ),

    MeanDeltaEvaluableStates =
      safe_mean(
        DeltaEvaluableStates
      )
  ),
  by = .(
    ParentMin,
    StateMin
  )
]

global_sensitivity_tests[
  ,
  PrimaryDefinition :=
    ParentMin ==
      PRIMARY_PARENT_MIN &
    StateMin ==
      PRIMARY_STATE_MIN
]

write_tsv(
  global_pair_wide,
  file.path(
    OUT_DIR,
    "M2_6_paired_global_completeness_deltas.tsv"
  )
)

write_tsv(
  global_sensitivity_tests,
  file.path(
    OUT_DIR,
    "M2_6_global_conditional_completeness_sensitivity_tests.tsv"
  )
)


# =============================================================================
# 9. PAIRED PARENT-LINEAGE COVERAGE QC
# =============================================================================

msg("Testing paired parent-lineage coverage ...")

lineage_pair <- merge(
  patient_lineage_coverage,
  pair_index[
    ,
    .(
      CancerType,
      PatientID,
      PairID,
      PairOrder
    )
  ],
  by = c(
    "CancerType",
    "PatientID"
  ),
  all = FALSE,
  sort = FALSE
)

lineage_pair_wide <- dcast(
  lineage_pair,
  CancerType +
    PatientID +
    PairID +
    PairOrder +
    ParentMin ~ DiseaseStatus,
  value.var = c(
    "ParentLineageCoverage",
    "MeanEvaluableLineages"
  )
)

for (nm in c(
  "ParentLineageCoverage_PT",
  "ParentLineageCoverage_HM",
  "MeanEvaluableLineages_PT",
  "MeanEvaluableLineages_HM"
)) {
  if (!nm %in% names(lineage_pair_wide)) {
    lineage_pair_wide[
      ,
      (nm) := NA_real_
    ]
  }
}

lineage_pair_wide[
  ,
  `:=`(
    DeltaParentLineageCoverage =
      ParentLineageCoverage_HM -
      ParentLineageCoverage_PT,

    DeltaEvaluableLineages =
      MeanEvaluableLineages_HM -
      MeanEvaluableLineages_PT
  )
]

lineage_coverage_tests <- lineage_pair_wide[
  ,
  .(
    nPaired =
      sum(
        is.finite(
          DeltaParentLineageCoverage
        )
      ),

    PT_MeanCoverage =
      safe_mean(
        ParentLineageCoverage_PT
      ),

    HM_MeanCoverage =
      safe_mean(
        ParentLineageCoverage_HM
      ),

    MeanDeltaCoverage =
      safe_mean(
        DeltaParentLineageCoverage
      ),

    MedianDeltaCoverage =
      safe_median(
        DeltaParentLineageCoverage
      ),

    WilcoxonP =
      safe_wilcox_delta(
        DeltaParentLineageCoverage
      ),

    RankBiserial =
      rank_biserial_paired(
        DeltaParentLineageCoverage
      ),

    nDecrease =
      sum(
        DeltaParentLineageCoverage < 0,
        na.rm = TRUE
      ),

    nIncrease =
      sum(
        DeltaParentLineageCoverage > 0,
        na.rm = TRUE
      )
  ),
  by = ParentMin
]

write_tsv(
  lineage_pair_wide,
  file.path(
    OUT_DIR,
    "M2_6_paired_parent_lineage_coverage_deltas.tsv"
  )
)

write_tsv(
  lineage_coverage_tests,
  file.path(
    OUT_DIR,
    "M2_6_parent_lineage_coverage_tests.tsv"
  )
)


# =============================================================================
# 10. SE-LEVEL CONDITIONAL COMPLETENESS IN THE 12 PAIRED PATIENTS
# =============================================================================

msg("Testing SE-level conditional completeness in paired patients ...")

primary_patient_se <- patient_se_conditional[
  ParentMin == PRIMARY_PARENT_MIN &
    StateMin == PRIMARY_STATE_MIN
]

primary_patient_se <- merge(
  primary_patient_se,
  pair_index[
    ,
    .(
      CancerType,
      PatientID,
      PairID,
      PairOrder
    )
  ],
  by = c(
    "CancerType",
    "PatientID"
  ),
  all = FALSE,
  sort = FALSE
)

primary_se_wide <- dcast(
  primary_patient_se,
  CancerType +
    PatientID +
    PairID +
    PairOrder +
    SE ~ DiseaseStatus,
  value.var = "MeanConditionalCompleteness"
)

if (!"PT" %in% names(primary_se_wide)) {
  primary_se_wide[
    ,
    PT := NA_real_
  ]
}

if (!"HM" %in% names(primary_se_wide)) {
  primary_se_wide[
    ,
    HM := NA_real_
  ]
}

primary_se_wide[
  ,
  DeltaConditionalCompleteness :=
    HM -
    PT
]

se_conditional_summary <- primary_se_wide[
  ,
  .(
    nPaired =
      sum(
        is.finite(
          DeltaConditionalCompleteness
        )
      ),

    PT_Mean =
      safe_mean(
        PT
      ),

    HM_Mean =
      safe_mean(
        HM
      ),

    MeanDelta =
      safe_mean(
        DeltaConditionalCompleteness
      ),

    MedianDelta =
      safe_median(
        DeltaConditionalCompleteness
      ),

    WilcoxonP =
      safe_wilcox_delta(
        DeltaConditionalCompleteness
      ),

    RankBiserial =
      rank_biserial_paired(
        DeltaConditionalCompleteness
      ),

    SignTestP =
      sign_test_p(
        DeltaConditionalCompleteness
      ),

    nDecrease =
      sum(
        DeltaConditionalCompleteness < 0,
        na.rm = TRUE
      ),

    nIncrease =
      sum(
        DeltaConditionalCompleteness > 0,
        na.rm = TRUE
      )
  ),
  by = SE
]

se_conditional_summary[
  ,
  FDR :=
    p.adjust(
      WilcoxonP,
      method = "BH"
    )
]

se_conditional_summary[
  ,
  SEOrder := match(
    SE,
    FINAL_SES
  )
]

setorder(
  se_conditional_summary,
  SEOrder
)

write_tsv(
  primary_se_wide,
  file.path(
    OUT_DIR,
    "M2_6_paired_SE_conditional_completeness_deltas.tsv"
  )
)

write_tsv(
  se_conditional_summary,
  file.path(
    OUT_DIR,
    "M2_6_paired_SE_conditional_completeness_summary.tsv"
  )
)


# =============================================================================
# 11. PARENT-LINEAGE-NORMALIZED OFFICIAL STATE OCCUPANCY
# =============================================================================

msg("Building patient-level state occupancy using evaluable parent lineages ...")

primary_state <- copy(
  state_master
)

primary_state[
  ,
  Evaluable :=
    nParentLineageCells >=
    PRIMARY_PARENT_MIN
]

# Only evaluable samples contribute; absence of the state within an evaluable
# parent lineage is correctly represented as occupancy = 0.
patient_state_occupancy <- primary_state[
  Evaluable == TRUE,
  .(
    nEvaluableSamples =
      uniqueN(
        SampleID
      ),

    StateOccupancyWithinLineage =
      safe_mean(
        StateOccupancyWithinLineage
      )
  ),
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus,
    StateKey,
    SE,
    SpatialEcoTyperCellType
  )
]

write_tsv(
  patient_state_occupancy,
  file.path(
    OUT_DIR,
    "M2_6_patient_state_occupancy_within_parent_lineage.tsv"
  )
)

paired_state <- merge(
  patient_state_occupancy,
  pair_index[
    ,
    .(
      CancerType,
      PatientID,
      PairID,
      PairOrder
    )
  ],
  by = c(
    "CancerType",
    "PatientID"
  ),
  all = FALSE,
  sort = FALSE
)

paired_state_wide <- dcast(
  paired_state,
  CancerType +
    PatientID +
    PairID +
    PairOrder +
    StateKey +
    SE +
    SpatialEcoTyperCellType ~ DiseaseStatus,
  value.var = "StateOccupancyWithinLineage"
)

if (!"PT" %in% names(paired_state_wide)) {
  paired_state_wide[
    ,
    PT := NA_real_
  ]
}

if (!"HM" %in% names(paired_state_wide)) {
  paired_state_wide[
    ,
    HM := NA_real_
  ]
}

paired_state_wide[
  ,
  DeltaOccupancyWithinLineage :=
    HM -
    PT
]

write_tsv(
  paired_state_wide,
  file.path(
    OUT_DIR,
    "M2_6_paired_official_state_occupancy_deltas.tsv"
  )
)

state_delta_summary <- paired_state_wide[
  ,
  .(
    nPaired =
      sum(
        is.finite(
          DeltaOccupancyWithinLineage
        )
      ),

    PT_MeanOccupancy =
      safe_mean(
        PT
      ),

    HM_MeanOccupancy =
      safe_mean(
        HM
      ),

    MeanDeltaOccupancy =
      safe_mean(
        DeltaOccupancyWithinLineage
      ),

    MedianDeltaOccupancy =
      safe_median(
        DeltaOccupancyWithinLineage
      ),

    WilcoxonP =
      safe_wilcox_delta(
        DeltaOccupancyWithinLineage
      ),

    RankBiserial =
      rank_biserial_paired(
        DeltaOccupancyWithinLineage
      ),

    SignTestP =
      sign_test_p(
        DeltaOccupancyWithinLineage
      ),

    nIncrease =
      sum(
        DeltaOccupancyWithinLineage > 0,
        na.rm = TRUE
      ),

    nDecrease =
      sum(
        DeltaOccupancyWithinLineage < 0,
        na.rm = TRUE
      )
  ),
  by = .(
    StateKey,
    SE,
    SpatialEcoTyperCellType
  )
]

state_delta_summary[
  ,
  FDR :=
    p.adjust(
      WilcoxonP,
      method = "BH"
    )
]

state_delta_summary[
  ,
  `:=`(
    SEOrder = match(
      SE,
      FINAL_SES
    ),

    LineageOrder = match(
      SpatialEcoTyperCellType,
      LINEAGE_ORDER
    )
  )
]

setorder(
  state_delta_summary,
  SEOrder,
  LineageOrder
)

write_tsv(
  state_delta_summary,
  file.path(
    OUT_DIR,
    "M2_6_official_state_paired_delta_summary.tsv"
  )
)


# =============================================================================
# 12. DOES DIVERSITY CONTRACTION TRACK CONDITIONAL COMPLETENESS?
# =============================================================================

msg("Linking diversity contraction to conditional completeness / lineage QC ...")

primary_global_pair <- global_pair_wide[
  ParentMin == PRIMARY_PARENT_MIN &
    StateMin == PRIMARY_STATE_MIN
]

primary_lineage_pair <- lineage_pair_wide[
  ParentMin == PRIMARY_PARENT_MIN
]

div_link <- merge(
  rewiring_div[
    ,
    .(
      CancerType,
      PatientID,
      PairID,
      PairOrder,
      DeltaShannonNormalized,
      AitchisonRewiringMagnitude
    )
  ],
  primary_global_pair[
    ,
    .(
      CancerType,
      PatientID,
      PairID,
      PairOrder,
      DeltaConditionalCompleteness,
      DeltaRawCompleteness,
      DeltaEvaluableStates
    )
  ],
  by = c(
    "CancerType",
    "PatientID",
    "PairID",
    "PairOrder"
  ),
  all.x = TRUE,
  sort = FALSE
)

div_link <- merge(
  div_link,
  primary_lineage_pair[
    ,
    .(
      CancerType,
      PatientID,
      PairID,
      PairOrder,
      DeltaParentLineageCoverage,
      DeltaEvaluableLineages
    )
  ],
  by = c(
    "CancerType",
    "PatientID",
    "PairID",
    "PairOrder"
  ),
  all.x = TRUE,
  sort = FALSE
)

association_list <- list(
  ConditionalCompleteness = cbind(
    data.table(
      Variable = "DeltaConditionalCompleteness"
    ),
    safe_spearman(
      div_link$DeltaShannonNormalized,
      div_link$DeltaConditionalCompleteness
    )
  ),

  RawCompleteness = cbind(
    data.table(
      Variable = "DeltaRawCompleteness"
    ),
    safe_spearman(
      div_link$DeltaShannonNormalized,
      div_link$DeltaRawCompleteness
    )
  ),

  ParentLineageCoverage = cbind(
    data.table(
      Variable = "DeltaParentLineageCoverage"
    ),
    safe_spearman(
      div_link$DeltaShannonNormalized,
      div_link$DeltaParentLineageCoverage
    )
  ),

  RewiringMagnitude = cbind(
    data.table(
      Variable = "AitchisonRewiringMagnitude"
    ),
    safe_spearman(
      div_link$DeltaShannonNormalized,
      div_link$AitchisonRewiringMagnitude
    )
  )
)

diversity_associations <- rbindlist(
  association_list,
  use.names = TRUE,
  fill = TRUE
)

diversity_associations[
  ,
  FDR :=
    p.adjust(
      p,
      method = "BH"
    )
]

write_tsv(
  div_link,
  file.path(
    OUT_DIR,
    "M2_6_diversity_completeness_link.tsv"
  )
)

write_tsv(
  diversity_associations,
  file.path(
    OUT_DIR,
    "M2_6_diversity_completeness_associations.tsv"
  )
)


# =============================================================================
# 13. DRAFT PLOTS
# =============================================================================


# -----------------------------------------------------------------------------
# 13A. Paired global conditional completeness
# -----------------------------------------------------------------------------

msg("Creating paired conditional-completeness slope plot ...")

pcc <- copy(
  primary_global_pair
)

pcc_long <- melt(
  pcc[
    ,
    .(
      CancerType,
      PatientID,
      PairID,
      PairOrder,
      GlobalConditionalCompleteness_PT,
      GlobalConditionalCompleteness_HM
    )
  ],
  id.vars = c(
    "CancerType",
    "PatientID",
    "PairID",
    "PairOrder"
  ),
  measure.vars = c(
    "GlobalConditionalCompleteness_PT",
    "GlobalConditionalCompleteness_HM"
  ),
  variable.name = "DiseaseStatus",
  value.name = "ConditionalCompleteness"
)

pcc_long[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = c(
      "GlobalConditionalCompleteness_PT",
      "GlobalConditionalCompleteness_HM"
    ),
    labels = c(
      "PT",
      "HM"
    )
  )
]

primary_test <- global_sensitivity_tests[
  PrimaryDefinition == TRUE
]

subtitle_cond <- if (
  nrow(primary_test) == 1
) {
  sprintf(
    "Parent lineage >= %d cells; state >= %d cells; paired Wilcoxon P = %.3g.",
    PRIMARY_PARENT_MIN,
    PRIMARY_STATE_MIN,
    primary_test$WilcoxonP_Conditional
  )
} else {
  paste0(
    "Parent lineage >= ",
    PRIMARY_PARENT_MIN,
    " cells; state >= ",
    PRIMARY_STATE_MIN,
    " cells."
  )
}

p_cond <- ggplot(
  pcc_long,
  aes(
    x = DiseaseStatus,
    y = ConditionalCompleteness,
    group = PairID
  )
) +
  geom_line(
    color = "#AFAFAF",
    linewidth = 0.55,
    alpha = 0.85
  ) +
  geom_point(
    aes(
      color = DiseaseStatus
    ),
    size = 2.8,
    alpha = 0.92
  ) +
  scale_color_manual(
    values = STATUS_COLORS
  ) +
  coord_cartesian(
    ylim = c(0, 1)
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(
      face = "bold"
    ),
    legend.position = "none"
  ) +
  labs(
    title = "M2.6 draft: conditional SE-state completeness in paired patients",
    subtitle = subtitle_cond,
    x = NULL,
    y = "Conditional completeness"
  )

save_plot(
  p_cond,
  "M2_6_paired_conditional_completeness_draft",
  width = 5.8,
  height = 6.0
)


# -----------------------------------------------------------------------------
# 13B. Conditional completeness sensitivity matrix
# -----------------------------------------------------------------------------

msg("Creating conditional-completeness sensitivity plot ...")

sens_plot <- copy(
  global_sensitivity_tests
)

sens_plot[
  ,
  ParentLabel := paste0(
    "Parent \u2265 ",
    ParentMin
  )
]

sens_plot[
  ,
  StateLabel := paste0(
    "State \u2265 ",
    StateMin
  )
]

p_sens <- ggplot(
  sens_plot,
  aes(
    x = StateLabel,
    y = ParentLabel
  )
) +
  geom_point(
    aes(
      size = -log10(
        pmax(
          WilcoxonP_Conditional,
          1e-12
        )
      ),
      fill = MedianDeltaConditional
    ),
    shape = 21,
    color = "#3F3F3F",
    stroke = 0.4
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D9534F",
    midpoint = 0,
    name = expression(
      "Median " * Delta * " completeness"
    )
  ) +
  scale_size_continuous(
    range = c(
      2.5,
      8
    ),
    name = expression(
      -log[10](P)
    )
  ) +
  theme_bw(
    base_size = 10.5
  ) +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_blank(),
    plot.title = element_text(
      face = "bold"
    )
  ) +
  labs(
    title = "M2.6 draft: threshold sensitivity of conditional completeness",
    subtitle = "Color = median paired HM-PT change; size = paired Wilcoxon evidence."
  )

save_plot(
  p_sens,
  "M2_6_conditional_completeness_sensitivity_draft",
  width = 6.5,
  height = 5.4
)


# -----------------------------------------------------------------------------
# 13C. Official-state paired delta map
# -----------------------------------------------------------------------------

msg("Creating official-state paired delta map ...")

state_plot <- copy(
  state_delta_summary
)

state_plot[
  ,
  SE := factor(
    SE,
    levels = FINAL_SES
  )
]

state_plot[
  ,
  SpatialEcoTyperCellType := factor(
    SpatialEcoTyperCellType,
    levels = rev(
      LINEAGE_ORDER
    )
  )
]

cap_state <- as.numeric(
  stats::quantile(
    abs(
      state_plot$MedianDeltaOccupancy
    ),
    0.95,
    na.rm = TRUE
  )
)

if (!is.finite(cap_state) || cap_state <= 0) {
  cap_state <- 1
}

state_plot[
  ,
  PlotDelta :=
    pmax(
      pmin(
        MedianDeltaOccupancy,
        cap_state
      ),
      -cap_state
    )
]

p_state <- ggplot(
  state_plot,
  aes(
    x = SE,
    y = SpatialEcoTyperCellType
  )
) +
  geom_point(
    aes(
      size = nPaired,
      fill = PlotDelta
    ),
    shape = 21,
    color = "#3F3F3F",
    stroke = 0.35,
    alpha = 0.95
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D9534F",
    midpoint = 0,
    labels = percent_format(
      accuracy = 1
    ),
    name = "Median \u0394 occupancy\nwithin parent lineage"
  ) +
  scale_size_continuous(
    range = c(
      2.0,
      7.5
    ),
    breaks = c(
      3,
      6,
      9,
      12
    ),
    name = "Paired patients"
  ) +
  theme_bw(
    base_size = 10.5
  ) +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(
      face = "bold"
    ),
    plot.title = element_text(
      face = "bold"
    )
  ) +
  labs(
    title = "M2.6 draft: official SE-specific lineage-state remodeling",
    subtitle = paste0(
      "Parent lineage \u2265 ",
      PRIMARY_PARENT_MIN,
      " cells; occupancy is normalized within each parent lineage."
    )
  )

save_plot(
  p_state,
  "M2_6_official_state_delta_map_draft",
  width = 9.2,
  height = 6.4
)


# -----------------------------------------------------------------------------
# 13D. Diversity contraction vs conditional completeness
# -----------------------------------------------------------------------------

msg("Creating diversity-vs-completeness plot ...")

assoc_cond <- diversity_associations[
  Variable == "DeltaConditionalCompleteness"
]

assoc_text <- if (
  nrow(assoc_cond) == 1 &&
    is.finite(
      assoc_cond$rho
    )
) {
  sprintf(
    "Spearman \u03c1 = %.2f, P = %.3g",
    assoc_cond$rho,
    assoc_cond$p
  )
} else {
  "Spearman association not estimable"
}

p_link <- ggplot(
  div_link,
  aes(
    x = DeltaConditionalCompleteness,
    y = DeltaShannonNormalized,
    color = CancerType
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    color = "#999999"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    color = "#999999"
  ) +
  geom_point(
    size = 3.1,
    alpha = 0.9
  ) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 0.55,
    linetype = 2,
    color = "#666666"
  ) +
  theme_bw(
    base_size = 10.5
  ) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(
      face = "bold"
    )
  ) +
  labs(
    title = "M2.6 draft: diversity contraction versus conditional completeness",
    subtitle = assoc_text,
    x = expression(
      Delta * " conditional completeness (HM - PT)"
    ),
    y = expression(
      Delta * " normalized Shannon (HM - PT)"
    ),
    color = "Cancer type"
  )

save_plot(
  p_link,
  "M2_6_diversity_vs_conditional_completeness_draft",
  width = 7.1,
  height = 5.7
)


# -----------------------------------------------------------------------------
# 13E. Parent-lineage coverage QC
# -----------------------------------------------------------------------------

msg("Creating parent-lineage coverage QC plot ...")

plc <- copy(
  primary_lineage_pair
)

plc_long <- melt(
  plc[
    ,
    .(
      CancerType,
      PatientID,
      PairID,
      PairOrder,
      ParentLineageCoverage_PT,
      ParentLineageCoverage_HM
    )
  ],
  id.vars = c(
    "CancerType",
    "PatientID",
    "PairID",
    "PairOrder"
  ),
  measure.vars = c(
    "ParentLineageCoverage_PT",
    "ParentLineageCoverage_HM"
  ),
  variable.name = "DiseaseStatus",
  value.name = "ParentLineageCoverage"
)

plc_long[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = c(
      "ParentLineageCoverage_PT",
      "ParentLineageCoverage_HM"
    ),
    labels = c(
      "PT",
      "HM"
    )
  )
]

parent_test_primary <- lineage_coverage_tests[
  ParentMin == PRIMARY_PARENT_MIN
]

subtitle_parent <- if (
  nrow(parent_test_primary) == 1
) {
  sprintf(
    "Parent-lineage threshold \u2265 %d cells; paired Wilcoxon P = %.3g.",
    PRIMARY_PARENT_MIN,
    parent_test_primary$WilcoxonP
  )
} else {
  paste0(
    "Parent-lineage threshold \u2265 ",
    PRIMARY_PARENT_MIN,
    " cells."
  )
}

p_parent <- ggplot(
  plc_long,
  aes(
    x = DiseaseStatus,
    y = ParentLineageCoverage,
    group = PairID
  )
) +
  geom_line(
    color = "#AFAFAF",
    linewidth = 0.55,
    alpha = 0.85
  ) +
  geom_point(
    aes(
      color = DiseaseStatus
    ),
    size = 2.8,
    alpha = 0.92
  ) +
  scale_color_manual(
    values = STATUS_COLORS
  ) +
  coord_cartesian(
    ylim = c(0, 1)
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(
      face = "bold"
    ),
    legend.position = "none"
  ) +
  labs(
    title = "M2.6 draft: parent-lineage evaluability in paired patients",
    subtitle = subtitle_parent,
    x = NULL,
    y = "Fraction of 9 parent lineages evaluable"
  )

save_plot(
  p_parent,
  "M2_6_parent_lineage_coverage_QC_draft",
  width = 5.8,
  height = 6.0
)


# =============================================================================
# 14. REPORT
# =============================================================================

msg("Writing M2.6 report ...")

primary_global_test <- global_sensitivity_tests[
  PrimaryDefinition == TRUE
]

primary_lineage_test <- lineage_coverage_tests[
  ParentMin == PRIMARY_PARENT_MIN
]

top_increase <- state_delta_summary[
  order(
    -MedianDeltaOccupancy
  )
][
  1:min(
    10,
    .N
  ),
  .(
    StateKey,
    SE,
    SpatialEcoTyperCellType,
    nPaired,
    MedianDeltaOccupancy,
    WilcoxonP,
    FDR
  )
]

top_decrease <- state_delta_summary[
  order(
    MedianDeltaOccupancy
  )
][
  1:min(
    10,
    .N
  ),
  .(
    StateKey,
    SE,
    SpatialEcoTyperCellType,
    nPaired,
    MedianDeltaOccupancy,
    WilcoxonP,
    FDR
  )
]

n_state_fdr <- sum(
  state_delta_summary$FDR < 0.05,
  na.rm = TRUE
)

report_lines <- c(
  "M2.6 SE-SPECIFIC LINEAGE-STATE EXPLANATION / QC REPORT",
  paste0(
    "Generated: ",
    format(
      Sys.time(),
      "%Y-%m-%d %H:%M:%S"
    )
  ),
  "",
  "SCOPE",
  "Compact explanatory/QC layer before M3.",
  "No SE redefinition, no new clustering, no host-organ convergence test.",
  "",
  "REFERENCE",
  paste0(
    "Frozen official SE-specific states: ",
    nrow(
      reference_states
    )
  ),
  "",
  "PRIMARY CONDITIONAL-COMPLETENESS DEFINITION",
  paste0(
    "Parent lineage evaluable if >= ",
    PRIMARY_PARENT_MIN,
    " cells/sample."
  ),
  paste0(
    "Official state observed if >= ",
    PRIMARY_STATE_MIN,
    " cells/sample."
  ),
  "",
  "PRIMARY GLOBAL CONDITIONAL COMPLETENESS",
  paste(
    capture.output(
      print(
        primary_global_test
      )
    ),
    collapse = "\n"
  ),
  "",
  "PARENT-LINEAGE EVALUABILITY QC",
  paste(
    capture.output(
      print(
        primary_lineage_test
      )
    ),
    collapse = "\n"
  ),
  "",
  "THRESHOLD SENSITIVITY",
  paste(
    capture.output(
      print(
        global_sensitivity_tests
      )
    ),
    collapse = "\n"
  ),
  "",
  "PAIRED SE-LEVEL CONDITIONAL COMPLETENESS",
  paste(
    capture.output(
      print(
        se_conditional_summary
      )
    ),
    collapse = "\n"
  ),
  "",
  "DIVERSITY / COMPLETENESS ASSOCIATIONS",
  paste(
    capture.output(
      print(
        diversity_associations
      )
    ),
    collapse = "\n"
  ),
  "",
  "OFFICIAL STATE-LEVEL PAIRED TESTING",
  paste0(
    "States with BH-FDR < 0.05: ",
    n_state_fdr,
    " / ",
    nrow(
      state_delta_summary
    )
  ),
  "",
  "TOP STATE OCCUPANCY INCREASES",
  paste(
    capture.output(
      print(
        top_increase
      )
    ),
    collapse = "\n"
  ),
  "",
  "TOP STATE OCCUPANCY DECREASES",
  paste(
    capture.output(
      print(
        top_decrease
      )
    ),
    collapse = "\n"
  ),
  "",
  "KEY OUTPUTS",
  file.path(
    OUT_DIR,
    "M2_6_sample_official_state_master.tsv.gz"
  ),
  file.path(
    OUT_DIR,
    "M2_6_global_conditional_completeness_sensitivity_tests.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_6_parent_lineage_coverage_tests.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_6_paired_SE_conditional_completeness_summary.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_6_official_state_paired_delta_summary.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_6_diversity_completeness_associations.tsv"
  ),
  "",
  "DRAFT PLOTS",
  file.path(
    PLOT_DIR,
    "M2_6_paired_conditional_completeness_draft.png"
  ),
  file.path(
    PLOT_DIR,
    "M2_6_conditional_completeness_sensitivity_draft.png"
  ),
  file.path(
    PLOT_DIR,
    "M2_6_official_state_delta_map_draft.png"
  ),
  file.path(
    PLOT_DIR,
    "M2_6_diversity_vs_conditional_completeness_draft.png"
  ),
  file.path(
    PLOT_DIR,
    "M2_6_parent_lineage_coverage_QC_draft.png"
  )
)

writeLines(
  report_lines,
  REPORT_FILE,
  useBytes = TRUE
)

msg("")
msg("Done.")
msg("Report: ", REPORT_FILE)
msg("Output directory: ", OUT_DIR)
