#!/usr/bin/env Rscript

# =============================================================================
# M4_4_targeted_constituent_state_anchoring_SE6_SE7.R
#
# PROJECT
#   Pan-cancer spatial ecotype rewiring during metastatic progression
#
# M4.4 BIOLOGICAL QUESTION
#   Can the two SE-level remodeling modes prioritized in M4.1-M4.3 be
#   biologically anchored to their official Spatial EcoTyper constituent states?
#
# PRIORITIZED SEs
#   SE7 = recurrent PT -> HM increase across repeatedly sampled cancer origins
#   SE6 = strongly origin-conditioned PT -> HM remodeling / rank reversal
#
# STUDY OBJECT
#   Official SE-specific lineage states, quantified CONDITIONALLY within their
#   parent lineages:
#
#       State occupancy within parent lineage
#       = n(cells assigned to the official SE-specific state)
#         / n(cells in the corresponding parent lineage)
#
#   This deliberately avoids returning to ordinary whole-sample cell abundance.
#
# ANALYSIS SCOPE
#   Primary interpretive cohort: Core-6
#     CRC, PDAC, GC, UVM, LUAD, TNBC
#
#   The two single-patient origins PNET/SINET are not used for the main M4.4
#   state-level anchoring because M4.3 showed that the repeated-origin Core-6
#   pattern is more informative for prioritization.
#
# IMPORTANT BOUNDARIES
#   - Reuses frozen M2.6 parent-lineage-normalized state occupancies.
#   - Does NOT reload the 460k-cell atlas.
#   - Does NOT rerun RecoverSE.
#   - Does NOT rescreen all 38 states.
#   - Does NOT perform DEG, pathway, TF or CellChat analysis.
#   - Does NOT define a new score/index.
#   - No new hypothesis-testing/FDR screen is performed.
#   - State-level results are explanatory/anchoring evidence, not independent
#     validation of the SE-level findings.
#
# MAIN QUESTIONS
#   1) SE7:
#      Is the recurrent SE7 increase represented across multiple constituent
#      lineage states, or mainly by one lineage-associated component?
#
#   2) SE6:
#      Do the opposite SE6 remodeling directions across cancer origins also
#      appear across multiple constituent lineage states?
#
# OUTPUT ROOT
#   ./SE_metastasis/results/01_panCancer_LM/M4_origin_SE_organization/
#     M4_4_constituent_state_anchoring/
#
# MAIN OUTPUTS
#   M4_4_selected_reference_architecture.tsv
#   M4_4_core6_cancer_state_effects.tsv
#   M4_4_core6_paired_state_deltas.tsv
#   M4_4_core6_paired_state_summary.tsv
#   M4_4_multilineage_support_by_cancer.tsv
#   M4_4_SElevel_and_constituent_state_summary.tsv
#
#   plots/M4_4_core6_cancer_state_effect_map_draft.png/pdf
#   plots/M4_4_core6_paired_state_summary_draft.png/pdf
#
#   reports/M4_4_constituent_state_anchoring_report.txt
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

M2_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M2_SE_landscape"
)

M21_DIR <- file.path(
  M2_ROOT,
  "M2_1_quantification"
)

M26_DIR <- file.path(
  M2_ROOT,
  "M2_6_state_QC"
)

M4_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M4_origin_SE_organization"
)

M43_DIR <- file.path(
  M4_ROOT,
  "M4_3_remodeling_pattern"
)

OUT_DIR <- file.path(
  M4_ROOT,
  "M4_4_constituent_state_anchoring"
)

PLOT_DIR <- file.path(
  OUT_DIR,
  "plots"
)

REPORT_DIR <- file.path(
  OUT_DIR,
  "reports"
)

for (d in c(
  OUT_DIR,
  PLOT_DIR,
  REPORT_DIR
)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

REPORT_FILE <- file.path(
  REPORT_DIR,
  "M4_4_constituent_state_anchoring_report.txt"
)

CORE6_CANCERS <- c(
  "CRC",
  "PDAC",
  "GC",
  "UVM",
  "LUAD",
  "TNBC"
)

PAIRED_CORE6_CANCERS <- c(
  "CRC",
  "PDAC",
  "GC",
  "UVM"
)

FOCUS_SES <- c(
  "SE6",
  "SE7"
)

LINEAGE_ORDER <- c(
  "B",
  "Plasma",
  "CD4T",
  "CD8T",
  "NK",
  "Macrophage",
  "DC",
  "Fibroblast",
  "Endothelial"
)


# -----------------------------------------------------------------------------
# 1. PACKAGES
# -----------------------------------------------------------------------------

required_pkgs <- c(
  "data.table",
  "ggplot2"
)

missing_pkgs <- required_pkgs[
  !vapply(
    required_pkgs,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_pkgs) > 0L) {
  stop(
    "Missing required package(s): ",
    paste(
      missing_pkgs,
      collapse = ", "
    )
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})


# -----------------------------------------------------------------------------
# 2. HELPERS
# -----------------------------------------------------------------------------

msg <- function(...) {
  cat(
    paste0(...),
    "\n"
  )
}

write_tsv <- function(
  x,
  path
) {
  fwrite(
    x,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
}

safe_mean <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  mean(x)
}

safe_median <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  median(x)
}

safe_min <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  min(x)
}

direction_label <- function(
  x,
  tol = 1e-12
) {

  ifelse(
    !is.finite(x),
    NA_character_,
    ifelse(
      x > tol,
      "Increase",
      ifelse(
        x < -tol,
        "Decrease",
        "Zero"
      )
    )
  )
}

evidence_tier <- function(
  n_pt,
  n_hm
) {

  min_n <- pmin(
    n_pt,
    n_hm
  )

  fifelse(
    min_n >= 3,
    "Tier1_nPTnHM_ge3",
    fifelse(
      min_n >= 2,
      "Tier2_nPTnHM_ge2",
      "Tier3_individual_or_sparse"
    )
  )
}

collapse_names <- function(x) {

  x <- unique(
    x[
      !is.na(x) &
        nzchar(x)
    ]
  )

  if (length(x) == 0L) {
    return("None")
  }

  paste(
    x,
    collapse = ", "
  )
}

format_num <- function(
  x,
  digits = 2
) {

  ifelse(
    is.finite(x),
    formatC(
      x,
      format = "f",
      digits = digits
    ),
    "NA"
  )
}


# -----------------------------------------------------------------------------
# 3. INPUT FILES
# -----------------------------------------------------------------------------

reference_file <- file.path(
  M21_DIR,
  "M2_1_reference_SE_specific_states.tsv"
)

patient_occupancy_file <- file.path(
  M26_DIR,
  "M2_6_patient_state_occupancy_within_parent_lineage.tsv"
)

paired_delta_file <- file.path(
  M26_DIR,
  "M2_6_paired_official_state_occupancy_deltas.tsv"
)

m43_effect_file <- file.path(
  M43_DIR,
  "M4_3_selected_SE_cancer_effects_full8_core6.tsv"
)

m43_screen_file <- file.path(
  M43_DIR,
  "M4_3_selected_SE_screening_summary.tsv"
)

required_files <- c(
  reference_file,
  patient_occupancy_file,
  paired_delta_file,
  m43_effect_file,
  m43_screen_file
)

missing_files <- required_files[
  !file.exists(
    required_files
  )
]

if (length(missing_files) > 0L) {

  stop(
    "Required frozen input file(s) not found:\n",
    paste(
      missing_files,
      collapse = "\n"
    )
  )
}


# -----------------------------------------------------------------------------
# 4. READ INPUTS
# -----------------------------------------------------------------------------

msg(
  "Reading frozen M2.6 and M4.3 inputs ..."
)

reference_states <- fread(
  reference_file,
  na.strings = c(
    "NA",
    ""
  )
)

patient_occ <- fread(
  patient_occupancy_file,
  na.strings = c(
    "NA",
    ""
  )
)

paired_delta <- fread(
  paired_delta_file,
  na.strings = c(
    "NA",
    ""
  )
)

m43_effect <- fread(
  m43_effect_file,
  na.strings = c(
    "NA",
    ""
  )
)

m43_screen <- fread(
  m43_screen_file,
  na.strings = c(
    "NA",
    ""
  )
)


# -----------------------------------------------------------------------------
# 5. INPUT AUDIT / COLUMN HARMONIZATION
# -----------------------------------------------------------------------------

# Reference architecture may use either FinalSE/CellType or SE/
# SpatialEcoTyperCellType depending on the frozen M2.1 export.
if (
  !"SE" %in%
    names(reference_states)
) {

  if (
    "FinalSE" %in%
      names(reference_states)
  ) {
    setnames(
      reference_states,
      "FinalSE",
      "SE"
    )
  }
}

if (
  !"SpatialEcoTyperCellType" %in%
    names(reference_states)
) {

  if (
    "CellType" %in%
      names(reference_states)
  ) {
    setnames(
      reference_states,
      "CellType",
      "SpatialEcoTyperCellType"
    )
  }
}

reference_required <- c(
  "StateKey",
  "SE",
  "SpatialEcoTyperCellType"
)

patient_required <- c(
  "CancerType",
  "PatientID",
  "DiseaseStatus",
  "StateKey",
  "SE",
  "SpatialEcoTyperCellType",
  "StateOccupancyWithinLineage"
)

paired_required <- c(
  "CancerType",
  "PatientID",
  "StateKey",
  "SE",
  "SpatialEcoTyperCellType",
  "PT",
  "HM",
  "DeltaOccupancyWithinLineage"
)

m43_required <- c(
  "Cohort",
  "CancerType",
  "SE",
  "DeltaCLR_Median"
)

for (nm in reference_required) {

  if (
    !nm %in%
      names(reference_states)
  ) {
    stop(
      "Reference table missing required column: ",
      nm
    )
  }
}

for (nm in patient_required) {

  if (
    !nm %in%
      names(patient_occ)
  ) {
    stop(
      "Patient occupancy table missing required column: ",
      nm
    )
  }
}

for (nm in paired_required) {

  if (
    !nm %in%
      names(paired_delta)
  ) {
    stop(
      "Paired state-delta table missing required column: ",
      nm
    )
  }
}

for (nm in m43_required) {

  if (
    !nm %in%
      names(m43_effect)
  ) {
    stop(
      "M4.3 effect table missing required column: ",
      nm
    )
  }
}

# Disease status audit.
if (
  !all(
    patient_occ$DiseaseStatus %in%
      c(
        "PT",
        "HM"
      )
  )
) {

  unexpected_status <- setdiff(
    unique(
      patient_occ$DiseaseStatus
    ),
    c(
      "PT",
      "HM"
    )
  )

  warning(
    "Non-PT/HM statuses are present in M2.6 patient occupancy and will be ignored: ",
    paste(
      unexpected_status,
      collapse = ", "
    )
  )
}


# -----------------------------------------------------------------------------
# 6. FREEZE SELECTED OFFICIAL REFERENCE ARCHITECTURE
# -----------------------------------------------------------------------------

msg(
  "Freezing official reference architecture for SE6 and SE7 ..."
)

selected_reference <- copy(
  reference_states[
    SE %in%
      FOCUS_SES
  ]
)

selected_reference[
  ,
  SEOrder := match(
    SE,
    FOCUS_SES
  )
]

selected_reference[
  ,
  LineageOrder := match(
    SpatialEcoTyperCellType,
    LINEAGE_ORDER
  )
]

setorder(
  selected_reference,
  SEOrder,
  LineageOrder
)

write_tsv(
  selected_reference,
  file.path(
    OUT_DIR,
    "M4_4_selected_reference_architecture.tsv"
  )
)

reference_summary <- selected_reference[
  ,
  .(
    nConstituentStates = .N,
    ConstituentLineages = paste(
      SpatialEcoTyperCellType,
      collapse = ", "
    ),
    StateKeys = paste(
      StateKey,
      collapse = ", "
    )
  ),
  by = SE
]


# -----------------------------------------------------------------------------
# 7. CORE-6 PATIENT-LEVEL STATE OCCUPANCY
#
# M2.6 already required parent lineage >=20 cells/sample before a sample
# contributed to patient-level state occupancy.
# -----------------------------------------------------------------------------

msg(
  "Selecting Core-6 patient-level state occupancies for SE6 and SE7 ..."
)

core6_patient_occ <- copy(
  patient_occ[
    CancerType %in%
      CORE6_CANCERS &
      DiseaseStatus %in%
      c(
        "PT",
        "HM"
      ) &
      SE %in%
      FOCUS_SES
  ]
)

core6_patient_occ[
  ,
  CancerOrder := match(
    CancerType,
    CORE6_CANCERS
  )
]

core6_patient_occ[
  ,
  SEOrder := match(
    SE,
    FOCUS_SES
  )
]

core6_patient_occ[
  ,
  LineageOrder := match(
    SpatialEcoTyperCellType,
    LINEAGE_ORDER
  )
]

setorder(
  core6_patient_occ,
  SEOrder,
  CancerOrder,
  LineageOrder,
  DiseaseStatus,
  PatientID
)

write_tsv(
  core6_patient_occ,
  file.path(
    OUT_DIR,
    "M4_4_core6_patient_state_occupancy.tsv"
  )
)


# -----------------------------------------------------------------------------
# 8. CANCER-LEVEL STATE EFFECTS
#
# For each cancer / SE / constituent lineage:
#   PT median patient occupancy
#   HM median patient occupancy
#   Delta median occupancy = HM - PT
#
# Means are also retained descriptively.
# -----------------------------------------------------------------------------

msg(
  "Calculating Core-6 cancer-level constituent-state effects ..."
)

cancer_status_state <- core6_patient_occ[
  ,
  .(
    nPatients = uniqueN(
      PatientID
    ),

    MeanOccupancy = safe_mean(
      StateOccupancyWithinLineage
    ),

    MedianOccupancy = safe_median(
      StateOccupancyWithinLineage
    )
  ),
  by = .(
    CancerType,
    SE,
    StateKey,
    SpatialEcoTyperCellType,
    DiseaseStatus
  )
]

cancer_state_wide <- dcast(
  cancer_status_state,
  CancerType +
    SE +
    StateKey +
    SpatialEcoTyperCellType ~
    DiseaseStatus,
  value.var = c(
    "nPatients",
    "MeanOccupancy",
    "MedianOccupancy"
  )
)

# Ensure expected columns exist even if sparse.
expected_wide_cols <- c(
  "nPatients_PT",
  "nPatients_HM",
  "MeanOccupancy_PT",
  "MeanOccupancy_HM",
  "MedianOccupancy_PT",
  "MedianOccupancy_HM"
)

for (nm in expected_wide_cols) {

  if (
    !nm %in%
      names(cancer_state_wide)
  ) {
    cancer_state_wide[
      ,
      (nm) := NA_real_
    ]
  }
}

cancer_state_wide[
  ,
  DeltaMedianOccupancy :=
    MedianOccupancy_HM -
    MedianOccupancy_PT
]

cancer_state_wide[
  ,
  DeltaMeanOccupancy :=
    MeanOccupancy_HM -
    MeanOccupancy_PT
]

cancer_state_wide[
  ,
  DeltaMedianOccupancyPP :=
    100 *
    DeltaMedianOccupancy
]

cancer_state_wide[
  ,
  DeltaMeanOccupancyPP :=
    100 *
    DeltaMeanOccupancy
]

cancer_state_wide[
  ,
  Direction := direction_label(
    DeltaMedianOccupancy
  )
]

cancer_state_wide[
  ,
  EvidenceTier := evidence_tier(
    nPatients_PT,
    nPatients_HM
  )
]

cancer_state_wide[
  ,
  CancerOrder := match(
    CancerType,
    CORE6_CANCERS
  )
]

cancer_state_wide[
  ,
  SEOrder := match(
    SE,
    FOCUS_SES
  )
]

cancer_state_wide[
  ,
  LineageOrder := match(
    SpatialEcoTyperCellType,
    LINEAGE_ORDER
  )
]

setorder(
  cancer_state_wide,
  SEOrder,
  CancerOrder,
  LineageOrder
)

write_tsv(
  cancer_state_wide,
  file.path(
    OUT_DIR,
    "M4_4_core6_cancer_state_effects.tsv"
  )
)


# -----------------------------------------------------------------------------
# 9. PAIRED-PATIENT STATE DELTAS — CORE-6
#
# Only true paired patients are retained.
# PT and HM occupancies are both required for the state to be evaluable.
# -----------------------------------------------------------------------------

msg(
  "Selecting Core-6 paired-patient state deltas ..."
)

core6_paired <- copy(
  paired_delta[
    CancerType %in%
      CORE6_CANCERS &
      SE %in%
      FOCUS_SES
  ]
)

core6_paired[
  ,
  EvaluablePair :=
    is.finite(PT) &
    is.finite(HM) &
    is.finite(
      DeltaOccupancyWithinLineage
    )
]

core6_paired[
  ,
  DeltaOccupancyPP :=
    100 *
    DeltaOccupancyWithinLineage
]

core6_paired[
  ,
  Direction := direction_label(
    DeltaOccupancyWithinLineage
  )
]

core6_paired[
  ,
  PatientLabel := paste0(
    CancerType,
    " | ",
    PatientID
  )
]

core6_paired[
  ,
  CancerOrder := match(
    CancerType,
    CORE6_CANCERS
  )
]

core6_paired[
  ,
  SEOrder := match(
    SE,
    FOCUS_SES
  )
]

core6_paired[
  ,
  LineageOrder := match(
    SpatialEcoTyperCellType,
    LINEAGE_ORDER
  )
]

setorder(
  core6_paired,
  SEOrder,
  CancerOrder,
  PatientID,
  LineageOrder
)

write_tsv(
  core6_paired,
  file.path(
    OUT_DIR,
    "M4_4_core6_paired_state_deltas.tsv"
  )
)


# -----------------------------------------------------------------------------
# 10. PAIRED-PATIENT STATE SUMMARY
#
# No new significance tests are run here.
# -----------------------------------------------------------------------------

paired_state_summary <- core6_paired[
  EvaluablePair == TRUE,
  .(
    nPaired = .N,

    MedianDeltaOccupancy =
      safe_median(
        DeltaOccupancyWithinLineage
      ),

    MeanDeltaOccupancy =
      safe_mean(
        DeltaOccupancyWithinLineage
      ),

    MedianDeltaOccupancyPP =
      safe_median(
        DeltaOccupancyPP
      ),

    MeanDeltaOccupancyPP =
      safe_mean(
        DeltaOccupancyPP
      ),

    nIncrease =
      sum(
        Direction == "Increase",
        na.rm = TRUE
      ),

    nDecrease =
      sum(
        Direction == "Decrease",
        na.rm = TRUE
      ),

    nZero =
      sum(
        Direction == "Zero",
        na.rm = TRUE
      ),

    IncreasingPatients =
      collapse_names(
        PatientLabel[
          Direction == "Increase"
        ]
      ),

    DecreasingPatients =
      collapse_names(
        PatientLabel[
          Direction == "Decrease"
        ]
      )
  ),
  by = .(
    SE,
    StateKey,
    SpatialEcoTyperCellType
  )
]

paired_state_summary[
  ,
  SEOrder := match(
    SE,
    FOCUS_SES
  )
]

paired_state_summary[
  ,
  LineageOrder := match(
    SpatialEcoTyperCellType,
    LINEAGE_ORDER
  )
]

setorder(
  paired_state_summary,
  SEOrder,
  LineageOrder
)

write_tsv(
  paired_state_summary,
  file.path(
    OUT_DIR,
    "M4_4_core6_paired_state_summary.tsv"
  )
)


# -----------------------------------------------------------------------------
# 11. MULTILINEAGE SUPPORT BY CANCER
#
# Descriptive counts only:
#   how many official constituent states increased / decreased within a cancer.
#
# This is NOT a new score.
# -----------------------------------------------------------------------------

msg(
  "Summarizing multilineage support by cancer ..."
)

multilineage_support <- cancer_state_wide[
  is.finite(
    DeltaMedianOccupancy
  ),
  .(
    nConstituentStatesEvaluable = .N,

    nStateIncrease =
      sum(
        Direction == "Increase",
        na.rm = TRUE
      ),

    nStateDecrease =
      sum(
        Direction == "Decrease",
        na.rm = TRUE
      ),

    nStateZero =
      sum(
        Direction == "Zero",
        na.rm = TRUE
      ),

    MedianStateDeltaOccupancyPP =
      safe_median(
        DeltaMedianOccupancyPP
      ),

    IncreasingLineages =
      collapse_names(
        SpatialEcoTyperCellType[
          Direction == "Increase"
        ]
      ),

    DecreasingLineages =
      collapse_names(
        SpatialEcoTyperCellType[
          Direction == "Decrease"
        ]
      )
  ),
  by = .(
    CancerType,
    SE
  )
]

multilineage_support[
  ,
  CancerOrder := match(
    CancerType,
    CORE6_CANCERS
  )
]

multilineage_support[
  ,
  SEOrder := match(
    SE,
    FOCUS_SES
  )
]

setorder(
  multilineage_support,
  SEOrder,
  CancerOrder
)


# -----------------------------------------------------------------------------
# 12. MERGE WITH M4.3 SE-LEVEL DELTACLR
#
# This explicitly keeps the higher-order SE result and the explanatory
# constituent-state layer side by side.
# -----------------------------------------------------------------------------

m43_core6 <- copy(
  m43_effect[
    Cohort == "Core-6" &
      CancerType %in%
      CORE6_CANCERS &
      SE %in%
      FOCUS_SES
  ]
)

m43_core6 <- m43_core6[
  ,
  .(
    CancerType,
    SE,
    SE_DeltaCLR_Median =
      DeltaCLR_Median
  )
]

se_and_state_summary <- merge(
  multilineage_support,
  m43_core6,
  by = c(
    "CancerType",
    "SE"
  ),
  all.x = TRUE,
  sort = FALSE
)

se_and_state_summary[
  ,
  SE_Direction := direction_label(
    SE_DeltaCLR_Median
  )
]

se_and_state_summary[
  ,
  CancerOrder := match(
    CancerType,
    CORE6_CANCERS
  )
]

se_and_state_summary[
  ,
  SEOrder := match(
    SE,
    FOCUS_SES
  )
]

setorder(
  se_and_state_summary,
  SEOrder,
  CancerOrder
)

write_tsv(
  multilineage_support,
  file.path(
    OUT_DIR,
    "M4_4_multilineage_support_by_cancer.tsv"
  )
)

write_tsv(
  se_and_state_summary,
  file.path(
    OUT_DIR,
    "M4_4_SElevel_and_constituent_state_summary.tsv"
  )
)


# -----------------------------------------------------------------------------
# 13. FIGURE A — CANCER × CONSTITUENT-STATE EFFECT MAP
#
# Color = direction/magnitude of parent-lineage-normalized occupancy change
# Size  = absolute occupancy change
# Shape = state-level evaluability tier
#
# Values are percentage-point changes for interpretability.
# -----------------------------------------------------------------------------

msg(
  "Drawing cancer-level constituent-state effect map ..."
)

plot_cancer_state <- copy(
  cancer_state_wide[
    is.finite(
      DeltaMedianOccupancyPP
    )
  ]
)

plot_cancer_state[
  ,
  CancerType := factor(
    CancerType,
    levels = rev(
      CORE6_CANCERS
    )
  )
]

plot_cancer_state[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SES
  )
]

plot_cancer_state[
  ,
  SpatialEcoTyperCellType := factor(
    SpatialEcoTyperCellType,
    levels = LINEAGE_ORDER
  )
]

plot_cancer_state[
  ,
  EvidenceTier := factor(
    EvidenceTier,
    levels = c(
      "Tier1_nPTnHM_ge3",
      "Tier2_nPTnHM_ge2",
      "Tier3_individual_or_sparse"
    )
  )
]

max_abs_delta <- max(
  abs(
    plot_cancer_state$DeltaMedianOccupancyPP
  ),
  na.rm = TRUE
)

if (
  !is.finite(
    max_abs_delta
  ) ||
    max_abs_delta <= 0
) {
  max_abs_delta <- 1
}

p1 <- ggplot(
  plot_cancer_state,
  aes(
    x = SpatialEcoTyperCellType,
    y = CancerType
  )
) +
  geom_hline(
    yintercept = seq(
      1.5,
      length(
        CORE6_CANCERS
      ) - 0.5,
      by = 1
    ),
    linewidth = 0.25,
    color = "grey92"
  ) +
  geom_point(
    aes(
      size = abs(
        DeltaMedianOccupancyPP
      ),
      color = DeltaMedianOccupancyPP,
      shape = EvidenceTier
    ),
    stroke = 0.75,
    alpha = 0.92
  ) +
  scale_color_gradient2(
    low = "#2c7bb6",
    mid = "white",
    high = "#d7191c",
    midpoint = 0,
    limits = c(
      -max_abs_delta,
      max_abs_delta
    ),
    name = expression(
      Delta *
        " occupancy (pp)"
    )
  ) +
  scale_size_continuous(
    range = c(
      2.2,
      8
    ),
    name = expression(
      "|" *
        Delta *
        " occupancy|"
    )
  ) +
  scale_shape_manual(
    values = c(
      "Tier1_nPTnHM_ge3" = 16,
      "Tier2_nPTnHM_ge2" = 17,
      "Tier3_individual_or_sparse" = 15
    ),
    labels = c(
      "nPT/nHM >= 3",
      "nPT/nHM >= 2",
      "sparse evaluability"
    ),
    name = "State evaluability"
  ) +
  facet_wrap(
    ~ SE,
    nrow = 1,
    scales = "free_x"
  ) +
  labs(
    x = "Official constituent lineage state",
    y = NULL,
    title = "Constituent-state remodeling of prioritized spatial ecotypes",
    subtitle = paste0(
      "Core-6; change in official SE-specific state occupancy within each parent lineage. ",
      "This is an explanatory decomposition of SE6 and SE7, not a new state screen."
    )
  ) +
  theme_classic(
    base_size = 10.8
  ) +
  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold",
      size = 11
    ),

    axis.text.x = element_text(
      angle = 40,
      hjust = 1
    ),

    legend.position = "right",

    plot.title.position = "plot",

    panel.spacing = grid::unit(
      1.5,
      "lines"
    )
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_4_core6_cancer_state_effect_map_draft.png"
  ),
  plot = p1,
  width = 11.6,
  height = 6.0,
  dpi = 320,
  bg = "white"
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_4_core6_cancer_state_effect_map_draft.pdf"
  ),
  plot = p1,
  width = 11.6,
  height = 6.0,
  device = cairo_pdf,
  bg = "white"
)


# -----------------------------------------------------------------------------
# 14. FIGURE B — PAIRED-PATIENT STATE SUMMARY
#
# Compact within-patient support:
#   x = median paired Delta occupancy
#   y = constituent lineage
#   point size = number of evaluable paired patients
#   annotation = nIncrease / nDecrease
# -----------------------------------------------------------------------------

msg(
  "Drawing paired-patient constituent-state summary ..."
)

plot_paired_summary <- copy(
  paired_state_summary
)

plot_paired_summary[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SES
  )
]

plot_paired_summary[
  ,
  SpatialEcoTyperCellType := factor(
    SpatialEcoTyperCellType,
    levels = rev(
      LINEAGE_ORDER
    )
  )
]

plot_paired_summary[
  ,
  DirectionSummary := paste0(
    nIncrease,
    "\u2191 / ",
    nDecrease,
    "\u2193; n=",
    nPaired
  )
]

p2 <- ggplot(
  plot_paired_summary,
  aes(
    x = MedianDeltaOccupancyPP,
    y = SpatialEcoTyperCellType
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.4
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = MedianDeltaOccupancyPP,
      yend = SpatialEcoTyperCellType
    ),
    linewidth = 0.5,
    color = "grey55"
  ) +
  geom_point(
    aes(
      size = nPaired
    ),
    alpha = 0.9
  ) +
  geom_text(
    aes(
      label = DirectionSummary
    ),
    hjust = ifelse(
      plot_paired_summary$MedianDeltaOccupancyPP >= 0,
      -0.15,
      1.15
    ),
    size = 3.0,
    check_overlap = FALSE
  ) +
  scale_size_continuous(
    range = c(
      2.5,
      5.5
    ),
    name = "Evaluable pairs"
  ) +
  facet_wrap(
    ~ SE,
    nrow = 1,
    scales = "free_y"
  ) +
  labs(
    x = expression(
      "Median paired " *
        Delta *
        " occupancy within parent lineage (percentage points)"
    ),
    y = NULL,
    title = "Within-patient support for constituent-state remodeling",
    subtitle = paste0(
      "Core-6 matched PT-HM patients; only pairs with both PT and HM parent-lineage evaluability contribute."
    )
  ) +
  theme_classic(
    base_size = 10.8
  ) +
  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold",
      size = 11
    ),

    legend.position = "top",

    plot.title.position = "plot",

    panel.spacing = grid::unit(
      1.5,
      "lines"
    )
  ) +
  coord_cartesian(
    clip = "off"
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_4_core6_paired_state_summary_draft.png"
  ),
  plot = p2,
  width = 10.4,
  height = 5.8,
  dpi = 320,
  bg = "white"
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_4_core6_paired_state_summary_draft.pdf"
  ),
  plot = p2,
  width = 10.4,
  height = 5.8,
  device = cairo_pdf,
  bg = "white"
)


# -----------------------------------------------------------------------------
# 15. REPORT
# -----------------------------------------------------------------------------

msg(
  "Writing M4.4 report ..."
)

report_lines <- c(

  "M4.4 — TARGETED CONSTITUENT-STATE ANCHORING OF SE6 AND SE7",
  "Project: Pan-cancer spatial ecotype rewiring during metastatic progression",

  "",

  "BIOLOGICAL QUESTION",

  paste(
    "Can the two SE-level remodeling modes prioritized in M4.1-M4.3",
    "be represented by coordinated changes in their official constituent",
    "lineage states?"
  ),

  "",

  "SELECTED SEs",

  paste(
    "SE7: recurrent PT-to-HM increase across repeatedly sampled cancer origins."
  ),

  paste(
    "SE6: strongly cancer-origin-conditioned PT-to-HM remodeling with rank reversal."
  ),

  "",

  "REFERENCE ARCHITECTURE",

  paste(
    capture.output(
      print(
        reference_summary
      )
    ),
    collapse = "\n"
  ),

  "",

  "QUANTIFICATION",

  paste(
    "State occupancy is quantified within its parent lineage:",
    "n(official SE-specific state cells) / n(parent-lineage cells)."
  ),

  paste(
    "The frozen M2.6 evaluability rule is inherited:",
    "only samples with at least 20 cells in the parent lineage contribute."
  ),

  "",

  "ANALYSIS COHORT",

  paste0(
    "Core-6 cancers: ",
    paste(
      CORE6_CANCERS,
      collapse = ", "
    ),
    "."
  ),

  paste0(
    "Core-6 cancers with true paired PT-HM patients: ",
    paste(
      PAIRED_CORE6_CANCERS,
      collapse = ", "
    ),
    "."
  ),

  "",

  "BOUNDARIES",

  "This is a targeted explanatory analysis of SE6 and SE7 only.",
  "No 38-state rescreen is performed.",
  "No new multiple-testing analysis is performed.",
  "No DEG, pathway, TF or CellChat analysis is performed.",
  "State-level results are not interpreted as independent validation of the SE-level result.",

  "",

  "SE-LEVEL AND MULTILINEAGE SUMMARY",

  paste(
    capture.output(
      print(
        se_and_state_summary[
          ,
          .(
            CancerType,
            SE,
            SE_DeltaCLR_Median,
            SE_Direction,
            nConstituentStatesEvaluable,
            nStateIncrease,
            nStateDecrease,
            MedianStateDeltaOccupancyPP,
            IncreasingLineages,
            DecreasingLineages
          )
        ]
      )
    ),
    collapse = "\n"
  ),

  "",

  "PAIRED-PATIENT CONSTITUENT-STATE SUMMARY",

  paste(
    capture.output(
      print(
        paired_state_summary[
          ,
          .(
            SE,
            SpatialEcoTyperCellType,
            nPaired,
            MedianDeltaOccupancyPP,
            nIncrease,
            nDecrease
          )
        ]
      )
    ),
    collapse = "\n"
  ),

  "",

  "INTERPRETATION GUIDE",

  paste(
    "For SE7, multilineage positive occupancy changes across several cancers",
    "would support biological anchoring of the recurrent SE-level increase."
  ),

  paste(
    "For SE6, opposite constituent-state directions across cancer origins",
    "would support biological anchoring of its origin-conditioned SE-level remodeling."
  ),

  paste(
    "If only one lineage mirrors the SE-level pattern while the other constituent",
    "states are weak or inconsistent, interpretation should state that the current",
    "scRNA-seq support is concentrated in that lineage-associated component."
  ),

  "",

  "KEY OUTPUTS",

  file.path(
    OUT_DIR,
    "M4_4_selected_reference_architecture.tsv"
  ),

  file.path(
    OUT_DIR,
    "M4_4_core6_cancer_state_effects.tsv"
  ),

  file.path(
    OUT_DIR,
    "M4_4_core6_paired_state_summary.tsv"
  ),

  file.path(
    OUT_DIR,
    "M4_4_multilineage_support_by_cancer.tsv"
  ),

  file.path(
    OUT_DIR,
    "M4_4_SElevel_and_constituent_state_summary.tsv"
  ),

  file.path(
    PLOT_DIR,
    "M4_4_core6_cancer_state_effect_map_draft.png"
  ),

  file.path(
    PLOT_DIR,
    "M4_4_core6_paired_state_summary_draft.png"
  )
)

writeLines(
  report_lines,
  REPORT_FILE,
  useBytes = TRUE
)


# -----------------------------------------------------------------------------
# 16. FINISH
# -----------------------------------------------------------------------------

msg(
  "M4.4 completed."
)

msg(
  "Report: ",
  REPORT_FILE
)

msg(
  "Main cancer-level state map: ",
  file.path(
    PLOT_DIR,
    "M4_4_core6_cancer_state_effect_map_draft.png"
  )
)

msg(
  "Paired-patient state summary: ",
  file.path(
    PLOT_DIR,
    "M4_4_core6_paired_state_summary_draft.png"
  )
)
