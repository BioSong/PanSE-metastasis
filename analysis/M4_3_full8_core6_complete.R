#!/usr/bin/env Rscript

# =============================================================================
# M4_3_recurrent_vs_origin_conditioned_remodeling_full8_core6.R
#
# PROJECT
#   Pan-cancer spatial ecotype rewiring during metastatic progression
#
# M4.3 BIOLOGICAL QUESTION
#   For SE dimensions prioritized by M4.2, is PT -> HM remodeling recurrent
#   across cancer origins, or is it predominantly cancer-origin conditioned?
#
# ANALYSIS DESIGN
#   Primary analysis:
#     Full-8 = CRC, PDAC, GC, UVM, LUAD, TNBC, PNET, SINET
#
#   Sensitivity analysis:
#     Core-6 = CRC, PDAC, GC, UVM, LUAD, TNBC
#
#   Focused SEs:
#     SE2  - strong HM cancer-type structure with little PT-HM rank retention
#     SE6  - marked PT-HM rank reversal
#     SE7  - strong HM cancer-type structure with limited rank retention
#     SE8  - retained-pattern comparator
#
# IMPORTANT BOUNDARIES
#   - Full-8 remains the primary pan-cancer analysis.
#   - Core-6 is used to assess whether removing the two single-patient cancer
#     origins (PNET and SINET) clarifies or materially changes the pattern.
#   - No PT-HM differential testing is rerun.
#   - All cancer-level effects are reused from frozen M2.4.
#   - All PT-HM rank-preservation rho/P values are reused from frozen M4.2.
#   - No new composite score/index is created.
#   - No automated SE selection is performed.
#   - Paired-patient plots are supporting evidence only; they are annotated
#     with median paired DeltaCLR and nIncrease/nDecrease, NOT M4.2 rho/P.
#
# OUTPUT ROOT
#   ./SE_metastasis/results/01_panCancer_LM/M4_origin_SE_organization/
#     M4_3_remodeling_pattern/
#
# MAIN OUTPUTS
#   M4_3_allSE_direction_context_full8_core6.tsv
#   M4_3_selected_SE_cancer_effects_full8_core6.tsv
#   M4_3_selected_SE_paired_patient_deltas_full8_core6.tsv
#   M4_3_selected_SE_direction_summary_full8_core6.tsv
#   M4_3_selected_SE_screening_summary.tsv
#
#   plots/M4_3_selected_SE_cancer_effects_draft.png/pdf
#     -> overwritten; now displays Full-8 + Core-6
#
#   plots/M4_3_selected_SE_paired_support_draft.png/pdf
#     -> overwritten; Full-8 paired patients
#
#   plots/M4_3_selected_SE_paired_support_core6_draft.png/pdf
#     -> additional Core-6 paired-patient sensitivity figure
#
#   reports/M4_3_remodeling_pattern_report.txt
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

M2_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M2_SE_landscape"
)

M24_DIR <- file.path(
  M2_ROOT,
  "M2_4_rewiring"
)

M4_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M4_origin_SE_organization"
)

M42_DIR <- file.path(
  M4_ROOT,
  "M4_2_origin_pattern_preservation"
)

OUT_DIR <- file.path(
  M4_ROOT,
  "M4_3_remodeling_pattern"
)

PLOT_DIR <- file.path(
  OUT_DIR,
  "plots"
)

REPORT_DIR <- file.path(
  OUT_DIR,
  "reports"
)

for (d in c(OUT_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

REPORT_FILE <- file.path(
  REPORT_DIR,
  "M4_3_remodeling_pattern_report.txt"
)

FULL8_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

CORE6_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC"
)

FINAL_SES <- paste0("SE", 1:9)

FOCUS_SES <- c(
  "SE2", "SE6", "SE7", "SE8"
)

COHORT_LEVELS <- c(
  "Full-8",
  "Core-6"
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

if (length(missing_pkgs) > 0) {
  stop(
    "Missing required package(s): ",
    paste(missing_pkgs, collapse = ", ")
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
  cat(paste0(...), "\n")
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

assert_true <- function(condition, message_text) {
  if (!isTRUE(condition)) {
    stop(message_text)
  }
}

safe_median <- function(x) {
  x <- x[is.finite(x)]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  as.numeric(
    median(x)
  )
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  as.numeric(
    mean(x)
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

direction_label <- function(x, tol = 1e-12) {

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

format_num <- function(x, digits = 2) {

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

format_p <- function(x) {

  ifelse(
    is.finite(x),
    format.pval(
      x,
      digits = 2,
      eps = 0.001
    ),
    "NA"
  )
}

cohort_cancer_order <- function(cohort_label) {

  if (cohort_label == "Full-8") {
    return(FULL8_CANCERS)
  }

  if (cohort_label == "Core-6") {
    return(CORE6_CANCERS)
  }

  stop(
    "Unknown cohort label: ",
    cohort_label
  )
}


# -----------------------------------------------------------------------------
# 3. INPUT FILES
# -----------------------------------------------------------------------------

contrast_file <- file.path(
  M24_DIR,
  "M2_4_cancer_SE_contrasts_main.tsv"
)

paired_file <- file.path(
  M24_DIR,
  "M2_4_paired_patient_deltaSE.tsv"
)

m42_file <- file.path(
  M42_DIR,
  "M4_2_perSE_origin_pattern_preservation.tsv"
)

for (f in c(
  contrast_file,
  paired_file,
  m42_file
)) {

  if (!file.exists(f)) {
    stop(
      "Required frozen input not found:\n",
      f
    )
  }
}


# -----------------------------------------------------------------------------
# 4. READ INPUTS
# -----------------------------------------------------------------------------

msg(
  "Reading frozen M2.4 and M4.2 inputs ..."
)

contrast <- fread(
  contrast_file,
  na.strings = c(
    "NA",
    ""
  )
)

paired <- fread(
  paired_file,
  na.strings = c(
    "NA",
    ""
  )
)

m42 <- fread(
  m42_file,
  na.strings = c(
    "NA",
    ""
  )
)


# -----------------------------------------------------------------------------
# 5. INPUT AUDIT
# -----------------------------------------------------------------------------

contrast_required <- c(
  "CancerType",
  "SE",
  "nPT",
  "nHM",
  "DeltaCLR_Median",
  "DeltaCLR_Mean",
  "EvidenceTier"
)

paired_required <- c(
  "CancerType",
  "PatientID",
  "SE",
  "DeltaCLR"
)

m42_required <- c(
  "Cohort",
  "SE",
  "SpearmanRho",
  "ExactPermutationP"
)

for (nm in contrast_required) {

  if (!nm %in% names(contrast)) {
    stop(
      "M2.4 contrast table missing column: ",
      nm
    )
  }
}

for (nm in paired_required) {

  if (!nm %in% names(paired)) {
    stop(
      "M2.4 paired table missing column: ",
      nm
    )
  }
}

for (nm in m42_required) {

  if (!nm %in% names(m42)) {
    stop(
      "M4.2 preservation table missing column: ",
      nm
    )
  }
}

contrast <- contrast[
  CancerType %in% FULL8_CANCERS &
    SE %in% FINAL_SES
]

paired <- paired[
  CancerType %in% FULL8_CANCERS &
    SE %in% FINAL_SES
]

m42 <- m42[
  Cohort %in% COHORT_LEVELS &
    SE %in% FINAL_SES
]

assert_true(
  setequal(
    unique(contrast$CancerType),
    FULL8_CANCERS
  ),
  paste0(
    "M2.4 contrast table does not contain the expected Full-8 cancer set.\n",
    "Found: ",
    paste(
      sort(
        unique(contrast$CancerType)
      ),
      collapse = ", "
    )
  )
)

assert_true(
  all(
    FOCUS_SES %in%
      unique(contrast$SE)
  ),
  paste0(
    "One or more focused SEs are missing from M2.4 contrasts: ",
    paste(
      setdiff(
        FOCUS_SES,
        unique(contrast$SE)
      ),
      collapse = ", "
    )
  )
)

for (cohort_label in COHORT_LEVELS) {

  missing_se <- setdiff(
    FOCUS_SES,
    m42[
      Cohort == cohort_label,
      unique(SE)
    ]
  )

  if (length(missing_se) > 0L) {
    stop(
      "M4.2 ",
      cohort_label,
      " is missing focused SE(s): ",
      paste(
        missing_se,
        collapse = ", "
      )
    )
  }
}

if (
  anyDuplicated(
    contrast[
      ,
      .(
        CancerType,
        SE
      )
    ]
  )
) {
  stop(
    "Duplicated CancerType x SE rows detected in M2.4 contrast table."
  )
}

if (
  anyDuplicated(
    paired[
      ,
      .(
        CancerType,
        PatientID,
        SE
      )
    ]
  )
) {
  stop(
    "Duplicated CancerType x PatientID x SE rows detected in paired table."
  )
}


# -----------------------------------------------------------------------------
# 6. BUILD FULL-8 + CORE-6 CANCER-LEVEL TABLE
#
# Full-8 is primary.
# Core-6 is a direct subset excluding PNET and SINET.
# No cancer-level contrast is recomputed.
# -----------------------------------------------------------------------------

msg(
  "Building Full-8 and Core-6 cancer-level effect tables ..."
)

contrast_full8 <- copy(
  contrast
)

contrast_full8[
  ,
  Cohort := "Full-8"
]

contrast_core6 <- copy(
  contrast[
    CancerType %in%
      CORE6_CANCERS
  ]
)

contrast_core6[
  ,
  Cohort := "Core-6"
]

contrast_both <- rbindlist(
  list(
    contrast_full8,
    contrast_core6
  ),
  use.names = TRUE,
  fill = TRUE
)

contrast_both[
  ,
  Direction := direction_label(
    DeltaCLR_Median
  )
]

contrast_both[
  ,
  CohortOrder := match(
    Cohort,
    COHORT_LEVELS
  )
]

contrast_both[
  ,
  SEOrder := match(
    SE,
    FINAL_SES
  )
]

contrast_both[
  ,
  CancerOrder := mapply(
    function(
      cohort_label,
      cancer_label
    ) {
      match(
        cancer_label,
        cohort_cancer_order(
          cohort_label
        )
      )
    },
    Cohort,
    CancerType
  )
]

setorder(
  contrast_both,
  CohortOrder,
  SEOrder,
  CancerOrder
)


# -----------------------------------------------------------------------------
# 7. BUILD FULL-8 + CORE-6 PAIRED-PATIENT TABLE
#
# Full-8 paired analysis contains all available paired patients.
# Core-6 paired sensitivity excludes PNET and SINET paired patients.
# -----------------------------------------------------------------------------

msg(
  "Building Full-8 and Core-6 paired-patient support tables ..."
)

paired_full8 <- copy(
  paired
)

paired_full8[
  ,
  Cohort := "Full-8"
]

paired_core6 <- copy(
  paired[
    CancerType %in%
      CORE6_CANCERS
  ]
)

paired_core6[
  ,
  Cohort := "Core-6"
]

paired_both <- rbindlist(
  list(
    paired_full8,
    paired_core6
  ),
  use.names = TRUE,
  fill = TRUE
)

paired_both[
  ,
  Direction := direction_label(
    DeltaCLR
  )
]

paired_both[
  ,
  PatientLabel := paste0(
    CancerType,
    " | ",
    PatientID
  )
]

paired_both[
  ,
  CohortOrder := match(
    Cohort,
    COHORT_LEVELS
  )
]

paired_both[
  ,
  SEOrder := match(
    SE,
    FINAL_SES
  )
]

setorder(
  paired_both,
  CohortOrder,
  SEOrder,
  CancerType,
  PatientID
)


# -----------------------------------------------------------------------------
# 8. ALL 9-SE DIRECTION CONTEXT
# -----------------------------------------------------------------------------

msg(
  "Summarizing all 9 SEs for Full-8 and Core-6 ..."
)

all_se_summary <- contrast_both[
  ,
  .(
    nCancers = .N,
    nIncrease = sum(
      Direction == "Increase",
      na.rm = TRUE
    ),
    nDecrease = sum(
      Direction == "Decrease",
      na.rm = TRUE
    ),
    nZero = sum(
      Direction == "Zero",
      na.rm = TRUE
    ),
    MedianCancerDeltaCLR = safe_median(
      DeltaCLR_Median
    ),
    MeanCancerDeltaCLR = safe_mean(
      DeltaCLR_Mean
    ),
    IncreasingCancers = collapse_names(
      CancerType[
        Direction == "Increase"
      ]
    ),
    DecreasingCancers = collapse_names(
      CancerType[
        Direction == "Decrease"
      ]
    )
  ),
  by = .(
    Cohort,
    SE
  )
]

all_se_summary <- merge(
  all_se_summary,
  m42[
    ,
    .(
      Cohort,
      SE,
      SpearmanRho,
      ExactPermutationP
    )
  ],
  by = c(
    "Cohort",
    "SE"
  ),
  all.x = TRUE,
  sort = FALSE
)

all_se_summary[
  ,
  CohortOrder := match(
    Cohort,
    COHORT_LEVELS
  )
]

all_se_summary[
  ,
  SEOrder := match(
    SE,
    FINAL_SES
  )
]

setorder(
  all_se_summary,
  CohortOrder,
  SEOrder
)

write_tsv(
  all_se_summary,
  file.path(
    OUT_DIR,
    "M4_3_allSE_direction_context_full8_core6.tsv"
  )
)


# -----------------------------------------------------------------------------
# 9. FOCUSED SE CANCER-LEVEL EFFECTS
# -----------------------------------------------------------------------------

msg(
  "Extracting focused cancer-level effects ..."
)

focus_cancer <- copy(
  contrast_both[
    SE %in%
      FOCUS_SES
  ]
)

focus_cancer[
  ,
  SEOrder := match(
    SE,
    FOCUS_SES
  )
]

setorder(
  focus_cancer,
  CohortOrder,
  SEOrder,
  CancerOrder
)

write_tsv(
  focus_cancer,
  file.path(
    OUT_DIR,
    "M4_3_selected_SE_cancer_effects_full8_core6.tsv"
  )
)


# -----------------------------------------------------------------------------
# 10. FOCUSED SE PAIRED-PATIENT EFFECTS
# -----------------------------------------------------------------------------

msg(
  "Extracting focused paired-patient effects ..."
)

focus_paired <- copy(
  paired_both[
    SE %in%
      FOCUS_SES
  ]
)

focus_paired[
  ,
  SEOrder := match(
    SE,
    FOCUS_SES
  )
]

setorder(
  focus_paired,
  CohortOrder,
  SEOrder,
  CancerType,
  PatientID
)

write_tsv(
  focus_paired,
  file.path(
    OUT_DIR,
    "M4_3_selected_SE_paired_patient_deltas_full8_core6.tsv"
  )
)


# -----------------------------------------------------------------------------
# 11. FOCUSED SE SUMMARY — CANCER LEVEL
# -----------------------------------------------------------------------------

focus_summary_cancer <- focus_cancer[
  ,
  .(
    nCancers = .N,

    nIncrease = sum(
      Direction == "Increase",
      na.rm = TRUE
    ),

    nDecrease = sum(
      Direction == "Decrease",
      na.rm = TRUE
    ),

    nZero = sum(
      Direction == "Zero",
      na.rm = TRUE
    ),

    MedianCancerDeltaCLR = safe_median(
      DeltaCLR_Median
    ),

    MeanCancerDeltaCLR = safe_mean(
      DeltaCLR_Mean
    ),

    IncreasingCancers = collapse_names(
      CancerType[
        Direction == "Increase"
      ]
    ),

    DecreasingCancers = collapse_names(
      CancerType[
        Direction == "Decrease"
      ]
    ),

    Tier1Cancers = collapse_names(
      CancerType[
        EvidenceTier == "Tier1_inferential"
      ]
    ),

    Tier2Cancers = collapse_names(
      CancerType[
        EvidenceTier == "Tier2_directional"
      ]
    ),

    Tier3Cancers = collapse_names(
      CancerType[
        EvidenceTier == "Tier3_individual_only"
      ]
    )
  ),
  by = .(
    Cohort,
    SE
  )
]


# -----------------------------------------------------------------------------
# 12. FOCUSED SE SUMMARY — PAIRED PATIENTS
# -----------------------------------------------------------------------------

focus_summary_paired <- focus_paired[
  ,
  .(
    nPairedPatients = uniqueN(
      paste(
        CancerType,
        PatientID,
        sep = "||"
      )
    ),

    nPairedIncrease = sum(
      Direction == "Increase",
      na.rm = TRUE
    ),

    nPairedDecrease = sum(
      Direction == "Decrease",
      na.rm = TRUE
    ),

    nPairedZero = sum(
      Direction == "Zero",
      na.rm = TRUE
    ),

    MedianPairedDeltaCLR = safe_median(
      DeltaCLR
    ),

    IncreasingPairedPatients = collapse_names(
      PatientLabel[
        Direction == "Increase"
      ]
    ),

    DecreasingPairedPatients = collapse_names(
      PatientLabel[
        Direction == "Decrease"
      ]
    )
  ),
  by = .(
    Cohort,
    SE
  )
]


# -----------------------------------------------------------------------------
# 13. MERGED FOCUSED SUMMARY
# -----------------------------------------------------------------------------

focus_summary <- merge(
  focus_summary_cancer,
  focus_summary_paired,
  by = c(
    "Cohort",
    "SE"
  ),
  all = TRUE,
  sort = FALSE
)

focus_summary <- merge(
  focus_summary,
  m42[
    SE %in%
      FOCUS_SES,
    .(
      Cohort,
      SE,
      SpearmanRho,
      ExactPermutationP
    )
  ],
  by = c(
    "Cohort",
    "SE"
  ),
  all.x = TRUE,
  sort = FALSE
)

focus_summary[
  ,
  CohortOrder := match(
    Cohort,
    COHORT_LEVELS
  )
]

focus_summary[
  ,
  SEOrder := match(
    SE,
    FOCUS_SES
  )
]

setorder(
  focus_summary,
  CohortOrder,
  SEOrder
)

write_tsv(
  focus_summary,
  file.path(
    OUT_DIR,
    "M4_3_selected_SE_direction_summary_full8_core6.tsv"
  )
)


# -----------------------------------------------------------------------------
# 14. SCREENING SUMMARY FOR M4.4 DECISION
#
# This is a side-by-side descriptive table only.
# The script does NOT assign a "winner" or automatically select an SE.
# -----------------------------------------------------------------------------

msg(
  "Building Full-8 versus Core-6 screening summary ..."
)

screen_full8 <- focus_summary[
  Cohort == "Full-8",
  .(
    SE,

    Full8_SpearmanRho = SpearmanRho,
    Full8_ExactP = ExactPermutationP,

    Full8_nCancerIncrease = nIncrease,
    Full8_nCancerDecrease = nDecrease,
    Full8_MedianCancerDeltaCLR = MedianCancerDeltaCLR,

    Full8_nPairedPatients = nPairedPatients,
    Full8_nPairedIncrease = nPairedIncrease,
    Full8_nPairedDecrease = nPairedDecrease,
    Full8_MedianPairedDeltaCLR = MedianPairedDeltaCLR
  )
]

screen_core6 <- focus_summary[
  Cohort == "Core-6",
  .(
    SE,

    Core6_SpearmanRho = SpearmanRho,
    Core6_ExactP = ExactPermutationP,

    Core6_nCancerIncrease = nIncrease,
    Core6_nCancerDecrease = nDecrease,
    Core6_MedianCancerDeltaCLR = MedianCancerDeltaCLR,

    Core6_nPairedPatients = nPairedPatients,
    Core6_nPairedIncrease = nPairedIncrease,
    Core6_nPairedDecrease = nPairedDecrease,
    Core6_MedianPairedDeltaCLR = MedianPairedDeltaCLR
  )
]

screening_summary <- merge(
  screen_full8,
  screen_core6,
  by = "SE",
  all = TRUE,
  sort = FALSE
)

screening_summary[
  ,
  SEOrder := match(
    SE,
    FOCUS_SES
  )
]

setorder(
  screening_summary,
  SEOrder
)

write_tsv(
  screening_summary,
  file.path(
    OUT_DIR,
    "M4_3_selected_SE_screening_summary.tsv"
  )
)


# -----------------------------------------------------------------------------
# 15. FIGURE A
#     FULL-8 + CORE-6 CANCER-LEVEL EFFECT PATTERNS
#
# Each panel displays:
#   median cancer DeltaCLR
#   PT-HM cross-cancer Spearman rho
#   exact permutation P
#   nIncrease / nDecrease
#
# Existing cancer-level draft figure is overwritten.
# -----------------------------------------------------------------------------

msg(
  "Plotting Full-8 + Core-6 cancer-level effect patterns ..."
)

plot_cancer <- copy(
  focus_cancer
)

plot_cancer[
  ,
  Cohort := factor(
    Cohort,
    levels = COHORT_LEVELS
  )
]

plot_cancer[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SES
  )
]

# Use one common y-axis containing all Full-8 cancers.
# Core-6 naturally lacks PNET/SINET.
plot_cancer[
  ,
  CancerType := factor(
    CancerType,
    levels = rev(
      FULL8_CANCERS
    )
  )
]

plot_cancer[
  ,
  EvidenceTier := factor(
    EvidenceTier,
    levels = c(
      "Tier1_inferential",
      "Tier2_directional",
      "Tier3_individual_only"
    )
  )
]

anno_cancer <- copy(
  focus_summary
)

anno_cancer[
  ,
  Cohort := factor(
    Cohort,
    levels = COHORT_LEVELS
  )
]

anno_cancer[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SES
  )
]

anno_cancer[
  ,
  Label := paste0(
    "median \u0394CLR = ",
    format_num(
      MedianCancerDeltaCLR,
      2
    ),
    "\n\u03c1 = ",
    format_num(
      SpearmanRho,
      2
    ),
    "; P = ",
    format_p(
      ExactPermutationP
    ),
    "\n",
    nIncrease,
    "\u2191 / ",
    nDecrease,
    "\u2193"
  )
]

p1 <- ggplot(
  plot_cancer,
  aes(
    x = DeltaCLR_Median,
    y = CancerType,
    shape = EvidenceTier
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
      xend = DeltaCLR_Median,
      yend = CancerType
    ),
    linewidth = 0.55,
    alpha = 0.55
  ) +
  geom_point(
    size = 2.65,
    stroke = 0.8
  ) +
  geom_text(
    data = anno_cancer,
    aes(
      x = -Inf,
      y = Inf,
      label = Label
    ),
    inherit.aes = FALSE,
    hjust = -0.03,
    vjust = 1.08,
    size = 2.8,
    lineheight = 0.95
  ) +
  facet_grid(
    rows = vars(Cohort),
    cols = vars(SE),
    scales = "free_x"
  ) +
  scale_shape_manual(
    values = c(
      "Tier1_inferential" = 16,
      "Tier2_directional" = 17,
      "Tier3_individual_only" = 15
    ),
    labels = c(
      "Tier 1: nPT/nHM >= 3",
      "Tier 2: nPT/nHM >= 2",
      "Tier 3: individual only"
    )
  ) +
  labs(
    x = expression(
      Delta * "CLR (HM - PT)"
    ),
    y = NULL,
    shape = NULL,
    title = "Cancer-specific remodeling of selected SE dimensions",
    subtitle = paste0(
      "Full-8 primary analysis and Core-6 sensitivity analysis; ",
      "SE8 is the retained-pattern comparator."
    )
  ) +
  theme_classic(
    base_size = 10.4
  ) +
  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold"
    ),

    strip.text.y = element_text(
      angle = 0
    ),

    legend.position = "top",

    plot.title.position = "plot",

    panel.spacing.x = grid::unit(
      1.0,
      "lines"
    ),

    panel.spacing.y = grid::unit(
      0.9,
      "lines"
    ),

    plot.margin = margin(
      8,
      10,
      8,
      8
    )
  ) +
  coord_cartesian(
    clip = "off"
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_3_selected_SE_cancer_effects_draft.png"
  ),
  plot = p1,
  width = 11.8,
  height = 8.2,
  dpi = 320,
  bg = "white"
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_3_selected_SE_cancer_effects_draft.pdf"
  ),
  plot = p1,
  width = 11.8,
  height = 8.2,
  device = cairo_pdf,
  bg = "white"
)


# -----------------------------------------------------------------------------
# 16. FIGURE B
#     FULL-8 PAIRED-PATIENT SUPPORT
#
# Annotation:
#   median paired DeltaCLR
#   nIncrease / nDecrease
#
# Existing paired-support draft is overwritten.
# -----------------------------------------------------------------------------

msg(
  "Plotting Full-8 paired-patient support ..."
)

plot_paired_full8 <- copy(
  focus_paired[
    Cohort == "Full-8"
  ]
)

patient_order_full8 <- unique(
  plot_paired_full8[
    order(
      CancerType,
      PatientID
    ),
    PatientLabel
  ]
)

plot_paired_full8[
  ,
  PatientLabel := factor(
    PatientLabel,
    levels = rev(
      patient_order_full8
    )
  )
]

plot_paired_full8[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SES
  )
]

anno_paired_full8 <- copy(
  focus_summary[
    Cohort == "Full-8"
  ]
)

anno_paired_full8[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SES
  )
]

anno_paired_full8[
  ,
  Label := paste0(
    "median \u0394CLR = ",
    format_num(
      MedianPairedDeltaCLR,
      2
    ),
    "\n",
    nPairedIncrease,
    "\u2191 / ",
    nPairedDecrease,
    "\u2193"
  )
]

p2 <- ggplot(
  plot_paired_full8,
  aes(
    x = DeltaCLR,
    y = PatientLabel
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
      xend = DeltaCLR,
      yend = PatientLabel
    ),
    linewidth = 0.45,
    alpha = 0.5
  ) +
  geom_point(
    size = 2.4
  ) +
  geom_text(
    data = anno_paired_full8,
    aes(
      x = -Inf,
      y = Inf,
      label = Label
    ),
    inherit.aes = FALSE,
    hjust = -0.03,
    vjust = 1.08,
    size = 2.9,
    lineheight = 0.95
  ) +
  facet_wrap(
    ~ SE,
    nrow = 1,
    scales = "free_x"
  ) +
  labs(
    x = expression(
      "Paired patient " *
        Delta *
        "CLR (HM - PT)"
    ),
    y = NULL,
    title = "Within-patient support for selected SE remodeling patterns",
    subtitle = "Full-8 matched PT-HM patients; descriptive support for the cancer-level pattern."
  ) +
  theme_classic(
    base_size = 10.2
  ) +
  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold"
    ),

    plot.title.position = "plot",

    panel.spacing = grid::unit(
      1.0,
      "lines"
    ),

    plot.margin = margin(
      8,
      10,
      8,
      8
    )
  ) +
  coord_cartesian(
    clip = "off"
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_3_selected_SE_paired_support_draft.png"
  ),
  plot = p2,
  width = 11.6,
  height = 6.7,
  dpi = 320,
  bg = "white"
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_3_selected_SE_paired_support_draft.pdf"
  ),
  plot = p2,
  width = 11.6,
  height = 6.7,
  device = cairo_pdf,
  bg = "white"
)


# -----------------------------------------------------------------------------
# 17. FIGURE C
#     CORE-6 PAIRED-PATIENT SENSITIVITY
#
# PNET/SINET paired patients are excluded.
# Annotation:
#   median paired DeltaCLR
#   nIncrease / nDecrease
# -----------------------------------------------------------------------------

msg(
  "Plotting Core-6 paired-patient sensitivity ..."
)

plot_paired_core6 <- copy(
  focus_paired[
    Cohort == "Core-6"
  ]
)

patient_order_core6 <- unique(
  plot_paired_core6[
    order(
      CancerType,
      PatientID
    ),
    PatientLabel
  ]
)

plot_paired_core6[
  ,
  PatientLabel := factor(
    PatientLabel,
    levels = rev(
      patient_order_core6
    )
  )
]

plot_paired_core6[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SES
  )
]

anno_paired_core6 <- copy(
  focus_summary[
    Cohort == "Core-6"
  ]
)

anno_paired_core6[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SES
  )
]

anno_paired_core6[
  ,
  Label := paste0(
    "median \u0394CLR = ",
    format_num(
      MedianPairedDeltaCLR,
      2
    ),
    "\n",
    nPairedIncrease,
    "\u2191 / ",
    nPairedDecrease,
    "\u2193"
  )
]

p3 <- ggplot(
  plot_paired_core6,
  aes(
    x = DeltaCLR,
    y = PatientLabel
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
      xend = DeltaCLR,
      yend = PatientLabel
    ),
    linewidth = 0.45,
    alpha = 0.5
  ) +
  geom_point(
    size = 2.4
  ) +
  geom_text(
    data = anno_paired_core6,
    aes(
      x = -Inf,
      y = Inf,
      label = Label
    ),
    inherit.aes = FALSE,
    hjust = -0.03,
    vjust = 1.08,
    size = 2.9,
    lineheight = 0.95
  ) +
  facet_wrap(
    ~ SE,
    nrow = 1,
    scales = "free_x"
  ) +
  labs(
    x = expression(
      "Paired patient " *
        Delta *
        "CLR (HM - PT)"
    ),
    y = NULL,
    title = "Core-6 paired-patient sensitivity analysis",
    subtitle = "PNET and SINET excluded; matched PT-HM patients from the six repeatedly sampled cancer origins."
  ) +
  theme_classic(
    base_size = 10.2
  ) +
  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold"
    ),

    plot.title.position = "plot",

    panel.spacing = grid::unit(
      1.0,
      "lines"
    ),

    plot.margin = margin(
      8,
      10,
      8,
      8
    )
  ) +
  coord_cartesian(
    clip = "off"
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_3_selected_SE_paired_support_core6_draft.png"
  ),
  plot = p3,
  width = 11.6,
  height = 6.2,
  dpi = 320,
  bg = "white"
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_3_selected_SE_paired_support_core6_draft.pdf"
  ),
  plot = p3,
  width = 11.6,
  height = 6.2,
  device = cairo_pdf,
  bg = "white"
)


# -----------------------------------------------------------------------------
# 18. REPORT
# -----------------------------------------------------------------------------

msg(
  "Writing M4.3 report ..."
)

full8_focus_report <- focus_summary[
  Cohort == "Full-8",
  .(
    SE,
    SpearmanRho,
    ExactPermutationP,
    nIncrease,
    nDecrease,
    MedianCancerDeltaCLR,
    nPairedPatients,
    nPairedIncrease,
    nPairedDecrease,
    MedianPairedDeltaCLR,
    IncreasingCancers,
    DecreasingCancers
  )
]

core6_focus_report <- focus_summary[
  Cohort == "Core-6",
  .(
    SE,
    SpearmanRho,
    ExactPermutationP,
    nIncrease,
    nDecrease,
    MedianCancerDeltaCLR,
    nPairedPatients,
    nPairedIncrease,
    nPairedDecrease,
    MedianPairedDeltaCLR,
    IncreasingCancers,
    DecreasingCancers
  )
]

report_lines <- c(

  "M4.3 — RECURRENT VERSUS ORIGIN-CONDITIONED SE REMODELING",
  "Project: Pan-cancer spatial ecotype rewiring during metastatic progression",

  "",

  "BIOLOGICAL QUESTION",

  paste(
    "For SE dimensions prioritized by M4.2, is PT-to-HM remodeling",
    "directionally recurrent across cancer origins, or do different origins",
    "show opposing changes?"
  ),

  "",

  "ANALYSIS DESIGN",

  paste(
    "Full-8 is the primary pan-cancer analysis.",
    "Core-6 is a sensitivity analysis excluding PNET and SINET,",
    "the two cancer origins represented by one patient each."
  ),

  paste0(
    "Focused SEs: ",
    paste(
      FOCUS_SES,
      collapse = ", "
    ),
    "."
  ),

  "",

  "BOUNDARIES",

  paste(
    "Cancer-level PT-HM effects are reused from frozen M2.4.",
    "No differential test is rerun."
  ),

  paste(
    "PT-HM cross-cancer Spearman rho and exact permutation P values",
    "are reused from frozen M4.2."
  ),

  paste(
    "The script does not automatically classify or select SEs.",
    "Full-8 and Core-6 should be interpreted together with paired-patient support."
  ),

  "",

  "FULL-8 PRIMARY RESULTS",

  paste(
    capture.output(
      print(
        full8_focus_report
      )
    ),
    collapse = "\n"
  ),

  "",

  "CORE-6 SENSITIVITY RESULTS",

  paste(
    capture.output(
      print(
        core6_focus_report
      )
    ),
    collapse = "\n"
  ),

  "",

  "FULL-8 VS CORE-6 SCREENING TABLE",

  paste(
    capture.output(
      print(
        screening_summary[
          ,
          -"SEOrder"
        ]
      )
    ),
    collapse = "\n"
  ),

  "",

  "INTERPRETATION RULE",

  paste(
    "Core-6 is not used simply because it yields a larger effect or smaller P value.",
    "It is used to determine whether the pattern among repeatedly sampled cancer origins",
    "is preserved or becomes clearer after excluding the two single-patient cancers."
  ),

  paste(
    "For downstream M4.4 selection, prioritize SEs that have a clear biological role",
    "in M4.1-M4.2, a coherent Full-8 pattern, a preserved or clarified Core-6 pattern,",
    "and supportive within-patient evidence."
  ),

  "",

  "KEY OUTPUTS",

  file.path(
    OUT_DIR,
    "M4_3_allSE_direction_context_full8_core6.tsv"
  ),

  file.path(
    OUT_DIR,
    "M4_3_selected_SE_cancer_effects_full8_core6.tsv"
  ),

  file.path(
    OUT_DIR,
    "M4_3_selected_SE_paired_patient_deltas_full8_core6.tsv"
  ),

  file.path(
    OUT_DIR,
    "M4_3_selected_SE_direction_summary_full8_core6.tsv"
  ),

  file.path(
    OUT_DIR,
    "M4_3_selected_SE_screening_summary.tsv"
  ),

  file.path(
    PLOT_DIR,
    "M4_3_selected_SE_cancer_effects_draft.png"
  ),

  file.path(
    PLOT_DIR,
    "M4_3_selected_SE_paired_support_draft.png"
  ),

  file.path(
    PLOT_DIR,
    "M4_3_selected_SE_paired_support_core6_draft.png"
  )
)

writeLines(
  report_lines,
  REPORT_FILE,
  useBytes = TRUE
)


# -----------------------------------------------------------------------------
# 19. FINISH
# -----------------------------------------------------------------------------

msg(
  "M4.3 completed."
)

msg(
  "Report: ",
  REPORT_FILE
)

msg(
  "Screening summary: ",
  file.path(
    OUT_DIR,
    "M4_3_selected_SE_screening_summary.tsv"
  )
)

msg(
  "Cancer-level Full-8/Core-6 figure: ",
  file.path(
    PLOT_DIR,
    "M4_3_selected_SE_cancer_effects_draft.png"
  )
)

msg(
  "Full-8 paired figure: ",
  file.path(
    PLOT_DIR,
    "M4_3_selected_SE_paired_support_draft.png"
  )
)

msg(
  "Core-6 paired figure: ",
  file.path(
    PLOT_DIR,
    "M4_3_selected_SE_paired_support_core6_draft.png"
  )
)
