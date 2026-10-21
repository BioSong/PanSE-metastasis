#!/usr/bin/env Rscript

# =============================================================================
# M4_SE_remodeling_integration_rebuild.R
#
# PROJECT
#   Pan-cancer spatial ecotype rewiring during metastatic progression
#
# PURPOSE
#   Rebuild M4 from beginning to end as ONE unified SE-level analysis.
#   No M4.1/M4.2/M4.3/M4.4 subdivision is used.
#
# BIOLOGICAL QUESTION
#   During PT -> HM progression:
#   1) how strongly is each SE remodeled?
#   2) is the remodeling direction recurrent or cancer-origin-dependent?
#   3) does remodeling preserve or reorganize the pre-existing cross-cancer pattern?
#
# ANALYSIS COHORTS
#   Full-8 primary:
#     CRC, PDAC, GC, UVM, LUAD, TNBC, PNET, SINET
#
#   Core-6 sensitivity:
#     CRC, PDAC, GC, UVM, LUAD, TNBC
#
# PRIMARY ANALYTIC UNIT
#   Patient. Cells are never treated as independent observations here.
#
# UNIFIED DEFINITIONS
#   Cancer-level SE centroid:
#       arithmetic mean of patient-level CLR for one CancerType x DiseaseStatus x SE.
#       This is the natural centroid in CLR coordinates and gives each patient
#       equal weight.
#
#   Cancer-specific DeltaCLR:
#       HM cancer centroid - PT cancer centroid.
#
#   Remodeling magnitude:
#       median across cancers of |Cancer-specific DeltaCLR|.
#
#   Remodeling direction:
#       signed median Cancer-specific DeltaCLR plus nIncrease / nDecrease.
#
#   Cross-cancer pattern fate:
#       Spearman rho between PT and HM cancer-level SE centroids.
#
#   CancerType R2:
#       descriptive background context from patient-level CLR ~ CancerType,
#       calculated separately in PT and HM.
#       R2 is NOT a screening score.
#
#   Paired-patient DeltaCLR:
#       HM - PT within the same patient, used only as patient-level support.
#
# IMPORTANT BOUNDARIES
#   - No composite score.
#   - No ranking algorithm.
#   - No arbitrary cutoff.
#   - No constituent-state decomposition.
#   - No DEG/pathway/TF/CellChat.
#   - Full-8 is primary; Core-6 is sensitivity.
#   - PNET/SINET are shown descriptively in Full-8 but cannot provide
#     within-cancer replication.
#
# INPUT
#   Frozen patient-level CLR table:
#   ./SE_metastasis/results/01_panCancer_LM/M3_host_organ_convergence/
#     M3_1_patient_full8_CLR.tsv
#
# OUTPUT
#   ./SE_metastasis/results/01_panCancer_LM/M4_SE_remodeling_rebuild/
#
# MAIN OUTPUTS
#   tables/
#     M4_patient_CLR_input_audit.tsv
#     M4_cancer_status_SE_centroids.tsv
#     M4_cancer_specific_SE_DeltaCLR.tsv
#     M4_SE_integrated_summary.tsv
#     M4_paired_patient_SE_DeltaCLR.tsv
#     M4_paired_patient_SE_summary.tsv
#
#   plots/
#     M4_integrated_SE_fate_map.png/pdf
#     M4_cancer_specific_DeltaCLR_map.png/pdf
#     M4_paired_patient_support.png/pdf
#     M4_CancerType_R2_context.png/pdf   [supplementary context]
#
#   reports/
#     M4_SE_remodeling_rebuild_report.txt
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

INPUT_DIR <- file.path(
  project_dir,
  "results", "01_panCancer_LM",
  "M3_host_organ_convergence",
  "M3_1_input"
)

INPUT_FILE <- file.path(
  INPUT_DIR,
  "M3_1_patient_full8_CLR.tsv"
)

OUT_DIR <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M4_SE_remodeling_rebuild"
)

TABLE_DIR <- file.path(
  OUT_DIR,
  "tables"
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
  TABLE_DIR,
  PLOT_DIR,
  REPORT_DIR
)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

FULL8_CANCERS <- c(
  "CRC",
  "PDAC",
  "GC",
  "UVM",
  "LUAD",
  "TNBC",
  "PNET",
  "SINET"
)

CORE6_CANCERS <- c(
  "CRC",
  "PDAC",
  "GC",
  "UVM",
  "LUAD",
  "TNBC"
)

COHORT_LEVELS <- c(
  "Full-8",
  "Core-6"
)

STATUS_LEVELS <- c(
  "PT",
  "HM"
)

SE_LEVELS <- paste0(
  "SE",
  1:9
)


# -----------------------------------------------------------------------------
# 1. PACKAGES
# -----------------------------------------------------------------------------

required_pkgs <- c(
  "data.table",
  "ggplot2",
  "ggrepel"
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
  library(ggrepel)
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

safe_r2 <- function(
  y,
  group
) {

  ok <- is.finite(y) &
    !is.na(group)

  y <- y[ok]
  group <- droplevels(
    factor(
      group[ok]
    )
  )

  if (
    length(y) < 3L ||
      nlevels(group) < 2L
  ) {
    return(NA_real_)
  }

  fit <- lm(
    y ~ group
  )

  unname(
    summary(fit)$r.squared
  )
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


# Exact two-sided permutation P for Spearman rho.
# With n=8, there are only 40320 permutations; with n=6, 720.
all_permutations <- function(v) {

  if (length(v) == 1L) {
    return(
      matrix(
        v,
        nrow = 1L
      )
    )
  }

  out <- lapply(
    seq_along(v),
    function(i) {

      rest <- all_permutations(
        v[-i]
      )

      cbind(
        v[i],
        rest
      )
    }
  )

  do.call(
    rbind,
    out
  )
}

perm_cache <- new.env(
  parent = emptyenv()
)

get_perm_index <- function(n) {

  key <- as.character(n)

  if (!exists(
    key,
    envir = perm_cache,
    inherits = FALSE
  )) {

    assign(
      key,
      all_permutations(
        seq_len(n)
      ),
      envir = perm_cache
    )
  }

  get(
    key,
    envir = perm_cache,
    inherits = FALSE
  )
}

exact_spearman <- function(
  x,
  y
) {

  ok <- is.finite(x) &
    is.finite(y)

  x <- x[ok]
  y <- y[ok]

  n <- length(x)

  if (n < 3L) {
    return(
      list(
        rho = NA_real_,
        p = NA_real_,
        n = n
      )
    )
  }

  rho_obs <- suppressWarnings(
    cor(
      x,
      y,
      method = "spearman"
    )
  )

  if (!is.finite(rho_obs)) {
    return(
      list(
        rho = NA_real_,
        p = NA_real_,
        n = n
      )
    )
  }

  perm_idx <- get_perm_index(
    n
  )

  rho_perm <- apply(
    perm_idx,
    1L,
    function(idx) {
      suppressWarnings(
        cor(
          x,
          y[idx],
          method = "spearman"
        )
      )
    }
  )

  p_exact <- mean(
    abs(rho_perm) >=
      abs(rho_obs) -
        1e-12,
    na.rm = TRUE
  )

  list(
    rho = rho_obs,
    p = p_exact,
    n = n
  )
}


# -----------------------------------------------------------------------------
# 3. READ FROZEN PATIENT-LEVEL CLR INPUT
# -----------------------------------------------------------------------------

if (!file.exists(INPUT_FILE)) {
  stop(
    "Frozen patient-level CLR input not found:\n",
    INPUT_FILE
  )
}

msg(
  "Reading frozen patient-level CLR input ..."
)

raw <- fread(
  INPUT_FILE,
  na.strings = c(
    "NA",
    ""
  )
)


# -----------------------------------------------------------------------------
# 4. HARMONIZE INPUT TO LONG FORMAT
#
# Accepts either:
#   A) wide format with SE1 ... SE9 columns
#   B) long format with SE + CLR columns
# -----------------------------------------------------------------------------

required_meta <- c(
  "CancerType",
  "PatientID",
  "DiseaseStatus"
)

for (nm in required_meta) {

  if (!nm %in% names(raw)) {
    stop(
      "Input missing required metadata column: ",
      nm
    )
  }
}

if (
  all(
    SE_LEVELS %in%
      names(raw)
  )
) {

  id_cols <- setdiff(
    names(raw),
    SE_LEVELS
  )

  patient_long <- melt(
    raw,
    id.vars = id_cols,
    measure.vars = SE_LEVELS,
    variable.name = "SE",
    value.name = "CLR"
  )

} else if (
  all(
    c(
      "SE",
      "CLR"
    ) %in%
      names(raw)
  )
) {

  patient_long <- copy(
    raw
  )

} else {

  stop(
    paste0(
      "Could not identify SE CLR format.\n",
      "Expected either wide SE1-SE9 columns or long columns named SE and CLR.\n",
      "Available columns:\n",
      paste(
        names(raw),
        collapse = ", "
      )
    )
  )
}

patient_long <- patient_long[
  CancerType %in%
    FULL8_CANCERS &
    DiseaseStatus %in%
      STATUS_LEVELS &
    SE %in%
      SE_LEVELS
]

patient_long[
  ,
  CLR := as.numeric(
    CLR
  )
]

# If upstream contains more than one row for the same patient/status/SE,
# collapse to a patient-equal mean rather than silently treating duplicates
# as independent observations.
dup_audit <- patient_long[
  ,
  .N,
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus,
    SE
  )
][
  N > 1L
]

if (nrow(dup_audit) > 0L) {

  warning(
    paste0(
      "Duplicated patient/status/SE rows detected. ",
      "They will be collapsed to a patient-level mean before analysis."
    )
  )
}

patient_long <- patient_long[
  ,
  .(
    CLR = safe_mean(
      CLR
    )
  ),
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus,
    SE
  )
]

patient_long[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = STATUS_LEVELS
  )
]

patient_long[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]


# -----------------------------------------------------------------------------
# 5. INPUT AUDIT
# -----------------------------------------------------------------------------

msg(
  "Auditing patient representation ..."
)

audit <- patient_long[
  ,
  .(
    nPatients =
      uniqueN(
        PatientID[
          is.finite(
            CLR
          )
        ]
      ),

    nFiniteCLR =
      sum(
        is.finite(
          CLR
        )
      )
  ),
  by = .(
    CancerType,
    DiseaseStatus,
    SE
  )
]

audit[
  ,
  CancerOrder := match(
    CancerType,
    FULL8_CANCERS
  )
]

audit[
  ,
  SEOrder := match(
    as.character(
      SE
    ),
    SE_LEVELS
  )
]

setorder(
  audit,
  CancerOrder,
  DiseaseStatus,
  SEOrder
)

write_tsv(
  audit,
  file.path(
    TABLE_DIR,
    "M4_patient_CLR_input_audit.tsv"
  )
)


# -----------------------------------------------------------------------------
# 6. CREATE FULL-8 AND CORE-6 DATASETS
# -----------------------------------------------------------------------------

full8 <- copy(
  patient_long[
    CancerType %in%
      FULL8_CANCERS
  ]
)

full8[
  ,
  Cohort := "Full-8"
]

core6 <- copy(
  patient_long[
    CancerType %in%
      CORE6_CANCERS
  ]
)

core6[
  ,
  Cohort := "Core-6"
]

both <- rbindlist(
  list(
    full8,
    core6
  ),
  use.names = TRUE
)

both[
  ,
  Cohort := factor(
    Cohort,
    levels = COHORT_LEVELS
  )
]


# -----------------------------------------------------------------------------
# 7. CANCERTYPE R2 BACKGROUND CONTEXT
#
# Descriptive only:
#   patient-level CLR ~ CancerType
# separately in PT and HM, for each SE and cohort.
# -----------------------------------------------------------------------------

msg(
  "Calculating CancerType R2 background context ..."
)

r2_summary <- both[
  ,
  .(
    CancerType_R2 =
      safe_r2(
        CLR,
        CancerType
      ),

    nPatients =
      sum(
        is.finite(
          CLR
        )
      ),

    nCancerTypes =
      uniqueN(
        CancerType[
          is.finite(
            CLR
          )
        ]
      )
  ),
  by = .(
    Cohort,
    DiseaseStatus,
    SE
  )
]

r2_summary[
  ,
  SEOrder := match(
    as.character(
      SE
    ),
    SE_LEVELS
  )
]

setorder(
  r2_summary,
  Cohort,
  DiseaseStatus,
  SEOrder
)


# -----------------------------------------------------------------------------
# 8. CANCER-LEVEL PATIENT-EQUAL CLR CENTROIDS
#
# Arithmetic mean in CLR space.
# -----------------------------------------------------------------------------

msg(
  "Calculating patient-equal cancer-level SE centroids ..."
)

centroids <- both[
  ,
  .(
    nPatients =
      sum(
        is.finite(
          CLR
        )
      ),

    CLR_Centroid =
      safe_mean(
        CLR
      ),

    CLR_Median =
      safe_median(
        CLR
      )
  ),
  by = .(
    Cohort,
    CancerType,
    DiseaseStatus,
    SE
  )
]

write_tsv(
  centroids,
  file.path(
    TABLE_DIR,
    "M4_cancer_status_SE_centroids.tsv"
  )
)


# -----------------------------------------------------------------------------
# 9. CANCER-SPECIFIC PT -> HM DELTACLR
#
# Primary DeltaCLR uses the same patient-equal cancer centroid used for rho.
# This keeps remodeling magnitude and cross-cancer pattern fate on one coherent
# cancer-level representation.
# -----------------------------------------------------------------------------

msg(
  "Calculating cancer-specific PT-to-HM DeltaCLR ..."
)

centroid_wide <- dcast(
  centroids,
  Cohort +
    CancerType +
    SE ~
    DiseaseStatus,
  value.var = c(
    "nPatients",
    "CLR_Centroid",
    "CLR_Median"
  )
)

needed_centroid_cols <- c(
  "nPatients_PT",
  "nPatients_HM",
  "CLR_Centroid_PT",
  "CLR_Centroid_HM",
  "CLR_Median_PT",
  "CLR_Median_HM"
)

for (nm in needed_centroid_cols) {
  if (!nm %in% names(centroid_wide)) {
    centroid_wide[
      ,
      (nm) := NA_real_
    ]
  }
}

centroid_wide[
  ,
  DeltaCLR :=
    CLR_Centroid_HM -
    CLR_Centroid_PT
]

centroid_wide[
  ,
  DeltaCLR_MedianSummary :=
    CLR_Median_HM -
    CLR_Median_PT
]

centroid_wide[
  ,
  AbsDeltaCLR :=
    abs(
      DeltaCLR
    )
]

centroid_wide[
  ,
  Direction :=
    direction_label(
      DeltaCLR
    )
]

centroid_wide[
  ,
  ReplicationTier :=
    fifelse(
      pmin(
        nPatients_PT,
        nPatients_HM
      ) >= 3,
      "nPT/nHM >= 3",
      fifelse(
        pmin(
          nPatients_PT,
          nPatients_HM
        ) >= 2,
        "nPT/nHM >= 2",
        "single-patient origin"
      )
    )
]

centroid_wide[
  ,
  CancerOrder := match(
    CancerType,
    FULL8_CANCERS
  )
]

centroid_wide[
  ,
  SEOrder := match(
    as.character(
      SE
    ),
    SE_LEVELS
  )
]

setorder(
  centroid_wide,
  Cohort,
  SEOrder,
  CancerOrder
)

write_tsv(
  centroid_wide,
  file.path(
    TABLE_DIR,
    "M4_cancer_specific_SE_DeltaCLR.tsv"
  )
)


# -----------------------------------------------------------------------------
# 10. INTEGRATED PER-SE SUMMARY
#
# This is the central M4 output.
#
# Magnitude:
#   median |DeltaCLR| across cancer origins
#
# Direction:
#   signed median DeltaCLR + counts of cancer origins increasing/decreasing
#
# Pattern fate:
#   Spearman rho between PT and HM cancer centroids
#
# R2:
#   added later as descriptive background context
# -----------------------------------------------------------------------------

msg(
  "Building integrated per-SE summary ..."
)

delta_summary <- centroid_wide[
  is.finite(
    DeltaCLR
  ),
  .(
    nCancers = .N,

    MedianAbsDeltaCLR =
      safe_median(
        AbsDeltaCLR
      ),

    MeanAbsDeltaCLR =
      safe_mean(
        AbsDeltaCLR
      ),

    MedianSignedDeltaCLR =
      safe_median(
        DeltaCLR
      ),

    MeanSignedDeltaCLR =
      safe_mean(
        DeltaCLR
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

    IncreasingCancers =
      collapse_names(
        CancerType[
          Direction == "Increase"
        ]
      ),

    DecreasingCancers =
      collapse_names(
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


# Exact Spearman rho per cohort/SE.
rho_list <- vector(
  "list",
  length(
    COHORT_LEVELS
  ) *
    length(
      SE_LEVELS
    )
)

ii <- 1L

for (cohort_i in COHORT_LEVELS) {

  for (se_i in SE_LEVELS) {

    tmp <- centroid_wide[
      as.character(
        Cohort
      ) == cohort_i &
        as.character(
          SE
        ) == se_i &
        is.finite(
          CLR_Centroid_PT
        ) &
        is.finite(
          CLR_Centroid_HM
        )
    ]

    sp <- exact_spearman(
      tmp$CLR_Centroid_PT,
      tmp$CLR_Centroid_HM
    )

    rho_list[[ii]] <- data.table(
      Cohort = cohort_i,
      SE = se_i,
      SpearmanRho = sp$rho,
      ExactPermutationP = sp$p,
      nCancersForRho = sp$n
    )

    ii <- ii + 1L
  }
}

rho_summary <- rbindlist(
  rho_list
)


# R2 to wide context.
r2_wide <- dcast(
  r2_summary,
  Cohort + SE ~ DiseaseStatus,
  value.var = "CancerType_R2"
)

if (!"PT" %in% names(r2_wide)) {
  r2_wide[
    ,
    PT := NA_real_
  ]
}

if (!"HM" %in% names(r2_wide)) {
  r2_wide[
    ,
    HM := NA_real_
  ]
}

setnames(
  r2_wide,
  old = c(
    "PT",
    "HM"
  ),
  new = c(
    "CancerType_R2_PT",
    "CancerType_R2_HM"
  )
)


integrated <- merge(
  delta_summary,
  rho_summary,
  by = c(
    "Cohort",
    "SE"
  ),
  all = TRUE,
  sort = FALSE
)

integrated <- merge(
  integrated,
  r2_wide,
  by = c(
    "Cohort",
    "SE"
  ),
  all.x = TRUE,
  sort = FALSE
)

integrated[
  ,
  CohortOrder := match(
    Cohort,
    COHORT_LEVELS
  )
]

integrated[
  ,
  SEOrder := match(
    as.character(
      SE
    ),
    SE_LEVELS
  )
]

setorder(
  integrated,
  CohortOrder,
  SEOrder
)


# -----------------------------------------------------------------------------
# 11. TRUE PAIRED-PATIENT SUPPORT
#
# Used as support only. It does not determine the integrated SE position.
# -----------------------------------------------------------------------------

msg(
  "Calculating paired-patient support ..."
)

paired_wide <- dcast(
  patient_long[
    CancerType %in%
      FULL8_CANCERS
  ],
  CancerType +
    PatientID +
    SE ~
    DiseaseStatus,
  value.var = "CLR"
)

if (!"PT" %in% names(paired_wide)) {
  paired_wide[
    ,
    PT := NA_real_
  ]
}

if (!"HM" %in% names(paired_wide)) {
  paired_wide[
    ,
    HM := NA_real_
  ]
}

paired_wide <- paired_wide[
  is.finite(
    PT
  ) &
    is.finite(
      HM
    )
]

paired_wide[
  ,
  DeltaCLR :=
    HM -
    PT
]

paired_wide[
  ,
  Direction :=
    direction_label(
      DeltaCLR
    )
]

full8_pairs <- copy(
  paired_wide
)

full8_pairs[
  ,
  Cohort := "Full-8"
]

core6_pairs <- copy(
  paired_wide[
    CancerType %in%
      CORE6_CANCERS
  ]
)

core6_pairs[
  ,
  Cohort := "Core-6"
]

paired_both <- rbindlist(
  list(
    full8_pairs,
    core6_pairs
  ),
  use.names = TRUE
)

paired_both[
  ,
  PatientLabel := paste0(
    CancerType,
    " | ",
    PatientID
  )
]

write_tsv(
  paired_both,
  file.path(
    TABLE_DIR,
    "M4_paired_patient_SE_DeltaCLR.tsv"
  )
)

paired_summary <- paired_both[
  ,
  .(
    nPairedPatients = .N,

    MedianPairedDeltaCLR =
      safe_median(
        DeltaCLR
      ),

    MedianAbsPairedDeltaCLR =
      safe_median(
        abs(
          DeltaCLR
        )
      ),

    nPairedIncrease =
      sum(
        Direction == "Increase",
        na.rm = TRUE
      ),

    nPairedDecrease =
      sum(
        Direction == "Decrease",
        na.rm = TRUE
      )
  ),
  by = .(
    Cohort,
    SE
  )
]

write_tsv(
  paired_summary,
  file.path(
    TABLE_DIR,
    "M4_paired_patient_SE_summary.tsv"
  )
)


# Add paired support to the central summary table.
integrated <- merge(
  integrated,
  paired_summary,
  by = c(
    "Cohort",
    "SE"
  ),
  all.x = TRUE,
  sort = FALSE
)

integrated[
  ,
  CohortOrder := match(
    Cohort,
    COHORT_LEVELS
  )
]

integrated[
  ,
  SEOrder := match(
    as.character(
      SE
    ),
    SE_LEVELS
  )
]

setorder(
  integrated,
  CohortOrder,
  SEOrder
)

write_tsv(
  integrated,
  file.path(
    TABLE_DIR,
    "M4_SE_integrated_summary.tsv"
  )
)


# -----------------------------------------------------------------------------
# 12. FIGURE 1 — INTEGRATED SE FATE MAP
#
# x = Spearman rho
#     left  -> reorganization / rank reversal
#     right -> retention of cross-cancer pattern
#
# y = median |DeltaCLR|
#     magnitude of PT -> HM remodeling across cancer origins
#
# All nine SEs are shown equally.
# No SE is pre-highlighted.
# -----------------------------------------------------------------------------

msg(
  "Drawing integrated SE fate map ..."
)

plot_fate <- copy(
  integrated
)

plot_fate[
  ,
  Cohort := factor(
    Cohort,
    levels = COHORT_LEVELS
  )
]

y_max <- max(
  plot_fate$MedianAbsDeltaCLR,
  na.rm = TRUE
)

if (!is.finite(y_max)) {
  y_max <- 1
}

p1 <- ggplot(
  plot_fate,
  aes(
    x = SpearmanRho,
    y = MedianAbsDeltaCLR
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.4,
    color = "grey35"
  ) +
  geom_point(
    shape = 21,
    fill = "white",
    size = 3.2,
    stroke = 0.9
  ) +
  ggrepel::geom_text_repel(
    aes(
      label = SE
    ),
    size = 3.3,
    box.padding = 0.28,
    point.padding = 0.18,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 20260819
  ) +
  facet_wrap(
    ~ Cohort,
    nrow = 1
  ) +
  scale_x_continuous(
    limits = c(
      -1,
      1
    ),
    breaks = seq(
      -1,
      1,
      by = 0.5
    )
  ) +
  scale_y_continuous(
    limits = c(
      0,
      y_max * 1.08
    ),
    expand = expansion(
      mult = c(
        0.02,
        0.04
      )
    )
  ) +
  labs(
    x = "PT-to-HM preservation of cross-cancer pattern (Spearman \u03c1)",
    y = expression(
      "Median cancer-level |" *
        Delta *
        "CLR|"
    ),
    title = "Integrated SE remodeling during liver metastatic progression",
    subtitle = paste0(
      "Remodeling magnitude is separated from preservation/reorganization of the pre-existing cross-cancer pattern. ",
      "Full-8 is primary; Core-6 excludes the two single-patient origins."
    )
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold",
      size = 11
    ),

    plot.title.position = "plot",

    panel.spacing = grid::unit(
      1.3,
      "lines"
    )
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_integrated_SE_fate_map.png"
  ),
  plot = p1,
  width = 10.2,
  height = 5.7,
  dpi = 320,
  bg = "white"
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_integrated_SE_fate_map.pdf"
  ),
  plot = p1,
  width = 10.2,
  height = 5.7,
  device = cairo_pdf,
  bg = "white"
)


# -----------------------------------------------------------------------------
# 13. FIGURE 2 — CANCER-SPECIFIC DELTACLR MAP
#
# This figure supplies the DIRECTION information that the integrated map
# intentionally does not encode.
#
# x = SE
# y = cancer origin
# color = signed cancer-specific DeltaCLR
# size  = |DeltaCLR|
# shape = within-cancer replication tier
# -----------------------------------------------------------------------------

msg(
  "Drawing cancer-specific DeltaCLR map ..."
)

plot_delta <- copy(
  centroid_wide[
    is.finite(
      DeltaCLR
    )
  ]
)

plot_delta[
  ,
  Cohort := factor(
    Cohort,
    levels = COHORT_LEVELS
  )
]

plot_delta[
  ,
  CancerType := factor(
    CancerType,
    levels = rev(
      FULL8_CANCERS
    )
  )
]

plot_delta[
  ,
  SE := factor(
    as.character(
      SE
    ),
    levels = SE_LEVELS
  )
]

plot_delta[
  ,
  ReplicationTier := factor(
    ReplicationTier,
    levels = c(
      "nPT/nHM >= 3",
      "nPT/nHM >= 2",
      "single-patient origin"
    )
  )
]

max_abs_delta <- max(
  abs(
    plot_delta$DeltaCLR
  ),
  na.rm = TRUE
)

if (!is.finite(max_abs_delta)) {
  max_abs_delta <- 1
}

p2 <- ggplot(
  plot_delta,
  aes(
    x = SE,
    y = CancerType
  )
) +
  geom_point(
    aes(
      color = DeltaCLR,
      size = AbsDeltaCLR,
      shape = ReplicationTier
    ),
    stroke = 0.8,
    alpha = 0.95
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
        "CLR (HM - PT)"
    )
  ) +
  scale_size_continuous(
    range = c(
      2.2,
      7.0
    ),
    name = expression(
      "|" *
        Delta *
        "CLR|"
    )
  ) +
  scale_shape_manual(
    values = c(
      "nPT/nHM >= 3" = 16,
      "nPT/nHM >= 2" = 17,
      "single-patient origin" = 15
    ),
    drop = FALSE,
    name = "Cancer-level replication"
  ) +
  facet_wrap(
    ~ Cohort,
    nrow = 1
  ) +
  labs(
    x = "Spatial ecotype",
    y = NULL,
    title = "Cancer-specific direction of SE remodeling",
    subtitle = paste0(
      "Each value is the difference between patient-equal HM and PT cancer centroids in CLR space."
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
      angle = 0
    ),

    legend.position = "right",

    plot.title.position = "plot",

    panel.spacing = grid::unit(
      1.2,
      "lines"
    )
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_cancer_specific_DeltaCLR_map.png"
  ),
  plot = p2,
  width = 11.8,
  height = 6.2,
  dpi = 320,
  bg = "white"
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_cancer_specific_DeltaCLR_map.pdf"
  ),
  plot = p2,
  width = 11.8,
  height = 6.2,
  device = cairo_pdf,
  bg = "white"
)


# -----------------------------------------------------------------------------
# 14. FIGURE 3 — PAIRED-PATIENT SUPPORT
#
# Supplementary support only.
# -----------------------------------------------------------------------------

msg(
  "Drawing paired-patient support ..."
)

plot_pairs <- copy(
  paired_both
)

plot_pairs[
  ,
  Cohort := factor(
    Cohort,
    levels = COHORT_LEVELS
  )
]

patient_order <- unique(
  plot_pairs[
    order(
      match(
        CancerType,
        FULL8_CANCERS
      ),
      PatientID
    ),
    PatientLabel
  ]
)

plot_pairs[
  ,
  PatientLabel := factor(
    PatientLabel,
    levels = rev(
      patient_order
    )
  )
]

plot_pairs[
  ,
  SE := factor(
    as.character(
      SE
    ),
    levels = SE_LEVELS
  )
]

max_abs_pair <- max(
  abs(
    plot_pairs$DeltaCLR
  ),
  na.rm = TRUE
)

if (!is.finite(max_abs_pair)) {
  max_abs_pair <- 1
}

p3 <- ggplot(
  plot_pairs,
  aes(
    x = SE,
    y = PatientLabel
  )
) +
  geom_point(
    aes(
      color = DeltaCLR,
      size = abs(
        DeltaCLR
      )
    ),
    alpha = 0.95
  ) +
  scale_color_gradient2(
    low = "#2c7bb6",
    mid = "white",
    high = "#d7191c",
    midpoint = 0,
    limits = c(
      -max_abs_pair,
      max_abs_pair
    ),
    name = expression(
      "Paired " *
        Delta *
        "CLR"
    )
  ) +
  scale_size_continuous(
    range = c(
      2.0,
      6.5
    ),
    name = expression(
      "|" *
        Delta *
        "CLR|"
    )
  ) +
  facet_wrap(
    ~ Cohort,
    nrow = 1,
    scales = "free_y"
  ) +
  labs(
    x = "Spatial ecotype",
    y = NULL,
    title = "Within-patient support for SE remodeling",
    subtitle = "Matched PT-HM patients; descriptive support for the cancer-level remodeling patterns."
  ) +
  theme_classic(
    base_size = 10.2
  ) +
  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold"
    ),

    legend.position = "right",

    plot.title.position = "plot",

    axis.text.y = element_text(
      size = 8.5
    )
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_paired_patient_support.png"
  ),
  plot = p3,
  width = 11.2,
  height = 6.5,
  dpi = 320,
  bg = "white"
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_paired_patient_support.pdf"
  ),
  plot = p3,
  width = 11.2,
  height = 6.5,
  device = cairo_pdf,
  bg = "white"
)


# -----------------------------------------------------------------------------
# 15. SUPPLEMENTARY CONTEXT — CANCERTYPE R2
#
# Kept separate from the main integrated framework.
# -----------------------------------------------------------------------------

msg(
  "Drawing CancerType R2 context plot ..."
)

plot_r2 <- copy(
  r2_summary
)

plot_r2[
  ,
  Cohort := factor(
    Cohort,
    levels = COHORT_LEVELS
  )
]

plot_r2[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = STATUS_LEVELS
  )
]

plot_r2[
  ,
  SE := factor(
    as.character(
      SE
    ),
    levels = SE_LEVELS
  )
]

p4 <- ggplot(
  plot_r2,
  aes(
    x = SE,
    y = CancerType_R2,
    group = DiseaseStatus,
    shape = DiseaseStatus
  )
) +
  geom_line(
    aes(
      linetype = DiseaseStatus
    ),
    linewidth = 0.55
  ) +
  geom_point(
    size = 2.8
  ) +
  facet_wrap(
    ~ Cohort,
    nrow = 1
  ) +
  scale_y_continuous(
    limits = c(
      0,
      1
    )
  ) +
  labs(
    x = "Spatial ecotype",
    y = expression(
      "CancerType " *
        R^2
    ),
    title = "Cancer-type-associated variation across individual SEs",
    subtitle = "Descriptive background context only; not used as a screening score."
  ) +
  theme_classic(
    base_size = 10.8
  ) +
  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold"
    ),

    legend.position = "top",

    plot.title.position = "plot"
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_CancerType_R2_context.png"
  ),
  plot = p4,
  width = 10.0,
  height = 5.2,
  dpi = 320,
  bg = "white"
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_CancerType_R2_context.pdf"
  ),
  plot = p4,
  width = 10.0,
  height = 5.2,
  device = cairo_pdf,
  bg = "white"
)


# -----------------------------------------------------------------------------
# 16. REPORT
# -----------------------------------------------------------------------------

msg(
  "Writing unified M4 report ..."
)

report_table <- integrated[
  ,
  .(
    Cohort,
    SE,
    CancerType_R2_PT,
    CancerType_R2_HM,
    MedianAbsDeltaCLR,
    MedianSignedDeltaCLR,
    nIncrease,
    nDecrease,
    SpearmanRho,
    ExactPermutationP,
    nPairedPatients,
    MedianPairedDeltaCLR,
    nPairedIncrease,
    nPairedDecrease
  )
]

report_lines <- c(

  "M4 — UNIFIED SE REMODELING ANALYSIS",
  "Project: Pan-cancer spatial ecotype rewiring during metastatic progression",

  "",

  "BIOLOGICAL QUESTION",

  paste(
    "During PT-to-HM progression, how strongly is each SE remodeled,",
    "is the remodeling direction recurrent or cancer-origin-dependent,",
    "and does remodeling preserve or reorganize the pre-existing cross-cancer pattern?"
  ),

  "",

  "ANALYSIS COHORTS",

  paste0(
    "Full-8 primary: ",
    paste(
      FULL8_CANCERS,
      collapse = ", "
    ),
    "."
  ),

  paste0(
    "Core-6 sensitivity: ",
    paste(
      CORE6_CANCERS,
      collapse = ", "
    ),
    "."
  ),

  "",

  "UNIFIED DEFINITIONS",

  paste(
    "Cancer-level SE centroid:",
    "arithmetic mean of patient-level CLR within each CancerType x DiseaseStatus x SE."
  ),

  paste(
    "Cancer-specific DeltaCLR:",
    "HM centroid minus PT centroid."
  ),

  paste(
    "Remodeling magnitude:",
    "median |DeltaCLR| across cancer origins."
  ),

  paste(
    "Remodeling direction:",
    "signed median DeltaCLR plus the numbers of cancer origins increasing/decreasing."
  ),

  paste(
    "Cross-cancer pattern fate:",
    "Spearman rho between PT and HM cancer-level SE centroids."
  ),

  paste(
    "CancerType R2:",
    "descriptive background context only."
  ),

  paste(
    "Paired-patient DeltaCLR:",
    "within-patient support only."
  ),

  "",

  "BOUNDARIES",

  "No composite score, no SE ranking algorithm, and no arbitrary cutoff are used.",
  "All nine SEs enter the same analysis framework.",
  "No SE is preselected or pre-highlighted.",
  "No constituent-state analysis is included in the primary M4 workflow.",

  "",

  "INTEGRATED SE SUMMARY",

  paste(
    capture.output(
      print(
        report_table
      )
    ),
    collapse = "\n"
  ),

  "",

  "INTERPRETATION GUIDE",

  paste(
    "Large median |DeltaCLR| indicates substantial PT-to-HM remodeling.",
    "The sign/counts indicate whether cancer origins tend to move in the same",
    "or opposite directions."
  ),

  paste(
    "High positive rho indicates retention of the PT cross-cancer pattern;",
    "low or negative rho indicates reshuffling or rank reversal."
  ),

  paste(
    "Representative SEs should be chosen only after comparing all nine SEs",
    "for biologically complementary remodeling modes, rather than by a composite score."
  ),

  "",

  "KEY OUTPUTS",

  file.path(
    TABLE_DIR,
    "M4_SE_integrated_summary.tsv"
  ),

  file.path(
    TABLE_DIR,
    "M4_cancer_specific_SE_DeltaCLR.tsv"
  ),

  file.path(
    TABLE_DIR,
    "M4_paired_patient_SE_summary.tsv"
  ),

  file.path(
    PLOT_DIR,
    "M4_integrated_SE_fate_map.png"
  ),

  file.path(
    PLOT_DIR,
    "M4_cancer_specific_DeltaCLR_map.png"
  ),

  file.path(
    PLOT_DIR,
    "M4_paired_patient_support.png"
  ),

  file.path(
    PLOT_DIR,
    "M4_CancerType_R2_context.png"
  )
)

writeLines(
  report_lines,
  file.path(
    REPORT_DIR,
    "M4_SE_remodeling_rebuild_report.txt"
  ),
  useBytes = TRUE
)


# -----------------------------------------------------------------------------
# 17. FINISH
# -----------------------------------------------------------------------------

msg(
  "Unified M4 rebuild completed."
)

msg(
  "Main summary: ",
  file.path(
    TABLE_DIR,
    "M4_SE_integrated_summary.tsv"
  )
)

msg(
  "Main fate map: ",
  file.path(
    PLOT_DIR,
    "M4_integrated_SE_fate_map.png"
  )
)

msg(
  "Cancer-specific direction map: ",
  file.path(
    PLOT_DIR,
    "M4_cancer_specific_DeltaCLR_map.png"
  )
)

msg(
  "Report: ",
  file.path(
    REPORT_DIR,
    "M4_SE_remodeling_rebuild_report.txt"
  )
)
