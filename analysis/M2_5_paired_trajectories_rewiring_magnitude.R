#!/usr/bin/env Rscript

# =============================================================================
# M2_5_paired_trajectories_rewiring_magnitude.R
#
# Project:
#   Pan-cancer spatial ecotype rewiring during metastatic progression
#
# Module:
#   M2.5  Paired PT-HM trajectories and overall SE rewiring magnitude
#
# PURPOSE
#   1) Build the 12 paired PT-HM patient trajectories across SE1-SE9.
#   2) Quantify whole-landscape rewiring magnitude using Aitchison distance:
#          sqrt(sum((CLR_HM - CLR_PT)^2))
#   3) Describe dominant-SE transitions from PT to HM.
#   4) Test robustness of the paired diversity contraction using:
#          - leave-one-cancer-out (LOCO)
#          - leave-one-patient-out (LOPO)
#   5) Explore whether rewiring magnitude tracks diversity contraction or
#      technical recovery depth.
#
# IMPORTANT
#   - This is still the landscape/basic layer.
#   - No host-organ convergence / vector-alignment test is performed here.
#   - No cosine similarity to a common HM direction is calculated; that is M3.
#   - Dominant SE is defined using observed patient-level arithmetic SE fraction,
#     not CLR, so the biological composition remains directly interpretable.
#
# INPUTS
#   ./SE_metastasis/results/01_panCancer_LM/M2_SE_landscape/
#      M2_1_quantification/M2_1_patient_SE_master_long.tsv.gz
#      M2_2_landscape/M2_2_patient_SE_diversity.tsv
#      M2_4_rewiring/M2_4_patient_status_QC_flags.tsv
#
# OUTPUT ROOT
#   ./SE_metastasis/results/01_panCancer_LM/M2_SE_landscape/M2_5_paired/
#
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

M2_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M2_SE_landscape"
)

M21_DIR <- file.path(M2_ROOT, "M2_1_quantification")
M22_DIR <- file.path(M2_ROOT, "M2_2_landscape")
M24_DIR <- file.path(M2_ROOT, "M2_4_rewiring")
OUT_DIR <- file.path(M2_ROOT, "M2_5_paired")
PLOT_DIR <- file.path(M2_ROOT, "plots")
REPORT_DIR <- file.path(project_dir, "reports")

for (d in c(OUT_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

REPORT_FILE <- file.path(
  REPORT_DIR,
  "M2_5_paired_trajectories_rewiring_magnitude_report.txt"
)

METASTATIC_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

FINAL_SES <- paste0("SE", 1:9)

STATUS_COLORS <- c(
  PT = "#4E79A7",
  HM = "#E15759"
)

CANCER_COLORS <- c(
  CRC = "#4E79A7",
  PDAC = "#F28E2B",
  GC = "#59A14F",
  UVM = "#B07AA1",
  LUAD = "#76B7B2",
  TNBC = "#E15759",
  PNET = "#EDC948",
  SINET = "#9C755F"
)

BOOT_R <- 3000L
BOOT_SEED <- 20260812L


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
      paired = FALSE,
      exact = FALSE,
      alternative = "two.sided"
    ),
    error = function(e) NULL
  )

  if (is.null(out)) NA_real_ else as.numeric(out$p.value)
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
  n <- length(delta)

  if (n == 0) {
    return(NA_real_)
  }

  k <- sum(delta > 0)

  as.numeric(
    stats::binom.test(
      k,
      n,
      p = 0.5,
      alternative = "two.sided"
    )$p.value
  )
}

bootstrap_median <- function(x, R = 3000L) {
  x <- x[is.finite(x)]

  if (length(x) < 2) {
    return(c(
      estimate = safe_median(x),
      lo = NA_real_,
      hi = NA_real_
    ))
  }

  vals <- numeric(R)

  for (b in seq_len(R)) {
    vals[b] <- stats::median(
      sample(
        x,
        length(x),
        replace = TRUE
      )
    )
  }

  ci <- stats::quantile(
    vals,
    probs = c(0.025, 0.975),
    na.rm = TRUE,
    names = FALSE,
    type = 7
  )

  c(
    estimate = safe_median(x),
    lo = as.numeric(ci[1]),
    hi = as.numeric(ci[2])
  )
}

safe_spearman <- function(x, y) {
  keep <- is.finite(x) & is.finite(y)

  x <- x[keep]
  y <- y[keep]

  if (length(x) < 4 || length(unique(x)) < 2 || length(unique(y)) < 2) {
    return(data.table(
      n = as.integer(length(x)),
      rho = NA_real_,
      p = NA_real_
    ))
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
# 3. READ INPUTS
# -----------------------------------------------------------------------------

patient_se_file <- file.path(
  M21_DIR,
  "M2_1_patient_SE_master_long.tsv.gz"
)

patient_div_file <- file.path(
  M22_DIR,
  "M2_2_patient_SE_diversity.tsv"
)

patient_qc_file <- file.path(
  M24_DIR,
  "M2_4_patient_status_QC_flags.tsv"
)

for (f in c(
  patient_se_file,
  patient_div_file,
  patient_qc_file
)) {
  if (!file.exists(f)) {
    stop(
      "Required input not found: ",
      f
    )
  }
}

msg("Reading M2 patient-level inputs ...")

patient_se <- fread(
  patient_se_file,
  na.strings = c("NA", "")
)

patient_div <- fread(
  patient_div_file,
  na.strings = c("NA", "")
)

patient_qc <- fread(
  patient_qc_file,
  na.strings = c("NA", "")
)

patient_se <- patient_se[
  CancerType %in% METASTATIC_CANCERS &
    DiseaseStatus %in% c("PT", "HM")
]

patient_div <- patient_div[
  CancerType %in% METASTATIC_CANCERS &
    DiseaseStatus %in% c("PT", "HM")
]

patient_qc <- patient_qc[
  CancerType %in% METASTATIC_CANCERS &
    DiseaseStatus %in% c("PT", "HM")
]


# =============================================================================
# 4. IDENTIFY THE TRUE PAIRED COHORT
# =============================================================================

msg("Identifying paired PT-HM patients ...")

paired_index <- unique(
  patient_se[
    ,
    .(
      HasPT = any(
        DiseaseStatus == "PT"
      ),
      HasHM = any(
        DiseaseStatus == "HM"
      )
    ),
    by = .(
      CancerType,
      PatientID
    )
  ][
    HasPT == TRUE &
      HasHM == TRUE
  ]
)

paired_index[
  ,
  CancerOrder := match(
    CancerType,
    METASTATIC_CANCERS
  )
]

setorder(
  paired_index,
  CancerOrder,
  PatientID
)

paired_index[
  ,
  PairOrder := seq_len(.N)
]

paired_index[
  ,
  PairID := paste(
    CancerType,
    PatientID,
    sep = "::"
  )
]

write_tsv(
  paired_index,
  file.path(
    OUT_DIR,
    "M2_5_paired_patient_index.tsv"
  )
)

msg(
  "Paired patients: ",
  nrow(paired_index)
)


# =============================================================================
# 5. PAIRED SE TRAJECTORIES
# =============================================================================

msg("Building paired SE trajectories ...")

paired_long <- merge(
  patient_se,
  paired_index[
    ,
    .(
      CancerType,
      PatientID,
      PairOrder,
      PairID
    )
  ],
  by = c(
    "CancerType",
    "PatientID"
  ),
  all = FALSE,
  sort = FALSE
)

trajectory_wide <- dcast(
  paired_long,
  CancerType +
    PatientID +
    PairID +
    PairOrder +
    SE ~ DiseaseStatus,
  value.var = c(
    "CLR",
    "Fraction_arithmetic",
    "Occupancy_arithmetic",
    "AitchisonCenterFraction"
  )
)

required_pair_cols <- c(
  "CLR_PT",
  "CLR_HM",
  "Fraction_arithmetic_PT",
  "Fraction_arithmetic_HM",
  "Occupancy_arithmetic_PT",
  "Occupancy_arithmetic_HM",
  "AitchisonCenterFraction_PT",
  "AitchisonCenterFraction_HM"
)

for (nm in required_pair_cols) {
  if (!nm %in% names(trajectory_wide)) {
    trajectory_wide[
      ,
      (nm) := NA_real_
    ]
  }
}

trajectory_wide[
  ,
  `:=`(
    DeltaCLR =
      CLR_HM -
      CLR_PT,

    DeltaFraction =
      Fraction_arithmetic_HM -
      Fraction_arithmetic_PT,

    DeltaOccupancy =
      Occupancy_arithmetic_HM -
      Occupancy_arithmetic_PT,

    DeltaAitchisonCenterFraction =
      AitchisonCenterFraction_HM -
      AitchisonCenterFraction_PT,

    SEOrder = match(
      SE,
      FINAL_SES
    )
  )
]

setorder(
  trajectory_wide,
  PairOrder,
  SEOrder
)

write_tsv(
  trajectory_wide,
  file.path(
    OUT_DIR,
    "M2_5_paired_patient_SE_trajectories_long.tsv"
  )
)

delta_clr_matrix <- dcast(
  trajectory_wide,
  PairOrder +
    PairID +
    CancerType +
    PatientID ~ SE,
  value.var = "DeltaCLR"
)

setorder(
  delta_clr_matrix,
  PairOrder
)

write_tsv(
  delta_clr_matrix,
  file.path(
    OUT_DIR,
    "M2_5_paired_patient_deltaCLR_matrix.tsv"
  )
)


# =============================================================================
# 6. OVERALL REWIRING MAGNITUDE
# =============================================================================

msg("Calculating patient-level Aitchison rewiring magnitude ...")

rewiring_summary <- trajectory_wide[
  ,
  .(
    AitchisonRewiringMagnitude =
      sqrt(
        sum(
          DeltaCLR^2
        )
      ),

    MeanAbsDeltaCLR =
      mean(
        abs(
          DeltaCLR
        )
      ),

    MaxAbsDeltaCLR =
      max(
        abs(
          DeltaCLR
        )
      ),

    MaxChangedSE =
      SE[
        which.max(
          abs(
            DeltaCLR
          )
        )
      ],

    L1DeltaCLR =
      sum(
        abs(
          DeltaCLR
        )
      ),

    SumDeltaCLR =
      sum(
        DeltaCLR
      )
  ),
  by = .(
    CancerType,
    PatientID,
    PairID,
    PairOrder
  )
]

# SumDeltaCLR should be approximately zero for proper CLR vectors.
rewiring_summary[
  ,
  CLRClosureCheck :=
    abs(
      SumDeltaCLR
    ) < 1e-8
]

# Add patient-status recovery QC.
qc_wide <- dcast(
  patient_qc[
    CancerType %in%
      paired_index$CancerType
  ],
  CancerType +
    PatientID ~ DiseaseStatus,
  value.var = c(
    "MinSampleRecoveredSE",
    "TotalRecoveredSEAcrossSamples",
    "AnyLowRecoverySample"
  )
)

rewiring_summary <- merge(
  rewiring_summary,
  qc_wide,
  by = c(
    "CancerType",
    "PatientID"
  ),
  all.x = TRUE,
  sort = FALSE
)

rewiring_summary[
  ,
  AnyLowRecoveryInPair :=
    (
      AnyLowRecoverySample_PT %in% TRUE
    ) |
    (
      AnyLowRecoverySample_HM %in% TRUE
    )
]

rewiring_summary[
  ,
  MinRecoveredSEInPair :=
    pmin(
      MinSampleRecoveredSE_PT,
      MinSampleRecoveredSE_HM,
      na.rm = TRUE
    )
]

rewiring_summary[
  ,
  TotalRecoveredSEInPair :=
    TotalRecoveredSEAcrossSamples_PT +
    TotalRecoveredSEAcrossSamples_HM
]

setorder(
  rewiring_summary,
  PairOrder
)

write_tsv(
  rewiring_summary,
  file.path(
    OUT_DIR,
    "M2_5_paired_patient_rewiring_magnitude.tsv"
  )
)


# =============================================================================
# 7. DOMINANT-SE TRANSITIONS
# =============================================================================

msg("Calculating dominant-SE transitions ...")

dominant_by_status <- paired_long[
  ,
  {

    z <- .SD[
      order(
        -Fraction_arithmetic,
        match(
          SE,
          FINAL_SES
        )
      )
    ]

    top1 <- z[1]
    top2 <- if (nrow(z) >= 2) {
      z[2]
    } else {
      z[1]
    }

    list(
      DominantSE = top1$SE,
      DominantFraction = top1$Fraction_arithmetic,
      SecondSE = top2$SE,
      SecondFraction = top2$Fraction_arithmetic,
      DominanceMargin =
        top1$Fraction_arithmetic -
        top2$Fraction_arithmetic
    )
  },
  by = .(
    CancerType,
    PatientID,
    PairID,
    PairOrder,
    DiseaseStatus
  )
]

dominant_transition <- dcast(
  dominant_by_status,
  CancerType +
    PatientID +
    PairID +
    PairOrder ~ DiseaseStatus,
  value.var = c(
    "DominantSE",
    "DominantFraction",
    "SecondSE",
    "SecondFraction",
    "DominanceMargin"
  )
)

dominant_transition[
  ,
  DominantSwitch :=
    DominantSE_PT !=
    DominantSE_HM
]

dominant_transition[
  ,
  Transition := paste0(
    DominantSE_PT,
    " \u2192 ",
    DominantSE_HM
  )
]

setorder(
  dominant_transition,
  PairOrder
)

write_tsv(
  dominant_transition,
  file.path(
    OUT_DIR,
    "M2_5_dominant_SE_transitions.tsv"
  )
)

transition_matrix <- dominant_transition[
  ,
  .N,
  by = .(
    PT_DominantSE = DominantSE_PT,
    HM_DominantSE = DominantSE_HM
  )
]

transition_matrix[
  ,
  PTOrder := match(
    PT_DominantSE,
    FINAL_SES
  )
]

transition_matrix[
  ,
  HMOrder := match(
    HM_DominantSE,
    FINAL_SES
  )
]

setorder(
  transition_matrix,
  PTOrder,
  HMOrder
)

write_tsv(
  transition_matrix,
  file.path(
    OUT_DIR,
    "M2_5_dominant_SE_transition_counts.tsv"
  )
)


# =============================================================================
# 8. MERGE PAIRED DIVERSITY WITH REWIRING MAGNITUDE
# =============================================================================

msg("Linking rewiring magnitude with SE diversity change ...")

paired_div_wide <- dcast(
  patient_div[
    CancerType %in%
      paired_index$CancerType
  ][
    paired_index,
    on = .(
      CancerType,
      PatientID
    ),
    nomatch = 0
  ],
  CancerType +
    PatientID +
    PairOrder +
    PairID ~ DiseaseStatus,
  value.var = c(
    "Shannon",
    "ShannonNormalized",
    "EffectiveNumberSE",
    "DominantFraction",
    "Top2Fraction"
  )
)

paired_div_wide[
  ,
  `:=`(
    DeltaShannon =
      Shannon_HM -
      Shannon_PT,

    DeltaShannonNormalized =
      ShannonNormalized_HM -
      ShannonNormalized_PT,

    DeltaEffectiveNumberSE =
      EffectiveNumberSE_HM -
      EffectiveNumberSE_PT,

    DeltaDominantFraction =
      DominantFraction_HM -
      DominantFraction_PT,

    DeltaTop2Fraction =
      Top2Fraction_HM -
      Top2Fraction_PT
  )
]

rewiring_diversity <- merge(
  rewiring_summary,
  paired_div_wide[
    ,
    .(
      CancerType,
      PatientID,
      PairID,
      PairOrder,
      ShannonNormalized_PT,
      ShannonNormalized_HM,
      DeltaShannonNormalized,
      DeltaEffectiveNumberSE,
      DeltaDominantFraction,
      DeltaTop2Fraction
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

setorder(
  rewiring_diversity,
  PairOrder
)

write_tsv(
  rewiring_diversity,
  file.path(
    OUT_DIR,
    "M2_5_rewiring_magnitude_and_diversity.tsv"
  )
)


# =============================================================================
# 9. ASSOCIATION: REWIRING MAGNITUDE vs DIVERSITY / QC
# =============================================================================

msg("Testing exploratory associations ...")

assoc_list <- list()

assoc_list[["DeltaShannon"]] <- cbind(
  data.table(
    Variable = "DeltaShannonNormalized"
  ),
  safe_spearman(
    rewiring_diversity$AitchisonRewiringMagnitude,
    rewiring_diversity$DeltaShannonNormalized
  )
)

assoc_list[["DeltaDominance"]] <- cbind(
  data.table(
    Variable = "DeltaDominantFraction"
  ),
  safe_spearman(
    rewiring_diversity$AitchisonRewiringMagnitude,
    rewiring_diversity$DeltaDominantFraction
  )
)

assoc_list[["DeltaTop2"]] <- cbind(
  data.table(
    Variable = "DeltaTop2Fraction"
  ),
  safe_spearman(
    rewiring_diversity$AitchisonRewiringMagnitude,
    rewiring_diversity$DeltaTop2Fraction
  )
)

assoc_list[["MinRecovered"]] <- cbind(
  data.table(
    Variable = "MinRecoveredSEInPair"
  ),
  safe_spearman(
    rewiring_diversity$AitchisonRewiringMagnitude,
    rewiring_diversity$MinRecoveredSEInPair
  )
)

assoc_list[["TotalRecovered"]] <- cbind(
  data.table(
    Variable = "TotalRecoveredSEInPair"
  ),
  safe_spearman(
    rewiring_diversity$AitchisonRewiringMagnitude,
    rewiring_diversity$TotalRecoveredSEInPair
  )
)

rewiring_associations <- rbindlist(
  assoc_list,
  use.names = TRUE,
  fill = TRUE
)

rewiring_associations[
  ,
  FDR :=
    p.adjust(
      p,
      method = "BH"
    )
]

write_tsv(
  rewiring_associations,
  file.path(
    OUT_DIR,
    "M2_5_rewiring_associations_exploratory.tsv"
  )
)


# =============================================================================
# 10. LEAVE-ONE-CANCER-OUT DIVERSITY ROBUSTNESS
# =============================================================================

msg("Running leave-one-cancer-out diversity robustness ...")

set.seed(BOOT_SEED)

div_delta <- rewiring_diversity[
  ,
  .(
    CancerType,
    PatientID,
    PairID,
    PairOrder,
    DeltaShannonNormalized
  )
]

full_boot <- bootstrap_median(
  div_delta$DeltaShannonNormalized,
  R = BOOT_R
)

loco_rows <- list()

loco_rows[[1]] <- data.table(
  OmittedCancer = "None",
  nPaired = nrow(div_delta),
  nCancerTypes = uniqueN(
    div_delta$CancerType
  ),
  MeanDelta = safe_mean(
    div_delta$DeltaShannonNormalized
  ),
  MedianDelta = safe_median(
    div_delta$DeltaShannonNormalized
  ),
  MedianCI_Low = as.numeric(
    full_boot["lo"]
  ),
  MedianCI_High = as.numeric(
    full_boot["hi"]
  ),
  WilcoxonP = safe_wilcox_delta(
    div_delta$DeltaShannonNormalized
  ),
  RankBiserial = rank_biserial_paired(
    div_delta$DeltaShannonNormalized
  ),
  SignTestP = sign_test_p(
    div_delta$DeltaShannonNormalized
  ),
  nDecrease = sum(
    div_delta$DeltaShannonNormalized < 0
  ),
  nIncrease = sum(
    div_delta$DeltaShannonNormalized > 0
  )
)

present_cancers <- METASTATIC_CANCERS[
  METASTATIC_CANCERS %in%
    unique(
      div_delta$CancerType
    )
]

for (i in seq_along(present_cancers)) {

  cancer_out <- present_cancers[i]

  z <- div_delta[
    CancerType != cancer_out
  ]

  boot <- bootstrap_median(
    z$DeltaShannonNormalized,
    R = BOOT_R
  )

  loco_rows[[i + 1L]] <- data.table(
    OmittedCancer = cancer_out,
    nPaired = nrow(z),
    nCancerTypes = uniqueN(
      z$CancerType
    ),
    MeanDelta = safe_mean(
      z$DeltaShannonNormalized
    ),
    MedianDelta = safe_median(
      z$DeltaShannonNormalized
    ),
    MedianCI_Low = as.numeric(
      boot["lo"]
    ),
    MedianCI_High = as.numeric(
      boot["hi"]
    ),
    WilcoxonP = safe_wilcox_delta(
      z$DeltaShannonNormalized
    ),
    RankBiserial = rank_biserial_paired(
      z$DeltaShannonNormalized
    ),
    SignTestP = sign_test_p(
      z$DeltaShannonNormalized
    ),
    nDecrease = sum(
      z$DeltaShannonNormalized < 0
    ),
    nIncrease = sum(
      z$DeltaShannonNormalized > 0
    )
  )
}

loco_diversity <- rbindlist(
  loco_rows,
  use.names = TRUE,
  fill = TRUE
)

loco_diversity[
  ,
  DirectionStable :=
    MedianDelta < 0
]

write_tsv(
  loco_diversity,
  file.path(
    OUT_DIR,
    "M2_5_LOCO_diversity_robustness.tsv"
  )
)


# =============================================================================
# 11. LEAVE-ONE-PATIENT-OUT DIVERSITY ROBUSTNESS
# =============================================================================

msg("Running leave-one-patient-out diversity robustness ...")

lopo_rows <- vector(
  "list",
  nrow(div_delta)
)

for (i in seq_len(nrow(div_delta))) {

  omit_id <- div_delta$PairID[i]

  z <- div_delta[
    PairID != omit_id
  ]

  lopo_rows[[i]] <- data.table(
    OmittedPairID = omit_id,
    OmittedCancer = div_delta$CancerType[i],
    nPaired = nrow(z),
    MeanDelta = safe_mean(
      z$DeltaShannonNormalized
    ),
    MedianDelta = safe_median(
      z$DeltaShannonNormalized
    ),
    WilcoxonP = safe_wilcox_delta(
      z$DeltaShannonNormalized
    ),
    RankBiserial = rank_biserial_paired(
      z$DeltaShannonNormalized
    ),
    SignTestP = sign_test_p(
      z$DeltaShannonNormalized
    ),
    nDecrease = sum(
      z$DeltaShannonNormalized < 0
    ),
    nIncrease = sum(
      z$DeltaShannonNormalized > 0
    )
  )
}

lopo_diversity <- rbindlist(
  lopo_rows,
  use.names = TRUE,
  fill = TRUE
)

lopo_diversity[
  ,
  DirectionStable :=
    MedianDelta < 0
]

write_tsv(
  lopo_diversity,
  file.path(
    OUT_DIR,
    "M2_5_LOPO_diversity_robustness.tsv"
  )
)


# =============================================================================
# 12. DRAFT PLOTS
# =============================================================================


# -----------------------------------------------------------------------------
# 12A. Paired patient x SE delta-CLR bubble matrix
# -----------------------------------------------------------------------------

msg("Creating paired delta-CLR trajectory map ...")

traj_plot <- copy(
  trajectory_wide
)

traj_plot[
  ,
  PatientLabel := paste0(
    CancerType,
    " | ",
    PatientID
  )
]

patient_levels <- rev(
  unique(
    traj_plot[
      order(
        PairOrder
      ),
      PatientLabel
    ]
  )
)

traj_plot[
  ,
  PatientLabel := factor(
    PatientLabel,
    levels = patient_levels
  )
]

traj_plot[
  ,
  SE := factor(
    SE,
    levels = FINAL_SES
  )
]

cap <- as.numeric(
  stats::quantile(
    abs(
      traj_plot$DeltaCLR
    ),
    0.95,
    na.rm = TRUE
  )
)

traj_plot[
  ,
  PlotMagnitude :=
    pmin(
      abs(
        DeltaCLR
      ),
      cap
    )
]

p_traj <- ggplot(
  traj_plot,
  aes(
    x = SE,
    y = PatientLabel
  )
) +
  geom_point(
    aes(
      size = PlotMagnitude,
      fill = DeltaCLR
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
    name = expression(
      Delta * "CLR (HM - PT)"
    )
  ) +
  scale_size_continuous(
    range = c(
      1.4,
      8.0
    ),
    name = expression(
      "|" * Delta * "CLR|"
    )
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
    title = "M2.5 draft: paired PT-to-HM SE trajectories",
    subtitle = "Each row is one paired patient; CLR changes preserve the full 9-SE compositional geometry."
  )

save_plot(
  p_traj,
  "M2_5_paired_deltaCLR_trajectory_map_draft",
  width = 9.4,
  height = 7.2
)


# -----------------------------------------------------------------------------
# 12B. Rewiring magnitude lollipop
# -----------------------------------------------------------------------------

msg("Creating rewiring magnitude plot ...")

rewire_plot <- copy(
  rewiring_summary
)

rewire_plot[
  ,
  PatientLabel := paste0(
    CancerType,
    " | ",
    PatientID
  )
]

rewire_plot[
  ,
  PatientLabel := factor(
    PatientLabel,
    levels = rewire_plot[
      order(
        AitchisonRewiringMagnitude
      ),
      PatientLabel
    ]
  )
]

p_mag <- ggplot(
  rewire_plot,
  aes(
    x = AitchisonRewiringMagnitude,
    y = PatientLabel
  )
) +
  geom_segment(
    aes(
      x = 0,
      xend = AitchisonRewiringMagnitude,
      yend = PatientLabel,
      color = CancerType
    ),
    linewidth = 0.75,
    alpha = 0.75
  ) +
  geom_point(
    aes(
      color = CancerType
    ),
    size = 3.2
  ) +
  scale_color_manual(
    values = CANCER_COLORS,
    drop = FALSE
  ) +
  theme_bw(
    base_size = 10.5
  ) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.title.y = element_blank(),
    plot.title = element_text(
      face = "bold"
    )
  ) +
  labs(
    title = "M2.5 draft: patient-level SE rewiring magnitude",
    subtitle = "Aitchison distance between paired PT and HM SE compositions.",
    x = "Aitchison rewiring magnitude",
    color = "Cancer type"
  )

save_plot(
  p_mag,
  "M2_5_paired_rewiring_magnitude_draft",
  width = 8.0,
  height = 6.6
)


# -----------------------------------------------------------------------------
# 12C. Dominant-SE transition plot
# -----------------------------------------------------------------------------

msg("Creating dominant-SE transition plot ...")

dom_long <- melt(
  dominant_transition[
    ,
    .(
      CancerType,
      PatientID,
      PairID,
      PairOrder,
      DominantSE_PT,
      DominantSE_HM
    )
  ],
  id.vars = c(
    "CancerType",
    "PatientID",
    "PairID",
    "PairOrder"
  ),
  measure.vars = c(
    "DominantSE_PT",
    "DominantSE_HM"
  ),
  variable.name = "DiseaseStatus",
  value.name = "DominantSE"
)

dom_long[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = c(
      "DominantSE_PT",
      "DominantSE_HM"
    ),
    labels = c(
      "PT",
      "HM"
    )
  )
]

dom_long[
  ,
  DominantSE_num := match(
    DominantSE,
    FINAL_SES
  )
]

p_dom <- ggplot(
  dom_long,
  aes(
    x = DiseaseStatus,
    y = DominantSE_num,
    group = PairID,
    color = CancerType
  )
) +
  geom_line(
    linewidth = 0.65,
    alpha = 0.75
  ) +
  geom_point(
    size = 2.8,
    alpha = 0.92
  ) +
  scale_y_continuous(
    breaks = seq_along(
      FINAL_SES
    ),
    labels = FINAL_SES,
    limits = c(
      0.7,
      9.3
    )
  ) +
  scale_color_manual(
    values = CANCER_COLORS,
    drop = FALSE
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
    title = "M2.5 draft: dominant-SE transitions in paired patients",
    subtitle = "Dominant SE is defined from observed patient-level SE composition.",
    x = NULL,
    y = "Dominant spatial ecotype",
    color = "Cancer type"
  )

save_plot(
  p_dom,
  "M2_5_dominant_SE_transition_draft",
  width = 6.6,
  height = 6.8
)


# -----------------------------------------------------------------------------
# 12D. Rewiring magnitude vs diversity change
# -----------------------------------------------------------------------------

msg("Creating rewiring-vs-diversity plot ...")

assoc_div <- rewiring_associations[
  Variable == "DeltaShannonNormalized"
]

rho_txt <- if (
  nrow(assoc_div) == 1 &&
    is.finite(assoc_div$rho)
) {
  sprintf(
    "Spearman \u03c1 = %.2f, P = %.3g",
    assoc_div$rho,
    assoc_div$p
  )
} else {
  "Spearman association not estimable"
}

p_assoc <- ggplot(
  rewiring_diversity,
  aes(
    x = AitchisonRewiringMagnitude,
    y = DeltaShannonNormalized,
    color = CancerType
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    color = "#999999"
  ) +
  geom_point(
    size = 3.2,
    alpha = 0.9
  ) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "#666666",
    linewidth = 0.6,
    linetype = 2
  ) +
  scale_color_manual(
    values = CANCER_COLORS,
    drop = FALSE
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
    title = "M2.5 draft: rewiring magnitude versus SE diversity change",
    subtitle = rho_txt,
    x = "Aitchison rewiring magnitude",
    y = expression(
      Delta * " normalized Shannon (HM - PT)"
    ),
    color = "Cancer type"
  )

save_plot(
  p_assoc,
  "M2_5_rewiring_vs_diversity_draft",
  width = 7.2,
  height = 5.7
)


# -----------------------------------------------------------------------------
# 12E. Leave-one-cancer-out robustness plot
# -----------------------------------------------------------------------------

msg("Creating LOCO diversity robustness plot ...")

loco_plot <- copy(
  loco_diversity
)

loco_plot[
  ,
  Label := ifelse(
    OmittedCancer == "None",
    "Full paired cohort",
    paste0(
      "Exclude ",
      OmittedCancer
    )
  )
]

loco_plot[
  ,
  Label := factor(
    Label,
    levels = rev(
      loco_plot$Label
    )
  )
]

p_loco <- ggplot(
  loco_plot,
  aes(
    x = MedianDelta,
    y = Label
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    color = "#888888"
  ) +
  geom_errorbarh(
    aes(
      xmin = MedianCI_Low,
      xmax = MedianCI_High
    ),
    height = 0.15,
    color = "#666666"
  ) +
  geom_point(
    aes(
      color = WilcoxonP < 0.05
    ),
    size = 3
  ) +
  scale_color_manual(
    values = c(
      "TRUE" = "#D9534F",
      "FALSE" = "#6F6F6F"
    ),
    labels = c(
      "FALSE" = "P \u2265 0.05",
      "TRUE" = "P < 0.05"
    ),
    name = "Paired Wilcoxon"
  ) +
  theme_bw(
    base_size = 10.5
  ) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.title.y = element_blank(),
    plot.title = element_text(
      face = "bold"
    )
  ) +
  labs(
    title = "M2.5 draft: leave-one-cancer-out robustness of diversity contraction",
    subtitle = "Points show median \u0394Shannon; bars show bootstrap 95% CI.",
    x = expression(
      "Median " * Delta * " normalized Shannon (HM - PT)"
    )
  )

save_plot(
  p_loco,
  "M2_5_LOCO_diversity_robustness_draft",
  width = 8.0,
  height = 6.0
)


# =============================================================================
# 13. REPORT
# =============================================================================

msg("Writing M2.5 report ...")

n_pairs <- nrow(
  paired_index
)

n_switch <- sum(
  dominant_transition$DominantSwitch,
  na.rm = TRUE
)

median_rewire <- safe_median(
  rewiring_summary$AitchisonRewiringMagnitude
)

mean_rewire <- safe_mean(
  rewiring_summary$AitchisonRewiringMagnitude
)

max_rewire_row <- rewiring_summary[
  which.max(
    AitchisonRewiringMagnitude
  ),
  .(
    CancerType,
    PatientID,
    AitchisonRewiringMagnitude,
    MaxChangedSE
  )
]

closure_fail <- rewiring_summary[
  CLRClosureCheck == FALSE
]

loco_all_negative <- all(
  loco_diversity$MedianDelta < 0,
  na.rm = TRUE
)

lopo_all_negative <- all(
  lopo_diversity$MedianDelta < 0,
  na.rm = TRUE
)

report_lines <- c(
  "M2.5 PAIRED PT-HM TRAJECTORIES AND REWIRING MAGNITUDE REPORT",
  paste0(
    "Generated: ",
    format(
      Sys.time(),
      "%Y-%m-%d %H:%M:%S"
    )
  ),
  "",
  "SCOPE",
  "Paired PT-HM patient trajectories across SE1-SE9.",
  "Whole-landscape rewiring magnitude = Aitchison distance in CLR space.",
  "No common-direction / host-organ convergence test is performed here.",
  "",
  "PAIRED COHORT",
  paste0(
    "Paired patients: ",
    n_pairs
  ),
  paste(
    capture.output(
      print(
        paired_index[
          ,
          .(
            CancerType,
            PatientID,
            PairOrder
          )
        ]
      )
    ),
    collapse = "\n"
  ),
  "",
  "REWIRING MAGNITUDE",
  paste0(
    "Mean Aitchison rewiring magnitude: ",
    sprintf(
      "%.4f",
      mean_rewire
    )
  ),
  paste0(
    "Median Aitchison rewiring magnitude: ",
    sprintf(
      "%.4f",
      median_rewire
    )
  ),
  "Largest paired rewiring:",
  paste(
    capture.output(
      print(
        max_rewire_row
      )
    ),
    collapse = "\n"
  ),
  paste0(
    "CLR closure-check failures: ",
    nrow(
      closure_fail
    )
  ),
  "",
  "DOMINANT-SE TRANSITIONS",
  paste0(
    "Patients switching dominant SE: ",
    n_switch,
    " / ",
    n_pairs
  ),
  paste(
    capture.output(
      print(
        dominant_transition[
          ,
          .(
            CancerType,
            PatientID,
            Transition,
            DominantSwitch,
            DominantFraction_PT,
            DominantFraction_HM
          )
        ]
      )
    ),
    collapse = "\n"
  ),
  "",
  "REWIRING-DIVERSITY / QC ASSOCIATIONS",
  paste(
    capture.output(
      print(
        rewiring_associations
      )
    ),
    collapse = "\n"
  ),
  "",
  "LEAVE-ONE-CANCER-OUT DIVERSITY ROBUSTNESS",
  paste0(
    "All LOCO median deltas remain negative: ",
    loco_all_negative
  ),
  paste(
    capture.output(
      print(
        loco_diversity
      )
    ),
    collapse = "\n"
  ),
  "",
  "LEAVE-ONE-PATIENT-OUT DIVERSITY ROBUSTNESS",
  paste0(
    "All LOPO median deltas remain negative: ",
    lopo_all_negative
  ),
  paste0(
    "LOPO runs with Wilcoxon P < 0.05: ",
    sum(
      lopo_diversity$WilcoxonP < 0.05,
      na.rm = TRUE
    ),
    " / ",
    nrow(
      lopo_diversity
    )
  ),
  paste0(
    "LOPO median-delta range: ",
    sprintf(
      "%.4f to %.4f",
      min(
        lopo_diversity$MedianDelta,
        na.rm = TRUE
      ),
      max(
        lopo_diversity$MedianDelta,
        na.rm = TRUE
      )
    )
  ),
  "",
  "PAIRED QC",
  paste0(
    "Paired patients with any low-recovery patient-status unit: ",
    sum(
      rewiring_summary$AnyLowRecoveryInPair %in% TRUE,
      na.rm = TRUE
    )
  ),
  "",
  "KEY OUTPUTS",
  file.path(
    OUT_DIR,
    "M2_5_paired_patient_SE_trajectories_long.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_5_paired_patient_deltaCLR_matrix.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_5_paired_patient_rewiring_magnitude.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_5_dominant_SE_transitions.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_5_LOCO_diversity_robustness.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_5_LOPO_diversity_robustness.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_5_rewiring_associations_exploratory.tsv"
  ),
  "",
  "DRAFT PLOTS",
  file.path(
    PLOT_DIR,
    "M2_5_paired_deltaCLR_trajectory_map_draft.png"
  ),
  file.path(
    PLOT_DIR,
    "M2_5_paired_rewiring_magnitude_draft.png"
  ),
  file.path(
    PLOT_DIR,
    "M2_5_dominant_SE_transition_draft.png"
  ),
  file.path(
    PLOT_DIR,
    "M2_5_rewiring_vs_diversity_draft.png"
  ),
  file.path(
    PLOT_DIR,
    "M2_5_LOCO_diversity_robustness_draft.png"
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
