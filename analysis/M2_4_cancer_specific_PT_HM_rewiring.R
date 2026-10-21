#!/usr/bin/env Rscript

# =============================================================================
# M2_4_cancer_specific_PT_HM_rewiring.R
#
# Project:
#   Pan-cancer spatial ecotype rewiring during metastatic progression
#
# Module:
#   M2.4  Cancer-specific PT -> HM spatial-ecotype rewiring
#         + formal testing of SE compositional diversity contraction
#
# PURPOSE
#   1) Quantify PT->HM change for each cancer and each SE using patient-level
#      CLR as the primary inferential scale.
#   2) Retain descriptive changes in raw SE fraction and occupancy.
#   3) Separate all-patient (unpaired) evidence from paired-patient evidence.
#   4) Formally test the newly observed reduction in SE compositional diversity.
#   5) Run a sensitivity analysis excluding low-recovery patient-status units.
#
# IMPORTANT
#   - M2.4 does NOT test host-organ convergence across cancers. That belongs M3.
#   - PNET/SINET (n=1 HM) are direction-only and are not used for cancer-level
#     significance claims.
#   - Main inference uses patient-level CLR generated in M2.1.
#   - Fraction and occupancy are descriptive/supportive, not primary p-value
#     endpoints.
#
# INPUTS
#   ./SE_metastasis/results/01_panCancer_LM/M2_SE_landscape/
#      M2_1_quantification/M2_1_patient_SE_master_long.tsv.gz
#      M2_1_quantification/M2_1_sample_SE_master_long.tsv.gz
#      M2_2_landscape/M2_2_patient_SE_diversity.tsv
#
# OUTPUT ROOT
#   ./SE_metastasis/results/01_panCancer_LM/M2_SE_landscape/M2_4_rewiring/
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
OUT_DIR <- file.path(M2_ROOT, "M2_4_rewiring")
PLOT_DIR <- file.path(M2_ROOT, "plots")
REPORT_DIR <- file.path(project_dir, "reports")

for (d in c(OUT_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

REPORT_FILE <- file.path(
  REPORT_DIR,
  "M2_4_cancer_specific_PT_HM_rewiring_report.txt"
)

METASTATIC_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

FINAL_SES <- paste0("SE", 1:9)

# Exploratory QC sensitivity threshold already introduced in M2.3.
LOW_RECOVERY_THRESHOLD <- 20L

# Bootstrap CIs are used for effect-size description, not for significance.
BOOT_R <- 2000L
BOOT_SEED <- 20260812L

STATUS_COLORS <- c(
  PT = "#4E79A7",
  HM = "#E15759"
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

safe_wilcox_unpaired <- function(hm, pt) {
  hm <- hm[is.finite(hm)]
  pt <- pt[is.finite(pt)]

  if (length(hm) < 2 || length(pt) < 2) {
    return(NA_real_)
  }

  out <- tryCatch(
    stats::wilcox.test(
      hm,
      pt,
      paired = FALSE,
      exact = FALSE,
      alternative = "two.sided"
    ),
    error = function(e) NULL
  )

  if (is.null(out)) NA_real_ else as.numeric(out$p.value)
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

rank_biserial_unpaired <- function(hm, pt) {
  hm <- hm[is.finite(hm)]
  pt <- pt[is.finite(pt)]

  n1 <- length(hm)
  n0 <- length(pt)

  if (n1 == 0 || n0 == 0) return(NA_real_)

  z <- c(hm, pt)
  r <- rank(z, ties.method = "average")
  r_hm <- sum(r[seq_len(n1)])

  U <- r_hm - n1 * (n1 + 1) / 2
  as.numeric(2 * U / (n1 * n0) - 1)
}

rank_biserial_paired <- function(delta) {
  delta <- delta[is.finite(delta) & delta != 0]
  if (length(delta) == 0) return(NA_real_)

  rr <- rank(abs(delta), ties.method = "average")
  w_pos <- sum(rr[delta > 0])
  w_neg <- sum(rr[delta < 0])

  as.numeric((w_pos - w_neg) / (w_pos + w_neg))
}

sign_test_p <- function(delta) {
  delta <- delta[is.finite(delta) & delta != 0]
  n <- length(delta)

  if (n == 0) return(NA_real_)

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

sign_direction_summary <- function(delta) {
  delta <- delta[is.finite(delta)]
  if (length(delta) == 0) {
    return(list(
      nPositive = 0L,
      nNegative = 0L,
      nZero = 0L,
      PositiveFractionNonzero = NA_real_
    ))
  }

  n_pos <- sum(delta > 0)
  n_neg <- sum(delta < 0)
  n_zero <- sum(delta == 0)
  n_nonzero <- n_pos + n_neg

  list(
    nPositive = as.integer(n_pos),
    nNegative = as.integer(n_neg),
    nZero = as.integer(n_zero),
    PositiveFractionNonzero = if (n_nonzero > 0) {
      as.numeric(n_pos / n_nonzero)
    } else {
      NA_real_
    }
  )
}

bootstrap_unpaired_median_diff <- function(hm, pt, R = 2000L) {
  hm <- hm[is.finite(hm)]
  pt <- pt[is.finite(pt)]

  if (length(hm) < 2 || length(pt) < 2) {
    return(c(
      estimate = safe_median(hm) - safe_median(pt),
      lo = NA_real_,
      hi = NA_real_
    ))
  }

  vals <- numeric(R)

  for (b in seq_len(R)) {
    hm_b <- sample(hm, length(hm), replace = TRUE)
    pt_b <- sample(pt, length(pt), replace = TRUE)
    vals[b] <- stats::median(hm_b) - stats::median(pt_b)
  }

  ci <- stats::quantile(
    vals,
    probs = c(0.025, 0.975),
    na.rm = TRUE,
    names = FALSE,
    type = 7
  )

  c(
    estimate = safe_median(hm) - safe_median(pt),
    lo = as.numeric(ci[1]),
    hi = as.numeric(ci[2])
  )
}

bootstrap_paired_median_delta <- function(delta, R = 2000L) {
  delta <- delta[is.finite(delta)]

  if (length(delta) < 2) {
    return(c(
      estimate = safe_median(delta),
      lo = NA_real_,
      hi = NA_real_
    ))
  }

  vals <- numeric(R)

  for (b in seq_len(R)) {
    vals[b] <- stats::median(
      sample(
        delta,
        length(delta),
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
    estimate = safe_median(delta),
    lo = as.numeric(ci[1]),
    hi = as.numeric(ci[2])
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

save_plot <- function(p, basename, width, height, dpi = 320) {
  ggsave(
    file.path(PLOT_DIR, paste0(basename, ".pdf")),
    p,
    width = width,
    height = height,
    bg = "white",
    useDingbats = FALSE
  )

  ggsave(
    file.path(PLOT_DIR, paste0(basename, ".png")),
    p,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
}

assign_evidence_tier <- function(nPT, nHM, nPaired) {
  if (nPT >= 3 && nHM >= 3) {
    return("Tier1_inferential")
  }

  if (nPT >= 2 && nHM >= 2) {
    return("Tier2_directional")
  }

  "Tier3_individual_only"
}


# -----------------------------------------------------------------------------
# 3. READ INPUTS
# -----------------------------------------------------------------------------

patient_se_file <- file.path(
  M21_DIR,
  "M2_1_patient_SE_master_long.tsv.gz"
)

sample_se_file <- file.path(
  M21_DIR,
  "M2_1_sample_SE_master_long.tsv.gz"
)

patient_div_file <- file.path(
  M22_DIR,
  "M2_2_patient_SE_diversity.tsv"
)

for (f in c(
  patient_se_file,
  sample_se_file,
  patient_div_file
)) {
  if (!file.exists(f)) {
    stop("Required input not found: ", f)
  }
}

msg("Reading M2.1/M2.2 patient-level inputs ...")

patient_se <- fread(
  patient_se_file,
  na.strings = c("NA", "")
)

sample_se <- fread(
  sample_se_file,
  na.strings = c("NA", "")
)

patient_div <- fread(
  patient_div_file,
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


# -----------------------------------------------------------------------------
# 4. BUILD PATIENT-STATUS QC FLAGS
# -----------------------------------------------------------------------------

msg("Building patient-status QC sensitivity flags ...")

sample_qc_unique <- unique(
  sample_se[
    ,
    .(
      CancerType,
      PatientID,
      DiseaseStatus,
      SampleID,
      nRecoveredSE
    )
  ]
)

patient_status_qc <- sample_qc_unique[
  ,
  .(
    nSamples = uniqueN(SampleID),
    MinSampleRecoveredSE = min(nRecoveredSE, na.rm = TRUE),
    TotalRecoveredSEAcrossSamples = sum(nRecoveredSE, na.rm = TRUE),
    AnyLowRecoverySample = any(
      nRecoveredSE < LOW_RECOVERY_THRESHOLD
    )
  ),
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus
  )
]

write_tsv(
  patient_status_qc,
  file.path(
    OUT_DIR,
    "M2_4_patient_status_QC_flags.tsv"
  )
)

patient_se <- merge(
  patient_se,
  patient_status_qc,
  by = c(
    "CancerType",
    "PatientID",
    "DiseaseStatus"
  ),
  all.x = TRUE,
  sort = FALSE
)

patient_div <- merge(
  patient_div,
  patient_status_qc,
  by = c(
    "CancerType",
    "PatientID",
    "DiseaseStatus"
  ),
  all.x = TRUE,
  sort = FALSE
)


# -----------------------------------------------------------------------------
# 5. BUILD PAIRED PATIENT DELTA TABLE
# -----------------------------------------------------------------------------

msg("Calculating paired PT-HM patient deltas ...")

paired_wide <- dcast(
  patient_se,
  CancerType + PatientID + SE ~ DiseaseStatus,
  value.var = c(
    "CLR",
    "Fraction_arithmetic",
    "Occupancy_arithmetic"
  )
)

required_pair_cols <- c(
  "CLR_PT",
  "CLR_HM",
  "Fraction_arithmetic_PT",
  "Fraction_arithmetic_HM",
  "Occupancy_arithmetic_PT",
  "Occupancy_arithmetic_HM"
)

for (nm in required_pair_cols) {
  if (!nm %in% names(paired_wide)) {
    paired_wide[, (nm) := NA_real_]
  }
}

paired_delta <- paired_wide[
  is.finite(CLR_PT) &
    is.finite(CLR_HM)
]

paired_delta[
  ,
  `:=`(
    DeltaCLR = CLR_HM - CLR_PT,
    DeltaFraction =
      Fraction_arithmetic_HM -
      Fraction_arithmetic_PT,
    DeltaOccupancy =
      Occupancy_arithmetic_HM -
      Occupancy_arithmetic_PT
  )
]

paired_delta[
  ,
  SEOrder := match(SE, FINAL_SES)
]

setorder(
  paired_delta,
  CancerType,
  PatientID,
  SEOrder
)

write_tsv(
  paired_delta,
  file.path(
    OUT_DIR,
    "M2_4_paired_patient_deltaSE.tsv"
  )
)


# -----------------------------------------------------------------------------
# 6. CANCER-SPECIFIC SE CONTRASTS — MAIN ANALYSIS
# -----------------------------------------------------------------------------

msg("Calculating cancer-specific PT-HM SE contrasts ...")

set.seed(BOOT_SEED)

contrast_list <- list()
counter <- 0L

for (cancer in METASTATIC_CANCERS) {

  for (se in FINAL_SES) {

    counter <- counter + 1L

    z <- patient_se[
      CancerType == cancer &
        SE == se
    ]

    pt_clr <- z[
      DiseaseStatus == "PT",
      CLR
    ]

    hm_clr <- z[
      DiseaseStatus == "HM",
      CLR
    ]

    pt_frac <- z[
      DiseaseStatus == "PT",
      Fraction_arithmetic
    ]

    hm_frac <- z[
      DiseaseStatus == "HM",
      Fraction_arithmetic
    ]

    pt_occ <- z[
      DiseaseStatus == "PT",
      Occupancy_arithmetic
    ]

    hm_occ <- z[
      DiseaseStatus == "HM",
      Occupancy_arithmetic
    ]

    paired_z <- paired_delta[
      CancerType == cancer &
        SE == se
    ]

    delta_clr <- paired_z$DeltaCLR
    delta_frac <- paired_z$DeltaFraction
    delta_occ <- paired_z$DeltaOccupancy

    nPT <- sum(is.finite(pt_clr))
    nHM <- sum(is.finite(hm_clr))
    nPaired <- sum(is.finite(delta_clr))

    boot_unpaired <- bootstrap_unpaired_median_diff(
      hm_clr,
      pt_clr,
      R = BOOT_R
    )

    boot_paired <- bootstrap_paired_median_delta(
      delta_clr,
      R = BOOT_R
    )

    sign_sum <- sign_direction_summary(
      delta_clr
    )

    contrast_list[[counter]] <- data.table(
      CancerType = cancer,
      SE = se,
      nPT = as.integer(nPT),
      nHM = as.integer(nHM),
      nPaired = as.integer(nPaired),

      PT_MeanCLR = safe_mean(pt_clr),
      HM_MeanCLR = safe_mean(hm_clr),
      PT_MedianCLR = safe_median(pt_clr),
      HM_MedianCLR = safe_median(hm_clr),

      DeltaCLR_Mean =
        safe_mean(hm_clr) -
        safe_mean(pt_clr),

      DeltaCLR_Median =
        safe_median(hm_clr) -
        safe_median(pt_clr),

      DeltaCLR_Median_CI_Low =
        as.numeric(boot_unpaired["lo"]),

      DeltaCLR_Median_CI_High =
        as.numeric(boot_unpaired["hi"]),

      WilcoxonP_CLR =
        safe_wilcox_unpaired(
          hm_clr,
          pt_clr
        ),

      RankBiserial_CLR =
        rank_biserial_unpaired(
          hm_clr,
          pt_clr
        ),

      PT_MeanFraction =
        safe_mean(pt_frac),

      HM_MeanFraction =
        safe_mean(hm_frac),

      DeltaFraction =
        safe_mean(hm_frac) -
        safe_mean(pt_frac),

      PT_MeanOccupancy =
        safe_mean(pt_occ),

      HM_MeanOccupancy =
        safe_mean(hm_occ),

      DeltaOccupancy =
        safe_mean(hm_occ) -
        safe_mean(pt_occ),

      Paired_MeanDeltaCLR =
        safe_mean(delta_clr),

      Paired_MedianDeltaCLR =
        safe_median(delta_clr),

      Paired_MedianDeltaCLR_CI_Low =
        as.numeric(boot_paired["lo"]),

      Paired_MedianDeltaCLR_CI_High =
        as.numeric(boot_paired["hi"]),

      Paired_WilcoxonP_CLR =
        safe_wilcox_delta(
          delta_clr
        ),

      Paired_RankBiserial_CLR =
        rank_biserial_paired(
          delta_clr
        ),

      Paired_SignTestP_CLR =
        sign_test_p(
          delta_clr
        ),

      Paired_nPositive =
        sign_sum$nPositive,

      Paired_nNegative =
        sign_sum$nNegative,

      Paired_nZero =
        sign_sum$nZero,

      Paired_PositiveFractionNonzero =
        sign_sum$PositiveFractionNonzero,

      Paired_MeanDeltaFraction =
        safe_mean(delta_frac),

      Paired_MeanDeltaOccupancy =
        safe_mean(delta_occ),

      EvidenceTier =
        assign_evidence_tier(
          nPT,
          nHM,
          nPaired
        )
    )
  }
}

contrast_main <- rbindlist(
  contrast_list,
  use.names = TRUE,
  fill = TRUE
)

# BH correction within each cancer across the 9 SEs.
contrast_main[
  ,
  WilcoxonFDR_CLR :=
    p.adjust(
      WilcoxonP_CLR,
      method = "BH"
    ),
  by = CancerType
]

contrast_main[
  ,
  Paired_WilcoxonFDR_CLR :=
    p.adjust(
      Paired_WilcoxonP_CLR,
      method = "BH"
    ),
  by = CancerType
]

contrast_main[
  ,
  SEOrder := match(
    SE,
    FINAL_SES
  )
]

contrast_main[
  ,
  CancerOrder := match(
    CancerType,
    METASTATIC_CANCERS
  )
]

setorder(
  contrast_main,
  CancerOrder,
  SEOrder
)

write_tsv(
  contrast_main,
  file.path(
    OUT_DIR,
    "M2_4_cancer_SE_contrasts_main.tsv"
  )
)


# -----------------------------------------------------------------------------
# 7. SENSITIVITY ANALYSIS — EXCLUDE LOW-RECOVERY PATIENT-STATUS UNITS
# -----------------------------------------------------------------------------

msg("Running low-recovery sensitivity analysis ...")

patient_se_sens <- patient_se[
  AnyLowRecoverySample == FALSE
]

sens_list <- list()
counter <- 0L

for (cancer in METASTATIC_CANCERS) {

  for (se in FINAL_SES) {

    counter <- counter + 1L

    z <- patient_se_sens[
      CancerType == cancer &
        SE == se
    ]

    pt <- z[
      DiseaseStatus == "PT",
      CLR
    ]

    hm <- z[
      DiseaseStatus == "HM",
      CLR
    ]

    nPT <- sum(is.finite(pt))
    nHM <- sum(is.finite(hm))

    sens_list[[counter]] <- data.table(
      CancerType = cancer,
      SE = se,
      nPT_sensitivity = as.integer(nPT),
      nHM_sensitivity = as.integer(nHM),
      DeltaCLR_Median_sensitivity =
        safe_median(hm) -
        safe_median(pt),
      DeltaCLR_Mean_sensitivity =
        safe_mean(hm) -
        safe_mean(pt),
      WilcoxonP_CLR_sensitivity =
        safe_wilcox_unpaired(
          hm,
          pt
        ),
      RankBiserial_CLR_sensitivity =
        rank_biserial_unpaired(
          hm,
          pt
        )
    )
  }
}

contrast_sensitivity <- rbindlist(
  sens_list,
  use.names = TRUE
)

contrast_sensitivity[
  ,
  WilcoxonFDR_CLR_sensitivity :=
    p.adjust(
      WilcoxonP_CLR_sensitivity,
      method = "BH"
    ),
  by = CancerType
]

write_tsv(
  contrast_sensitivity,
  file.path(
    OUT_DIR,
    "M2_4_cancer_SE_contrasts_lowRecoverySensitivity.tsv"
  )
)

contrast_compare <- merge(
  contrast_main[
    ,
    .(
      CancerType,
      SE,
      nPT,
      nHM,
      DeltaCLR_Median_main =
        DeltaCLR_Median,
      DeltaCLR_Mean_main =
        DeltaCLR_Mean,
      WilcoxonP_CLR_main =
        WilcoxonP_CLR,
      WilcoxonFDR_CLR_main =
        WilcoxonFDR_CLR
    )
  ],
  contrast_sensitivity,
  by = c(
    "CancerType",
    "SE"
  ),
  all = TRUE,
  sort = FALSE
)

contrast_compare[
  ,
  DirectionStable :=
    sign(
      DeltaCLR_Median_main
    ) ==
    sign(
      DeltaCLR_Median_sensitivity
    )
]

write_tsv(
  contrast_compare,
  file.path(
    OUT_DIR,
    "M2_4_lowRecovery_sensitivity_comparison.tsv"
  )
)


# -----------------------------------------------------------------------------
# 8. CROSS-CANCER DIRECTION SUMMARY
# Descriptive only — not the M3 convergence test.
# -----------------------------------------------------------------------------

msg("Summarizing cross-cancer direction consistency ...")

cross_cancer_direction <- contrast_main[
  ,
  .(
    nCancers = .N,
    nIncrease = sum(
      DeltaCLR_Median > 0,
      na.rm = TRUE
    ),
    nDecrease = sum(
      DeltaCLR_Median < 0,
      na.rm = TRUE
    ),
    nZero = sum(
      DeltaCLR_Median == 0,
      na.rm = TRUE
    ),
    IncreaseFraction = mean(
      DeltaCLR_Median > 0,
      na.rm = TRUE
    ),
    MedianCancerDeltaCLR =
      safe_median(
        DeltaCLR_Median
      ),
    MeanCancerDeltaCLR =
      safe_mean(
        DeltaCLR_Mean
      ),
    MedianDeltaFraction =
      safe_median(
        DeltaFraction
      )
  ),
  by = SE
]

cross_cancer_direction[
  ,
  DirectionSignP := {

    x <- contrast_main[
      SE == .BY$SE,
      DeltaCLR_Median
    ]

    sign_test_p(x)
  },
  by = SE
]

cross_cancer_direction[
  ,
  DirectionSignFDR :=
    p.adjust(
      DirectionSignP,
      method = "BH"
    )
]

cross_cancer_direction[
  ,
  SEOrder := match(SE, FINAL_SES)
]

setorder(
  cross_cancer_direction,
  SEOrder
)

write_tsv(
  cross_cancer_direction,
  file.path(
    OUT_DIR,
    "M2_4_crossCancer_SE_direction_summary_descriptive.tsv"
  )
)


# -----------------------------------------------------------------------------
# 9. DIVERSITY — CANCER-SPECIFIC AND PAIRED GLOBAL
# -----------------------------------------------------------------------------

msg("Testing SE compositional diversity contraction ...")

# Cancer-specific all-patient comparisons.
div_list <- list()

for (i in seq_along(METASTATIC_CANCERS)) {

  cancer <- METASTATIC_CANCERS[i]

  z <- patient_div[
    CancerType == cancer
  ]

  pt <- z[
    DiseaseStatus == "PT",
    ShannonNormalized
  ]

  hm <- z[
    DiseaseStatus == "HM",
    ShannonNormalized
  ]

  # Paired diversity.
  zw <- dcast(
    z[
      ,
      .(
        CancerType,
        PatientID,
        DiseaseStatus,
        ShannonNormalized
      )
    ],
    CancerType + PatientID ~ DiseaseStatus,
    value.var = "ShannonNormalized"
  )

  if (!"PT" %in% names(zw)) zw[, PT := NA_real_]
  if (!"HM" %in% names(zw)) zw[, HM := NA_real_]

  zw <- zw[
    is.finite(PT) &
      is.finite(HM)
  ]

  delta <- zw$HM - zw$PT

  sign_sum <- sign_direction_summary(delta)

  div_list[[i]] <- data.table(
    CancerType = cancer,
    nPT = sum(is.finite(pt)),
    nHM = sum(is.finite(hm)),
    nPaired = length(delta),

    PT_MeanShannon =
      safe_mean(pt),

    HM_MeanShannon =
      safe_mean(hm),

    DeltaShannon_Mean =
      safe_mean(hm) -
      safe_mean(pt),

    DeltaShannon_Median =
      safe_median(hm) -
      safe_median(pt),

    WilcoxonP_Shannon =
      safe_wilcox_unpaired(
        hm,
        pt
      ),

    RankBiserial_Shannon =
      rank_biserial_unpaired(
        hm,
        pt
      ),

    Paired_MeanDeltaShannon =
      safe_mean(delta),

    Paired_MedianDeltaShannon =
      safe_median(delta),

    Paired_WilcoxonP_Shannon =
      safe_wilcox_delta(
        delta
      ),

    Paired_RankBiserial_Shannon =
      rank_biserial_paired(
        delta
      ),

    Paired_SignTestP_Shannon =
      sign_test_p(
        delta
      ),

    Paired_nPositive =
      sign_sum$nPositive,

    Paired_nNegative =
      sign_sum$nNegative,

    EvidenceTier =
      assign_evidence_tier(
        sum(is.finite(pt)),
        sum(is.finite(hm)),
        length(delta)
      )
  )
}

div_cancer <- rbindlist(
  div_list,
  use.names = TRUE,
  fill = TRUE
)

div_cancer[
  ,
  WilcoxonFDR_Shannon :=
    p.adjust(
      WilcoxonP_Shannon,
      method = "BH"
    )
]

write_tsv(
  div_cancer,
  file.path(
    OUT_DIR,
    "M2_4_cancer_diversity_contrasts.tsv"
  )
)

# All 12 paired PT-HM patients pooled for the global diversity contraction test.
div_paired_all <- dcast(
  patient_div[
    ,
    .(
      CancerType,
      PatientID,
      DiseaseStatus,
      ShannonNormalized
    )
  ],
  CancerType + PatientID ~ DiseaseStatus,
  value.var = "ShannonNormalized"
)

if (!"PT" %in% names(div_paired_all)) {
  div_paired_all[, PT := NA_real_]
}

if (!"HM" %in% names(div_paired_all)) {
  div_paired_all[, HM := NA_real_]
}

div_paired_all <- div_paired_all[
  is.finite(PT) &
    is.finite(HM)
]

div_paired_all[
  ,
  DeltaShannon := HM - PT
]

boot_div <- bootstrap_paired_median_delta(
  div_paired_all$DeltaShannon,
  R = BOOT_R
)

div_sign <- sign_direction_summary(
  div_paired_all$DeltaShannon
)

div_global <- data.table(
  nPairedPatients = nrow(div_paired_all),

  MeanPT =
    safe_mean(
      div_paired_all$PT
    ),

  MeanHM =
    safe_mean(
      div_paired_all$HM
    ),

  MeanDelta =
    safe_mean(
      div_paired_all$DeltaShannon
    ),

  MedianDelta =
    safe_median(
      div_paired_all$DeltaShannon
    ),

  MedianDelta_CI_Low =
    as.numeric(
      boot_div["lo"]
    ),

  MedianDelta_CI_High =
    as.numeric(
      boot_div["hi"]
    ),

  PairedWilcoxonP =
    safe_wilcox_delta(
      div_paired_all$DeltaShannon
    ),

  PairedRankBiserial =
    rank_biserial_paired(
      div_paired_all$DeltaShannon
    ),

  SignTestP =
    sign_test_p(
      div_paired_all$DeltaShannon
    ),

  nDecrease = as.integer(
    sum(
      div_paired_all$DeltaShannon < 0
    )
  ),

  nIncrease = as.integer(
    sum(
      div_paired_all$DeltaShannon > 0
    )
  ),

  nZero = as.integer(
    sum(
      div_paired_all$DeltaShannon == 0
    )
  )
)

write_tsv(
  div_paired_all,
  file.path(
    OUT_DIR,
    "M2_4_paired_patient_deltaShannon.tsv"
  )
)

write_tsv(
  div_global,
  file.path(
    OUT_DIR,
    "M2_4_global_paired_diversity_test.tsv"
  )
)


# -----------------------------------------------------------------------------
# 10. DIVERSITY LOW-RECOVERY SENSITIVITY
# -----------------------------------------------------------------------------

msg("Running diversity low-recovery sensitivity analysis ...")

patient_div_sens <- patient_div[
  AnyLowRecoverySample == FALSE
]

div_paired_sens <- dcast(
  patient_div_sens[
    ,
    .(
      CancerType,
      PatientID,
      DiseaseStatus,
      ShannonNormalized
    )
  ],
  CancerType + PatientID ~ DiseaseStatus,
  value.var = "ShannonNormalized"
)

if (!"PT" %in% names(div_paired_sens)) {
  div_paired_sens[, PT := NA_real_]
}

if (!"HM" %in% names(div_paired_sens)) {
  div_paired_sens[, HM := NA_real_]
}

div_paired_sens <- div_paired_sens[
  is.finite(PT) &
    is.finite(HM)
]

div_paired_sens[
  ,
  DeltaShannon := HM - PT
]

div_global_sensitivity <- data.table(
  nPairedPatients = nrow(div_paired_sens),
  MeanDelta =
    safe_mean(
      div_paired_sens$DeltaShannon
    ),
  MedianDelta =
    safe_median(
      div_paired_sens$DeltaShannon
    ),
  PairedWilcoxonP =
    safe_wilcox_delta(
      div_paired_sens$DeltaShannon
    ),
  SignTestP =
    sign_test_p(
      div_paired_sens$DeltaShannon
    ),
  nDecrease =
    sum(
      div_paired_sens$DeltaShannon < 0
    ),
  nIncrease =
    sum(
      div_paired_sens$DeltaShannon > 0
    )
)

write_tsv(
  div_global_sensitivity,
  file.path(
    OUT_DIR,
    "M2_4_global_paired_diversity_lowRecoverySensitivity.tsv"
  )
)


# =============================================================================
# 11. DRAFT PLOTS
# =============================================================================


# -----------------------------------------------------------------------------
# 11A. Cancer x SE effect bubble map
# -----------------------------------------------------------------------------

msg("Creating M2.4 SE rewiring bubble map ...")

bubble_dt <- copy(
  contrast_main
)

bubble_dt[
  ,
  CancerType := factor(
    CancerType,
    levels = rev(
      METASTATIC_CANCERS
    )
  )
]

bubble_dt[
  ,
  SE := factor(
    SE,
    levels = FINAL_SES
  )
]

bubble_dt[
  ,
  PlotSize :=
    pmin(
      abs(
        DeltaCLR_Median
      ),
      stats::quantile(
        abs(
          DeltaCLR_Median
        ),
        0.95,
        na.rm = TRUE
      )
    )
]

bubble_dt[
  ,
  TierShape := factor(
    EvidenceTier,
    levels = c(
      "Tier1_inferential",
      "Tier2_directional",
      "Tier3_individual_only"
    )
  )
]

p_bubble <- ggplot(
  bubble_dt,
  aes(
    x = SE,
    y = CancerType
  )
) +
  geom_point(
    aes(
      size = PlotSize,
      fill = DeltaCLR_Median,
      shape = TierShape
    ),
    color = "#333333",
    stroke = 0.45,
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
    range = c(1.8, 8.5),
    name = expression(
      "|" * Delta * "CLR|"
    )
  ) +
  scale_shape_manual(
    values = c(
      "Tier1_inferential" = 21,
      "Tier2_directional" = 24,
      "Tier3_individual_only" = 22
    ),
    labels = c(
      "Tier 1",
      "Tier 2",
      "Tier 3"
    ),
    name = "Evidence tier"
  ) +
  theme_bw(
    base_size = 11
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
    title = "M2.4 draft: cancer-specific PT-to-HM SE rewiring",
    subtitle = "Patient-level CLR contrasts; color shows direction, size shows effect magnitude."
  )

save_plot(
  p_bubble,
  "M2_4_cancer_SE_rewiring_bubble_draft",
  width = 9.2,
  height = 5.9
)


# -----------------------------------------------------------------------------
# 11B. Paired diversity slope plot
# -----------------------------------------------------------------------------

msg("Creating paired SE diversity slope plot ...")

div_long <- melt(
  div_paired_all,
  id.vars = c(
    "CancerType",
    "PatientID"
  ),
  measure.vars = c(
    "PT",
    "HM"
  ),
  variable.name = "DiseaseStatus",
  value.name = "ShannonNormalized"
)

div_long[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = c(
      "PT",
      "HM"
    )
  )
]

p_div_pair <- ggplot(
  div_long,
  aes(
    x = DiseaseStatus,
    y = ShannonNormalized,
    group = interaction(
      CancerType,
      PatientID
    )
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
    alpha = 0.9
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
    title = "M2.4 draft: paired PT-to-HM SE diversity change",
    subtitle = paste0(
      nrow(div_paired_all),
      " paired patients; normalized Shannon diversity."
    ),
    x = NULL,
    y = "Normalized Shannon diversity"
  )

save_plot(
  p_div_pair,
  "M2_4_paired_SE_diversity_slope_draft",
  width = 5.4,
  height = 6.1
)


# -----------------------------------------------------------------------------
# 11C. Cross-cancer SE directional summary
# -----------------------------------------------------------------------------

msg("Creating cross-cancer directional summary plot ...")

direction_plot <- copy(
  cross_cancer_direction
)

direction_plot[
  ,
  SE := factor(
    SE,
    levels = FINAL_SES
  )
]

p_direction <- ggplot(
  direction_plot,
  aes(
    x = SE,
    y = MedianCancerDeltaCLR
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    color = "#999999"
  ) +
  geom_col(
    aes(
      fill = IncreaseFraction
    ),
    width = 0.72,
    color = "#444444",
    linewidth = 0.25
  ) +
  scale_fill_gradient(
    low = "#4E79A7",
    high = "#E15759",
    limits = c(0, 1),
    labels = percent_format(
      accuracy = 1
    ),
    name = "Cancer types\nwith increase"
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      face = "bold"
    ),
    plot.title = element_text(
      face = "bold"
    )
  ) +
  labs(
    title = "M2.4 draft: direction consistency across cancer types",
    subtitle = "Descriptive only; formal host-organ convergence testing is reserved for M3.",
    x = NULL,
    y = "Median cancer-level \u0394CLR"
  )

save_plot(
  p_direction,
  "M2_4_crossCancer_SE_direction_draft",
  width = 7.8,
  height = 5.2
)


# =============================================================================
# 12. REPORT
# =============================================================================

msg("Writing M2.4 report ...")

tier_summary <- unique(
  contrast_main[
    ,
    .(
      CancerType,
      nPT,
      nHM,
      nPaired,
      EvidenceTier
    )
  ]
)

top_increase <- contrast_main[
  order(
    -DeltaCLR_Median
  )
][
  1:min(
    10,
    .N
  ),
  .(
    CancerType,
    SE,
    DeltaCLR_Median,
    DeltaFraction,
    nPT,
    nHM,
    EvidenceTier
  )
]

top_decrease <- contrast_main[
  order(
    DeltaCLR_Median
  )
][
  1:min(
    10,
    .N
  ),
  .(
    CancerType,
    SE,
    DeltaCLR_Median,
    DeltaFraction,
    nPT,
    nHM,
    EvidenceTier
  )
]

report_lines <- c(
  "M2.4 CANCER-SPECIFIC PT-HM SE REWIRING REPORT",
  paste0(
    "Generated: ",
    format(
      Sys.time(),
      "%Y-%m-%d %H:%M:%S"
    )
  ),
  "",
  "SCOPE",
  "Primary inferential scale: patient-level CLR.",
  "Fraction and occupancy are supportive/descriptive.",
  "No host-organ convergence test is performed here; that belongs M3.",
  "",
  "EVIDENCE TIERS",
  "Tier1_inferential: nPT >= 3 and nHM >= 3",
  "Tier2_directional: nPT >= 2 and nHM >= 2",
  "Tier3_individual_only: one group has <2 patients",
  paste(
    capture.output(
      print(
        tier_summary
      )
    ),
    collapse = "\n"
  ),
  "",
  "LOW-RECOVERY SENSITIVITY",
  paste0(
    "Patient-status flag: any sample with nRecoveredSE < ",
    LOW_RECOVERY_THRESHOLD
  ),
  paste0(
    "Flagged core patient-status units: ",
    nrow(
      patient_status_qc[
        CancerType %in% METASTATIC_CANCERS &
          AnyLowRecoverySample == TRUE
      ]
    )
  ),
  paste(
    capture.output(
      print(
        patient_status_qc[
          CancerType %in% METASTATIC_CANCERS &
            AnyLowRecoverySample == TRUE
        ]
      )
    ),
    collapse = "\n"
  ),
  "",
  "GLOBAL PAIRED DIVERSITY",
  paste(
    capture.output(
      print(
        div_global
      )
    ),
    collapse = "\n"
  ),
  "",
  "GLOBAL PAIRED DIVERSITY SENSITIVITY",
  paste(
    capture.output(
      print(
        div_global_sensitivity
      )
    ),
    collapse = "\n"
  ),
  "",
  "CROSS-CANCER SE DIRECTION SUMMARY",
  paste(
    capture.output(
      print(
        cross_cancer_direction
      )
    ),
    collapse = "\n"
  ),
  "",
  "TOP DESCRIPTIVE SE INCREASES",
  paste(
    capture.output(
      print(
        top_increase
      )
    ),
    collapse = "\n"
  ),
  "",
  "TOP DESCRIPTIVE SE DECREASES",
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
    "M2_4_cancer_SE_contrasts_main.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_4_paired_patient_deltaSE.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_4_cancer_diversity_contrasts.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_4_global_paired_diversity_test.tsv"
  ),
  file.path(
    OUT_DIR,
    "M2_4_lowRecovery_sensitivity_comparison.tsv"
  ),
  "",
  "DRAFT PLOTS",
  file.path(
    PLOT_DIR,
    "M2_4_cancer_SE_rewiring_bubble_draft.png"
  ),
  file.path(
    PLOT_DIR,
    "M2_4_paired_SE_diversity_slope_draft.png"
  ),
  file.path(
    PLOT_DIR,
    "M2_4_crossCancer_SE_direction_draft.png"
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
