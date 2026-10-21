# ============================================================
# M3.4 — Cancer-of-origin structure in PT versus HM
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
#
# Biological question
# -------------------
# M3.2/M3.3 showed that different cancer types are, on average,
# farther apart in HM than in PT, and this persists after balancing
# PT/HM patient numbers.
#
# M3.4 asks whether that larger cross-cancer separation reflects:
#
#   A) organized cancer-of-origin structure
#      - patients from the same cancer type remain relatively coherent
#      - CancerType explains a substantial fraction of SE-composition variance
#
# or
#
#   B) nonspecific increase in HM heterogeneity/noise
#      - within-cancer dispersion also increases strongly
#      - the larger between-cancer distances are not accompanied by
#        a clear cancer-of-origin structure
#
# Analysis principles
# -------------------
# - Full-8 framework only.
# - Frozen patient-level SE1-SE9 CLR coordinates from M3.1.
# - Patient is the biological unit.
# - PT/HM patient numbers are balanced within each cancer type using
#   the same rule as M3.3:
#       nBalanced = min(nPT, nHM)
# - Repeated downsampling: 10,000 iterations.
# - CancerType variance explained is calculated directly in CLR space:
#       R2 = between-cancer SS / total SS
#   This is the Euclidean/CLR analogue of PERMANOVA R2, but here no
#   permutation P value is calculated.
# - Within-cancer dispersion is mean patient distance to the
#   cancer/status CLR centroid.
# - PNET and SINET each have n=1 per status, so within-cancer dispersion
#   is not estimable for those cancers; they remain in Full-8 R2 analysis.
# - No new score/index is created.
# - No Core-6, shared-dataset sensitivity, or formal null testing here.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------
# 0. Paths and constants
# ------------------------------------------------------------

PROJECT_DIR <- "./SE_metastasis"

M3_1_DIR <- file.path(
  PROJECT_DIR,
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_1_input"
)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_4_cancer_origin_structure"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PATIENT_FILE <- file.path(M3_1_DIR, "M3_1_patient_full8_CLR.tsv")

FULL8 <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET")
EVALUABLE_DISPERSION <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC")
SE_COLS <- paste0("SE", 1:9)

N_ITER <- 10000L
SEED <- 20260813L

# ------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------

assert_true <- function(x, msg) {
  if (!isTRUE(x)) stop(msg, call. = FALSE)
}

as_clr_matrix <- function(dt) {
  x <- as.matrix(dt[, ..SE_COLS])
  storage.mode(x) <- "double"
  x
}

calc_origin_r2 <- function(dt) {
  # Multivariate variance explained by CancerType in Euclidean CLR space.
  x <- as_clr_matrix(dt)
  g <- as.character(dt$CancerType)

  grand <- colMeans(x)
  tss <- sum(rowSums((x - matrix(
    grand,
    nrow = nrow(x),
    ncol = ncol(x),
    byrow = TRUE
  ))^2))

  wss <- 0

  for (ca in unique(g)) {
    idx <- which(g == ca)
    xc <- x[idx, , drop = FALSE]
    ctr <- colMeans(xc)

    wss <- wss + sum(rowSums((xc - matrix(
      ctr,
      nrow = nrow(xc),
      ncol = ncol(xc),
      byrow = TRUE
    ))^2))
  }

  bss <- tss - wss

  if (tss <= 0) {
    return(list(R2 = NA_real_, TSS = tss, WSS = wss, BSS = bss))
  }

  list(
    R2 = bss / tss,
    TSS = tss,
    WSS = wss,
    BSS = bss
  )
}

calc_within_dispersion <- function(dt) {
  # Mean Euclidean distance in CLR space from each patient to
  # its CancerType-specific centroid.
  out <- rbindlist(lapply(unique(as.character(dt$CancerType)), function(ca) {
    xdt <- dt[as.character(CancerType) == ca]
    n <- nrow(xdt)

    if (n < 2L) {
      return(data.table(
        CancerType = ca,
        nPatients = n,
        MeanDistanceToCentroid = NA_real_,
        MedianDistanceToCentroid = NA_real_
      ))
    }

    x <- as_clr_matrix(xdt)
    ctr <- colMeans(x)
    d <- sqrt(rowSums((x - matrix(
      ctr,
      nrow = nrow(x),
      ncol = ncol(x),
      byrow = TRUE
    ))^2))

    data.table(
      CancerType = ca,
      nPatients = n,
      MeanDistanceToCentroid = mean(d),
      MedianDistanceToCentroid = median(d)
    )
  }))

  out[, CancerOrder := match(CancerType, FULL8)]
  setorder(out, CancerOrder)
  out[, CancerOrder := NULL]
  out
}

# ------------------------------------------------------------
# 2. Read frozen Full-8 patient CLR
# ------------------------------------------------------------

cat("Reading frozen Full-8 patient-level CLR input ...\n")

assert_true(file.exists(PATIENT_FILE), paste("Missing:", PATIENT_FILE))

patient <- fread(PATIENT_FILE)

required_cols <- c("CancerType", "PatientID", "DiseaseStatus", SE_COLS)
missing_cols <- setdiff(required_cols, names(patient))

assert_true(
  length(missing_cols) == 0L,
  paste("Missing required columns:", paste(missing_cols, collapse = ", "))
)

patient <- patient[
  CancerType %in% FULL8 &
    DiseaseStatus %in% c("PT", "HM")
]

assert_true(nrow(patient) == 59L, "Expected 59 Full-8 patient-status units.")

clr_all <- as_clr_matrix(patient)

assert_true(!anyNA(clr_all), "Patient CLR contains NA values.")
assert_true(
  max(abs(rowSums(clr_all))) < 1e-10,
  "CLR rows do not sum approximately to zero."
)

key_check <- patient[, .N, by = .(CancerType, PatientID, DiseaseStatus)]
assert_true(
  all(key_check$N == 1L),
  "Duplicate CancerType + PatientID + DiseaseStatus rows detected."
)

# ------------------------------------------------------------
# 3. Balance design
# ------------------------------------------------------------

cat("Freezing Full-8 within-cancer balancing design ...\n")

balance_design <- patient[, .(
  nPatients = uniqueN(PatientID)
), by = .(CancerType, DiseaseStatus)]

balance_wide <- dcast(
  balance_design,
  CancerType ~ DiseaseStatus,
  value.var = "nPatients",
  fill = 0
)

setnames(balance_wide, c("PT", "HM"), c("nPT", "nHM"))

balance_wide[, nBalanced := pmin(nPT, nHM)]
balance_wide[, CancerOrder := match(CancerType, FULL8)]
setorder(balance_wide, CancerOrder)
balance_wide[, CancerOrder := NULL]

assert_true(
  identical(balance_wide$CancerType, FULL8),
  "Cancer order mismatch in balance design."
)

fwrite(
  balance_wide,
  file.path(OUT_DIR, "M3_4_patient_balance_design.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 4. Original unbalanced descriptive reference
# ------------------------------------------------------------

cat("Calculating original unbalanced PT/HM origin structure ...\n")

orig_pt <- patient[DiseaseStatus == "PT"]
orig_hm <- patient[DiseaseStatus == "HM"]

orig_r2_pt <- calc_origin_r2(orig_pt)
orig_r2_hm <- calc_origin_r2(orig_hm)

orig_disp_pt <- calc_within_dispersion(orig_pt)
orig_disp_hm <- calc_within_dispersion(orig_hm)

orig_disp_merge <- merge(
  orig_disp_pt[, .(
    CancerType,
    nPT = nPatients,
    MeanDispersion_PT = MeanDistanceToCentroid
  )],
  orig_disp_hm[, .(
    CancerType,
    nHM = nPatients,
    MeanDispersion_HM = MeanDistanceToCentroid
  )],
  by = "CancerType",
  all = TRUE
)

orig_disp_merge[
  ,
  DeltaDispersion_HM_minus_PT := MeanDispersion_HM - MeanDispersion_PT
]

orig_reference <- data.table(
  R2_PT = orig_r2_pt$R2,
  R2_HM = orig_r2_hm$R2,
  DeltaR2_HM_minus_PT = orig_r2_hm$R2 - orig_r2_pt$R2,
  TSS_PT = orig_r2_pt$TSS,
  TSS_HM = orig_r2_hm$TSS,
  WSS_PT = orig_r2_pt$WSS,
  WSS_HM = orig_r2_hm$WSS
)

fwrite(
  orig_reference,
  file.path(OUT_DIR, "M3_4_original_unbalanced_origin_R2.tsv"),
  sep = "\t"
)

fwrite(
  orig_disp_merge,
  file.path(OUT_DIR, "M3_4_original_unbalanced_within_cancer_dispersion.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 5. Pre-split data for balancing
# ------------------------------------------------------------

split_dt <- list()

for (ca in FULL8) {
  split_dt[[ca]] <- list(
    PT = patient[CancerType == ca & DiseaseStatus == "PT"],
    HM = patient[CancerType == ca & DiseaseStatus == "HM"]
  )
}

# ------------------------------------------------------------
# 6. Repeated balanced analysis
# ------------------------------------------------------------

cat(
  "Running ", format(N_ITER, big.mark = ","),
  " patient-balanced iterations ...\n",
  sep = ""
)

set.seed(SEED)

iter_summary <- vector("list", N_ITER)
dispersion_iter <- vector("list", N_ITER)

for (iter in seq_len(N_ITER)) {

  pt_list <- vector("list", length(FULL8))
  hm_list <- vector("list", length(FULL8))

  for (k in seq_along(FULL8)) {
    ca <- FULL8[k]
    n_bal <- balance_wide[CancerType == ca, nBalanced]

    pt_dt <- split_dt[[ca]]$PT
    hm_dt <- split_dt[[ca]]$HM

    if (nrow(pt_dt) > n_bal) {
      idx <- sample.int(nrow(pt_dt), size = n_bal, replace = FALSE)
      pt_use <- pt_dt[idx]
    } else {
      pt_use <- copy(pt_dt)
    }

    if (nrow(hm_dt) > n_bal) {
      idx <- sample.int(nrow(hm_dt), size = n_bal, replace = FALSE)
      hm_use <- hm_dt[idx]
    } else {
      hm_use <- copy(hm_dt)
    }

    pt_list[[k]] <- pt_use
    hm_list[[k]] <- hm_use
  }

  pt_bal <- rbindlist(pt_list, use.names = TRUE, fill = TRUE)
  hm_bal <- rbindlist(hm_list, use.names = TRUE, fill = TRUE)

  # Cancer-of-origin variance explained.
  r2_pt <- calc_origin_r2(pt_bal)
  r2_hm <- calc_origin_r2(hm_bal)

  # Within-cancer dispersion.
  disp_pt <- calc_within_dispersion(pt_bal)
  disp_hm <- calc_within_dispersion(hm_bal)

  disp <- merge(
    disp_pt[, .(
      CancerType,
      nPT = nPatients,
      Dispersion_PT = MeanDistanceToCentroid
    )],
    disp_hm[, .(
      CancerType,
      nHM = nPatients,
      Dispersion_HM = MeanDistanceToCentroid
    )],
    by = "CancerType",
    all = TRUE
  )

  disp[, DeltaDispersion_HM_minus_PT := Dispersion_HM - Dispersion_PT]
  disp[, Iteration := iter]

  # Equal-cancer average across the six cancers where dispersion is estimable
  # in both PT and HM after balancing.
  disp_eval <- disp[
    CancerType %in% EVALUABLE_DISPERSION &
      is.finite(Dispersion_PT) &
      is.finite(Dispersion_HM)
  ]

  assert_true(
    nrow(disp_eval) == length(EVALUABLE_DISPERSION),
    "Expected six cancers with estimable within-cancer dispersion."
  )

  mean_disp_pt <- mean(disp_eval$Dispersion_PT)
  mean_disp_hm <- mean(disp_eval$Dispersion_HM)

  iter_summary[[iter]] <- data.table(
    Iteration = iter,
    R2_PT = r2_pt$R2,
    R2_HM = r2_hm$R2,
    DeltaR2_HM_minus_PT = r2_hm$R2 - r2_pt$R2,

    TSS_PT = r2_pt$TSS,
    TSS_HM = r2_hm$TSS,
    WSS_PT = r2_pt$WSS,
    WSS_HM = r2_hm$WSS,

    MeanWithinCancerDispersion_PT = mean_disp_pt,
    MeanWithinCancerDispersion_HM = mean_disp_hm,
    DeltaMeanWithinCancerDispersion_HM_minus_PT = mean_disp_hm - mean_disp_pt
  )

  dispersion_iter[[iter]] <- disp

  if (iter %% 1000L == 0L) {
    cat("  completed ", iter, " / ", N_ITER, "\n", sep = "")
  }
}

iter_summary <- rbindlist(iter_summary)
dispersion_iter <- rbindlist(dispersion_iter)

fwrite(
  iter_summary,
  file.path(OUT_DIR, "M3_4_balanced_iteration_summary.tsv.gz"),
  sep = "\t"
)

fwrite(
  dispersion_iter,
  file.path(OUT_DIR, "M3_4_balanced_within_cancer_dispersion_iterations.tsv.gz"),
  sep = "\t"
)

# ------------------------------------------------------------
# 7. Summaries
# ------------------------------------------------------------

cat("Summarizing M3.4 results ...\n")

summary_overall <- data.table(
  Metric = c(
    "R2_PT",
    "R2_HM",
    "DeltaR2_HM_minus_PT",
    "MeanWithinCancerDispersion_PT",
    "MeanWithinCancerDispersion_HM",
    "DeltaMeanWithinCancerDispersion_HM_minus_PT"
  ),
  Median = c(
    median(iter_summary$R2_PT),
    median(iter_summary$R2_HM),
    median(iter_summary$DeltaR2_HM_minus_PT),
    median(iter_summary$MeanWithinCancerDispersion_PT),
    median(iter_summary$MeanWithinCancerDispersion_HM),
    median(iter_summary$DeltaMeanWithinCancerDispersion_HM_minus_PT)
  ),
  Q025 = c(
    quantile(iter_summary$R2_PT, 0.025),
    quantile(iter_summary$R2_HM, 0.025),
    quantile(iter_summary$DeltaR2_HM_minus_PT, 0.025),
    quantile(iter_summary$MeanWithinCancerDispersion_PT, 0.025),
    quantile(iter_summary$MeanWithinCancerDispersion_HM, 0.025),
    quantile(iter_summary$DeltaMeanWithinCancerDispersion_HM_minus_PT, 0.025)
  ),
  Q975 = c(
    quantile(iter_summary$R2_PT, 0.975),
    quantile(iter_summary$R2_HM, 0.975),
    quantile(iter_summary$DeltaR2_HM_minus_PT, 0.975),
    quantile(iter_summary$MeanWithinCancerDispersion_PT, 0.975),
    quantile(iter_summary$MeanWithinCancerDispersion_HM, 0.975),
    quantile(iter_summary$DeltaMeanWithinCancerDispersion_HM_minus_PT, 0.975)
  )
)

fwrite(
  summary_overall,
  file.path(OUT_DIR, "M3_4_balanced_overall_summary.tsv"),
  sep = "\t"
)

dispersion_summary <- dispersion_iter[
  CancerType %in% EVALUABLE_DISPERSION,
  .(
    Median_Dispersion_PT = median(Dispersion_PT, na.rm = TRUE),
    Q025_Dispersion_PT = quantile(Dispersion_PT, 0.025, na.rm = TRUE),
    Q975_Dispersion_PT = quantile(Dispersion_PT, 0.975, na.rm = TRUE),

    Median_Dispersion_HM = median(Dispersion_HM, na.rm = TRUE),
    Q025_Dispersion_HM = quantile(Dispersion_HM, 0.025, na.rm = TRUE),
    Q975_Dispersion_HM = quantile(Dispersion_HM, 0.975, na.rm = TRUE),

    Median_Delta = median(DeltaDispersion_HM_minus_PT, na.rm = TRUE),
    Q025_Delta = quantile(DeltaDispersion_HM_minus_PT, 0.025, na.rm = TRUE),
    Q975_Delta = quantile(DeltaDispersion_HM_minus_PT, 0.975, na.rm = TRUE),

    Proportion_Delta_Positive = mean(
      DeltaDispersion_HM_minus_PT > 0,
      na.rm = TRUE
    ),
    Proportion_Delta_Negative = mean(
      DeltaDispersion_HM_minus_PT < 0,
      na.rm = TRUE
    )
  ),
  by = CancerType
]

dispersion_summary[, CancerOrder := match(CancerType, EVALUABLE_DISPERSION)]
setorder(dispersion_summary, CancerOrder)
dispersion_summary[, CancerOrder := NULL]

fwrite(
  dispersion_summary,
  file.path(OUT_DIR, "M3_4_balanced_within_cancer_dispersion_summary.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 8. Figures
# ------------------------------------------------------------

cat("Generating M3.4 figures ...\n")

# 8.1 Distribution of change in CancerType variance explained.
p_r2 <- ggplot(
  iter_summary,
  aes(x = DeltaR2_HM_minus_PT)
) +
  geom_histogram(bins = 50, fill = "grey75", color = "white") +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.7) +
  geom_vline(
    xintercept = orig_reference$DeltaR2_HM_minus_PT,
    linewidth = 0.8
  ) +
  labs(
    x = "CancerType variance explained: HM - PT",
    y = "Balanced iterations",
    title = "Cancer-of-origin structure after patient balancing",
    subtitle = paste0(
      "Full-8; ", format(N_ITER, big.mark = ","),
      " within-cancer balanced iterations"
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(OUT_DIR, "M3_4_balanced_delta_CancerType_R2_distribution.pdf"),
  p_r2,
  width = 7.0, height = 5.5, units = "in"
)

ggsave(
  file.path(OUT_DIR, "M3_4_balanced_delta_CancerType_R2_distribution.png"),
  p_r2,
  width = 7.0, height = 5.5, units = "in", dpi = 320
)

# 8.2 Distribution of equal-cancer mean within-cancer dispersion change.
p_disp_overall <- ggplot(
  iter_summary,
  aes(x = DeltaMeanWithinCancerDispersion_HM_minus_PT)
) +
  geom_histogram(bins = 50, fill = "grey75", color = "white") +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.7) +
  labs(
    x = "Mean within-cancer dispersion: HM - PT",
    y = "Balanced iterations",
    title = "Within-cancer dispersion after patient balancing",
    subtitle = "Equal-cancer mean across CRC, PDAC, GC, UVM, LUAD and TNBC"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(OUT_DIR, "M3_4_balanced_overall_within_cancer_dispersion_change.pdf"),
  p_disp_overall,
  width = 7.0, height = 5.5, units = "in"
)

ggsave(
  file.path(OUT_DIR, "M3_4_balanced_overall_within_cancer_dispersion_change.png"),
  p_disp_overall,
  width = 7.0, height = 5.5, units = "in", dpi = 320
)

# 8.3 Per-cancer within-cancer dispersion change.
disp_plot_dt <- copy(dispersion_summary)
disp_plot_dt[, CancerType := factor(
  CancerType,
  levels = rev(EVALUABLE_DISPERSION)
)]

p_disp_cancer <- ggplot(
  disp_plot_dt,
  aes(x = Median_Delta, y = CancerType)
) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.6) +
  geom_errorbarh(
    aes(xmin = Q025_Delta, xmax = Q975_Delta),
    height = 0.18,
    linewidth = 0.6
  ) +
  geom_point(size = 2.6) +
  labs(
    x = "Within-cancer dispersion change (HM - PT)",
    y = NULL,
    title = "Cancer-specific within-group dispersion after balancing"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(OUT_DIR, "M3_4_balanced_per_cancer_within_dispersion_change.pdf"),
  p_disp_cancer,
  width = 7.0, height = 5.5, units = "in"
)

ggsave(
  file.path(OUT_DIR, "M3_4_balanced_per_cancer_within_dispersion_change.png"),
  p_disp_cancer,
  width = 7.0, height = 5.5, units = "in", dpi = 320
)

# ------------------------------------------------------------
# 9. Report
# ------------------------------------------------------------

r2_delta_med <- median(iter_summary$DeltaR2_HM_minus_PT)
r2_delta_q <- quantile(iter_summary$DeltaR2_HM_minus_PT, c(0.025, 0.975))

disp_delta_med <- median(iter_summary$DeltaMeanWithinCancerDispersion_HM_minus_PT)
disp_delta_q <- quantile(
  iter_summary$DeltaMeanWithinCancerDispersion_HM_minus_PT,
  c(0.025, 0.975)
)

report_lines <- c(
  "M3.4 — Cancer-of-origin structure in PT versus HM",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
  "",
  "BIOLOGICAL QUESTION",
  "Does the increased cross-cancer separation observed in HM reflect organized cancer-of-origin structure, or simply greater within-cancer heterogeneity?",
  "",
  "SCOPE",
  "- Full-8 framework only.",
  "- Frozen patient-level SE1-SE9 CLR coordinates from M3.1.",
  "- Patient is the biological unit.",
  "- PT/HM patient numbers are balanced within each cancer using nBalanced=min(nPT,nHM).",
  paste0("- Repeated balanced iterations: ", format(N_ITER, big.mark = ",")),
  paste0("- Random seed: ", SEED),
  "- No formal permutation P value or PERMANOVA P value was calculated.",
  "- CancerType R2 is calculated directly from multivariate sums of squares in CLR space.",
  "- PNET and SINET remain in the Full-8 CancerType R2 analysis.",
  "- PNET and SINET are not used for within-cancer dispersion because n=1 per status.",
  "- No Core-6 or study-based sensitivity analysis was performed.",
  "- No new composite score/index was created.",
  "",
  "BALANCE DESIGN",
  capture.output(print(balance_wide)),
  "",
  "ORIGINAL UNBALANCED CANCERTYPE VARIANCE EXPLAINED",
  paste0("- PT CancerType R2: ", sprintf("%.4f", orig_reference$R2_PT)),
  paste0("- HM CancerType R2: ", sprintf("%.4f", orig_reference$R2_HM)),
  paste0("- HM-PT R2 difference: ",
         sprintf("%.4f", orig_reference$DeltaR2_HM_minus_PT)),
  "",
  "BALANCED CANCERTYPE VARIANCE EXPLAINED",
  paste0("- Median PT CancerType R2: ",
         sprintf("%.4f", median(iter_summary$R2_PT))),
  paste0("- Median HM CancerType R2: ",
         sprintf("%.4f", median(iter_summary$R2_HM))),
  paste0("- Median HM-PT R2 difference: ",
         sprintf("%.4f", r2_delta_med)),
  paste0("- 2.5%-97.5% resampling range for HM-PT R2 difference: ",
         sprintf("%.4f", r2_delta_q[1]), " to ",
         sprintf("%.4f", r2_delta_q[2])),
  paste0("- Proportion of balanced iterations with HM CancerType R2 > PT: ",
         sprintf("%.4f", mean(iter_summary$DeltaR2_HM_minus_PT > 0))),
  "",
  "BALANCED WITHIN-CANCER DISPERSION",
  "- Equal-cancer mean is calculated across CRC, PDAC, GC, UVM, LUAD and TNBC.",
  paste0("- Median PT mean within-cancer dispersion: ",
         sprintf("%.4f", median(iter_summary$MeanWithinCancerDispersion_PT))),
  paste0("- Median HM mean within-cancer dispersion: ",
         sprintf("%.4f", median(iter_summary$MeanWithinCancerDispersion_HM))),
  paste0("- Median HM-PT within-cancer dispersion difference: ",
         sprintf("%.4f", disp_delta_med)),
  paste0("- 2.5%-97.5% resampling range: ",
         sprintf("%.4f", disp_delta_q[1]), " to ",
         sprintf("%.4f", disp_delta_q[2])),
  paste0("- Proportion of balanced iterations with HM within-cancer dispersion > PT: ",
         sprintf("%.4f",
                 mean(iter_summary$DeltaMeanWithinCancerDispersion_HM_minus_PT > 0))),
  "",
  "INTERPRETATION GUIDE",
  "- Increased cross-cancer distance together with stable/lower within-cancer dispersion would support organized cancer-specific metastatic remodeling.",
  "- Increased cross-cancer distance together with strongly increased within-cancer dispersion would suggest that broader HM heterogeneity may contribute to the apparent cancer-level separation.",
  "- A higher CancerType R2 in HM would indicate that cancer of origin remains an important source of SE-compositional variation after liver metastasis.",
  "- These resampling frequencies describe robustness under patient balancing; they are not formal P values.",
  "",
  "KEY OUTPUTS",
  file.path(OUT_DIR, "M3_4_balanced_overall_summary.tsv"),
  file.path(OUT_DIR, "M3_4_balanced_within_cancer_dispersion_summary.tsv"),
  file.path(OUT_DIR, "M3_4_balanced_delta_CancerType_R2_distribution.png"),
  file.path(OUT_DIR, "M3_4_balanced_overall_within_cancer_dispersion_change.png"),
  file.path(OUT_DIR, "M3_4_balanced_per_cancer_within_dispersion_change.png")
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "M3_4_cancer_origin_structure_report.txt"),
  useBytes = TRUE
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(OUT_DIR, "M3_4_sessionInfo.txt"),
  useBytes = TRUE
)

cat("\nM3.4 completed successfully.\n")
cat("Output directory:\n", OUT_DIR, "\n")
