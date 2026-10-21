# ============================================================
# M3.5 — Paired-patient multilevel SE-composition remodeling
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
#
# Biological question
# -------------------
# M2 showed that, within individual patients, HM often has lower
# SE compositional diversity.
#
# M3.2-M3.4 showed that, across patients/cancer types, HM is not
# more similar overall; instead cross-cancer distances increase,
# and within-cancer patient heterogeneity also tends to increase.
#
# M3.5 asks:
#
#   Do paired patients become more different from other patients
#   of the SAME cancer type after liver metastasis, even while
#   their own SE composition becomes more concentrated?
#
# This directly links two levels of SE structure:
#
#   within-sample SE narrowing
#       versus
#   between-patient SE heterogeneity
#
# Analysis principles
# -------------------
# - Use the 12 true paired PT-HM patients.
# - Patient-level CLR coordinates are frozen from M3.1.
# - M2.5 provides frozen DeltaShannonNormalized and
#   AitchisonRewiringMagnitude.
# - For same-cancer peer comparison, each paired patient is excluded
#   from the reference group (leave-one-patient-out).
# - PT and HM peer-reference sizes are balanced within each patient:
#       nPeerBalanced = min(nOtherPT, nOtherHM)
# - If one status has more peers, it is repeatedly downsampled
#   without replacement.
# - 10,000 repeated peer-balanced iterations.
# - PNET and SINET each have no same-cancer peer after self-exclusion,
#   so they are retained in the 12-patient master table but are not
#   evaluable for the peer-distance analysis.
# - No new score/index is created.
# - No formal permutation P value is calculated.
# - Correlations are exploratory only.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------
# 0. Paths and constants
# ------------------------------------------------------------

PROJECT_DIR <- "./SE_metastasis"

M2_ROOT <- file.path(
  PROJECT_DIR,
  "results/01_panCancer_LM/M2_SE_landscape"
)

M25_DIR <- file.path(
  M2_ROOT,
  "M2_5_paired"
)

M3_1_DIR <- file.path(
  PROJECT_DIR,
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_1_input"
)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_5_paired_multilevel"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PATIENT_CLR_FILE <- file.path(
  M3_1_DIR,
  "M3_1_patient_full8_CLR.tsv"
)

PAIRED_INDEX_FILE <- file.path(
  M3_1_DIR,
  "M3_1_paired_patient_index.tsv"
)

M25_METRICS_FILE <- file.path(
  M25_DIR,
  "M2_5_rewiring_magnitude_and_diversity.tsv"
)

SE_COLS <- paste0("SE", 1:9)

FULL8 <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

N_ITER <- 10000L
SEED <- 20260813L

# ------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------

assert_true <- function(x, msg) {
  if (!isTRUE(x)) stop(msg, call. = FALSE)
}

as_clr_vector <- function(dt) {
  x <- as.numeric(dt[1, ..SE_COLS])
  names(x) <- SE_COLS
  x
}

centroid_vec <- function(dt) {
  x <- as.matrix(dt[, ..SE_COLS])
  storage.mode(x) <- "double"
  colMeans(x)
}

aitchison_distance <- function(x, y) {
  sqrt(sum((x - y)^2))
}

safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) < 3L) {
    return(data.table(
      n = sum(ok),
      rho = NA_real_,
      p = NA_real_
    ))
  }

  tst <- suppressWarnings(
    cor.test(
      x[ok],
      y[ok],
      method = "spearman",
      exact = FALSE
    )
  )

  data.table(
    n = sum(ok),
    rho = unname(tst$estimate),
    p = tst$p.value
  )
}

# ------------------------------------------------------------
# 2. Read frozen inputs
# ------------------------------------------------------------

cat("Reading frozen M3.1 and M2.5 paired-patient inputs ...\n")

for (f in c(
  PATIENT_CLR_FILE,
  PAIRED_INDEX_FILE,
  M25_METRICS_FILE
)) {
  assert_true(
    file.exists(f),
    paste("Required input not found:", f)
  )
}

patient <- fread(PATIENT_CLR_FILE)
paired_index <- fread(PAIRED_INDEX_FILE)
m25 <- fread(M25_METRICS_FILE)

required_patient <- c(
  "CancerType", "PatientID", "DiseaseStatus", SE_COLS
)

required_pair <- c(
  "CancerType", "PatientID"
)

required_m25 <- c(
  "CancerType",
  "PatientID",
  "AitchisonRewiringMagnitude",
  "DeltaShannonNormalized"
)

assert_true(
  all(required_patient %in% names(patient)),
  paste(
    "Patient CLR file missing:",
    paste(setdiff(required_patient, names(patient)), collapse = ", ")
  )
)

assert_true(
  all(required_pair %in% names(paired_index)),
  paste(
    "Paired index missing:",
    paste(setdiff(required_pair, names(paired_index)), collapse = ", ")
  )
)

assert_true(
  all(required_m25 %in% names(m25)),
  paste(
    "M2.5 paired metrics missing:",
    paste(setdiff(required_m25, names(m25)), collapse = ", ")
  )
)

patient <- patient[
  CancerType %in% FULL8 &
    DiseaseStatus %in% c("PT", "HM")
]

paired_index <- unique(
  paired_index[
    ,
    .(
      CancerType = as.character(CancerType),
      PatientID = as.character(PatientID)
    )
  ]
)

assert_true(
  nrow(paired_index) == 12L,
  paste0(
    "Expected 12 paired patients in M3.1 index, found ",
    nrow(paired_index), "."
  )
)

# Cross-check each paired patient has exactly one PT and one HM row.
pair_status_check <- patient[
  paired_index,
  on = .(CancerType, PatientID),
  nomatch = 0
][
  ,
  .(
    nPT = sum(DiseaseStatus == "PT"),
    nHM = sum(DiseaseStatus == "HM")
  ),
  by = .(CancerType, PatientID)
]

assert_true(
  nrow(pair_status_check) == 12L &&
    all(pair_status_check$nPT == 1L) &&
    all(pair_status_check$nHM == 1L),
  "Not all paired patients have exactly one frozen PT and one frozen HM CLR row."
)

# ------------------------------------------------------------
# 3. Freeze paired-patient baseline metrics
# ------------------------------------------------------------

cat("Linking paired patients to frozen M2.5 diversity/rewiring metrics ...\n")

m25_core <- unique(
  m25[
    ,
    .(
      CancerType = as.character(CancerType),
      PatientID = as.character(PatientID),
      AitchisonRewiringMagnitude,
      DeltaShannonNormalized
    )
  ]
)

paired_master <- merge(
  paired_index,
  m25_core,
  by = c("CancerType", "PatientID"),
  all.x = TRUE,
  sort = FALSE
)

assert_true(
  nrow(paired_master) == 12L,
  "Paired master did not resolve to 12 patients."
)

assert_true(
  !anyNA(paired_master$AitchisonRewiringMagnitude),
  "Missing AitchisonRewiringMagnitude for one or more paired patients."
)

assert_true(
  !anyNA(paired_master$DeltaShannonNormalized),
  "Missing DeltaShannonNormalized for one or more paired patients."
)

# ------------------------------------------------------------
# 4. Define leave-one-patient-out same-cancer peer pools
# ------------------------------------------------------------

cat("Defining leave-one-patient-out same-cancer peer pools ...\n")

peer_design <- rbindlist(
  lapply(seq_len(nrow(paired_master)), function(i) {

    ca <- paired_master$CancerType[i]
    pid <- paired_master$PatientID[i]

    n_other_pt <- patient[
      CancerType == ca &
        DiseaseStatus == "PT" &
        PatientID != pid,
      uniqueN(PatientID)
    ]

    n_other_hm <- patient[
      CancerType == ca &
        DiseaseStatus == "HM" &
        PatientID != pid,
      uniqueN(PatientID)
    ]

    n_bal <- min(n_other_pt, n_other_hm)

    data.table(
      CancerType = ca,
      PatientID = pid,
      nOtherPT = n_other_pt,
      nOtherHM = n_other_hm,
      nPeerBalanced = n_bal,
      PeerDistanceEvaluable = n_bal >= 1L
    )
  })
)

paired_master <- merge(
  paired_master,
  peer_design,
  by = c("CancerType", "PatientID"),
  all.x = TRUE,
  sort = FALSE
)

fwrite(
  paired_master,
  file.path(OUT_DIR, "M3_5_paired_patient_analysis_design.tsv"),
  sep = "\t"
)

n_evaluable <- paired_master[PeerDistanceEvaluable == TRUE, .N]

assert_true(
  n_evaluable == 10L,
  paste0(
    "Expected 10 paired patients with same-cancer peers after self-exclusion, found ",
    n_evaluable, "."
  )
)

# ------------------------------------------------------------
# 5. Repeated balanced same-cancer peer-distance analysis
# ------------------------------------------------------------

cat(
  "Running ", format(N_ITER, big.mark = ","),
  " balanced leave-one-patient-out peer-reference iterations ...\n",
  sep = ""
)

set.seed(SEED)

iter_list <- vector("list", N_ITER)

evaluable_pairs <- paired_master[PeerDistanceEvaluable == TRUE]

for (iter in seq_len(N_ITER)) {

  one_iter <- vector("list", nrow(evaluable_pairs))

  for (i in seq_len(nrow(evaluable_pairs))) {

    ca <- evaluable_pairs$CancerType[i]
    pid <- evaluable_pairs$PatientID[i]
    n_bal <- evaluable_pairs$nPeerBalanced[i]

    target_pt <- patient[
      CancerType == ca &
        PatientID == pid &
        DiseaseStatus == "PT"
    ]

    target_hm <- patient[
      CancerType == ca &
        PatientID == pid &
        DiseaseStatus == "HM"
    ]

    pt_pool <- patient[
      CancerType == ca &
        DiseaseStatus == "PT" &
        PatientID != pid
    ]

    hm_pool <- patient[
      CancerType == ca &
        DiseaseStatus == "HM" &
        PatientID != pid
    ]

    assert_true(
      nrow(target_pt) == 1L && nrow(target_hm) == 1L,
      paste("Target pair missing for", ca, pid)
    )

    assert_true(
      nrow(pt_pool) >= n_bal && nrow(hm_pool) >= n_bal,
      paste("Peer pool smaller than nPeerBalanced for", ca, pid)
    )

    if (nrow(pt_pool) > n_bal) {
      pt_use <- pt_pool[
        sample.int(nrow(pt_pool), size = n_bal, replace = FALSE)
      ]
    } else {
      pt_use <- pt_pool
    }

    if (nrow(hm_pool) > n_bal) {
      hm_use <- hm_pool[
        sample.int(nrow(hm_pool), size = n_bal, replace = FALSE)
      ]
    } else {
      hm_use <- hm_pool
    }

    pt_ref <- centroid_vec(pt_use)
    hm_ref <- centroid_vec(hm_use)

    pt_vec <- as_clr_vector(target_pt)
    hm_vec <- as_clr_vector(target_hm)

    d_pt <- aitchison_distance(pt_vec, pt_ref)
    d_hm <- aitchison_distance(hm_vec, hm_ref)

    one_iter[[i]] <- data.table(
      Iteration = iter,
      CancerType = ca,
      PatientID = pid,
      nPeerBalanced = n_bal,
      DistanceToSameCancerPeers_PT = d_pt,
      DistanceToSameCancerPeers_HM = d_hm,
      DeltaPeerDistance_HM_minus_PT = d_hm - d_pt
    )
  }

  iter_list[[iter]] <- rbindlist(one_iter)

  if (iter %% 1000L == 0L) {
    cat("  completed ", iter, " / ", N_ITER, "\n", sep = "")
  }
}

peer_iter <- rbindlist(iter_list)

fwrite(
  peer_iter,
  file.path(
    OUT_DIR,
    "M3_5_balanced_same_cancer_peer_distance_iterations.tsv.gz"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 6. Patient-level summary
# ------------------------------------------------------------

cat("Summarizing paired-patient peer-distance changes ...\n")

peer_summary <- peer_iter[
  ,
  .(
    MedianDistance_PT = median(DistanceToSameCancerPeers_PT),
    Q025Distance_PT = quantile(DistanceToSameCancerPeers_PT, 0.025),
    Q975Distance_PT = quantile(DistanceToSameCancerPeers_PT, 0.975),

    MedianDistance_HM = median(DistanceToSameCancerPeers_HM),
    Q025Distance_HM = quantile(DistanceToSameCancerPeers_HM, 0.025),
    Q975Distance_HM = quantile(DistanceToSameCancerPeers_HM, 0.975),

    MedianDeltaPeerDistance = median(DeltaPeerDistance_HM_minus_PT),
    Q025DeltaPeerDistance = quantile(
      DeltaPeerDistance_HM_minus_PT,
      0.025
    ),
    Q975DeltaPeerDistance = quantile(
      DeltaPeerDistance_HM_minus_PT,
      0.975
    ),

    ProportionIterationsDeltaPositive = mean(
      DeltaPeerDistance_HM_minus_PT > 0
    ),
    ProportionIterationsDeltaNegative = mean(
      DeltaPeerDistance_HM_minus_PT < 0
    )
  ),
  by = .(
    CancerType,
    PatientID,
    nPeerBalanced
  )
]

paired_summary <- merge(
  paired_master,
  peer_summary,
  by = c("CancerType", "PatientID", "nPeerBalanced"),
  all.x = TRUE,
  sort = FALSE
)

paired_summary[
  ,
  Narrowing := DeltaShannonNormalized < 0
]

paired_summary[
  ,
  MoreDistantFromSameCancerPeers :=
    is.finite(MedianDeltaPeerDistance) &
    MedianDeltaPeerDistance > 0
]

paired_summary[
  ,
  NarrowingAndMoreDistant :=
    Narrowing &
    MoreDistantFromSameCancerPeers
]

paired_summary[, CancerOrder := match(CancerType, FULL8)]
setorder(paired_summary, CancerOrder, PatientID)
paired_summary[, CancerOrder := NULL]

fwrite(
  paired_summary,
  file.path(
    OUT_DIR,
    "M3_5_paired_patient_multilevel_SE_summary.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 7. Cancer-level paired summary
# ------------------------------------------------------------

cancer_summary <- paired_summary[
  PeerDistanceEvaluable == TRUE,
  .(
    nPairedEvaluable = .N,
    nNarrowing = sum(Narrowing),
    nMoreDistantFromSameCancerPeers = sum(
      MoreDistantFromSameCancerPeers
    ),
    nNarrowingAndMoreDistant = sum(
      NarrowingAndMoreDistant
    ),
    MedianDeltaShannonNormalized = median(
      DeltaShannonNormalized
    ),
    MedianAitchisonRewiringMagnitude = median(
      AitchisonRewiringMagnitude
    ),
    MedianDeltaPeerDistance = median(
      MedianDeltaPeerDistance
    )
  ),
  by = CancerType
]

cancer_summary[, CancerOrder := match(CancerType, FULL8)]
setorder(cancer_summary, CancerOrder)
cancer_summary[, CancerOrder := NULL]

fwrite(
  cancer_summary,
  file.path(
    OUT_DIR,
    "M3_5_paired_cancer_summary.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 8. Exploratory associations
# ------------------------------------------------------------

cat("Calculating exploratory paired-patient associations ...\n")

eval_dt <- paired_summary[
  PeerDistanceEvaluable == TRUE &
    is.finite(MedianDeltaPeerDistance)
]

assoc_shannon <- cbind(
  data.table(
    Comparison = "DeltaPeerDistance_vs_DeltaShannonNormalized"
  ),
  safe_spearman(
    eval_dt$MedianDeltaPeerDistance,
    eval_dt$DeltaShannonNormalized
  )
)

assoc_rewiring <- cbind(
  data.table(
    Comparison = "DeltaPeerDistance_vs_AitchisonRewiringMagnitude"
  ),
  safe_spearman(
    eval_dt$MedianDeltaPeerDistance,
    eval_dt$AitchisonRewiringMagnitude
  )
)

assoc <- rbindlist(
  list(
    assoc_shannon,
    assoc_rewiring
  ),
  use.names = TRUE,
  fill = TRUE
)

assoc[, FDR := p.adjust(p, method = "BH")]

fwrite(
  assoc,
  file.path(
    OUT_DIR,
    "M3_5_paired_associations_exploratory.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 9. Figures
# ------------------------------------------------------------

cat("Generating M3.5 figures ...\n")

# 9.1 Core integrative plot:
# x < 0 = within-patient SE diversity narrowing
# y > 0 = patient becomes farther from same-cancer peers in HM.
p_integrative <- ggplot(
  eval_dt,
  aes(
    x = DeltaShannonNormalized,
    y = MedianDeltaPeerDistance,
    fill = CancerType
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.6
  ) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    linewidth = 0.6
  ) +
  geom_point(
    shape = 21,
    size = 4.0,
    stroke = 0.8
  ) +
  geom_text(
    aes(label = PatientID),
    size = 3.0,
    vjust = -0.9,
    check_overlap = TRUE
  ) +
  labs(
    x = "Within-patient SE diversity change (HM - PT)",
    y = "Distance to same-cancer peers (HM - PT)",
    title = "SE narrowing and between-patient heterogeneity",
    subtitle = "10 paired patients with evaluable same-cancer peer references",
    fill = "Cancer type"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(
    OUT_DIR,
    "M3_5_narrowing_vs_same_cancer_peer_distance.png"
  ),
  p_integrative,
  width = 7.5,
  height = 6.0,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(
    OUT_DIR,
    "M3_5_narrowing_vs_same_cancer_peer_distance.pdf"
  ),
  p_integrative,
  width = 7.5,
  height = 6.0,
  units = "in"
)

# 9.2 Patient-level forest of peer-distance change.
forest_dt <- copy(eval_dt)
forest_dt[, PatientLabel := paste(CancerType, PatientID, sep = " | ")]
forest_dt[, PatientLabel := factor(
  PatientLabel,
  levels = PatientLabel[order(MedianDeltaPeerDistance)]
)]

p_forest <- ggplot(
  forest_dt,
  aes(
    x = MedianDeltaPeerDistance,
    y = PatientLabel
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.6
  ) +
  geom_errorbarh(
    aes(
      xmin = Q025DeltaPeerDistance,
      xmax = Q975DeltaPeerDistance
    ),
    height = 0.18,
    linewidth = 0.55
  ) +
  geom_point(
    aes(fill = CancerType),
    shape = 21,
    size = 3.0,
    stroke = 0.7
  ) +
  labs(
    x = "Same-cancer peer distance change (HM - PT)",
    y = NULL,
    title = "Paired-patient change relative to same-cancer peers",
    fill = "Cancer type"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(
    OUT_DIR,
    "M3_5_paired_same_cancer_peer_distance_forest.png"
  ),
  p_forest,
  width = 7.5,
  height = 6.5,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(
    OUT_DIR,
    "M3_5_paired_same_cancer_peer_distance_forest.pdf"
  ),
  p_forest,
  width = 7.5,
  height = 6.5,
  units = "in"
)

# 9.3 Does larger PT-HM SE displacement accompany becoming more
# different from same-cancer peers?
p_rewiring <- ggplot(
  eval_dt,
  aes(
    x = AitchisonRewiringMagnitude,
    y = MedianDeltaPeerDistance,
    fill = CancerType
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2,
    linewidth = 0.6
  ) +
  geom_point(
    shape = 21,
    size = 4.0,
    stroke = 0.8
  ) +
  geom_text(
    aes(label = PatientID),
    size = 3.0,
    vjust = -0.9,
    check_overlap = TRUE
  ) +
  labs(
    x = "PT-HM Aitchison rewiring magnitude",
    y = "Distance to same-cancer peers (HM - PT)",
    title = "SE rewiring magnitude and between-patient heterogeneity",
    fill = "Cancer type"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(
    OUT_DIR,
    "M3_5_rewiring_magnitude_vs_peer_distance.png"
  ),
  p_rewiring,
  width = 7.5,
  height = 6.0,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(
    OUT_DIR,
    "M3_5_rewiring_magnitude_vs_peer_distance.pdf"
  ),
  p_rewiring,
  width = 7.5,
  height = 6.0,
  units = "in"
)

# ------------------------------------------------------------
# 10. Report
# ------------------------------------------------------------

n_narrowing_12 <- paired_summary[Narrowing == TRUE, .N]
n_peer_positive_10 <- eval_dt[MedianDeltaPeerDistance > 0, .N]
n_joint_10 <- eval_dt[
  DeltaShannonNormalized < 0 &
    MedianDeltaPeerDistance > 0,
  .N
]

med_peer_delta <- median(eval_dt$MedianDeltaPeerDistance)
med_delta_shannon_eval <- median(eval_dt$DeltaShannonNormalized)
med_rewiring_eval <- median(eval_dt$AitchisonRewiringMagnitude)

report_lines <- c(
  "M3.5 — Paired-patient multilevel SE-composition remodeling",
  paste0(
    "Generated: ",
    format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")
  ),
  "",
  "BIOLOGICAL QUESTION",
  paste0(
    "Do paired patients become more different from other patients of ",
    "the same cancer type after liver metastasis, even while their own ",
    "SE composition becomes more concentrated?"
  ),
  "",
  "SCOPE",
  "- 12 true paired PT-HM patients.",
  "- Frozen M3.1 patient-level SE1-SE9 CLR coordinates.",
  "- Frozen M2.5 DeltaShannonNormalized and AitchisonRewiringMagnitude.",
  "- Same-cancer peer reference excludes the index patient.",
  "- PT/HM peer-reference sizes are balanced within each paired patient.",
  paste0(
    "- Repeated peer-balanced iterations: ",
    format(N_ITER, big.mark = ",")
  ),
  paste0("- Random seed: ", SEED),
  "- PNET and SINET are retained in the 12-patient master table but cannot be evaluated for same-cancer peer distance because each has only one patient.",
  "- No formal permutation P value was calculated.",
  "- Correlations are exploratory only.",
  "- No new composite score/index was created.",
  "",
  "PAIR DESIGN",
  capture.output(
    print(
      paired_summary[
        ,
        .(
          CancerType,
          PatientID,
          nOtherPT,
          nOtherHM,
          nPeerBalanced,
          PeerDistanceEvaluable
        )
      ]
    )
  ),
  "",
  "WITHIN-PATIENT SE NARROWING",
  paste0(
    "- Paired patients with DeltaShannonNormalized < 0: ",
    n_narrowing_12,
    "/12"
  ),
  "",
  "SAME-CANCER PEER-DISTANCE RESULT",
  paste0(
    "- Evaluable paired patients: ",
    nrow(eval_dt),
    "/12"
  ),
  paste0(
    "- Patients with median HM peer distance > PT peer distance: ",
    n_peer_positive_10,
    "/",
    nrow(eval_dt)
  ),
  paste0(
    "- Median patient-level HM-PT peer-distance change: ",
    sprintf("%.4f", med_peer_delta)
  ),
  "",
  "JOINT MULTILEVEL PATTERN",
  paste0(
    "- Evaluable patients showing BOTH SE diversity narrowing ",
    "(DeltaShannonNormalized < 0) AND increased same-cancer peer distance: ",
    n_joint_10,
    "/",
    nrow(eval_dt)
  ),
  paste0(
    "- Median DeltaShannonNormalized among evaluable patients: ",
    sprintf("%.4f", med_delta_shannon_eval)
  ),
  paste0(
    "- Median PT-HM Aitchison rewiring magnitude among evaluable patients: ",
    sprintf("%.4f", med_rewiring_eval)
  ),
  "",
  "EXPLORATORY ASSOCIATIONS",
  capture.output(print(assoc)),
  "",
  "INTERPRETATION GUIDE",
  "- DeltaShannonNormalized < 0 means the patient's own SE composition is more concentrated in HM.",
  "- DeltaPeerDistance > 0 means the patient's HM SE composition is farther from other same-cancer HM patients than its PT composition is from other same-cancer PT patients.",
  "- Co-occurrence of these two directions supports a multilevel pattern: within-patient SE narrowing can coexist with greater between-patient heterogeneity.",
  "- The peer-distance analysis is unavailable for singleton PNET/SINET and should not be extrapolated to those cancers.",
  "- This step does not identify which specific SE drives the pattern; it characterizes the structure of the complete 9-SE composition.",
  "",
  "KEY OUTPUTS",
  file.path(
    OUT_DIR,
    "M3_5_paired_patient_multilevel_SE_summary.tsv"
  ),
  file.path(
    OUT_DIR,
    "M3_5_paired_cancer_summary.tsv"
  ),
  file.path(
    OUT_DIR,
    "M3_5_paired_associations_exploratory.tsv"
  ),
  file.path(
    OUT_DIR,
    "M3_5_narrowing_vs_same_cancer_peer_distance.png"
  ),
  file.path(
    OUT_DIR,
    "M3_5_paired_same_cancer_peer_distance_forest.png"
  ),
  file.path(
    OUT_DIR,
    "M3_5_rewiring_magnitude_vs_peer_distance.png"
  )
)

writeLines(
  report_lines,
  con = file.path(
    OUT_DIR,
    "M3_5_paired_multilevel_SE_report.txt"
  ),
  useBytes = TRUE
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(
    OUT_DIR,
    "M3_5_sessionInfo.txt"
  ),
  useBytes = TRUE
)

cat("\nM3.5 completed successfully.\n")
cat("Output directory:\n", OUT_DIR, "\n")
