# ============================================================
# M3.6 — Preservation versus reorganization of cross-cancer
#        SE-compositional relationships from PT to HM
#
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
#
# Biological question
# -------------------
# M3.2-M3.5 established that:
#   1) cross-cancer Aitchison distances are generally larger in HM;
#   2) this persists after balancing PT/HM patient numbers;
#   3) within-cancer patient heterogeneity also tends to increase;
#   4) CancerType remains an important organizer of SE composition.
#
# M3.6 asks a DISTINCT structural question:
#
#   Are the RELATIVE relationships among cancer origins preserved
#   from PT to HM, or is the cross-cancer organization itself
#   substantially reordered?
#
# Analysis principles
# -------------------
# - Full-8 only.
# - Frozen M3.1 patient-level CLR and cancer/status centroids.
# - Complete 9-SE composition remains the research object.
# - Aitchison distance = Euclidean distance in CLR space.
# - Main statistic:
#       Spearman correlation between the 28 PT and HM
#       cross-cancer pairwise distances.
# - The 28 distances are not independent. Therefore an ordinary
#   cor.test P value is NOT used.
# - Formal support uses an exact cancer-label permutation:
#       all 8! = 40,320 permutations of HM cancer labels.
# - Patient-number imbalance is addressed separately by the same
#   within-cancer balanced resampling framework used in M3.3.
# - No Core-6 / shared-dataset sensitivity at this stage.
# - No new score/index is created.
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
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_6_relationship_reorganization"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PATIENT_FILE <- file.path(
  M3_1_DIR,
  "M3_1_patient_full8_CLR.tsv"
)

CENTROID_FILE <- file.path(
  M3_1_DIR,
  "M3_1_cancer_status_centroids.tsv"
)

FULL8 <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

SE_COLS <- paste0("SE", 1:9)

N_BALANCED_ITER <- 10000L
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

make_status_centroid_matrix <- function(centroid_dt, status) {
  x <- centroid_dt[DiseaseStatus == status]
  x[, CancerOrder := match(CancerType, FULL8)]
  setorder(x, CancerOrder)

  assert_true(
    identical(as.character(x$CancerType), FULL8),
    paste("Cancer order mismatch for status", status)
  )

  m <- as_clr_matrix(x)
  rownames(m) <- as.character(x$CancerType)
  m
}

make_pair_table <- function(d_pt, d_hm) {
  out <- vector("list", choose(length(FULL8), 2L))
  k <- 1L

  for (i in seq_len(length(FULL8) - 1L)) {
    for (j in (i + 1L):length(FULL8)) {
      c1 <- FULL8[i]
      c2 <- FULL8[j]

      out[[k]] <- data.table(
        Cancer1 = c1,
        Cancer2 = c2,
        Pair = paste(c1, c2, sep = "–"),
        D_PT = d_pt[c1, c2],
        D_HM = d_hm[c1, c2]
      )
      k <- k + 1L
    }
  }

  dt <- rbindlist(out)
  dt[, Rank_PT := rank(D_PT, ties.method = "average")]
  dt[, Rank_HM := rank(D_HM, ties.method = "average")]
  dt[, DeltaDistance_HM_minus_PT := D_HM - D_PT]
  dt[, DeltaRank_HM_minus_PT := Rank_HM - Rank_PT]
  dt[, AbsoluteRankShift := abs(DeltaRank_HM_minus_PT)]

  dt[]
}

nearest_neighbor_table <- function(d_pt, d_hm) {
  rbindlist(lapply(FULL8, function(ca) {
    pt_row <- d_pt[ca, ]
    hm_row <- d_hm[ca, ]

    pt_row[ca] <- Inf
    hm_row[ca] <- Inf

    nn_pt <- names(which.min(pt_row))
    nn_hm <- names(which.min(hm_row))

    data.table(
      CancerType = ca,
      NearestCancer_PT = nn_pt,
      Distance_PT = unname(pt_row[nn_pt]),
      NearestCancer_HM = nn_hm,
      Distance_HM = unname(hm_row[nn_hm]),
      NearestNeighborPreserved = nn_pt == nn_hm
    )
  }))
}

all_permutations <- function(x) {
  if (length(x) == 1L) {
    return(matrix(x, nrow = 1L))
  }

  parts <- lapply(seq_along(x), function(i) {
    sub <- all_permutations(x[-i])
    cbind(x[i], sub)
  })

  do.call(rbind, parts)
}

distance_vector_fixed_order <- function(dmat) {
  vals <- numeric(choose(length(FULL8), 2L))
  k <- 1L

  for (i in seq_len(length(FULL8) - 1L)) {
    for (j in (i + 1L):length(FULL8)) {
      vals[k] <- dmat[FULL8[i], FULL8[j]]
      k <- k + 1L
    }
  }

  vals
}

centroid_from_patient_rows <- function(dt) {
  colMeans(as_clr_matrix(dt))
}

# ------------------------------------------------------------
# 2. Read and verify frozen inputs
# ------------------------------------------------------------

cat("Reading frozen M3.1 Full-8 inputs ...\n")

assert_true(file.exists(PATIENT_FILE), paste("Missing:", PATIENT_FILE))
assert_true(file.exists(CENTROID_FILE), paste("Missing:", CENTROID_FILE))

patient <- fread(PATIENT_FILE)
centroid <- fread(CENTROID_FILE)

required_patient <- c(
  "CancerType", "PatientID", "DiseaseStatus", SE_COLS
)

required_centroid <- c(
  "CancerType", "DiseaseStatus", SE_COLS
)

assert_true(
  all(required_patient %in% names(patient)),
  paste(
    "Patient file missing columns:",
    paste(setdiff(required_patient, names(patient)), collapse = ", ")
  )
)

assert_true(
  all(required_centroid %in% names(centroid)),
  paste(
    "Centroid file missing columns:",
    paste(setdiff(required_centroid, names(centroid)), collapse = ", ")
  )
)

patient <- patient[
  CancerType %in% FULL8 &
    DiseaseStatus %in% c("PT", "HM")
]

centroid <- centroid[
  CancerType %in% FULL8 &
    DiseaseStatus %in% c("PT", "HM")
]

assert_true(
  nrow(patient) == 59L,
  paste("Expected 59 Full-8 patient-status units; found", nrow(patient))
)

assert_true(
  nrow(centroid) == 16L,
  paste("Expected 16 Full-8 cancer/status centroids; found", nrow(centroid))
)

patient_clr <- as_clr_matrix(patient)
centroid_clr <- as_clr_matrix(centroid)

assert_true(!anyNA(patient_clr), "Patient CLR matrix contains NA.")
assert_true(!anyNA(centroid_clr), "Centroid CLR matrix contains NA.")

assert_true(
  max(abs(rowSums(patient_clr))) < 1e-10,
  "Patient CLR rows do not sum approximately to zero."
)

assert_true(
  max(abs(rowSums(centroid_clr))) < 1e-10,
  "Centroid CLR rows do not sum approximately to zero."
)

# Cross-check frozen centroids against patient-equal reconstruction.
recalc <- patient[
  ,
  lapply(.SD, mean),
  by = .(CancerType, DiseaseStatus),
  .SDcols = SE_COLS
]

centroid_check <- merge(
  centroid[
    ,
    c("CancerType", "DiseaseStatus", SE_COLS),
    with = FALSE
  ],
  recalc,
  by = c("CancerType", "DiseaseStatus"),
  suffixes = c("_frozen", "_recalc")
)

max_centroid_diff <- 0

for (se in SE_COLS) {
  max_centroid_diff <- max(
    max_centroid_diff,
    abs(
      centroid_check[[paste0(se, "_frozen")]] -
        centroid_check[[paste0(se, "_recalc")]]
    )
  )
}

assert_true(
  max_centroid_diff < 1e-10,
  paste0(
    "Frozen centroids do not match patient-equal reconstruction. ",
    "Max absolute difference = ", signif(max_centroid_diff, 6)
  )
)

# ------------------------------------------------------------
# 3. Observed Full-8 cross-cancer relationship
# ------------------------------------------------------------

cat("Calculating observed PT/HM cross-cancer relationship ...\n")

pt_centroid <- make_status_centroid_matrix(centroid, "PT")
hm_centroid <- make_status_centroid_matrix(centroid, "HM")

D_PT <- as.matrix(dist(pt_centroid, method = "euclidean"))
D_HM <- as.matrix(dist(hm_centroid, method = "euclidean"))

rownames(D_PT) <- colnames(D_PT) <- FULL8
rownames(D_HM) <- colnames(D_HM) <- FULL8

pair_dt <- make_pair_table(D_PT, D_HM)

rho_observed <- suppressWarnings(
  cor(
    pair_dt$D_PT,
    pair_dt$D_HM,
    method = "spearman"
  )
)

pearson_observed <- suppressWarnings(
  cor(
    pair_dt$D_PT,
    pair_dt$D_HM,
    method = "pearson"
  )
)

assert_true(
  is.finite(rho_observed),
  "Observed PT-HM distance-structure Spearman correlation is not finite."
)

fwrite(
  pair_dt,
  file.path(
    OUT_DIR,
    "M3_6_cross_cancer_pair_relationships.tsv"
  ),
  sep = "\t"
)

nn_dt <- nearest_neighbor_table(D_PT, D_HM)

fwrite(
  nn_dt,
  file.path(
    OUT_DIR,
    "M3_6_nearest_cancer_relationships.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 4. Exact cancer-label permutation
# ------------------------------------------------------------

cat("Enumerating all 8! = 40,320 cancer-label permutations ...\n")

perm_mat <- all_permutations(seq_along(FULL8))

assert_true(
  nrow(perm_mat) == factorial(length(FULL8)),
  "Permutation enumeration did not produce 8! rows."
)

pt_vec <- distance_vector_fixed_order(D_PT)
perm_rho <- numeric(nrow(perm_mat))

for (p in seq_len(nrow(perm_mat))) {
  perm_idx <- perm_mat[p, ]

  d_perm <- D_HM[perm_idx, perm_idx, drop = FALSE]
  rownames(d_perm) <- colnames(d_perm) <- FULL8

  hm_perm_vec <- distance_vector_fixed_order(d_perm)

  perm_rho[p] <- suppressWarnings(
    cor(
      pt_vec,
      hm_perm_vec,
      method = "spearman"
    )
  )
}

tol <- 1e-12

p_exact_preservation <- mean(
  perm_rho >= rho_observed - tol
)

p_exact_two_sided <- mean(
  abs(perm_rho) >= abs(rho_observed) - tol
)

perm_summary <- data.table(
  ObservedSpearmanRho = rho_observed,
  ObservedPearsonR = pearson_observed,
  nCancerLabels = length(FULL8),
  nExactPermutations = nrow(perm_mat),
  ExactP_PositivePreservation = p_exact_preservation,
  ExactP_TwoSided = p_exact_two_sided,
  PermutationMedianRho = median(perm_rho),
  PermutationQ025 = quantile(perm_rho, 0.025),
  PermutationQ975 = quantile(perm_rho, 0.975)
)

fwrite(
  perm_summary,
  file.path(
    OUT_DIR,
    "M3_6_exact_label_permutation_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  data.table(
    Permutation = seq_along(perm_rho),
    SpearmanRho = perm_rho
  ),
  file.path(
    OUT_DIR,
    "M3_6_exact_label_permutation_distribution.tsv.gz"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 5. Patient-balanced robustness
# ------------------------------------------------------------

cat(
  "Running ",
  format(N_BALANCED_ITER, big.mark = ","),
  " within-cancer patient-balanced iterations ...\n",
  sep = ""
)

balance_design <- patient[
  ,
  .(
    nPatients = uniqueN(PatientID)
  ),
  by = .(CancerType, DiseaseStatus)
]

balance_wide <- dcast(
  balance_design,
  CancerType ~ DiseaseStatus,
  value.var = "nPatients",
  fill = 0
)

setnames(
  balance_wide,
  c("PT", "HM"),
  c("nPT", "nHM")
)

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
  file.path(
    OUT_DIR,
    "M3_6_patient_balance_design.tsv"
  ),
  sep = "\t"
)

split_dt <- list()

for (ca in FULL8) {
  split_dt[[ca]] <- list(
    PT = patient[
      CancerType == ca &
        DiseaseStatus == "PT"
    ],
    HM = patient[
      CancerType == ca &
        DiseaseStatus == "HM"
    ]
  )
}

set.seed(SEED)

balanced_results <- vector(
  "list",
  N_BALANCED_ITER
)

for (iter in seq_len(N_BALANCED_ITER)) {

  pt_mat <- matrix(
    NA_real_,
    nrow = length(FULL8),
    ncol = length(SE_COLS),
    dimnames = list(FULL8, SE_COLS)
  )

  hm_mat <- matrix(
    NA_real_,
    nrow = length(FULL8),
    ncol = length(SE_COLS),
    dimnames = list(FULL8, SE_COLS)
  )

  for (ca in FULL8) {

    n_bal <- balance_wide[
      CancerType == ca,
      nBalanced
    ]

    pt_dt <- split_dt[[ca]]$PT
    hm_dt <- split_dt[[ca]]$HM

    if (nrow(pt_dt) > n_bal) {
      pt_use <- pt_dt[
        sample.int(
          nrow(pt_dt),
          size = n_bal,
          replace = FALSE
        )
      ]
    } else {
      pt_use <- pt_dt
    }

    if (nrow(hm_dt) > n_bal) {
      hm_use <- hm_dt[
        sample.int(
          nrow(hm_dt),
          size = n_bal,
          replace = FALSE
        )
      ]
    } else {
      hm_use <- hm_dt
    }

    pt_mat[ca, ] <- centroid_from_patient_rows(pt_use)
    hm_mat[ca, ] <- centroid_from_patient_rows(hm_use)
  }

  d_pt_bal <- as.matrix(
    dist(pt_mat, method = "euclidean")
  )

  d_hm_bal <- as.matrix(
    dist(hm_mat, method = "euclidean")
  )

  rownames(d_pt_bal) <- colnames(d_pt_bal) <- FULL8
  rownames(d_hm_bal) <- colnames(d_hm_bal) <- FULL8

  v_pt_bal <- distance_vector_fixed_order(d_pt_bal)
  v_hm_bal <- distance_vector_fixed_order(d_hm_bal)

  rho_bal <- suppressWarnings(
    cor(
      v_pt_bal,
      v_hm_bal,
      method = "spearman"
    )
  )

  balanced_results[[iter]] <- data.table(
    Iteration = iter,
    SpearmanRho_PT_vs_HM = rho_bal
  )

  if (iter %% 1000L == 0L) {
    cat(
      "  completed ",
      iter,
      " / ",
      N_BALANCED_ITER,
      "\n",
      sep = ""
    )
  }
}

balanced_dt <- rbindlist(balanced_results)

fwrite(
  balanced_dt,
  file.path(
    OUT_DIR,
    "M3_6_balanced_relationship_preservation_iterations.tsv.gz"
  ),
  sep = "\t"
)

balanced_summary <- data.table(
  nIterations = N_BALANCED_ITER,
  MedianSpearmanRho = median(
    balanced_dt$SpearmanRho_PT_vs_HM
  ),
  Q025 = quantile(
    balanced_dt$SpearmanRho_PT_vs_HM,
    0.025
  ),
  Q975 = quantile(
    balanced_dt$SpearmanRho_PT_vs_HM,
    0.975
  ),
  ProportionRhoPositive = mean(
    balanced_dt$SpearmanRho_PT_vs_HM > 0
  ),
  ProportionRhoNegative = mean(
    balanced_dt$SpearmanRho_PT_vs_HM < 0
  ),
  ObservedUnbalancedRho = rho_observed,
  RandomSeed = SEED
)

fwrite(
  balanced_summary,
  file.path(
    OUT_DIR,
    "M3_6_balanced_relationship_preservation_summary.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 6. Descriptive rank-reorganization summary
# ------------------------------------------------------------

rank_summary <- data.table(
  MedianAbsoluteRankShift = median(
    pair_dt$AbsoluteRankShift
  ),
  MeanAbsoluteRankShift = mean(
    pair_dt$AbsoluteRankShift
  ),
  MaxAbsoluteRankShift = max(
    pair_dt$AbsoluteRankShift
  ),
  PairWithMaxShift = paste(
    pair_dt[
      AbsoluteRankShift == max(AbsoluteRankShift),
      Pair
    ],
    collapse = ";"
  ),
  NearestNeighborPreserved_n = sum(
    nn_dt$NearestNeighborPreserved
  ),
  NearestNeighborPreserved_total = nrow(nn_dt)
)

fwrite(
  rank_summary,
  file.path(
    OUT_DIR,
    "M3_6_rank_reorganization_summary.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 7. Figures
# ------------------------------------------------------------

cat("Generating M3.6 figures ...\n")

top_distance_labels <- pair_dt[
  order(-AbsoluteRankShift)
][
  1:min(10L, .N)
]

p_distance <- ggplot(
  pair_dt,
  aes(
    x = D_PT,
    y = D_HM
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2,
    linewidth = 0.6
  ) +
  geom_point(
    size = 2.6
  ) +
  geom_text(
    data = top_distance_labels,
    aes(label = Pair),
    size = 3.0,
    vjust = -0.7,
    check_overlap = TRUE
  ) +
  labs(
    x = "PT cross-cancer Aitchison distance",
    y = "HM cross-cancer Aitchison distance",
    title = "Cross-cancer relationships from PT to HM",
    subtitle = paste0(
      "Spearman rho = ",
      sprintf("%.3f", rho_observed),
      "; exact label-permutation P = ",
      format.pval(
        p_exact_preservation,
        digits = 3,
        eps = 1 / factorial(8)
      )
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(
    OUT_DIR,
    "M3_6_PT_vs_HM_cross_cancer_distance_relationship.png"
  ),
  p_distance,
  width = 7.2,
  height = 6.0,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(
    OUT_DIR,
    "M3_6_PT_vs_HM_cross_cancer_distance_relationship.pdf"
  ),
  p_distance,
  width = 7.2,
  height = 6.0,
  units = "in"
)

top_rank_labels <- pair_dt[
  order(-AbsoluteRankShift)
][
  1:min(12L, .N)
]

p_rank <- ggplot(
  pair_dt,
  aes(
    x = Rank_PT,
    y = Rank_HM
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2,
    linewidth = 0.6
  ) +
  geom_point(
    size = 2.6
  ) +
  geom_text(
    data = top_rank_labels,
    aes(label = Pair),
    size = 3.0,
    vjust = -0.7,
    check_overlap = TRUE
  ) +
  scale_x_continuous(
    breaks = seq(1, 28, by = 3)
  ) +
  scale_y_continuous(
    breaks = seq(1, 28, by = 3)
  ) +
  labs(
    x = "PT distance rank (1 = closest cancer pair)",
    y = "HM distance rank (1 = closest cancer pair)",
    title = "Preservation versus reordering of cancer-pair relationships",
    subtitle = "Pairs far from the diagonal changed their relative position most"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(
    OUT_DIR,
    "M3_6_cross_cancer_distance_rank_reorganization.png"
  ),
  p_rank,
  width = 7.2,
  height = 6.2,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(
    OUT_DIR,
    "M3_6_cross_cancer_distance_rank_reorganization.pdf"
  ),
  p_rank,
  width = 7.2,
  height = 6.2,
  units = "in"
)

perm_plot_dt <- data.table(
  SpearmanRho = perm_rho
)

p_perm <- ggplot(
  perm_plot_dt,
  aes(x = SpearmanRho)
) +
  geom_histogram(
    bins = 50,
    fill = "grey75",
    color = "white"
  ) +
  geom_vline(
    xintercept = rho_observed,
    linewidth = 0.8
  ) +
  labs(
    x = "Spearman correlation after HM cancer-label permutation",
    y = "Exact permutations",
    title = "Exact cancer-label permutation of cross-cancer relationships",
    subtitle = paste0(
      "Observed rho = ",
      sprintf("%.3f", rho_observed),
      "; positive-preservation P = ",
      format.pval(
        p_exact_preservation,
        digits = 3,
        eps = 1 / factorial(8)
      )
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(
    OUT_DIR,
    "M3_6_exact_label_permutation_distribution.png"
  ),
  p_perm,
  width = 7.0,
  height = 5.5,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(
    OUT_DIR,
    "M3_6_exact_label_permutation_distribution.pdf"
  ),
  p_perm,
  width = 7.0,
  height = 5.5,
  units = "in"
)

p_bal <- ggplot(
  balanced_dt,
  aes(x = SpearmanRho_PT_vs_HM)
) +
  geom_histogram(
    bins = 50,
    fill = "grey75",
    color = "white"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.6
  ) +
  geom_vline(
    xintercept = rho_observed,
    linewidth = 0.8
  ) +
  labs(
    x = "PT-HM cross-cancer distance Spearman rho",
    y = "Patient-balanced iterations",
    title = "Patient-balanced robustness of cross-cancer relationship preservation",
    subtitle = paste0(
      format(N_BALANCED_ITER, big.mark = ","),
      " within-cancer balanced iterations"
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(
    OUT_DIR,
    "M3_6_balanced_relationship_preservation_distribution.png"
  ),
  p_bal,
  width = 7.0,
  height = 5.5,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(
    OUT_DIR,
    "M3_6_balanced_relationship_preservation_distribution.pdf"
  ),
  p_bal,
  width = 7.0,
  height = 5.5,
  units = "in"
)

# ------------------------------------------------------------
# 8. Report
# ------------------------------------------------------------

top_shift <- pair_dt[
  order(-AbsoluteRankShift)
][
  1:min(10L, .N),
  .(
    Pair,
    D_PT,
    D_HM,
    Rank_PT,
    Rank_HM,
    DeltaRank_HM_minus_PT,
    AbsoluteRankShift
  )
]

report_lines <- c(
  "M3.6 — Preservation versus reorganization of cross-cancer SE-compositional relationships",
  paste0(
    "Generated: ",
    format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")
  ),
  "",
  "BIOLOGICAL QUESTION",
  paste0(
    "Are the relative cancer-cancer relationships observed in PT ",
    "preserved in HM, or is the cross-cancer organization itself reordered?"
  ),
  "",
  "WHY THIS IS DISTINCT FROM M3.2",
  "- M3.2 asked whether cross-cancer distances become larger or smaller overall.",
  "- M3.6 asks whether the relative ordering of cancer-cancer relationships is preserved.",
  "- Spearman correlation is therefore the primary summary; it is insensitive to a simple uniform scaling of all distances.",
  "",
  "SCOPE",
  "- Full-8 only.",
  "- Frozen M3.1 patient-level CLR and patient-equal cancer/status centroids.",
  "- Complete SE1-SE9 composition is the research object.",
  "- Aitchison distance is Euclidean distance in CLR space.",
  "- No Core-6 or shared-dataset sensitivity was performed.",
  "- No new composite score/index was created.",
  "",
  "INPUT INTEGRITY",
  paste0("- Full-8 patient-status units: ", nrow(patient)),
  paste0("- Cancer/status centroids: ", nrow(centroid)),
  paste0(
    "- Max centroid difference versus patient-equal reconstruction: ",
    signif(max_centroid_diff, 6)
  ),
  "",
  "OBSERVED CROSS-CANCER RELATIONSHIP",
  paste0(
    "- Spearman correlation between the 28 PT and HM cancer-pair distances: ",
    sprintf("%.4f", rho_observed)
  ),
  paste0(
    "- Pearson correlation (descriptive only): ",
    sprintf("%.4f", pearson_observed)
  ),
  "",
  "EXACT CANCER-LABEL PERMUTATION",
  "- All 8! = 40,320 HM cancer-label permutations were enumerated.",
  "- This preserves the HM distance geometry but breaks the correspondence between PT and HM cancer identities.",
  paste0(
    "- Exact one-sided P for positive relationship preservation: ",
    format.pval(
      p_exact_preservation,
      digits = 5,
      eps = 1 / factorial(8)
    )
  ),
  paste0(
    "- Exact two-sided P: ",
    format.pval(
      p_exact_two_sided,
      digits = 5,
      eps = 1 / factorial(8)
    )
  ),
  "",
  "PATIENT-BALANCED ROBUSTNESS",
  paste0(
    "- Balanced iterations: ",
    format(N_BALANCED_ITER, big.mark = ",")
  ),
  paste0(
    "- Median balanced Spearman rho: ",
    sprintf(
      "%.4f",
      balanced_summary$MedianSpearmanRho
    )
  ),
  paste0(
    "- 2.5%-97.5% resampling range: ",
    sprintf("%.4f", balanced_summary$Q025),
    " to ",
    sprintf("%.4f", balanced_summary$Q975)
  ),
  paste0(
    "- Proportion of balanced iterations with rho > 0: ",
    sprintf(
      "%.4f",
      balanced_summary$ProportionRhoPositive
    )
  ),
  "",
  "DESCRIPTIVE REORDERING",
  paste0(
    "- Median absolute cancer-pair rank shift: ",
    sprintf(
      "%.2f",
      rank_summary$MedianAbsoluteRankShift
    )
  ),
  paste0(
    "- Mean absolute cancer-pair rank shift: ",
    sprintf(
      "%.2f",
      rank_summary$MeanAbsoluteRankShift
    )
  ),
  paste0(
    "- Maximum absolute rank shift: ",
    sprintf(
      "%.2f",
      rank_summary$MaxAbsoluteRankShift
    )
  ),
  paste0(
    "- Cancer(s) with the same nearest cancer in PT and HM: ",
    rank_summary$NearestNeighborPreserved_n,
    "/",
    rank_summary$NearestNeighborPreserved_total
  ),
  "",
  "TOP CANCER-PAIR RANK CHANGES",
  capture.output(print(top_shift)),
  "",
  "NEAREST-CANCER RELATIONSHIPS",
  capture.output(print(nn_dt)),
  "",
  "INTERPRETATION BOUNDARY",
  "- A high positive rho indicates preservation of the relative cross-cancer distance structure despite any global expansion or contraction.",
  "- A low/near-zero rho indicates substantial reordering of cancer-cancer relationships from PT to HM.",
  "- A negative rho indicates an inverse ordering pattern.",
  "- The exact label-permutation P tests identity-specific preservation of the distance structure; it does not establish a causal liver effect.",
  "- Patient-balanced resampling assesses robustness to unequal PT/HM patient numbers; its iteration frequencies are not formal P values.",
  "- This analysis should not be interpreted as a new convergence/divergence score.",
  "- M3.6 remains a whole-composition structural analysis. Individual-SE retention/reorganization belongs to M4.",
  "",
  "KEY OUTPUTS",
  file.path(
    OUT_DIR,
    "M3_6_cross_cancer_pair_relationships.tsv"
  ),
  file.path(
    OUT_DIR,
    "M3_6_nearest_cancer_relationships.tsv"
  ),
  file.path(
    OUT_DIR,
    "M3_6_exact_label_permutation_summary.tsv"
  ),
  file.path(
    OUT_DIR,
    "M3_6_balanced_relationship_preservation_summary.tsv"
  ),
  file.path(
    OUT_DIR,
    "M3_6_rank_reorganization_summary.tsv"
  ),
  file.path(
    OUT_DIR,
    "M3_6_PT_vs_HM_cross_cancer_distance_relationship.png"
  ),
  file.path(
    OUT_DIR,
    "M3_6_cross_cancer_distance_rank_reorganization.png"
  ),
  file.path(
    OUT_DIR,
    "M3_6_exact_label_permutation_distribution.png"
  ),
  file.path(
    OUT_DIR,
    "M3_6_balanced_relationship_preservation_distribution.png"
  )
)

writeLines(
  report_lines,
  con = file.path(
    OUT_DIR,
    "M3_6_cross_cancer_relationship_reorganization_report.txt"
  ),
  useBytes = TRUE
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(
    OUT_DIR,
    "M3_6_sessionInfo.txt"
  ),
  useBytes = TRUE
)

cat("\nM3.6 completed successfully.\n")
cat("Output directory:\n", OUT_DIR, "\n")
