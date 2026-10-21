# ============================================================
# M3.3 — Patient-balanced Full-8 cross-cancer SE comparison
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
#
# Biological question
# -------------------
# M3.2 showed that cross-cancer Aitchison distances were descriptively
# larger in HM than PT. Because PT/HM patient numbers are imbalanced
# within several cancer types, this step asks:
#
#   Does the same cross-cancer pattern remain after balancing the
#   number of PT and HM patients within each cancer type?
#
# Analysis principles
# -------------------
# - Full-8 only.
# - Patient remains the biological unit.
# - No cell/sample weighting.
# - Frozen patient-level SE1-SE9 CLR coordinates from M3.1.
# - Within each cancer, n_balanced = min(n_PT, n_HM).
# - The smaller status group is kept intact.
# - The larger status group is randomly downsampled WITHOUT replacement.
# - Cancer/status centroids are recalculated as patient-equal CLR means.
# - No new score/index is created.
# - This is a ROBUSTNESS / BALANCING analysis, not a formal null test.
# - No permutation P value, PERMANOVA, Core-6, or study sensitivity here.
#
# Main outputs
# ------------
# 1. Balance design for each cancer
# 2. Iteration-level PT/HM cross-cancer distance summaries
# 3. Cancer-pair-level balanced distance summaries
# 4. Figures showing whether the M3.2 pattern persists after balancing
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
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_3_patient_balanced"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PATIENT_FILE <- file.path(M3_1_DIR, "M3_1_patient_full8_CLR.tsv")

FULL8 <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET")
SE_COLS <- paste0("SE", 1:9)

N_ITER <- 10000L
SEED <- 20260813L

# ------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------

assert_true <- function(x, msg) {
  if (!isTRUE(x)) stop(msg, call. = FALSE)
}

centroid_vec <- function(dt) {
  colMeans(as.matrix(dt[, ..SE_COLS]))
}

cross_cancer_distances <- function(centroid_mat) {
  # In CLR space, Euclidean distance = Aitchison distance.
  as.matrix(dist(centroid_mat, method = "euclidean"))
}

upper_values <- function(mat) {
  mat[upper.tri(mat)]
}

pair_table_from_mats <- function(d_pt, d_hm, iteration) {
  out <- vector("list", 28L)
  idx <- 1L

  for (i in seq_len(length(FULL8) - 1L)) {
    for (j in (i + 1L):length(FULL8)) {
      c1 <- FULL8[i]
      c2 <- FULL8[j]

      out[[idx]] <- data.table(
        Iteration = iteration,
        Cancer1 = c1,
        Cancer2 = c2,
        Pair = paste(c1, c2, sep = "–"),
        D_PT = d_pt[c1, c2],
        D_HM = d_hm[c1, c2],
        Delta_HM_minus_PT = d_hm[c1, c2] - d_pt[c1, c2]
      )
      idx <- idx + 1L
    }
  }

  rbindlist(out)
}

# ------------------------------------------------------------
# 2. Read and verify frozen Full-8 patient CLR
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

clr_mat <- as.matrix(patient[, ..SE_COLS])
storage.mode(clr_mat) <- "double"

assert_true(!anyNA(clr_mat), "Patient CLR contains NA values.")
assert_true(
  max(abs(rowSums(clr_mat))) < 1e-10,
  "CLR rows do not sum approximately to zero."
)

# Verify one row per cancer/patient/status.
key_check <- patient[, .N, by = .(CancerType, PatientID, DiseaseStatus)]
assert_true(
  all(key_check$N == 1L),
  "Duplicate CancerType + PatientID + DiseaseStatus rows detected."
)

# ------------------------------------------------------------
# 3. Freeze the balancing design
# ------------------------------------------------------------

cat("Freezing within-cancer PT/HM balancing design ...\n")

balance_design <- patient[, .(
  nPatients = uniqueN(PatientID)
), by = .(CancerType, DiseaseStatus)]

balance_wide <- dcast(
  balance_design,
  CancerType ~ DiseaseStatus,
  value.var = "nPatients",
  fill = 0
)

setnames(balance_wide, old = c("PT", "HM"), new = c("nPT", "nHM"))

balance_wide[, nBalanced := pmin(nPT, nHM)]
balance_wide[, DownsamplePT := nPT > nBalanced]
balance_wide[, DownsampleHM := nHM > nBalanced]
balance_wide[, CancerOrder := match(CancerType, FULL8)]
setorder(balance_wide, CancerOrder)
balance_wide[, CancerOrder := NULL]

assert_true(
  identical(balance_wide$CancerType, FULL8),
  "Cancer order mismatch in balance design."
)

assert_true(
  all(balance_wide$nBalanced >= 1L),
  "Every Full-8 cancer must have at least one PT and one HM patient."
)

fwrite(
  balance_wide,
  file.path(OUT_DIR, "M3_3_patient_balance_design.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 4. Original unbalanced Full-8 reference
# ------------------------------------------------------------

cat("Calculating original Full-8 reference structure ...\n")

make_centroid_matrix <- function(dt) {
  cent <- dt[, lapply(.SD, mean),
             by = .(CancerType, DiseaseStatus),
             .SDcols = SE_COLS]

  out <- list()

  for (st in c("PT", "HM")) {
    x <- cent[DiseaseStatus == st]
    x[, CancerOrder := match(CancerType, FULL8)]
    setorder(x, CancerOrder)

    m <- as.matrix(x[, ..SE_COLS])
    rownames(m) <- x$CancerType
    storage.mode(m) <- "double"

    out[[st]] <- m
  }

  out
}

orig_cent <- make_centroid_matrix(patient)
orig_d_pt <- cross_cancer_distances(orig_cent$PT)
orig_d_hm <- cross_cancer_distances(orig_cent$HM)

orig_pt_vals <- upper_values(orig_d_pt)
orig_hm_vals <- upper_values(orig_d_hm)

original_summary <- data.table(
  MeanDistance_PT = mean(orig_pt_vals),
  MeanDistance_HM = mean(orig_hm_vals),
  DeltaMean_HM_minus_PT = mean(orig_hm_vals) - mean(orig_pt_vals),
  MedianDistance_PT = median(orig_pt_vals),
  MedianDistance_HM = median(orig_hm_vals),
  DeltaMedian_HM_minus_PT = median(orig_hm_vals) - median(orig_pt_vals),
  nPairs_HM_Greater = sum(orig_hm_vals > orig_pt_vals),
  nPairs_HM_Lower = sum(orig_hm_vals < orig_pt_vals)
)

fwrite(
  original_summary,
  file.path(OUT_DIR, "M3_3_original_unbalanced_reference.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 5. Patient-balanced repeated downsampling
# ------------------------------------------------------------

cat(
  "Running ", format(N_ITER, big.mark = ","),
  " patient-balanced iterations ...\n",
  sep = ""
)

set.seed(SEED)

# Pre-split patient rows to avoid repeated filtering overhead.
split_dt <- list()
for (ca in FULL8) {
  split_dt[[ca]] <- list(
    PT = patient[CancerType == ca & DiseaseStatus == "PT"],
    HM = patient[CancerType == ca & DiseaseStatus == "HM"]
  )
}

iteration_summary <- vector("list", N_ITER)
pair_results <- vector("list", N_ITER)

for (iter in seq_len(N_ITER)) {

  pt_centroids <- matrix(
    NA_real_,
    nrow = length(FULL8),
    ncol = length(SE_COLS),
    dimnames = list(FULL8, SE_COLS)
  )

  hm_centroids <- matrix(
    NA_real_,
    nrow = length(FULL8),
    ncol = length(SE_COLS),
    dimnames = list(FULL8, SE_COLS)
  )

  for (ca in FULL8) {

    n_bal <- balance_wide[CancerType == ca, nBalanced]

    pt_dt <- split_dt[[ca]]$PT
    hm_dt <- split_dt[[ca]]$HM

    # Keep the smaller/equal group intact; randomly downsample only if larger.
    if (nrow(pt_dt) > n_bal) {
      pt_idx <- sample.int(nrow(pt_dt), size = n_bal, replace = FALSE)
      pt_use <- pt_dt[pt_idx]
    } else {
      pt_use <- pt_dt
    }

    if (nrow(hm_dt) > n_bal) {
      hm_idx <- sample.int(nrow(hm_dt), size = n_bal, replace = FALSE)
      hm_use <- hm_dt[hm_idx]
    } else {
      hm_use <- hm_dt
    }

    pt_centroids[ca, ] <- centroid_vec(pt_use)
    hm_centroids[ca, ] <- centroid_vec(hm_use)
  }

  d_pt <- cross_cancer_distances(pt_centroids)
  d_hm <- cross_cancer_distances(hm_centroids)

  pt_vals <- upper_values(d_pt)
  hm_vals <- upper_values(d_hm)

  iteration_summary[[iter]] <- data.table(
    Iteration = iter,
    MeanDistance_PT = mean(pt_vals),
    MeanDistance_HM = mean(hm_vals),
    DeltaMean_HM_minus_PT = mean(hm_vals) - mean(pt_vals),
    MedianDistance_PT = median(pt_vals),
    MedianDistance_HM = median(hm_vals),
    DeltaMedian_HM_minus_PT = median(hm_vals) - median(pt_vals),
    nPairs_HM_Greater = sum(hm_vals > pt_vals),
    nPairs_HM_Lower = sum(hm_vals < pt_vals)
  )

  pair_results[[iter]] <- pair_table_from_mats(d_pt, d_hm, iter)

  if (iter %% 1000L == 0L) {
    cat("  completed ", iter, " / ", N_ITER, "\n", sep = "")
  }
}

iteration_summary <- rbindlist(iteration_summary)
pair_results <- rbindlist(pair_results)

fwrite(
  iteration_summary,
  file.path(OUT_DIR, "M3_3_balanced_iteration_summary.tsv.gz"),
  sep = "\t"
)

# Full 280,000-row pair table is useful for reproducibility.
fwrite(
  pair_results,
  file.path(OUT_DIR, "M3_3_balanced_pairwise_iterations.tsv.gz"),
  sep = "\t"
)

# ------------------------------------------------------------
# 6. Summarize balanced results
# ------------------------------------------------------------

cat("Summarizing balanced results ...\n")

overall_summary <- data.table(
  Metric = c(
    "MeanDistance_PT",
    "MeanDistance_HM",
    "DeltaMean_HM_minus_PT",
    "MedianDistance_PT",
    "MedianDistance_HM",
    "DeltaMedian_HM_minus_PT",
    "nPairs_HM_Greater",
    "nPairs_HM_Lower"
  ),
  Median = c(
    median(iteration_summary$MeanDistance_PT),
    median(iteration_summary$MeanDistance_HM),
    median(iteration_summary$DeltaMean_HM_minus_PT),
    median(iteration_summary$MedianDistance_PT),
    median(iteration_summary$MedianDistance_HM),
    median(iteration_summary$DeltaMedian_HM_minus_PT),
    median(iteration_summary$nPairs_HM_Greater),
    median(iteration_summary$nPairs_HM_Lower)
  ),
  Q025 = c(
    quantile(iteration_summary$MeanDistance_PT, 0.025),
    quantile(iteration_summary$MeanDistance_HM, 0.025),
    quantile(iteration_summary$DeltaMean_HM_minus_PT, 0.025),
    quantile(iteration_summary$MedianDistance_PT, 0.025),
    quantile(iteration_summary$MedianDistance_HM, 0.025),
    quantile(iteration_summary$DeltaMedian_HM_minus_PT, 0.025),
    quantile(iteration_summary$nPairs_HM_Greater, 0.025),
    quantile(iteration_summary$nPairs_HM_Lower, 0.025)
  ),
  Q975 = c(
    quantile(iteration_summary$MeanDistance_PT, 0.975),
    quantile(iteration_summary$MeanDistance_HM, 0.975),
    quantile(iteration_summary$DeltaMean_HM_minus_PT, 0.975),
    quantile(iteration_summary$MedianDistance_PT, 0.975),
    quantile(iteration_summary$MedianDistance_HM, 0.975),
    quantile(iteration_summary$DeltaMedian_HM_minus_PT, 0.975),
    quantile(iteration_summary$nPairs_HM_Greater, 0.975),
    quantile(iteration_summary$nPairs_HM_Lower, 0.975)
  )
)

fwrite(
  overall_summary,
  file.path(OUT_DIR, "M3_3_balanced_overall_summary.tsv"),
  sep = "\t"
)

pair_summary <- pair_results[, .(
  Median_D_PT = median(D_PT),
  Q025_D_PT = quantile(D_PT, 0.025),
  Q975_D_PT = quantile(D_PT, 0.975),

  Median_D_HM = median(D_HM),
  Q025_D_HM = quantile(D_HM, 0.025),
  Q975_D_HM = quantile(D_HM, 0.975),

  Median_Delta = median(Delta_HM_minus_PT),
  Q025_Delta = quantile(Delta_HM_minus_PT, 0.025),
  Q975_Delta = quantile(Delta_HM_minus_PT, 0.975),

  Proportion_Delta_Positive = mean(Delta_HM_minus_PT > 0),
  Proportion_Delta_Negative = mean(Delta_HM_minus_PT < 0)
), by = .(Cancer1, Cancer2, Pair)]

pair_summary[, PairOrder := match(Cancer1, FULL8) * 100 + match(Cancer2, FULL8)]
setorder(pair_summary, PairOrder)
pair_summary[, PairOrder := NULL]

fwrite(
  pair_summary,
  file.path(OUT_DIR, "M3_3_balanced_pairwise_summary.tsv"),
  sep = "\t"
)

# Per-cancer summary: average distance to the other seven cancer types
# within each balanced iteration.
per_cancer_iter <- rbindlist(lapply(FULL8, function(ca) {

  x <- pair_results[Cancer1 == ca | Cancer2 == ca]

  x[, .(
    MeanDistance_PT = mean(D_PT),
    MeanDistance_HM = mean(D_HM),
    DeltaMean_HM_minus_PT = mean(Delta_HM_minus_PT),
    nPairs_HM_Greater = sum(Delta_HM_minus_PT > 0),
    nPairs_HM_Lower = sum(Delta_HM_minus_PT < 0)
  ), by = Iteration][, CancerType := ca]
}))

per_cancer_summary <- per_cancer_iter[, .(
  Median_MeanDistance_PT = median(MeanDistance_PT),
  Median_MeanDistance_HM = median(MeanDistance_HM),
  Median_DeltaMean = median(DeltaMean_HM_minus_PT),
  Q025_DeltaMean = quantile(DeltaMean_HM_minus_PT, 0.025),
  Q975_DeltaMean = quantile(DeltaMean_HM_minus_PT, 0.975),
  Proportion_Iterations_Delta_Positive = mean(DeltaMean_HM_minus_PT > 0),
  Median_nPairs_HM_Greater = median(nPairs_HM_Greater)
), by = CancerType]

per_cancer_summary[, CancerOrder := match(CancerType, FULL8)]
setorder(per_cancer_summary, CancerOrder)
per_cancer_summary[, CancerOrder := NULL]

fwrite(
  per_cancer_summary,
  file.path(OUT_DIR, "M3_3_balanced_per_cancer_summary.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 7. Figures
# ------------------------------------------------------------

cat("Generating M3.3 figures ...\n")

# 7.1 Distribution of overall balanced mean-distance difference.
p_delta <- ggplot(
  iteration_summary,
  aes(x = DeltaMean_HM_minus_PT)
) +
  geom_histogram(bins = 50, fill = "grey75", color = "white") +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.7) +
  geom_vline(
    xintercept = original_summary$DeltaMean_HM_minus_PT,
    linewidth = 0.8
  ) +
  labs(
    x = "Mean cross-cancer distance: HM - PT",
    y = "Balanced iterations",
    title = "Patient-balanced cross-cancer distance difference",
    subtitle = paste0(
      "Full-8; ", format(N_ITER, big.mark = ","),
      " repeated within-cancer downsampling iterations"
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(OUT_DIR, "M3_3_balanced_delta_mean_distribution.pdf"),
  p_delta,
  width = 7.0, height = 5.5, units = "in"
)

ggsave(
  file.path(OUT_DIR, "M3_3_balanced_delta_mean_distribution.png"),
  p_delta,
  width = 7.0, height = 5.5, units = "in", dpi = 320
)

# 7.2 Pair-level median delta with 95% resampling interval.
pair_plot_dt <- copy(pair_summary)
pair_plot_dt[, Pair := factor(Pair, levels = Pair[order(Median_Delta)])]

p_pair <- ggplot(
  pair_plot_dt,
  aes(x = Median_Delta, y = Pair)
) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.6) +
  geom_errorbarh(
    aes(xmin = Q025_Delta, xmax = Q975_Delta),
    height = 0.18,
    linewidth = 0.5
  ) +
  geom_point(size = 2.2) +
  labs(
    x = "Balanced Aitchison distance change (HM - PT)",
    y = NULL,
    title = "Cross-cancer pairwise changes after patient balancing"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(OUT_DIR, "M3_3_balanced_pairwise_delta_forest.pdf"),
  p_pair,
  width = 7.5, height = 8.0, units = "in"
)

ggsave(
  file.path(OUT_DIR, "M3_3_balanced_pairwise_delta_forest.png"),
  p_pair,
  width = 7.5, height = 8.0, units = "in", dpi = 320
)

# 7.3 Per-cancer mean distance change to the other seven cancers.
pc_plot <- copy(per_cancer_summary)
pc_plot[, CancerType := factor(CancerType, levels = rev(FULL8))]

p_pc <- ggplot(
  pc_plot,
  aes(x = Median_DeltaMean, y = CancerType)
) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.6) +
  geom_errorbarh(
    aes(xmin = Q025_DeltaMean, xmax = Q975_DeltaMean),
    height = 0.18,
    linewidth = 0.6
  ) +
  geom_point(size = 2.6) +
  labs(
    x = "Mean distance to other cancers: HM - PT",
    y = NULL,
    title = "Cancer-level cross-cancer distance change after balancing"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(OUT_DIR, "M3_3_balanced_per_cancer_distance_change.pdf"),
  p_pc,
  width = 7.0, height = 5.5, units = "in"
)

ggsave(
  file.path(OUT_DIR, "M3_3_balanced_per_cancer_distance_change.png"),
  p_pc,
  width = 7.0, height = 5.5, units = "in", dpi = 320
)

# ------------------------------------------------------------
# 8. Report
# ------------------------------------------------------------

prop_delta_positive <- mean(iteration_summary$DeltaMean_HM_minus_PT > 0)
prop_delta_negative <- mean(iteration_summary$DeltaMean_HM_minus_PT < 0)

median_delta <- median(iteration_summary$DeltaMean_HM_minus_PT)
q_delta <- quantile(iteration_summary$DeltaMean_HM_minus_PT, c(0.025, 0.975))

median_pairs_greater <- median(iteration_summary$nPairs_HM_Greater)
q_pairs_greater <- quantile(iteration_summary$nPairs_HM_Greater, c(0.025, 0.975))

report_lines <- c(
  "M3.3 — Patient-balanced Full-8 cross-cancer SE comparison",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
  "",
  "BIOLOGICAL QUESTION",
  "Does the M3.2 cross-cancer distance pattern remain after balancing PT and HM patient numbers within each cancer type?",
  "",
  "SCOPE",
  "- Full-8 only.",
  "- Frozen patient-level SE1-SE9 CLR coordinates from M3.1.",
  "- Patient is the biological unit.",
  "- Within each cancer, nBalanced = min(nPT, nHM).",
  "- The smaller/equal status group is retained intact.",
  "- Only the larger status group is randomly downsampled without replacement.",
  paste0("- Number of repeated balanced iterations: ", format(N_ITER, big.mark = ",")),
  paste0("- Random seed: ", SEED),
  "- No permutation P value, PERMANOVA, Core-6, or study sensitivity was performed.",
  "- The proportion of iterations with positive/negative delta is a robustness frequency, not a formal P value.",
  "",
  "BALANCE DESIGN",
  capture.output(print(balance_wide)),
  "",
  "ORIGINAL FULL-8 REFERENCE",
  paste0("- Mean PT cross-cancer distance: ",
         sprintf("%.4f", original_summary$MeanDistance_PT)),
  paste0("- Mean HM cross-cancer distance: ",
         sprintf("%.4f", original_summary$MeanDistance_HM)),
  paste0("- Mean HM-PT distance difference: ",
         sprintf("%.4f", original_summary$DeltaMean_HM_minus_PT)),
  paste0("- Pairs with HM > PT distance: ",
         original_summary$nPairs_HM_Greater, "/28"),
  paste0("- Pairs with HM < PT distance: ",
         original_summary$nPairs_HM_Lower, "/28"),
  "",
  "PATIENT-BALANCED RESULT",
  paste0("- Median balanced mean-distance difference (HM-PT): ",
         sprintf("%.4f", median_delta)),
  paste0("- 2.5%-97.5% resampling range: ",
         sprintf("%.4f", q_delta[1]), " to ", sprintf("%.4f", q_delta[2])),
  paste0("- Proportion of balanced iterations with HM mean distance > PT: ",
         sprintf("%.4f", prop_delta_positive)),
  paste0("- Proportion of balanced iterations with HM mean distance < PT: ",
         sprintf("%.4f", prop_delta_negative)),
  paste0("- Median number of the 28 cancer pairs with HM distance > PT: ",
         sprintf("%.1f", median_pairs_greater)),
  paste0("- 2.5%-97.5% range for number of pairs with HM distance > PT: ",
         sprintf("%.1f", q_pairs_greater[1]), " to ",
         sprintf("%.1f", q_pairs_greater[2])),
  "",
  "INTERPRETATION BOUNDARY",
  "- This analysis evaluates whether unequal PT/HM patient counts can explain the descriptive M3.2 structure.",
  "- It does not by itself establish statistical significance under a null hypothesis.",
  "- If the HM>PT pattern remains stable after balancing, sample-size imbalance is unlikely to be the main explanation.",
  "- If the pattern collapses or changes direction, the original M3.2 result should not be interpreted biologically before further analysis.",
  "",
  "KEY OUTPUTS",
  file.path(OUT_DIR, "M3_3_patient_balance_design.tsv"),
  file.path(OUT_DIR, "M3_3_balanced_overall_summary.tsv"),
  file.path(OUT_DIR, "M3_3_balanced_pairwise_summary.tsv"),
  file.path(OUT_DIR, "M3_3_balanced_per_cancer_summary.tsv"),
  file.path(OUT_DIR, "M3_3_balanced_delta_mean_distribution.png"),
  file.path(OUT_DIR, "M3_3_balanced_pairwise_delta_forest.png"),
  file.path(OUT_DIR, "M3_3_balanced_per_cancer_distance_change.png")
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "M3_3_patient_balanced_report.txt"),
  useBytes = TRUE
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(OUT_DIR, "M3_3_sessionInfo.txt"),
  useBytes = TRUE
)

cat("\nM3.3 completed successfully.\n")
cat("Output directory:\n", OUT_DIR, "\n")
