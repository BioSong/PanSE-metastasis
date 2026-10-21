# ============================================================
# M3.2 — Cross-cancer SE structure in PT and liver metastasis
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
#
# Biological question
# -------------------
# Do different cancer types become more similar in SE composition
# after liver metastasis?
#
# This step is DESCRIPTIVE ONLY:
#   - Full-8 only
#   - no permutation
#   - no P values
#   - no PERMANOVA
#   - no Core-6 / shared-dataset sensitivity yet
#   - no new composite score/index
#
# Main objects
# ------------
# 1) Cancer-type PT and HM centroids in SE1-SE9 CLR space
# 2) Pairwise Aitchison distances among cancer types in PT and HM
# 3) Change in each cross-cancer pairwise distance (HM - PT)
# 4) Low-dimensional visualization of the 16 cancer/status centroids
#
# Aitchison distance in CLR space = Euclidean distance.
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
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_2_cross_cancer_structure"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

PATIENT_FILE <- file.path(M3_1_DIR, "M3_1_patient_full8_CLR.tsv")
CENTROID_FILE <- file.path(M3_1_DIR, "M3_1_cancer_status_centroids.tsv")

FULL8 <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET")
SE_COLS <- paste0("SE", 1:9)

# ------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------

assert_true <- function(x, msg) {
  if (!isTRUE(x)) stop(msg, call. = FALSE)
}

make_pair_key <- function(a, b) {
  ifelse(a < b, paste(a, b, sep = "__"), paste(b, a, sep = "__"))
}

distance_matrix_to_long <- function(mat, status) {
  dt <- as.data.table(as.table(mat))
  setnames(dt, c("Cancer1", "Cancer2", "AitchisonDistance"))
  dt[, DiseaseStatus := status]
  dt[]
}

make_distance_heatmap <- function(mat, title_text, file_pdf, file_png,
                                  limits = NULL, midpoint = NULL) {
  dt <- as.data.table(as.table(mat))
  setnames(dt, c("Cancer1", "Cancer2", "Value"))

  dt[, Cancer1 := factor(Cancer1, levels = FULL8)]
  dt[, Cancer2 := factor(Cancer2, levels = rev(FULL8))]

  p <- ggplot(dt, aes(x = Cancer1, y = Cancer2, fill = Value)) +
    geom_tile(linewidth = 0.3, color = "white") +
    geom_text(
      aes(label = ifelse(as.character(Cancer1) == as.character(Cancer2),
                         "", sprintf("%.2f", Value))),
      size = 3.0
    ) +
    labs(
      x = NULL,
      y = NULL,
      title = title_text
    ) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.title = element_text(face = "bold"),
      legend.title = element_blank()
    )

  if (is.null(midpoint)) {
    if (is.null(limits)) {
      p <- p + scale_fill_gradient(low = "#F7FBFF", high = "#08306B")
    } else {
      p <- p + scale_fill_gradient(
        low = "#F7FBFF", high = "#08306B",
        limits = limits, oob = scales::squish
      )
    }
  } else {
    max_abs <- max(abs(mat), na.rm = TRUE)
    if (!is.null(limits)) max_abs <- max(abs(limits))
    p <- p + scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = midpoint,
      limits = c(-max_abs, max_abs),
      oob = scales::squish
    )
  }

  ggsave(file_pdf, p, width = 7.2, height = 6.4, units = "in")
  ggsave(file_png, p, width = 7.2, height = 6.4, units = "in", dpi = 320)

  invisible(p)
}

# ------------------------------------------------------------
# 2. Read frozen M3.1 inputs
# ------------------------------------------------------------

cat("Reading frozen M3.1 Full-8 inputs ...\n")

assert_true(file.exists(PATIENT_FILE), paste("Missing:", PATIENT_FILE))
assert_true(file.exists(CENTROID_FILE), paste("Missing:", CENTROID_FILE))

patient <- fread(PATIENT_FILE)
centroid <- fread(CENTROID_FILE)

required_patient <- c("CancerType", "PatientID", "DiseaseStatus", SE_COLS)
required_centroid <- c("CancerType", "DiseaseStatus", SE_COLS)

assert_true(
  all(required_patient %in% names(patient)),
  paste("Patient file missing columns:",
        paste(setdiff(required_patient, names(patient)), collapse = ", "))
)

assert_true(
  all(required_centroid %in% names(centroid)),
  paste("Centroid file missing columns:",
        paste(setdiff(required_centroid, names(centroid)), collapse = ", "))
)

patient <- patient[
  CancerType %in% FULL8 &
    DiseaseStatus %in% c("PT", "HM")
]

centroid <- centroid[
  CancerType %in% FULL8 &
    DiseaseStatus %in% c("PT", "HM")
]

# Use fixed cancer/status order.
patient[, CancerType := factor(CancerType, levels = FULL8)]
patient[, DiseaseStatus := factor(DiseaseStatus, levels = c("PT", "HM"))]

centroid[, CancerType := factor(CancerType, levels = FULL8)]
centroid[, DiseaseStatus := factor(DiseaseStatus, levels = c("PT", "HM"))]

setorder(patient, CancerType, DiseaseStatus, PatientID)
setorder(centroid, CancerType, DiseaseStatus)

# ------------------------------------------------------------
# 3. Input integrity and centroid cross-check
# ------------------------------------------------------------

cat("Cross-checking cancer/status centroids against frozen patient CLR ...\n")

assert_true(
  nrow(centroid) == length(FULL8) * 2L,
  "Expected exactly 16 Full-8 cancer/status centroids."
)

status_check <- centroid[, .N, by = .(CancerType, DiseaseStatus)]
assert_true(
  all(status_check$N == 1L),
  "Each Full-8 cancer must have exactly one PT and one HM centroid."
)

patient_se_mat <- as.matrix(patient[, ..SE_COLS])
storage.mode(patient_se_mat) <- "double"

centroid_se_mat <- as.matrix(centroid[, ..SE_COLS])
storage.mode(centroid_se_mat) <- "double"

assert_true(!anyNA(patient_se_mat), "Patient CLR input contains NA values.")
assert_true(!anyNA(centroid_se_mat), "Centroid CLR input contains NA values.")

max_patient_clr_sum <- max(abs(rowSums(patient_se_mat)))
max_centroid_clr_sum <- max(abs(rowSums(centroid_se_mat)))

recalc <- patient[, lapply(.SD, mean), by = .(CancerType, DiseaseStatus), .SDcols = SE_COLS]
setorder(recalc, CancerType, DiseaseStatus)

centroid_compare <- merge(
  centroid[, c("CancerType", "DiseaseStatus", SE_COLS), with = FALSE],
  recalc,
  by = c("CancerType", "DiseaseStatus"),
  suffixes = c("_frozen", "_recalc"),
  sort = FALSE
)

max_centroid_diff <- 0
for (se in SE_COLS) {
  d <- abs(
    centroid_compare[[paste0(se, "_frozen")]] -
      centroid_compare[[paste0(se, "_recalc")]]
  )
  max_centroid_diff <- max(max_centroid_diff, d)
}

assert_true(
  max_centroid_diff < 1e-10,
  paste0(
    "Frozen cancer/status centroids do not match patient-equal means. ",
    "Max absolute difference = ", signif(max_centroid_diff, 6)
  )
)

# ------------------------------------------------------------
# 4. Build PT and HM centroid matrices
# ------------------------------------------------------------

cat("Calculating cross-cancer Aitchison distance structure ...\n")

make_status_matrix <- function(status) {
  x <- centroid[DiseaseStatus == status]
  setorder(x, CancerType)

  assert_true(
    identical(as.character(x$CancerType), FULL8),
    paste("Cancer order mismatch for status", status)
  )

  m <- as.matrix(x[, ..SE_COLS])
  rownames(m) <- as.character(x$CancerType)
  storage.mode(m) <- "double"
  m
}

pt_centroid <- make_status_matrix("PT")
hm_centroid <- make_status_matrix("HM")

D_PT <- as.matrix(dist(pt_centroid, method = "euclidean"))
D_HM <- as.matrix(dist(hm_centroid, method = "euclidean"))
D_DELTA <- D_HM - D_PT

diag(D_PT) <- 0
diag(D_HM) <- 0
diag(D_DELTA) <- 0

# ------------------------------------------------------------
# 5. Export distance matrices
# ------------------------------------------------------------

fwrite(
  data.table(CancerType = rownames(D_PT), D_PT),
  file.path(OUT_DIR, "M3_2_PT_cross_cancer_Aitchison_matrix.tsv"),
  sep = "\t"
)

fwrite(
  data.table(CancerType = rownames(D_HM), D_HM),
  file.path(OUT_DIR, "M3_2_HM_cross_cancer_Aitchison_matrix.tsv"),
  sep = "\t"
)

fwrite(
  data.table(CancerType = rownames(D_DELTA), D_DELTA),
  file.path(OUT_DIR, "M3_2_HM_minus_PT_distance_matrix.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 6. Unique cancer-pair table (28 pairs)
# ------------------------------------------------------------

pairs <- CJ(
  Cancer1 = FULL8,
  Cancer2 = FULL8,
  sorted = FALSE
)

pairs <- pairs[
  match(Cancer1, FULL8) < match(Cancer2, FULL8)
]

pairs[, D_PT := mapply(function(a, b) D_PT[a, b], Cancer1, Cancer2)]
pairs[, D_HM := mapply(function(a, b) D_HM[a, b], Cancer1, Cancer2)]
pairs[, Delta_HM_minus_PT := D_HM - D_PT]
pairs[, Ratio_HM_over_PT := fifelse(D_PT > 0, D_HM / D_PT, NA_real_)]
pairs[, DistanceDecreased := Delta_HM_minus_PT < 0]
pairs[, Pair := paste(Cancer1, Cancer2, sep = "–")]

fwrite(
  pairs,
  file.path(OUT_DIR, "M3_2_cross_cancer_pairwise_distance_changes.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 7. Per-cancer descriptive mean distance to the other 7 cancers
# ------------------------------------------------------------

per_cancer <- rbindlist(lapply(FULL8, function(ca) {
  others <- setdiff(FULL8, ca)

  pt_vals <- D_PT[ca, others]
  hm_vals <- D_HM[ca, others]

  data.table(
    CancerType = ca,
    MeanDistance_PT = mean(pt_vals),
    MeanDistance_HM = mean(hm_vals),
    MedianDistance_PT = median(pt_vals),
    MedianDistance_HM = median(hm_vals),
    DeltaMean_HM_minus_PT = mean(hm_vals) - mean(pt_vals),
    nOtherCancers = length(others),
    nPairsWithDecreasedDistance = sum(hm_vals < pt_vals)
  )
}))

per_cancer[, CancerOrder := match(CancerType, FULL8)]
setorder(per_cancer, CancerOrder)

fwrite(
  per_cancer,
  file.path(OUT_DIR, "M3_2_per_cancer_cross_cancer_distance_summary.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 8. PCA of the 16 cancer/status centroids
# ------------------------------------------------------------

cat("Running descriptive PCA of the 16 cancer/status centroids ...\n")

ord_dt <- copy(centroid)
ord_mat <- as.matrix(ord_dt[, ..SE_COLS])
storage.mode(ord_mat) <- "double"

pca <- prcomp(ord_mat, center = TRUE, scale. = FALSE)

pca_scores <- data.table(
  CancerType = as.character(ord_dt$CancerType),
  DiseaseStatus = as.character(ord_dt$DiseaseStatus),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

explained <- (pca$sdev^2) / sum(pca$sdev^2)
pc1_pct <- 100 * explained[1]
pc2_pct <- 100 * explained[2]

pca_loadings <- data.table(
  SE = rownames(pca$rotation),
  PC1 = pca$rotation[, 1],
  PC2 = pca$rotation[, 2]
)

fwrite(
  pca_scores,
  file.path(OUT_DIR, "M3_2_cancer_status_centroid_PCA_scores.tsv"),
  sep = "\t"
)

fwrite(
  pca_loadings,
  file.path(OUT_DIR, "M3_2_cancer_status_centroid_PCA_loadings.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 9. Figures
# ------------------------------------------------------------

cat("Generating descriptive M3.2 figures ...\n")

# 9.1 Same color scale for PT/HM distance matrices.
shared_max <- max(c(D_PT, D_HM), na.rm = TRUE)

make_distance_heatmap(
  D_PT,
  "PT: cross-cancer Aitchison distance",
  file.path(OUT_DIR, "M3_2_PT_distance_matrix.pdf"),
  file.path(OUT_DIR, "M3_2_PT_distance_matrix.png"),
  limits = c(0, shared_max)
)

make_distance_heatmap(
  D_HM,
  "HM: cross-cancer Aitchison distance",
  file.path(OUT_DIR, "M3_2_HM_distance_matrix.pdf"),
  file.path(OUT_DIR, "M3_2_HM_distance_matrix.png"),
  limits = c(0, shared_max)
)

make_distance_heatmap(
  D_DELTA,
  "HM - PT change in cross-cancer distance",
  file.path(OUT_DIR, "M3_2_distance_change_matrix.pdf"),
  file.path(OUT_DIR, "M3_2_distance_change_matrix.png"),
  midpoint = 0
)

# 9.2 PCA: cancer/status centroids.
p_pca <- ggplot(
  pca_scores,
  aes(x = PC1, y = PC2)
) +
  geom_line(
    aes(group = CancerType),
    linewidth = 0.55,
    alpha = 0.65
  ) +
  geom_point(
    aes(shape = DiseaseStatus, fill = CancerType),
    size = 4.0,
    stroke = 0.8
  ) +
  geom_text(
    aes(label = CancerType),
    size = 3.2,
    vjust = -1.0,
    check_overlap = TRUE
  ) +
  scale_shape_manual(values = c(PT = 21, HM = 24)) +
  labs(
    x = sprintf("PC1 (%.1f%%)", pc1_pct),
    y = sprintf("PC2 (%.1f%%)", pc2_pct),
    title = "Cancer-type centroids in SE compositional space",
    shape = "Status",
    fill = "Cancer type"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(
  file.path(OUT_DIR, "M3_2_cancer_status_centroid_PCA.pdf"),
  p_pca,
  width = 8.0, height = 6.4, units = "in"
)

ggsave(
  file.path(OUT_DIR, "M3_2_cancer_status_centroid_PCA.png"),
  p_pca,
  width = 8.0, height = 6.4, units = "in", dpi = 320
)

# 9.3 Descriptive paired-distance plot for all 28 cancer pairs.
pair_long <- melt(
  pairs[, .(Pair, D_PT, D_HM)],
  id.vars = "Pair",
  variable.name = "Status",
  value.name = "AitchisonDistance"
)

pair_long[, Status := factor(Status, levels = c("D_PT", "D_HM"),
                             labels = c("PT", "HM"))]

pair_order <- pairs[order(Delta_HM_minus_PT), Pair]
pair_long[, Pair := factor(Pair, levels = pair_order)]

p_pairs <- ggplot(
  pair_long,
  aes(x = Status, y = AitchisonDistance, group = Pair)
) +
  geom_line(alpha = 0.45, linewidth = 0.5) +
  geom_point(size = 1.8) +
  labs(
    x = NULL,
    y = "Cross-cancer Aitchison distance",
    title = "PT-to-HM change across 28 cancer-type pairs"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "none"
  )

ggsave(
  file.path(OUT_DIR, "M3_2_28_cancer_pair_distance_change.pdf"),
  p_pairs,
  width = 5.2, height = 6.0, units = "in"
)

ggsave(
  file.path(OUT_DIR, "M3_2_28_cancer_pair_distance_change.png"),
  p_pairs,
  width = 5.2, height = 6.0, units = "in", dpi = 320
)

# ------------------------------------------------------------
# 10. Descriptive summary report
# ------------------------------------------------------------

upper_idx <- upper.tri(D_PT)

pt_vals <- D_PT[upper_idx]
hm_vals <- D_HM[upper_idx]
delta_vals <- D_DELTA[upper_idx]

summary_lines <- c(
  "M3.2 — Cross-cancer SE structure (descriptive Full-8 analysis)",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
  "",
  "SCOPE",
  "- Full-8 only.",
  "- Patient-level frozen CLR coordinates from M3.1.",
  "- Cancer/status centroids are patient-equal means.",
  "- Aitchison distance is calculated as Euclidean distance in CLR space.",
  "- No permutation, P value, PERMANOVA, Core-6, or study-based sensitivity analysis was performed.",
  "- No new score/index was created.",
  "",
  "INPUT INTEGRITY",
  paste0("- Full-8 patient-status units: ", nrow(patient)),
  paste0("- Cancer/status centroids: ", nrow(centroid)),
  paste0("- Maximum |patient CLR sum|: ", signif(max_patient_clr_sum, 6)),
  paste0("- Maximum |centroid CLR sum|: ", signif(max_centroid_clr_sum, 6)),
  paste0("- Max centroid difference vs patient-equal reconstruction: ",
         signif(max_centroid_diff, 6)),
  "",
  "DESCRIPTIVE CROSS-CANCER DISTANCE SUMMARY",
  paste0("- Number of unique cancer pairs: ", length(pt_vals)),
  paste0("- Mean PT cross-cancer distance: ", sprintf("%.4f", mean(pt_vals))),
  paste0("- Mean HM cross-cancer distance: ", sprintf("%.4f", mean(hm_vals))),
  paste0("- Mean HM-PT distance change: ", sprintf("%.4f", mean(delta_vals))),
  paste0("- Median PT cross-cancer distance: ", sprintf("%.4f", median(pt_vals))),
  paste0("- Median HM cross-cancer distance: ", sprintf("%.4f", median(hm_vals))),
  paste0("- Median HM-PT distance change: ", sprintf("%.4f", median(delta_vals))),
  paste0("- Cancer pairs with lower distance in HM: ",
         sum(delta_vals < 0), "/", length(delta_vals)),
  paste0("- Cancer pairs with higher distance in HM: ",
         sum(delta_vals > 0), "/", length(delta_vals)),
  paste0("- Cancer pairs unchanged: ",
         sum(abs(delta_vals) < .Machine$double.eps^0.5), "/", length(delta_vals)),
  "",
  "CENTROID PCA",
  paste0("- PC1 explained variance: ", sprintf("%.2f%%", pc1_pct)),
  paste0("- PC2 explained variance: ", sprintf("%.2f%%", pc2_pct)),
  "",
  "INTERPRETATION BOUNDARY",
  "- This step describes the cross-cancer structure only.",
  "- A predominance of negative HM-PT pairwise distance changes would be visually consistent with increased HM similarity, but is not formal evidence of convergence.",
  "- The 28 cancer-pair distances are not independent observations and must not be tested with an ordinary paired Wilcoxon test.",
  "- Formal Full-8 inference should be performed in M3.3 using a cancer-level null framework.",
  "",
  "KEY OUTPUTS",
  file.path(OUT_DIR, "M3_2_cross_cancer_pairwise_distance_changes.tsv"),
  file.path(OUT_DIR, "M3_2_per_cancer_cross_cancer_distance_summary.tsv"),
  file.path(OUT_DIR, "M3_2_PT_cross_cancer_Aitchison_matrix.tsv"),
  file.path(OUT_DIR, "M3_2_HM_cross_cancer_Aitchison_matrix.tsv"),
  file.path(OUT_DIR, "M3_2_HM_minus_PT_distance_matrix.tsv"),
  file.path(OUT_DIR, "M3_2_cancer_status_centroid_PCA_scores.tsv"),
  file.path(OUT_DIR, "M3_2_distance_change_matrix.pdf"),
  file.path(OUT_DIR, "M3_2_cancer_status_centroid_PCA.pdf"),
  file.path(OUT_DIR, "M3_2_28_cancer_pair_distance_change.pdf")
)

writeLines(
  summary_lines,
  con = file.path(OUT_DIR, "M3_2_cross_cancer_structure_report.txt"),
  useBytes = TRUE
)

# ------------------------------------------------------------
# 11. Session info
# ------------------------------------------------------------

writeLines(
  capture.output(sessionInfo()),
  con = file.path(OUT_DIR, "M3_2_sessionInfo.txt"),
  useBytes = TRUE
)

cat("\nM3.2 completed successfully.\n")
cat("Output directory:\n", OUT_DIR, "\n")
