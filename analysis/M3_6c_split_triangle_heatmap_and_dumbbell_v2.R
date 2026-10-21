# ============================================================
# M3.6c — Compact visualization of PT vs HM cross-cancer relationships
#
# Project:
# Pan-cancer spatial ecotype rewiring during metastatic progression
#
# Purpose
# -------
# Improve the visual comparison of cancer-cancer SE-compositional
# relationships between PT and HM.
#
# Main outputs
# ------------
# 1) Split-triangle heatmap
#      lower triangle = PT
#      upper triangle = HM
#      same Aitchison-distance color scale
#
# 2) Upper-triangle delta heatmap
#      HM - PT
#
# 3) Optional dumbbell plot
#      one row per cancer pair
#      PT and HM distances connected directly
#
# Notes
# -----
# - Full-8 only.
# - Uses frozen M3.1 cancer/status centroids.
# - Complete SE1-SE9 composition remains the research object.
# - Aitchison distance = Euclidean distance in CLR space.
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
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_6_relationship_reorganization_visual_v2"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

CENTROID_FILE <- file.path(
  M3_1_DIR,
  "M3_1_cancer_status_centroids.tsv"
)

FULL8 <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

SE_COLS <- paste0("SE", 1:9)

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
        Distance_PT = d_pt[c1, c2],
        Distance_HM = d_hm[c1, c2]
      )
      k <- k + 1L
    }
  }

  dt <- rbindlist(out)
  dt[, Delta_HM_minus_PT := Distance_HM - Distance_PT]
  dt[, Rank_PT := rank(Distance_PT, ties.method = "average")]
  dt[, Rank_HM := rank(Distance_HM, ties.method = "average")]
  dt[, DeltaRank_HM_minus_PT := Rank_HM - Rank_PT]
  dt[, AbsoluteRankShift := abs(DeltaRank_HM_minus_PT)]
  dt[]
}

# ------------------------------------------------------------
# 2. Read frozen centroids and calculate distance matrices
# ------------------------------------------------------------

cat("Reading frozen M3.1 cancer/status centroids ...\n")

assert_true(
  file.exists(CENTROID_FILE),
  paste("Missing:", CENTROID_FILE)
)

centroid <- fread(CENTROID_FILE)

required_cols <- c("CancerType", "DiseaseStatus", SE_COLS)

assert_true(
  all(required_cols %in% names(centroid)),
  paste(
    "Centroid file missing columns:",
    paste(setdiff(required_cols, names(centroid)), collapse = ", ")
  )
)

centroid <- centroid[
  CancerType %in% FULL8 &
    DiseaseStatus %in% c("PT", "HM")
]

assert_true(
  nrow(centroid) == 16L,
  paste("Expected 16 Full-8 cancer/status centroids; found", nrow(centroid))
)

pt_centroid <- make_status_centroid_matrix(centroid, "PT")
hm_centroid <- make_status_centroid_matrix(centroid, "HM")

D_PT <- as.matrix(dist(pt_centroid, method = "euclidean"))
D_HM <- as.matrix(dist(hm_centroid, method = "euclidean"))

rownames(D_PT) <- colnames(D_PT) <- FULL8
rownames(D_HM) <- colnames(D_HM) <- FULL8

D_DELTA <- D_HM - D_PT

pair_dt <- make_pair_table(D_PT, D_HM)

fwrite(
  pair_dt,
  file.path(OUT_DIR, "M3_6c_pairwise_visual_summary.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 3. Split-triangle heatmap table
# ------------------------------------------------------------

cat("Building split-triangle PT/HM heatmap ...\n")

split_list <- list()
idx <- 1L

for (i in seq_along(FULL8)) {
  for (j in seq_along(FULL8)) {

    if (i == j) next

    # Lower triangle = PT
    if (i > j) {
      split_list[[idx]] <- data.table(
        RowCancer = FULL8[i],
        ColCancer = FULL8[j],
        Status = "PT",
        Distance = D_PT[FULL8[i], FULL8[j]]
      )
      idx <- idx + 1L
    }

    # Upper triangle = HM
    if (i < j) {
      split_list[[idx]] <- data.table(
        RowCancer = FULL8[i],
        ColCancer = FULL8[j],
        Status = "HM",
        Distance = D_HM[FULL8[i], FULL8[j]]
      )
      idx <- idx + 1L
    }
  }
}

split_dt <- rbindlist(split_list)

split_dt[, RowCancer := factor(RowCancer, levels = rev(FULL8))]
split_dt[, ColCancer := factor(ColCancer, levels = FULL8)]

# Diagonal labels: PT below / HM above
diag_dt <- data.table(
  RowCancer = factor(FULL8, levels = rev(FULL8)),
  ColCancer = factor(FULL8, levels = FULL8)
)

# same scale across PT/HM
dist_lim <- range(c(D_PT[upper.tri(D_PT)], D_HM[upper.tri(D_HM)]), na.rm = TRUE)

p_split <- ggplot(
  split_dt,
  aes(x = ColCancer, y = RowCancer, fill = Distance)
) +
  geom_tile(
    color = "white",
    linewidth = 0.45
  ) +
  geom_text(
    aes(label = sprintf("%.2f", Distance)),
    size = 3.15
  ) +
  geom_tile(
    data = diag_dt,
    inherit.aes = FALSE,
    aes(x = ColCancer, y = RowCancer),
    fill = "grey92",
    color = "white",
    linewidth = 0.45
  ) +
  scale_fill_gradient(
    low = "white",
    high = "#B2182B",
    limits = dist_lim
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Aitchison\ndistance",
    title = "Cross-cancer SE-compositional relationships before and after liver metastasis",
    subtitle = "Lower triangle: PT   |   Upper triangle: HM"
  ) +
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )

ggsave(
  file.path(OUT_DIR, "M3_6c_split_triangle_PT_HM_heatmap.png"),
  p_split,
  width = 7.4,
  height = 6.7,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(OUT_DIR, "M3_6c_split_triangle_PT_HM_heatmap.pdf"),
  p_split,
  width = 7.4,
  height = 6.7,
  units = "in"
)

# ------------------------------------------------------------
# 4. Upper-triangle delta heatmap
# ------------------------------------------------------------

cat("Building upper-triangle HM-PT delta heatmap ...\n")

delta_list <- list()
idx <- 1L

for (i in seq_len(length(FULL8) - 1L)) {
  for (j in (i + 1L):length(FULL8)) {

    delta_list[[idx]] <- data.table(
      RowCancer = FULL8[i],
      ColCancer = FULL8[j],
      Delta = D_DELTA[FULL8[i], FULL8[j]]
    )
    idx <- idx + 1L
  }
}

delta_dt <- rbindlist(delta_list)

delta_dt[, RowCancer := factor(RowCancer, levels = rev(FULL8))]
delta_dt[, ColCancer := factor(ColCancer, levels = FULL8)]

delta_lim <- max(abs(delta_dt$Delta), na.rm = TRUE)

p_delta <- ggplot(
  delta_dt,
  aes(x = ColCancer, y = RowCancer, fill = Delta)
) +
  geom_tile(
    color = "white",
    linewidth = 0.45
  ) +
  geom_text(
    aes(label = sprintf("%.2f", Delta)),
    size = 3.2
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-delta_lim, delta_lim)
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "HM - PT",
    title = "Change in cross-cancer SE-compositional distance after liver metastasis",
    subtitle = "Positive values indicate greater separation in HM"
  ) +
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )

ggsave(
  file.path(OUT_DIR, "M3_6c_upper_triangle_HM_minus_PT_delta_heatmap.png"),
  p_delta,
  width = 7.0,
  height = 6.4,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(OUT_DIR, "M3_6c_upper_triangle_HM_minus_PT_delta_heatmap.pdf"),
  p_delta,
  width = 7.0,
  height = 6.4,
  units = "in"
)

# ------------------------------------------------------------
# 5. Optional dumbbell plot
# ------------------------------------------------------------

cat("Building cancer-pair dumbbell plot ...\n")

# Sort by HM-PT change: pairs with strongest increase at top
dumbbell_dt <- copy(pair_dt)
setorder(dumbbell_dt, Delta_HM_minus_PT)

dumbbell_dt[, Pair := factor(
  Pair,
  levels = dumbbell_dt$Pair
)]

# helper for point labels
pt_points <- dumbbell_dt[, .(
  Pair,
  Status = "PT",
  Distance = Distance_PT
)]

hm_points <- dumbbell_dt[, .(
  Pair,
  Status = "HM",
  Distance = Distance_HM
)]

point_dt <- rbindlist(list(pt_points, hm_points))
point_dt[, Status := factor(Status, levels = c("PT", "HM"))]

p_dumbbell <- ggplot() +
  geom_segment(
    data = dumbbell_dt,
    aes(
      x = Distance_PT,
      xend = Distance_HM,
      y = Pair,
      yend = Pair
    ),
    linewidth = 0.75,
    color = "grey65"
  ) +
  geom_point(
    data = point_dt,
    aes(
      x = Distance,
      y = Pair,
      shape = Status
    ),
    size = 2.7,
    stroke = 0.7
  ) +
  scale_shape_manual(
    values = c(
      PT = 16,
      HM = 17
    )
  ) +
  labs(
    x = "Cross-cancer Aitchison distance",
    y = NULL,
    shape = "Status",
    title = "PT-to-HM change in cancer-pair SE-compositional distance",
    subtitle = "Each row represents one cancer pair"
  ) +
  theme_classic(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )

ggsave(
  file.path(OUT_DIR, "M3_6c_cancer_pair_dumbbell_plot.png"),
  p_dumbbell,
  width = 7.8,
  height = 9.0,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(OUT_DIR, "M3_6c_cancer_pair_dumbbell_plot.pdf"),
  p_dumbbell,
  width = 7.8,
  height = 9.0,
  units = "in"
)

# ------------------------------------------------------------
# 6. Report
# ------------------------------------------------------------

report_lines <- c(
  "M3.6c — Compact visualization of PT/HM cross-cancer relationships",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
  "",
  "MAIN VISUAL",
  "- Split-triangle heatmap:",
  "  lower triangle = PT",
  "  upper triangle = HM",
  "  same Aitchison-distance color scale",
  "",
  "SUPPORTING VISUAL",
  "- Upper-triangle HM-PT delta heatmap.",
  "- Positive values = larger cross-cancer distance in HM.",
  "",
  "OPTIONAL VISUAL",
  "- Dumbbell plot showing the PT and HM distance for each of the 28 cancer pairs.",
  "- This is preferable to the nearest-neighbor network when individual pair changes need to be shown directly.",
  "",
  "OUTPUTS",
  file.path(OUT_DIR, "M3_6c_split_triangle_PT_HM_heatmap.png"),
  file.path(OUT_DIR, "M3_6c_upper_triangle_HM_minus_PT_delta_heatmap.png"),
  file.path(OUT_DIR, "M3_6c_cancer_pair_dumbbell_plot.png"),
  "",
  "INTERPRETATION BOUNDARY",
  "- These are visualization-only additions to M3.6.",
  "- No new statistical inference or composite metric is introduced.",
  "- The network representation is intentionally omitted because edge overlap reduced readability."
)

writeLines(
  report_lines,
  con = file.path(OUT_DIR, "M3_6c_visualization_report.txt"),
  useBytes = TRUE
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(OUT_DIR, "M3_6c_sessionInfo.txt"),
  useBytes = TRUE
)

cat("\nM3.6c visualization completed successfully.\n")
cat("Output directory:\n", OUT_DIR, "\n")
