# ============================================================
# M3.6b — Visual comparison of cross-cancer relationships in PT vs HM
#
# Purpose
# -------
# Provide a more intuitive visualization of cancer–cancer relationships
# in SE-compositional space, with PT and HM shown side by side.
#
# Recommended display
# -------------------
# 1) Primary figure:
#      Side-by-side heatmap of the 8 x 8 cross-cancer Aitchison
#      distance matrices for PT and HM (same color scale).
#    This is the most direct and information-complete view.
#
# 2) Supplementary figure:
#      Delta heatmap of HM - PT pairwise distance change.
#
# 3) Optional display:
#      Side-by-side nearest-neighbor network using the same node layout
#      for PT and HM. This is more intuitive visually, but less complete
#      than the heatmap, because it intentionally simplifies the graph.
#
# Notes
# -----
# - Full-8 only.
# - Uses frozen M3.1 cancer/status centroids.
# - Complete SE1-SE9 composition remains the research object.
# - Aitchison distance = Euclidean distance in CLR space.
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
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_6_relationship_reorganization_visual"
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

CANCER_COLORS <- c(
  CRC   = "#F8766D",
  PDAC  = "#00BFC4",
  GC    = "#7CAE00",
  UVM   = "#C77CFF",
  LUAD  = "#A3A500",
  TNBC  = "#B79F00",
  PNET  = "#00BADE",
  SINET = "#619CFF"
)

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

distance_matrix_to_long <- function(dmat, status_label) {
  dt <- as.data.table(as.table(dmat))
  setnames(dt, c("CancerRow", "CancerCol", "Distance"))
  dt[, Status := status_label]
  dt[, CancerRow := factor(CancerRow, levels = rev(FULL8))]
  dt[, CancerCol := factor(CancerCol, levels = FULL8)]
  dt[as.character(CancerRow) == as.character(CancerCol), Distance := NA_real_]
  dt[]
}

upper_triangle_to_long <- function(dmat, value_name) {
  out <- vector("list", choose(length(FULL8), 2L))
  k <- 1L

  for (i in seq_len(length(FULL8) - 1L)) {
    for (j in (i + 1L):length(FULL8)) {
      out[[k]] <- data.table(
        Cancer1 = FULL8[i],
        Cancer2 = FULL8[j],
        value = dmat[FULL8[i], FULL8[j]]
      )
      k <- k + 1L
    }
  }

  dt <- rbindlist(out)
  setnames(dt, "value", value_name)
  dt
}

build_knn_edges <- function(dmat, status_label, k = 2L) {
  edge_list <- list()
  idx <- 1L

  for (ca in FULL8) {
    row_vals <- dmat[ca, ]
    row_vals[ca] <- Inf
    nearest <- names(sort(row_vals))[seq_len(k)]

    for (nb in nearest) {
      pair_sorted <- sort(c(ca, nb))
      edge_list[[idx]] <- data.table(
        Status = status_label,
        From = pair_sorted[1],
        To = pair_sorted[2],
        Distance = dmat[pair_sorted[1], pair_sorted[2]]
      )
      idx <- idx + 1L
    }
  }

  edges <- unique(rbindlist(edge_list))
  edges[]
}

# ------------------------------------------------------------
# 2. Read centroids and compute PT/HM distance matrices
# ------------------------------------------------------------

cat("Reading frozen M3.1 cancer/status centroids ...\n")

assert_true(file.exists(CENTROID_FILE), paste("Missing:", CENTROID_FILE))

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
diag(D_DELTA) <- NA_real_
rownames(D_DELTA) <- colnames(D_DELTA) <- FULL8

# ------------------------------------------------------------
# 3. Build plotting tables
# ------------------------------------------------------------

heat_dt <- rbindlist(list(
  distance_matrix_to_long(D_PT, "PT"),
  distance_matrix_to_long(D_HM, "HM")
))

delta_dt <- distance_matrix_to_long(D_DELTA, "HM - PT")

pair_summary <- merge(
  upper_triangle_to_long(D_PT, "Distance_PT"),
  upper_triangle_to_long(D_HM, "Distance_HM"),
  by = c("Cancer1", "Cancer2")
)
pair_summary[, Delta_HM_minus_PT := Distance_HM - Distance_PT]
pair_summary[, Rank_PT := rank(Distance_PT, ties.method = "average")]
pair_summary[, Rank_HM := rank(Distance_HM, ties.method = "average")]
pair_summary[, DeltaRank_HM_minus_PT := Rank_HM - Rank_PT]
pair_summary[, AbsoluteRankShift := abs(DeltaRank_HM_minus_PT)]
setorder(pair_summary, -AbsoluteRankShift)

fwrite(
  pair_summary,
  file.path(OUT_DIR, "M3_6b_pairwise_visual_summary.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 4. Primary figure — PT vs HM side-by-side heatmap
# ------------------------------------------------------------

cat("Generating primary PT/HM side-by-side heatmap ...\n")

common_limits <- range(heat_dt$Distance, na.rm = TRUE)

p_heat <- ggplot(
  heat_dt,
  aes(x = CancerCol, y = CancerRow, fill = Distance)
) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(
    aes(
      label = ifelse(is.na(Distance), "", sprintf("%.2f", Distance))
    ),
    size = 3.0
  ) +
  facet_wrap(~Status, nrow = 1) +
  scale_fill_gradient(
    low = "white",
    high = "#B2182B",
    limits = common_limits,
    na.value = "grey92"
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Aitchison\ndistance",
    title = "Cross-cancer SE-compositional relationships in PT and HM",
    subtitle = "Side-by-side Full-8 distance matrices using the same color scale"
  ) +
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold")
  )

ggsave(
  file.path(OUT_DIR, "M3_6b_PT_vs_HM_distance_heatmap.png"),
  p_heat,
  width = 12.0,
  height = 5.8,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(OUT_DIR, "M3_6b_PT_vs_HM_distance_heatmap.pdf"),
  p_heat,
  width = 12.0,
  height = 5.8,
  units = "in"
)

# ------------------------------------------------------------
# 5. Supplementary figure — HM - PT delta heatmap
# ------------------------------------------------------------

cat("Generating HM-PT delta heatmap ...\n")

delta_lim <- max(abs(delta_dt$Distance), na.rm = TRUE)

p_delta <- ggplot(
  delta_dt,
  aes(x = CancerCol, y = CancerRow, fill = Distance)
) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(
    aes(
      label = ifelse(is.na(Distance), "", sprintf("%.2f", Distance))
    ),
    size = 3.0
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-delta_lim, delta_lim),
    na.value = "grey92"
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "HM - PT",
    title = "Cancer-pair distance change after liver metastasis",
    subtitle = "Positive values indicate larger HM cross-cancer distance"
  ) +
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

ggsave(
  file.path(OUT_DIR, "M3_6b_HM_minus_PT_distance_delta_heatmap.png"),
  p_delta,
  width = 6.4,
  height = 5.8,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(OUT_DIR, "M3_6b_HM_minus_PT_distance_delta_heatmap.pdf"),
  p_delta,
  width = 6.4,
  height = 5.8,
  units = "in"
)

# ------------------------------------------------------------
# 6. Optional figure — side-by-side nearest-neighbor network
# ------------------------------------------------------------

cat("Generating side-by-side nearest-neighbor network ...\n")

D_AVG <- (D_PT + D_HM) / 2
mds_xy <- cmdscale(as.dist(D_AVG), k = 2)

node_base <- data.table(
  CancerType = rownames(mds_xy),
  x = mds_xy[, 1],
  y = mds_xy[, 2]
)

edge_pt <- build_knn_edges(D_PT, "PT", k = 2L)
edge_hm <- build_knn_edges(D_HM, "HM", k = 2L)
edge_dt <- rbindlist(list(edge_pt, edge_hm), use.names = TRUE)

edge_dt <- merge(
  edge_dt,
  node_base[, .(From = CancerType, x = x, y = y)],
  by = "From"
)

edge_dt <- merge(
  edge_dt,
  node_base[, .(To = CancerType, xend = x, yend = y)],
  by = "To"
)

node_dt <- rbindlist(list(
  copy(node_base)[, Status := "PT"],
  copy(node_base)[, Status := "HM"]
), use.names = TRUE)
setnames(node_dt, "CancerType", "Node")

edge_dt[, Status := factor(Status, levels = c("PT", "HM"))]
node_dt[, Status := factor(Status, levels = c("PT", "HM"))]

edge_dt[, Closeness := 1 / Distance]
edge_dt[, EdgeWidth := 0.7 + 2.0 * (Closeness - min(Closeness)) /
                     (max(Closeness) - min(Closeness) + 1e-8)]

p_net <- ggplot() +
  geom_segment(
    data = edge_dt,
    aes(
      x = x, y = y,
      xend = xend, yend = yend,
      linewidth = EdgeWidth
    ),
    color = "grey45",
    alpha = 0.85
  ) +
  geom_point(
    data = node_dt,
    aes(x = x, y = y, fill = Node),
    shape = 21,
    size = 6.2,
    color = "black",
    stroke = 0.8
  ) +
  geom_text(
    data = node_dt,
    aes(x = x, y = y, label = Node),
    size = 3.4,
    fontface = "bold",
    vjust = -1.0
  ) +
  facet_wrap(~Status, nrow = 1) +
  scale_fill_manual(values = CANCER_COLORS) +
  scale_linewidth_identity() +
  labs(
    x = NULL,
    y = NULL,
    title = "Nearest-neighbor view of cross-cancer relationships in PT and HM",
    subtitle = "Same node layout in both panels; edges connect the two nearest cancers for each origin"
  ) +
  theme_void(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )

ggsave(
  file.path(OUT_DIR, "M3_6b_PT_vs_HM_nearest_neighbor_network.png"),
  p_net,
  width = 11.2,
  height = 5.8,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(OUT_DIR, "M3_6b_PT_vs_HM_nearest_neighbor_network.pdf"),
  p_net,
  width = 11.2,
  height = 5.8,
  units = "in"
)

# ------------------------------------------------------------
# 7. Text report
# ------------------------------------------------------------

report_lines <- c(
  "M3.6b — Visual comparison of PT and HM cross-cancer relationships",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
  "",
  "PURPOSE",
  "- Create a more intuitive visual comparison of cancer-cancer SE-compositional relationships in PT and HM.",
  "- Primary recommendation: side-by-side heatmap with shared color scale.",
  "- Supplementary recommendation: HM-PT delta heatmap.",
  "- Optional simplified view: nearest-neighbor network with shared node layout.",
  "",
  "INPUT",
  paste0("- Centroid file: ", CENTROID_FILE),
  paste0("- Number of cancer/status centroids used: ", nrow(centroid)),
  "",
  "PRIMARY OUTPUTS",
  file.path(OUT_DIR, "M3_6b_PT_vs_HM_distance_heatmap.png"),
  file.path(OUT_DIR, "M3_6b_HM_minus_PT_distance_delta_heatmap.png"),
  file.path(OUT_DIR, "M3_6b_PT_vs_HM_nearest_neighbor_network.png"),
  "",
  "INTERPRETATION GUIDE",
  "- PT/HM side-by-side heatmap: best overall comparison because it preserves all 28 pairwise relationships.",
  "- HM-PT delta heatmap: directly shows which cancer pairs moved farther apart or closer together after metastasis.",
  "- Nearest-neighbor network: more intuitive visually, but intentionally simplified; use it as a companion display rather than the sole figure.",
  "",
  "TOP PAIRS BY ABSOLUTE RANK SHIFT",
  capture.output(print(pair_summary[1:10])),
  "",
  "SUGGESTED MAIN-FIGURE CHOICE",
  "- Use the PT/HM side-by-side heatmap as the main panel.",
  "- If space allows, add the HM-PT delta heatmap as a narrow companion panel.",
  "- Keep the nearest-neighbor network as supplementary or as a visual explainer."
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "M3_6b_visual_comparison_report.txt"),
  useBytes = TRUE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "M3_6b_sessionInfo.txt"),
  useBytes = TRUE
)

cat("\nM3.6b completed successfully.\n")
cat("Output directory:\n", OUT_DIR, "\n")
