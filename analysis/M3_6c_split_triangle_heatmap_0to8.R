# ============================================================
# M3.6c v4 — Split-triangle PT/HM heatmap
# Fixed color scale: 0–8, midpoint = 4
#
# Lower triangle = PT
# Upper triangle = HM
#
# Values > 8 are retained as numeric labels but visually clipped
# to the maximum red color via scales::squish.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJECT_DIR <- "./SE_metastasis"

M3_1_DIR <- file.path(
  PROJECT_DIR,
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_1_input"
)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_6_relationship_reorganization_visual_v4"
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

# ------------------------------------------------------------
# Read frozen centroids
# ------------------------------------------------------------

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

# ------------------------------------------------------------
# Build split-triangle plotting table
# ------------------------------------------------------------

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

diag_dt <- data.table(
  RowCancer = factor(FULL8, levels = rev(FULL8)),
  ColCancer = factor(FULL8, levels = FULL8)
)

# ------------------------------------------------------------
# Plot
# Fixed scale:
#   blue = 0
#   white = 4
#   red = 8
# ------------------------------------------------------------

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
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 4,
    limits = c(0, 8),
    breaks = c(0, 2, 4, 6, 8),
    oob = scales::squish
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
  file.path(OUT_DIR, "M3_6c_v4_split_triangle_PT_HM_heatmap_0to8.png"),
  p_split,
  width = 7.8,
  height = 6.8,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(OUT_DIR, "M3_6c_v4_split_triangle_PT_HM_heatmap_0to8.pdf"),
  p_split,
  width = 7.8,
  height = 6.8,
  units = "in"
)

cat("\nM3.6c v4 completed.\n")
cat("Color scale: 0 (blue) -> 4 (white) -> 8 (red)\n")
cat("Values above 8 are visually clipped to the maximum red.\n")
cat("Output directory:\n", OUT_DIR, "\n")
