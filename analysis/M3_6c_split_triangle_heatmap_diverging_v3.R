# ============================================================
# M3.6c v3 — Split-triangle heatmap with diverging color scale
#
# Visual logic:
#   lower triangle = PT
#   upper triangle = HM
#   blue = relatively small cross-cancer distance
#   white = pooled median distance across PT + HM
#   red = relatively large cross-cancer distance
#
# The midpoint is DATA-DRIVEN:
#   pooled median of all unique PT and HM cancer-pair distances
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
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_6_relationship_reorganization_visual_v3"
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
# Read inputs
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

pt_centroid <- make_status_centroid_matrix(centroid, "PT")
hm_centroid <- make_status_centroid_matrix(centroid, "HM")

D_PT <- as.matrix(dist(pt_centroid, method = "euclidean"))
D_HM <- as.matrix(dist(hm_centroid, method = "euclidean"))

rownames(D_PT) <- colnames(D_PT) <- FULL8
rownames(D_HM) <- colnames(D_HM) <- FULL8

# ------------------------------------------------------------
# Color scale
# ------------------------------------------------------------

pt_unique <- D_PT[upper.tri(D_PT)]
hm_unique <- D_HM[upper.tri(D_HM)]

all_unique_distances <- c(pt_unique, hm_unique)

distance_midpoint <- median(all_unique_distances, na.rm = TRUE)
distance_limits <- range(all_unique_distances, na.rm = TRUE)

cat("Color midpoint (pooled median distance): ",
    sprintf("%.3f", distance_midpoint), "\n", sep = "")
cat("Color limits: ",
    sprintf("%.3f", distance_limits[1]), " to ",
    sprintf("%.3f", distance_limits[2]), "\n", sep = "")

# ------------------------------------------------------------
# Build split triangle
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
    midpoint = distance_midpoint,
    limits = distance_limits,
    oob = scales::squish
  ) +
  labs(
    x = NULL,
    y = NULL,
    fill = "Aitchison\ndistance",
    title = "Cross-cancer SE-compositional relationships before and after liver metastasis",
    subtitle = paste0(
      "Lower triangle: PT   |   Upper triangle: HM   |   ",
      "White midpoint = pooled median (",
      sprintf("%.2f", distance_midpoint),
      ")"
    )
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
  file.path(OUT_DIR, "M3_6c_v3_split_triangle_PT_HM_heatmap_diverging.png"),
  p_split,
  width = 7.8,
  height = 6.8,
  units = "in",
  dpi = 320
)

ggsave(
  file.path(OUT_DIR, "M3_6c_v3_split_triangle_PT_HM_heatmap_diverging.pdf"),
  p_split,
  width = 7.8,
  height = 6.8,
  units = "in"
)

writeLines(
  c(
    paste0("Pooled median midpoint = ", sprintf("%.6f", distance_midpoint)),
    paste0("Minimum distance = ", sprintf("%.6f", distance_limits[1])),
    paste0("Maximum distance = ", sprintf("%.6f", distance_limits[2])),
    "Blue = relatively smaller cross-cancer distance",
    "White = pooled median distance",
    "Red = relatively larger cross-cancer distance"
  ),
  file.path(OUT_DIR, "M3_6c_v3_color_scale_info.txt")
)

cat("\nDone.\n")
