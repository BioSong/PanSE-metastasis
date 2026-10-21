#!/usr/bin/env Rscript

# Figure 2A — Cancer/status centroid CLR-PCA
# Version: v3
#
# Scientific role:
#   Visualize the 16 patient-equal CancerType × Status centroids in the
#   frozen 9-SE CLR space. Arrows connect PT to HM for the same cancer.
#
# Important:
#   This is a plotting-only script. It reads the frozen M3.2 PCA scores
#   and does NOT recompute PCA, CLR values, centroids, or any statistics.
#
# Frozen input:
#   results/01_panCancer_LM/M3_host_organ_convergence/
#     M3_2_cross_cancer_structure/
#       M3_2_cancer_status_centroid_PCA_scores.tsv
#
# Output directory:
#   ./SE_metastasis/Figures/Figure 2/Figure 2A/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(grid)
})

# ------------------------------------------------------------
# 0. Locate project
# ------------------------------------------------------------
REL_INPUT <- file.path(
  "results",
  "01_panCancer_LM",
  "M3_host_organ_convergence",
  "M3_2_cross_cancer_structure",
  "M3_2_cancer_status_centroid_PCA_scores.tsv"
)

PROJECT_CANDIDATES <- unique(c(
  "./SE_metastasis",
  ".",
  "/Users/kai/BaiduSyncdisk/SE_metastasis"
))

project_ok <- vapply(
  PROJECT_CANDIDATES,
  function(x) file.exists(file.path(x, REL_INPUT)),
  logical(1)
)

if (!any(project_ok)) {
  stop(
    paste0(
      "Cannot locate the frozen M3.2 PCA score table.\n",
      "Expected relative path:\n  ", REL_INPUT, "\n",
      "Checked project roots:\n  ",
      paste(PROJECT_CANDIDATES, collapse = "\n  ")
    ),
    call. = FALSE
  )
}

PROJECT_DIR <- PROJECT_CANDIDATES[which(project_ok)[1]]
INPUT_FILE <- file.path(PROJECT_DIR, REL_INPUT)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "Figures",
  "Figure 2",
  "Figure 2A"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Figure settings
# ------------------------------------------------------------
FONT_FAMILY <- "Arial"

# Designed as a relatively compact panel within a 180-mm full-width figure.
OUT_WIDTH_MM <- 70
OUT_HEIGHT_MM <- 66

CANCER_ORDER <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

# Keep this block fixed across later Figure 2 panels.
# If you have already frozen slightly different CancerType colors in Illustrator,
# only edit this block; no other code needs to change.
CANCER_COLORS <- c(
  CRC   = "#1F5AA6",
  PDAC  = "#F2B134",
  GC    = "#F07C21",
  UVM   = "#7A4EAB",
  LUAD  = "#3C91D6",
  TNBC  = "#E83E8C",
  PNET  = "#8B5FBF",
  SINET = "#607D8B"
)

# Frozen M3.2 PCA variance explained.
PC1_VAR <- 65.35
PC2_VAR <- 17.31

# ------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------
pick_col <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit)) hit[[1]] else NA_character_
}

normalize_status <- function(x) {
  y <- toupper(trimws(as.character(x)))

  y[y %in% c(
    "PT", "PRIMARY", "PRIMARY_TUMOR", "PRIMARY TUMOR",
    "PRIMARYTUMOR"
  )] <- "PT"

  y[y %in% c(
    "HM", "LM", "LIVER_METASTASIS", "LIVER METASTASIS",
    "LIVER_MET", "LIVER MET"
  )] <- "HM"

  y
}

normalize_cancer <- function(x) {
  y <- toupper(trimws(as.character(x)))

  y[y %in% c(
    "COLORECTAL", "COLORECTAL CANCER", "COLORECTAL_CANCER"
  )] <- "CRC"

  y[y %in% c(
    "PANCREATIC", "PANCREATIC CANCER", "PANCREATIC_CANCER",
    "PANCREATIC DUCTAL ADENOCARCINOMA"
  )] <- "PDAC"

  y[y %in% c("GASTRIC", "GASTRIC CANCER", "STOMACH")] <- "GC"
  y[y %in% c("LUNG ADENOCARCINOMA")] <- "LUAD"

  y[y %in% c(
    "TRIPLE NEGATIVE BREAST CANCER",
    "TRIPLE-NEGATIVE BREAST CANCER"
  )] <- "TNBC"

  y[y %in% c(
    "PANCREATIC NEUROENDOCRINE TUMOR",
    "PANCREATIC NEUROENDOCRINE TUMOUR"
  )] <- "PNET"

  y[y %in% c(
    "SMALL INTESTINAL NEUROENDOCRINE TUMOR",
    "SMALL INTESTINAL NEUROENDOCRINE TUMOUR"
  )] <- "SINET"

  y
}

# ------------------------------------------------------------
# 3. Read frozen PCA scores
# ------------------------------------------------------------
dt <- fread(
  INPUT_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

nms <- names(dt)

cancer_col <- pick_col(
  nms,
  c("CancerType", "Cancer", "cancer_type", "cancer", "Origin")
)

status_col <- pick_col(
  nms,
  c("Status", "DiseaseStatus", "disease_status", "Group", "State")
)

pc1_col <- pick_col(
  nms,
  c("PC1", "PC_1", "PCA1", "Dim1")
)

pc2_col <- pick_col(
  nms,
  c("PC2", "PC_2", "PCA2", "Dim2")
)

if (any(is.na(c(cancer_col, status_col, pc1_col, pc2_col)))) {
  stop(
    paste0(
      "Required columns were not detected in:\n  ", INPUT_FILE, "\n\n",
      "Detected columns:\n  ", paste(nms, collapse = ", "), "\n\n",
      "Need CancerType/Status/PC1/PC2."
    ),
    call. = FALSE
  )
}

plot_dt <- data.table(
  CancerType = normalize_cancer(dt[[cancer_col]]),
  Status     = normalize_status(dt[[status_col]]),
  PC1        = suppressWarnings(as.numeric(dt[[pc1_col]])),
  PC2        = suppressWarnings(as.numeric(dt[[pc2_col]]))
)

plot_dt <- plot_dt[
  CancerType %in% CANCER_ORDER &
    Status %in% c("PT", "HM") &
    is.finite(PC1) &
    is.finite(PC2)
]

# ------------------------------------------------------------
# 4. Hard QA
# ------------------------------------------------------------
if (nrow(plot_dt) != 16L) {
  stop(
    sprintf(
      "Expected 16 Full-8 cancer/status centroids, but found %d.",
      nrow(plot_dt)
    ),
    call. = FALSE
  )
}

qa <- plot_dt[, .N, by = .(CancerType, Status)]

if (any(qa$N != 1L)) {
  print(qa)
  stop(
    "Each CancerType × Status combination must occur exactly once.",
    call. = FALSE
  )
}

missing_combo <- CJ(
  CancerType = CANCER_ORDER,
  Status = c("PT", "HM"),
  unique = TRUE
)[
  !plot_dt,
  on = .(CancerType, Status)
]

if (nrow(missing_combo)) {
  print(missing_combo)
  stop("One or more Full-8 CancerType × Status centroids are missing.",
       call. = FALSE)
}

plot_dt[, CancerType := factor(CancerType, levels = CANCER_ORDER)]
plot_dt[, Status := factor(Status, levels = c("PT", "HM"))]

# Wide table used only to draw PT -> HM arrows.
seg_dt <- dcast(
  copy(plot_dt),
  CancerType ~ Status,
  value.var = c("PC1", "PC2")
)

# Labels are placed only at the HM endpoint.
label_dt <- plot_dt[Status == "HM"]

# Save the exact plotting data for auditing.
fwrite(
  plot_dt,
  file.path(OUT_DIR, "Fig2A_centroid_CLR_PCA_plotdata_v3.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 5. Plot
# ------------------------------------------------------------
p <- ggplot() +

  # PT -> HM connectors
  geom_segment(
    data = seg_dt,
    aes(
      x = PC1_PT,
      y = PC2_PT,
      xend = PC1_HM,
      yend = PC2_HM,
      color = CancerType
    ),
    linewidth = 0.42,
    alpha = 0.62,
    lineend = "round",
    arrow = arrow(
      length = unit(1.15, "mm"),
      type = "closed"
    ),
    show.legend = FALSE
  ) +

  # One point layer allows a clean status legend without dummy points.
  geom_point(
    data = plot_dt,
    aes(
      x = PC1,
      y = PC2,
      color = CancerType,
      shape = Status
    ),
    size = 2.75,
    stroke = 0.78
  ) +

  # Cancer labels at HM endpoints only.
  ggrepel::geom_text_repel(
    data = label_dt,
    aes(
      x = PC1,
      y = PC2,
      label = CancerType,
      color = CancerType
    ),
    family = FONT_FAMILY,
    fontface = "bold",
    size = 6.0 / 2.845,
    box.padding = 0.28,
    point.padding = 0.16,
    min.segment.length = 0,
    segment.color = "#A6A6A6",
    segment.linewidth = 0.22,
    max.overlaps = Inf,
    seed = 20261004,
    show.legend = FALSE
  ) +

  geom_hline(
    yintercept = 0,
    linewidth = 0.25,
    color = "#D9D9D9"
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.25,
    color = "#D9D9D9"
  ) +

  scale_color_manual(
    values = CANCER_COLORS,
    breaks = CANCER_ORDER,
    drop = FALSE,
    guide = "none"
  ) +

  scale_shape_manual(
    name = NULL,
    values = c(PT = 1, HM = 16),
    breaks = c("PT", "HM")
  ) +

  labs(
    title = "Cancer-level SE compositional space",
    subtitle = "Patient-equal centroids; arrows indicate PT \u2192 HM",
    x = sprintf("PC1 (%.1f%%)", PC1_VAR),
    y = sprintf("PC2 (%.1f%%)", PC2_VAR),
    tag = "A"
  ) +

  coord_fixed(ratio = 1.35, clip = "off") +

  theme_classic(
    base_family = FONT_FAMILY,
    base_size = 6.5
  ) +

  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),

    plot.tag = element_text(
      family = FONT_FAMILY,
      size = 9.2,
      face = "plain",
      hjust = 0,
      vjust = 1
    ),
    plot.tag.position = c(0.002, 0.998),

    plot.title = element_text(
      family = FONT_FAMILY,
      size = 8.0,
      face = "bold",
      hjust = 0,
      margin = margin(b = 0.8)
    ),

    plot.subtitle = element_text(
      family = FONT_FAMILY,
      size = 6.3,
      color = "#555555",
      hjust = 0,
      margin = margin(b = 3.2)
    ),

    axis.title = element_text(
      family = FONT_FAMILY,
      size = 6.4,
      color = "#222222"
    ),

    axis.text = element_text(
      family = FONT_FAMILY,
      size = 5.9,
      color = "#222222"
    ),

    axis.line = element_line(
      linewidth = 0.33,
      color = "#222222"
    ),

    axis.ticks = element_line(
      linewidth = 0.23,
      color = "#222222"
    ),

    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "left",
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 5.9
    ),
    legend.key.width = unit(3.1, "mm"),
    legend.key.height = unit(2.6, "mm"),
    legend.spacing.x = unit(0.7, "mm"),
    legend.margin = margin(t = 1.5, b = 0),

    plot.margin = margin(
      t = 4,
      r = 5,
      b = 0.5,
      l = 2.5
    )
  ) +

  guides(
    shape = guide_legend(
      override.aes = list(
        color = "#333333",
        size = 2.5,
        stroke = 0.75
      ),
      nrow = 1,
      byrow = TRUE
    )
  )

# ------------------------------------------------------------
# 6. Export
# ------------------------------------------------------------
PDF_FILE <- file.path(
  OUT_DIR,
  "Fig2A_centroid_CLR_PCA_v3.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig2A_centroid_CLR_PCA_v3.png"
)

ggsave(
  PDF_FILE,
  p,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  PNG_FILE,
  p,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  dpi = 600,
  bg = "white"
)

message("\nFigure 2A v3 completed.")
message("Project: ", normalizePath(PROJECT_DIR, winslash = "/", mustWork = FALSE))
message("Input:   ", INPUT_FILE)
message("PDF:     ", PDF_FILE)
message("PNG:     ", PNG_FILE)
message(
  "Data:    ",
  file.path(OUT_DIR, "Fig2A_centroid_CLR_PCA_plotdata_v3.tsv")
)
