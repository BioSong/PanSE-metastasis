#!/usr/bin/env Rscript

# Figure 2E — Cross-cancer relationship reorganization
# Version: v5
#
# Main display:
#   Left  — relationship between the 28 PT and HM cross-cancer Aitchison distances.
#           Spearman rho is the primary summary.
#   Right — distribution of absolute cancer-pair rank shifts from PT to HM.
#
# Frozen M3.6 results:
#   Spearman rho = 0.4554
#   exact two-sided cancer-label permutation P = 0.02443
#   patient-balanced median rho = 0.4195
#   2.5-97.5% balanced range = 0.0974 to 0.7521
#   median absolute rank shift = 6
#   nearest-cancer relationship preserved in 1/8 cancers
#
# Input:
#   results/01_panCancer_LM/M3_host_organ_convergence/
#     M3_6_relationship_reorganization/
#       M3_6_cross_cancer_pair_relationships.tsv
#       M3_6_nearest_cancer_relationships.tsv
#
# Output:
#   ./SE_metastasis/Figures/Figure 2/Figure 2E/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(grid)
})

# ------------------------------------------------------------
# 0. Locate project
# ------------------------------------------------------------
REL_DIR <- file.path(
  "results",
  "01_panCancer_LM",
  "M3_host_organ_convergence",
  "M3_6_relationship_reorganization"
)

REL_PAIR_FILE <- file.path(
  REL_DIR,
  "M3_6_cross_cancer_pair_relationships.tsv"
)

REL_NEAREST_FILE <- file.path(
  REL_DIR,
  "M3_6_nearest_cancer_relationships.tsv"
)

PROJECT_CANDIDATES <- unique(c(
  "./SE_metastasis",
  ".",
  "/Users/kai/BaiduSyncdisk/SE_metastasis"
))

project_ok <- vapply(
  PROJECT_CANDIDATES,
  function(x) {
    file.exists(file.path(x, REL_PAIR_FILE)) &&
      file.exists(file.path(x, REL_NEAREST_FILE))
  },
  logical(1)
)

if (!any(project_ok)) {
  stop(
    paste0(
      "Cannot locate frozen M3.6 relationship-reorganization outputs.\n",
      "Expected:\n  ", REL_PAIR_FILE, "\n  ", REL_NEAREST_FILE
    ),
    call. = FALSE
  )
}

PROJECT_DIR <- PROJECT_CANDIDATES[which(project_ok)[1]]

PAIR_FILE <- file.path(PROJECT_DIR, REL_PAIR_FILE)
NEAREST_FILE <- file.path(PROJECT_DIR, REL_NEAREST_FILE)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "Figures",
  "Figure 2",
  "Figure 2E"
)
dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 1. Figure settings
# ------------------------------------------------------------
FONT_FAMILY <- "Arial"

OUT_WIDTH_MM <- 96
OUT_HEIGHT_MM <- 54

POINT_COLOR <- "#4F7895"
POINT_HIGHLIGHT <- "#B64A4A"
RANK_COLOR <- "#6E8798"
TEXT_COLOR <- "#222222"
REF_COLOR <- "#8A8A8A"

# Frozen report values used only for annotation / QA.
RHO_OBS <- 0.4554
P_EXACT_TWO_SIDED <- 0.02443

BALANCED_RHO_MEDIAN <- 0.4195
BALANCED_RHO_LOW <- 0.0974
BALANCED_RHO_HIGH <- 0.7521

MEDIAN_ABS_RANK_SHIFT <- 6
NEAREST_PRESERVED_N <- 1
NEAREST_TOTAL_N <- 8

# ------------------------------------------------------------
# 2. Read frozen M3.6 tables
# ------------------------------------------------------------
pair_dt <- fread(
  PAIR_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

nearest_dt <- fread(
  NEAREST_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

required_pair_cols <- c(
  "Pair",
  "D_PT",
  "D_HM",
  "Rank_PT",
  "Rank_HM",
  "DeltaRank_HM_minus_PT",
  "AbsoluteRankShift"
)

missing_pair <- setdiff(
  required_pair_cols,
  names(pair_dt)
)

if (length(missing_pair)) {
  stop(
    paste0(
      "Missing required columns in M3_6_cross_cancer_pair_relationships.tsv:\n  ",
      paste(missing_pair, collapse = ", ")
    ),
    call. = FALSE
  )
}

required_nearest_cols <- c(
  "CancerType",
  "NearestCancer_PT",
  "NearestCancer_HM",
  "NearestNeighborPreserved"
)

missing_nearest <- setdiff(
  required_nearest_cols,
  names(nearest_dt)
)

if (length(missing_nearest)) {
  stop(
    paste0(
      "Missing required columns in M3_6_nearest_cancer_relationships.tsv:\n  ",
      paste(missing_nearest, collapse = ", ")
    ),
    call. = FALSE
  )
}

# ------------------------------------------------------------
# 3. Hard QA
# ------------------------------------------------------------
if (nrow(pair_dt) != 28L) {
  stop(
    sprintf(
      "Expected 28 Full-8 cancer pairs, found %d.",
      nrow(pair_dt)
    ),
    call. = FALSE
  )
}

rho_check <- suppressWarnings(
  cor(
    pair_dt$D_PT,
    pair_dt$D_HM,
    method = "spearman",
    use = "complete.obs"
  )
)

median_rank_check <- median(
  pair_dt$AbsoluteRankShift,
  na.rm = TRUE
)

nearest_preserved_check <- sum(
  nearest_dt$NearestNeighborPreserved %in% TRUE,
  na.rm = TRUE
)

if (abs(rho_check - RHO_OBS) > 0.002) {
  stop(
    sprintf(
      "Spearman rho QA failed: observed %.4f, expected approximately %.4f.",
      rho_check,
      RHO_OBS
    ),
    call. = FALSE
  )
}

if (abs(median_rank_check - MEDIAN_ABS_RANK_SHIFT) > 0.01) {
  stop(
    sprintf(
      "Median absolute rank-shift QA failed: observed %.2f, expected %.2f.",
      median_rank_check,
      MEDIAN_ABS_RANK_SHIFT
    ),
    call. = FALSE
  )
}

if (nearest_preserved_check != NEAREST_PRESERVED_N) {
  stop(
    sprintf(
      "Nearest-neighbor QA failed: observed %d/%d, expected %d/%d.",
      nearest_preserved_check,
      nrow(nearest_dt),
      NEAREST_PRESERVED_N,
      NEAREST_TOTAL_N
    ),
    call. = FALSE
  )
}

message(
  sprintf(
    paste0(
      "QA passed: rho=%.4f; median |rank shift|=%.2f; ",
      "nearest cancer preserved=%d/%d."
    ),
    rho_check,
    median_rank_check,
    nearest_preserved_check,
    nrow(nearest_dt)
  )
)

# ------------------------------------------------------------
# 4. Prepare plotting data
# ------------------------------------------------------------
pair_dt[
  ,
  Highlight := AbsoluteRankShift >=
    sort(
      AbsoluteRankShift,
      decreasing = TRUE
    )[5]
]

# Label only the largest rank changes to keep the scatter readable.
label_dt <- pair_dt[
  order(-AbsoluteRankShift)
][1:5]

# Save exact plotting data.
fwrite(
  pair_dt,
  file.path(
    OUT_DIR,
    "Fig2E_crossCancer_pair_plotdata_v5.tsv"
  ),
  sep = "\t"
)

fwrite(
  nearest_dt,
  file.path(
    OUT_DIR,
    "Fig2E_nearestCancer_plotdata_v5.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 5. Left panel — PT vs HM cancer-pair distances
# ------------------------------------------------------------
x_rng <- range(pair_dt$D_PT, finite = TRUE)
y_rng <- range(pair_dt$D_HM, finite = TRUE)

x_pad <- 0.08 * diff(x_rng)
y_pad <- 0.08 * diff(y_rng)

x_lim <- c(x_rng[1] - x_pad, x_rng[2] + x_pad)
y_lim <- c(y_rng[1] - y_pad, y_rng[2] + y_pad)

# Use a near-square plotting region while preserving the native x/y units.
left_ratio <- diff(x_lim) / diff(y_lim)

p_left <- ggplot(
  pair_dt,
  aes(
    x = D_PT,
    y = D_HM
  )
) +

  geom_point(
    aes(
      color = Highlight,
      size = AbsoluteRankShift
    ),
    alpha = 0.88
  ) +

  ggrepel::geom_text_repel(
    data = label_dt,
    aes(label = Pair),
    family = FONT_FAMILY,
    size = 5.2 / 2.845,
    color = "#4A4A4A",
    box.padding = 0.22,
    point.padding = 0.14,
    min.segment.length = 0,
    segment.color = "#B0B0B0",
    segment.linewidth = 0.20,
    seed = 20261004,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +

  annotate(
    "text",
    x = x_lim[1] + 0.06 * diff(x_lim),
    y = y_lim[2] - 0.04 * diff(y_lim),
    label = sprintf(
      "Spearman ρ = %.3f\nExact P = %.3f",
      RHO_OBS,
      P_EXACT_TWO_SIDED
    ),
    hjust = 0,
    vjust = 1,
    family = FONT_FAMILY,
    size = 5.6 / 2.845,
    lineheight = 1.05,
    color = TEXT_COLOR
  ) +

  scale_color_manual(
    values = c(
      `FALSE` = POINT_COLOR,
      `TRUE` = POINT_HIGHLIGHT
    ),
    guide = "none"
  ) +

  scale_size_continuous(
    range = c(1.5, 3.0),
    guide = "none"
  ) +

  scale_x_continuous(
    limits = x_lim,
    expand = expansion(mult = c(0, 0))
  ) +

  scale_y_continuous(
    limits = y_lim,
    expand = expansion(mult = c(0, 0))
  ) +

  coord_fixed(
    ratio = left_ratio,
    clip = "off"
  ) +

  labs(
    x = "PT inter-cancer Aitchison distance",
    y = "HM inter-cancer Aitchison distance",
    tag = "E"
  ) +

  theme_classic(
    base_family = FONT_FAMILY,
    base_size = 6.4
  ) +

  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),

    plot.tag = element_text(
      family = FONT_FAMILY,
      size = 9.0,
      face = "plain",
      hjust = 0,
      vjust = 1
    ),
    plot.tag.position = c(0.005, 0.995),

    axis.title = element_text(
      family = FONT_FAMILY,
      size = 6.0
    ),

    axis.text = element_text(
      family = FONT_FAMILY,
      size = 5.7,
      color = TEXT_COLOR
    ),

    axis.line = element_line(
      linewidth = 0.32,
      color = TEXT_COLOR
    ),

    axis.ticks = element_line(
      linewidth = 0.22,
      color = TEXT_COLOR
    ),

    plot.margin = margin(
      t = 4,
      r = 2,
      b = 1,
      l = 4
    )
  )

# ------------------------------------------------------------
# 6. Right panel — histogram of absolute rank shifts
# ------------------------------------------------------------
rank_max <- max(pair_dt$AbsoluteRankShift, na.rm = TRUE)

p_right <- ggplot(
  pair_dt,
  aes(x = AbsoluteRankShift)
) +

  geom_histogram(
    binwidth = 1,
    boundary = -0.5,
    closed = "left",
    fill = RANK_COLOR,
    color = "white",
    linewidth = 0.35
  ) +

  geom_vline(
    xintercept = MEDIAN_ABS_RANK_SHIFT,
    linetype = "22",
    linewidth = 0.42,
    color = REF_COLOR
  ) +

  annotate(
    "text",
    x = MEDIAN_ABS_RANK_SHIFT + 0.35,
    y = Inf,
    label = "median = 6",
    hjust = 0,
    vjust = 1.25,
    family = FONT_FAMILY,
    size = 5.5 / 2.845,
    color = TEXT_COLOR
  ) +

  scale_x_continuous(
    limits = c(-0.5, rank_max + 1.0),
    breaks = c(0, 5, 10, 15, 20),
    expand = expansion(mult = c(0, 0))
  ) +

  scale_y_continuous(
    breaks = scales::breaks_pretty(n = 4),
    expand = expansion(mult = c(0, 0.12))
  ) +

  labs(
    x = "Absolute rank shift (PT to HM)",
    y = "Cancer-pair count"
  ) +

  theme_classic(
    base_family = FONT_FAMILY,
    base_size = 6.4
  ) +

  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),

    axis.title = element_text(
      family = FONT_FAMILY,
      size = 6.0
    ),

    axis.text = element_text(
      family = FONT_FAMILY,
      size = 5.7,
      color = TEXT_COLOR
    ),

    axis.line = element_line(
      linewidth = 0.32,
      color = TEXT_COLOR
    ),

    axis.ticks = element_line(
      linewidth = 0.22,
      color = TEXT_COLOR
    ),

    plot.margin = margin(
      t = 8,
      r = 2,
      b = 1,
      l = 2
    )
  )

# ------------------------------------------------------------
# 7. Combine — no embedded figure/subpanel titles
# ------------------------------------------------------------
combined <- p_left + p_right +
  plot_layout(
    widths = c(1.12, 0.88)
  )

# ------------------------------------------------------------
# 8. Export
# ------------------------------------------------------------
PDF_FILE <- file.path(
  OUT_DIR,
  "Fig2E_crossCancer_relationship_reorganization_v5.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig2E_crossCancer_relationship_reorganization_v5.png"
)

ggsave(
  PDF_FILE,
  combined,
  width = 90,
  height = 54,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  PNG_FILE,
  combined,
  width = 90,
  height = 54,
  units = "mm",
  dpi = 600,
  bg = "white"
)

message("\\nFigure 2E v5 completed.")
message("Pair table:    ", PAIR_FILE)
message("Nearest table: ", NEAREST_FILE)
message("PDF:           ", PDF_FILE)
message("PNG:           ", PNG_FILE)
