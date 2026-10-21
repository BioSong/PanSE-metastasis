#!/usr/bin/env Rscript

# Figure 2G — Integrated SE remodeling landscape + representative patterns
# Version: v2
#
# Left:
#   x = PT-HM cross-cancer ordering preservation (Spearman rho)
#   y = remodeling magnitude (median |DeltaCLR| across cancer origins)
#   fill = signed median DeltaCLR
#   Full-8 = large filled point
#   Core-6 = small open sensitivity point
#
# Right:
#   Four representative SE remodeling patterns (SE7, SE5, SE6, SE1)
#   x = cancer-specific DeltaCLR (HM - PT)
#   each colored point = one cancer origin
#
# Inputs:
#   results/01_panCancer_LM/M4_SE_remodeling_rebuild/tables/
#     M4_SE_integrated_summary.tsv
#     M4_cancer_specific_SE_DeltaCLR.tsv
#
# Output:
#   ./SE_metastasis/Figures/Figure 2/Figure 2G/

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
REL_SUMMARY <- file.path(
  "results",
  "01_panCancer_LM",
  "M4_SE_remodeling_rebuild",
  "tables",
  "M4_SE_integrated_summary.tsv"
)

REL_DELTA <- file.path(
  "results",
  "01_panCancer_LM",
  "M4_SE_remodeling_rebuild",
  "tables",
  "M4_cancer_specific_SE_DeltaCLR.tsv"
)

PROJECT_CANDIDATES <- unique(c(
  "./SE_metastasis",
  ".",
  "/Users/kai/BaiduSyncdisk/SE_metastasis"
))

project_ok <- vapply(
  PROJECT_CANDIDATES,
  function(x) {
    file.exists(file.path(x, REL_SUMMARY)) &&
      file.exists(file.path(x, REL_DELTA))
  },
  logical(1)
)

if (!any(project_ok)) {
  stop(
    paste0(
      "Cannot locate the frozen M4 inputs.\n",
      "Expected:\n  ", REL_SUMMARY, "\n  ", REL_DELTA
    ),
    call. = FALSE
  )
}

PROJECT_DIR <- PROJECT_CANDIDATES[which(project_ok)[1]]
SUMMARY_FILE <- file.path(PROJECT_DIR, REL_SUMMARY)
DELTA_FILE <- file.path(PROJECT_DIR, REL_DELTA)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "Figures",
  "Figure 2",
  "Figure 2G"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Figure settings
# ------------------------------------------------------------
FONT_FAMILY <- "Arial"

OUT_WIDTH_MM <- 118
OUT_HEIGHT_MM <- 62

COL_NEG <- "#4C72B0"
COL_ZERO <- "#F7F7F7"
COL_POS <- "#D95F59"

CANCER_ORDER <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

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

REP_SE <- c("SE7", "SE5", "SE6", "SE1")

# ------------------------------------------------------------
# 2. Read integrated M4 summary
# ------------------------------------------------------------
dt <- fread(
  SUMMARY_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

required_cols <- c(
  "Cohort",
  "SE",
  "MedianAbsDeltaCLR",
  "MedianSignedDeltaCLR",
  "SpearmanRho"
)

missing_cols <- setdiff(required_cols, names(dt))

if (length(missing_cols)) {
  stop(
    paste0(
      "Missing required columns in M4_SE_integrated_summary.tsv:\n  ",
      paste(missing_cols, collapse = ", ")
    ),
    call. = FALSE
  )
}

dt <- dt[
  Cohort %in% c("Full-8", "Core-6") &
    SE %in% paste0("SE", 1:9)
]

if (nrow(dt) != 18L) {
  stop(
    sprintf(
      "Expected 18 rows (9 SEs x 2 cohorts), found %d.",
      nrow(dt)
    ),
    call. = FALSE
  )
}

# ------------------------------------------------------------
# 3. QA frozen integrated values
# ------------------------------------------------------------
get_val <- function(cohort, se, col) {
  z <- dt[
    Cohort == cohort & SE == se,
    get(col)
  ]

  if (length(z) != 1L) {
    stop(
      paste0(
        "Could not uniquely retrieve ",
        cohort, " / ", se, " / ", col, "."
      ),
      call. = FALSE
    )
  }

  as.numeric(z)
}

qa <- c(
  abs(get_val("Full-8", "SE7", "MedianAbsDeltaCLR") - 1.2612565) < 1e-4,
  abs(get_val("Full-8", "SE7", "SpearmanRho") - 0.38095238) < 1e-4,
  abs(get_val("Full-8", "SE5", "MedianSignedDeltaCLR") - (-0.69731442)) < 1e-4,
  abs(get_val("Full-8", "SE6", "SpearmanRho") - (-0.61904762)) < 1e-4,
  abs(get_val("Full-8", "SE1", "SpearmanRho") - 0.78571429) < 1e-4
)

if (!all(qa)) {
  stop(
    "M4 integrated-summary QA failed.",
    call. = FALSE
  )
}

message("Integrated M4 summary QA passed.")

# ------------------------------------------------------------
# 4. Prepare left-panel data
# ------------------------------------------------------------
full8 <- dt[
  Cohort == "Full-8",
  .(
    SE,
    Rho_Full8 = SpearmanRho,
    Mag_Full8 = MedianAbsDeltaCLR,
    Signed_Full8 = MedianSignedDeltaCLR
  )
]

core6 <- dt[
  Cohort == "Core-6",
  .(
    SE,
    Rho_Core6 = SpearmanRho,
    Mag_Core6 = MedianAbsDeltaCLR
  )
]

plot_dt <- merge(
  full8,
  core6,
  by = "SE",
  all = FALSE
)

plot_dt[
  ,
  SE := factor(
    SE,
    levels = paste0("SE", 1:9)
  )
]

# ------------------------------------------------------------
# 5. Read cancer-specific DeltaCLR table
# ------------------------------------------------------------
delta_raw <- fread(
  DELTA_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

delta_names <- names(delta_raw)

pick_col <- function(candidates) {
  hit <- candidates[candidates %in% delta_names]
  if (length(hit)) hit[1] else NA_character_
}

cancer_col <- pick_col(c(
  "CancerType",
  "Cancer",
  "cancer_type",
  "Origin"
))

se_col <- pick_col(c(
  "SE",
  "SpatialEcotype",
  "Ecotype"
))

delta_col <- pick_col(c(
  "DeltaCLR",
  "Delta_CLR",
  "CancerDeltaCLR",
  "HM_minus_PT_DeltaCLR",
  "HM_minus_PT_CLR",
  "HM_minus_PT"
))

cohort_col <- pick_col(c(
  "Cohort",
  "AnalysisSet",
  "Analysis_Set",
  "Set"
))

if (is.na(delta_col)) {
  cand <- grep(
    "delta.*clr|hm.*pt.*clr|clr.*delta",
    delta_names,
    ignore.case = TRUE,
    value = TRUE
  )
  if (length(cand)) {
    delta_col <- cand[1]
  }
}

if (any(is.na(c(cancer_col, se_col, delta_col)))) {
  stop(
    paste0(
      "Could not identify CancerType / SE / DeltaCLR columns in:\n  ",
      DELTA_FILE, "\n",
      "Detected columns:\n  ",
      paste(delta_names, collapse = ", ")
    ),
    call. = FALSE
  )
}

delta_dt <- data.table(
  CancerType = toupper(trimws(as.character(delta_raw[[cancer_col]]))),
  SE = as.character(delta_raw[[se_col]]),
  DeltaCLR = suppressWarnings(as.numeric(delta_raw[[delta_col]]))
)

if (!is.na(cohort_col)) {
  delta_dt[
    ,
    Cohort := as.character(delta_raw[[cohort_col]])
  ]

  if ("Full-8" %in% delta_dt$Cohort) {
    delta_dt <- delta_dt[Cohort == "Full-8"]
  }
}

delta_dt <- delta_dt[
  CancerType %in% CANCER_ORDER &
    SE %in% paste0("SE", 1:9) &
    is.finite(DeltaCLR)
]

dup <- delta_dt[
  ,
  .N,
  by = .(CancerType, SE)
][N > 1L]

if (nrow(dup)) {
  print(dup)
  stop(
    "Duplicate CancerType x SE rows detected in the cancer-specific DeltaCLR table.",
    call. = FALSE
  )
}

# ------------------------------------------------------------
# 6. QA cancer-specific table against frozen signed medians
# ------------------------------------------------------------
for (se_now in REP_SE) {

  z <- delta_dt[
    SE == se_now,
    DeltaCLR
  ]

  if (length(z) != 8L) {
    stop(
      paste0(
        se_now,
        " has ",
        length(z),
        " Full-8 cancer-specific DeltaCLR values; expected 8."
      ),
      call. = FALSE
    )
  }

  observed_med <- median(z)
  expected_med <- get_val(
    "Full-8",
    se_now,
    "MedianSignedDeltaCLR"
  )

  if (abs(observed_med - expected_med) > 1e-6) {
    stop(
      sprintf(
        "%s median DeltaCLR QA failed: observed %.6f, expected %.6f.",
        se_now,
        observed_med,
        expected_med
      ),
      call. = FALSE
    )
  }
}

message("Cancer-specific DeltaCLR QA passed.")

# ------------------------------------------------------------
# 7. Prepare representative-pattern strips
# ------------------------------------------------------------
rep_dt <- delta_dt[
  SE %in% REP_SE
]

rep_dt[
  ,
  SE := factor(
    SE,
    levels = rev(REP_SE)
  )
]

rep_dt[
  ,
  CancerType := factor(
    CancerType,
    levels = CANCER_ORDER
  )
]

# Give each cancer a small, fixed vertical offset inside its SE row.
# This is only for collision avoidance; the y-axis variable remains SE.
offset_map <- setNames(
  seq(-0.18, 0.18, length.out = length(CANCER_ORDER)),
  CANCER_ORDER
)

rep_dt[
  ,
  y_base := as.numeric(SE)
]

rep_dt[
  ,
  y_plot := y_base + offset_map[as.character(CancerType)]
]

fwrite(
  plot_dt,
  file.path(
    OUT_DIR,
    "Fig2G_integrated_landscape_plotdata_v2.tsv"
  ),
  sep = "\t"
)

fwrite(
  rep_dt,
  file.path(
    OUT_DIR,
    "Fig2G_representative_SE_patterns_plotdata_v2.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 8. Left plot — integrated landscape
# ------------------------------------------------------------
x_all <- c(
  plot_dt$Rho_Full8,
  plot_dt$Rho_Core6
)

y_all <- c(
  plot_dt$Mag_Full8,
  plot_dt$Mag_Core6
)

x_lim <- c(
  min(-0.90, min(x_all, na.rm = TRUE) - 0.08),
  max(0.95, max(x_all, na.rm = TRUE) + 0.08)
)

y_lim <- c(
  0,
  max(1.36, max(y_all, na.rm = TRUE) + 0.10)
)

color_lim <- max(
  abs(plot_dt$Signed_Full8),
  na.rm = TRUE
)

p_left <- ggplot() +

  geom_vline(
    xintercept = 0,
    linetype = "22",
    linewidth = 0.36,
    color = "#9A9A9A"
  ) +

  geom_segment(
    data = plot_dt,
    aes(
      x = Rho_Full8,
      y = Mag_Full8,
      xend = Rho_Core6,
      yend = Mag_Core6
    ),
    linewidth = 0.32,
    color = "#C7C7C7",
    lineend = "round"
  ) +

  geom_point(
    data = plot_dt,
    aes(
      x = Rho_Core6,
      y = Mag_Core6
    ),
    shape = 21,
    size = 2.0,
    stroke = 0.55,
    fill = "white",
    color = "#7F7F7F"
  ) +

  geom_point(
    data = plot_dt,
    aes(
      x = Rho_Full8,
      y = Mag_Full8,
      fill = Signed_Full8
    ),
    shape = 21,
    size = 3.7,
    stroke = 0.62,
    color = "#333333"
  ) +

  ggrepel::geom_text_repel(
    data = plot_dt,
    aes(
      x = Rho_Full8,
      y = Mag_Full8,
      label = SE
    ),
    family = FONT_FAMILY,
    size = 5.6 / 2.845,
    color = "#222222",
    box.padding = 0.24,
    point.padding = 0.20,
    min.segment.length = 0,
    segment.color = "#B0B0B0",
    segment.linewidth = 0.18,
    seed = 20261004,
    max.overlaps = Inf
  ) +

  scale_fill_gradient2(
    low = COL_NEG,
    mid = COL_ZERO,
    high = COL_POS,
    midpoint = 0,
    limits = c(-color_lim, color_lim),
    name = expression("Median " * Delta * "CLR")
  ) +

  scale_x_continuous(
    limits = x_lim,
    breaks = c(-0.8, -0.4, 0, 0.4, 0.8),
    expand = expansion(mult = c(0, 0))
  ) +

  scale_y_continuous(
    limits = y_lim,
    expand = expansion(mult = c(0, 0))
  ) +

  labs(
    x = expression(
      "PT-HM cross-cancer ordering (Spearman " * rho * ")"
    ),
    y = expression(
      "Median |" * Delta * "CLR| across cancer origins"
    ),
    tag = "G"
  ) +

  guides(
    fill = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(18, "mm"),
      barheight = grid::unit(2.0, "mm"),
      ticks = TRUE,
      frame.colour = "#777777"
    )
  ) +

  theme_classic(
    base_family = FONT_FAMILY,
    base_size = 6.4
  ) +

  theme(
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    panel.background = element_rect(
      fill = "white",
      color = NA
    ),
    plot.tag = element_text(
      family = FONT_FAMILY,
      size = 9.0,
      face = "plain",
      hjust = 0,
      vjust = 1
    ),
    plot.tag.position = c(0.003, 0.997),
    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = 5.9,
      margin = margin(t = 3)
    ),
    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = 5.9,
      margin = margin(r = 3)
    ),
    axis.text = element_text(
      family = FONT_FAMILY,
      size = 5.6,
      color = "#222222"
    ),
    axis.line = element_line(
      linewidth = 0.32,
      color = "#222222"
    ),
    axis.ticks = element_line(
      linewidth = 0.22,
      color = "#222222"
    ),
    legend.position = "bottom",
    legend.title = element_text(
      family = FONT_FAMILY,
      size = 5.6
    ),
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 5.2
    ),
    legend.margin = margin(
      t = 1,
      r = 0,
      b = 0,
      l = 0
    ),
    aspect.ratio = 0.90,
    plot.margin = margin(
      t = 3,
      r = 3,
      b = 1,
      l = 2
    )
  )

# ------------------------------------------------------------
# 9. Right plot — representative SE patterns
# ------------------------------------------------------------
delta_max <- max(
  abs(rep_dt$DeltaCLR),
  na.rm = TRUE
)

delta_lim <- max(1.5, ceiling(delta_max * 10) / 10 + 0.12)

p_right <- ggplot(
  rep_dt,
  aes(
    x = DeltaCLR,
    y = y_plot,
    color = CancerType
  )
) +

  geom_vline(
    xintercept = 0,
    linetype = "22",
    linewidth = 0.36,
    color = "#9A9A9A"
  ) +

  geom_segment(
    aes(
      x = 0,
      xend = DeltaCLR,
      y = y_plot,
      yend = y_plot
    ),
    linewidth = 0.38,
    alpha = 0.62,
    show.legend = FALSE
  ) +

  geom_point(
    size = 2.2,
    alpha = 0.95
  ) +

  scale_color_manual(
    values = CANCER_COLORS,
    breaks = CANCER_ORDER,
    drop = FALSE
  ) +

  scale_x_continuous(
    limits = c(-delta_lim, delta_lim),
    expand = expansion(mult = c(0, 0))
  ) +

  scale_y_continuous(
    breaks = seq_along(levels(rep_dt$SE)),
    labels = levels(rep_dt$SE),
    limits = c(
      0.55,
      length(levels(rep_dt$SE)) + 0.45
    ),
    expand = expansion(mult = c(0, 0))
  ) +

  labs(
    x = expression(Delta * "CLR (HM - PT)"),
    y = NULL,
    color = NULL
  ) +

  guides(
    color = guide_legend(
      nrow = 2,
      byrow = TRUE,
      keywidth = grid::unit(3.5, "mm"),
      keyheight = grid::unit(2.5, "mm")
    )
  ) +

  theme_classic(
    base_family = FONT_FAMILY,
    base_size = 6.4
  ) +

  theme(
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    panel.background = element_rect(
      fill = "white",
      color = NA
    ),
    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = 5.9,
      margin = margin(t = 3)
    ),
    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 5.5,
      color = "#222222"
    ),
    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 6.1,
      face = "bold",
      color = "#222222"
    ),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.line.x = element_line(
      linewidth = 0.32,
      color = "#222222"
    ),
    axis.ticks.x = element_line(
      linewidth = 0.22,
      color = "#222222"
    ),
    legend.position = "bottom",
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 5.1
    ),
    legend.spacing.x = grid::unit(0.5, "mm"),
    plot.margin = margin(
      t = 5,
      r = 2,
      b = 1,
      l = 2
    )
  )

# ------------------------------------------------------------
# 10. Combine
# ------------------------------------------------------------
combined <- p_left + p_right +
  plot_layout(
    widths = c(1.58, 1.00),
    guides = "keep"
  )

# ------------------------------------------------------------
# 11. Export
# ------------------------------------------------------------
PDF_FILE <- file.path(
  OUT_DIR,
  "Fig2G_integrated_SE_remodeling_plus_patterns_v2.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig2G_integrated_SE_remodeling_plus_patterns_v2.png"
)

ggsave(
  PDF_FILE,
  combined,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  PNG_FILE,
  combined,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  dpi = 600,
  bg = "white"
)

message("\nFigure 2G v2 completed.")
message("Summary input: ", SUMMARY_FILE)
message("Delta input:   ", DELTA_FILE)
message("PDF:           ", PDF_FILE)
message("PNG:           ", PNG_FILE)
