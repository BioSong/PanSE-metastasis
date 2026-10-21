#!/usr/bin/env Rscript

# Figure 3C — All-9-SE spatial reorganization across PDAC liver-metastasis contexts
# Version: v2
#
# Compact all-9 background for Figure 3:
#   columns = SE1-SE9
#   rows    = spatial transitions
#   fill    = median within-section Delta SE-only composition
#   size    = direction consistency across evaluable sections
#
# This panel provides the all-9-SE ecological background for the preselected
# SE5 / SE7 analyses; it is not used to re-screen or reprioritize SEs.
#
# Input:
#   results/01_panCancer_LM/M5_liver_associated_common_SE/
#     M5_2_spatial/GSE272362/
#       M5_2_3_6_published_K10_SE_context/tables/
#         GSE272362_All9SE_published_K10_contrast_summary.tsv
#
# Output:
#   ./SE_metastasis/Figures/Figure 3/Figure 3C/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
  library(grid)
})

# -------------------------------------------------------------------------
# 0. Locate project
# -------------------------------------------------------------------------
REL_INPUT <- file.path(
  "results",
  "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial",
  "GSE272362",
  "M5_2_3_6_published_K10_SE_context",
  "tables",
  "GSE272362_All9SE_published_K10_contrast_summary.tsv"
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
      "Cannot locate frozen all-9-SE K10 contrast summary.\n",
      "Expected relative path:\n  ",
      REL_INPUT
    ),
    call. = FALSE
  )
}

PROJECT_DIR <- PROJECT_CANDIDATES[which(project_ok)[1]]
INPUT_FILE <- file.path(PROJECT_DIR, REL_INPUT)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "Figures",
  "Figure 3",
  "Figure 3C"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# -------------------------------------------------------------------------
# 1. Settings
# -------------------------------------------------------------------------
FONT_FAMILY <- "Arial"

OUT_WIDTH_MM <- 100
OUT_HEIGHT_MM <- 55

SE_ORDER <- paste0("SE", 1:9)

CONTRAST_ORDER <- c(
  "CC8_minus_CC6",
  "CC7_minus_CC8",
  "CC7_minus_CC6"
)

CONTRAST_LABELS <- c(
  CC8_minus_CC6 = "CC6 \u2192 CC8\nLiver \u2192 transition",
  CC7_minus_CC8 = "CC8 \u2192 CC7\nTransition \u2192 border",
  CC7_minus_CC6 = "CC6 \u2192 CC7\nLiver \u2192 border"
)

COL_NEG <- "#4C72B0"
COL_ZERO <- "#F7F7F7"
COL_POS <- "#D95F59"

# -------------------------------------------------------------------------
# 2. Read frozen summary
# -------------------------------------------------------------------------
dt <- fread(
  INPUT_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

required_cols <- c(
  "SE",
  "Contrast",
  "nPairedSections",
  "MedianDelta",
  "nPositive",
  "nNegative",
  "nZero",
  "PositiveFraction"
)

missing_cols <- setdiff(
  required_cols,
  names(dt)
)

if (length(missing_cols)) {
  stop(
    paste0(
      "Missing required columns:\n  ",
      paste(missing_cols, collapse = ", ")
    ),
    call. = FALSE
  )
}

plot_dt <- dt[
  SE %in% SE_ORDER &
    Contrast %in% CONTRAST_ORDER &
    is.finite(MedianDelta)
]

if (nrow(plot_dt) != 27L) {
  stop(
    sprintf(
      "Expected 27 rows (9 SEs x 3 contrasts), found %d.",
      nrow(plot_dt)
    ),
    call. = FALSE
  )
}

# -------------------------------------------------------------------------
# 3. QA against frozen SE5 / SE7 results
# -------------------------------------------------------------------------
get_row <- function(se_name, contrast_name) {

  z <- plot_dt[
    SE == se_name &
      Contrast == contrast_name
  ]

  if (nrow(z) != 1L) {
    stop(
      "Could not uniquely retrieve ",
      se_name,
      " / ",
      contrast_name,
      ".",
      call. = FALSE
    )
  }

  z
}

se5_86 <- get_row("SE5", "CC8_minus_CC6")
se5_78 <- get_row("SE5", "CC7_minus_CC8")
se7_86 <- get_row("SE7", "CC8_minus_CC6")
se7_78 <- get_row("SE7", "CC7_minus_CC8")

qa_ok <- c(
  se5_86$nPairedSections == 6L,
  se5_86$nPositive == 6L,
  abs(se5_86$MedianDelta - 0.018) < 0.006,

  se5_78$nPairedSections == 3L,
  se5_78$nPositive == 3L,
  abs(se5_78$MedianDelta - 0.052) < 0.010,

  se7_86$nPairedSections == 6L,
  se7_86$nPositive == 6L,
  abs(se7_86$MedianDelta - 0.015) < 0.006,

  se7_78$nPairedSections == 3L,
  se7_78$nPositive == 1L,
  abs(se7_78$MedianDelta - (-0.008)) < 0.008
)

if (!all(qa_ok)) {
  stop(
    paste0(
      "Figure 3C QA failed. The all-9 contrast summary does not reproduce ",
      "the frozen SE5 / SE7 results."
    ),
    call. = FALSE
  )
}

message("Figure 3C frozen-result QA passed.")

# -------------------------------------------------------------------------
# 4. Display quantities
# -------------------------------------------------------------------------
# Direction consistency is the fraction of evaluable sections sharing the
# dominant non-zero direction. Exact zeros do not count toward either direction.
plot_dt[
  ,
  DirectionConsistency := pmax(
    nPositive,
    nNegative
  ) / nPairedSections
]

plot_dt[
  ,
  SE := factor(
    SE,
    levels = SE_ORDER
  )
]

plot_dt[
  ,
  Contrast := factor(
    Contrast,
    levels = CONTRAST_ORDER,
    labels = unname(
      CONTRAST_LABELS[CONTRAST_ORDER]
    )
  )
]

color_lim <- max(
  abs(plot_dt$MedianDelta),
  na.rm = TRUE
)

if (!is.finite(color_lim) || color_lim <= 0) {
  color_lim <- 0.10
}

fwrite(
  plot_dt,
  file.path(
    OUT_DIR,
    "Fig3C_All9SE_context_reorganization_plotdata_v2.tsv"
  ),
  sep = "\t"
)

# -------------------------------------------------------------------------
# 5. Plot
# -------------------------------------------------------------------------
p <- ggplot(
  plot_dt,
  aes(
    x = SE,
    y = Contrast
  )
) +

  geom_point(
    aes(
      size = DirectionConsistency,
      fill = MedianDelta
    ),
    shape = 21,
    stroke = 0.28,
    color = "#606060"
  ) +

  scale_fill_gradient2(
    low = COL_NEG,
    mid = COL_ZERO,
    high = COL_POS,
    midpoint = 0,
    limits = c(
      -color_lim,
      color_lim
    ),
    oob = scales::squish,
    name = expression(
      "Median " * Delta * " composition"
    )
  ) +

  scale_size_continuous(
    limits = c(
      0.5,
      1.0
    ),
    breaks = c(
      0.5,
      0.75,
      1.0
    ),
    labels = c(
      "50%",
      "75%",
      "100%"
    ),
    range = c(
      2.0,
      4.4
    ),
    name = "Direction consistency"
  ) +

  scale_x_discrete(
    drop = FALSE
  ) +

  scale_y_discrete(
    drop = FALSE
  ) +

  labs(
    x = NULL,
    y = NULL,
    tag = "C"
  ) +

  guides(
    fill = guide_colorbar(
      order = 1,
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(
        22,
        "mm"
      ),
      barheight = grid::unit(
        1.8,
        "mm"
      ),
      ticks = TRUE,
      frame.colour = "#777777"
    ),
    size = guide_legend(
      order = 2,
      title.position = "top",
      title.hjust = 0.5,
      nrow = 1,
      byrow = TRUE,
      keywidth = grid::unit(
        5.0,
        "mm"
      ),
      override.aes = list(
        fill = "white",
        color = "#606060",
        stroke = 0.28
      )
    )
  ) +

  theme_minimal(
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

    panel.grid.major = element_line(
      color = "#ECECEC",
      linewidth = 0.28
    ),

    panel.grid.minor = element_blank(),

    plot.tag = element_text(
      family = FONT_FAMILY,
      size = 8.5,
      face = "plain",
      hjust = 0,
      vjust = 1
    ),

    plot.tag.position = c(
      0.006,
      0.985
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 5.8,
      color = "#222222",
      margin = margin(
        t = 3
      )
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 5.3,
      lineheight = 0.93,
      color = "#222222",
      hjust = 1,
      margin = margin(
        r = 5
      )
    ),

    axis.ticks = element_blank(),

    legend.position = "bottom",

    legend.box = "horizontal",

    legend.box.just = "center",

    legend.title = element_text(
      family = FONT_FAMILY,
      size = 5.2
    ),

    legend.text = element_text(
      family = FONT_FAMILY,
      size = 4.9
    ),

    legend.spacing.x = grid::unit(
      2.0,
      "mm"
    ),

    legend.margin = margin(
      t = 1,
      r = 0,
      b = 0,
      l = 0
    ),

    # 3 transition rows x 9 SE columns: deliberately wide, not a tall heatmap.
    aspect.ratio = 0.34,

    plot.margin = margin(
      t = 5,
      r = 3,
      b = 1,
      l = 8
    )
  )

# -------------------------------------------------------------------------
# 6. Export
# -------------------------------------------------------------------------
PDF_FILE <- file.path(
  OUT_DIR,
  "Fig3C_All9SE_context_reorganization_v2.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig3C_All9SE_context_reorganization_v2.png"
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

message("\nFigure 3C v2 completed.")
message("Input: ", INPUT_FILE)
message("PDF:   ", PDF_FILE)
message("PNG:   ", PNG_FILE)
