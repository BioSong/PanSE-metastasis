#!/usr/bin/env Rscript

# Figure 3B — Cohort-level SE5 / SE7 spatial-context trajectories
# Version: v2
#
# Display:
#   Section-level SE-only composition across the validated PDAC liver-metastasis
#   spatial contexts:
#
#       CC6 liver -> CC8 transition -> CC7 invasive border
#
#   Thin grey lines = individual HM sections.
#   Colored points = section-level values in each spatial context.
#   Thick SE-colored line + open diamonds = context medians.
#   Vertical segments = context IQR.
#
# Stability rule:
#   A section x context must contain >=20 spots.
#
# Frozen results used for QA:
#   SE5:
#     CC8 - CC6: 6/6 > 0; median ~ +0.018
#     CC7 - CC8: 3/3 > 0; median ~ +0.052
#   SE7:
#     CC8 - CC6: 6/6 > 0; median ~ +0.015
#     CC7 - CC8: 1/3 > 0; median ~ -0.008
#
# Input:
#   results/01_panCancer_LM/M5_liver_associated_common_SE/
#     M5_2_spatial/GSE272362/
#       M5_2_3_6_published_K10_SE_context/tables/
#         GSE272362_SE5_SE7_by_published_K10_context_section.tsv
#
# Output:
#   ./SE_metastasis/Figures/Figure 3/Figure 3B/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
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
  "GSE272362_SE5_SE7_by_published_K10_context_section.tsv"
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
      "Cannot locate frozen GSE272362 context table.\n",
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
  "Figure 3B"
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

OUT_WIDTH_MM <- 102
OUT_HEIGHT_MM <- 58

MIN_CONTEXT_SPOTS <- 20L

CONTEXT_ORDER <- c(
  "CC6",
  "CC8",
  "CC7"
)

CONTEXT_LABELS <- c(
  CC6 = "CC6\nLiver",
  CC8 = "CC8\nTransition",
  CC7 = "CC7\nInvasive border"
)

CONTEXT_COLORS <- c(
  CC6 = "#2166AC",
  CC8 = "#FDB863",
  CC7 = "#B2182B"
)

SE_COLORS <- c(
  SE5 = "#D89B20",
  SE7 = "#7A4EAB"
)

# -------------------------------------------------------------------------
# 2. Read frozen section-level table
# -------------------------------------------------------------------------
dt <- fread(
  INPUT_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

required_cols <- c(
  "ImageName",
  "PatientID",
  "PublishedK10CC",
  "SE",
  "nSpots",
  "WeightedSE"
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
  SE %in% c("SE5", "SE7") &
    PublishedK10CC %in% CONTEXT_ORDER &
    nSpots >= MIN_CONTEXT_SPOTS &
    is.finite(WeightedSE)
]

plot_dt[
  ,
  PublishedK10CC := factor(
    PublishedK10CC,
    levels = CONTEXT_ORDER
  )
]

plot_dt[
  ,
  SE := factor(
    SE,
    levels = c("SE5", "SE7")
  )
]

# -------------------------------------------------------------------------
# 3. QA frozen counts and directional results
# -------------------------------------------------------------------------
context_n <- plot_dt[
  ,
  uniqueN(ImageName),
  by = .(
    SE,
    PublishedK10CC
  )
]

message("Stable-section counts:")
print(context_n)

get_pair_contrast <- function(se_name, context_a, context_b) {

  a <- plot_dt[
    SE == se_name &
      PublishedK10CC == context_a,
    .(
      ImageName,
      A = WeightedSE
    )
  ]

  b <- plot_dt[
    SE == se_name &
      PublishedK10CC == context_b,
    .(
      ImageName,
      B = WeightedSE
    )
  ]

  z <- merge(
    a,
    b,
    by = "ImageName",
    all = FALSE
  )

  z[
    ,
    Delta := B - A
  ]

  z
}

se5_86 <- get_pair_contrast(
  "SE5",
  "CC6",
  "CC8"
)

se5_78 <- get_pair_contrast(
  "SE5",
  "CC8",
  "CC7"
)

se7_86 <- get_pair_contrast(
  "SE7",
  "CC6",
  "CC8"
)

se7_78 <- get_pair_contrast(
  "SE7",
  "CC8",
  "CC7"
)

qa_ok <- c(
  nrow(se5_86) == 6L,
  sum(se5_86$Delta > 0) == 6L,
  abs(median(se5_86$Delta) - 0.018) < 0.006,

  nrow(se5_78) == 3L,
  sum(se5_78$Delta > 0) == 3L,
  abs(median(se5_78$Delta) - 0.052) < 0.010,

  nrow(se7_86) == 6L,
  sum(se7_86$Delta > 0) == 6L,
  abs(median(se7_86$Delta) - 0.015) < 0.006,

  nrow(se7_78) == 3L,
  sum(se7_78$Delta > 0) == 1L,
  abs(median(se7_78$Delta) - (-0.008)) < 0.008
)

if (!all(qa_ok)) {
  stop(
    paste0(
      "Figure 3B QA failed. The section-level context table does not reproduce ",
      "the frozen M5.2 SE5/SE7 trajectory results."
    ),
    call. = FALSE
  )
}

message(
  sprintf(
    paste0(
      "QA passed.\n",
      "SE5 CC8-CC6: n=%d, positive=%d, median=%.4f\n",
      "SE5 CC7-CC8: n=%d, positive=%d, median=%.4f\n",
      "SE7 CC8-CC6: n=%d, positive=%d, median=%.4f\n",
      "SE7 CC7-CC8: n=%d, positive=%d, median=%.4f"
    ),
    nrow(se5_86),
    sum(se5_86$Delta > 0),
    median(se5_86$Delta),
    nrow(se5_78),
    sum(se5_78$Delta > 0),
    median(se5_78$Delta),
    nrow(se7_86),
    sum(se7_86$Delta > 0),
    median(se7_86$Delta),
    nrow(se7_78),
    sum(se7_78$Delta > 0),
    median(se7_78$Delta)
  )
)

# -------------------------------------------------------------------------
# 4. Prepare summary statistics
# -------------------------------------------------------------------------
summary_dt <- plot_dt[
  ,
  .(
    Median = median(
      WeightedSE,
      na.rm = TRUE
    ),
    Q25 = quantile(
      WeightedSE,
      probs = 0.25,
      na.rm = TRUE,
      names = FALSE
    ),
    Q75 = quantile(
      WeightedSE,
      probs = 0.75,
      na.rm = TRUE,
      names = FALSE
    ),
    N = uniqueN(ImageName)
  ),
  by = .(
    SE,
    PublishedK10CC
  )
]

# Shared y scale across SE5 and SE7.
y_max <- max(
  plot_dt$WeightedSE,
  na.rm = TRUE
)

y_lim <- c(
  0,
  y_max * 1.10
)

fwrite(
  plot_dt,
  file.path(
    OUT_DIR,
    "Fig3B_section_context_trajectory_plotdata_v2.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    OUT_DIR,
    "Fig3B_context_summary_v2.tsv"
  ),
  sep = "\t"
)

# -------------------------------------------------------------------------
# 5. Plot function
# -------------------------------------------------------------------------
make_panel <- function(se_name) {

  d <- plot_dt[
    SE == se_name
  ]

  s <- summary_dt[
    SE == se_name
  ]

  # Individual section trajectories.
  p <- ggplot(
    d,
    aes(
      x = PublishedK10CC,
      y = WeightedSE,
      group = ImageName
    )
  ) +

    geom_line(
      color = "#BDBDBD",
      linewidth = 0.52,
      alpha = 0.70
    ) +

    geom_point(
      aes(
        fill = PublishedK10CC
      ),
      shape = 21,
      size = 2.65,
      stroke = 0.42,
      color = "white",
      alpha = 0.98
    ) +

    # Cohort IQR.
    geom_segment(
      data = s,
      aes(
        x = PublishedK10CC,
        xend = PublishedK10CC,
        y = Q25,
        yend = Q75
      ),
      inherit.aes = FALSE,
      linewidth = 0.70,
      color = SE_COLORS[[se_name]],
      lineend = "round"
    ) +

    # Cohort median trajectory.
    geom_line(
      data = s,
      aes(
        x = PublishedK10CC,
        y = Median,
        group = 1
      ),
      inherit.aes = FALSE,
      linewidth = 0.90,
      color = SE_COLORS[[se_name]],
      lineend = "round"
    ) +

    geom_point(
      data = s,
      aes(
        x = PublishedK10CC,
        y = Median
      ),
      inherit.aes = FALSE,
      shape = 23,
      size = 2.25,
      stroke = 0.55,
      fill = "white",
      color = SE_COLORS[[se_name]]
    ) +

    scale_fill_manual(
      values = CONTEXT_COLORS,
      guide = "none"
    ) +

    scale_x_discrete(
      labels = CONTEXT_LABELS,
      drop = FALSE
    ) +

    scale_y_continuous(
      limits = y_lim,
      expand = expansion(
        mult = c(
          0,
          0
        )
      )
    ) +

    labs(
      x = NULL,
      y = if (se_name == "SE5") {
        "SE-only composition"
      } else {
        NULL
      }
    ) +

    annotate(
      "text",
      x = 2,
      y = y_lim[2] * 0.995,
      label = se_name,
      family = FONT_FAMILY,
      size = 6.4 / 2.845,
      fontface = "bold",
      hjust = 0.5,
      vjust = 1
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
      axis.title.y = element_text(
        family = FONT_FAMILY,
        size = 6.0,
        margin = margin(
          r = 3
        )
      ),
      axis.text.x = element_text(
        family = FONT_FAMILY,
        size = 5.6,
        lineheight = 0.93,
        color = "#222222"
      ),
      axis.text.y = element_text(
        family = FONT_FAMILY,
        size = 5.5,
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
      plot.margin = margin(
        t = 2,
        r = 3,
        b = 1,
        l = 2
      )
    )

  p
}

p_se5 <- make_panel("SE5")
p_se7 <- make_panel("SE7") +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank()
  )

# -------------------------------------------------------------------------
# 6. Combine
# -------------------------------------------------------------------------
combined <- p_se5 + p_se7 +
  plot_layout(
    nrow = 1,
    widths = c(
      1,
      1
    )
  ) +
  plot_annotation(
    tag_levels = list(
      c(
        "B",
        ""
      )
    ),
    theme = theme(
      plot.tag = element_text(
        family = FONT_FAMILY,
        size = 8.7,
        face = "plain"
      ),
      plot.tag.position = c(
        0.002,
        0.995
      )
    )
  )

# -------------------------------------------------------------------------
# 7. Export
# -------------------------------------------------------------------------
PDF_FILE <- file.path(
  OUT_DIR,
  "Fig3B_SE5_SE7_context_trajectories_v2.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig3B_SE5_SE7_context_trajectories_v2.png"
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

message("\nFigure 3B v2 completed.")
message("Input: ", INPUT_FILE)
message("PDF:   ", PDF_FILE)
message("PNG:   ", PNG_FILE)
