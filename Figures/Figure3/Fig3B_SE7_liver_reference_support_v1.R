#!/usr/bin/env Rscript

# Figure 3B — SE7 remodeling relative to independent liver references
# Version: v1
#
# Main analysis:
#   Full-8 metastatic-origin cancers only.
#
# Left matrix:
#   fill = GapReduction = |PT - reference| - |HM - reference|
#          positive values mean HM is closer to the reference than PT.
#   black outline = joint support for the prespecified SE7 remodeling direction
#                   AND movement toward the liver reference.
#
# Right summary:
#   joint-support proportion across the eight cancer origins.
#   For SE7, support is limited and does not define a uniform liver-reference shift.
#
# This is a hypothesis-focused display of the frozen M5.1 result,
# not a new SE screen.
#
# Inputs:
#   results/01_panCancer_LM/M5_liver_associated_common_SE/
#     M5_1_liver_reference_approach/tables/
#       M5_1_SE5_SE7_by_cancer_reference.tsv
#       M5_1_SE5_SE7_reference_support_summary.tsv
#
# Output:
#   ./SE_metastasis/Figures/Figure 3/Figure 3A/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

# -------------------------------------------------------------------------
# 0. Locate project
# -------------------------------------------------------------------------

REL_TABLE_DIR <- file.path(
  "results",
  "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_1_liver_reference_approach",
  "tables"
)

REL_BY_CANCER <- file.path(
  REL_TABLE_DIR,
  "M5_1_SE5_SE7_by_cancer_reference.tsv"
)

REL_SUMMARY <- file.path(
  REL_TABLE_DIR,
  "M5_1_SE5_SE7_reference_support_summary.tsv"
)

PROJECT_CANDIDATES <- unique(c(
  "./SE_metastasis",
  ".",
  "/Users/kai/BaiduSyncdisk/SE_metastasis"
))

project_ok <- vapply(
  PROJECT_CANDIDATES,
  function(x) {
    file.exists(file.path(x, REL_BY_CANCER)) &&
      file.exists(file.path(x, REL_SUMMARY))
  },
  logical(1)
)

if (!any(project_ok)) {
  stop(
    paste0(
      "Cannot locate frozen M5.1 liver-reference outputs.\n",
      "Expected relative files:\n  ",
      REL_BY_CANCER,
      "\n  ",
      REL_SUMMARY
    ),
    call. = FALSE
  )
}

PROJECT_DIR <- PROJECT_CANDIDATES[which(project_ok)[1]]

BY_CANCER_FILE <- file.path(
  PROJECT_DIR,
  REL_BY_CANCER
)

SUMMARY_FILE <- file.path(
  PROJECT_DIR,
  REL_SUMMARY
)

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
# 1. Figure settings
# -------------------------------------------------------------------------

FONT_FAMILY <- "Arial"

OUT_WIDTH_MM <- 112
OUT_HEIGHT_MM <- 49

FULL8 <- c(
  "CRC",
  "PDAC",
  "GC",
  "UVM",
  "LUAD",
  "TNBC",
  "PNET",
  "SINET"
)

REFERENCE_ORDER <- c(
  "HCC_primary",
  "ICC_primary",
  "HCC_adjacent",
  "ICC_adjacent",
  "Healthy_liver"
)

REFERENCE_LABELS <- c(
  HCC_primary = "HCC primary",
  ICC_primary = "ICC primary",
  HCC_adjacent = "HCC-adjacent liver",
  ICC_adjacent = "ICC-adjacent liver",
  Healthy_liver = "Healthy liver"
)

# Reference sample sizes from the frozen M5.1 input.
REFERENCE_N <- c(
  HCC_primary = 10L,
  ICC_primary = 3L,
  HCC_adjacent = 7L,
  ICC_adjacent = 2L,
  Healthy_liver = 2L
)

NEG_COLOR <- "#4C72B0"
ZERO_COLOR <- "#F7F7F7"
POS_COLOR <- "#D95F59"

# -------------------------------------------------------------------------
# 2. Read frozen outputs
# -------------------------------------------------------------------------

by_cancer <- fread(
  BY_CANCER_FILE,
  sep = "\t",
  na.strings = c(
    "NA",
    "",
    "NaN"
  ),
  showProgress = FALSE
)

summary_dt <- fread(
  SUMMARY_FILE,
  sep = "\t",
  na.strings = c(
    "NA",
    "",
    "NaN"
  ),
  showProgress = FALSE
)

required_by_cancer <- c(
  "CancerType",
  "SE",
  "ReferenceGroup",
  "GapReduction",
  "JointSupportM4AndLiver"
)

required_summary <- c(
  "Cohort",
  "SE",
  "ReferenceGroup",
  "nCancerOrigins",
  "nJointSupport",
  "PropJointSupport",
  "MedianGapReduction"
)

missing_by_cancer <- setdiff(
  required_by_cancer,
  names(by_cancer)
)

missing_summary <- setdiff(
  required_summary,
  names(summary_dt)
)

if (length(missing_by_cancer) > 0L) {
  stop(
    "By-cancer table missing columns: ",
    paste(
      missing_by_cancer,
      collapse = ", "
    ),
    call. = FALSE
  )
}

if (length(missing_summary) > 0L) {
  stop(
    "Summary table missing columns: ",
    paste(
      missing_summary,
      collapse = ", "
    ),
    call. = FALSE
  )
}

# -------------------------------------------------------------------------
# 3. Restrict to the frozen Figure 3A target
# -------------------------------------------------------------------------

plot_dt <- by_cancer[
  SE == "SE7" &
    CancerType %in% FULL8 &
    ReferenceGroup %in% REFERENCE_ORDER
]

sum_dt <- summary_dt[
  Cohort == "Full-8" &
    SE == "SE7" &
    ReferenceGroup %in% REFERENCE_ORDER
]

if (nrow(plot_dt) != 40L) {
  stop(
    sprintf(
      "Expected 40 SE7 cancer-reference rows (8 cancers x 5 references), found %d.",
      nrow(plot_dt)
    ),
    call. = FALSE
  )
}

if (nrow(sum_dt) != 5L) {
  stop(
    sprintf(
      "Expected 5 Full-8 SE7 reference-summary rows, found %d.",
      nrow(sum_dt)
    ),
    call. = FALSE
  )
}

# -------------------------------------------------------------------------
# 4. Frozen-result QA
# -------------------------------------------------------------------------

qa_expected <- data.table(
  ReferenceGroup = REFERENCE_ORDER,
  ExpectedJoint = c(
    0L,
    0L,
    3L,
    2L,
    0L
  ),
  ExpectedMedianGap = c(
    -1.095,
    -1.160,
    -0.158,
    -0.311,
    -0.934
  )
)

qa_dt <- merge(
  sum_dt[
    ,
    .(
      ReferenceGroup,
      nCancerOrigins,
      nJointSupport,
      MedianGapReduction
    )
  ],
  qa_expected,
  by = "ReferenceGroup",
  all.x = TRUE,
  all.y = TRUE
)

qa_ok <- c(
  all(
    qa_dt$nCancerOrigins == 8L
  ),
  all(
    qa_dt$nJointSupport == qa_dt$ExpectedJoint
  ),
  all(
    abs(
      qa_dt$MedianGapReduction -
        qa_dt$ExpectedMedianGap
    ) < 0.015
  )
)

if (!all(qa_ok)) {
  print(
    qa_dt[
      order(
        match(
          ReferenceGroup,
          REFERENCE_ORDER
        )
      )
    ]
  )

  stop(
    paste0(
      "Figure 3A QA failed. Frozen SE7 liver-reference results ",
      "were not reproduced."
    ),
    call. = FALSE
  )
}

message("Figure 3A frozen-result QA passed.")

# -------------------------------------------------------------------------
# 5. Prepare plot data
# -------------------------------------------------------------------------

plot_dt[
  ,
  CancerType := factor(
    CancerType,
    levels = FULL8
  )
]

plot_dt[
  ,
  ReferenceGroup := factor(
    ReferenceGroup,
    levels = rev(
      REFERENCE_ORDER
    ),
    labels = rev(
      unname(
        REFERENCE_LABELS[
          REFERENCE_ORDER
        ]
      )
    )
  )
]

plot_dt[
  ,
  JointSupport := as.logical(
    JointSupportM4AndLiver
  )
]

sum_dt[
  ,
  ReferenceLabel := factor(
    ReferenceGroup,
    levels = rev(
      REFERENCE_ORDER
    ),
    labels = rev(
      unname(
        REFERENCE_LABELS[
          REFERENCE_ORDER
        ]
      )
    )
  )
]

sum_dt[
  ,
  SupportLabel := paste0(
    nJointSupport,
    "/",
    nCancerOrigins
  )
]

sum_dt[
  ,
  LabelX := pmin(
    PropJointSupport + 0.075,
    0.92
  )
]

# Symmetric fill scale. Robust cap prevents a single outlying cancer-reference
# combination from flattening the rest of the matrix.
fill_lim <- quantile(
  abs(
    plot_dt$GapReduction
  ),
  probs = 0.95,
  na.rm = TRUE,
  names = FALSE
)

if (!is.finite(fill_lim) || fill_lim <= 0) {
  fill_lim <- max(
    abs(
      plot_dt$GapReduction
    ),
    na.rm = TRUE
  )
}

if (!is.finite(fill_lim) || fill_lim <= 0) {
  fill_lim <- 1
}

# Export plotting data for audit.
fwrite(
  plot_dt,
  file.path(
    OUT_DIR,
    "Fig3B_SE7_liver_reference_by_cancer_plotdata_v1.tsv"
  ),
  sep = "\t"
)

fwrite(
  sum_dt,
  file.path(
    OUT_DIR,
    "Fig3B_SE7_liver_reference_summary_v1.tsv"
  ),
  sep = "\t"
)

# -------------------------------------------------------------------------
# 6. Left panel — cancer-origin matrix
# -------------------------------------------------------------------------

p_matrix <- ggplot(
  plot_dt,
  aes(
    x = CancerType,
    y = ReferenceGroup
  )
) +

  geom_tile(
    width = 0.88,
    height = 0.80,
    fill = "white",
    color = "#E9E9E9",
    linewidth = 0.20
  ) +

  # Subtle separation between liver-tumor references (top two rows)
  # and non-tumor liver references (bottom three rows).
  geom_hline(
    yintercept = 3.5,
    linewidth = 0.28,
    color = "#CFCFCF"
  ) +

  # Non-joint-support cancer-reference combinations.
  geom_point(
    data = plot_dt[
      JointSupport == FALSE
    ],
    aes(
      fill = GapReduction
    ),
    shape = 21,
    size = 3.10,
    stroke = 0.26,
    color = "#B8B8B8"
  ) +

  # Joint-support combinations receive a dark outline.
  geom_point(
    data = plot_dt[
      JointSupport == TRUE
    ],
    aes(
      fill = GapReduction
    ),
    shape = 21,
    size = 3.35,
    stroke = 0.58,
    color = "#222222"
  ) +

  scale_fill_gradient2(
    low = NEG_COLOR,
    mid = ZERO_COLOR,
    high = POS_COLOR,
    midpoint = 0,
    limits = c(
      -fill_lim,
      fill_lim
    ),
    oob = scales::squish,
    name = "Gap reduction"
  ) +

  scale_x_discrete(
    drop = FALSE
  ) +

  scale_y_discrete(
    drop = FALSE
  ) +

  labs(
    x = NULL,
    y = NULL
  ) +

  guides(
    fill = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(
        20,
        "mm"
      ),
      barheight = grid::unit(
        1.5,
        "mm"
      ),
      ticks = TRUE,
      frame.colour = "#777777"
    )
  ) +

  theme_minimal(
    base_family = FONT_FAMILY,
    base_size = 6.2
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
    panel.grid = element_blank(),
    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 5.2,
      color = "#222222",
      margin = margin(
        t = 2
      )
    ),
    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 5.2,
      color = "#222222",
      margin = margin(
        r = 3
      )
    ),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.margin = margin(t = -1, r = 0, b = 0, l = 0),
    legend.box.margin = margin(0, 0, 0, 0),
    legend.title = element_text(
      family = FONT_FAMILY,
      size = 5.0
    ),
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 4.8
    ),
    plot.margin = margin(
      t = 2,
      r = 2,
      b = 1,
      l = 2
    )
  )

# -------------------------------------------------------------------------
# 7. Right panel — joint-support proportion
# -------------------------------------------------------------------------

p_summary <- ggplot(
  sum_dt,
  aes(
    x = PropJointSupport,
    y = ReferenceLabel
  )
) +

  geom_hline(
    yintercept = 3.5,
    linewidth = 0.28,
    color = "#CFCFCF"
  ) +

  geom_segment(
    aes(
      x = 0,
      xend = PropJointSupport,
      y = ReferenceLabel,
      yend = ReferenceLabel
    ),
    linewidth = 1.00,
    lineend = "round",
    color = "#D0D0D0"
  ) +

  geom_point(
    aes(
      fill = MedianGapReduction
    ),
    shape = 21,
    size = 3.25,
    stroke = 0.42,
    color = "#333333"
  ) +

  geom_text(
    aes(
      x = LabelX,
      label = SupportLabel
    ),
    family = FONT_FAMILY,
    size = 4.8 / 2.845,
    hjust = 0,
    color = "#222222"
  ) +

  scale_fill_gradient2(
    low = NEG_COLOR,
    mid = ZERO_COLOR,
    high = POS_COLOR,
    midpoint = 0,
    limits = c(
      -fill_lim,
      fill_lim
    ),
    oob = scales::squish,
    guide = "none"
  ) +

  scale_x_continuous(
    limits = c(
      0,
      1.0
    ),
    breaks = c(
      0,
      0.5,
      1.0
    ),
    labels = c(
      "0",
      "50",
      "100"
    ),
    expand = expansion(
      add = c(
        0.055,
        0.035
      )
    )
  ) +

  scale_y_discrete(
    drop = FALSE
  ) +

  labs(
    x = "Joint support (%)",
    y = NULL
  ) +

  theme_classic(
    base_family = FONT_FAMILY,
    base_size = 6.2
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
    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 4.9,
      color = "#222222"
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = 5.0,
      margin = margin(
        t = 2
      )
    ),
    axis.line.x = element_line(
      linewidth = 0.30,
      color = "#222222"
    ),
    axis.ticks.x = element_line(
      linewidth = 0.22,
      color = "#222222"
    ),
    plot.margin = margin(
      t = 2,
      r = 1,
      b = 4,
      l = 0
    )
  )

# -------------------------------------------------------------------------
# 8. Combine
# -------------------------------------------------------------------------

combined <- p_matrix + p_summary +
  plot_layout(
    nrow = 1,
    widths = c(
      2.65,
      0.95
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
# 9. Export
# -------------------------------------------------------------------------

PDF_FILE <- file.path(
  OUT_DIR,
  "Fig3B_SE7_liver_reference_support_v1.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig3B_SE7_liver_reference_support_v1.png"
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

message("\nFigure 3B v1 completed.")
message("Input by-cancer table: ", BY_CANCER_FILE)
message("Input summary table:   ", SUMMARY_FILE)
message("PDF:                   ", PDF_FILE)
message("PNG:                   ", PNG_FILE)
