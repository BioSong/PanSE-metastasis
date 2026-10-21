#!/usr/bin/env Rscript

# Figure 3E — HCC contextual control of SE5 / SE7 spatial remodeling
# Version: v1
#
# HRA000437 contains four paired HCC patients with:
#   N = Adjacent liver
#   L = Leading edge
#   T = Primary tumor
#
# Each point is one patient represented in a two-transition space:
#   x = L - N  (leading-edge acquisition)
#   y = T - L  (further change inside tumor)
#
# This compact display is intentionally different from Figure 3B:
# it emphasizes contextual specificity rather than another trajectory plot.
#
# Expected frozen pattern:
#   SE7: L - N > 0 in 4/4 patients; T - L mixed (2/4 up, 2/4 down)
#   SE5: L - N > 0 in only 1/4 patients; median L - N ~ -0.003
#
# Input:
#   results/01_panCancer_LM/M5_liver_associated_common_SE/
#     M5_2_spatial/HRA000437/
#       M5_2_4_3_focused_NLT_SE_analysis/tables/
#         HRA000437_SE5_SE7_patient_level_NLT_trajectories.tsv
#
# Output:
#   ./SE_metastasis/Figures/Figure 3/Figure 3E/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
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
  "HRA000437",
  "M5_2_4_3_focused_NLT_SE_analysis",
  "tables",
  "HRA000437_SE5_SE7_patient_level_NLT_trajectories.tsv"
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
      "Cannot locate frozen HRA000437 patient-level trajectory table.\n",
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
  "Figure 3E"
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

OUT_WIDTH_MM <- 92
OUT_HEIGHT_MM <- 53

SE_COLORS <- c(
  SE5 = "#D89B20",
  SE7 = "#7A4EAB"
)

# -------------------------------------------------------------------------
# 2. Read frozen patient-level results
# -------------------------------------------------------------------------
dt <- fread(
  INPUT_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

required_cols <- c(
  "PatientID",
  "Component",
  "N",
  "L",
  "T",
  "L_minus_N",
  "T_minus_L"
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
  Component %in% c("SE5", "SE7") &
    is.finite(L_minus_N) &
    is.finite(T_minus_L)
]

if (nrow(plot_dt) != 8L) {
  stop(
    sprintf(
      "Expected 8 rows (4 patients x 2 SEs), found %d.",
      nrow(plot_dt)
    ),
    call. = FALSE
  )
}

if (
  uniqueN(plot_dt[Component == "SE5", PatientID]) != 4L ||
  uniqueN(plot_dt[Component == "SE7", PatientID]) != 4L
) {
  stop(
    "Expected four complete HCC patients for both SE5 and SE7.",
    call. = FALSE
  )
}

# -------------------------------------------------------------------------
# 3. Frozen-result QA
# -------------------------------------------------------------------------
se5 <- plot_dt[Component == "SE5"]
se7 <- plot_dt[Component == "SE7"]

qa_ok <- c(
  sum(se7$L_minus_N > 0) == 4L,
  sum(se7$T_minus_L > 0) == 2L,
  sum(se7$T_minus_L < 0) == 2L,
  abs(median(se7$L_minus_N) - 0.010) < 0.008,

  sum(se5$L_minus_N > 0) == 1L,
  sum(se5$L_minus_N < 0) == 3L,
  abs(median(se5$L_minus_N) - (-0.003)) < 0.008
)

if (!all(qa_ok)) {
  stop(
    paste0(
      "Figure 3E QA failed. The patient-level HRA000437 table does not ",
      "reproduce the frozen contextual-control pattern."
    ),
    call. = FALSE
  )
}

message("Figure 3E frozen-result QA passed.")

# -------------------------------------------------------------------------
# 4. Prepare plotting data
# -------------------------------------------------------------------------
plot_dt[
  ,
  Component := factor(
    Component,
    levels = c("SE5", "SE7")
  )
]

# Extract a compact patient number for direct labeling inside points.
plot_dt[
  ,
  PatientLabel := gsub(
    "[^0-9]",
    "",
    PatientID
  )
]

# Fall back to sequential labels if PatientID has no digits.
if (any(plot_dt$PatientLabel == "")) {
  patient_levels <- sort(unique(as.character(plot_dt$PatientID)))
  label_map <- setNames(
    seq_along(patient_levels),
    patient_levels
  )

  plot_dt[
    ,
    PatientLabel := as.character(
      label_map[as.character(PatientID)]
    )
  ]
}

summary_dt <- plot_dt[
  ,
  .(
    Median_L_minus_N = median(
      L_minus_N,
      na.rm = TRUE
    ),
    Median_T_minus_L = median(
      T_minus_L,
      na.rm = TRUE
    )
  ),
  by = Component
]

# Use the same symmetric axes in both facets.
lim_val <- max(
  abs(c(
    plot_dt$L_minus_N,
    plot_dt$T_minus_L
  )),
  na.rm = TRUE
)

if (!is.finite(lim_val) || lim_val <= 0) {
  lim_val <- 0.05
}

lim_val <- lim_val * 1.22

fwrite(
  plot_dt,
  file.path(
    OUT_DIR,
    "Fig3E_HRA000437_patient_transition_plotdata_v1.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    OUT_DIR,
    "Fig3E_HRA000437_transition_medians_v1.tsv"
  ),
  sep = "\t"
)

# -------------------------------------------------------------------------
# 5. Plot
# -------------------------------------------------------------------------
p <- ggplot(
  plot_dt,
  aes(
    x = L_minus_N,
    y = T_minus_L
  )
) +

  geom_hline(
    yintercept = 0,
    linetype = "22",
    linewidth = 0.34,
    color = "#8E8E8E"
  ) +

  geom_vline(
    xintercept = 0,
    linetype = "22",
    linewidth = 0.34,
    color = "#8E8E8E"
  ) +

  # Each patient is a vector from no change (origin) to the observed
  # two-transition pattern.
  geom_segment(
    aes(
      x = 0,
      y = 0,
      xend = L_minus_N,
      yend = T_minus_L,
      color = Component
    ),
    linewidth = 0.48,
    alpha = 0.32,
    show.legend = FALSE
  ) +

  geom_point(
    aes(
      fill = Component
    ),
    shape = 21,
    size = 4.0,
    stroke = 0.45,
    color = "white",
    show.legend = FALSE
  ) +

  geom_text(
    aes(
      label = PatientLabel
    ),
    family = FONT_FAMILY,
    size = 4.6 / 2.845,
    fontface = "bold",
    color = "white",
    show.legend = FALSE
  ) +

  # Median transition vector.
  geom_segment(
    data = summary_dt,
    aes(
      x = 0,
      y = 0,
      xend = Median_L_minus_N,
      yend = Median_T_minus_L,
      color = Component
    ),
    inherit.aes = FALSE,
    linewidth = 0.90,
    alpha = 0.95,
    show.legend = FALSE
  ) +

  geom_point(
    data = summary_dt,
    aes(
      x = Median_L_minus_N,
      y = Median_T_minus_L,
      color = Component
    ),
    inherit.aes = FALSE,
    shape = 23,
    size = 2.45,
    stroke = 0.58,
    fill = "white",
    show.legend = FALSE
  ) +

  facet_wrap(
    ~Component,
    nrow = 1
  ) +

  scale_color_manual(
    values = SE_COLORS
  ) +

  scale_fill_manual(
    values = SE_COLORS
  ) +

  scale_x_continuous(
    limits = c(
      -lim_val,
      lim_val
    ),
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +

  scale_y_continuous(
    limits = c(
      -lim_val,
      lim_val
    ),
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +

  coord_fixed(
    ratio = 1,
    clip = "off"
  ) +

  labs(
    x = expression(
      Delta * " composition (Leading edge - Adjacent liver)"
    ),
    y = expression(
      Delta * " composition (Primary tumor - Leading edge)"
    ),
    tag = "E"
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

    strip.background = element_blank(),

    strip.text = element_text(
      family = FONT_FAMILY,
      size = 6.5,
      face = "bold",
      margin = margin(
        b = 2
      )
    ),

    plot.tag = element_text(
      family = FONT_FAMILY,
      size = 8.6,
      face = "plain",
      hjust = 0,
      vjust = 1
    ),

    plot.tag.position = c(
      0.003,
      0.995
    ),

    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = 5.5,
      margin = margin(
        t = 3
      )
    ),

    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = 5.5,
      margin = margin(
        r = 3
      )
    ),

    axis.text = element_text(
      family = FONT_FAMILY,
      size = 5.1,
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

    panel.spacing.x = grid::unit(
      5,
      "mm"
    ),

    plot.margin = margin(
      t = 3,
      r = 3,
      b = 1,
      l = 2
    )
  )

# -------------------------------------------------------------------------
# 6. Export
# -------------------------------------------------------------------------
PDF_FILE <- file.path(
  OUT_DIR,
  "Fig3E_HRA000437_SE5_SE7_contextual_control_v1.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig3E_HRA000437_SE5_SE7_contextual_control_v1.png"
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

message("\nFigure 3E v1 completed.")
message("Input: ", INPUT_FILE)
message("PDF:   ", PDF_FILE)
message("PNG:   ", PNG_FILE)
