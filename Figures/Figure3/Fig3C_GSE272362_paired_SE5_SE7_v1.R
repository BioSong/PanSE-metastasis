#!/usr/bin/env Rscript

# Figure 3C — Paired PDAC PT-to-HM remodeling of SE5 and SE7
# Version: v2
#
# Nine paired GSE272362 patients.
#
# Display:
#   y = patient-level logit-transformed SE-only proportion
#   x = PT vs HM
#   open point = PT
#   filled point = HM
#   colored trajectory = change in the prespecified recurrent direction
#   grey trajectory = discordant direction
#
# Frozen directional result:
#   SE5: 8/9 patients decrease in HM
#   SE7: 6/9 patients increase in HM
#
# Input:
#   results/01_panCancer_LM/M5_liver_associated_common_SE/
#     M5_2_spatial/GSE272362/
#       M5_2_3_2_paired_PT_HM_SE_analysis/tables/
#         GSE272362_paired_patient_SE_changes_logit.tsv
#
# Output:
#   ./SE_metastasis/Figures/Figure 3/Figure 3C/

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
  "GSE272362",
  "M5_2_3_2_paired_PT_HM_SE_analysis",
  "tables",
  "GSE272362_paired_patient_SE_changes_logit.tsv"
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
      "Cannot locate frozen GSE272362 paired-patient table.\n",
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

OUT_WIDTH_MM <- 92
OUT_HEIGHT_MM <- 54

SE_COLORS <- c(
  SE5 = "#D89B20",
  SE7 = "#7A4EAB"
)

DISCORDANT_COLOR <- "#B8B8B8"

# -------------------------------------------------------------------------
# 2. Read frozen results
# -------------------------------------------------------------------------

dt <- fread(
  INPUT_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

required_cols <- c(
  "PatientID",
  "SE",
  "Logit_PT",
  "Logit_HM",
  "DeltaLogit_HM_minus_PT"
)

missing_cols <- setdiff(
  required_cols,
  names(dt)
)

if (length(missing_cols) > 0L) {
  stop(
    paste0(
      "Missing required columns:\n  ",
      paste(missing_cols, collapse = ", ")
    ),
    call. = FALSE
  )
}

focus <- dt[
  SE %in% c("SE5", "SE7") &
    is.finite(Logit_PT) &
    is.finite(Logit_HM) &
    is.finite(DeltaLogit_HM_minus_PT)
]

# -------------------------------------------------------------------------
# 3. Frozen-result QA
# -------------------------------------------------------------------------

qa <- focus[
  ,
  .(
    nPatients = uniqueN(PatientID),
    nGain = sum(DeltaLogit_HM_minus_PT > 0),
    nLoss = sum(DeltaLogit_HM_minus_PT < 0),
    MedianDeltaLogit = median(
      DeltaLogit_HM_minus_PT,
      na.rm = TRUE
    )
  ),
  by = SE
]

if (
  qa[SE == "SE5", nPatients] != 9L ||
  qa[SE == "SE7", nPatients] != 9L ||
  qa[SE == "SE5", nLoss] != 8L ||
  qa[SE == "SE7", nGain] != 6L
) {
  print(qa)

  stop(
    paste0(
      "Figure 3C QA failed. Expected SE5 loss in 8/9 patients ",
      "and SE7 gain in 6/9 patients."
    ),
    call. = FALSE
  )
}

message("Figure 3C frozen-result QA passed.")
print(qa)

# -------------------------------------------------------------------------
# 4. Prepare plotting data
# -------------------------------------------------------------------------

focus[
  ,
  ExpectedDirection := fifelse(
    SE == "SE5",
    DeltaLogit_HM_minus_PT < 0,
    DeltaLogit_HM_minus_PT > 0
  )
]

focus[
  ,
  TrajectoryColor := fifelse(
    ExpectedDirection,
    SE_COLORS[SE],
    DISCORDANT_COLOR
  )
]

# Long endpoints.
long <- rbindlist(
  list(
    focus[
      ,
      .(
        PatientID,
        SE,
        ExpectedDirection,
        TrajectoryColor,
        Status = "PT",
        Value = Logit_PT
      )
    ],
    focus[
      ,
      .(
        PatientID,
        SE,
        ExpectedDirection,
        TrajectoryColor,
        Status = "HM",
        Value = Logit_HM
      )
    ]
  ),
  use.names = TRUE
)

long[
  ,
  Status := factor(
    Status,
    levels = c(
      "PT",
      "HM"
    )
  )
]

long[
  ,
  SE := factor(
    SE,
    levels = c(
      "SE5",
      "SE7"
    )
  )
]

focus[
  ,
  SE := factor(
    SE,
    levels = c(
      "SE5",
      "SE7"
    )
  )
]

# Median endpoints provide a subtle cohort summary.
median_dt <- long[
  ,
  .(
    MedianValue = median(
      Value,
      na.rm = TRUE
    )
  ),
  by = .(
    SE,
    Status
  )
]

# Shared y scale across both facets.
y_range <- range(
  long$Value,
  na.rm = TRUE
)

y_pad <- diff(y_range) * 0.13

if (!is.finite(y_pad) || y_pad <= 0) {
  y_pad <- 0.25
}

y_lim <- c(
  y_range[1] - y_pad,
  y_range[2] + y_pad
)

annotation_dt <- data.table(
  SE = factor(
    c("SE5", "SE7"),
    levels = c("SE5", "SE7")
  ),
  x = 1.04,
  y = y_lim[2] - 0.04 * diff(y_lim),
  label = c(
    "8/9 decreased",
    "6/9 increased"
  ),
  color = c(
    SE_COLORS[["SE5"]],
    SE_COLORS[["SE7"]]
  )
)

# Audit output.
fwrite(
  focus,
  file.path(
    OUT_DIR,
    "Fig3C_GSE272362_paired_SE5_SE7_plotdata_v2.tsv"
  ),
  sep = "\t"
)

fwrite(
  qa,
  file.path(
    OUT_DIR,
    "Fig3C_GSE272362_paired_SE5_SE7_summary_v2.tsv"
  ),
  sep = "\t"
)

# -------------------------------------------------------------------------
# 5. Plot
# -------------------------------------------------------------------------

p <- ggplot() +

  # Patient trajectories.
  geom_segment(
    data = focus[
      ExpectedDirection == FALSE
    ],
    aes(
      x = 1,
      xend = 2,
      y = Logit_PT,
      yend = Logit_HM
    ),
    linewidth = 0.62,
    alpha = 0.72,
    lineend = "round",
    color = DISCORDANT_COLOR
  ) +

  geom_segment(
    data = focus[
      ExpectedDirection == TRUE &
        SE == "SE5"
    ],
    aes(
      x = 1,
      xend = 2,
      y = Logit_PT,
      yend = Logit_HM
    ),
    linewidth = 0.70,
    alpha = 0.82,
    lineend = "round",
    color = SE_COLORS[["SE5"]]
  ) +

  geom_segment(
    data = focus[
      ExpectedDirection == TRUE &
        SE == "SE7"
    ],
    aes(
      x = 1,
      xend = 2,
      y = Logit_PT,
      yend = Logit_HM
    ),
    linewidth = 0.70,
    alpha = 0.82,
    lineend = "round",
    color = SE_COLORS[["SE7"]]
  ) +

  # PT endpoints: open circles.
  geom_point(
    data = long[
      Status == "PT"
    ],
    aes(
      x = Status,
      y = Value
    ),
    shape = 21,
    size = 2.35,
    stroke = 0.55,
    fill = "white",
    color = "#555555"
  ) +

  # HM endpoints: filled using focal SE color.
  geom_point(
    data = long[
      Status == "HM"
    ],
    aes(
      x = Status,
      y = Value,
      fill = SE
    ),
    shape = 21,
    size = 2.35,
    stroke = 0.40,
    color = "white"
  ) +

  scale_fill_manual(
    values = SE_COLORS,
    guide = "none"
  ) +

  # Small median bars; deliberately not large summary symbols.
  geom_crossbar(
    data = median_dt[
      SE == "SE5"
    ],
    aes(
      x = Status,
      y = MedianValue,
      ymin = MedianValue,
      ymax = MedianValue
    ),
    width = 0.24,
    linewidth = 0.78,
    fatten = 0,
    color = SE_COLORS[["SE5"]],
    inherit.aes = FALSE
  ) +

  geom_crossbar(
    data = median_dt[
      SE == "SE7"
    ],
    aes(
      x = Status,
      y = MedianValue,
      ymin = MedianValue,
      ymax = MedianValue
    ),
    width = 0.24,
    linewidth = 0.78,
    fatten = 0,
    color = SE_COLORS[["SE7"]],
    inherit.aes = FALSE
  ) +

  geom_text(
    data = annotation_dt[
      SE == "SE5"
    ],
    aes(
      x = x,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    family = FONT_FAMILY,
    size = 5.0 / 2.845,
    fontface = "bold",
    hjust = 0,
    vjust = 1,
    color = SE_COLORS[["SE5"]],
    show.legend = FALSE
  ) +

  geom_text(
    data = annotation_dt[
      SE == "SE7"
    ],
    aes(
      x = x,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    family = FONT_FAMILY,
    size = 5.0 / 2.845,
    fontface = "bold",
    hjust = 0,
    vjust = 1,
    color = SE_COLORS[["SE7"]],
    show.legend = FALSE
  ) +

  facet_wrap(
    ~SE,
    nrow = 1
  ) +

  scale_x_discrete(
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
    y = "Logit-transformed SE proportion",
    tag = "C"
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
      0.004,
      0.995
    ),

    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = 5.8,
      margin = margin(
        r = 3
      )
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 5.6,
      color = "#222222",
      margin = margin(
        t = 3
      )
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 5.2,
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

    aspect.ratio = 0.88,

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
  "Fig3C_GSE272362_paired_SE5_SE7_v2.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig3C_GSE272362_paired_SE5_SE7_v2.png"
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
