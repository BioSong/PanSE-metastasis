#!/usr/bin/env Rscript

# Figure 3E — Cohort-level host-to-lesion spatial gradients of SE5 and SE7
# Version: v3
#
# Frozen inputs identified from the complete GSE272362 result archive:
#
#   results/01_panCancer_LM/M5_liver_associated_common_SE/M5_2_spatial/
#     GSE272362/M5_2_3_4_SE_host_lesion_spatial_organization/tables/
#       GSE272362_All9SE_scaled_position_section_profiles.tsv
#       GSE272362_All9SE_scaled_position_summary_profiles.tsv
#
# Spatial coordinate:
#   SectionScaledPosition / ScaledBin ranges from -1 to +1
#   -1 = host/liver side
#    0 = host-lesion interface
#   +1 = metastatic-lesion side
#
# Figure design:
#   thin lines = individual eligible HM sections
#   ribbon     = across-section IQR
#   thick line = across-section median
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

REL_TABLE_DIR <- file.path(
  "results",
  "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial",
  "GSE272362",
  "M5_2_3_4_SE_host_lesion_spatial_organization",
  "tables"
)

REL_SECTION <- file.path(
  REL_TABLE_DIR,
  "GSE272362_All9SE_scaled_position_section_profiles.tsv"
)

REL_SUMMARY <- file.path(
  REL_TABLE_DIR,
  "GSE272362_All9SE_scaled_position_summary_profiles.tsv"
)

PROJECT_CANDIDATES <- unique(c(
  "./SE_metastasis",
  ".",
  "/Users/kai/BaiduSyncdisk/SE_metastasis"
))

project_ok <- vapply(
  PROJECT_CANDIDATES,
  function(x) {
    file.exists(file.path(x, REL_SECTION)) &&
      file.exists(file.path(x, REL_SUMMARY))
  },
  logical(1)
)

if (!any(project_ok)) {
  stop(
    paste0(
      "Cannot locate frozen Figure 3E input tables.\n",
      "Expected:\n  ",
      REL_SECTION,
      "\n  ",
      REL_SUMMARY
    ),
    call. = FALSE
  )
}

PROJECT_DIR <- PROJECT_CANDIDATES[which(project_ok)[1]]

SECTION_FILE <- file.path(
  PROJECT_DIR,
  REL_SECTION
)

SUMMARY_FILE <- file.path(
  PROJECT_DIR,
  REL_SUMMARY
)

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

OUT_WIDTH_MM <- 96
OUT_HEIGHT_MM <- 54

SE_COLORS <- c(
  SE5 = "#D89B20",
  SE7 = "#7A4EAB"
)

HOST_BG <- "#EEF4FA"
LESION_BG <- "#FBEFEF"

# -------------------------------------------------------------------------
# 2. Read frozen tables
# -------------------------------------------------------------------------

section_dt <- fread(
  SECTION_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

summary_dt <- fread(
  SUMMARY_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

required_section <- c(
  "ImageName",
  "PatientID",
  "SE",
  "ScaledBin",
  "nSpots",
  "SumInferredNCells",
  "WeightedSE"
)

required_summary <- c(
  "SE",
  "ScaledBin",
  "nSections",
  "MedianSE",
  "Q25",
  "Q75"
)

missing_section <- setdiff(
  required_section,
  names(section_dt)
)

missing_summary <- setdiff(
  required_summary,
  names(summary_dt)
)

if (length(missing_section) > 0L) {
  stop(
    "Section-profile table missing columns: ",
    paste(missing_section, collapse = ", "),
    call. = FALSE
  )
}

if (length(missing_summary) > 0L) {
  stop(
    "Summary-profile table missing columns: ",
    paste(missing_summary, collapse = ", "),
    call. = FALSE
  )
}

# -------------------------------------------------------------------------
# 3. Restrict to prespecified SE5 / SE7
# -------------------------------------------------------------------------

sec <- section_dt[
  SE %in% c("SE5", "SE7") &
    is.finite(ScaledBin) &
    is.finite(WeightedSE)
]

sum_dt <- summary_dt[
  SE %in% c("SE5", "SE7") &
    is.finite(ScaledBin) &
    is.finite(MedianSE) &
    is.finite(Q25) &
    is.finite(Q75)
]

# -------------------------------------------------------------------------
# 4. QA
# -------------------------------------------------------------------------

expected_sections <- c(
  "IU_PDA_HM2_2",
  "IU_PDA_HM4",
  "IU_PDA_HM5",
  "IU_PDA_HM6",
  "IU_PDA_HM10",
  "IU_PDA_HM11"
)

observed_sections <- sort(
  unique(
    sec$ImageName
  )
)

if (!setequal(observed_sections, expected_sections)) {
  stop(
    paste0(
      "Unexpected eligible-section set.\nObserved:\n  ",
      paste(observed_sections, collapse = ", "),
      "\nExpected:\n  ",
      paste(expected_sections, collapse = ", ")
    ),
    call. = FALSE
  )
}

qa_sec <- sec[
  ,
  .(
    nSections = uniqueN(ImageName),
    minBin = min(ScaledBin),
    maxBin = max(ScaledBin)
  ),
  by = SE
]

qa_sum <- sum_dt[
  ,
  .(
    nBins = uniqueN(ScaledBin),
    minBin = min(ScaledBin),
    maxBin = max(ScaledBin)
  ),
  by = SE
]

if (
  any(qa_sec$nSections != 6L) ||
  any(qa_sum$nBins != 21L) ||
  any(abs(qa_sum$minBin + 1) > 1e-8) ||
  any(abs(qa_sum$maxBin - 1) > 1e-8)
) {
  print(qa_sec)
  print(qa_sum)

  stop(
    "Figure 3E QA failed.",
    call. = FALSE
  )
}

message("Figure 3E frozen-input QA passed.")
print(qa_sec)
print(qa_sum)

# -------------------------------------------------------------------------
# 5. Factor order
# -------------------------------------------------------------------------

sec[
  ,
  SE := factor(
    SE,
    levels = c("SE5", "SE7")
  )
]

sum_dt[
  ,
  SE := factor(
    SE,
    levels = c("SE5", "SE7")
  )
]

setorder(
  sec,
  SE,
  ImageName,
  ScaledBin
)

setorder(
  sum_dt,
  SE,
  ScaledBin
)

# Audit outputs.
fwrite(
  sec,
  file.path(
    OUT_DIR,
    "Fig3E_section_profiles_plotdata_v3.tsv"
  ),
  sep = "\t"
)

fwrite(
  sum_dt,
  file.path(
    OUT_DIR,
    "Fig3E_summary_profiles_plotdata_v3.tsv"
  ),
  sep = "\t"
)

# -------------------------------------------------------------------------
# 6. Plot
# -------------------------------------------------------------------------

# Compact visual key shown only in the SE7 facet.
# Neutral grey is used so the key explains geometry rather than SE identity.
legend_line_dt <- data.table(
  SE = factor(
    c("SE7", "SE7"),
    levels = c("SE5", "SE7")
  ),
  x = c(-0.91, -0.91),
  xend = c(-0.72, -0.72),
  y = c(0.071, 0.060),
  yend = c(0.071, 0.060),
  linewidth = c(0.42, 1.18),
  label = c(
    "Individual HM sections",
    "Section-equal median"
  )
)

legend_text_dt <- data.table(
  SE = factor(
    c("SE7", "SE7", "SE7"),
    levels = c("SE5", "SE7")
  ),
  x = c(-0.66, -0.66, -0.66),
  y = c(0.071, 0.060, 0.0495),
  label = c(
    "Individual HM sections",
    "Section-equal median",
    "IQR across sections"
  )
)

legend_ribbon_dt <- data.table(
  SE = factor(
    "SE7",
    levels = c("SE5", "SE7")
  ),
  xmin = -0.91,
  xmax = -0.72,
  ymin = 0.0465,
  ymax = 0.0525
)

p <- ggplot() +

  # Subtle anatomical background.
  annotate(
    "rect",
    xmin = -1.05,
    xmax = 0,
    ymin = -Inf,
    ymax = Inf,
    fill = HOST_BG,
    alpha = 0.48
  ) +

  annotate(
    "rect",
    xmin = 0,
    xmax = 1.05,
    ymin = -Inf,
    ymax = Inf,
    fill = LESION_BG,
    alpha = 0.48
  ) +

  # Interface.
  geom_vline(
    xintercept = 0,
    linewidth = 0.34,
    linetype = "22",
    color = "#808080"
  ) +

  # Individual HM sections.
  geom_line(
    data = sec,
    aes(
      x = ScaledBin,
      y = WeightedSE,
      group = ImageName,
      color = SE
    ),
    linewidth = 0.42,
    alpha = 0.24,
    show.legend = FALSE
  ) +

  # Across-section IQR.
  geom_ribbon(
    data = sum_dt,
    aes(
      x = ScaledBin,
      ymin = Q25,
      ymax = Q75,
      fill = SE
    ),
    alpha = 0.16,
    color = NA,
    show.legend = FALSE
  ) +

  # Across-section median.
  geom_line(
    data = sum_dt,
    aes(
      x = ScaledBin,
      y = MedianSE,
      color = SE
    ),
    linewidth = 1.18,
    lineend = "round",
    show.legend = FALSE
  ) +

  # In-panel visual key.
  geom_rect(
    data = legend_ribbon_dt,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    inherit.aes = FALSE,
    fill = "#777777",
    alpha = 0.18,
    color = NA
  ) +

  geom_segment(
    data = legend_line_dt[1],
    aes(
      x = x,
      xend = xend,
      y = y,
      yend = yend
    ),
    inherit.aes = FALSE,
    linewidth = 0.42,
    color = "#777777"
  ) +

  geom_segment(
    data = legend_line_dt[2],
    aes(
      x = x,
      xend = xend,
      y = y,
      yend = yend
    ),
    inherit.aes = FALSE,
    linewidth = 1.18,
    lineend = "round",
    color = "#555555"
  ) +

  geom_text(
    data = legend_text_dt,
    aes(
      x = x,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    family = FONT_FAMILY,
    size = 4.3 / 2.845,
    hjust = 0,
    vjust = 0.5,
    color = "#555555"
  ) +

  facet_wrap(
    ~SE,
    nrow = 1
  ) +

  scale_color_manual(
    values = SE_COLORS
  ) +

  scale_fill_manual(
    values = SE_COLORS
  ) +

  scale_x_continuous(
    limits = c(-1.03, 1.03),
    breaks = c(-1, 0, 1),
    labels = c(
      "Host",
      "Interface",
      "Lesion"
    ),
    expand = expansion(
      mult = c(0, 0)
    )
  ) +

  scale_y_continuous(
    limits = c(0.04, 0.25),
    breaks = c(
      0.05,
      0.10,
      0.15,
      0.20,
      0.25
    ),
    expand = expansion(
      mult = c(0, 0)
    )
  ) +

  labs(
    x = "Host-to-lesion position",
    y = "SE-only composition",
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
      0.004,
      0.995
    ),

    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = 5.6,
      margin = margin(
        t = 3
      )
    ),

    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = 5.6,
      margin = margin(
        r = 3
      )
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 5.1,
      color = "#222222"
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 5.0,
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

    aspect.ratio = 0.82,

    plot.margin = margin(
      t = 3,
      r = 3,
      b = 1,
      l = 2
    )
  )

# -------------------------------------------------------------------------
# 7. Export
# -------------------------------------------------------------------------

PDF_FILE <- file.path(
  OUT_DIR,
  "Fig3E_GSE272362_host_to_lesion_gradients_v3.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig3E_GSE272362_host_to_lesion_gradients_v3.png"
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

message("\nFigure 3E v3 completed.")
message("Section input: ", SECTION_FILE)
message("Summary input: ", SUMMARY_FILE)
message("PDF: ", PDF_FILE)
message("PNG: ", PNG_FILE)
