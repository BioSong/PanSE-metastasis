#!/usr/bin/env Rscript

# Figure 3D — Independent CRC liver-metastasis boundary profiles
# Version: v3 (LM1 / LM2 color-coded)
#
# GSE225857 provides cross-cancer spatial support for the PDAC result.
# Only the two CRC liver-metastasis slides are shown here.
#
# x = signed Visium hex-grid distance from the author-defined T/PT boundary
#     negative: paratumor / liver side
#     positive: metastatic-tumor side
#
# y = cell-number-weighted SE-only composition
#
# Solid / dashed trajectories correspond to the two independent LM slides.
# No spot-level inferential statistics are added.
#
# Input:
#   results/01_panCancer_LM/M5_liver_associated_common_SE/
#     M5_2_spatial/GSE225857/
#       M5_2_2c_signed_boundary_gradient/tables/
#         GSE225857_SE_signed_distance_shell_summary.tsv
#
# Output:
#   ./SE_metastasis/Figures/Figure 3/Figure 3D/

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
  "GSE225857",
  "M5_2_2c_signed_boundary_gradient",
  "tables",
  "GSE225857_SE_signed_distance_shell_summary.tsv"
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
      "Cannot locate frozen GSE225857 boundary-summary table.\n",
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
  "Figure 3D"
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
OUT_HEIGHT_MM <- 55

MAX_DISTANCE_STEPS <- 8L
MIN_SHELL_SPOTS <- 20L

SAMPLE_COLORS <- c(
  LM1 = "#C66A1C",
  LM2 = "#7A4EAB"
)

SAMPLE_LINETYPES <- c(
  LM1 = "solid",
  LM2 = "22"
)

SAMPLE_SHAPES <- c(
  LM1 = 16,
  LM2 = 21
)

# -------------------------------------------------------------------------
# 2. Read frozen table
# -------------------------------------------------------------------------
dt <- fread(
  INPUT_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

required_cols <- c(
  "SampleID",
  "PatientID",
  "DiseaseStatus",
  "Representation",
  "SE",
  "DistanceSteps",
  "SignedBoundaryDistance",
  "nSpots",
  "WeightedMean"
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
  Representation == "SEonly" &
    DiseaseStatus == "LM" &
    SampleID %in% c("L1_LM", "L2_LM") &
    SE %in% c("SE5", "SE7") &
    DistanceSteps <= MAX_DISTANCE_STEPS &
    nSpots >= MIN_SHELL_SPOTS &
    is.finite(SignedBoundaryDistance) &
    is.finite(WeightedMean)
]

# -------------------------------------------------------------------------
# 3. QA
# -------------------------------------------------------------------------
if (uniqueN(plot_dt$SampleID) != 2L) {
  stop(
    "Expected two independent CRC liver-metastasis slides.",
    call. = FALSE
  )
}

if (uniqueN(plot_dt$SE) != 2L) {
  stop(
    "Expected both SE5 and SE7 in the LM boundary table.",
    call. = FALSE
  )
}

coverage_qa <- plot_dt[
  ,
  .(
    nShells = .N,
    minSignedDistance = min(
      SignedBoundaryDistance
    ),
    maxSignedDistance = max(
      SignedBoundaryDistance
    )
  ),
  by = .(
    SampleID,
    SE
  )
]

if (any(coverage_qa$nShells < 10L)) {
  print(coverage_qa)
  stop(
    "Insufficient boundary-shell coverage in at least one SampleID x SE.",
    call. = FALSE
  )
}

# Descriptive side-specific rho, used only for audit.
rho_dt <- plot_dt[
  ,
  {
    side <- ifelse(
      SignedBoundaryDistance < 0,
      "Paratumor_side",
      "Tumor_side"
    )

    tmp <- data.table(
      DistanceSteps = DistanceSteps,
      WeightedMean = WeightedMean,
      Side = side
    )

    rbindlist(
      lapply(
        unique(tmp$Side),
        function(s) {
          z <- tmp[Side == s]

          data.table(
            BoundarySide = s,
            nShells = nrow(z),
            Rho = suppressWarnings(
              cor(
                z$DistanceSteps,
                z$WeightedMean,
                method = "spearman"
              )
            )
          )
        }
      )
    )
  },
  by = .(
    SampleID,
    SE
  )
]

message("LM boundary-profile audit:")
print(rho_dt)

# SE5 should show the frozen LM pattern:
# abundance tends to rise from the boundary toward metastatic-tumor interior,
# while the paratumor-side profile tends to be relatively boundary-high.
se5_rho <- rho_dt[
  SE == "SE5"
]

if (
  nrow(se5_rho[BoundarySide == "Tumor_side"]) != 2L ||
  any(se5_rho[BoundarySide == "Tumor_side", Rho] <= 0) ||
  nrow(se5_rho[BoundarySide == "Paratumor_side"]) != 2L ||
  any(se5_rho[BoundarySide == "Paratumor_side", Rho] >= 0)
) {
  stop(
    paste0(
      "SE5 boundary-direction QA failed. ",
      "The frozen CRC LM lesion-side pattern was not reproduced."
    ),
    call. = FALSE
  )
}

# Save audit / plotting data.
fwrite(
  plot_dt,
  file.path(
    OUT_DIR,
    "Fig3D_GSE225857_LM_boundary_plotdata_v3.tsv"
  ),
  sep = "\t"
)

fwrite(
  rho_dt,
  file.path(
    OUT_DIR,
    "Fig3D_GSE225857_LM_boundary_rho_audit_v3.tsv"
  ),
  sep = "\t"
)

# -------------------------------------------------------------------------
# 4. Plot preparation
# -------------------------------------------------------------------------
plot_dt[
  ,
  SE := factor(
    SE,
    levels = c(
      "SE5",
      "SE7"
    )
  )
]

plot_dt[
  ,
  SampleID := factor(
    SampleID,
    levels = c(
      "L1_LM",
      "L2_LM"
    ),
    labels = c(
      "LM1",
      "LM2"
    )
  )
]

setorder(
  plot_dt,
  SE,
  SampleID,
  SignedBoundaryDistance
)

# Add outer horizontal padding so the terminal points at +/-8.5 are fully visible.
# The data range itself is unchanged.
x_lim <- c(
  -MAX_DISTANCE_STEPS - 1.2,
  MAX_DISTANCE_STEPS + 1.2
)

y_max <- max(
  plot_dt$WeightedMean,
  na.rm = TRUE
)

y_lim <- c(
  0,
  y_max * 1.10
)

# -------------------------------------------------------------------------
# 5. Plot
# -------------------------------------------------------------------------
p <- ggplot(
  plot_dt,
  aes(
    x = SignedBoundaryDistance,
    y = WeightedMean,
    group = SampleID,
    color = SampleID,
    linetype = SampleID,
    shape = SampleID
  )
) +

  # Subtle side shading only to orient the spatial axis.
  annotate(
    "rect",
    xmin = x_lim[1],
    xmax = 0,
    ymin = -Inf,
    ymax = Inf,
    fill = "#EAF1F8",
    alpha = 0.45
  ) +

  annotate(
    "rect",
    xmin = 0,
    xmax = x_lim[2],
    ymin = -Inf,
    ymax = Inf,
    fill = "#FBECEC",
    alpha = 0.45
  ) +

  geom_vline(
    xintercept = 0,
    linewidth = 0.38,
    linetype = "22",
    color = "#777777"
  ) +

  geom_line(
    linewidth = 0.72,
    alpha = 0.92
  ) +

  geom_point(
    aes(fill = SampleID),
    size = 1.85,
    stroke = 0.48,
    alpha = 0.98
  ) +

  facet_wrap(
    ~SE,
    nrow = 1
  ) +

  scale_color_manual(
    values = SAMPLE_COLORS,
    name = NULL
  ) +

  scale_fill_manual(
    values = c(
      LM1 = SAMPLE_COLORS[["LM1"]],
      LM2 = "white"
    ),
    guide = "none"
  ) +

  scale_linetype_manual(
    values = SAMPLE_LINETYPES,
    name = NULL
  ) +

  scale_shape_manual(
    values = SAMPLE_SHAPES,
    name = NULL
  ) +

  scale_x_continuous(
    limits = x_lim,
    breaks = c(
      -8,
      -4,
      0,
      4,
      8
    ),
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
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
    x = "Signed distance from boundary",
    y = "SE-only composition",
    tag = "D"
  ) +

  guides(
    color = guide_legend(
      order = 1,
      override.aes = list(
        shape = c(16, 21),
        linetype = c("solid", "22"),
        fill = c(SAMPLE_COLORS[["LM1"]], "white"),
        linewidth = 0.70,
        size = 2.1,
        alpha = 1
      )
    ),
    linetype = "none",
    shape = "none"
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
      size = 5.9,
      margin = margin(
        t = 3
      )
    ),

    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = 5.9,
      margin = margin(
        r = 3
      )
    ),

    axis.text = element_text(
      family = FONT_FAMILY,
      size = 5.4,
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

    legend.direction = "horizontal",

    legend.text = element_text(
      family = FONT_FAMILY,
      size = 5.2
    ),

    legend.key.width = grid::unit(
      5,
      "mm"
    ),

    panel.spacing.x = grid::unit(
      4.5,
      "mm"
    ),

    aspect.ratio = 0.78,

    plot.margin = margin(
      t = 3,
      r = 3,
      b = 1,
      l = 2
    )
  )

# Add compact side labels at the top of the two spatial halves.
p <- p +
  annotate(
    "text",
    x = -5.4,
    y = y_lim[2] * 0.985,
    label = "Paratumor / liver",
    family = FONT_FAMILY,
    size = 4.8 / 2.845,
    color = "#5C6F82",
    hjust = 0.5,
    vjust = 1
  ) +
  annotate(
    "text",
    x = 5.4,
    y = y_lim[2] * 0.985,
    label = "Metastatic tumor",
    family = FONT_FAMILY,
    size = 4.8 / 2.845,
    color = "#8A5555",
    hjust = 0.5,
    vjust = 1
  )

# -------------------------------------------------------------------------
# 6. Export
# -------------------------------------------------------------------------
PDF_FILE <- file.path(
  OUT_DIR,
  "Fig3D_CRC_LM_SE5_SE7_boundary_profiles_v3.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig3D_CRC_LM_SE5_SE7_boundary_profiles_v3.png"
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

message("\nFigure 3D v3 completed.")
message("Input: ", INPUT_FILE)
message("PDF:   ", PDF_FILE)
message("PNG:   ", PNG_FILE)
