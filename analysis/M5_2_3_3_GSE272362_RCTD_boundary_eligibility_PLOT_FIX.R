#!/usr/bin/env Rscript

# M5.2.3.3 plot-only repair
# Fixes:
#   facet_wrap(scales = "free") + coord_fixed()
# incompatibility.
#
# This script reads the tables already produced by the completed 12/12 audit.
# It does NOT reload PDAC_Updated.rds and does NOT recompute boundary eligibility.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

BASE <- "./SE_metastasis"

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_3_RCTD_boundary_eligibility"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

SPOT_FILE <- file.path(
  TABLE_DIR,
  "GSE272362_HM_RCTD_boundary_spot_labels.tsv.gz"
)

SUMMARY_FILE <- file.path(
  TABLE_DIR,
  "GSE272362_HM_boundary_eligibility_summary.tsv"
)

if (!file.exists(SPOT_FILE)) stop("Missing: ", SPOT_FILE)
if (!file.exists(SUMMARY_FILE)) stop("Missing: ", SUMMARY_FILE)

spot_all <- fread(SPOT_FILE)
section_summary <- fread(SUMMARY_FILE)

# ----------------------------------------------------------------------
# 1. Host/Tumor core maps
# ----------------------------------------------------------------------

plot_dt <- copy(spot_all)

plot_dt[
  ,
  SpotClass := factor(
    SpotClass,
    levels = c("Other", "Host_core", "Tumor_core")
  )
]

p_class <- ggplot(
  plot_dt,
  aes(x = X, y = Y, color = SpotClass)
) +
  geom_point(size = 0.35, alpha = 0.9) +
  facet_wrap(
    ~ImageName,
    scales = "free",
    ncol = 4
  ) +
  scale_color_manual(
    values = c(
      Other = "grey80",
      Host_core = "#2C7FB8",
      Tumor_core = "#D95F0E"
    ),
    name = "RCTD-defined\nspot class"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE272362 hepatic metastases: independent RCTD host/lesion classification",
    subtitle = "Free per-section axes; square panels are used only for display."
  ) +
  theme_void(base_size = 8) +
  theme(
    aspect.ratio = 1,
    strip.text = element_text(size = 7),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_HM_RCTD_host_tumor_core_maps.png"
  ),
  p_class,
  width = 12.5,
  height = 9.5,
  dpi = 320
)

# ----------------------------------------------------------------------
# 2. Direct boundary-anchor maps
# ----------------------------------------------------------------------

anchor_plot_dt <- copy(spot_all)

anchor_plot_dt[
  ,
  AnchorClass := fifelse(
    BoundaryAnchorType == "Host_boundary_anchor",
    "Host_boundary_anchor",
    fifelse(
      BoundaryAnchorType == "Tumor_boundary_anchor",
      "Tumor_boundary_anchor",
      "Background"
    )
  )
]

anchor_plot_dt[
  ,
  AnchorClass := factor(
    AnchorClass,
    levels = c(
      "Background",
      "Host_boundary_anchor",
      "Tumor_boundary_anchor"
    )
  )
]

p_anchor <- ggplot(
  anchor_plot_dt,
  aes(x = X, y = Y, color = AnchorClass)
) +
  geom_point(size = 0.35, alpha = 0.9) +
  facet_wrap(
    ~ImageName,
    scales = "free",
    ncol = 4
  ) +
  scale_color_manual(
    values = c(
      Background = "grey88",
      Host_boundary_anchor = "#2C7FB8",
      Tumor_boundary_anchor = "#D95F0E"
    ),
    name = "Direct-contact\nanchor"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE272362 hepatic metastases: direct host–tumor boundary anchors",
    subtitle = "Free per-section axes; square panels are used only for display."
  ) +
  theme_void(base_size = 8) +
  theme(
    aspect.ratio = 1,
    strip.text = element_text(size = 7),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_HM_RCTD_direct_boundary_anchor_maps.png"
  ),
  p_anchor,
  width = 12.5,
  height = 9.5,
  dpi = 320
)

# ----------------------------------------------------------------------
# 3. Eligibility summary plots
# ----------------------------------------------------------------------

summary_long <- melt(
  section_summary,
  id.vars = c("ImageName", "PatientID", "BoundaryEligible"),
  measure.vars = c("FractionHostCore", "FractionTumorCore"),
  variable.name = "Metric",
  value.name = "Fraction"
)

summary_long[
  ,
  Metric := fifelse(
    Metric == "FractionHostCore",
    "Host_core",
    "Tumor_core"
  )
]

summary_long[
  ,
  ImageName := factor(
    ImageName,
    levels = section_summary$ImageName
  )
]

p_fraction <- ggplot(
  summary_long,
  aes(
    x = ImageName,
    y = Fraction,
    shape = BoundaryEligible
  )
) +
  geom_point(size = 3) +
  facet_wrap(
    ~Metric,
    nrow = 2,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = "Fraction of section spots",
    title = "GSE272362 HM host/lesion representation by section",
    subtitle = "Boundary eligibility additionally requires direct Host_core–Tumor_core spatial contacts."
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_HM_boundary_core_fraction_summary.png"
  ),
  p_fraction,
  width = 9.5,
  height = 6.5,
  dpi = 320
)

contact_dt <- copy(section_summary)

contact_dt[
  ,
  ImageName := factor(
    ImageName,
    levels = section_summary$ImageName
  )
]

min_contact_edges <- 20L

p_contact <- ggplot(
  contact_dt,
  aes(
    x = ImageName,
    y = nHostTumorContactEdges,
    shape = BoundaryEligible
  )
) +
  geom_hline(
    yintercept = min_contact_edges,
    linetype = 2
  ) +
  geom_point(size = 3) +
  labs(
    x = NULL,
    y = "Direct Host_core–Tumor_core contact edges",
    title = "GSE272362 HM direct host–lesion spatial contact",
    subtitle = "Dashed line = technical eligibility threshold of 20 direct contacts."
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1),
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_HM_boundary_contact_edge_summary.png"
  ),
  p_contact,
  width = 9.5,
  height = 5.2,
  dpi = 320
)

message("Plot-only repair complete.")
