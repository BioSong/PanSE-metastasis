#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.3.4 — GSE272362 SE organization along the independent host->lesion axis
#
# Script:
#   M5_2_3_4_GSE272362_SE_host_lesion_spatial_organization.R
#
# INPUT
#   A) Final M5.2.3.3 independent RCTD-defined axis:
#      .../M5_2_3_3_RCTD_host_lesion_axis/tables/
#      GSE272362_HM_host_lesion_axis_usable_spots.tsv.gz
#
#   B) Spot-level Spatial EcoTyper deconvolution from M5.2.3.2:
#      .../M5_2_3_2_paired_PT_HM_SE_analysis/tables/
#      GSE272362_PT_HM_spot_SE_deconvolution.tsv.gz
#
# ANALYTIC PRINCIPLE
#   The spatial axis was defined independently from SEs.
#   This step ONLY projects independently inferred SE1-SE9 onto that axis.
#
# ANALYSIS DOMAIN
#   - 6 boundary-eligible HM sections from M5.2.3.3.
#   - If a section contains >1 mixed-anchor connected component, only the
#     largest mixed-anchor component is retained for the formal gradient
#     analysis. Small disconnected tissue islands are excluded.
#
# SPATIAL REPRESENTATION
#   Spot-level SE-only composition:
#       SE1-SE9 renormalized after excluding NonSE.
#
#   Bin/shell means are weighted by SpatialEcoTyper-inferred cell number.
#
# PRIMARY SECTION-LEVEL SPATIAL METRICS
#
#   1) Side gradient:
#      rho_side = Spearman(
#          raw SignedHostLesionDistance,
#          shell-level SE abundance
#      )
#
#      rho_side > 0 : lesion-side preference
#      rho_side < 0 : host-side preference
#
#   2) Interface / margin enrichment:
#      rho_interface = Spearman(
#          abs(raw SignedHostLesionDistance),
#          shell-level SE abundance
#      )
#
#      rho_interface < 0 :
#          abundance is relatively higher near the host-lesion interface
#
#      rho_interface > 0 :
#          abundance increases away from the interface / toward deep regions
#
#   These are direct spatial summaries, not composite scores.
#
# CROSS-SECTION VISUALIZATION
#   SectionScaledPosition from M5.2.3.3 is binned at 0.1 increments:
#      -1 = deep host side
#       0 = interface
#      +1 = deep lesion side
#
# INFERENCE
#   Biological unit = section/patient (6 independent patients).
#   One-sample Wilcoxon tests of section-level rho versus 0 are supportive only.
#   BH-FDR is reported across All-9-SE separately for side and interface metrics.
#
# FOCUS
#   All-9-SE = background.
#   SE5 / SE7 = prespecified focus from upstream M4.
#
# IMPORTANT
#   This script does NOT use published canonical SE spatial preference to
#   calculate the axis, select sections, or define effects. Canonical spatial
#   preference is interpretation after the observed spatial behavior is obtained.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

set.seed(20260831)

# ==============================================================================
# 0. Paths and settings
# ==============================================================================

BASE <- "./SE_metastasis"

AXIS_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_3_RCTD_host_lesion_axis",
  "tables"
)

AXIS_SPOT_FILE <- file.path(
  AXIS_DIR,
  "GSE272362_HM_host_lesion_axis_usable_spots.tsv.gz"
)

SE_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_2_paired_PT_HM_SE_analysis",
  "tables"
)

SE_SPOT_FILE <- file.path(
  SE_DIR,
  "GSE272362_PT_HM_spot_SE_deconvolution.tsv.gz"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_4_SE_host_lesion_spatial_organization"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

CLEAN_OUTPUT_DIR <- TRUE

if (CLEAN_OUTPUT_DIR && dir.exists(OUT_DIR)) {
  unlink(
    OUT_DIR,
    recursive = TRUE,
    force = TRUE
  )
}

for (d in c(TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

if (!file.exists(AXIS_SPOT_FILE)) {
  stop("Missing M5.2.3.3 axis file: ", AXIS_SPOT_FILE)
}

if (!file.exists(SE_SPOT_FILE)) {
  stop("Missing M5.2.3.2 SE spot file: ", SE_SPOT_FILE)
}

SE_LEVELS <- paste0("SE", 1:9)
SEONLY_COLS <- paste0("SEonly_", SE_LEVELS)
FOCUS_SE <- c("SE5", "SE7")

SCALED_BIN_WIDTH <- 0.10

# ==============================================================================
# 1. Helpers
# ==============================================================================

safe_weighted_mean <- function(x, w) {

  ok <- is.finite(x) &
    is.finite(w) &
    w > 0

  if (!any(ok)) {
    return(NA_real_)
  }

  as.numeric(
    weighted.mean(
      x[ok],
      w = w[ok]
    )
  )
}

safe_cor <- function(x, y) {

  ok <- is.finite(x) &
    is.finite(y)

  if (sum(ok) < 5) {
    return(NA_real_)
  }

  if (
    length(unique(x[ok])) < 3 ||
    length(unique(y[ok])) < 3
  ) {
    return(NA_real_)
  }

  suppressWarnings(
    as.numeric(
      cor(
        x[ok],
        y[ok],
        method = "spearman"
      )
    )
  )
}

one_sample_wilcox <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) < 4) {
    return(NA_real_)
  }

  suppressWarnings(
    wilcox.test(
      x,
      mu = 0,
      exact = FALSE
    )$p.value
  )
}

q25 <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(
    quantile(
      x,
      0.25,
      na.rm = TRUE,
      names = FALSE
    )
  )
}

q75 <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(
    quantile(
      x,
      0.75,
      na.rm = TRUE,
      names = FALSE
    )
  )
}

# ==============================================================================
# 2. Read / merge independent axis with SE deconvolution
# ==============================================================================

message("Reading axis spots:")
message("  ", AXIS_SPOT_FILE)

axis <- fread(
  AXIS_SPOT_FILE,
  showProgress = TRUE
)

message("Reading spot-level SE deconvolution:")
message("  ", SE_SPOT_FILE)

se <- fread(
  SE_SPOT_FILE,
  showProgress = TRUE
)

axis_required <- c(
  "Barcode",
  "ImageName",
  "PatientID",
  "ConnectedComponent",
  "InMixedAnchorComponent",
  "SignedHostLesionDistance",
  "SectionScaledPosition",
  "AxisUsableSpot",
  "X",
  "Y"
)

missing_axis <- setdiff(
  axis_required,
  names(axis)
)

if (length(missing_axis)) {
  stop(
    "Axis file missing: ",
    paste(
      missing_axis,
      collapse = ", "
    )
  )
}

se_required <- c(
  "Barcode",
  "ImageName",
  "PatientID",
  "SET_InferredNCells",
  SEONLY_COLS
)

missing_se <- setdiff(
  se_required,
  names(se)
)

if (length(missing_se)) {
  stop(
    "SE file missing: ",
    paste(
      missing_se,
      collapse = ", "
    )
  )
}

axis <- axis[
  AxisUsableSpot == TRUE
]

# Minimal SE columns only.
se_min <- se[
  ,
  c(
    "Barcode",
    "ImageName",
    "PatientID",
    "SET_InferredNCells",
    SEONLY_COLS
  ),
  with = FALSE
]

dat <- merge(
  axis,
  se_min,
  by = c(
    "Barcode",
    "ImageName",
    "PatientID"
  ),
  all = FALSE
)

if (!nrow(dat)) {
  stop("Axis and SpatialEcoTyper tables did not merge.")
}

# Merge audit.
merge_audit <- data.table(
  nAxisUsableSpots = nrow(axis),
  nMergedSpots = nrow(dat),
  MergeFraction = nrow(dat) / nrow(axis)
)

if (merge_audit$MergeFraction < 0.95) {
  warning(
    "Only ",
    round(
      100 * merge_audit$MergeFraction,
      2
    ),
    "% of axis spots matched SE deconvolution."
  )
}

fwrite(
  merge_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_M5_2_3_4_merge_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 3. Freeze one principal mixed-anchor component per eligible section
# ==============================================================================

component_size <- dat[
  ,
  .(
    nMergedAxisSpots = .N
  ),
  by = .(
    ImageName,
    PatientID,
    ConnectedComponent
  )
]

setorder(
  component_size,
  ImageName,
  -nMergedAxisSpots,
  ConnectedComponent
)

component_size[
  ,
  ComponentRank := seq_len(.N),
  by = ImageName
]

component_size[
  ,
  PrincipalComponent :=
    ComponentRank == 1
]

principal <- component_size[
  PrincipalComponent == TRUE,
  .(
    ImageName,
    PatientID,
    ConnectedComponent,
    nMergedAxisSpots
  )
]

setnames(
  principal,
  "ConnectedComponent",
  "PrincipalConnectedComponent"
)

dat <- merge(
  dat,
  principal,
  by = c(
    "ImageName",
    "PatientID"
  ),
  all.x = TRUE
)

dat[
  ,
  InPrincipalMixedComponent :=
    ConnectedComponent ==
    PrincipalConnectedComponent
]

analysis_spots <- dat[
  InPrincipalMixedComponent == TRUE &
    is.finite(SignedHostLesionDistance) &
    is.finite(SectionScaledPosition)
]

principal_audit <- component_size[
  ,
  .(
    ImageName,
    PatientID,
    ConnectedComponent,
    nMergedAxisSpots,
    ComponentRank,
    PrincipalComponent
  )
]

fwrite(
  principal_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_HM_principal_mixed_component_audit.tsv"
  ),
  sep = "\t"
)

fwrite(
  analysis_spots,
  file.path(
    TABLE_DIR,
    "GSE272362_HM_principal_axis_SE_spots.tsv.gz"
  ),
  sep = "\t"
)

# Expect six independent sections / patients.
cohort_audit <- analysis_spots[
  ,
  .(
    nSpots = .N,
    MinSignedDistance = min(
      SignedHostLesionDistance
    ),
    MaxSignedDistance = max(
      SignedHostLesionDistance
    ),
    MinScaledPosition = min(
      SectionScaledPosition
    ),
    MaxScaledPosition = max(
      SectionScaledPosition
    )
  ),
  by = .(
    ImageName,
    PatientID,
    PrincipalConnectedComponent
  )
]

fwrite(
  cohort_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_HM_principal_axis_cohort_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 4. Long SE table
# ==============================================================================

se_long <- melt(
  analysis_spots,
  id.vars = c(
    "Barcode",
    "ImageName",
    "PatientID",
    "ConnectedComponent",
    "SignedHostLesionDistance",
    "SectionScaledPosition",
    "X",
    "Y",
    "SET_InferredNCells"
  ),
  measure.vars = SEONLY_COLS,
  variable.name = "SE",
  value.name = "SEonlyComposition"
)

se_long[
  ,
  SE := sub(
    "^SEonly_",
    "",
    SE
  )
]

se_long[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

# ==============================================================================
# 5. PRIMARY raw graph-distance shell analysis
#
# Biological interpretation is based on section-level shell means,
# not spot-level hypothesis tests.
# ==============================================================================

raw_shell <- se_long[
  ,
  .(
    nSpots = .N,
    SumInferredNCells = sum(
      SET_InferredNCells,
      na.rm = TRUE
    ),
    WeightedSE = safe_weighted_mean(
      SEonlyComposition,
      SET_InferredNCells
    )
  ),
  by = .(
    ImageName,
    PatientID,
    SE,
    SignedHostLesionDistance
  )
]

raw_shell[
  ,
  AbsDistanceFromInterface :=
    abs(
      SignedHostLesionDistance
    )
]

# Section-level spatial metrics.
section_metrics <- raw_shell[
  ,
  .(
    nDistanceShells = .N,

    RhoSide = safe_cor(
      SignedHostLesionDistance,
      WeightedSE
    ),

    RhoInterface = safe_cor(
      AbsDistanceFromInterface,
      WeightedSE
    ),

    MeanHostSide = safe_weighted_mean(
      WeightedSE[
        SignedHostLesionDistance < 0
      ],
      SumInferredNCells[
        SignedHostLesionDistance < 0
      ]
    ),

    MeanLesionSide = safe_weighted_mean(
      WeightedSE[
        SignedHostLesionDistance > 0
      ],
      SumInferredNCells[
        SignedHostLesionDistance > 0
      ]
    )
  ),
  by = .(
    ImageName,
    PatientID,
    SE
  )
]

section_metrics[
  ,
  LesionMinusHost :=
    MeanLesionSide -
    MeanHostSide
]

fwrite(
  raw_shell,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_raw_graph_distance_shell_profiles.tsv"
  ),
  sep = "\t"
)

fwrite(
  section_metrics,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_section_level_spatial_metrics.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Across-section All-9-SE summary
# ==============================================================================

all9_summary <- section_metrics[
  ,
  .(
    nSections = .N,

    MedianRhoSide = median(
      RhoSide,
      na.rm = TRUE
    ),

    nRhoSidePositive = sum(
      RhoSide > 0,
      na.rm = TRUE
    ),

    nRhoSideNegative = sum(
      RhoSide < 0,
      na.rm = TRUE
    ),

    WilcoxonP_RhoSide =
      one_sample_wilcox(
        RhoSide
      ),

    MedianRhoInterface = median(
      RhoInterface,
      na.rm = TRUE
    ),

    nRhoInterfaceNegative = sum(
      RhoInterface < 0,
      na.rm = TRUE
    ),

    nRhoInterfacePositive = sum(
      RhoInterface > 0,
      na.rm = TRUE
    ),

    WilcoxonP_RhoInterface =
      one_sample_wilcox(
        RhoInterface
      ),

    MedianLesionMinusHost = median(
      LesionMinusHost,
      na.rm = TRUE
    )
  ),
  by = SE
]

all9_summary[
  ,
  FDR_RhoSide := p.adjust(
    WilcoxonP_RhoSide,
    method = "BH"
  )
]

all9_summary[
  ,
  FDR_RhoInterface := p.adjust(
    WilcoxonP_RhoInterface,
    method = "BH"
  )
]

all9_summary[
  ,
  SEOrder := match(
    as.character(SE),
    SE_LEVELS
  )
]

setorder(
  all9_summary,
  SEOrder
)

all9_summary[
  ,
  SEOrder := NULL
]

fwrite(
  all9_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_host_lesion_spatial_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  section_metrics[
    SE %in% FOCUS_SE
  ],
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_section_level_spatial_metrics.tsv"
  ),
  sep = "\t"
)

fwrite(
  all9_summary[
    SE %in% FOCUS_SE
  ],
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_host_lesion_spatial_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 7. Cross-section scaled-position curves
#
# This is descriptive visualization. Raw graph-distance metrics above remain
# primary.
# ==============================================================================

se_long[
  ,
  ScaledBin := round(
    SectionScaledPosition /
      SCALED_BIN_WIDTH
  ) * SCALED_BIN_WIDTH
]

se_long[
  ScaledBin < -1,
  ScaledBin := -1
]

se_long[
  ScaledBin > 1,
  ScaledBin := 1
]

scaled_bin_section <- se_long[
  ,
  .(
    nSpots = .N,
    SumInferredNCells = sum(
      SET_InferredNCells,
      na.rm = TRUE
    ),
    WeightedSE = safe_weighted_mean(
      SEonlyComposition,
      SET_InferredNCells
    )
  ),
  by = .(
    ImageName,
    PatientID,
    SE,
    ScaledBin
  )
]

scaled_bin_summary <- scaled_bin_section[
  ,
  .(
    nSections = .N,
    MedianSE = median(
      WeightedSE,
      na.rm = TRUE
    ),
    Q25 = q25(
      WeightedSE
    ),
    Q75 = q75(
      WeightedSE
    )
  ),
  by = .(
    SE,
    ScaledBin
  )
]

fwrite(
  scaled_bin_section,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_scaled_position_section_profiles.tsv"
  ),
  sep = "\t"
)

fwrite(
  scaled_bin_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_scaled_position_summary_profiles.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 8. Figures
# ==============================================================================

# ------------------------------------------------------------------------------
# 8.1 All-9-SE median trajectories across host -> interface -> lesion
# ------------------------------------------------------------------------------

plot_all9 <- copy(
  scaled_bin_summary
)

plot_all9[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

p_all9_curve <- ggplot(
  plot_all9,
  aes(
    x = ScaledBin,
    y = MedianSE
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2
  ) +
  geom_ribbon(
    aes(
      ymin = Q25,
      ymax = Q75
    ),
    alpha = 0.20
  ) +
  geom_line(
    linewidth = 0.8
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y",
    ncol = 3
  ) +
  labs(
    x = "Section-scaled host-to-lesion position (-1 host, 0 interface, +1 lesion)",
    y = "Median cell-number-weighted SE-only composition",
    title = "GSE272362 All-9-SE organization along the independent host-to-lesion axis",
    subtitle = "Curves summarize section-level bins across six boundary-eligible hepatic metastases."
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_All9SE_host_lesion_spatial_trajectories.png"
  ),
  p_all9_curve,
  width = 10.5,
  height = 9.0,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 8.2 SE5 / SE7 individual-section trajectories + cohort median
# ------------------------------------------------------------------------------

focus_section <- scaled_bin_section[
  SE %in% FOCUS_SE
]

focus_summary <- scaled_bin_summary[
  SE %in% FOCUS_SE
]

focus_section[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

focus_summary[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_focus_curve <- ggplot() +
  geom_vline(
    xintercept = 0,
    linetype = 2
  ) +
  geom_line(
    data = focus_section,
    aes(
      x = ScaledBin,
      y = WeightedSE,
      group = ImageName
    ),
    alpha = 0.35,
    linewidth = 0.55
  ) +
  geom_line(
    data = focus_summary,
    aes(
      x = ScaledBin,
      y = MedianSE
    ),
    linewidth = 1.2
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    x = "Host -> interface -> lesion position",
    y = "Cell-number-weighted SE-only composition",
    title = "GSE272362 SE5 / SE7 spatial organization",
    subtitle = "Thin lines = individual HM sections; thick line = across-section median."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_host_lesion_trajectories.png"
  ),
  p_focus_curve,
  width = 9.0,
  height = 5.0,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 8.3 All-9-SE spatial phenotype plane
#
# x: side preference
# y: interface preference
#
# y < 0 = margin/interface enrichment
# x > 0 = lesion-side preference
# ------------------------------------------------------------------------------

summary_scatter <- copy(
  all9_summary
)

p_plane <- ggplot(
  summary_scatter,
  aes(
    x = MedianRhoSide,
    y = MedianRhoInterface,
    label = SE
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_vline(
    xintercept = 0,
    linetype = 2
  ) +
  geom_point(size = 3) +
  geom_text(
    nudge_y = 0.035,
    size = 3.2
  ) +
  labs(
    x = "Median section rho: host -> lesion side gradient",
    y = "Median section rho: distance from interface",
    title = "GSE272362 All-9-SE spatial organization summary",
    subtitle = "Lower y = interface enrichment; rightward x = lesion-side preference."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_All9SE_spatial_organization_plane.png"
  ),
  p_plane,
  width = 7.0,
  height = 6.2,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 8.4 SE5 / SE7 section-level spatial metrics
# ------------------------------------------------------------------------------

focus_metrics_long <- melt(
  section_metrics[
    SE %in% FOCUS_SE,
    .(
      ImageName,
      PatientID,
      SE,
      RhoSide,
      RhoInterface
    )
  ],
  id.vars = c(
    "ImageName",
    "PatientID",
    "SE"
  ),
  measure.vars = c(
    "RhoSide",
    "RhoInterface"
  ),
  variable.name = "Metric",
  value.name = "Rho"
)

focus_metrics_long[
  ,
  Metric := fifelse(
    Metric == "RhoSide",
    "Side gradient",
    "Interface enrichment"
  )
]

focus_metrics_long[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_focus_metric <- ggplot(
  focus_metrics_long,
  aes(
    x = SE,
    y = Rho
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(
    aes(shape = PatientID),
    size = 3,
    position = position_jitter(
      width = 0.05,
      height = 0
    )
  ) +
  facet_wrap(
    ~Metric,
    nrow = 1
  ) +
  labs(
    x = NULL,
    y = "Section-level Spearman rho",
    title = "GSE272362 SE5 / SE7 section-level spatial behavior",
    subtitle = "For interface metric, rho < 0 indicates relative enrichment near the host-lesion interface."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_section_spatial_metrics.png"
  ),
  p_focus_metric,
  width = 9.0,
  height = 5.0,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 8.5 Spot-level SE5 and SE7 spatial maps in eligible principal domains
# ------------------------------------------------------------------------------

spot_focus <- melt(
  analysis_spots,
  id.vars = c(
    "Barcode",
    "ImageName",
    "PatientID",
    "X",
    "Y",
    "SectionScaledPosition"
  ),
  measure.vars = paste0(
    "SEonly_",
    FOCUS_SE
  ),
  variable.name = "SE",
  value.name = "SEonlyComposition"
)

spot_focus[
  ,
  SE := sub(
    "^SEonly_",
    "",
    SE
  )
]

spot_focus[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_focus_maps <- ggplot(
  spot_focus,
  aes(
    x = X,
    y = Y,
    color = SEonlyComposition
  )
) +
  geom_point(
    size = 0.30,
    alpha = 0.9
  ) +
  facet_grid(
    SE ~ ImageName,
    scales = "free"
  ) +
  scale_color_viridis_c(
    option = "C",
    name = "SE-only\ncomposition"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE272362 SE5 / SE7 spatial maps within the principal host-lesion domains",
    subtitle = "Spatial axis selection was independent of SE abundance."
  ) +
  theme_void(base_size = 7) +
  theme(
    strip.text = element_text(size = 6),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_spatial_maps_eligible_domains.png"
  ),
  p_focus_maps,
  width = 14.0,
  height = 5.5,
  dpi = 320
)

# ==============================================================================
# 9. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "GSE272362_M5_2_3_4_SE_host_lesion_spatial_organization_report.txt"
)

sink(report_file)

cat("GSE272362 M5.2.3.4 — SE ORGANIZATION ALONG HOST->LESION AXIS\n")
cat("================================================================\n\n")

cat("INDEPENDENCE\n")
cat(
  "The host-to-lesion axis was defined in M5.2.3.3 using only RCTD Hepatocyte\n",
  "and Tumor Epithelial signals. SEs were projected only after axis construction.\n\n",
  sep = ""
)

cat("ANALYSIS DOMAIN\n")
print(cohort_audit)
cat("\n")

cat("MERGE AUDIT\n")
print(merge_audit)
cat("\n")

cat("PRINCIPAL COMPONENT RULE\n")
cat(
  "If a section contained more than one mixed-anchor connected component, the\n",
  "largest mixed-anchor component was retained for formal gradient analysis.\n\n",
  sep = ""
)

cat("PRIMARY SPATIAL METRICS\n")
cat(
  "RhoSide = Spearman rho between raw signed graph distance and shell-level SE.\n",
  "  >0 lesion-side preference; <0 host-side preference.\n\n",
  "RhoInterface = Spearman rho between abs(raw signed graph distance) and shell-level SE.\n",
  "  <0 relative interface/margin enrichment; >0 relative deep-region enrichment.\n\n",
  sep = ""
)

cat("ALL-9-SE SUMMARY\n")
print(all9_summary)
cat("\n")

cat("SE5 / SE7 SUMMARY\n")
print(
  all9_summary[
    SE %in% FOCUS_SE
  ]
)
cat("\n")

cat("SE5 / SE7 SECTION-LEVEL METRICS\n")
print(
  section_metrics[
    SE %in% FOCUS_SE
  ]
)
cat("\n")

cat("INTERPRETATION BOUNDARY\n")
cat(
  "Published canonical spatial preferences are NOT used in any calculation.\n",
  "They should be compared only after these observed GSE272362 spatial patterns\n",
  "have been reviewed.\n\n",
  sep = ""
)

cat("NEXT\n")
cat(
  "After interpreting the observed SE5/SE7 trajectories, compare them with their\n",
  "canonical Spatial EcoTyper geography and then decide whether author cc_ischia_12\n",
  "adds useful orthogonal interface evidence.\n",
  sep = ""
)

sink()

message("")
message("M5.2.3.4 complete.")
message("Main report:")
message("  ", report_file)
message("")
message("All-9 summary:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_host_lesion_spatial_summary.tsv"
  )
)
message("")
message("SE5/SE7 trajectories:")
message(
  "  ",
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_host_lesion_trajectories.png"
  )
)
