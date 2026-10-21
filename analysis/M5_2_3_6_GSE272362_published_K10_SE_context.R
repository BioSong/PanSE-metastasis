#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.3.6 — GSE272362 published K=10 context of SE remodeling
#
# Script:
#   M5_2_3_6_GSE272362_published_K10_SE_context.R
#
# BIOLOGICAL QUESTION
#   After independently establishing the hepatic host -> metastatic-lesion axis,
#   and after validating the published K=10 CompositionCluster identities,
#   ask how Spatial EcoTyper ecotypes are organized across the author's:
#
#       CC6 (liver) -> CC8 (transition) -> CC7 (invasive border)
#
# PRIMARY FOCUS
#   SE5 + SE7
#
# BACKGROUND
#   All 9 SEs are retained as contextual background.
#
# IMPORTANT
#   - No new SE screening is performed here.
#   - No CLR / logit transform is used.
#   - Analysis uses raw SE-only composition, cell-number weighted within each
#     section x author-CC context.
#   - Biological unit = section/patient, NOT spot.
#   - Author K=10 CCs are contextual annotations, not independent validation of
#     the RCTD-derived host->lesion axis.
#
# FROZEN INPUTS
#   A) M5.2.3.4 principal-domain SE spots:
#      .../M5_2_3_4_SE_host_lesion_spatial_organization/tables/
#      GSE272362_HM_principal_axis_SE_spots.tsv.gz
#
#   B) M5.2.3.6.1 validated published K=10 labels:
#      .../M5_2_3_6_1_published_K10_identity_sanity_audit/tables/
#      GSE272362_published_K10_principal_axis_spots.tsv.gz
#
#   C) M5.2.3.4 section-level continuous-axis SE metrics:
#      .../M5_2_3_4_SE_host_lesion_spatial_organization/tables/
#      GSE272362_All9SE_section_level_spatial_metrics.tsv
#
# CORE ANALYSES
#
#   1) All-9-SE contextual background
#      Section-level, cell-number-weighted SE-only composition in CC6 / CC8 / CC7.
#
#   2) SE5 / SE7 primary contextual trajectories
#      Within each section:
#          CC6 -> CC8 -> CC7
#
#   3) Within-section contrasts
#          CC8 - CC6
#          CC7 - CC8
#          CC7 - CC6
#
#      Direction consistency is primary.
#      Paired Wilcoxon P is supportive only and is calculated only when n >= 4.
#
#   4) Link to continuous host->lesion behavior
#      Join context contrasts to M5.2.3.4 RhoSide / RhoInterface / LesionMinusHost.
#      This is a descriptive bridge, not a new score.
#
# STABILITY RULE
#   A section x CC context must contain >= 20 spots to enter formal contextual
#   summaries and paired contrasts. This matches M5.2.3.6.1.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

set.seed(20260901)

cat("\n============================================================\n")
cat("Running M5.2.3.6 — published K=10 SE context\n")
cat("============================================================\n\n")

# ==============================================================================
# 0. Paths and frozen settings
# ==============================================================================

BASE <- "./SE_metastasis"

SE_SPOT_FILE <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_4_SE_host_lesion_spatial_organization",
  "tables",
  "GSE272362_HM_principal_axis_SE_spots.tsv.gz"
)

K10_SPOT_FILE <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_6_1_published_K10_identity_sanity_audit",
  "tables",
  "GSE272362_published_K10_principal_axis_spots.tsv.gz"
)

CONTINUOUS_METRIC_FILE <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_4_SE_host_lesion_spatial_organization",
  "tables",
  "GSE272362_All9SE_section_level_spatial_metrics.tsv"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_6_published_K10_SE_context"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

CLEAN_OUTPUT_DIR <- TRUE

if (CLEAN_OUTPUT_DIR && dir.exists(OUT_DIR)) {
  unlink(OUT_DIR, recursive = TRUE, force = TRUE)
}

for (d in c(TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

for (f in c(SE_SPOT_FILE, K10_SPOT_FILE, CONTINUOUS_METRIC_FILE)) {
  if (!file.exists(f)) stop("Missing required input: ", f)
}

SE_LEVELS <- paste0("SE", 1:9)
SEONLY_COLS <- paste0("SEonly_", SE_LEVELS)
FOCUS_SE <- c("SE5", "SE7")
FOCUS_CC <- c("CC6", "CC8", "CC7")

MIN_CC_SPOTS_PER_SECTION <- 20L

# ==============================================================================
# 1. Helpers
# ==============================================================================

safe_weighted_mean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  as.numeric(weighted.mean(x[ok], w = w[ok]))
}

safe_median <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
}

q25 <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, 0.25, na.rm = TRUE, names = FALSE))
}

q75 <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, 0.75, na.rm = TRUE, names = FALSE))
}

supportive_paired_wilcox <- function(delta) {
  delta <- delta[is.finite(delta)]
  if (length(delta) < 4) return(NA_real_)
  suppressWarnings(
    wilcox.test(delta, mu = 0, exact = FALSE)$p.value
  )
}

format_n <- function(n) {
  paste0("n=", n)
}

# ==============================================================================
# 2. Read and merge frozen inputs
# ==============================================================================

message("Reading M5.2.3.4 principal-domain SE spots:")
message("  ", SE_SPOT_FILE)

se_spots <- fread(SE_SPOT_FILE, showProgress = TRUE)

message("Reading validated published K=10 principal-axis labels:")
message("  ", K10_SPOT_FILE)

k10_spots <- fread(K10_SPOT_FILE, showProgress = TRUE)

required_se <- c(
  "Barcode",
  "ImageName",
  "PatientID",
  "SET_InferredNCells",
  "SectionScaledPosition",
  "SignedHostLesionDistance",
  SEONLY_COLS
)

missing_se <- setdiff(required_se, names(se_spots))

if (length(missing_se)) {
  stop(
    "SE spot table missing columns: ",
    paste(missing_se, collapse = ", ")
  )
}

required_k10 <- c(
  "Barcode",
  "ImageName",
  "PatientID",
  "PublishedK10CC"
)

missing_k10 <- setdiff(required_k10, names(k10_spots))

if (length(missing_k10)) {
  stop(
    "K10 spot table missing columns: ",
    paste(missing_k10, collapse = ", ")
  )
}

k10_min <- unique(
  k10_spots[
    ,
    .(
      Barcode,
      ImageName,
      PatientID,
      PublishedK10CC
    )
  ]
)

dat <- merge(
  se_spots,
  k10_min,
  by = c("Barcode", "ImageName", "PatientID"),
  all = FALSE
)

merge_audit <- data.table(
  nSESpots = nrow(se_spots),
  nK10Spots = nrow(k10_spots),
  nMergedSpots = nrow(dat),
  FractionSESpotsMerged = nrow(dat) / nrow(se_spots)
)

fwrite(
  merge_audit,
  file.path(TABLE_DIR, "GSE272362_M5_2_3_6_merge_audit.tsv"),
  sep = "\t"
)

if (merge_audit$FractionSESpotsMerged < 0.95) {
  warning(
    "Only ",
    round(100 * merge_audit$FractionSESpotsMerged, 2),
    "% of SE spots matched validated K10 labels."
  )
}

dat <- dat[
  PublishedK10CC %in% FOCUS_CC
]

if (!nrow(dat)) {
  stop("No CC6/CC8/CC7 spots remained after merge.")
}

# ==============================================================================
# 3. Long-form All-9-SE spot data
# ==============================================================================

se_long <- melt(
  dat,
  id.vars = c(
    "Barcode",
    "ImageName",
    "PatientID",
    "PublishedK10CC",
    "SET_InferredNCells",
    "SectionScaledPosition",
    "SignedHostLesionDistance"
  ),
  measure.vars = SEONLY_COLS,
  variable.name = "SE",
  value.name = "SEonlyComposition"
)

se_long[
  ,
  SE := sub("^SEonly_", "", SE)
]

se_long[
  ,
  SE := factor(SE, levels = SE_LEVELS)
]

se_long[
  ,
  PublishedK10CC := factor(
    PublishedK10CC,
    levels = FOCUS_CC
  )
]

# ==============================================================================
# 4. Section x K10 context stability audit
# ==============================================================================

cc_stability <- dat[
  ,
  .(
    nSpots = .N,
    MedianScaledPosition = safe_median(SectionScaledPosition)
  ),
  by = .(
    ImageName,
    PatientID,
    PublishedK10CC
  )
]

cc_stability[
  ,
  StableContext := nSpots >= MIN_CC_SPOTS_PER_SECTION
]

fwrite(
  cc_stability,
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_context_stability.tsv"
  ),
  sep = "\t"
)

# Keep only stable section x CC contexts for formal summaries.
stable_key <- cc_stability[
  StableContext == TRUE,
  .(
    ImageName,
    PatientID,
    PublishedK10CC
  )
]

se_long_stable <- merge(
  se_long,
  stable_key,
  by = c(
    "ImageName",
    "PatientID",
    "PublishedK10CC"
  ),
  all = FALSE
)

# ==============================================================================
# 5. Section-level cell-number-weighted SE composition by CC6 / CC8 / CC7
# ==============================================================================

section_context <- se_long_stable[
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
    ),
    MedianScaledPosition = safe_median(
      SectionScaledPosition
    )
  ),
  by = .(
    ImageName,
    PatientID,
    PublishedK10CC,
    SE
  )
]

fwrite(
  section_context,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_by_published_K10_context_section.tsv"
  ),
  sep = "\t"
)

# Across-section descriptive summary.
context_summary <- section_context[
  ,
  .(
    nSections = .N,
    MedianWeightedSE = safe_median(WeightedSE),
    Q25WeightedSE = q25(WeightedSE),
    Q75WeightedSE = q75(WeightedSE),
    MedianContextPosition = safe_median(MedianScaledPosition)
  ),
  by = .(
    PublishedK10CC,
    SE
  )
]

fwrite(
  context_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_by_published_K10_context_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  section_context[
    SE %in% FOCUS_SE
  ],
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_by_published_K10_context_section.tsv"
  ),
  sep = "\t"
)

fwrite(
  context_summary[
    SE %in% FOCUS_SE
  ],
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_by_published_K10_context_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Within-section contrasts
# ==============================================================================

context_wide <- dcast(
  section_context,
  ImageName + PatientID + SE ~ PublishedK10CC,
  value.var = "WeightedSE"
)

for (cc in FOCUS_CC) {
  if (!cc %in% names(context_wide)) {
    context_wide[, (cc) := NA_real_]
  }
}

contrast_long <- rbindlist(
  list(
    context_wide[
      is.finite(CC6) & is.finite(CC8),
      .(
        ImageName,
        PatientID,
        SE,
        Contrast = "CC8_minus_CC6",
        FromCC = "CC6",
        ToCC = "CC8",
        FromValue = CC6,
        ToValue = CC8,
        Delta = CC8 - CC6
      )
    ],

    context_wide[
      is.finite(CC8) & is.finite(CC7),
      .(
        ImageName,
        PatientID,
        SE,
        Contrast = "CC7_minus_CC8",
        FromCC = "CC8",
        ToCC = "CC7",
        FromValue = CC8,
        ToValue = CC7,
        Delta = CC7 - CC8
      )
    ],

    context_wide[
      is.finite(CC6) & is.finite(CC7),
      .(
        ImageName,
        PatientID,
        SE,
        Contrast = "CC7_minus_CC6",
        FromCC = "CC6",
        ToCC = "CC7",
        FromValue = CC6,
        ToValue = CC7,
        Delta = CC7 - CC6
      )
    ]
  ),
  use.names = TRUE,
  fill = TRUE
)

contrast_long[
  ,
  Contrast := factor(
    Contrast,
    levels = c(
      "CC8_minus_CC6",
      "CC7_minus_CC8",
      "CC7_minus_CC6"
    )
  )
]

contrast_summary <- contrast_long[
  ,
  .(
    nPairedSections = .N,
    MedianDelta = safe_median(Delta),
    nPositive = sum(Delta > 0, na.rm = TRUE),
    nNegative = sum(Delta < 0, na.rm = TRUE),
    nZero = sum(Delta == 0, na.rm = TRUE),
    PositiveFraction = mean(Delta > 0, na.rm = TRUE),
    WilcoxonP_supportive = supportive_paired_wilcox(Delta)
  ),
  by = .(
    SE,
    Contrast
  )
]

fwrite(
  contrast_long,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_published_K10_within_section_contrasts.tsv"
  ),
  sep = "\t"
)

fwrite(
  contrast_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_published_K10_contrast_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  contrast_long[
    SE %in% FOCUS_SE
  ],
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_published_K10_within_section_contrasts.tsv"
  ),
  sep = "\t"
)

fwrite(
  contrast_summary[
    SE %in% FOCUS_SE
  ],
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_published_K10_contrast_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 7. Descriptive bridge to M5.2.3.4 continuous host->lesion behavior
# ==============================================================================

continuous_metric <- fread(
  CONTINUOUS_METRIC_FILE
)

required_cont <- c(
  "ImageName",
  "PatientID",
  "SE",
  "RhoSide",
  "RhoInterface",
  "LesionMinusHost"
)

missing_cont <- setdiff(required_cont, names(continuous_metric))

if (length(missing_cont)) {
  stop(
    "Continuous metric table missing columns: ",
    paste(missing_cont, collapse = ", ")
  )
}

context_continuous_bridge <- merge(
  contrast_long,
  continuous_metric[
    ,
    .(
      ImageName,
      PatientID,
      SE = as.character(SE),
      RhoSide,
      RhoInterface,
      LesionMinusHost
    )
  ],
  by = c(
    "ImageName",
    "PatientID",
    "SE"
  ),
  all.x = TRUE
)

fwrite(
  context_continuous_bridge,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_K10_context_vs_continuous_axis.tsv"
  ),
  sep = "\t"
)

fwrite(
  context_continuous_bridge[
    SE %in% FOCUS_SE
  ],
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_K10_context_vs_continuous_axis.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 8. Figures
# ==============================================================================

# ------------------------------------------------------------------------------
# 8.1 All-9-SE contextual background heatmap
# ------------------------------------------------------------------------------

heat_dt <- copy(context_summary)

heat_dt[
  ,
  PublishedK10CC := factor(
    PublishedK10CC,
    levels = FOCUS_CC
  )
]

heat_dt[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

p_heat <- ggplot(
  heat_dt,
  aes(
    x = PublishedK10CC,
    y = SE,
    fill = MedianWeightedSE
  )
) +
  geom_tile() +
  geom_text(
    aes(
      label = sprintf("%.3f", MedianWeightedSE)
    ),
    size = 3
  ) +
  scale_fill_viridis_c(
    option = "C",
    name = "Median\nSE-only\ncomposition"
  ) +
  labs(
    x = "Published K=10 context",
    y = NULL,
    title = "GSE272362 All-9-SE organization across published liver-transition-invasive contexts",
    subtitle = "Section-level cell-number-weighted SE-only composition; descriptive background."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_All9SE_by_published_K10_context_heatmap.png"
  ),
  p_heat,
  width = 7.2,
  height = 6.0,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 8.2 SE5 / SE7 patient-level contextual trajectories
# ------------------------------------------------------------------------------

focus_sec <- copy(
  section_context[
    SE %in% FOCUS_SE
  ]
)

focus_sec[
  ,
  PublishedK10CC := factor(
    PublishedK10CC,
    levels = FOCUS_CC
  )
]

focus_sec[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_focus_traj <- ggplot(
  focus_sec,
  aes(
    x = PublishedK10CC,
    y = WeightedSE,
    group = ImageName
  )
) +
  geom_line(
    alpha = 0.45,
    linewidth = 0.7
  ) +
  geom_point(
    aes(shape = PatientID),
    size = 3
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    x = "Published K=10 context\nCC6 liver -> CC8 transition -> CC7 invasive border",
    y = "Cell-number-weighted SE-only composition",
    title = "GSE272362 SE5 / SE7 across validated published K=10 contexts",
    subtitle = paste0(
      "Each line is one section/patient; each section x context requires >= ",
      MIN_CC_SPOTS_PER_SECTION,
      " spots."
    )
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_published_K10_context_trajectories.png"
  ),
  p_focus_traj,
  width = 9.5,
  height = 5.2,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 8.3 SE5 / SE7 within-section contrast plot
# ------------------------------------------------------------------------------

focus_contrast <- copy(
  contrast_long[
    SE %in% FOCUS_SE
  ]
)

focus_contrast[
  ,
  SE := factor(SE, levels = FOCUS_SE)
]

focus_contrast[
  ,
  Contrast := factor(
    Contrast,
    levels = c(
      "CC8_minus_CC6",
      "CC7_minus_CC8",
      "CC7_minus_CC6"
    ),
    labels = c(
      "CC8 - CC6",
      "CC7 - CC8",
      "CC7 - CC6"
    )
  )
]

p_contrast <- ggplot(
  focus_contrast,
  aes(
    x = Contrast,
    y = Delta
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
    ~SE,
    nrow = 1,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = "Within-section difference in SE-only composition",
    title = "GSE272362 SE5 / SE7 remodeling across published K=10 contexts",
    subtitle = "Positive values indicate gain toward transition / invasive-border context."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 25,
      hjust = 1
    )
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_published_K10_within_section_contrasts.png"
  ),
  p_contrast,
  width = 9.5,
  height = 5.2,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 8.4 All-9-SE contrast heatmap
#     Uses direct median paired difference; no new score.
# ------------------------------------------------------------------------------

contrast_heat <- copy(contrast_summary)

contrast_heat[
  ,
  SE := factor(SE, levels = SE_LEVELS)
]

contrast_heat[
  ,
  Contrast := factor(
    Contrast,
    levels = c(
      "CC8_minus_CC6",
      "CC7_minus_CC8",
      "CC7_minus_CC6"
    ),
    labels = c(
      "CC8 - CC6",
      "CC7 - CC8",
      "CC7 - CC6"
    )
  )
]

p_contrast_heat <- ggplot(
  contrast_heat,
  aes(
    x = Contrast,
    y = SE,
    fill = MedianDelta
  )
) +
  geom_tile() +
  geom_text(
    aes(
      label = paste0(
        sprintf("%+.3f", MedianDelta),
        "\n",
        format_n(nPairedSections)
      )
    ),
    size = 2.8
  ) +
  scale_fill_gradient2(
    midpoint = 0,
    name = "Median\npaired\nDelta"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE272362 All-9-SE paired remodeling across published K=10 contexts",
    subtitle = "Direct within-section differences; positive = shift toward transition / invasive-border context."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(
      angle = 25,
      hjust = 1
    )
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_All9SE_published_K10_contrast_heatmap.png"
  ),
  p_contrast_heat,
  width = 8.0,
  height = 6.3,
  dpi = 320
)

# ==============================================================================
# 9. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "GSE272362_M5_2_3_6_published_K10_SE_context_report.txt"
)

sink(report_file)

cat("GSE272362 M5.2.3.6 — PUBLISHED K=10 CONTEXT OF SE REMODELING\n")
cat("================================================================\n\n")

cat("ROLE\n")
cat(
  "Final contextual interpretation of GSE272362 after the independent host->lesion\n",
  "axis and published K=10 identities have already been validated.\n\n",
  sep = ""
)

cat("ANALYSIS FRAME\n")
cat(
  "Published context: CC6 liver -> CC8 transition -> CC7 invasive border.\n",
  "Primary SE focus: SE5 and SE7.\n",
  "All 9 SEs retained as background.\n\n",
  sep = ""
)

cat("METRIC\n")
cat(
  "Raw SE-only composition, cell-number weighted within section x author-CC.\n",
  "No CLR or logit transformation is used.\n\n",
  sep = ""
)

cat("STABILITY RULE\n")
cat(
  "A section x CC context must contain >= ",
  MIN_CC_SPOTS_PER_SECTION,
  " spots to enter formal contextual summaries and contrasts.\n\n",
  sep = ""
)

cat("MERGE AUDIT\n")
print(merge_audit)
cat("\n")

cat("CONTEXT STABILITY\n")
print(cc_stability)
cat("\n")

cat("ALL-9-SE CONTEXT SUMMARY\n")
print(context_summary)
cat("\n")

cat("SE5 / SE7 CONTEXT SUMMARY\n")
print(
  context_summary[
    SE %in% FOCUS_SE
  ]
)
cat("\n")

cat("SE5 / SE7 WITHIN-SECTION CONTRASTS\n")
print(
  contrast_long[
    SE %in% FOCUS_SE
  ]
)
cat("\n")

cat("SE5 / SE7 CONTRAST SUMMARY\n")
print(
  contrast_summary[
    SE %in% FOCUS_SE
  ]
)
cat("\n")

cat("INTERPRETATION RULE\n")
cat(
  "Direction consistency and effect size are primary. P values are supportive\n",
  "only and are not calculated when fewer than four paired sections are available.\n\n",
  sep = ""
)

cat("CONTINUOUS-AXIS BRIDGE\n")
cat(
  "The table GSE272362_SE5_SE7_K10_context_vs_continuous_axis.tsv joins these\n",
  "context contrasts to the previously frozen RhoSide / RhoInterface /\n",
  "LesionMinusHost metrics. This is descriptive and does not define a new score.\n\n",
  sep = ""
)

cat("TARGET BIOLOGICAL QUESTION\n")
cat(
  "Determine whether SE5's strong lesion-side polarization reflects progressive\n",
  "organization from CC6 liver through CC8 transition into CC7 invasive-border\n",
  "context, and whether SE7 shows the same pattern or remains heterogeneous.\n",
  sep = ""
)

sink()

message("")
message("M5.2.3.6 complete.")
message("Main report:")
message("  ", report_file)
message("")
message("Priority tables:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_by_published_K10_context_summary.tsv"
  )
)
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_published_K10_contrast_summary.tsv"
  )
)
message("")
message("Priority figures:")
message(
  "  ",
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_published_K10_context_trajectories.png"
  )
)
message(
  "  ",
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_published_K10_within_section_contrasts.png"
  )
)
