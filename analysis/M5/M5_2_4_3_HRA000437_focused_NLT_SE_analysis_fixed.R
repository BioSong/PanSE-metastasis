#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.4.3 — HRA000437 focused paired N/L/T contextual analysis
#
# Script:
#   M5_2_4_3_HRA000437_focused_NLT_SE_analysis.R
#
# INPUT
#   M5.2.4.2 slide-level SE-only composition:
#   ./SE_metastasis/results/01_panCancer_LM/
#     M5_liver_associated_common_SE/M5_2_spatial/HRA000437/
#     M5_2_4_2_SpatialEcoTyper_deconvolution/tables/
#     HRA000437_All9SE_SEonly_slide_level_composition.tsv
#
# BIOLOGICAL DESIGN
#   4 paired HCC patients:
#     N = Adjacent liver
#     L = Leading Edge
#     T = Primary Tumor
#
# ROLE
#   Focused contextual test of the spatial patterns observed in GSE272362.
#
#   IMPORTANT:
#   HRA000437 N/L/T is NOT assumed to be identical to
#   GSE272362 CC6/CC8/CC7.
#
#   More appropriate biological mapping:
#     N = host / adjacent liver
#     L = tumor leading edge / boundary context
#     T = deeper primary-tumor context
#
# PRESPECIFIED FOCUS
#
#   SE7:
#     Test whether SE7 is consistently acquired at the leading edge:
#       L - N > 0
#     and whether this increase is not consistently maintained/further increased
#     inside the primary tumor:
#       T - L heterogeneous / weak
#
#   SE5:
#     Test whether the GSE272362 invasive-border-associated pattern is also
#     evident at the HCC leading edge:
#       L - N > 0 ?
#     A negative / heterogeneous result is biologically informative and should
#     NOT be forced into concordance.
#
# BACKGROUND
#   All 9 SEs are retained descriptively to avoid focal-SE cherry-picking.
#
# METRICS
#   Raw slide-level, cell-number-weighted SE-only composition from M5.2.4.2.
#   No CLR, no logit, no new composite score.
#
# PRIMARY CONTRASTS
#   L - N : leading-edge acquisition
#   T - L : persistence / further change inside tumor
#   T - N : overall tumor-associated difference
#
# STATISTICS
#   Biological unit = patient (n = 4).
#   Direction consistency and paired effect size are primary.
#   Exact paired Wilcoxon P values are supportive only.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

cat("\n============================================================\n")
cat("Running M5.2.4.3 — HRA000437 focused paired N/L/T analysis\n")
cat("============================================================\n\n")

# ==============================================================================
# 0. Paths / settings
# ==============================================================================

BASE <- "./SE_metastasis"

INPUT_FILE <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "HRA000437",
  "M5_2_4_2_SpatialEcoTyper_deconvolution",
  "tables",
  "HRA000437_All9SE_SEonly_slide_level_composition.tsv"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "HRA000437",
  "M5_2_4_3_focused_NLT_SE_analysis"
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

if (!file.exists(INPUT_FILE)) {
  stop("Missing M5.2.4.2 input: ", INPUT_FILE)
}

SE_LEVELS <- paste0("SE", 1:9)
FOCUS_SE  <- c("SE5", "SE7")
REGION_LEVELS <- c("N", "L", "T")

# ==============================================================================
# 1. Helpers
# ==============================================================================

safe_median <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
}

safe_mean <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(mean(x, na.rm = TRUE))
}

q25 <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, 0.25, na.rm = TRUE, names = FALSE))
}

q75 <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, 0.75, na.rm = TRUE, names = FALSE))
}

paired_wilcox_exact <- function(delta) {
  delta <- delta[is.finite(delta)]
  if (length(delta) < 3) return(NA_real_)
  suppressWarnings(
    wilcox.test(
      delta,
      mu = 0,
      paired = FALSE,
      exact = TRUE,
      conf.int = FALSE
    )$p.value
  )
}

direction_label <- function(x) {
  ifelse(
    x > 0,
    "Increase",
    ifelse(
      x < 0,
      "Decrease",
      "NoChange"
    )
  )
}

# ==============================================================================
# 2. Read and audit input
# ==============================================================================

dat <- fread(INPUT_FILE)

required_cols <- c(
  "SampleID",
  "PatientID",
  "RegionCode",
  "Region",
  "RegionOrder",
  "Component",
  "WeightedFraction"
)

missing_cols <- setdiff(required_cols, names(dat))

if (length(missing_cols)) {
  stop(
    "Input table missing columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

dat <- dat[
  Component %in% SE_LEVELS
]

dat[
  ,
  RegionCode := factor(
    RegionCode,
    levels = REGION_LEVELS
  )
]

dat[
  ,
  Component := factor(
    Component,
    levels = SE_LEVELS
  )
]

# Verify complete paired design for each SE.
design_audit <- dat[
  ,
  .(
    nPatients = uniqueN(PatientID),
    nRegions = uniqueN(RegionCode),
    HasN = any(RegionCode == "N"),
    HasL = any(RegionCode == "L"),
    HasT = any(RegionCode == "T")
  ),
  by = Component
]

design_audit[
  ,
  CompleteNLT := (
    nPatients == 4 &
      nRegions == 3 &
      HasN &
      HasL &
      HasT
  )
]

fwrite(
  design_audit,
  file.path(
    TABLE_DIR,
    "HRA000437_All9SE_NLT_design_audit.tsv"
  ),
  sep = "\t"
)

if (!all(design_audit$CompleteNLT)) {
  stop(
    "Incomplete N/L/T paired design detected for one or more SEs."
  )
}

# ==============================================================================
# 3. Patient-level paired trajectories
# ==============================================================================

wide <- dcast(
  dat,
  PatientID + Component ~ RegionCode,
  value.var = "WeightedFraction"
)

for (x in REGION_LEVELS) {
  if (!x %in% names(wide)) {
    wide[, (x) := NA_real_]
  }
}

wide[
  ,
  `:=`(
    L_minus_N = L - N,
    T_minus_L = T - L,
    T_minus_N = T - N
  )
]

wide[
  ,
  Pattern := paste0(
    direction_label(L_minus_N),
    "_then_",
    direction_label(T_minus_L)
  )
]

fwrite(
  wide,
  file.path(
    TABLE_DIR,
    "HRA000437_All9SE_patient_level_NLT_trajectories.tsv"
  ),
  sep = "\t"
)

fwrite(
  wide[
    Component %in% FOCUS_SE
  ],
  file.path(
    TABLE_DIR,
    "HRA000437_SE5_SE7_patient_level_NLT_trajectories.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 4. Long-form paired contrasts
# ==============================================================================

contrast_long <- rbindlist(
  list(
    wide[
      ,
      .(
        PatientID,
        Component,
        Contrast = "L_minus_N",
        FromRegion = "N",
        ToRegion = "L",
        FromValue = N,
        ToValue = L,
        Delta = L_minus_N
      )
    ],
    wide[
      ,
      .(
        PatientID,
        Component,
        Contrast = "T_minus_L",
        FromRegion = "L",
        ToRegion = "T",
        FromValue = L,
        ToValue = T,
        Delta = T_minus_L
      )
    ],
    wide[
      ,
      .(
        PatientID,
        Component,
        Contrast = "T_minus_N",
        FromRegion = "N",
        ToRegion = "T",
        FromValue = N,
        ToValue = T,
        Delta = T_minus_N
      )
    ]
  ),
  use.names = TRUE
)

contrast_long[
  ,
  Contrast := factor(
    Contrast,
    levels = c(
      "L_minus_N",
      "T_minus_L",
      "T_minus_N"
    )
  )
]

fwrite(
  contrast_long,
  file.path(
    TABLE_DIR,
    "HRA000437_All9SE_paired_contrasts.tsv"
  ),
  sep = "\t"
)

fwrite(
  contrast_long[
    Component %in% FOCUS_SE
  ],
  file.path(
    TABLE_DIR,
    "HRA000437_SE5_SE7_paired_contrasts.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. Contrast summaries
# ==============================================================================

contrast_summary <- contrast_long[
  is.finite(Delta),
  .(
    nPatients = .N,
    MeanDelta = safe_mean(Delta),
    MedianDelta = safe_median(Delta),
    Q25Delta = q25(Delta),
    Q75Delta = q75(Delta),
    nIncrease = sum(Delta > 0),
    nDecrease = sum(Delta < 0),
    nNoChange = sum(Delta == 0),
    FractionIncrease = mean(Delta > 0),
    FractionDecrease = mean(Delta < 0),
    WilcoxonP_supportive = paired_wilcox_exact(Delta)
  ),
  by = .(
    Component,
    Contrast
  )
]

fwrite(
  contrast_summary,
  file.path(
    TABLE_DIR,
    "HRA000437_All9SE_paired_contrast_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  contrast_summary[
    Component %in% FOCUS_SE
  ],
  file.path(
    TABLE_DIR,
    "HRA000437_SE5_SE7_paired_contrast_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Region-level descriptive summary
# ==============================================================================

region_summary <- dat[
  ,
  .(
    nPatients = uniqueN(PatientID),
    MedianWeightedFraction = safe_median(WeightedFraction),
    MeanWeightedFraction = safe_mean(WeightedFraction),
    Q25WeightedFraction = q25(WeightedFraction),
    Q75WeightedFraction = q75(WeightedFraction)
  ),
  by = .(
    Component,
    RegionCode
  )
]

fwrite(
  region_summary,
  file.path(
    TABLE_DIR,
    "HRA000437_All9SE_region_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  region_summary[
    Component %in% FOCUS_SE
  ],
  file.path(
    TABLE_DIR,
    "HRA000437_SE5_SE7_region_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 7. Prespecified hypothesis audit for SE5 / SE7
# ==============================================================================

focus_audit <- contrast_summary[
  Component %in% FOCUS_SE
]

focus_wide <- dcast(
  focus_audit,
  Component ~ Contrast,
  value.var = c(
    "MedianDelta",
    "nIncrease",
    "nDecrease",
    "WilcoxonP_supportive"
  )
)

# Explicit, restrained interpretation flags.
# These are NOT new scores.
focus_wide[
  ,
  LeadingEdgeGainSupported :=
    (
      nIncrease_L_minus_N >= 3 &
      MedianDelta_L_minus_N > 0
    )
]

focus_wide[
  ,
  FurtherTumorIncreaseSupported :=
    (
      nIncrease_T_minus_L >= 3 &
      MedianDelta_T_minus_L > 0
    )
]

focus_wide[
  ,
  PatternInterpretation := fifelse(
    Component == "SE7" &
      LeadingEdgeGainSupported &
      !FurtherTumorIncreaseSupported,
    "Compatible_with_transition-associated_remodeling",
    fifelse(
      Component == "SE5" &
        LeadingEdgeGainSupported,
      "Leading-edge_enrichment_detected",
      fifelse(
        Component == "SE5" &
          !LeadingEdgeGainSupported,
        "No_consistent_HCC-leading-edge_enrichment",
        "Descriptive_only"
      )
    )
  )
]

fwrite(
  focus_wide,
  file.path(
    TABLE_DIR,
    "HRA000437_SE5_SE7_prespecified_hypothesis_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 8. Figures
# ==============================================================================

# ------------------------------------------------------------------------------
# 8.1 SE5 / SE7 paired N/L/T trajectories
# ------------------------------------------------------------------------------

focus_dat <- dat[
  Component %in% FOCUS_SE
]

focus_dat[
  ,
  RegionCode := factor(
    RegionCode,
    levels = REGION_LEVELS,
    labels = c(
      "Adjacent\n(N)",
      "Leading edge\n(L)",
      "Primary tumor\n(T)"
    )
  )
]

focus_dat[
  ,
  Component := factor(
    Component,
    levels = FOCUS_SE
  )
]

p_focus_traj <- ggplot(
  focus_dat,
  aes(
    x = RegionCode,
    y = WeightedFraction,
    group = PatientID
  )
) +
  geom_line(
    linewidth = 0.8,
    alpha = 0.55
  ) +
  geom_point(
    aes(shape = PatientID),
    size = 3.2
  ) +
  facet_wrap(
    ~Component,
    nrow = 1,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = "Cell-number-weighted SE-only composition",
    title = "HRA000437 paired SE5 / SE7 organization across adjacent liver, leading edge and tumor",
    subtitle = "Each line is one HCC patient; n=4 complete N/L/T triplets."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "HRA000437_SE5_SE7_paired_NLT_trajectories.png"
  ),
  p_focus_traj,
  width = 9.5,
  height = 5.3,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 8.2 SE5 / SE7 paired contrasts
# ------------------------------------------------------------------------------

focus_contrast <- contrast_long[
  Component %in% FOCUS_SE
]

focus_contrast[
  ,
  Contrast := factor(
    Contrast,
    levels = c(
      "L_minus_N",
      "T_minus_L",
      "T_minus_N"
    ),
    labels = c(
      "L - N\nedge acquisition",
      "T - L\ninside-tumor change",
      "T - N\noverall difference"
    )
  )
]

focus_contrast[
  ,
  Component := factor(
    Component,
    levels = FOCUS_SE
  )
]

p_focus_contrast <- ggplot(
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
    size = 3.2,
    position = position_jitter(
      width = 0.04,
      height = 0
    )
  ) +
  facet_wrap(
    ~Component,
    nrow = 1,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = "Within-patient difference in SE-only composition",
    title = "HRA000437 focused paired contrasts for SE5 / SE7",
    subtitle = "Primary question: whether leading-edge acquisition (L - N) recapitulates GSE272362 spatial behavior."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "HRA000437_SE5_SE7_paired_contrasts.png"
  ),
  p_focus_contrast,
  width = 10.0,
  height = 5.3,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 8.3 All-9-SE paired contrast heatmap
# ------------------------------------------------------------------------------

heat <- copy(contrast_summary)

heat[
  ,
  Component := factor(
    Component,
    levels = SE_LEVELS
  )
]

heat[
  ,
  Contrast := factor(
    Contrast,
    levels = c(
      "L_minus_N",
      "T_minus_L",
      "T_minus_N"
    ),
    labels = c(
      "L - N",
      "T - L",
      "T - N"
    )
  )
]

p_heat <- ggplot(
  heat,
  aes(
    x = Contrast,
    y = Component,
    fill = MedianDelta
  )
) +
  geom_tile() +
  geom_text(
    aes(
      label = paste0(
        sprintf("%+.3f", MedianDelta),
        "\n",
        nIncrease,
        "/",
        nPatients,
        " ↑"
      )
    ),
    size = 2.7
  ) +
  scale_fill_gradient2(
    midpoint = 0,
    name = "Median\npaired\nDelta"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "HRA000437 All-9-SE paired regional remodeling",
    subtitle = "Direct patient-level differences; All-9 background for the prespecified SE5/SE7 analysis."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "HRA000437_All9SE_paired_contrast_heatmap.png"
  ),
  p_heat,
  width = 7.8,
  height = 6.4,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 8.4 All-9-SE N/L/T landscape
# ------------------------------------------------------------------------------

region_plot <- copy(region_summary)

region_plot[
  ,
  Component := factor(
    Component,
    levels = SE_LEVELS
  )
]

region_plot[
  ,
  RegionCode := factor(
    RegionCode,
    levels = REGION_LEVELS
  )
]

p_landscape <- ggplot(
  region_plot,
  aes(
    x = RegionCode,
    y = Component,
    fill = MedianWeightedFraction
  )
) +
  geom_tile() +
  geom_text(
    aes(
      label = sprintf(
        "%.3f",
        MedianWeightedFraction
      )
    ),
    size = 2.8
  ) +
  scale_fill_viridis_c(
    option = "C",
    name = "Median\nSE-only\ncomposition"
  ) +
  labs(
    x = "Region\nN = adjacent liver; L = leading edge; T = primary tumor",
    y = NULL,
    title = "HRA000437 All-9-SE regional context",
    subtitle = "Median of four paired patients; descriptive background."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "HRA000437_All9SE_NLT_landscape.png"
  ),
  p_landscape,
  width = 7.0,
  height = 6.2,
  dpi = 320
)

# ==============================================================================
# 9. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "HRA000437_M5_2_4_3_focused_NLT_SE_analysis_report.txt"
)

sink(report_file)

cat("HRA000437 M5.2.4.3 — FOCUSED PAIRED N/L/T ANALYSIS\n")
cat("====================================================\n\n")

cat("ANALYSIS ROLE\n")
cat(
  "Focused contextual test of spatial patterns observed in GSE272362.\n",
  "N/L/T are not treated as direct equivalents of CC6/CC8/CC7.\n\n",
  sep = ""
)

cat("BIOLOGICAL MAPPING\n")
cat(
  "N = Adjacent liver / host context\n",
  "L = Leading Edge / tumor-boundary context\n",
  "T = Primary Tumor / deeper tumor context\n\n",
  sep = ""
)

cat("METRIC\n")
cat(
  "Raw cell-number-weighted SE-only composition from M5.2.4.2.\n",
  "No CLR, no logit, no composite score.\n\n",
  sep = ""
)

cat("PRIMARY CONTRASTS\n")
cat(
  "L - N : leading-edge acquisition\n",
  "T - L : persistence / further change inside tumor\n",
  "T - N : overall tumor-associated difference\n\n",
  sep = ""
)

cat("ALL-9-SE CONTRAST SUMMARY\n")
print(contrast_summary)
cat("\n")

cat("SE5 / SE7 CONTRAST SUMMARY\n")
print(
  contrast_summary[
    Component %in% FOCUS_SE
  ]
)
cat("\n")

cat("SE5 / SE7 PATIENT-LEVEL TRAJECTORIES\n")
print(
  wide[
    Component %in% FOCUS_SE
  ]
)
cat("\n")

cat("PRESPECIFIED HYPOTHESIS AUDIT\n")
print(focus_wide)
cat("\n")

cat("INTERPRETATION BOUNDARY\n")
cat(
  "Direction consistency and paired effect size are primary because n=4.\n",
  "Exact Wilcoxon P values are supportive only.\n",
  "A heterogeneous or negative SE5 result is retained as a biologically\n",
  "informative distinction between primary-HCC boundary ecology and the\n",
  "metastatic-liver spatial pattern observed in GSE272362.\n",
  "SE7 is considered compatible with transition-associated remodeling only if\n",
  "leading-edge gain is reproducible while T-L does not show consistent further\n",
  "increase.\n",
  sep = ""
)

sink()

message("")
message("M5.2.4.3 complete.")
message("Priority outputs:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "HRA000437_SE5_SE7_paired_contrast_summary.tsv"
  )
)
message(
  "  ",
  file.path(
    TABLE_DIR,
    "HRA000437_SE5_SE7_prespecified_hypothesis_audit.tsv"
  )
)
message(
  "  ",
  file.path(
    PLOT_DIR,
    "HRA000437_SE5_SE7_paired_NLT_trajectories.png"
  )
)
message(
  "  ",
  file.path(
    PLOT_DIR,
    "HRA000437_SE5_SE7_paired_contrasts.png"
  )
)
message(
  "  ",
  file.path(
    PLOT_DIR,
    "HRA000437_All9SE_paired_contrast_heatmap.png"
  )
)
