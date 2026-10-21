#!/usr/bin/env Rscript

# =============================================================================
# M4_final_integration_SE_fate_framework_v2.R
#
# PROJECT
#   Pan-cancer spatial ecotype rewiring during metastatic progression
#
# PURPOSE
#   Restrained final integration of M4.1-M4.3.
#
#   This version corrects one important issue in the previous integration:
#   signed median DeltaCLR mixes remodeling magnitude with remodeling direction
#   and can underestimate strongly origin-conditioned SEs whose cancer-specific
#   changes occur in opposite directions.
#
# FINAL BIOLOGICAL FRAMEWORK
#   x-axis = Spearman rho
#            preservation/reorganization of the PT cross-cancer pattern
#
#   y-axis = median absolute cancer-level DeltaCLR
#            magnitude of PT -> HM remodeling across cancer origins
#
#   Direction is NOT used as the y-axis.
#   Signed median DeltaCLR and nIncrease/nDecrease are retained in the table.
#
#   M4.1 CancerType R2 is retained as BACKGROUND CONTEXT ONLY:
#   it is exported in the integration table but is not mapped to point size,
#   color, shape, or any composite score.
#
# IMPORTANT
#   - No new score.
#   - No ranking.
#   - No cutoff.
#   - All nine SEs are displayed equally.
#   - SE6/SE7/SE8 are NOT pre-highlighted.
#   - Full-8 remains primary; Core-6 is sensitivity.
#
# OUTPUT ROOT
#   ./SE_metastasis/results/01_panCancer_LM/M4_origin_SE_organization/
#     M4_final_integration/
#
# MAIN OUTPUTS
#   M4_final_integration_allSE_v2.tsv
#   M4_final_integration_full8_core6_comparison_v2.tsv
#   plots/M4_final_integration_SE_fate_framework_v2.png/pdf
#   reports/M4_final_integration_report_v2.txt
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

M2_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M2_SE_landscape"
)

M24_DIR <- file.path(
  M2_ROOT,
  "M2_4_rewiring"
)

M4_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M4_origin_SE_organization"
)

M41_DIR <- file.path(
  M4_ROOT,
  "M4_1_origin_structure"
)

M43_DIR <- file.path(
  M4_ROOT,
  "M4_3_remodeling_pattern"
)

OUT_DIR <- file.path(
  M4_ROOT,
  "M4_final_integration"
)

PLOT_DIR <- file.path(
  OUT_DIR,
  "plots"
)

REPORT_DIR <- file.path(
  OUT_DIR,
  "reports"
)

for (d in c(
  OUT_DIR,
  PLOT_DIR,
  REPORT_DIR
)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

FULL8_CANCERS <- c(
  "CRC",
  "PDAC",
  "GC",
  "UVM",
  "LUAD",
  "TNBC",
  "PNET",
  "SINET"
)

CORE6_CANCERS <- c(
  "CRC",
  "PDAC",
  "GC",
  "UVM",
  "LUAD",
  "TNBC"
)

COHORT_LEVELS <- c(
  "Full-8",
  "Core-6"
)

FINAL_SES <- paste0(
  "SE",
  1:9
)


# -----------------------------------------------------------------------------
# 1. PACKAGES
# -----------------------------------------------------------------------------

required_pkgs <- c(
  "data.table",
  "ggplot2",
  "ggrepel"
)

missing_pkgs <- required_pkgs[
  !vapply(
    required_pkgs,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_pkgs) > 0L) {
  stop(
    "Missing required package(s): ",
    paste(
      missing_pkgs,
      collapse = ", "
    )
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})


# -----------------------------------------------------------------------------
# 2. HELPERS
# -----------------------------------------------------------------------------

msg <- function(...) {
  cat(
    paste0(...),
    "\n"
  )
}

write_tsv <- function(
  x,
  path
) {
  fwrite(
    x,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
}

safe_median <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  median(x)
}

safe_mean <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  mean(x)
}

collapse_names <- function(x) {

  x <- unique(
    x[
      !is.na(x) &
        nzchar(x)
    ]
  )

  if (length(x) == 0L) {
    return("None")
  }

  paste(
    x,
    collapse = ", "
  )
}

first_existing_col <- function(
  x,
  candidates
) {

  hit <- candidates[
    candidates %in%
      names(x)
  ]

  if (length(hit) == 0L) {
    return(NA_character_)
  }

  hit[1]
}


# -----------------------------------------------------------------------------
# 3. INPUT FILES
# -----------------------------------------------------------------------------

contrast_file <- file.path(
  M24_DIR,
  "M2_4_cancer_SE_contrasts_main.tsv"
)

m41_file <- file.path(
  M41_DIR,
  "M4_1_perSE_CancerType_R2.tsv"
)

m43_file <- file.path(
  M43_DIR,
  "M4_3_allSE_direction_context_full8_core6.tsv"
)

required_files <- c(
  contrast_file,
  m41_file,
  m43_file
)

missing_files <- required_files[
  !file.exists(
    required_files
  )
]

if (length(missing_files) > 0L) {
  stop(
    "Required input file(s) not found:\n",
    paste(
      missing_files,
      collapse = "\n"
    )
  )
}


# -----------------------------------------------------------------------------
# 4. READ FROZEN INPUTS
# -----------------------------------------------------------------------------

msg(
  "Reading frozen M2.4, M4.1 and M4.3 outputs ..."
)

contrast <- fread(
  contrast_file,
  na.strings = c(
    "NA",
    ""
  )
)

m41 <- fread(
  m41_file,
  na.strings = c(
    "NA",
    ""
  )
)

m43 <- fread(
  m43_file,
  na.strings = c(
    "NA",
    ""
  )
)


# -----------------------------------------------------------------------------
# 5. INPUT AUDIT
# -----------------------------------------------------------------------------

contrast_required <- c(
  "CancerType",
  "SE",
  "DeltaCLR_Median"
)

m43_required <- c(
  "Cohort",
  "SE",
  "nCancers",
  "nIncrease",
  "nDecrease",
  "MedianCancerDeltaCLR",
  "SpearmanRho",
  "ExactPermutationP"
)

m41_required <- c(
  "Cohort",
  "DiseaseStatus",
  "SE"
)

for (nm in contrast_required) {
  if (!nm %in% names(contrast)) {
    stop(
      "M2.4 cancer contrast table missing column: ",
      nm
    )
  }
}

for (nm in m43_required) {
  if (!nm %in% names(m43)) {
    stop(
      "M4.3 all-SE table missing column: ",
      nm
    )
  }
}

for (nm in m41_required) {
  if (!nm %in% names(m41)) {
    stop(
      "M4.1 R2 table missing column: ",
      nm
    )
  }
}

r2_col <- first_existing_col(
  m41,
  c(
    "R2",
    "R_squared",
    "Rsquared",
    "R.squared",
    "CancerType_R2",
    "R2_CancerType"
  )
)

if (is.na(r2_col)) {
  stop(
    paste0(
      "Could not identify the R2 column in M4.1 table.\n",
      "Available columns: ",
      paste(
        names(m41),
        collapse = ", "
      )
    )
  )
}


# -----------------------------------------------------------------------------
# 6. BUILD FULL-8 / CORE-6 CANCER-LEVEL EFFECT TABLE
#
# The frozen cancer-level DeltaCLR values come directly from M2.4.
# This is used only to calculate remodeling MAGNITUDE:
#
#   median |DeltaCLR|
#
# We do not recompute any PT-HM contrast.
# -----------------------------------------------------------------------------

msg(
  "Calculating median absolute cancer-level DeltaCLR ..."
)

contrast_base <- copy(
  contrast[
    CancerType %in%
      FULL8_CANCERS &
      SE %in%
        FINAL_SES
  ]
)

full8_effects <- copy(
  contrast_base
)

full8_effects[
  ,
  Cohort := "Full-8"
]

core6_effects <- copy(
  contrast_base[
    CancerType %in%
      CORE6_CANCERS
  ]
)

core6_effects[
  ,
  Cohort := "Core-6"
]

contrast_both <- rbindlist(
  list(
    full8_effects,
    core6_effects
  ),
  use.names = TRUE,
  fill = TRUE
)

contrast_both[
  ,
  Direction := fifelse(
    DeltaCLR_Median > 0,
    "Increase",
    fifelse(
      DeltaCLR_Median < 0,
      "Decrease",
      "Zero"
    )
  )
]

magnitude_summary <- contrast_both[
  ,
  .(
    MedianAbsCancerDeltaCLR =
      safe_median(
        abs(
          DeltaCLR_Median
        )
      ),

    MeanAbsCancerDeltaCLR =
      safe_mean(
        abs(
          DeltaCLR_Median
        )
      ),

    SignedMedianCancerDeltaCLR_Recalc =
      safe_median(
        DeltaCLR_Median
      ),

    nCancerIncrease_Recalc =
      sum(
        Direction == "Increase",
        na.rm = TRUE
      ),

    nCancerDecrease_Recalc =
      sum(
        Direction == "Decrease",
        na.rm = TRUE
      ),

    nCancerZero_Recalc =
      sum(
        Direction == "Zero",
        na.rm = TRUE
      ),

    IncreasingCancers_Recalc =
      collapse_names(
        CancerType[
          Direction == "Increase"
        ]
      ),

    DecreasingCancers_Recalc =
      collapse_names(
        CancerType[
          Direction == "Decrease"
        ]
      )
  ),
  by = .(
    Cohort,
    SE
  )
]


# -----------------------------------------------------------------------------
# 7. PREPARE M4.1 R2 AS BACKGROUND CONTEXT
#
# R2 is not used to position or style points in the figure.
# -----------------------------------------------------------------------------

msg(
  "Preparing M4.1 CancerType R2 context ..."
)

m41_context <- m41[
  Cohort %in%
    COHORT_LEVELS &
    DiseaseStatus %in%
      c(
        "PT",
        "HM"
      ) &
    SE %in%
      FINAL_SES,
  .(
    Cohort,
    DiseaseStatus,
    SE,
    R2 = get(
      r2_col
    )
  )
]

if (
  anyDuplicated(
    m41_context[
      ,
      .(
        Cohort,
        DiseaseStatus,
        SE
      )
    ]
  )
) {
  stop(
    "Duplicated Cohort x DiseaseStatus x SE rows detected in M4.1 R2 table."
  )
}

m41_wide <- dcast(
  m41_context,
  Cohort + SE ~ DiseaseStatus,
  value.var = "R2"
)

if (!"PT" %in% names(m41_wide)) {
  m41_wide[, PT := NA_real_]
}

if (!"HM" %in% names(m41_wide)) {
  m41_wide[, HM := NA_real_]
}

setnames(
  m41_wide,
  old = c(
    "PT",
    "HM"
  ),
  new = c(
    "R2_PT",
    "R2_HM"
  )
)


# -----------------------------------------------------------------------------
# 8. FINAL INTEGRATION TABLE
#
# Primary plotted dimensions:
#   SpearmanRho
#   MedianAbsCancerDeltaCLR
#
# Context retained in table:
#   R2_PT / R2_HM
#   signed median DeltaCLR
#   nIncrease / nDecrease
#   exact P for rho
#
# No composite quantity is created.
# -----------------------------------------------------------------------------

msg(
  "Building final integration table ..."
)

m43_keep <- m43[
  Cohort %in%
    COHORT_LEVELS &
    SE %in%
      FINAL_SES,
  .(
    Cohort,
    SE,
    nCancers,
    nIncrease,
    nDecrease,
    nZero,
    MedianCancerDeltaCLR,
    MeanCancerDeltaCLR,
    SpearmanRho,
    ExactPermutationP,
    IncreasingCancers,
    DecreasingCancers
  )
]

integration <- merge(
  m43_keep,
  magnitude_summary,
  by = c(
    "Cohort",
    "SE"
  ),
  all.x = TRUE,
  sort = FALSE
)

integration <- merge(
  integration,
  m41_wide,
  by = c(
    "Cohort",
    "SE"
  ),
  all.x = TRUE,
  sort = FALSE
)

integration[
  ,
  CohortOrder := match(
    Cohort,
    COHORT_LEVELS
  )
]

integration[
  ,
  SEOrder := match(
    SE,
    FINAL_SES
  )
]

setorder(
  integration,
  CohortOrder,
  SEOrder
)

# Internal consistency audit only.
integration[
  ,
  SignedMedianMatchesM43 :=
    is.na(
      MedianCancerDeltaCLR
    ) |
    is.na(
      SignedMedianCancerDeltaCLR_Recalc
    ) |
    abs(
      MedianCancerDeltaCLR -
        SignedMedianCancerDeltaCLR_Recalc
    ) < 1e-10
]

integration[
  ,
  DirectionCountsMatchM43 :=
    (
      is.na(
        nIncrease
      ) |
        nIncrease ==
          nCancerIncrease_Recalc
    ) &
      (
        is.na(
          nDecrease
        ) |
          nDecrease ==
            nCancerDecrease_Recalc
      )
]

write_tsv(
  integration,
  file.path(
    OUT_DIR,
    "M4_final_integration_allSE_v2.tsv"
  )
)


# -----------------------------------------------------------------------------
# 9. FULL-8 / CORE-6 COMPARISON TABLE
#
# This is only a sensitivity comparison, not a stability score.
# -----------------------------------------------------------------------------

comparison_cols <- c(
  "SpearmanRho",
  "MedianAbsCancerDeltaCLR",
  "MedianCancerDeltaCLR",
  "nIncrease",
  "nDecrease",
  "R2_PT",
  "R2_HM"
)

comparison_long <- integration[
  ,
  c(
    "Cohort",
    "SE",
    comparison_cols
  ),
  with = FALSE
]

comparison_wide <- dcast(
  comparison_long,
  SE ~ Cohort,
  value.var = comparison_cols
)

comparison_wide[
  ,
  SEOrder := match(
    SE,
    FINAL_SES
  )
]

setorder(
  comparison_wide,
  SEOrder
)

write_tsv(
  comparison_wide,
  file.path(
    OUT_DIR,
    "M4_final_integration_full8_core6_comparison_v2.tsv"
  )
)


# -----------------------------------------------------------------------------
# 10. FINAL FIGURE
#
# All nine SEs are treated equally.
#
# x-axis:
#   rho < 0  -> stronger rank reversal / reorganization
#   rho > 0  -> greater pattern retention
#
# y-axis:
#   median |DeltaCLR| across cancer origins
#   -> remodeling magnitude irrespective of direction
#
# The figure intentionally does NOT encode:
#   - R2
#   - signed direction
#   - significance
#   - preselected "representative" status
# -----------------------------------------------------------------------------

msg(
  "Drawing revised SE fate framework ..."
)

plot_dt <- copy(
  integration
)

plot_dt[
  ,
  Cohort := factor(
    Cohort,
    levels = COHORT_LEVELS
  )
]

y_max <- max(
  plot_dt$MedianAbsCancerDeltaCLR,
  na.rm = TRUE
)

if (!is.finite(y_max)) {
  y_max <- 1
}

p <- ggplot(
  plot_dt,
  aes(
    x = SpearmanRho,
    y = MedianAbsCancerDeltaCLR
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.4,
    color = "grey35"
  ) +
  geom_point(
    size = 3.1,
    shape = 21,
    fill = "white",
    stroke = 0.9
  ) +
  ggrepel::geom_text_repel(
    aes(
      label = SE
    ),
    size = 3.25,
    box.padding = 0.30,
    point.padding = 0.20,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 20260819
  ) +
  facet_wrap(
    ~ Cohort,
    nrow = 1
  ) +
  scale_x_continuous(
    limits = c(
      -1,
      1
    ),
    breaks = seq(
      -1,
      1,
      by = 0.5
    )
  ) +
  scale_y_continuous(
    limits = c(
      0,
      y_max * 1.08
    ),
    expand = expansion(
      mult = c(
        0.02,
        0.04
      )
    )
  ) +
  labs(
    x = "PT-to-HM preservation of cross-cancer pattern (Spearman \u03c1)",
    y = expression(
      "Median cancer-level |" *
        Delta *
        "CLR|"
    ),
    title = "Integrated fate of individual spatial ecotypes during liver metastasis",
    subtitle = paste0(
      "Remodeling magnitude is separated from cross-cancer pattern retention/reorganization. ",
      "Signed \u0394CLR and CancerType R\u00b2 are retained as descriptive context only."
    )
  ) +
  theme_classic(
    base_size = 11
  ) +
  theme(
    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold",
      size = 11
    ),

    plot.title.position = "plot",

    panel.spacing = grid::unit(
      1.35,
      "lines"
    )
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_final_integration_SE_fate_framework_v2.png"
  ),
  plot = p,
  width = 10.2,
  height = 5.7,
  dpi = 320,
  bg = "white"
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_final_integration_SE_fate_framework_v2.pdf"
  ),
  plot = p,
  width = 10.2,
  height = 5.7,
  device = cairo_pdf,
  bg = "white"
)


# -----------------------------------------------------------------------------
# 11. REPORT
# -----------------------------------------------------------------------------

msg(
  "Writing revised integration report ..."
)

report_table <- integration[
  ,
  .(
    Cohort,
    SE,
    R2_PT,
    R2_HM,
    SpearmanRho,
    ExactPermutationP,
    MedianAbsCancerDeltaCLR,
    MedianCancerDeltaCLR,
    nIncrease,
    nDecrease
  )
]

report_lines <- c(

  "M4 FINAL INTEGRATION — REVISED SE FATE FRAMEWORK",
  "Project: Pan-cancer spatial ecotype rewiring during metastatic progression",

  "",

  "PURPOSE",

  paste(
    "This integration is descriptive and does not create a score, ranking,",
    "or automated SE-selection rule."
  ),

  "",

  "WHY THE FRAMEWORK WAS REVISED",

  paste(
    "Signed median cancer-level DeltaCLR combines remodeling magnitude with",
    "direction and can underestimate origin-conditioned SEs when different",
    "cancer origins change in opposite directions."
  ),

  paste(
    "The final y-axis therefore uses median absolute cancer-level DeltaCLR",
    "to represent remodeling magnitude independently of direction."
  ),

  "",

  "BIOLOGICAL DIMENSIONS",

  paste(
    "Spearman rho:",
    "preservation versus reorganization of the pre-existing PT cross-cancer pattern."
  ),

  paste(
    "Median |DeltaCLR|:",
    "magnitude of PT-to-HM remodeling across cancer origins, irrespective of direction."
  ),

  paste(
    "Signed median DeltaCLR and nIncrease/nDecrease:",
    "directional context retained in the output table."
  ),

  paste(
    "CancerType R2:",
    "background context for cancer-type-associated variation;",
    "not used as a plotted axis or screening score."
  ),

  "",

  "ALL-SE SUMMARY",

  paste(
    capture.output(
      print(
        report_table
      )
    ),
    collapse = "\n"
  ),

  "",

  "INTERPRETATION BOUNDARY",

  paste(
    "All nine SEs are shown with identical plotting aesthetics.",
    "The figure does not pre-highlight SE6, SE7, SE8, or any other SE."
  ),

  paste(
    "Any downstream prioritization should therefore be based on the biological",
    "complementarity of the observed remodeling modes rather than a composite score."
  ),

  "",

  "KEY OUTPUTS",

  file.path(
    OUT_DIR,
    "M4_final_integration_allSE_v2.tsv"
  ),

  file.path(
    OUT_DIR,
    "M4_final_integration_full8_core6_comparison_v2.tsv"
  ),

  file.path(
    PLOT_DIR,
    "M4_final_integration_SE_fate_framework_v2.png"
  )
)

writeLines(
  report_lines,
  file.path(
    REPORT_DIR,
    "M4_final_integration_report_v2.txt"
  ),
  useBytes = TRUE
)


# -----------------------------------------------------------------------------
# 12. FINISH
# -----------------------------------------------------------------------------

msg(
  "M4 final integration v2 completed."
)

msg(
  "Integration table: ",
  file.path(
    OUT_DIR,
    "M4_final_integration_allSE_v2.tsv"
  )
)

msg(
  "Full-8/Core-6 comparison: ",
  file.path(
    OUT_DIR,
    "M4_final_integration_full8_core6_comparison_v2.tsv"
  )
)

msg(
  "Figure: ",
  file.path(
    PLOT_DIR,
    "M4_final_integration_SE_fate_framework_v2.png"
  )
)

msg(
  "Report: ",
  file.path(
    REPORT_DIR,
    "M4_final_integration_report_v2.txt"
  )
)
