#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.3.5 — GSE272362 canonical Spatial EcoTyper geography audit
#
# Script:
#   M5_2_3_5_GSE272362_canonical_SE_geography_audit.R
#
# ROLE
#   Interpretation / sanity-check only.
#
#   This step does NOT:
#     - redefine the RCTD host->lesion axis
#     - rescreen SEs
#     - alter M4 candidate selection
#     - create a composite spatial score
#
# CANONICAL INFORMATION USED
#   Spatial EcoTyper numbered SE1-SE9 according to their average distance
#   from the tumour margin. Therefore SE number itself is a canonical
#   stromal-to-intratumoural ordering.
#
#   Qualitative anchors used only for interpretation:
#     SE1: adjacent-stroma enriched
#     SE5: margin-enriched
#     SE7: largely restricted to tumour margin
#     SE8: generally localized to tumour core
#     SE9: most enriched in tumour core
#
# ANALYSIS
#   1) Global sanity check:
#      Spearman correlation between canonical SE rank (1..9) and the observed
#      GSE272362 host->lesion side-gradient summaries:
#
#        a) MedianRhoSide
#        b) MedianLesionMinusHost
#
#      A positive relationship indicates that SEs canonically positioned more
#      intratumourally also tend to lie more toward the metastatic-lesion side
#      in the independent RCTD-defined liver-metastasis axis.
#
#   2) SE5 / SE7 interpretation:
#      Compare their canonical margin geography with observed:
#
#        MedianRhoSide
#        MedianRhoInterface
#        MedianLesionMinusHost
#        section-level direction consistency
#
#      No formal "deviation score" is constructed.
#
# IMPORTANT
#   The canonical tumour-margin coordinate and the present hepatic
#   host<->metastatic-lesion coordinate are related but NOT identical.
#   Therefore this analysis tests broad preservation / redistribution of
#   geography, not exact replication of the original Spatial EcoTyper axis.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ==============================================================================
# 0. Paths
# ==============================================================================

BASE <- "./SE_metastasis"

IN_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_4_SE_host_lesion_spatial_organization",
  "tables"
)

ALL9_FILE <- file.path(
  IN_DIR,
  "GSE272362_All9SE_host_lesion_spatial_summary.tsv"
)

SECTION_FILE <- file.path(
  IN_DIR,
  "GSE272362_All9SE_section_level_spatial_metrics.tsv"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_5_canonical_SE_geography_audit"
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

if (!file.exists(ALL9_FILE)) {
  stop("Missing M5.2.3.4 All-9 summary: ", ALL9_FILE)
}

if (!file.exists(SECTION_FILE)) {
  stop("Missing M5.2.3.4 section metrics: ", SECTION_FILE)
}

SE_LEVELS <- paste0("SE", 1:9)
FOCUS_SE <- c("SE5", "SE7")

# ==============================================================================
# 1. Helpers
# ==============================================================================

safe_spearman_test <- function(x, y) {

  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) < 4) {
    return(
      list(
        rho = NA_real_,
        p = NA_real_,
        n = sum(ok)
      )
    )
  }

  tt <- suppressWarnings(
    cor.test(
      x[ok],
      y[ok],
      method = "spearman",
      exact = FALSE
    )
  )

  list(
    rho = unname(tt$estimate),
    p = tt$p.value,
    n = sum(ok)
  )
}

direction_label <- function(x) {
  ifelse(
    is.na(x),
    NA_character_,
    ifelse(
      x > 0,
      "Positive",
      ifelse(
        x < 0,
        "Negative",
        "Zero"
      )
    )
  )
}

# ==============================================================================
# 2. Read M5.2.3.4 results
# ==============================================================================

all9 <- fread(ALL9_FILE)
section_metrics <- fread(SECTION_FILE)

required_all9 <- c(
  "SE",
  "nSections",
  "MedianRhoSide",
  "nRhoSidePositive",
  "nRhoSideNegative",
  "MedianRhoInterface",
  "nRhoInterfaceNegative",
  "nRhoInterfacePositive",
  "MedianLesionMinusHost"
)

missing_all9 <- setdiff(
  required_all9,
  names(all9)
)

if (length(missing_all9)) {
  stop(
    "All-9 summary missing columns: ",
    paste(missing_all9, collapse = ", ")
  )
}

required_section <- c(
  "ImageName",
  "PatientID",
  "SE",
  "RhoSide",
  "RhoInterface",
  "LesionMinusHost"
)

missing_section <- setdiff(
  required_section,
  names(section_metrics)
)

if (length(missing_section)) {
  stop(
    "Section table missing columns: ",
    paste(missing_section, collapse = ", ")
  )
}

# ==============================================================================
# 3. Canonical Spatial EcoTyper geography
# ==============================================================================

canonical <- data.table(
  SE = SE_LEVELS,
  CanonicalRank = 1:9
)

# Only source-supported qualitative anchors are hard-coded.
# Intermediate SEs remain "ordered by canonical rank" rather than being forced
# into unsupported discrete compartments.
canonical[
  ,
  CanonicalAnchor := "Intermediate / ordered by average tumour-margin distance"
]

canonical[
  SE == "SE1",
  CanonicalAnchor := "Adjacent-stroma enriched"
]

canonical[
  SE == "SE5",
  CanonicalAnchor := "Margin-enriched"
]

canonical[
  SE == "SE7",
  CanonicalAnchor := "Largely restricted to tumour margin"
]

canonical[
  SE == "SE8",
  CanonicalAnchor := "Generally tumour-core localized"
]

canonical[
  SE == "SE9",
  CanonicalAnchor := "Most enriched in tumour core"
]

comparison <- merge(
  canonical,
  all9,
  by = "SE",
  all.x = TRUE,
  sort = FALSE
)

comparison[
  ,
  SEOrder := match(
    SE,
    SE_LEVELS
  )
]

setorder(
  comparison,
  SEOrder
)

comparison[
  ,
  SEOrder := NULL
]

# ==============================================================================
# 4. Global canonical-order sanity check
# ==============================================================================

test_rho_side <- safe_spearman_test(
  comparison$CanonicalRank,
  comparison$MedianRhoSide
)

test_lesion_host <- safe_spearman_test(
  comparison$CanonicalRank,
  comparison$MedianLesionMinusHost
)

global_alignment <- data.table(
  Metric = c(
    "MedianRhoSide",
    "MedianLesionMinusHost"
  ),
  SpearmanRho_CanonicalRank = c(
    test_rho_side$rho,
    test_lesion_host$rho
  ),
  P = c(
    test_rho_side$p,
    test_lesion_host$p
  ),
  nSE = c(
    test_rho_side$n,
    test_lesion_host$n
  )
)

fwrite(
  comparison,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_canonical_geography_comparison.tsv"
  ),
  sep = "\t"
)

fwrite(
  global_alignment,
  file.path(
    TABLE_DIR,
    "GSE272362_canonical_rank_global_alignment.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. SE5 / SE7 canonical-vs-observed audit
# ==============================================================================

focus_section <- section_metrics[
  SE %in% FOCUS_SE
]

focus_section_summary <- focus_section[
  ,
  .(
    nSections = .N,

    nSidePositive = sum(
      RhoSide > 0,
      na.rm = TRUE
    ),

    nSideNegative = sum(
      RhoSide < 0,
      na.rm = TRUE
    ),

    nInterfaceNegative = sum(
      RhoInterface < 0,
      na.rm = TRUE
    ),

    nInterfacePositive = sum(
      RhoInterface > 0,
      na.rm = TRUE
    ),

    nLesionMinusHostPositive = sum(
      LesionMinusHost > 0,
      na.rm = TRUE
    ),

    nLesionMinusHostNegative = sum(
      LesionMinusHost < 0,
      na.rm = TRUE
    )
  ),
  by = SE
]

focus_audit <- merge(
  comparison[
    SE %in% FOCUS_SE,
    .(
      SE,
      CanonicalRank,
      CanonicalAnchor,
      MedianRhoSide,
      MedianRhoInterface,
      MedianLesionMinusHost
    )
  ],
  focus_section_summary,
  by = "SE",
  all.x = TRUE
)

focus_audit[
  ,
  ObservedSideDirection :=
    direction_label(
      MedianRhoSide
    )
]

focus_audit[
  ,
  ObservedInterfaceDirection :=
    fifelse(
      is.na(MedianRhoInterface),
      NA_character_,
      fifelse(
        MedianRhoInterface < 0,
        "Interface-proximal tendency",
        fifelse(
          MedianRhoInterface > 0,
          "Away-from-interface tendency",
          "No directional tendency"
        )
      )
    )
]

focus_audit[
  ,
  SEOrder := match(
    SE,
    FOCUS_SE
  )
]

setorder(
  focus_audit,
  SEOrder
)

focus_audit[
  ,
  SEOrder := NULL
]

fwrite(
  focus_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_canonical_vs_observed_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Figures
# ==============================================================================

# ------------------------------------------------------------------------------
# 6.1 Canonical rank vs observed host->lesion side gradient
# ------------------------------------------------------------------------------

p_rank_side <- ggplot(
  comparison,
  aes(
    x = CanonicalRank,
    y = MedianRhoSide,
    label = SE
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(size = 3) +
  geom_text(
    nudge_y = 0.045,
    size = 3.4
  ) +
  scale_x_continuous(
    breaks = 1:9
  ) +
  labs(
    x = "Canonical Spatial EcoTyper rank\n(SE1 stromal side -> SE9 tumour-core side)",
    y = "Observed median section-level RhoSide",
    title = "GSE272362 canonical SE geography versus liver-metastasis host-to-lesion organization",
    subtitle = paste0(
      "Spearman rho = ",
      sprintf(
        "%.2f",
        test_rho_side$rho
      ),
      "; P = ",
      format.pval(
        test_rho_side$p,
        digits = 3
      )
    )
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_canonical_rank_vs_observed_RhoSide.png"
  ),
  p_rank_side,
  width = 7.5,
  height = 6.0,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 6.2 Canonical rank vs raw lesion-minus-host difference
# ------------------------------------------------------------------------------

p_rank_diff <- ggplot(
  comparison,
  aes(
    x = CanonicalRank,
    y = MedianLesionMinusHost,
    label = SE
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(size = 3) +
  geom_text(
    nudge_y = 0.004,
    size = 3.4
  ) +
  scale_x_continuous(
    breaks = 1:9
  ) +
  labs(
    x = "Canonical Spatial EcoTyper rank\n(SE1 stromal side -> SE9 tumour-core side)",
    y = "Median lesion-side minus host-side SE composition",
    title = "GSE272362 canonical geography versus observed lesion-side enrichment",
    subtitle = paste0(
      "Spearman rho = ",
      sprintf(
        "%.2f",
        test_lesion_host$rho
      ),
      "; P = ",
      format.pval(
        test_lesion_host$p,
        digits = 3
      )
    )
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_canonical_rank_vs_LesionMinusHost.png"
  ),
  p_rank_diff,
  width = 7.5,
  height = 6.0,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 6.3 SE5 / SE7 observed geography plane
#
# Canonical geography is retained in the facet subtitle/table, not encoded into
# a new score.
# ------------------------------------------------------------------------------

focus_plot <- comparison[
  SE %in% FOCUS_SE
]

focus_plot[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_focus <- ggplot(
  focus_plot,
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
  geom_point(size = 4) +
  geom_text(
    nudge_y = 0.045,
    size = 4
  ) +
  labs(
    x = "Observed side gradient\n(+ = metastatic-lesion side)",
    y = "Observed interface metric\n(- = interface-proximal)",
    title = "GSE272362 SE5 / SE7 observed geography",
    subtitle = "Both are canonically margin-associated; axes show their observed metastatic-liver spatial behavior."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_canonical_margin_vs_observed_geography.png"
  ),
  p_focus,
  width = 7.2,
  height = 5.8,
  dpi = 320
)

# ==============================================================================
# 7. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "GSE272362_M5_2_3_5_canonical_SE_geography_audit_report.txt"
)

sink(report_file)

cat("GSE272362 M5.2.3.5 — CANONICAL SE GEOGRAPHY AUDIT\n")
cat("===================================================\n\n")

cat("ROLE\n")
cat(
  "Interpretation / sanity-check only. No axis construction, candidate selection,\n",
  "or composite spatial score is performed here.\n\n",
  sep = ""
)

cat("CANONICAL BASIS\n")
cat(
  "Spatial EcoTyper numbered SE1-SE9 according to average distance from the\n",
  "tumour margin. Canonical rank therefore provides an ordered spatial reference.\n\n",
  sep = ""
)

cat("QUALITATIVE CANONICAL ANCHORS USED\n")
print(
  canonical[
    SE %in% c(
      "SE1",
      "SE5",
      "SE7",
      "SE8",
      "SE9"
    )
  ]
)
cat("\n")

cat("GLOBAL CANONICAL-ORDER ALIGNMENT\n")
print(global_alignment)
cat("\n")

cat("ALL-9-SE COMPARISON\n")
print(
  comparison[
    ,
    .(
      SE,
      CanonicalRank,
      CanonicalAnchor,
      MedianRhoSide,
      MedianRhoInterface,
      MedianLesionMinusHost
    )
  ]
)
cat("\n")

cat("SE5 / SE7 CANONICAL-VS-OBSERVED AUDIT\n")
print(focus_audit)
cat("\n")

cat("INTERPRETATION RULE\n")
cat(
  "The original tumour-margin coordinate and the current hepatic host-lesion\n",
  "coordinate are not identical. Therefore lack of exact margin reproduction\n",
  "should be interpreted as possible context-dependent spatial redistribution,\n",
  "not as failure of the independent host-lesion axis.\n\n",
  sep = ""
)

cat("NEXT DECISION\n")
cat(
  "Use these results to decide whether author-defined cc_ischia_12 / invasive-\n",
  "border information provides useful orthogonal interface evidence. It should\n",
  "not be added merely to force agreement with the canonical SE geography.\n",
  sep = ""
)

sink()

message("")
message("M5.2.3.5 complete.")
message("Main report:")
message("  ", report_file)
message("")
message("Global alignment:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_canonical_rank_global_alignment.tsv"
  )
)
message("")
message("SE5/SE7 audit:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_canonical_vs_observed_audit.tsv"
  )
)
