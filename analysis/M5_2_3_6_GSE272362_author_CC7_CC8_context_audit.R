#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.3.6 — GSE272362 author-defined invasive-border ecotype audit
#
# Script:
#   M5_2_3_6_GSE272362_author_CC7_CC8_context_audit.R
#
# ROLE
#   Contextual / author-annotation audit after the independent RCTD host->lesion
#   axis and Spatial EcoTyper spatial behavior have already been established.
#
#   This step does NOT:
#     - redefine the host->lesion axis
#     - rescreen SEs
#     - use author CC labels to select sections
#     - alter M4/M5 candidate prioritization
#
# AUTHOR CONTEXT FROM THE GSE272362 PAPER
#   Published interpretation:
#     CC6 = healthy-liver / liver-side ecotype
#     CC8 = liver-specific abnormal transitional zone
#           separating healthy liver (CC6) from invasive border (CC7)
#     CC7 = metastatic-enriched immunogenic invasive-border ecotype
#
#   Therefore the biologically expected spatial continuum is:
#
#       CC6  ->  CC8  ->  CC7
#       host     transition   invasive lesion border
#
# ANALYSIS QUESTIONS
#
#   1) Does the author's CC6/CC8/CC7 continuum align with the independently
#      defined RCTD host->lesion coordinate in the six eligible HM sections?
#
#   2) Is SE5, which showed strong lesion-side polarization but no universal
#      interface enrichment, preferentially represented in author-defined CC7
#      relative to CC8 / CC6?
#
#   3) Does SE7 show the same pattern, or remain heterogeneous?
#
# IMPORTANT DEPENDENCE NOTE
#   The author CompositionClusters were themselves derived from RCTD cell-type
#   compositions. They are therefore NOT a fully independent validation of the
#   RCTD host->lesion axis.
#
#   They are used here as an AUTHOR-DEFINED CONTEXTUAL ANNOTATION that can help
#   biologically interpret where SE5/SE7 lie relative to the published invasive
#   border / transition ecology.
#
# INPUT
#   A) Original standardized object:
#      ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/
#      GSE272362/PDAC_Updated.rds
#
#   B) Final M5.2.3.4 principal-domain spot table:
#      .../M5_2_3_4_SE_host_lesion_spatial_organization/tables/
#      GSE272362_HM_principal_axis_SE_spots.tsv.gz
#
# OUTPUT
#   - author CC field audit
#   - per-section CC geography
#   - CC6/CC8/CC7 continuum audit
#   - SE5/SE7 abundance within CC6/CC8/CC7
#   - contextual maps and summary plots
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(ggplot2)
})

set.seed(20260831)

# ==============================================================================
# 0. Paths
# ==============================================================================

BASE <- "./SE_metastasis"

OBJECT_FILE <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362",
  "PDAC_Updated.rds"
)

SPOT_FILE <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_4_SE_host_lesion_spatial_organization",
  "tables",
  "GSE272362_HM_principal_axis_SE_spots.tsv.gz"
)

SECTION_METRIC_FILE <- file.path(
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
  "M5_2_3_6_author_CC7_CC8_context_audit"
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

if (!file.exists(OBJECT_FILE)) {
  stop("Missing object: ", OBJECT_FILE)
}

if (!file.exists(SPOT_FILE)) {
  stop("Missing principal-axis spot table: ", SPOT_FILE)
}

if (!file.exists(SECTION_METRIC_FILE)) {
  stop("Missing M5.2.3.4 section metrics: ", SECTION_METRIC_FILE)
}

FOCUS_CC <- c("CC6", "CC8", "CC7")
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

safe_median <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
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

standardize_cc <- function(x) {

  x <- as.character(x)
  x <- trimws(x)

  x[x == ""] <- NA_character_

  # Already CC-number.
  already <- grepl(
    "^CC[0-9]+$",
    x,
    ignore.case = TRUE
  )

  x[already] <- toupper(
    x[already]
  )

  # Bare integer / numeric-like labels.
  numeric_like <- grepl(
    "^[0-9]+$",
    x
  )

  x[numeric_like] <- paste0(
    "CC",
    x[numeric_like]
  )

  # CompositionCluster_CC can occasionally be represented as "CompositionCluster_CC7"
  x <- sub(
    "^CompositionCluster[_\\. -]*",
    "",
    x,
    ignore.case = TRUE
  )

  x <- sub(
    "^Cluster[_\\. -]*",
    "",
    x,
    ignore.case = TRUE
  )

  numeric_like2 <- grepl(
    "^[0-9]+$",
    x
  )

  x[numeric_like2] <- paste0(
    "CC",
    x[numeric_like2]
  )

  x
}

# ==============================================================================
# 2. Read principal-domain SE spots
# ==============================================================================

message("Reading M5.2.3.4 principal-axis SE spots:")
message("  ", SPOT_FILE)

spots <- fread(
  SPOT_FILE,
  showProgress = TRUE
)

required_spot <- c(
  "Barcode",
  "ImageName",
  "PatientID",
  "X",
  "Y",
  "SignedHostLesionDistance",
  "SectionScaledPosition",
  "SET_InferredNCells",
  "SEonly_SE5",
  "SEonly_SE7"
)

missing_spot <- setdiff(
  required_spot,
  names(spots)
)

if (length(missing_spot)) {
  stop(
    "Spot table missing columns: ",
    paste(missing_spot, collapse = ", ")
  )
}

# ==============================================================================
# 3. Load author object and identify author CompositionCluster field
# ==============================================================================

message("Reading PDAC_Updated.rds ...")

t0 <- Sys.time()

obj <- readRDS(OBJECT_FILE)

message(
  "Loaded in ",
  sprintf(
    "%.2f",
    as.numeric(
      difftime(
        Sys.time(),
        t0,
        units = "mins"
      )
    )
  ),
  " min."
)

md <- as.data.table(
  obj@meta.data,
  keep.rownames = "Barcode"
)

candidate_fields <- c(
  "cc_ischia_12",
  "cc_12",
  "CompositionCluster_CC",
  "CompositionCluster",
  "ischia_12"
)

author_field <- candidate_fields[
  candidate_fields %in% names(md)
][1]

if (is.na(author_field) || !length(author_field)) {

  possible <- names(md)[
    grepl(
      "ischia|compositioncluster|cc_12|cc12",
      names(md),
      ignore.case = TRUE
    )
  ]

  stop(
    "Could not identify author CompositionCluster field.\n",
    "Possible related metadata columns: ",
    paste(possible, collapse = ", ")
  )
}

message("Using author CC field: ", author_field)

cc_meta <- md[
  ,
  .(
    Barcode,
    AuthorCC_raw = get(author_field)
  )
]

cc_meta[
  ,
  AuthorCC := standardize_cc(
    AuthorCC_raw
  )
]

# Author field audit before restricting to HM analysis domain.
author_field_audit <- data.table(
  AuthorField = author_field,
  nObjectSpots = nrow(cc_meta),
  nNonMissingCC = sum(!is.na(cc_meta$AuthorCC)),
  nUniqueCC = uniqueN(cc_meta$AuthorCC, na.rm = TRUE),
  CC6_present = any(cc_meta$AuthorCC == "CC6", na.rm = TRUE),
  CC7_present = any(cc_meta$AuthorCC == "CC7", na.rm = TRUE),
  CC8_present = any(cc_meta$AuthorCC == "CC8", na.rm = TRUE)
)

fwrite(
  author_field_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_author_CC_field_audit.tsv"
  ),
  sep = "\t"
)

if (!all(c("CC6", "CC7", "CC8") %in% cc_meta$AuthorCC)) {
  warning(
    "One or more published contextual CC labels (CC6/CC7/CC8) are absent ",
    "from the detected author field. Review the audit before interpretation."
  )
}

# ==============================================================================
# 4. Merge author CC labels onto the six eligible principal domains
# ==============================================================================

dat <- merge(
  spots,
  cc_meta[
    ,
    .(
      Barcode,
      AuthorCC_raw,
      AuthorCC
    )
  ],
  by = "Barcode",
  all.x = TRUE
)

merge_audit <- data.table(
  AuthorField = author_field,
  nPrincipalAxisSpots = nrow(spots),
  nMatchedAuthorCC = sum(!is.na(dat$AuthorCC)),
  MatchFraction = mean(!is.na(dat$AuthorCC))
)

fwrite(
  merge_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_author_CC_merge_audit.tsv"
  ),
  sep = "\t"
)

if (merge_audit$MatchFraction < 0.95) {
  warning(
    "Only ",
    round(100 * merge_audit$MatchFraction, 2),
    "% of principal-axis spots matched author CC labels."
  )
}

# Release the large Seurat object.
rm(obj, md, cc_meta)
gc()

dat <- dat[
  !is.na(AuthorCC)
]

# ==============================================================================
# 5. Author CC distribution and geography
# ==============================================================================

cc_section <- dat[
  ,
  .(
    nSpots = .N,
    FractionOfDomain = .N / .N, # overwritten below after section totals
    MedianScaledPosition = safe_median(
      SectionScaledPosition
    ),
    MedianAbsScaledPosition = safe_median(
      abs(SectionScaledPosition)
    ),
    MedianSignedGraphDistance = safe_median(
      SignedHostLesionDistance
    )
  ),
  by = .(
    ImageName,
    PatientID,
    AuthorCC
  )
]

section_totals <- dat[
  ,
  .(
    SectionTotalSpots = .N
  ),
  by = .(
    ImageName,
    PatientID
  )
]

cc_section <- merge(
  cc_section,
  section_totals,
  by = c(
    "ImageName",
    "PatientID"
  ),
  all.x = TRUE
)

cc_section[
  ,
  FractionOfDomain :=
    nSpots /
    SectionTotalSpots
]

fwrite(
  cc_section,
  file.path(
    TABLE_DIR,
    "GSE272362_author_CC_section_geography.tsv"
  ),
  sep = "\t"
)

cc_summary <- cc_section[
  ,
  .(
    nSectionsPresent = .N,

    MedianFractionOfDomain = median(
      FractionOfDomain,
      na.rm = TRUE
    ),

    MedianScaledPositionAcrossSections = median(
      MedianScaledPosition,
      na.rm = TRUE
    ),

    MedianAbsScaledPositionAcrossSections = median(
      MedianAbsScaledPosition,
      na.rm = TRUE
    )
  ),
  by = AuthorCC
]

# Numeric CC order.
cc_summary[
  ,
  CCNumber := suppressWarnings(
    as.integer(
      sub("^CC", "", AuthorCC)
    )
  )
]

setorder(
  cc_summary,
  CCNumber
)

fwrite(
  cc_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_author_CC_geography_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Published CC6 -> CC8 -> CC7 continuum audit
# ==============================================================================

continuum_section <- cc_section[
  AuthorCC %in% FOCUS_CC
]

# Wide table so we can directly test spatial ordering within each section.
continuum_wide <- dcast(
  continuum_section,
  ImageName + PatientID ~ AuthorCC,
  value.var = "MedianScaledPosition"
)

for (cc in FOCUS_CC) {
  if (!cc %in% names(continuum_wide)) {
    continuum_wide[, (cc) := NA_real_]
  }
}

continuum_wide[
  ,
  HasAllThree :=
    is.finite(CC6) &
    is.finite(CC8) &
    is.finite(CC7)
]

continuum_wide[
  ,
  PublishedOrder_CC6_CC8_CC7 :=
    HasAllThree &
    CC6 < CC8 &
    CC8 < CC7
]

fwrite(
  continuum_wide,
  file.path(
    TABLE_DIR,
    "GSE272362_CC6_CC8_CC7_continuum_section_audit.tsv"
  ),
  sep = "\t"
)

continuum_summary <- data.table(
  nEligibleSections = uniqueN(dat$ImageName),

  nSectionsWithCC6 = uniqueN(
    continuum_section[
      AuthorCC == "CC6",
      ImageName
    ]
  ),

  nSectionsWithCC8 = uniqueN(
    continuum_section[
      AuthorCC == "CC8",
      ImageName
    ]
  ),

  nSectionsWithCC7 = uniqueN(
    continuum_section[
      AuthorCC == "CC7",
      ImageName
    ]
  ),

  nSectionsWithAllThree = sum(
    continuum_wide$HasAllThree,
    na.rm = TRUE
  ),

  nSectionsFollowingCC6_CC8_CC7Order = sum(
    continuum_wide$PublishedOrder_CC6_CC8_CC7,
    na.rm = TRUE
  )
)

fwrite(
  continuum_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_CC6_CC8_CC7_continuum_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 7. Position-binned composition of CC6/CC8/CC7
# ==============================================================================

dat[
  ,
  ScaledBin := round(
    SectionScaledPosition /
      SCALED_BIN_WIDTH
  ) * SCALED_BIN_WIDTH
]

dat[
  ScaledBin < -1,
  ScaledBin := -1
]

dat[
  ScaledBin > 1,
  ScaledBin := 1
]

bin_cc <- dat[
  AuthorCC %in% FOCUS_CC,
  .(
    nSpots = .N
  ),
  by = .(
    ImageName,
    PatientID,
    ScaledBin,
    AuthorCC
  )
]

bin_total <- dat[
  ,
  .(
    BinTotalSpots = .N
  ),
  by = .(
    ImageName,
    PatientID,
    ScaledBin
  )
]

bin_cc <- merge(
  bin_cc,
  bin_total,
  by = c(
    "ImageName",
    "PatientID",
    "ScaledBin"
  ),
  all.x = TRUE
)

bin_cc[
  ,
  FractionWithinBin :=
    nSpots /
    BinTotalSpots
]

bin_cc_summary <- bin_cc[
  ,
  .(
    nSections = .N,
    MedianFraction = median(
      FractionWithinBin,
      na.rm = TRUE
    ),
    Q25 = q25(
      FractionWithinBin
    ),
    Q75 = q75(
      FractionWithinBin
    )
  ),
  by = .(
    AuthorCC,
    ScaledBin
  )
]

fwrite(
  bin_cc,
  file.path(
    TABLE_DIR,
    "GSE272362_CC6_CC8_CC7_scaled_position_section_profiles.tsv"
  ),
  sep = "\t"
)

fwrite(
  bin_cc_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_CC6_CC8_CC7_scaled_position_summary_profiles.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 8. SE5 / SE7 abundance within author CC6 / CC8 / CC7
# ==============================================================================

se_cc_long <- melt(
  dat[
    AuthorCC %in% FOCUS_CC
  ],
  id.vars = c(
    "Barcode",
    "ImageName",
    "PatientID",
    "AuthorCC",
    "SET_InferredNCells",
    "SectionScaledPosition"
  ),
  measure.vars = c(
    "SEonly_SE5",
    "SEonly_SE7"
  ),
  variable.name = "SE",
  value.name = "SEonlyComposition"
)

se_cc_long[
  ,
  SE := sub(
    "^SEonly_",
    "",
    SE
  )
]

se_cc_section <- se_cc_long[
  ,
  .(
    nSpots = .N,

    WeightedSE = safe_weighted_mean(
      SEonlyComposition,
      SET_InferredNCells
    ),

    MedianScaledPosition = median(
      SectionScaledPosition,
      na.rm = TRUE
    )
  ),
  by = .(
    ImageName,
    PatientID,
    AuthorCC,
    SE
  )
]

se_cc_summary <- se_cc_section[
  ,
  .(
    nSectionsPresent = .N,

    MedianWeightedSE = median(
      WeightedSE,
      na.rm = TRUE
    ),

    Q25WeightedSE = q25(
      WeightedSE
    ),

    Q75WeightedSE = q75(
      WeightedSE
    )
  ),
  by = .(
    AuthorCC,
    SE
  )
]

fwrite(
  se_cc_section,
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_by_CC6_CC8_CC7_section.tsv"
  ),
  sep = "\t"
)

fwrite(
  se_cc_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_by_CC6_CC8_CC7_summary.tsv"
  ),
  sep = "\t"
)

# Direct within-section contrasts when both clusters exist.
make_cc_contrast <- function(
  dt,
  se_name,
  cc_a,
  cc_b
) {

  z <- dt[
    SE == se_name &
      AuthorCC %in% c(cc_a, cc_b)
  ]

  wide <- dcast(
    z,
    ImageName + PatientID ~ AuthorCC,
    value.var = "WeightedSE"
  )

  if (!cc_a %in% names(wide)) {
    wide[, (cc_a) := NA_real_]
  }

  if (!cc_b %in% names(wide)) {
    wide[, (cc_b) := NA_real_]
  }

  wide[
    ,
    SE := se_name
  ]

  wide[
    ,
    Contrast := paste0(
      cc_a,
      "_minus_",
      cc_b
    )
  ]

  wide[
    ,
    Delta := get(cc_a) -
      get(cc_b)
  ]

  wide
}

contrast_list <- list()

for (se_name in FOCUS_SE) {

  contrast_list[[paste0(se_name, "_CC7_CC8")]] <-
    make_cc_contrast(
      se_cc_section,
      se_name,
      "CC7",
      "CC8"
    )

  contrast_list[[paste0(se_name, "_CC7_CC6")]] <-
    make_cc_contrast(
      se_cc_section,
      se_name,
      "CC7",
      "CC6"
    )

  contrast_list[[paste0(se_name, "_CC8_CC6")]] <-
    make_cc_contrast(
      se_cc_section,
      se_name,
      "CC8",
      "CC6"
    )
}

se_cc_contrasts <- rbindlist(
  contrast_list,
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  se_cc_contrasts,
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_CC6_CC8_CC7_within_section_contrasts.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 9. Link author CC7 context to the previously observed SE5/SE7 interface metric
# ==============================================================================

section_metrics <- fread(
  SECTION_METRIC_FILE
)

focus_metric <- section_metrics[
  SE %in% FOCUS_SE,
  .(
    ImageName,
    PatientID,
    SE,
    RhoSide,
    RhoInterface,
    LesionMinusHost
  )
]

cc7_enrichment <- se_cc_contrasts[
  Contrast == "CC7_minus_CC8",
  .(
    ImageName,
    PatientID,
    SE,
    SE_CC7_minus_CC8 = Delta
  )
]

context_link <- merge(
  focus_metric,
  cc7_enrichment,
  by = c(
    "ImageName",
    "PatientID",
    "SE"
  ),
  all.x = TRUE
)

fwrite(
  context_link,
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_interface_metric_vs_CC7_context.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 10. Figures
# ==============================================================================

# ------------------------------------------------------------------------------
# 10.1 All author CCs: observed median host->lesion position
# ------------------------------------------------------------------------------

plot_cc <- copy(
  cc_summary[
    is.finite(CCNumber)
  ]
)

p_allcc <- ggplot(
  plot_cc,
  aes(
    x = reorder(
      AuthorCC,
      MedianScaledPositionAcrossSections
    ),
    y = MedianScaledPositionAcrossSections
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(size = 3) +
  coord_flip() +
  labs(
    x = NULL,
    y = "Median section-scaled host-to-lesion position",
    title = "GSE272362 author-defined compositional ecotypes along the independent host-to-lesion axis",
    subtitle = "Negative = host/liver side; positive = metastatic-lesion side."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_author_AllCC_host_lesion_positions.png"
  ),
  p_allcc,
  width = 7.2,
  height = 6.5,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 10.2 Published CC6 -> CC8 -> CC7 continuum
# ------------------------------------------------------------------------------

plot_cont <- continuum_section[
  AuthorCC %in% FOCUS_CC
]

plot_cont[
  ,
  AuthorCC := factor(
    AuthorCC,
    levels = FOCUS_CC
  )
]

p_cont <- ggplot(
  plot_cont,
  aes(
    x = AuthorCC,
    y = MedianScaledPosition,
    group = ImageName
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_line(
    alpha = 0.35
  ) +
  geom_point(
    aes(shape = PatientID),
    size = 3
  ) +
  labs(
    x = "Author-defined ecotype",
    y = "Median host-to-lesion position",
    title = "GSE272362 published liver-to-invasive-border ecotype continuum",
    subtitle = "Published context: CC6 healthy liver -> CC8 transition -> CC7 invasive border."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_CC6_CC8_CC7_continuum_by_section.png"
  ),
  p_cont,
  width = 8.2,
  height = 5.6,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 10.3 CC6 / CC8 / CC7 prevalence along continuous axis
# ------------------------------------------------------------------------------

plot_bin <- copy(
  bin_cc_summary
)

plot_bin[
  ,
  AuthorCC := factor(
    AuthorCC,
    levels = FOCUS_CC
  )
]

p_bin <- ggplot(
  plot_bin,
  aes(
    x = ScaledBin,
    y = MedianFraction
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
    linewidth = 0.9
  ) +
  facet_wrap(
    ~AuthorCC,
    nrow = 1,
    scales = "free_y"
  ) +
  labs(
    x = "Independent host -> interface -> lesion position",
    y = "Median fraction of spots in bin",
    title = "GSE272362 CC6 / CC8 / CC7 across the RCTD-defined host-to-lesion axis",
    subtitle = "Author CC labels are projected after independent axis construction."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_CC6_CC8_CC7_axis_profiles.png"
  ),
  p_bin,
  width = 10.2,
  height = 4.6,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 10.4 SE5 / SE7 within CC6 / CC8 / CC7
# ------------------------------------------------------------------------------

plot_secc <- copy(
  se_cc_summary
)

plot_secc[
  ,
  AuthorCC := factor(
    AuthorCC,
    levels = FOCUS_CC
  )
]

plot_secc[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_secc <- ggplot(
  plot_secc,
  aes(
    x = AuthorCC,
    y = MedianWeightedSE
  )
) +
  geom_errorbar(
    aes(
      ymin = Q25WeightedSE,
      ymax = Q75WeightedSE
    ),
    width = 0.12
  ) +
  geom_point(size = 3) +
  geom_line(
    aes(group = 1)
  ) +
  facet_wrap(
    ~SE,
    nrow = 1,
    scales = "free_y"
  ) +
  labs(
    x = "Author-defined ecotype",
    y = "Median cell-number-weighted SE-only composition",
    title = "GSE272362 SE5 / SE7 across published liver-transition-invasive ecotypes",
    subtitle = "CC6 = liver; CC8 = transition; CC7 = invasive border."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_by_CC6_CC8_CC7.png"
  ),
  p_secc,
  width = 8.8,
  height = 4.8,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 10.5 Spatial maps of CC6 / CC8 / CC7 within the six principal domains
# ------------------------------------------------------------------------------

map_dt <- copy(dat)

map_dt[
  ,
  ContextCC := fifelse(
    AuthorCC %in% FOCUS_CC,
    AuthorCC,
    "Other_CC"
  )
]

map_dt[
  ,
  ContextCC := factor(
    ContextCC,
    levels = c(
      "Other_CC",
      "CC6",
      "CC8",
      "CC7"
    )
  )
]

p_map <- ggplot(
  map_dt,
  aes(
    x = X,
    y = Y,
    color = ContextCC
  )
) +
  geom_point(
    size = 0.33,
    alpha = 0.9
  ) +
  facet_wrap(
    ~ImageName,
    scales = "free",
    ncol = 3
  ) +
  scale_color_manual(
    values = c(
      Other_CC = "grey82",
      CC6 = "#2166AC",
      CC8 = "#FDB863",
      CC7 = "#B2182B"
    ),
    name = "Author CC"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE272362 author-defined CC6 / CC8 / CC7 in boundary-eligible hepatic metastases",
    subtitle = "Blue = published liver ecotype; orange = transition; red = invasive-border ecotype."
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
    "GSE272362_CC6_CC8_CC7_spatial_maps.png"
  ),
  p_map,
  width = 11.0,
  height = 7.6,
  dpi = 320
)

# ==============================================================================
# 11. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "GSE272362_M5_2_3_6_author_CC7_CC8_context_audit_report.txt"
)

sink(report_file)

cat("GSE272362 M5.2.3.6 — AUTHOR CC7/CC8 CONTEXT AUDIT\n")
cat("===================================================\n\n")

cat("ROLE\n")
cat(
  "Contextual interpretation after independent host->lesion axis construction\n",
  "and observed SE spatial organization. This is NOT a new discovery/screening step.\n\n",
  sep = ""
)

cat("AUTHOR FIELD\n")
print(author_field_audit)
cat("\n")

cat("MERGE AUDIT\n")
print(merge_audit)
cat("\n")

cat("PUBLISHED BIOLOGICAL CONTEXT\n")
cat(
  "CC6: healthy-liver/liver-side ecotype.\n",
  "CC8: liver-specific abnormal transitional zone separating CC6 from CC7.\n",
  "CC7: metastatic-enriched immunogenic invasive-border ecotype.\n\n",
  sep = ""
)

cat("DEPENDENCE NOTE\n")
cat(
  "Author CCs were derived from RCTD cell-type compositions and are therefore\n",
  "not fully independent of the RCTD host->lesion axis. They are used only as\n",
  "author-defined contextual annotation.\n\n",
  sep = ""
)

cat("ALL AUTHOR CC GEOGRAPHY SUMMARY\n")
print(cc_summary)
cat("\n")

cat("CC6 -> CC8 -> CC7 CONTINUUM SUMMARY\n")
print(continuum_summary)
cat("\n")

cat("CC6 -> CC8 -> CC7 SECTION AUDIT\n")
print(continuum_wide)
cat("\n")

cat("SE5 / SE7 WITHIN CC6 / CC8 / CC7\n")
print(se_cc_summary)
cat("\n")

cat("SE5 / SE7 WITHIN-SECTION CONTRASTS\n")
print(se_cc_contrasts)
cat("\n")

cat("INTERPRETATION TARGET\n")
cat(
  "The key question is whether SE5's lesion-side polarization can be reconciled\n",
  "with its canonical margin association by preferential localization to the\n",
  "author-defined invasive-border CC7, while CC8 occupies the liver-side\n",
  "transition between CC6 and CC7.\n\n",
  sep = ""
)

cat("SE7\n")
cat(
  "SE7 is retained as a prespecified comparator. Lack of a consistent CC7/CC8\n",
  "pattern should be reported rather than forced into the SE5 interpretation.\n",
  sep = ""
)

sink()

message("")
message("M5.2.3.6 complete.")
message("Main report:")
message("  ", report_file)
message("")
message("Continuum audit:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_CC6_CC8_CC7_continuum_section_audit.tsv"
  )
)
message("")
message("SE5/SE7 by author context:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_SE5_SE7_by_CC6_CC8_CC7_summary.tsv"
  )
)
