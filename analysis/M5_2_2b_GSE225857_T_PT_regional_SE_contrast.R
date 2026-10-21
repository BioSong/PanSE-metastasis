#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.2b — GSE225857 author-defined T vs PT regional SE contrast
#
# Script:
#   M5_2_2b_GSE225857_T_PT_regional_SE_contrast.R
#
# BIOLOGICAL QUESTION
#   Do SE5 / SE7, and the All-9-SE background, show different spatial
#   organization between author-defined tumor (T) and paratumor (PT) regions?
#
# PRIMARY CONTRAST
#   For each slide and each SE:
#
#       Delta_region = weighted mean SE abundance in T
#                    - weighted mean SE abundance in PT
#
#   Positive Delta_region  -> tumor-enriched
#   Negative Delta_region  -> paratumor-enriched
#
# DATA DESIGN
#   - GSE225857: 4 CRC primary-tumor slides + 2 CRC liver-metastasis slides.
#   - Slides are unpaired between PT and LM.
#   - Biological replicate = slide/patient, NOT spot.
#   - No spot-level inferential P values are calculated.
#   - PT-vs-LM comparisons of Delta_region are descriptive only.
#
# SPATIAL FRAMEWORK
#   AuthorRegion == "T"  -> tumor area
#   AuthorRegion == "PT" -> paratumor area
#
#   These regions were reconstructed in M5.2.2a independently of SE1-SE9.
#
# ABUNDANCE REPRESENTATIONS
#   PRIMARY:
#     SET9_SE1 ... SET9_SE9
#     SE-only composition, i.e. SE1-SE9 renormalized after excluding NonSE.
#     This connects directly to the earlier M0-M4 9-SE compositional framework.
#
#   SENSITIVITY:
#     SET_SE1 ... SET_SE9
#     Official SpatialEcoTyper fractions with NonSE retained in the denominator.
#
# WITHIN-REGION AGGREGATION
#   Cell-number-weighted mean using SET_InferredNCells.
#
# IMPORTANT
#   This step deliberately does NOT use Interface / signed boundary distance.
#   Those belong to M5.2.2c.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(ggplot2)
})

set.seed(20260829)

# ------------------------------------------------------------------------------
# 0. Paths and frozen settings
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

IN_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_2a_author_regions_interface",
  "objects"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_2b_T_PT_regional_SE_contrast"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

SE_LEVELS <- paste0("SE", 1:9)
FOCUS_SE <- c("SE5", "SE7")

sample_order <- c(
  "C1_PT", "C2_PT", "C3_PT", "C4_PT",
  "L1_LM", "L2_LM"
)

MIN_REGION_SPOTS <- 50L

# ------------------------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------------------------

safe_mean <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(mean(x, na.rm = TRUE))
}

safe_median <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
}

safe_min <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(min(x, na.rm = TRUE))
}

safe_max <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(max(x, na.rm = TRUE))
}

weighted_mean_safe <- function(x, w) {

  ok <- is.finite(x) & is.finite(w) & w > 0

  if (!any(ok)) return(NA_real_)

  sum(x[ok] * w[ok]) / sum(w[ok])
}

get_meta_columns <- function(obj) {

  md <- obj[[]]

  required <- c(
    "SampleID",
    "PatientID",
    "DiseaseStatus",
    "TissueSite",
    "AuthorRegion",
    "SET_InferredNCells"
  )

  missing_required <- setdiff(required, colnames(md))

  if (length(missing_required) > 0) {
    stop(
      "Object is missing required metadata: ",
      paste(missing_required, collapse = ", ")
    )
  }

  primary_cols <- paste0("SET9_", SE_LEVELS)
  sensitivity_cols <- paste0("SET_", SE_LEVELS)

  missing_primary <- setdiff(primary_cols, colnames(md))
  missing_sensitivity <- setdiff(sensitivity_cols, colnames(md))

  if (length(missing_primary) > 0) {
    stop(
      "Missing primary SE-only metadata: ",
      paste(missing_primary, collapse = ", ")
    )
  }

  if (length(missing_sensitivity) > 0) {
    stop(
      "Missing official SE metadata: ",
      paste(missing_sensitivity, collapse = ", ")
    )
  }

  list(
    required = required,
    primary = primary_cols,
    sensitivity = sensitivity_cols
  )
}

summarize_region <- function(
    md,
    se_columns,
    representation_name
) {

  dt <- as.data.table(
    md,
    keep.rownames = "Barcode"
  )

  dt <- dt[
    AuthorRegion %in% c("T", "PT")
  ]

  out <- rbindlist(
    lapply(seq_along(SE_LEVELS), function(j) {

      se <- SE_LEVELS[j]
      col <- se_columns[j]

      dt[
        ,
        .(
          nSpots = .N,
          SumInferredNCells = sum(
            SET_InferredNCells,
            na.rm = TRUE
          ),
          WeightedMean = weighted_mean_safe(
            get(col),
            SET_InferredNCells
          ),
          UnweightedMean = safe_mean(get(col)),
          MedianSpotAbundance = safe_median(get(col))
        ),
        by = .(
          SampleID,
          PatientID,
          DiseaseStatus,
          TissueSite,
          AuthorRegion
        )
      ][
        ,
        `:=`(
          SE = se,
          Representation = representation_name
        )
      ]
    }),
    use.names = TRUE,
    fill = TRUE
  )

  out
}

make_slide_contrast <- function(region_dt) {

  x <- copy(region_dt)

  wide <- dcast(
    x,
    SampleID + PatientID + DiseaseStatus +
      TissueSite + Representation + SE ~ AuthorRegion,
    value.var = c(
      "nSpots",
      "SumInferredNCells",
      "WeightedMean",
      "UnweightedMean",
      "MedianSpotAbundance"
    )
  )

  required_region_cols <- c(
    "WeightedMean_T",
    "WeightedMean_PT"
  )

  if (!all(required_region_cols %in% names(wide))) {
    stop(
      "Both T and PT regional means are required. Missing: ",
      paste(
        setdiff(required_region_cols, names(wide)),
        collapse = ", "
      )
    )
  }

  wide[
    ,
    Delta_T_minus_PT :=
      WeightedMean_T - WeightedMean_PT
  ]

  wide[
    ,
    Delta_Unweighted_T_minus_PT :=
      UnweightedMean_T - UnweightedMean_PT
  ]

  wide[
    ,
    Delta_MedianSpot_T_minus_PT :=
      MedianSpotAbundance_T - MedianSpotAbundance_PT
  ]

  wide[
    ,
    Direction := fifelse(
      Delta_T_minus_PT > 0,
      "Tumor_enriched",
      fifelse(
        Delta_T_minus_PT < 0,
        "Paratumor_enriched",
        "No_difference"
      )
    )
  ]

  wide[
    ,
    AdequateRegionSpots :=
      nSpots_T >= MIN_REGION_SPOTS &
      nSpots_PT >= MIN_REGION_SPOTS
  ]

  wide
}

make_status_summary <- function(contrast_dt) {

  contrast_dt[
    ,
    .(
      nSlides = .N,
      nPositive = sum(
        Delta_T_minus_PT > 0,
        na.rm = TRUE
      ),
      nNegative = sum(
        Delta_T_minus_PT < 0,
        na.rm = TRUE
      ),
      MedianDelta = safe_median(
        Delta_T_minus_PT
      ),
      MeanDelta = safe_mean(
        Delta_T_minus_PT
      ),
      MinDelta = safe_min(
        Delta_T_minus_PT
      ),
      MaxDelta = safe_max(
        Delta_T_minus_PT
      )
    ),
    by = .(
      Representation,
      SE,
      DiseaseStatus
    )
  ]
}

make_interaction_like_summary <- function(status_summary) {

  x <- status_summary[
    Representation == "SEonly"
  ]

  wide <- dcast(
    x,
    Representation + SE ~ DiseaseStatus,
    value.var = c(
      "nSlides",
      "nPositive",
      "nNegative",
      "MedianDelta",
      "MeanDelta"
    )
  )

  if (
    all(
      c(
        "MedianDelta_PT",
        "MedianDelta_LM"
      ) %in% names(wide)
    )
  ) {

    wide[
      ,
      DeltaDelta_Median_LM_minus_PT :=
        MedianDelta_LM - MedianDelta_PT
    ]

    wide[
      ,
      DeltaDelta_Mean_LM_minus_PT :=
        MeanDelta_LM - MeanDelta_PT
    ]
  }

  wide
}

# ------------------------------------------------------------------------------
# 2. Load all six annotated objects
# ------------------------------------------------------------------------------

object_files <- file.path(
  IN_DIR,
  paste0(
    sample_order,
    "_spatial_SEdeconvoluted_authorRegion_interface.rds"
  )
)

missing_files <- object_files[
  !file.exists(object_files)
]

if (length(missing_files) > 0) {
  stop(
    "Missing M5.2.2a objects:\n",
    paste(missing_files, collapse = "\n")
  )
}

primary_region_list <- list()
sensitivity_region_list <- list()
object_audit_list <- list()

for (i in seq_along(sample_order)) {

  s <- sample_order[i]

  message(
    "[", i, "/", length(sample_order),
    "] ", s
  )

  obj <- readRDS(object_files[i])

  cols <- get_meta_columns(obj)

  md <- obj[[]]

  # Restrict to the author-defined T/PT system.
  md <- md[
    md$AuthorRegion %in% c("T", "PT"),
    ,
    drop = FALSE
  ]

  if (nrow(md) == 0) {
    stop(s, ": no T/PT spots found.")
  }

  region_tab <- table(md$AuthorRegion)

  if (
    !all(c("T", "PT") %in% names(region_tab))
  ) {
    stop(
      s,
      ": both T and PT must be present. Observed: ",
      paste(names(region_tab), collapse = ", ")
    )
  }

  object_audit_list[[s]] <- data.table(
    SampleID = s,
    PatientID = unique(md$PatientID)[1],
    DiseaseStatus = unique(md$DiseaseStatus)[1],
    TissueSite = unique(md$TissueSite)[1],
    nSpotsTotal = nrow(md),
    nSpots_T = as.integer(region_tab["T"]),
    nSpots_PT = as.integer(region_tab["PT"]),
    Fraction_T = as.integer(region_tab["T"]) / nrow(md),
    Fraction_PT = as.integer(region_tab["PT"]) / nrow(md)
  )

  primary_region_list[[s]] <- summarize_region(
    md = md,
    se_columns = cols$primary,
    representation_name = "SEonly"
  )

  sensitivity_region_list[[s]] <- summarize_region(
    md = md,
    se_columns = cols$sensitivity,
    representation_name = "Official"
  )

  rm(obj)
  gc()
}

object_audit <- rbindlist(
  object_audit_list,
  use.names = TRUE,
  fill = TRUE
)

region_summary <- rbindlist(
  c(
    primary_region_list,
    sensitivity_region_list
  ),
  use.names = TRUE,
  fill = TRUE
)

region_summary[
  ,
  RegionBiology := fifelse(
    AuthorRegion == "T",
    "Tumor",
    "Paratumor"
  )
]

region_summary[
  ,
  SampleOrder := match(
    SampleID,
    sample_order
  )
]

setorder(
  region_summary,
  Representation,
  SampleOrder,
  SE,
  AuthorRegion
)

# ------------------------------------------------------------------------------
# 3. Slide-level T-minus-PT contrasts
# ------------------------------------------------------------------------------

contrast_summary <- make_slide_contrast(
  region_summary
)

contrast_summary[
  ,
  SampleOrder := match(
    SampleID,
    sample_order
  )
]

setorder(
  contrast_summary,
  Representation,
  SampleOrder,
  SE
)

status_summary <- make_status_summary(
  contrast_summary
)

interaction_like <- make_interaction_like_summary(
  status_summary
)

# ------------------------------------------------------------------------------
# 4. Output tables
# ------------------------------------------------------------------------------

fwrite(
  object_audit,
  file.path(
    TABLE_DIR,
    "GSE225857_T_PT_region_object_audit.tsv"
  ),
  sep = "\t"
)

fwrite(
  region_summary,
  file.path(
    TABLE_DIR,
    "GSE225857_SE_region_weighted_abundance.tsv"
  ),
  sep = "\t"
)

fwrite(
  contrast_summary,
  file.path(
    TABLE_DIR,
    "GSE225857_SE_slide_T_minus_PT_contrasts.tsv"
  ),
  sep = "\t"
)

fwrite(
  status_summary,
  file.path(
    TABLE_DIR,
    "GSE225857_SE_T_minus_PT_status_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  interaction_like,
  file.path(
    TABLE_DIR,
    "GSE225857_SE_regional_contrast_PT_vs_LM_descriptive.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 5. Plot 1 — All-9-SE slide-level regional contrast heatmap
#
# Primary representation: SE-only composition.
# Each cell = T weighted mean - PT weighted mean.
# ------------------------------------------------------------------------------

heat_dt <- contrast_summary[
  Representation == "SEonly"
]

heat_dt[
  ,
  SampleID := factor(
    SampleID,
    levels = rev(sample_order)
  )
]

heat_dt[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

max_abs_delta <- max(
  abs(heat_dt$Delta_T_minus_PT),
  na.rm = TRUE
)

if (
  !is.finite(max_abs_delta) ||
  max_abs_delta == 0
) {
  max_abs_delta <- 0.01
}

p_heat <- ggplot(
  heat_dt,
  aes(
    x = SE,
    y = SampleID,
    fill = Delta_T_minus_PT
  )
) +
  geom_tile() +
  geom_text(
    aes(
      label = sprintf(
        "%+.3f",
        Delta_T_minus_PT
      )
    ),
    size = 3
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#C4473A",
    midpoint = 0,
    limits = c(
      -max_abs_delta,
      max_abs_delta
    ),
    name = "T - PT"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE225857 All-9-SE regional remodeling",
    subtitle = paste0(
      "Cell-number-weighted SE-only composition; ",
      "positive = tumor-enriched, negative = paratumor-enriched."
    )
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_All9SE_T_minus_PT_contrast_heatmap.png"
  ),
  p_heat,
  width = 9.2,
  height = 5.5,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 6. Plot 2 — SE5 / SE7 slide-level regional contrast
# ------------------------------------------------------------------------------

focus_contrast <- contrast_summary[
  Representation == "SEonly" &
    SE %in% FOCUS_SE
]

focus_contrast[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = c("PT", "LM")
  )
]

focus_contrast[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_focus_delta <- ggplot(
  focus_contrast,
  aes(
    x = DiseaseStatus,
    y = Delta_T_minus_PT
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(
    aes(shape = SampleID),
    size = 3.2,
    position = position_jitter(
      width = 0.05,
      height = 0
    )
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    x = NULL,
    y = "Regional contrast: Tumor - Paratumor",
    title = "GSE225857 SE5 / SE7 regional remodeling",
    subtitle = paste0(
      "Each point is one slide/patient. ",
      "4 primary CRC vs 2 liver metastases; descriptive comparison."
    )
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_SE5_SE7_T_minus_PT_slide_contrasts.png"
  ),
  p_focus_delta,
  width = 8.4,
  height = 4.8,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 7. Plot 3 — SE5 / SE7 Tumor vs Paratumor profiles per slide
# ------------------------------------------------------------------------------

focus_region <- region_summary[
  Representation == "SEonly" &
    SE %in% FOCUS_SE
]

focus_region[
  ,
  SampleID := factor(
    SampleID,
    levels = sample_order
  )
]

focus_region[
  ,
  RegionBiology := factor(
    RegionBiology,
    levels = c(
      "Paratumor",
      "Tumor"
    )
  )
]

focus_region[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_profile <- ggplot(
  focus_region,
  aes(
    x = RegionBiology,
    y = WeightedMean,
    group = SampleID
  )
) +
  geom_line(
    aes(linetype = DiseaseStatus),
    linewidth = 0.7,
    alpha = 0.8
  ) +
  geom_point(
    aes(shape = SampleID),
    size = 2.7
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    x = NULL,
    y = "Cell-number-weighted SE-only composition",
    title = "GSE225857 SE5 / SE7 across author-defined paratumor and tumor regions",
    subtitle = "Within-slide regional profiles; lines connect regions from the same slide."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_SE5_SE7_T_PT_region_profiles.png"
  ),
  p_profile,
  width = 8.8,
  height = 4.8,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 8. Plot 4 — All-9-SE status-level median regional contrast
#
# Descriptive only. No P values due to 4 vs 2 slides.
# ------------------------------------------------------------------------------

status_plot <- status_summary[
  Representation == "SEonly"
]

status_plot[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

status_plot[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = c("PT", "LM")
  )
]

p_status <- ggplot(
  status_plot,
  aes(
    x = SE,
    y = MedianDelta,
    shape = DiseaseStatus
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(
    size = 3,
    position = position_dodge(
      width = 0.45
    )
  ) +
  labs(
    x = NULL,
    y = "Median slide-level Tumor - Paratumor contrast",
    title = "GSE225857 All-9-SE regional contrast: primary CRC vs liver metastasis",
    subtitle = "Status-level medians are descriptive; n=4 PT slides and n=2 LM slides."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_All9SE_PT_vs_LM_median_regional_contrast.png"
  ),
  p_status,
  width = 9.2,
  height = 4.8,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 9. Primary-vs-sensitivity agreement
# ------------------------------------------------------------------------------

primary_delta <- contrast_summary[
  Representation == "SEonly",
  .(
    SampleID,
    SE,
    Delta_SEonly = Delta_T_minus_PT
  )
]

official_delta <- contrast_summary[
  Representation == "Official",
  .(
    SampleID,
    SE,
    Delta_Official = Delta_T_minus_PT
  )
]

agreement <- merge(
  primary_delta,
  official_delta,
  by = c("SampleID", "SE"),
  all = TRUE
)

agreement[
  ,
  SameDirection :=
    sign(Delta_SEonly) ==
    sign(Delta_Official)
]

agreement_summary <- agreement[
  ,
  .(
    nSlides = .N,
    nSameDirection = sum(
      SameDirection,
      na.rm = TRUE
    ),
    SameDirectionFraction = mean(
      SameDirection,
      na.rm = TRUE
    ),
    SpearmanRho = suppressWarnings(
      cor(
        Delta_SEonly,
        Delta_Official,
        method = "spearman",
        use = "complete.obs"
      )
    )
  ),
  by = SE
]

fwrite(
  agreement,
  file.path(
    TABLE_DIR,
    "GSE225857_SEonly_vs_official_contrast_agreement.tsv"
  ),
  sep = "\t"
)

fwrite(
  agreement_summary,
  file.path(
    TABLE_DIR,
    "GSE225857_SEonly_vs_official_contrast_agreement_summary.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 10. Human-readable report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "GSE225857_M5_2_2b_T_PT_regional_SE_contrast_report.txt"
)

sink(report_file)

cat("GSE225857 M5.2.2b — TUMOR vs PARATUMOR REGIONAL SE CONTRAST\n")
cat("============================================================\n\n")

cat("BIOLOGICAL QUESTION\n")
cat(
  "Do the prespecified common SEs (SE5 and SE7), against the All-9-SE\n",
  "background, show different organization between author-defined tumor (T)\n",
  "and paratumor (PT) regions?\n\n",
  sep = ""
)

cat("PRIMARY METRIC\n")
cat(
  "Delta_region = cell-number-weighted mean SE abundance in Tumor\n",
  "             - cell-number-weighted mean SE abundance in Paratumor\n\n",
  sep = ""
)
cat("Positive Delta_region = tumor-enriched.\n")
cat("Negative Delta_region = paratumor-enriched.\n\n")

cat("DESIGN BOUNDARIES\n")
cat("- Biological replicate = slide/patient, not spot.\n")
cat("- GSE225857 contains 4 primary CRC slides and 2 liver-metastasis slides.\n")
cat("- PT and LM slides are unpaired.\n")
cat("- No spot-level inferential P values are calculated.\n")
cat("- PT-vs-LM comparisons are descriptive because n=4 vs n=2.\n")
cat("- Primary abundance representation = SE-only composition (SET9_SE1-SE9).\n")
cat("- Official SpatialEcoTyper fractions are retained as sensitivity analysis.\n")
cat("- Interface/boundary distance is NOT analyzed here; it belongs to M5.2.2c.\n\n")

cat("OBJECT / REGION AUDIT\n")
print(object_audit)
cat("\n")

cat("PRIMARY ALL-9-SE SLIDE-LEVEL T-minus-PT CONTRASTS\n")
print(
  contrast_summary[
    Representation == "SEonly",
    .(
      SampleID,
      DiseaseStatus,
      SE,
      WeightedMean_PT,
      WeightedMean_T,
      Delta_T_minus_PT,
      Direction,
      AdequateRegionSpots
    )
  ]
)
cat("\n")

cat("SE5 / SE7 FOCUS\n")
print(
  contrast_summary[
    Representation == "SEonly" &
      SE %in% FOCUS_SE,
    .(
      SampleID,
      DiseaseStatus,
      SE,
      nSpots_PT,
      nSpots_T,
      WeightedMean_PT,
      WeightedMean_T,
      Delta_T_minus_PT,
      Direction
    )
  ]
)
cat("\n")

cat("STATUS-LEVEL DESCRIPTIVE SUMMARY — SE5 / SE7\n")
print(
  status_summary[
    Representation == "SEonly" &
      SE %in% FOCUS_SE
  ]
)
cat("\n")

cat("DESCRIPTIVE CHANGE IN REGIONAL CONTRAST FROM PRIMARY CRC TO LM\n")
cat(
  "DeltaDelta = median(T-PT contrast in LM) - median(T-PT contrast in PT)\n",
  "This is an effect-size descriptor only, not an inferential interaction test.\n\n",
  sep = ""
)
print(
  interaction_like[
    SE %in% FOCUS_SE
  ]
)
cat("\n")

cat("PRIMARY vs OFFICIAL REPRESENTATION AGREEMENT\n")
print(
  agreement_summary[
    SE %in% FOCUS_SE
  ]
)
cat("\n")

cat("NEXT STEP\n")
cat(
  "If SE5/SE7 show interpretable T-vs-PT regional structure, proceed to\n",
  "M5.2.2c using signed distance to the T/PT boundary to determine whether\n",
  "the signal is host-facing, boundary-associated, or tumor-interior-associated.\n",
  sep = ""
)

sink()

message("M5.2.2b complete.")
message("Report: ", report_file)
message(
  "Primary contrast table: ",
  file.path(
    TABLE_DIR,
    "GSE225857_SE_slide_T_minus_PT_contrasts.tsv"
  )
)
message(
  "All-9-SE heatmap: ",
  file.path(
    PLOT_DIR,
    "GSE225857_All9SE_T_minus_PT_contrast_heatmap.png"
  )
)
message(
  "SE5/SE7 contrast plot: ",
  file.path(
    PLOT_DIR,
    "GSE225857_SE5_SE7_T_minus_PT_slide_contrasts.png"
  )
)
