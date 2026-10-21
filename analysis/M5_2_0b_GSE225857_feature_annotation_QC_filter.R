#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.0b — GSE225857 feature annotation audit + minimal QC filtering
#
# Input:
#   ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/GSE225857
#   ./SE_metastasis/results/01_panCancer_LM/
#     M5_liver_associated_common_SE/M5_2_spatial/GSE225857/
#     M5_2_0_object_QC/objects/
#
# Output:
#   ./SE_metastasis/results/01_panCancer_LM/
#     M5_liver_associated_common_SE/M5_2_spatial/GSE225857/
#     M5_2_0b_feature_annotation_QC_filter/
#
# Purpose:
#   1) Audit feature annotation / mitochondrial gene naming.
#   2) Recompute percent.mt when possible from the actual feature annotation.
#   3) Apply only the frozen minimal spot-retention rule:
#        nCount_Spatial >= 500
#        nFeature_Spatial >= 200
#   4) Do NOT apply upper cutoffs.
#   5) Do NOT normalize here.
#
# Frozen cohort:
#   4 CRC PT slides + 2 CRC LM slides, all unpaired.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(ggplot2)
})

set.seed(20260828)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

STD_DIR <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE225857"
)

MANIFEST_FILE <- file.path(
  STD_DIR, "manifest", "GSE225857_spatial_manifest.tsv"
)

PREV_OBJ_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_0_object_QC", "objects"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_0b_feature_annotation_QC_filter"
)

OBJ_DIR <- file.path(OUT_DIR, "objects")
TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(OBJ_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(MANIFEST_FILE)) stop("Missing manifest: ", MANIFEST_FILE)

# ------------------------------------------------------------------------------
# 1. Frozen QC rule
# ------------------------------------------------------------------------------

MIN_COUNT <- 500
MIN_FEATURE <- 200

sample_order <- c("C1_PT", "C2_PT", "C3_PT", "C4_PT", "L1_LM", "L2_LM")

manifest <- fread(MANIFEST_FILE)
manifest <- manifest[Complete == TRUE]
manifest[, SampleOrder := match(SampleID, sample_order)]
setorder(manifest, SampleOrder)

# ------------------------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------------------------

safe_median <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
}

safe_quantile <- function(x, p) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, probs = p, na.rm = TRUE, names = FALSE))
}

read_features_file <- function(path) {
  if (!file.exists(path)) stop("Missing features file: ", path)

  x <- fread(
    path,
    header = FALSE,
    sep = "\t",
    data.table = TRUE,
    showProgress = FALSE
  )

  if (ncol(x) == 1) {
    setnames(x, "V1", "FeatureID")
  } else if (ncol(x) == 2) {
    setnames(x, c("V1", "V2"), c("FeatureID", "FeatureName"))
  } else {
    setnames(
      x,
      names(x)[1:3],
      c("FeatureID", "FeatureName", "FeatureType")
    )
  }

  x
}

count_mt_like <- function(x) {
  if (is.null(x)) return(0L)
  sum(grepl("^MT-", as.character(x), ignore.case = TRUE), na.rm = TRUE)
}

looks_ensembl <- function(x) {
  if (length(x) == 0) return(NA_real_)
  mean(grepl("^ENSG[0-9]+", as.character(x)), na.rm = TRUE)
}

# ------------------------------------------------------------------------------
# 3. Feature annotation audit
# ------------------------------------------------------------------------------

feature_audit_list <- list()
feature_examples_list <- list()
mt_mapping_list <- list()

for (i in seq_len(nrow(manifest))) {

  sample_id <- manifest$SampleID[i]

  feature_file <- file.path(
    STD_DIR,
    manifest$MatrixDir[i],
    "features.tsv.gz"
  )

  feat <- read_features_file(feature_file)

  id_mt <- count_mt_like(feat$FeatureID)
  name_mt <- if ("FeatureName" %in% names(feat)) count_mt_like(feat$FeatureName) else 0L

  id_ensg_frac <- looks_ensembl(feat$FeatureID)
  name_ensg_frac <- if ("FeatureName" %in% names(feat)) looks_ensembl(feat$FeatureName) else NA_real_

  feature_audit_list[[sample_id]] <- data.table(
    SampleID = sample_id,
    nFeatures = nrow(feat),
    nFeatureColumns = ncol(feat),
    nMT_in_FeatureID = id_mt,
    nMT_in_FeatureName = name_mt,
    ENSG_fraction_FeatureID = id_ensg_frac,
    ENSG_fraction_FeatureName = name_ensg_frac
  )

  # First 10 rows for audit
  ex <- copy(feat[1:min(10, .N)])
  ex[, SampleID := sample_id]
  setcolorder(ex, c("SampleID", setdiff(names(ex), "SampleID")))
  feature_examples_list[[sample_id]] <- ex

  # Candidate mitochondrial feature names
  mt_candidates <- character(0)

  if ("FeatureName" %in% names(feat) && name_mt > 0) {
    mt_candidates <- unique(
      as.character(feat[grepl("^MT-", FeatureName, ignore.case = TRUE), FeatureName])
    )
  } else if (id_mt > 0) {
    mt_candidates <- unique(
      as.character(feat[grepl("^MT-", FeatureID, ignore.case = TRUE), FeatureID])
    )
  }

  mt_mapping_list[[sample_id]] <- mt_candidates
}

feature_audit <- rbindlist(feature_audit_list, fill = TRUE)
feature_examples <- rbindlist(feature_examples_list, fill = TRUE)

fwrite(
  feature_audit,
  file.path(TABLE_DIR, "GSE225857_feature_annotation_audit.tsv"),
  sep = "\t"
)

fwrite(
  feature_examples,
  file.path(TABLE_DIR, "GSE225857_feature_annotation_examples.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 4. Load raw objects, recompute percent.mt when possible, apply minimal QC
# ------------------------------------------------------------------------------

object_summary_list <- list()
spot_qc_list <- list()
plot_status_list <- list()

for (i in seq_len(nrow(manifest))) {

  sample_id <- manifest$SampleID[i]

  message(
    "[", i, "/", nrow(manifest), "] ",
    sample_id, ": feature audit + QC filter"
  )

  obj_file <- file.path(
    PREV_OBJ_DIR,
    paste0(sample_id, "_spatial_raw_inTissue.rds")
  )

  if (!file.exists(obj_file)) stop("Missing raw spatial object: ", obj_file)

  obj <- readRDS(obj_file)

  # ---------------------------------------------------------------------------
  # 4a. Recompute percent.mt if mitochondrial features can be matched
  # ---------------------------------------------------------------------------

  mt_candidates <- mt_mapping_list[[sample_id]]
  mt_in_object <- intersect(mt_candidates, rownames(obj))

  mt_method <- "not_available"

  if (length(mt_in_object) > 0) {
    obj[["percent.mt"]] <- PercentageFeatureSet(
      obj,
      features = mt_in_object
    )
    mt_method <- "matched_feature_names"
  } else {
    # One more direct object-rowname check
    direct_mt <- grep("^MT-", rownames(obj), value = TRUE, ignore.case = TRUE)

    if (length(direct_mt) > 0) {
      obj[["percent.mt"]] <- PercentageFeatureSet(
        obj,
        features = direct_mt
      )
      mt_in_object <- direct_mt
      mt_method <- "object_rownames_regex"
    } else {
      obj$percent.mt <- NA_real_
    }
  }

  # ---------------------------------------------------------------------------
  # 4b. Frozen minimal QC rule
  # ---------------------------------------------------------------------------

  md <- obj[[]]
  keep <- rownames(md)[
    md$nCount_Spatial >= MIN_COUNT &
      md$nFeature_Spatial >= MIN_FEATURE
  ]

  removed <- setdiff(colnames(obj), keep)

  obj_filtered <- subset(obj, cells = keep)

  # Save filtered object
  saveRDS(
    obj_filtered,
    file.path(
      OBJ_DIR,
      paste0(sample_id, "_spatial_QCfiltered_inTissue.rds")
    ),
    compress = FALSE
  )

  # ---------------------------------------------------------------------------
  # 4c. Summary
  # ---------------------------------------------------------------------------

  before_md <- as.data.table(obj[[]], keep.rownames = "Barcode")
  after_md <- as.data.table(obj_filtered[[]], keep.rownames = "Barcode")

  object_summary_list[[sample_id]] <- data.table(
    Dataset = manifest$Dataset[i],
    SampleID = sample_id,
    PatientID = manifest$PatientID[i],
    DiseaseStatus = manifest$DiseaseStatus[i],
    TissueSite = manifest$TissueSite[i],

    nSpots_before = ncol(obj),
    nSpots_after = ncol(obj_filtered),
    nSpots_removed = length(removed),
    pctSpots_retained = 100 * ncol(obj_filtered) / ncol(obj),

    nGenes = nrow(obj),
    nMitoFeaturesMatched = length(mt_in_object),
    MitoMethod = mt_method,

    Median_nCount_before = safe_median(before_md$nCount_Spatial),
    Median_nCount_after = safe_median(after_md$nCount_Spatial),

    Median_nFeature_before = safe_median(before_md$nFeature_Spatial),
    Median_nFeature_after = safe_median(after_md$nFeature_Spatial),

    Median_percent_mt_after =
      safe_median(after_md$percent.mt),

    Q95_percent_mt_after =
      safe_quantile(after_md$percent.mt, 0.95)
  )

  # Spot-level audit
  before_md[, Retained := Barcode %in% keep]
  before_md[, SampleID := sample_id]
  before_md[, DiseaseStatus := manifest$DiseaseStatus[i]]
  before_md[, TissueSite := manifest$TissueSite[i]]

  spot_qc_list[[sample_id]] <- before_md[
    ,
    .(
      SampleID,
      DiseaseStatus,
      TissueSite,
      Barcode,
      nCount_Spatial,
      nFeature_Spatial,
      percent.mt,
      Retained
    )
  ]

  # ---------------------------------------------------------------------------
  # 4d. Spatial retention map
  # ---------------------------------------------------------------------------

  obj$QC_status <- ifelse(
    colnames(obj) %in% keep,
    "Retained",
    "Removed"
  )

  ok <- tryCatch({

    p <- SpatialDimPlot(
      obj,
      group.by = "QC_status",
      images = "slice",
      pt.size.factor = 1.6
    ) +
      ggtitle(
        paste0(
          sample_id,
          " — minimal QC retention"
        )
      )

    ggsave(
      file.path(
        PLOT_DIR,
        paste0(sample_id, "_spatial_QC_retention.png")
      ),
      p,
      width = 5.8,
      height = 5.2,
      dpi = 300
    )

    TRUE

  }, error = function(e) {

    warning(
      sample_id,
      ": retention spatial plot failed: ",
      conditionMessage(e)
    )

    FALSE
  })

  plot_status_list[[sample_id]] <- data.table(
    SampleID = sample_id,
    RetentionPlotCreated = ok
  )
}

object_summary <- rbindlist(object_summary_list, fill = TRUE)
spot_qc <- rbindlist(spot_qc_list, fill = TRUE)
plot_status <- rbindlist(plot_status_list, fill = TRUE)

object_summary[, SampleOrder := match(SampleID, sample_order)]
setorder(object_summary, SampleOrder)

fwrite(
  object_summary,
  file.path(TABLE_DIR, "GSE225857_minimal_QC_filter_summary.tsv"),
  sep = "\t"
)

fwrite(
  spot_qc,
  file.path(TABLE_DIR, "GSE225857_spot_retention_audit.tsv.gz"),
  sep = "\t"
)

fwrite(
  plot_status,
  file.path(TABLE_DIR, "GSE225857_QC_retention_plot_status.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 5. Dataset-level QC plots
# ------------------------------------------------------------------------------

plot_summary <- copy(object_summary)
plot_summary[, SampleID := factor(SampleID, levels = sample_order)]

p_retention <- ggplot(
  plot_summary,
  aes(x = SampleID, y = pctSpots_retained)
) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 95, linetype = 2) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(
    x = NULL,
    y = "Spots retained (%)",
    title = "GSE225857 minimal spatial QC retention",
    subtitle = paste0(
      "Retain in-tissue spots with nCount >= ",
      MIN_COUNT,
      " and nFeature >= ",
      MIN_FEATURE
    )
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

ggsave(
  file.path(PLOT_DIR, "GSE225857_minimal_QC_retention_summary.png"),
  p_retention,
  width = 8.0,
  height = 4.6,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 6. Human-readable report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "GSE225857_M5_2_0b_feature_annotation_QC_filter_report.txt"
)

sink(report_file)

cat("GSE225857 M5.2.0b — FEATURE ANNOTATION + MINIMAL QC FILTER\n")
cat("==========================================================\n\n")

cat("FROZEN QC RULE\n")
cat("nCount_Spatial >= ", MIN_COUNT, "\n", sep = "")
cat("nFeature_Spatial >= ", MIN_FEATURE, "\n", sep = "")
cat("No upper cutoff.\n")
cat("No normalization in this step.\n\n")

cat("FEATURE ANNOTATION AUDIT\n")
print(feature_audit)
cat("\n")

cat("QC FILTER SUMMARY\n")
print(object_summary)
cat("\n")

cat("INTERPRETATION\n")
cat("- Minimal filtering is used only to remove very low-complexity in-tissue spots.\n")
cat("- No upper UMI/gene cutoff is applied because Visium spots contain multiple cells.\n")
cat("- Mitochondrial QC is included only if mitochondrial features can be identified\n")
cat("  directly from the supplied feature annotation or object rownames.\n")
cat("- If mitochondrial genes remain unavailable, percent.mt is left as NA rather\n")
cat("  than forcing external gene-ID remapping at this stage.\n")
cat("- Cross-slide depth differences must be handled during the next normalization step.\n\n")

cat("NEXT STEP\n")
cat("Use the QC-filtered objects for slide-aware normalization and subsequent\n")
cat("All-9-SE spatial inference, with SE5 and SE7 as the two primary targets.\n")

sink()

message("M5.2.0b complete.")
message("Report: ", report_file)
message("Filtered objects: ", OBJ_DIR)
message("Feature audit: ",
        file.path(TABLE_DIR, "GSE225857_feature_annotation_audit.tsv"))
message("QC summary: ",
        file.path(TABLE_DIR, "GSE225857_minimal_QC_filter_summary.tsv"))
