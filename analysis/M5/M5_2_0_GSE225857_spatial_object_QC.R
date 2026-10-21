#!/usr/bin/env Rscript

# ==============================================================================
# M5.2 pilot — GSE225857 spatial object construction + QC
# FIX: type-stable grouped medians for data.table
#
# Input:
#   ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/GSE225857
#
# Output:
#   ./SE_metastasis/results/01_panCancer_LM/
#     M5_liver_associated_common_SE/M5_2_spatial/
#     GSE225857/M5_2_0_object_QC
#
# Purpose:
#   1) Build one Seurat spatial object per Visium slide.
#   2) Audit matrix ↔ spatial-barcode alignment.
#   3) Compute basic spot-level QC metrics.
#   4) Save unnormalized, in-tissue spatial objects.
#   5) Do NOT apply aggressive filtering or normalization yet.
#
# Frozen cohort:
#   C1_PT, C2_PT, C3_PT, C4_PT = CRC primary
#   L1_LM, L2_LM               = CRC liver metastasis
#   All 6 slides are unpaired.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(data.table)
})

set.seed(20260828)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

IN_DIR <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE225857"
)

MANIFEST_FILE <- file.path(
  IN_DIR, "manifest", "GSE225857_spatial_manifest.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_0_object_QC"
)

OBJ_DIR <- file.path(OUT_DIR, "objects")
TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(OBJ_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(MANIFEST_FILE)) {
  stop("Missing manifest: ", MANIFEST_FILE)
}

# ------------------------------------------------------------------------------
# 1. Read manifest
# ------------------------------------------------------------------------------

manifest <- fread(MANIFEST_FILE)

required_manifest_cols <- c(
  "SampleID", "Dataset", "GSM", "PatientID",
  "CancerType", "DiseaseStatus", "TissueSite",
  "MatrixDir", "SpatialDir", "Complete"
)

missing_cols <- setdiff(required_manifest_cols, names(manifest))
if (length(missing_cols) > 0) {
  stop("Manifest missing columns: ", paste(missing_cols, collapse = ", "))
}

manifest <- manifest[Complete == TRUE]

sample_order <- c("C1_PT", "C2_PT", "C3_PT", "C4_PT", "L1_LM", "L2_LM")
manifest[, SampleOrder := match(SampleID, sample_order)]
setorder(manifest, SampleOrder)

if (!identical(manifest$SampleID, sample_order)) {
  warning(
    "Manifest sample order/content differs from expected frozen cohort.\n",
    "Observed: ", paste(manifest$SampleID, collapse = ", ")
  )
}

# ------------------------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------------------------

safe_quantile <- function(x, p) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, probs = p, na.rm = TRUE, names = FALSE))
}

# data.table requires each grouped result column to have the same type.
# median(integer_vector) can return integer for some groups and double for others,
# so always coerce grouped medians to numeric/double.
safe_median <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
}

read_spatial_sample <- function(sample_row) {

  sample_id <- sample_row$SampleID
  matrix_dir <- file.path(IN_DIR, sample_row$MatrixDir)
  spatial_dir <- file.path(IN_DIR, sample_row$SpatialDir)

  if (!dir.exists(matrix_dir)) stop(sample_id, ": missing matrix dir: ", matrix_dir)
  if (!dir.exists(spatial_dir)) stop(sample_id, ": missing spatial dir: ", spatial_dir)

  # ---------------------------------------------------------------------------
  # Read 10x matrix
  # ---------------------------------------------------------------------------

  counts <- Read10X(
    data.dir = matrix_dir,
    gene.column = 2,
    unique.features = TRUE
  )

  # Read10X may return a list when multiple feature types are present.
  if (is.list(counts)) {
    if ("Gene Expression" %in% names(counts)) {
      counts <- counts[["Gene Expression"]]
    } else {
      message(
        sample_id,
        ": Read10X returned multiple feature types; using first element: ",
        names(counts)[1]
      )
      counts <- counts[[1]]
    }
  }

  matrix_barcodes <- colnames(counts)

  # ---------------------------------------------------------------------------
  # Read spatial image + in-tissue coordinates
  # Use low-resolution image for compact QC objects.
  # ---------------------------------------------------------------------------

  image <- Read10X_Image(
    image.dir = spatial_dir,
    image.name = "tissue_lowres_image.png",
    filter.matrix = TRUE
  )

  image_barcodes <- Cells(image)
  common_barcodes <- intersect(matrix_barcodes, image_barcodes)

  if (length(common_barcodes) == 0) {
    stop(sample_id, ": zero overlap between matrix barcodes and spatial image barcodes.")
  }

  # Keep only spots that are both in expression matrix and in-tissue spatial data.
  counts <- counts[, common_barcodes, drop = FALSE]
  image <- image[common_barcodes]

  # ---------------------------------------------------------------------------
  # Build Seurat object
  # ---------------------------------------------------------------------------

  obj <- CreateSeuratObject(
    counts = counts,
    assay = "Spatial",
    project = paste0("GSE225857_", sample_id),
    min.cells = 0,
    min.features = 0
  )

  DefaultAssay(image) <- "Spatial"
  obj[["slice"]] <- image

  # Frozen metadata
  obj$Dataset <- sample_row$Dataset
  obj$GSM <- sample_row$GSM
  obj$SampleID <- sample_row$SampleID
  obj$PatientID <- sample_row$PatientID
  obj$CancerType <- sample_row$CancerType
  obj$DiseaseStatus <- sample_row$DiseaseStatus
  obj$TissueSite <- sample_row$TissueSite
  obj$Paired_PT_LM <- FALSE

  # Mitochondrial percentage.
  # With gene.column=2, human mitochondrial symbols are expected as MT-*.
  mt_features <- grep("^MT-", rownames(obj), value = TRUE)

  if (length(mt_features) > 0) {
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  } else {
    obj$percent.mt <- NA_real_
  }

  # ---------------------------------------------------------------------------
  # Alignment audit
  # ---------------------------------------------------------------------------

  audit <- data.table(
    SampleID = sample_id,
    nGenes = nrow(obj),
    nMatrixBarcodes = length(matrix_barcodes),
    nInTissueImageBarcodes = length(image_barcodes),
    nCommonInTissueBarcodes = length(common_barcodes),
    nMatrixOnly = length(setdiff(matrix_barcodes, image_barcodes)),
    nImageOnly = length(setdiff(image_barcodes, matrix_barcodes)),
    BarcodeOverlapFraction_ofImage =
      length(common_barcodes) / max(1, length(image_barcodes)),
    nMitoGenes = length(mt_features)
  )

  list(object = obj, audit = audit)
}

# ------------------------------------------------------------------------------
# 3. Build all six objects
# ------------------------------------------------------------------------------

objects <- list()
alignment_audit <- list()

for (i in seq_len(nrow(manifest))) {

  row <- manifest[i]

  message(
    "[", i, "/", nrow(manifest), "] ",
    "Building ", row$SampleID,
    " (", row$DiseaseStatus, ")"
  )

  ans <- read_spatial_sample(row)

  obj <- ans$object
  objects[[row$SampleID]] <- obj
  alignment_audit[[row$SampleID]] <- ans$audit

  saveRDS(
    obj,
    file.path(OBJ_DIR, paste0(row$SampleID, "_spatial_raw_inTissue.rds")),
    compress = FALSE
  )
}

alignment_audit <- rbindlist(alignment_audit, use.names = TRUE, fill = TRUE)

fwrite(
  alignment_audit,
  file.path(TABLE_DIR, "GSE225857_matrix_spatial_alignment_audit.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 4. Spot-level QC table
# ------------------------------------------------------------------------------

qc_spots <- rbindlist(
  lapply(names(objects), function(sample_id) {

    obj <- objects[[sample_id]]
    md <- as.data.table(obj[[]], keep.rownames = "Barcode")

    ncount_col <- grep("^nCount_Spatial$", names(md), value = TRUE)
    nfeature_col <- grep("^nFeature_Spatial$", names(md), value = TRUE)

    if (length(ncount_col) != 1 || length(nfeature_col) != 1) {
      stop(sample_id, ": cannot identify nCount_Spatial/nFeature_Spatial.")
    }

    md[, .(
      Dataset,
      SampleID,
      PatientID,
      CancerType,
      DiseaseStatus,
      TissueSite,
      Barcode,
      nCount_Spatial = get(ncount_col),
      nFeature_Spatial = get(nfeature_col),
      percent.mt
    )]
  }),
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  qc_spots,
  file.path(TABLE_DIR, "GSE225857_spot_level_QC.tsv.gz"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 5. Slide-level QC summary
# ------------------------------------------------------------------------------

qc_summary <- qc_spots[
  ,
  .(
    nSpots = .N,

    Median_nCount = safe_median(nCount_Spatial),
    Q05_nCount = safe_quantile(nCount_Spatial, 0.05),
    Q25_nCount = safe_quantile(nCount_Spatial, 0.25),
    Q75_nCount = safe_quantile(nCount_Spatial, 0.75),
    Q95_nCount = safe_quantile(nCount_Spatial, 0.95),

    Median_nFeature = safe_median(nFeature_Spatial),
    Q05_nFeature = safe_quantile(nFeature_Spatial, 0.05),
    Q25_nFeature = safe_quantile(nFeature_Spatial, 0.25),
    Q75_nFeature = safe_quantile(nFeature_Spatial, 0.75),
    Q95_nFeature = safe_quantile(nFeature_Spatial, 0.95),

    Median_percent_mt =
      safe_median(percent.mt),
    Q95_percent_mt =
      if (all(is.na(percent.mt))) NA_real_ else safe_quantile(percent.mt, 0.95)
  ),
  by = .(
    Dataset,
    SampleID,
    PatientID,
    CancerType,
    DiseaseStatus,
    TissueSite
  )
]

qc_summary[, SampleOrder := match(SampleID, sample_order)]
setorder(qc_summary, SampleOrder)

fwrite(
  qc_summary,
  file.path(TABLE_DIR, "GSE225857_slide_level_QC_summary.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 6. Descriptive QC flags
#
# IMPORTANT:
# These flags are diagnostic only. No spots are removed in this script.
# Thresholds are deliberately simple and broad:
#   low complexity: nFeature < 200 OR nCount < 500
#   very high mitochondrial fraction: percent.mt > 30
#
# Before final filtering, inspect slide-specific distributions and spatial maps.
# ------------------------------------------------------------------------------

qc_spots[
  ,
  LowComplexityFlag := nFeature_Spatial < 200 | nCount_Spatial < 500
]

qc_spots[
  ,
  HighMitoFlag := fifelse(
    is.na(percent.mt),
    FALSE,
    percent.mt > 30
  )
]

qc_flag_summary <- qc_spots[
  ,
  .(
    nSpots = .N,
    nLowComplexity = sum(LowComplexityFlag),
    pctLowComplexity = 100 * mean(LowComplexityFlag),
    nHighMito = sum(HighMitoFlag),
    pctHighMito = 100 * mean(HighMitoFlag)
  ),
  by = .(SampleID, DiseaseStatus)
]

qc_flag_summary[, SampleOrder := match(SampleID, sample_order)]
setorder(qc_flag_summary, SampleOrder)

fwrite(
  qc_flag_summary,
  file.path(TABLE_DIR, "GSE225857_descriptive_QC_flags.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 7. QC plots
# ------------------------------------------------------------------------------

plot_dt <- copy(qc_spots)
plot_dt[, SampleID := factor(SampleID, levels = sample_order)]

# 7a. nCount
p_count <- ggplot(
  plot_dt,
  aes(x = SampleID, y = nCount_Spatial)
) +
  geom_violin(scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  labs(
    x = NULL,
    y = "UMI counts per in-tissue spot",
    title = "GSE225857 spatial QC — nCount"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

ggsave(
  file.path(PLOT_DIR, "GSE225857_QC_nCount_violin.png"),
  p_count, width = 8.5, height = 4.8, dpi = 320
)

# 7b. nFeature
p_feature <- ggplot(
  plot_dt,
  aes(x = SampleID, y = nFeature_Spatial)
) +
  geom_violin(scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  labs(
    x = NULL,
    y = "Detected genes per in-tissue spot",
    title = "GSE225857 spatial QC — nFeature"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

ggsave(
  file.path(PLOT_DIR, "GSE225857_QC_nFeature_violin.png"),
  p_feature, width = 8.5, height = 4.8, dpi = 320
)

# 7c. Count-feature relationship
p_scatter <- ggplot(
  plot_dt,
  aes(x = nCount_Spatial, y = nFeature_Spatial)
) +
  geom_point(alpha = 0.18, size = 0.6) +
  facet_wrap(~SampleID, scales = "free", ncol = 3) +
  labs(
    x = "UMI counts",
    y = "Detected genes",
    title = "GSE225857 spatial QC — count/feature relationship"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank())

ggsave(
  file.path(PLOT_DIR, "GSE225857_QC_count_feature_scatter.png"),
  p_scatter, width = 10.5, height = 7.0, dpi = 320
)

# 7d. Mitochondrial fraction, if available
if (!all(is.na(plot_dt$percent.mt))) {

  p_mt <- ggplot(
    plot_dt,
    aes(x = SampleID, y = percent.mt)
  ) +
    geom_violin(scale = "width", trim = TRUE) +
    geom_boxplot(width = 0.15, outlier.shape = NA) +
    labs(
      x = NULL,
      y = "Mitochondrial reads (%)",
      title = "GSE225857 spatial QC — mitochondrial fraction"
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(angle = 30, hjust = 1)
    )

  ggsave(
    file.path(PLOT_DIR, "GSE225857_QC_percent_mt_violin.png"),
    p_mt, width = 8.5, height = 4.8, dpi = 320
  )
}

# ------------------------------------------------------------------------------
# 8. Spatial QC maps
# ------------------------------------------------------------------------------

spatial_plot_status <- list()

for (sample_id in names(objects)) {

  obj <- objects[[sample_id]]

  out_png <- file.path(
    PLOT_DIR,
    paste0(sample_id, "_spatial_QC_nCount_nFeature.png")
  )

  ok <- tryCatch({

    p <- SpatialFeaturePlot(
      object = obj,
      features = c("nCount_Spatial", "nFeature_Spatial"),
      images = "slice",
      alpha = c(0.1, 1),
      pt.size.factor = 1.6,
      ncol = 2
    )

    ggsave(
      out_png,
      p,
      width = 9.5,
      height = 4.8,
      dpi = 300
    )

    TRUE

  }, error = function(e) {

    warning(
      sample_id,
      ": SpatialFeaturePlot failed: ",
      conditionMessage(e)
    )

    FALSE
  })

  spatial_plot_status[[sample_id]] <- data.table(
    SampleID = sample_id,
    SpatialQCPlotCreated = ok
  )
}

spatial_plot_status <- rbindlist(spatial_plot_status)

fwrite(
  spatial_plot_status,
  file.path(TABLE_DIR, "GSE225857_spatial_QC_plot_status.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 9. Save compact object index
# ------------------------------------------------------------------------------

object_index <- manifest[
  ,
  .(
    Dataset,
    GSM,
    SampleID,
    PatientID,
    CancerType,
    DiseaseStatus,
    TissueSite
  )
]

object_index[
  ,
  ObjectFile := file.path(
    "objects",
    paste0(SampleID, "_spatial_raw_inTissue.rds")
  )
]

object_index[
  ,
  nSpots := qc_summary$nSpots[
    match(SampleID, qc_summary$SampleID)
  ]
]

object_index[
  ,
  nGenes := alignment_audit$nGenes[
    match(SampleID, alignment_audit$SampleID)
  ]
]

fwrite(
  object_index,
  file.path(TABLE_DIR, "GSE225857_spatial_object_index.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 10. Human-readable report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "GSE225857_M5_2_0_object_QC_report.txt"
)

sink(report_file)

cat("GSE225857 M5.2 PILOT — SPATIAL OBJECT + QC REPORT\n")
cat("=================================================\n\n")

cat("INPUT\n")
cat(IN_DIR, "\n\n")

cat("COHORT\n")
print(
  manifest[
    ,
    .(
      SampleID,
      GSM,
      PatientID,
      CancerType,
      DiseaseStatus,
      TissueSite
    )
  ]
)
cat("\n")

cat("IMPORTANT DESIGN NOTE\n")
cat("- 4 CRC primary slides and 2 CRC liver-metastasis slides.\n")
cat("- All six slides are unpaired.\n")
cat("- Only in-tissue spots are retained in the saved objects.\n")
cat("- No normalization is performed here.\n")
cat("- No QC filtering is applied here.\n")
cat("- Descriptive QC flags are for inspection only.\n\n")

cat("MATRIX / SPATIAL ALIGNMENT AUDIT\n")
print(alignment_audit)
cat("\n")

cat("SLIDE-LEVEL QC SUMMARY\n")
print(qc_summary)
cat("\n")

cat("DESCRIPTIVE QC FLAGS\n")
print(qc_flag_summary)
cat("\n")

cat("SPATIAL QC PLOT STATUS\n")
print(spatial_plot_status)
cat("\n")

cat("NEXT STEP\n")
cat("After reviewing these QC outputs, freeze spot-retention rules and then\n")
cat("proceed to normalization / spatial SE inference. All-9-SE will remain\n")
cat("the background landscape, with SE5 and SE7 as the two primary targets.\n")

sink()

message("GSE225857 object construction + QC complete.")
message("Report: ", report_file)
message("QC table: ",
        file.path(TABLE_DIR, "GSE225857_slide_level_QC_summary.tsv"))
message("Objects: ", OBJ_DIR)
