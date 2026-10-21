#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.1 — GSE225857 Spatial EcoTyper deconvolution + All-9-SE landscape
# REVISION: fixed data.table ordering and free-facet coordinate plotting
#
# Script:
#   M5_2_1_GSE225857_SE_deconvolution_landscape.R
#
# INPUT
#   QC-filtered spatial objects from:
#   ./SE_metastasis/results/01_panCancer_LM/
#     M5_liver_associated_common_SE/M5_2_spatial/GSE225857/
#     M5_2_0b_feature_annotation_QC_filter/objects/
#
# OUTPUT
#   ./SE_metastasis/results/01_panCancer_LM/
#     M5_liver_associated_common_SE/M5_2_spatial/GSE225857/
#     M5_2_1_SE_deconvolution_landscape/
#
# BIOLOGICAL DESIGN
#   - All 9 SEs remain the spatial background landscape.
#   - SE5 and SE7 are the two primary biological targets.
#   - GSE225857 contains 4 CRC PT slides and 2 CRC LM slides; all are unpaired.
#   - Spots are NOT treated as independent biological replicates for PT-vs-LM
#     inference. This script performs slide-level descriptive summaries only.
#
# METHOD
#   For each slide independently:
#     QC-filtered raw counts
#       -> log2(CPM + 1)
#       -> SpatialEcoTyper::DeconvoluteSE(scale = TRUE)
#       -> spot-level NonSE + SE1-SE9 fractions
#
#   This follows the Spatial EcoTyper Visium framework in which each Visium
#   sample is deconvoluted separately after within-slide expression
#   normalization/scaling.
#
#   Two abundance representations are retained:
#
#   1) Official deconvolution fraction
#      NonSE + SE1-SE9 sum to 1 at each spot.
#
#   2) SE-only composition
#      SE1-SE9 are renormalized to sum to 1 after removing NonSE.
#      This is retained specifically to connect the spatial analysis to the
#      earlier M0-M4 9-SE compositional framework.
#
#   Sample-level aggregation:
#     - Official primary summary:
#         cell-number-weighted mean using SpatialEcoTyper::InferNCells()
#     - Unweighted mean:
#         retained as a sensitivity/descriptive summary
#
# IMPORTANT
#   - No spatial smoothing is used for quantitative summaries.
#   - No spot-level P values are calculated.
#   - No new SE screening is performed.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(SpatialEcoTyper)
  library(Matrix)
  library(data.table)
  library(ggplot2)
})

set.seed(20260828)

# ------------------------------------------------------------------------------
# 0. Paths and frozen settings
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

STD_DIR <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE225857"
)

MANIFEST_FILE <- file.path(
  STD_DIR, "manifest", "GSE225857_spatial_manifest.tsv"
)

INPUT_OBJ_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_0b_feature_annotation_QC_filter",
  "objects"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_1_SE_deconvolution_landscape"
)

OBJ_DIR <- file.path(OUT_DIR, "objects")
TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
SPATIAL_PLOT_DIR <- file.path(PLOT_DIR, "spatial_maps")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(OBJ_DIR, TABLE_DIR, PLOT_DIR, SPATIAL_PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (!file.exists(MANIFEST_FILE)) stop("Missing manifest: ", MANIFEST_FILE)

SE_LEVELS <- paste0("SE", 1:9)
MODEL_OUTPUT_LEVELS <- c("NonSE", SE_LEVELS)
FOCUS_SE <- c("SE5", "SE7")

NCORES <- 4L
NSAMPLE_PER_RUN <- 500L

sample_order <- c(
  "C1_PT", "C2_PT", "C3_PT", "C4_PT",
  "L1_LM", "L2_LM"
)

# ------------------------------------------------------------------------------
# 1. Package / model audit
# ------------------------------------------------------------------------------

set_version <- as.character(packageVersion("SpatialEcoTyper"))

if (!exists("DeconvoluteSE", where = asNamespace("SpatialEcoTyper"), inherits = FALSE)) {
  stop("SpatialEcoTyper::DeconvoluteSE is not available in the installed package.")
}

if (!exists("InferNCells", where = asNamespace("SpatialEcoTyper"), inherits = FALSE)) {
  stop("SpatialEcoTyper::InferNCells is not available in the installed package.")
}

if (set_version != "1.0.3") {
  warning(
    "Installed SpatialEcoTyper version is ", set_version,
    "; M0-M4 used version 1.0.3. Analysis will continue, but record this difference."
  )
}

default_W_file <- file.path(
  system.file("extdata", package = "SpatialEcoTyper"),
  "Bulk_SE_Recovery_W.rds"
)

if (!file.exists(default_W_file)) {
  stop("Default SpatialEcoTyper bulk/Visium recovery model not found: ", default_W_file)
}

default_W <- readRDS(default_W_file)
model_genes <- unique(gsub("_.*", "", rownames(default_W)))

# ------------------------------------------------------------------------------
# 2. Manifest
# ------------------------------------------------------------------------------

manifest <- fread(MANIFEST_FILE)
manifest <- manifest[Complete == TRUE]
manifest[, SampleOrder := match(SampleID, sample_order)]
setorder(manifest, SampleOrder)

if (!all(sample_order %in% manifest$SampleID)) {
  stop(
    "Frozen GSE225857 sample set is incomplete. Observed: ",
    paste(manifest$SampleID, collapse = ", ")
  )
}

manifest <- manifest[match(sample_order, SampleID)]

# ------------------------------------------------------------------------------
# 3. Helpers
# ------------------------------------------------------------------------------

safe_median <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
}

safe_mean <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(mean(x, na.rm = TRUE))
}

safe_quantile <- function(x, p) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, probs = p, na.rm = TRUE, names = FALSE))
}

get_counts <- function(obj, assay = "Spatial") {

  if (!assay %in% Assays(obj)) {
    stop("Assay '", assay, "' was not found.")
  }

  assay_obj <- obj[[assay]]

  if (inherits(assay_obj, "Assay5")) {
    x <- SeuratObject::LayerData(
      object = obj,
      assay = assay,
      layer = "counts"
    )
  } else {
    x <- Seurat::GetAssayData(
      object = obj,
      assay = assay,
      slot = "counts"
    )
  }

  x
}

log2_cpm <- function(counts) {

  lib_size <- Matrix::colSums(counts)

  if (any(!is.finite(lib_size)) || any(lib_size <= 0)) {
    stop("At least one spot has a zero/non-finite library size.")
  }

  scale_vec <- 1e6 / lib_size

  cpm <- counts %*% Matrix::Diagonal(
    x = as.numeric(scale_vec)
  )

  # log2(CPM + 1), preserving sparsity
  out <- log1p(cpm) / log(2)

  rownames(out) <- rownames(counts)
  colnames(out) <- colnames(counts)

  out
}

orient_sefracs <- function(sefracs, spot_names) {

  sefracs <- as.matrix(sefracs)

  # Expected official orientation: spots x SEs.
  if (
    nrow(sefracs) == length(spot_names) &&
    all(spot_names %in% rownames(sefracs))
  ) {
    sefracs <- sefracs[spot_names, , drop = FALSE]
    return(sefracs)
  }

  # Defensive fallback if returned transposed.
  if (
    ncol(sefracs) == length(spot_names) &&
    all(spot_names %in% colnames(sefracs))
  ) {
    sefracs <- t(sefracs)
    sefracs <- sefracs[spot_names, , drop = FALSE]
    return(sefracs)
  }

  stop(
    "Could not align DeconvoluteSE output to Visium spot barcodes. ",
    "Output dimensions: ", paste(dim(sefracs), collapse = " x "),
    "; expected ", length(spot_names), " spots."
  )
}

normalize_se_only <- function(sefracs) {

  missing_se <- setdiff(SE_LEVELS, colnames(sefracs))
  if (length(missing_se) > 0) {
    stop(
      "DeconvoluteSE output is missing: ",
      paste(missing_se, collapse = ", ")
    )
  }

  x <- sefracs[, SE_LEVELS, drop = FALSE]
  denom <- rowSums(x)

  out <- matrix(
    NA_real_,
    nrow = nrow(x),
    ncol = ncol(x),
    dimnames = dimnames(x)
  )

  ok <- is.finite(denom) & denom > 0
  out[ok, ] <- x[ok, , drop = FALSE] / denom[ok]

  out
}

read_spatial_coords <- function(sample_id, spatial_dir_relative, keep_barcodes) {

  coord_file <- file.path(
    STD_DIR,
    spatial_dir_relative,
    "tissue_positions_list.csv"
  )

  if (!file.exists(coord_file)) {
    stop(sample_id, ": missing coordinate file: ", coord_file)
  }

  coord <- fread(
    coord_file,
    header = FALSE,
    sep = ",",
    data.table = TRUE,
    showProgress = FALSE
  )

  if (ncol(coord) < 6) {
    stop(sample_id, ": tissue_positions_list.csv has fewer than 6 columns.")
  }

  coord <- coord[, 1:6]
  setnames(
    coord,
    c(
      "Barcode", "InTissue",
      "ArrayRow", "ArrayCol",
      "ImageRow", "ImageCol"
    )
  )

  # Defensive handling for files that unexpectedly contain a header.
  if (nrow(coord) > 0 && tolower(as.character(coord$Barcode[1])) %in% c("barcode", "barcodes")) {
    coord <- coord[-1]
  }

  coord <- coord[Barcode %in% keep_barcodes]

  coord[, ImageRow := as.numeric(ImageRow)]
  coord[, ImageCol := as.numeric(ImageCol)]
  coord[, X := ImageCol]
  coord[, Y := -ImageRow]

  coord
}

extract_ncells <- function(x, spot_names) {

  if (is.matrix(x) || is.data.frame(x)) {
    x <- as.data.frame(x)

    if (ncol(x) == 1) {
      v <- as.numeric(x[[1]])
      names(v) <- rownames(x)
      x <- v
    } else {
      stop("InferNCells returned a multi-column object that could not be interpreted.")
    }
  }

  x <- as.numeric(x) |>
    setNames(names(x))

  # If names were lost by coercion, restore by length.
  if (is.null(names(x)) || all(is.na(names(x))) || all(names(x) == "")) {
    if (length(x) != length(spot_names)) {
      stop("InferNCells output length does not match spot count.")
    }
    names(x) <- spot_names
  }

  if (!all(spot_names %in% names(x))) {
    # Some package versions may return an unnamed integer vector.
    if (length(x) == length(spot_names)) {
      names(x) <- spot_names
    } else {
      stop("InferNCells output could not be aligned to spot names.")
    }
  }

  x[spot_names]
}

weighted_fraction <- function(sefracs, weights) {

  if (length(weights) != nrow(sefracs)) {
    stop("Weight length does not match number of spots.")
  }

  w <- as.numeric(weights)
  if (any(!is.finite(w)) || sum(w) <= 0) {
    stop("Invalid inferred cell-number weights.")
  }

  ans <- colSums(sefracs * w) / sum(w)

  # Numerical renormalization
  ans <- ans / sum(ans)
  ans
}

unweighted_fraction <- function(sefracs) {
  ans <- colMeans(sefracs, na.rm = TRUE)
  ans <- ans / sum(ans)
  ans
}

# ------------------------------------------------------------------------------
# 4. Per-slide deconvolution
# ------------------------------------------------------------------------------

spot_tables <- list()
sample_official_weighted <- list()
sample_official_unweighted <- list()
sample_seonly_weighted <- list()
sample_seonly_unweighted <- list()
deconv_audit_list <- list()
coords_list <- list()
focus_he_plot_status <- list()

for (i in seq_len(nrow(manifest))) {

  sample_id <- manifest$SampleID[i]
  status <- manifest$DiseaseStatus[i]

  message(
    "\n[", i, "/", nrow(manifest), "] ",
    sample_id, " (", status, ")"
  )

  obj_file <- file.path(
    INPUT_OBJ_DIR,
    paste0(sample_id, "_spatial_QCfiltered_inTissue.rds")
  )

  if (!file.exists(obj_file)) {
    stop("Missing QC-filtered object: ", obj_file)
  }

  obj <- readRDS(obj_file)
  counts <- get_counts(obj, assay = "Spatial")

  # Keep only non-empty genes.
  detected_gene <- Matrix::rowSums(counts) > 0
  counts <- counts[detected_gene, , drop = FALSE]

  n_model_overlap <- sum(rownames(counts) %in% model_genes)

  if (n_model_overlap < 50) {
    stop(
      sample_id,
      ": only ", n_model_overlap,
      " genes overlap the default SpatialEcoTyper Visium/bulk model. ",
      "Check gene identifiers before continuing."
    )
  }

  message(
    "  spots = ", ncol(counts),
    "; detected genes = ", nrow(counts),
    "; model overlap = ", n_model_overlap
  )

  # ---------------------------------------------------------------------------
  # 4a. Slide-wise log2 CPM
  # ---------------------------------------------------------------------------

  normdat <- log2_cpm(counts)

  # ---------------------------------------------------------------------------
  # 4b. Official Spatial EcoTyper deconvolution
  # ---------------------------------------------------------------------------

  t0 <- Sys.time()

  sefracs <- SpatialEcoTyper::DeconvoluteSE(
    dat = normdat,
    scale = TRUE,
    nsample.per.run = NSAMPLE_PER_RUN,
    sum2one = TRUE,
    ncores = NCORES
  )

  elapsed_min <- as.numeric(
    difftime(Sys.time(), t0, units = "mins")
  )

  sefracs <- orient_sefracs(
    sefracs,
    spot_names = colnames(normdat)
  )

  missing_output <- setdiff(
    MODEL_OUTPUT_LEVELS,
    colnames(sefracs)
  )

  if (length(missing_output) > 0) {
    stop(
      sample_id,
      ": expected model outputs missing: ",
      paste(missing_output, collapse = ", "),
      "\nObserved columns: ",
      paste(colnames(sefracs), collapse = ", ")
    )
  }

  sefracs <- sefracs[, MODEL_OUTPUT_LEVELS, drop = FALSE]

  row_sum <- rowSums(sefracs)
  max_sum_deviation <- max(abs(row_sum - 1), na.rm = TRUE)

  if (max_sum_deviation > 1e-5) {
    warning(
      sample_id,
      ": maximum spot-level sum-to-one deviation = ",
      signif(max_sum_deviation, 4)
    )
  }

  # ---------------------------------------------------------------------------
  # 4c. SE-only 9-SE composition
  # ---------------------------------------------------------------------------

  seonly <- normalize_se_only(sefracs)

  dominant_idx <- max.col(
    seonly,
    ties.method = "first"
  )

  dominant_se <- SE_LEVELS[dominant_idx]
  dominant_se[!is.finite(rowSums(seonly))] <- NA_character_

  # ---------------------------------------------------------------------------
  # 4d. Infer relative cell number per spot and aggregate to slide level
  # ---------------------------------------------------------------------------

  ncells_raw <- SpatialEcoTyper::InferNCells(normdat)
  ncells <- extract_ncells(
    ncells_raw,
    spot_names = rownames(sefracs)
  )

  off_w <- weighted_fraction(sefracs, ncells)
  off_u <- unweighted_fraction(sefracs)

  seonly_w <- off_w[SE_LEVELS]
  seonly_w <- seonly_w / sum(seonly_w)

  seonly_u <- off_u[SE_LEVELS]
  seonly_u <- seonly_u / sum(seonly_u)

  sample_official_weighted[[sample_id]] <- off_w
  sample_official_unweighted[[sample_id]] <- off_u
  sample_seonly_weighted[[sample_id]] <- seonly_w
  sample_seonly_unweighted[[sample_id]] <- seonly_u

  # ---------------------------------------------------------------------------
  # 4e. Coordinates + spot table
  # ---------------------------------------------------------------------------

  coords <- read_spatial_coords(
    sample_id = sample_id,
    spatial_dir_relative = manifest$SpatialDir[i],
    keep_barcodes = rownames(sefracs)
  )

  coords_list[[sample_id]] <- coords

  spot_dt <- as.data.table(sefracs, keep.rownames = "Barcode")
  seonly_dt <- as.data.table(seonly, keep.rownames = "Barcode")

  setnames(
    seonly_dt,
    SE_LEVELS,
    paste0("SEonly_", SE_LEVELS)
  )

  spot_dt <- merge(
    spot_dt,
    seonly_dt,
    by = "Barcode",
    all.x = TRUE,
    sort = FALSE
  )

  spot_dt[, InferredNCells := as.numeric(ncells[Barcode])]
  spot_dt[, DominantSE := dominant_se[match(Barcode, rownames(sefracs))]]

  spot_dt[, Dataset := manifest$Dataset[i]]
  spot_dt[, SampleID := sample_id]
  spot_dt[, PatientID := manifest$PatientID[i]]
  spot_dt[, CancerType := manifest$CancerType[i]]
  spot_dt[, DiseaseStatus := status]
  spot_dt[, TissueSite := manifest$TissueSite[i]]

  spot_dt <- merge(
    spot_dt,
    coords[, .(
      Barcode,
      ArrayRow, ArrayCol,
      ImageRow, ImageCol,
      X, Y
    )],
    by = "Barcode",
    all.x = TRUE,
    sort = FALSE
  )

  spot_tables[[sample_id]] <- spot_dt

  # ---------------------------------------------------------------------------
  # 4f. Attach deconvolution result to Seurat metadata
  # ---------------------------------------------------------------------------

  md_add <- as.data.frame(
    cbind(
      sefracs,
      seonly
    )
  )

  colnames(md_add) <- c(
    paste0("SET_", MODEL_OUTPUT_LEVELS),
    paste0("SET9_", SE_LEVELS)
  )

  md_add$SET_DominantSE <- dominant_se
  md_add$SET_InferredNCells <- as.numeric(ncells[rownames(sefracs)])
  rownames(md_add) <- rownames(sefracs)

  obj <- AddMetaData(
    object = obj,
    metadata = md_add
  )

  saveRDS(
    obj,
    file.path(
      OBJ_DIR,
      paste0(sample_id, "_spatial_SEdeconvoluted.rds")
    ),
    compress = FALSE
  )

  # Save per-slide matrix separately
  saveRDS(
    list(
      official = sefracs,
      SEonly = seonly,
      inferred_ncells = ncells
    ),
    file.path(
      OBJ_DIR,
      paste0(sample_id, "_SE_deconvolution_matrices.rds")
    ),
    compress = FALSE
  )

  # ---------------------------------------------------------------------------
  # 4g. H&E overlay for SE5/SE7 — context visualization only
  # ---------------------------------------------------------------------------

  he_ok <- tryCatch({

    p_he <- SpatialFeaturePlot(
      object = obj,
      features = c("SET_SE5", "SET_SE7"),
      images = "slice",
      alpha = c(0.1, 1),
      pt.size.factor = 1.6,
      ncol = 2
    )

    ggsave(
      file.path(
        SPATIAL_PLOT_DIR,
        paste0(sample_id, "_SE5_SE7_HE_overlay.png")
      ),
      p_he,
      width = 9.5,
      height = 4.8,
      dpi = 300
    )

    TRUE

  }, error = function(e) {

    warning(
      sample_id,
      ": H&E SE5/SE7 overlay failed: ",
      conditionMessage(e)
    )

    FALSE
  })

  focus_he_plot_status[[sample_id]] <- data.table(
    SampleID = sample_id,
    FocusHEPlotCreated = he_ok
  )

  # ---------------------------------------------------------------------------
  # 4h. Audit
  # ---------------------------------------------------------------------------

  deconv_audit_list[[sample_id]] <- data.table(
    SampleID = sample_id,
    DiseaseStatus = status,
    nSpots = nrow(sefracs),
    nDetectedGenes = nrow(counts),
    nModelGenes = length(model_genes),
    nModelGeneOverlap = n_model_overlap,
    ModelGeneOverlapFraction = n_model_overlap / length(model_genes),
    DeconvRuntimeMinutes = elapsed_min,
    MaxAbsSpotSumDeviation = max_sum_deviation,
    MedianNonSE = safe_median(sefracs[, "NonSE"]),
    MedianSE5 = safe_median(sefracs[, "SE5"]),
    MedianSE7 = safe_median(sefracs[, "SE7"]),
    MedianInferredNCells = safe_median(ncells),
    MinInferredNCells = min(ncells, na.rm = TRUE),
    MaxInferredNCells = max(ncells, na.rm = TRUE)
  )

  rm(
    counts, normdat, sefracs, seonly,
    spot_dt, md_add, obj
  )
  gc()
}

# ------------------------------------------------------------------------------
# 5. Combine spot-level outputs
# ------------------------------------------------------------------------------

spot_all <- rbindlist(
  spot_tables,
  use.names = TRUE,
  fill = TRUE
)

spot_all[, SampleID := factor(SampleID, levels = sample_order)]

fwrite(
  spot_all,
  file.path(
    TABLE_DIR,
    "GSE225857_spot_SE_deconvolution.tsv.gz"
  ),
  sep = "\t"
)

deconv_audit <- rbindlist(
  deconv_audit_list,
  use.names = TRUE,
  fill = TRUE
)

deconv_audit[, SampleOrder := match(SampleID, sample_order)]
setorder(deconv_audit, SampleOrder)

fwrite(
  deconv_audit,
  file.path(
    TABLE_DIR,
    "GSE225857_SE_deconvolution_audit.tsv"
  ),
  sep = "\t"
)

focus_he_plot_status <- rbindlist(
  focus_he_plot_status,
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  focus_he_plot_status,
  file.path(
    TABLE_DIR,
    "GSE225857_SE5_SE7_HE_plot_status.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 6. Sample-level abundance tables
# ------------------------------------------------------------------------------

matrix_list_to_dt <- function(xlist, metric_name) {

  mat <- do.call(
    rbind,
    lapply(names(xlist), function(s) {
      x <- xlist[[s]]
      out <- matrix(
        as.numeric(x),
        nrow = 1,
        dimnames = list(s, names(x))
      )
      out
    })
  )

  dt <- as.data.table(
    mat,
    keep.rownames = "SampleID"
  )

  dt[, Metric := metric_name]

  dt
}

official_wide <- rbindlist(
  list(
    matrix_list_to_dt(
      sample_official_weighted,
      "Official_weighted"
    ),
    matrix_list_to_dt(
      sample_official_unweighted,
      "Official_unweighted"
    )
  ),
  use.names = TRUE,
  fill = TRUE
)

seonly_wide <- rbindlist(
  list(
    matrix_list_to_dt(
      sample_seonly_weighted,
      "SEonly_weighted"
    ),
    matrix_list_to_dt(
      sample_seonly_unweighted,
      "SEonly_unweighted"
    )
  ),
  use.names = TRUE,
  fill = TRUE
)

sample_meta <- manifest[, .(
  SampleID,
  Dataset,
  PatientID,
  CancerType,
  DiseaseStatus,
  TissueSite,
  SampleOrder
)]

official_wide <- merge(
  official_wide,
  sample_meta,
  by = "SampleID",
  all.x = TRUE,
  sort = FALSE
)

seonly_wide <- merge(
  seonly_wide,
  sample_meta,
  by = "SampleID",
  all.x = TRUE,
  sort = FALSE
)

official_wide[
  , MetricOrder := match(
    Metric,
    c("Official_weighted", "Official_unweighted")
  )
]
setorder(
  official_wide,
  MetricOrder,
  SampleOrder
)
official_wide[, MetricOrder := NULL]

seonly_wide[
  , MetricOrder := match(
    Metric,
    c("SEonly_weighted", "SEonly_unweighted")
  )
]
setorder(
  seonly_wide,
  MetricOrder,
  SampleOrder
)
seonly_wide[, MetricOrder := NULL]

fwrite(
  official_wide,
  file.path(
    TABLE_DIR,
    "GSE225857_sample_SE_abundance_official.tsv"
  ),
  sep = "\t"
)

fwrite(
  seonly_wide,
  file.path(
    TABLE_DIR,
    "GSE225857_sample_SEonly_composition.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 7. Long sample-level tables + PT-LM descriptive summaries
# ------------------------------------------------------------------------------

official_long <- melt(
  official_wide,
  id.vars = c(
    "SampleID", "Metric",
    "Dataset", "PatientID",
    "CancerType", "DiseaseStatus",
    "TissueSite", "SampleOrder"
  ),
  measure.vars = MODEL_OUTPUT_LEVELS,
  variable.name = "SE",
  value.name = "Abundance"
)

seonly_long <- melt(
  seonly_wide,
  id.vars = c(
    "SampleID", "Metric",
    "Dataset", "PatientID",
    "CancerType", "DiseaseStatus",
    "TissueSite", "SampleOrder"
  ),
  measure.vars = SE_LEVELS,
  variable.name = "SE",
  value.name = "Abundance"
)

fwrite(
  official_long,
  file.path(
    TABLE_DIR,
    "GSE225857_sample_SE_abundance_official_long.tsv"
  ),
  sep = "\t"
)

fwrite(
  seonly_long,
  file.path(
    TABLE_DIR,
    "GSE225857_sample_SEonly_composition_long.tsv"
  ),
  sep = "\t"
)

make_pt_lm_descriptive <- function(dt, metric_filter) {

  x <- dt[Metric == metric_filter & SE %in% SE_LEVELS]

  summary <- x[
    ,
    .(
      nSlides = .N,
      Median = safe_median(Abundance),
      Mean = safe_mean(Abundance),
      Min = min(Abundance, na.rm = TRUE),
      Max = max(Abundance, na.rm = TRUE)
    ),
    by = .(SE, DiseaseStatus)
  ]

  wide <- dcast(
    summary,
    SE ~ DiseaseStatus,
    value.var = c("nSlides", "Median", "Mean", "Min", "Max")
  )

  if (all(c("Median_PT", "Median_LM") %in% names(wide))) {
    wide[, DeltaMedian_LM_minus_PT := Median_LM - Median_PT]
  }

  wide[, Metric := metric_filter]
  wide
}

pt_lm_desc <- rbindlist(
  list(
    make_pt_lm_descriptive(
      official_long,
      "Official_weighted"
    ),
    make_pt_lm_descriptive(
      seonly_long,
      "SEonly_weighted"
    )
  ),
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  pt_lm_desc,
  file.path(
    TABLE_DIR,
    "GSE225857_PT_LM_SE_descriptive_summary.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 8. Plot — slide-level All-9-SE landscape
# ------------------------------------------------------------------------------

landscape_dt <- seonly_long[
  Metric == "SEonly_weighted"
]
landscape_dt[, SampleID := factor(SampleID, levels = sample_order)]
landscape_dt[, SE := factor(SE, levels = SE_LEVELS)]

p_heat <- ggplot(
  landscape_dt,
  aes(
    x = SE,
    y = SampleID,
    fill = Abundance
  )
) +
  geom_tile() +
  geom_text(
    aes(label = sprintf("%.2f", Abundance)),
    size = 3
  ) +
  scale_fill_viridis_c(
    option = "C",
    name = "Weighted\nSE-only\ncomposition"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE225857 All-9-SE spatial landscape",
    subtitle = "Cell-number-weighted slide-level SE composition; NonSE excluded and SE1-SE9 renormalized."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 0),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_All9SE_sample_landscape_heatmap.png"
  ),
  p_heat,
  width = 9.0,
  height = 5.4,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 9. Plot — official fractions including NonSE
# ------------------------------------------------------------------------------

official_plot_dt <- official_long[
  Metric == "Official_weighted"
]

official_plot_dt[, SampleID := factor(SampleID, levels = sample_order)]
official_plot_dt[, SE := factor(SE, levels = MODEL_OUTPUT_LEVELS)]

p_official <- ggplot(
  official_plot_dt,
  aes(
    x = SampleID,
    y = Abundance,
    fill = SE
  )
) +
  geom_col(width = 0.8) +
  labs(
    x = NULL,
    y = "Cell-number-weighted fraction",
    title = "GSE225857 Spatial EcoTyper deconvolution",
    subtitle = "Official output representation: NonSE + SE1-SE9 sum to 1."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_Official_SE_NonSE_stacked_bar.png"
  ),
  p_official,
  width = 9.5,
  height = 5.2,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 10. Plot — SE5 and SE7 slide-level focus
# ------------------------------------------------------------------------------

focus_dt <- seonly_long[
  Metric == "SEonly_weighted" &
    SE %in% FOCUS_SE
]

focus_dt[, SampleID := factor(SampleID, levels = sample_order)]
focus_dt[, DiseaseStatus := factor(DiseaseStatus, levels = c("PT", "LM"))]
focus_dt[, SE := factor(SE, levels = FOCUS_SE)]

p_focus <- ggplot(
  focus_dt,
  aes(
    x = DiseaseStatus,
    y = Abundance
  )
) +
  geom_point(
    aes(shape = SampleID),
    size = 3,
    position = position_jitter(width = 0.06, height = 0)
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    x = NULL,
    y = "Cell-number-weighted SE-only composition",
    title = "GSE225857 spatial SE5 / SE7 — slide-level descriptive comparison",
    subtitle = "4 unpaired PT slides vs 2 unpaired liver-metastasis slides; no spot-level inferential test."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_SE5_SE7_slide_level_descriptive.png"
  ),
  p_focus,
  width = 8.2,
  height = 4.8,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 11. Spatial coordinate maps — one SE across all six slides
#
# Primary quantitative maps use UNSMOOTHED official DeconvoluteSE fractions.
# For each SE, one common color range is used across all six slides.
# ------------------------------------------------------------------------------

spatial_long <- melt(
  spot_all,
  id.vars = c(
    "Dataset", "SampleID", "PatientID",
    "CancerType", "DiseaseStatus",
    "TissueSite", "Barcode",
    "X", "Y"
  ),
  measure.vars = SE_LEVELS,
  variable.name = "SE",
  value.name = "Abundance"
)

spatial_long[, SampleID := factor(SampleID, levels = sample_order)]
spatial_long[, SE := factor(SE, levels = SE_LEVELS)]

for (se in SE_LEVELS) {

  x <- spatial_long[SE == se]

  lo <- safe_quantile(x$Abundance, 0.01)
  hi <- safe_quantile(x$Abundance, 0.99)

  if (!is.finite(lo)) lo <- min(x$Abundance, na.rm = TRUE)
  if (!is.finite(hi)) hi <- max(x$Abundance, na.rm = TRUE)

  if (isTRUE(all.equal(lo, hi))) {
    lo <- min(x$Abundance, na.rm = TRUE)
    hi <- max(x$Abundance, na.rm = TRUE)
  }

  p <- ggplot(
    x,
    aes(
      x = X,
      y = Y,
      color = Abundance
    )
  ) +
    geom_point(
      size = 0.45,
      alpha = 0.95
    ) +
    facet_wrap(
      ~SampleID,
      scales = "free",
      ncol = 3
    ) +
    scale_color_viridis_c(
      option = "C",
      limits = c(lo, hi),
      oob = scales::squish,
      name = paste0(se, "\nfraction")
    ) +
    labs(
      x = NULL,
      y = NULL,
      title = paste0("GSE225857 spatial ", se),
      subtitle = "Unsmoothed DeconvoluteSE fraction; common 1st-99th percentile color scale across all six slides."
    ) +
    theme_void(base_size = 10) +
    theme(
      strip.text = element_text(size = 10),
      legend.position = "right",
      plot.title = element_text(size = 13),
      plot.subtitle = element_text(size = 9)
    )

  ggsave(
    file.path(
      SPATIAL_PLOT_DIR,
      paste0("GSE225857_", se, "_across_6slides.png")
    ),
    p,
    width = 10.5,
    height = 7.0,
    dpi = 320
  )
}

# ------------------------------------------------------------------------------
# 12. Dominant SE map — All 9 background
# ------------------------------------------------------------------------------

dominant_dt <- spot_all[
  ,
  .(
    SampleID,
    DiseaseStatus,
    X,
    Y,
    DominantSE
  )
]

dominant_dt[, SampleID := factor(SampleID, levels = sample_order)]
dominant_dt[, DominantSE := factor(DominantSE, levels = SE_LEVELS)]

p_dom <- ggplot(
  dominant_dt,
  aes(
    x = X,
    y = Y,
    color = DominantSE
  )
) +
  geom_point(
    size = 0.45,
    alpha = 0.95
  ) +
  facet_wrap(
    ~SampleID,
    scales = "free",
    ncol = 3
  ) +
  coord_fixed() +
  labs(
    x = NULL,
    y = NULL,
    color = "Dominant SE",
    title = "GSE225857 dominant spatial ecotype",
    subtitle = "Dominant label is defined only among SE1-SE9; NonSE is not considered for this display."
  ) +
  theme_void(base_size = 10) +
  theme(
    strip.text = element_text(size = 10),
    legend.position = "right"
  )

ggsave(
  file.path(
    SPATIAL_PLOT_DIR,
    "GSE225857_DominantSE_across_6slides.png"
  ),
  p_dom,
  width = 10.5,
  height = 7.0,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 13. SE5 / SE7 coordinate map together
# ------------------------------------------------------------------------------

focus_spatial <- spatial_long[SE %in% FOCUS_SE]

p_focus_spatial <- ggplot(
  focus_spatial,
  aes(
    x = X,
    y = Y,
    color = Abundance
  )
) +
  geom_point(
    size = 0.35,
    alpha = 0.95
  ) +
  facet_grid(
    SE ~ SampleID,
    scales = "free"
  ) +
  scale_color_viridis_c(
    option = "C",
    name = "Fraction"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE225857 spatial SE5 and SE7",
    subtitle = "Unsmoothed official DeconvoluteSE fractions; spatial-pattern display."
  ) +
  theme_void(base_size = 9) +
  theme(
    strip.text = element_text(size = 8),
    legend.position = "right"
  )

ggsave(
  file.path(
    SPATIAL_PLOT_DIR,
    "GSE225857_SE5_SE7_all6slides_coordinate_map.png"
  ),
  p_focus_spatial,
  width = 14.0,
  height = 5.8,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 14. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "GSE225857_M5_2_1_SE_deconvolution_landscape_report.txt"
)

sink(report_file)

cat("GSE225857 M5.2.1 — SPATIAL ECOTYPER DECONVOLUTION + ALL-9-SE LANDSCAPE\n")
cat("=======================================================================\n\n")

cat("SPATIALECOTYPER VERSION\n")
cat(set_version, "\n\n")

cat("DEFAULT MODEL\n")
cat("Model file: ", default_W_file, "\n", sep = "")
cat("Unique model genes: ", length(model_genes), "\n\n", sep = "")

cat("FROZEN COHORT\n")
print(
  manifest[
    ,
    .(
      SampleID,
      PatientID,
      CancerType,
      DiseaseStatus,
      TissueSite
    )
  ]
)
cat("\n")

cat("METHOD\n")
cat("- Each slide was processed independently.\n")
cat("- Input spots were the QC-filtered in-tissue spots from M5.2.0b.\n")
cat("- Counts were transformed to log2(CPM + 1).\n")
cat("- DeconvoluteSE was run with scale=TRUE, sum2one=TRUE.\n")
cat("- ncores=", NCORES, "; nsample.per.run=", NSAMPLE_PER_RUN, ".\n", sep = "")
cat("- Official spot output: NonSE + SE1-SE9 sum to 1.\n")
cat("- Secondary SE-only representation: SE1-SE9 renormalized after excluding NonSE.\n")
cat("- Slide-level primary summary used InferNCells-based cell-number weighting.\n")
cat("- No spatial smoothing was used in quantitative summaries.\n")
cat("- No spot-level inferential P values were calculated.\n\n")

cat("DECONVOLUTION AUDIT\n")
print(deconv_audit)
cat("\n")

cat("CELL-NUMBER-WEIGHTED OFFICIAL SAMPLE ABUNDANCES\n")
print(
  official_wide[
    Metric == "Official_weighted",
    c(
      "SampleID", "DiseaseStatus",
      MODEL_OUTPUT_LEVELS
    ),
    with = FALSE
  ]
)
cat("\n")

cat("CELL-NUMBER-WEIGHTED SE-ONLY SAMPLE COMPOSITION\n")
print(
  seonly_wide[
    Metric == "SEonly_weighted",
    c(
      "SampleID", "DiseaseStatus",
      SE_LEVELS
    ),
    with = FALSE
  ]
)
cat("\n")

cat("SE5 / SE7 DESCRIPTIVE PT-vs-LM SUMMARY\n")
print(
  pt_lm_desc[
    SE %in% FOCUS_SE
  ]
)
cat("\n")

cat("INTERPRETATION BOUNDARIES\n")
cat("- GSE225857 contains 4 PT and 2 LM slides from different patients.\n")
cat("- Slide/patient, not spot, is the biological replicate.\n")
cat("- With only two LM slides, this dataset is a pilot/spatial evidence cohort.\n")
cat("- PT-vs-LM values in this step are descriptive and should not be treated as\n")
cat("  definitive cross-cohort statistical validation.\n")
cat("- All 9 SEs remain the background landscape; SE5 and SE7 are the prespecified\n")
cat("  primary targets inherited from M4/M5.1.\n")
cat("- Official DeconvoluteSE fractions and SE-only composition are both retained;\n")
cat("  conclusions should not depend on only one representation.\n\n")

cat("KEY OUTPUTS\n")
cat("Spot table: GSE225857_spot_SE_deconvolution.tsv.gz\n")
cat("Sample official abundance: GSE225857_sample_SE_abundance_official.tsv\n")
cat("Sample SE-only composition: GSE225857_sample_SEonly_composition.tsv\n")
cat("PT-LM descriptive summary: GSE225857_PT_LM_SE_descriptive_summary.tsv\n")
cat("All-9-SE heatmap: GSE225857_All9SE_sample_landscape_heatmap.png\n")
cat("SE5/SE7 slide plot: GSE225857_SE5_SE7_slide_level_descriptive.png\n")
cat("Spatial maps: plots/spatial_maps/\n")

sink()

message("\nM5.2.1 GSE225857 complete.")
message("Report: ", report_file)
message("All-9-SE landscape: ",
        file.path(PLOT_DIR, "GSE225857_All9SE_sample_landscape_heatmap.png"))
message("SE5/SE7 slide-level plot: ",
        file.path(PLOT_DIR, "GSE225857_SE5_SE7_slide_level_descriptive.png"))
message("Spatial maps: ", SPATIAL_PLOT_DIR)
