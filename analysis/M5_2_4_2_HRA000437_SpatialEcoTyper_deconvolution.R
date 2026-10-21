#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.4.2 — HRA000437 Spatial EcoTyper Visium SE deconvolution
#
# Script:
#   M5_2_4_2_HRA000437_SpatialEcoTyper_deconvolution.R
#
# INPUT
#   ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/HRA000437/
#     HCC-1N.rds ... HCC-4T.rds
#
# DESIGN
#   4 paired HCC patients:
#     N = Adjacent liver
#     L = Leading Edge
#     T = Primary Tumor
#
# PURPOSE OF THIS STEP
#   1) Apply the same minimal Visium QC rule used earlier:
#        nCount_Spatial >= 500
#        nFeature_Spatial >= 200
#   2) Normalize each sample independently.
#   3) Infer predefined Spatial EcoTyper SE1-SE9 + nonSE abundances at spot
#      level using SpatialEcoTyper::DeconvoluteSE and the bundled
#      Bulk_SE_Recovery_W.rds model.
#   4) Infer spot cell numbers with SpatialEcoTyper::InferNCells(avg.number = 5).
#   5) Save:
#        - official SE1-SE9 + nonSE fractions
#        - SE-only renormalized composition (SE1-SE9 sum to 1)
#        - inferred-cell-number weighted SE quantities
#        - model/spot QC audit
#
# IMPORTANT BIOLOGICAL BOUNDARY
#   This script does NOT test N -> L -> T trajectories.
#   It only establishes a clean and auditable SE recovery result.
#
#   The next step will be the prespecified focused test of the GSE272362 result:
#     SE5: progressive enrichment toward transition / invasive-border context
#     SE7: transition-associated remodeling
#   with All-9 SE retained as background.
#
# METHOD NOTE — SpatialEcoTyper 1.0.3 compatibility
#   In SpatialEcoTyper 1.0.3, RecoverSE() is the single-cell recovery interface
#   and requires a celltypes argument. It must NOT be called on Visium spots.
#
#   For Visium/bulk-like spot deconvolution, this script instead uses:
#       normalized gene x spot expression
#         -> DeconvoluteSE(..., W = Bulk_SE_Recovery_W.rds, sum2one = TRUE)
#
#   This is also kept separate from cell-type-based RecoverSE so that HRA000437
#   uses the same spot-abundance concept as the earlier Visium analyses.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(ggplot2)
  library(SpatialEcoTyper)
})

cat("\n============================================================\n")
cat("Running M5.2.4.2 v2 — HRA000437 Spatial EcoTyper DeconvoluteSE\n")
cat("============================================================\n\n")
cat("VERSION: 2026-09-01-v2-DeconvoluteSE\n")
cat("IMPORTANT: this version does NOT call RecoverSE()\n\n")


# ==============================================================================
# 0. Paths and frozen settings
# ==============================================================================

BASE <- "./SE_metastasis"

INPUT_DIR <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "HRA000437"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "HRA000437",
  "M5_2_4_2_SpatialEcoTyper_deconvolution"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
RDS_DIR    <- file.path(OUT_DIR, "rds")
REPORT_DIR <- file.path(OUT_DIR, "reports")

CLEAN_OUTPUT_DIR <- TRUE

if (CLEAN_OUTPUT_DIR && dir.exists(OUT_DIR)) {
  unlink(OUT_DIR, recursive = TRUE, force = TRUE)
}

for (d in c(TABLE_DIR, PLOT_DIR, RDS_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

QC_MIN_COUNT   <- 500
QC_MIN_FEATURE <- 200

# Official Visium default in SpatialEcoTyper::InferNCells.
AVG_CELLS_PER_SPOT <- 5

# Keep conservative on a laptop. DeconvoluteSE/NMFpredict may parallelize.
NCORES <- 2L

SE_LEVELS <- paste0("SE", 1:9)

EXPECTED_SAMPLES <- unlist(
  lapply(
    paste0("HCC-", 1:4),
    function(p) paste0(p, c("N", "L", "T"))
  )
)

# ==============================================================================
# 1. Helpers
# ==============================================================================

parse_sample <- function(sample_id) {

  patient_id <- sub(
    "^(HCC-[0-9]+)[NLT]$",
    "\\1",
    sample_id
  )

  region_code <- sub(
    "^HCC-[0-9]+([NLT])$",
    "\\1",
    sample_id
  )

  region <- switch(
    region_code,
    N = "Adjacent",
    L = "LeadingEdge",
    T = "PrimaryTumor",
    NA_character_
  )

  region_order <- match(
    region_code,
    c("N", "L", "T")
  )

  list(
    PatientID = patient_id,
    RegionCode = region_code,
    Region = region,
    RegionOrder = region_order
  )
}

get_counts_layer <- function(obj) {

  DefaultAssay(obj) <- "Spatial"

  # SeuratObject >= 5
  x <- tryCatch(
    GetAssayData(
      obj,
      assay = "Spatial",
      layer = "counts"
    ),
    error = function(e) NULL
  )

  # SeuratObject 4 fallback
  if (is.null(x)) {
    x <- GetAssayData(
      obj,
      assay = "Spatial",
      slot = "counts"
    )
  }

  x
}

get_coordinates_safe <- function(obj) {

  coords <- tryCatch(
    GetTissueCoordinates(obj),
    error = function(e) NULL
  )

  if (is.null(coords)) {
    return(
      data.table(
        Barcode = colnames(obj)
      )
    )
  }

  coords <- as.data.table(
    coords,
    keep.rownames = "Barcode"
  )

  coords
}

normalize_component_names <- function(x) {

  nms <- colnames(x)

  if (is.null(nms)) {
    stop("Spatial EcoTyper deconvolution output has no component names.")
  }

  canonical <- vapply(
    nms,
    function(z) {

      zz <- gsub("[[:space:]_.-]", "", z)
      zzu <- toupper(zz)

      if (zzu %in% c("NONSE", "NONSPATIALECOTYPE")) {
        return("nonSE")
      }

      hit <- regexec(
        "^SE0*([1-9])$",
        zzu
      )

      rr <- regmatches(
        zzu,
        hit
      )[[1]]

      if (length(rr) == 2) {
        return(
          paste0(
            "SE",
            rr[2]
          )
        )
      }

      z
    },
    FUN.VALUE = character(1)
  )

  if (anyDuplicated(canonical)) {
    stop(
      "Component-name canonicalization produced duplicates: ",
      paste(canonical, collapse = ", ")
    )
  }

  colnames(x) <- canonical
  x
}

get_visium_default_model <- function() {

  model_file <- file.path(
    system.file(
      "extdata",
      package = "SpatialEcoTyper"
    ),
    "Bulk_SE_Recovery_W.rds"
  )

  if (!file.exists(model_file)) {
    stop(
      "\nCould not find SpatialEcoTyper bundled Visium/bulk recovery model:\n  ",
      model_file,
      "\nInstalled SpatialEcoTyper version: ",
      as.character(
        packageVersion(
          "SpatialEcoTyper"
        )
      ),
      "\nPlease do not substitute the MERSCOPE cell-type-specific W models here."
    )
  }

  W <- readRDS(model_file)

  if (
    !(is.matrix(W) || inherits(W, "Matrix")) ||
      is.null(rownames(W)) ||
      is.null(colnames(W))
  ) {
    stop(
      "Bulk_SE_Recovery_W.rds is not a valid named recovery matrix."
    )
  }

  list(
    W = W,
    file = model_file
  )
}

run_visium_deconvolution <- function(
  normdat,
  W,
  ncores = 2L
) {

  fn <- get(
    "DeconvoluteSE",
    envir = asNamespace(
      "SpatialEcoTyper"
    )
  )

  fml <- names(
    formals(fn)
  )

  args <- list(
    dat = normdat,
    W = W
  )

  if ("scale" %in% fml) {
    args$scale <- TRUE
  }

  if ("sum2one" %in% fml) {
    args$sum2one <- TRUE
  }

  if ("nsample.per.run" %in% fml) {
    args$nsample.per.run <- 500L
  }

  if ("ncores" %in% fml) {
    args$ncores <- ncores
  }

  res <- tryCatch(
    do.call(
      fn,
      args
    ),
    error = function(e) {

      stop(
        "\nSpatialEcoTyper::DeconvoluteSE failed for Visium spots.\n",
        "Installed SpatialEcoTyper version: ",
        as.character(
          packageVersion(
            "SpatialEcoTyper"
          )
        ),
        "\nDeconvoluteSE formals: ",
        paste(
          fml,
          collapse = ", "
        ),
        "\nOriginal error: ",
        conditionMessage(e)
      )
    }
  )

  if (
    !(is.matrix(res) || is.data.frame(res))
  ) {
    stop(
      "DeconvoluteSE returned an unexpected object of class: ",
      paste(
        class(res),
        collapse = "/"
      )
    )
  }

  res <- as.matrix(res)
  storage.mode(res) <- "double"

  # NMFpredict should return spot x component. Handle an explicitly transposed
  # result if a package build returns component x spot.
  if (
    nrow(res) == ncol(normdat)
  ) {

    # expected orientation

  } else if (
    ncol(res) == ncol(normdat)
  ) {

    res <- t(res)

  } else {

    stop(
      "DeconvoluteSE output dimensions do not match the number of Visium spots.\n",
      "Output dim = ",
      paste(
        dim(res),
        collapse = " x "
      ),
      "; n spots = ",
      ncol(normdat)
    )
  }

  if (is.null(rownames(res))) {
    rownames(res) <- colnames(normdat)
  }

  res <- normalize_component_names(
    res
  )

  expected_cols <- c(
    SE_LEVELS,
    "nonSE"
  )

  missing_cols <- setdiff(
    expected_cols,
    colnames(res)
  )

  extra_cols <- setdiff(
    colnames(res),
    expected_cols
  )

  if (length(missing_cols)) {

    stop(
      "\nDeconvoluteSE did not return the expected canonical components.\n",
      "Missing: ",
      paste(
        missing_cols,
        collapse = ", "
      ),
      "\nObserved: ",
      paste(
        colnames(res),
        collapse = ", "
      ),
      if (length(extra_cols)) {
        paste0(
          "\nExtra: ",
          paste(
            extra_cols,
            collapse = ", "
          )
        )
      } else {
        ""
      }
    )
  }

  res <- res[
    ,
    expected_cols,
    drop = FALSE
  ]

  rs <- rowSums(
    res
  )

  if (
    any(
      !is.finite(rs)
    )
  ) {
    stop(
      "DeconvoluteSE output contains non-finite row sums."
    )
  }

  # sum2one=TRUE should already provide fractions. We do NOT silently rescale.
  if (
    max(
      abs(
        rs - 1
      ),
      na.rm = TRUE
    ) > 1e-4
  ) {

    warning(
      "Official DeconvoluteSE output does not sum to 1 within 1e-4 for all spots. ",
      "Values are preserved; inspect OfficialSum in QC."
    )
  }

  res
}

get_default_model_gene_overlap <- function(query_genes, W, model_file) {

  model_genes <- unique(
    gsub(
      "_.*",
      "",
      rownames(W)
    )
  )

  list(
    nModelFiles = 1L,
    nModelGenes = length(
      model_genes
    ),
    nOverlap = sum(
      query_genes %in%
        model_genes
    ),
    ModelFiles = basename(
      model_file
    ),
    ModelComponents = paste(
      colnames(W),
      collapse = ";"
    )
  )
}

# ==============================================================================
# 2. Input audit
# ==============================================================================

input_files <- file.path(
  INPUT_DIR,
  paste0(
    EXPECTED_SAMPLES,
    ".rds"
  )
)

input_audit <- data.table(
  SampleID = EXPECTED_SAMPLES,
  InputRDS = input_files,
  Exists = file.exists(input_files),
  SampleOrder = seq_along(EXPECTED_SAMPLES)
)

fwrite(
  input_audit,
  file.path(
    TABLE_DIR,
    "HRA000437_SET_input_RDS_audit.tsv"
  ),
  sep = "\t"
)

if (!all(input_audit$Exists)) {
  stop(
    "Missing standardized RDS files: ",
    paste(
      input_audit$SampleID[!input_audit$Exists],
      collapse = ", "
    )
  )
}

# ==============================================================================
# 3. Recover SEs sample by sample
# ==============================================================================

visium_model <- get_visium_default_model()
VISIUM_W <- visium_model$W
VISIUM_MODEL_FILE <- visium_model$file

cat(
  "SpatialEcoTyper version: ",
  as.character(
    packageVersion(
      "SpatialEcoTyper"
    )
  ),
  "\n",
  "Visium recovery method: DeconvoluteSE\n",
  "Recovery model: ",
  basename(
    VISIUM_MODEL_FILE
  ),
  "\n",
  "Model dimensions: ",
  nrow(
    VISIUM_W
  ),
  " genes/features x ",
  ncol(
    VISIUM_W
  ),
  " components\n",
  "Model components: ",
  paste(
    colnames(
      VISIUM_W
    ),
    collapse = ", "
  ),
  "\n\n",
  sep = ""
)


spot_list <- vector(
  "list",
  length(EXPECTED_SAMPLES)
)

sample_qc_list <- vector(
  "list",
  length(EXPECTED_SAMPLES)
)

slide_comp_list <- vector(
  "list",
  length(EXPECTED_SAMPLES)
)

for (i in seq_along(EXPECTED_SAMPLES)) {

  sample_id <- EXPECTED_SAMPLES[i]
  info <- parse_sample(sample_id)
  rds_file <- file.path(
    INPUT_DIR,
    paste0(sample_id, ".rds")
  )

  cat(
    "\n[",
    i,
    "/",
    length(EXPECTED_SAMPLES),
    "] ",
    sample_id,
    " | ",
    info$Region,
    "\n",
    sep = ""
  )

  obj <- readRDS(rds_file)
  DefaultAssay(obj) <- "Spatial"

  md <- as.data.table(
    obj@meta.data,
    keep.rownames = "Barcode"
  )

  if (!all(c("nCount_Spatial", "nFeature_Spatial") %in% names(md))) {
    stop(
      sample_id,
      ": nCount_Spatial / nFeature_Spatial missing from metadata."
    )
  }

  keep_barcodes <- md[
    nCount_Spatial >= QC_MIN_COUNT &
      nFeature_Spatial >= QC_MIN_FEATURE,
    Barcode
  ]

  if (!length(keep_barcodes)) {
    stop(
      sample_id,
      ": no spots survived minimal QC."
    )
  }

  obj_qc <- subset(
    obj,
    cells = keep_barcodes
  )

  counts <- get_counts_layer(obj_qc)

  if (!inherits(counts, "Matrix")) {
    counts <- as(
      counts,
      "dgCMatrix"
    )
  }

  # ---------------------------------------------------------------------------
  # 3.1 Gene-name sanity
  # ---------------------------------------------------------------------------

  detected_genes <- rownames(counts)[
    Matrix::rowSums(counts > 0) > 0
  ]

  overlap_info <- get_default_model_gene_overlap(
    rownames(counts),
    W = VISIUM_W,
    model_file = VISIUM_MODEL_FILE
  )

  cat(
    "  spots = ",
    ncol(counts),
    "; detected genes = ",
    length(detected_genes),
    "; model overlap = ",
    ifelse(
      is.na(overlap_info$nOverlap),
      "NA",
      overlap_info$nOverlap
    ),
    "\n",
    sep = ""
  )

  # ---------------------------------------------------------------------------
  # 3.2 Normalize exactly at the gene x spot matrix level
  #     following the official SpatialEcoTyper Visium tutorial.
  # ---------------------------------------------------------------------------

  normdat <- Seurat::NormalizeData(
    counts,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )

  # ---------------------------------------------------------------------------
  # 3.3 Official predefined SE recovery
  # ---------------------------------------------------------------------------

  preds <- run_visium_deconvolution(
    normdat,
    W = VISIUM_W,
    ncores = NCORES
  )

  # Ensure row order follows spot order even if deconvolution reorders.
  if (is.null(rownames(preds))) {
    rownames(preds) <- colnames(normdat)
  }

  missing_pred <- setdiff(
    colnames(normdat),
    rownames(preds)
  )

  if (length(missing_pred)) {
    stop(
      sample_id,
      ": DeconvoluteSE output is missing ",
      length(missing_pred),
      " spots."
    )
  }

  preds <- preds[
    colnames(normdat),
    ,
    drop = FALSE
  ]

  # ---------------------------------------------------------------------------
  # 3.4 Infer number of cells per Visium spot
  # ---------------------------------------------------------------------------

  inferred_ncells <- SpatialEcoTyper::InferNCells(
    normdat,
    avg.number = AVG_CELLS_PER_SPOT
  )

  names(inferred_ncells) <- colnames(normdat)

  # ---------------------------------------------------------------------------
  # 3.5 Build official + SE-only spot-level representations
  # ---------------------------------------------------------------------------

  pred_dt <- as.data.table(
    preds,
    keep.rownames = "Barcode"
  )

  # Official SE sum, excluding nonSE.
  pred_dt[
    ,
    SE_sum := rowSums(
      .SD,
      na.rm = TRUE
    ),
    .SDcols = SE_LEVELS
  ]

  # The official output is preserved verbatim above.
  # For composition-focused downstream analysis, remove nonSE and renormalize
  # SE1-SE9 to sum to 1 within each spot.
  for (se in SE_LEVELS) {

    new_col <- paste0(
      "SEonly_",
      se
    )

    pred_dt[
      ,
      (new_col) := fifelse(
        SE_sum > 0,
        get(se) / SE_sum,
        NA_real_
      )
    ]
  }

  pred_dt[
    ,
    OfficialSum := rowSums(
      .SD,
      na.rm = TRUE
    ),
    .SDcols = c(
      SE_LEVELS,
      "nonSE"
    )
  ]

  pred_dt[
    ,
    SET_InferredNCells :=
      inferred_ncells[
        Barcode
      ]
  ]

  pred_dt[
    ,
    RecoveredSE := SE_LEVELS[
      max.col(
        as.matrix(
          .SD
        ),
        ties.method = "first"
      )
    ],
    .SDcols = SE_LEVELS
  ]

  # If nonSE is the actual maximum, label as nonSE for the official max call.
  official_mat <- as.matrix(
    pred_dt[
      ,
      c(
        SE_LEVELS,
        "nonSE"
      ),
      with = FALSE
    ]
  )

  pred_dt[
    ,
    OfficialMaxComponent := colnames(official_mat)[
      max.col(
        official_mat,
        ties.method = "first"
      )
    ]
  ]

  # ---------------------------------------------------------------------------
  # 3.6 Attach metadata + coordinates
  # ---------------------------------------------------------------------------

  meta_keep <- md[
    Barcode %in% keep_barcodes,
    .(
      Barcode,
      nCount_Spatial,
      nFeature_Spatial
    )
  ]

  coords <- get_coordinates_safe(
    obj_qc
  )

  pred_dt <- merge(
    pred_dt,
    meta_keep,
    by = "Barcode",
    all.x = TRUE
  )

  pred_dt <- merge(
    pred_dt,
    coords,
    by = "Barcode",
    all.x = TRUE
  )

  pred_dt[
    ,
    `:=`(
      Dataset = "HRA000437",
      SampleID = sample_id,
      PatientID = info$PatientID,
      RegionCode = info$RegionCode,
      Region = info$Region,
      RegionOrder = info$RegionOrder,
      CancerType = "HCC",
      SampleOrder = i
    )
  ]

  setcolorder(
    pred_dt,
    c(
      "Dataset",
      "SampleID",
      "PatientID",
      "CancerType",
      "RegionCode",
      "Region",
      "RegionOrder",
      "SampleOrder",
      "Barcode",
      setdiff(
        names(pred_dt),
        c(
          "Dataset",
          "SampleID",
          "PatientID",
          "CancerType",
          "RegionCode",
          "Region",
          "RegionOrder",
          "SampleOrder",
          "Barcode"
        )
      )
    )
  )

  # Save one compressed spot table per sample.
  fwrite(
    pred_dt,
    file.path(
      TABLE_DIR,
      paste0(
        "HRA000437_",
        sample_id,
        "_SET_spot_predictions.tsv.gz"
      )
    ),
    sep = "\t"
  )

  spot_list[[i]] <- pred_dt

  # ---------------------------------------------------------------------------
  # 3.7 Sample-level recovery QC
  # ---------------------------------------------------------------------------

  sample_qc_list[[i]] <- data.table(
    Dataset = "HRA000437",
    SampleID = sample_id,
    PatientID = info$PatientID,
    RegionCode = info$RegionCode,
    Region = info$Region,
    RegionOrder = info$RegionOrder,
    SampleOrder = i,

    nSpotsBeforeQC = nrow(md),
    nSpotsAfterQC = nrow(pred_dt),
    pctSpotsRetained = 100 * nrow(pred_dt) / nrow(md),

    nGenes = nrow(counts),
    nDetectedGenes = length(detected_genes),

    nModelFiles = overlap_info$nModelFiles,
    nModelGenes = overlap_info$nModelGenes,
    ModelGeneOverlap = overlap_info$nOverlap,
    RecoveryModel = overlap_info$ModelFiles,
    RecoveryModelComponents = overlap_info$ModelComponents,

    MedianInferredNCells = safe_median(
      pred_dt$SET_InferredNCells
    ),

    MedianNonSE = safe_median(
      pred_dt$nonSE
    ),

    Q95NonSE = safe_quantile(
      pred_dt$nonSE,
      0.95
    ),

    MedianOfficialSum = safe_median(
      pred_dt$OfficialSum
    ),

    MinOfficialSum = min(
      pred_dt$OfficialSum,
      na.rm = TRUE
    ),

    MaxOfficialSum = max(
      pred_dt$OfficialSum,
      na.rm = TRUE
    ),

    nZeroSEsum = sum(
      !is.finite(pred_dt$SE_sum) |
        pred_dt$SE_sum <= 0
    )
  )

  # ---------------------------------------------------------------------------
  # 3.8 Slide-level composition table
  #     No N/L/T statistical comparison here.
  # ---------------------------------------------------------------------------

  # Official fractions, cell-number weighted.
  official_long <- melt(
    pred_dt,
    id.vars = c(
      "SampleID",
      "PatientID",
      "RegionCode",
      "Region",
      "RegionOrder",
      "SET_InferredNCells"
    ),
    measure.vars = c(
      SE_LEVELS,
      "nonSE"
    ),
    variable.name = "Component",
    value.name = "Fraction"
  )

  official_comp <- official_long[
    ,
    .(
      WeightedFraction =
        sum(
          Fraction * SET_InferredNCells,
          na.rm = TRUE
        ) /
        sum(
          SET_InferredNCells,
          na.rm = TRUE
        )
    ),
    by = .(
      SampleID,
      PatientID,
      RegionCode,
      Region,
      RegionOrder,
      Component
    )
  ]

  official_comp[
    ,
    Representation := "Official_SE1-SE9_plus_nonSE"
  ]

  # SE-only composition, cell-number weighted.
  seonly_cols <- paste0(
    "SEonly_",
    SE_LEVELS
  )

  seonly_long <- melt(
    pred_dt,
    id.vars = c(
      "SampleID",
      "PatientID",
      "RegionCode",
      "Region",
      "RegionOrder",
      "SET_InferredNCells"
    ),
    measure.vars = seonly_cols,
    variable.name = "Component",
    value.name = "Fraction"
  )

  seonly_long[
    ,
    Component := sub(
      "^SEonly_",
      "",
      Component
    )
  ]

  seonly_comp <- seonly_long[
    is.finite(Fraction),
    .(
      WeightedFraction =
        sum(
          Fraction * SET_InferredNCells,
          na.rm = TRUE
        ) /
        sum(
          SET_InferredNCells,
          na.rm = TRUE
        )
    ),
    by = .(
      SampleID,
      PatientID,
      RegionCode,
      Region,
      RegionOrder,
      Component
    )
  ]

  seonly_comp[
    ,
    Representation := "SE_only_renormalized"
  ]

  slide_comp_list[[i]] <- rbindlist(
    list(
      official_comp,
      seonly_comp
    ),
    use.names = TRUE,
    fill = TRUE
  )

  # Release memory aggressively between samples.
  rm(
    obj,
    obj_qc,
    md,
    counts,
    normdat,
    preds,
    pred_dt,
    coords,
    meta_keep,
    official_long,
    official_comp,
    seonly_long,
    seonly_comp
  )

  gc()
}

# ==============================================================================
# 4. Combined outputs
# ==============================================================================

all_spots <- rbindlist(
  spot_list,
  use.names = TRUE,
  fill = TRUE
)

sample_qc <- rbindlist(
  sample_qc_list,
  use.names = TRUE,
  fill = TRUE
)

slide_comp <- rbindlist(
  slide_comp_list,
  use.names = TRUE,
  fill = TRUE
)

setorder(
  sample_qc,
  SampleOrder
)

setorder(
  slide_comp,
  RegionOrder,
  PatientID,
  Component
)

fwrite(
  all_spots,
  file.path(
    TABLE_DIR,
    "HRA000437_All12_SET_spot_predictions.tsv.gz"
  ),
  sep = "\t"
)

saveRDS(
  all_spots,
  file.path(
    RDS_DIR,
    "HRA000437_All12_SET_spot_predictions.rds"
  ),
  compress = "gzip"
)

fwrite(
  sample_qc,
  file.path(
    TABLE_DIR,
    "HRA000437_SET_recovery_QC_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  slide_comp,
  file.path(
    TABLE_DIR,
    "HRA000437_SET_slide_level_composition.tsv"
  ),
  sep = "\t"
)

# Separate ready-to-use SE-only table.
seonly_slide <- slide_comp[
  Representation == "SE_only_renormalized"
]

fwrite(
  seonly_slide,
  file.path(
    TABLE_DIR,
    "HRA000437_All9SE_SEonly_slide_level_composition.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. QC plots only — no trajectory inference
# ==============================================================================

# ------------------------------------------------------------------------------
# 5.1 nonSE distribution by sample
# ------------------------------------------------------------------------------

plot_spots <- all_spots[
  ,
  .(
    SampleID,
    PatientID,
    Region,
    RegionOrder,
    SampleOrder,
    Barcode,
    nonSE
  )
]

plot_spots[
  ,
  SampleID := factor(
    SampleID,
    levels = EXPECTED_SAMPLES
  )
]

p_nonse <- ggplot(
  plot_spots,
  aes(
    x = SampleID,
    y = nonSE
  )
) +
  geom_violin(
    scale = "width",
    trim = TRUE
  ) +
  geom_boxplot(
    width = 0.12,
    outlier.shape = NA
  ) +
  labs(
    x = NULL,
    y = "Official nonSE fraction per spot",
    title = "HRA000437 Spatial EcoTyper recovery QC — nonSE",
    subtitle = "QC display only; no N/L/T inference is performed in M5.2.4.2."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  file.path(
    PLOT_DIR,
    "HRA000437_SET_nonSE_QC.png"
  ),
  p_nonse,
  width = 10,
  height = 5.5,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 5.2 All-9-SE slide-level landscape
#     Display only; this is not the formal N/L/T analysis.
# ------------------------------------------------------------------------------

landscape <- copy(
  seonly_slide
)

landscape[
  ,
  SampleID := factor(
    SampleID,
    levels = EXPECTED_SAMPLES
  )
]

landscape[
  ,
  Component := factor(
    Component,
    levels = SE_LEVELS
  )
]

p_landscape <- ggplot(
  landscape,
  aes(
    x = Component,
    y = SampleID,
    fill = WeightedFraction
  )
) +
  geom_tile() +
  geom_text(
    aes(
      label = sprintf(
        "%.3f",
        WeightedFraction
      )
    ),
    size = 2.7
  ) +
  scale_fill_viridis_c(
    option = "C",
    name = "Weighted\nSE-only\ncomposition"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "HRA000437 All-9-SE spatial recovery landscape",
    subtitle = "Cell-number-weighted slide-level SE-only composition; descriptive QC/background only."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "HRA000437_All9SE_slide_level_landscape.png"
  ),
  p_landscape,
  width = 10.2,
  height = 7.2,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 5.3 Recovery QC summary
# ------------------------------------------------------------------------------

qc_long <- melt(
  sample_qc,
  id.vars = c(
    "SampleID",
    "PatientID",
    "Region",
    "RegionOrder",
    "SampleOrder"
  ),
  measure.vars = c(
    "pctSpotsRetained",
    "ModelGeneOverlap",
    "MedianNonSE",
    "MedianInferredNCells"
  ),
  variable.name = "Metric",
  value.name = "Value"
)

qc_long[
  ,
  SampleID := factor(
    SampleID,
    levels = EXPECTED_SAMPLES
  )
]

p_qc <- ggplot(
  qc_long,
  aes(
    x = SampleID,
    y = Value
  )
) +
  geom_point(size = 2.7) +
  facet_wrap(
    ~Metric,
    ncol = 1,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "HRA000437 Spatial EcoTyper recovery audit"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  file.path(
    PLOT_DIR,
    "HRA000437_SET_recovery_QC_summary.png"
  ),
  p_qc,
  width = 9.5,
  height = 8.5,
  dpi = 320
)

# ==============================================================================
# 6. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "HRA000437_M5_2_4_2_SpatialEcoTyper_deconvolution_report.txt"
)

sink(report_file)

cat("HRA000437 M5.2.4.2 — SPATIAL ECOTYPER VISIUM RECOVERY\n")
cat("========================================================\n\n")

cat("PACKAGE\n")
cat(
  "SpatialEcoTyper version: ",
  as.character(
    packageVersion(
      "SpatialEcoTyper"
    )
  ),
  "\n\n",
  sep = ""
)

cat("DESIGN\n")
cat(
  "4 paired HCC patients, each with N/L/T samples:\n",
  "  N = Adjacent liver\n",
  "  L = Leading Edge\n",
  "  T = Primary Tumor\n\n",
  sep = ""
)

cat("MINIMAL QC\n")
cat(
  "nCount_Spatial >= ",
  QC_MIN_COUNT,
  "\n",
  "nFeature_Spatial >= ",
  QC_MIN_FEATURE,
  "\n",
  "No upper threshold.\n\n",
  sep = ""
)

cat("RECOVERY\n")
cat(
  "Each sample was independently log-normalized and passed to the installed\n",
  "SpatialEcoTyper::DeconvoluteSE with bundled Bulk_SE_Recovery_W.rds.\n",
  "Expected official output: SE1-SE9 + nonSE.\n\n",
  sep = ""
)

cat("CELL-NUMBER WEIGHTING\n")
cat(
  "Spot cell numbers were inferred with SpatialEcoTyper::InferNCells using\n",
  "avg.number = ",
  AVG_CELLS_PER_SPOT,
  ".\n\n",
  sep = ""
)

cat("SAMPLE-LEVEL QC\n")
print(sample_qc)
cat("\n")

cat("OUTPUT REPRESENTATIONS\n")
cat(
  "1) Official SpatialEcoTyper fractions: SE1-SE9 + nonSE.\n",
  "2) SE-only composition: nonSE excluded and SE1-SE9 renormalized to sum to 1.\n",
  "3) Slide-level composition is weighted by inferred cell number per spot.\n\n",
  sep = ""
)

cat("ANALYSIS BOUNDARY\n")
cat(
  "No N/L/T trajectory or statistical test is performed in M5.2.4.2.\n",
  "After reviewing recovery QC, M5.2.4.3 will directly test the prespecified\n",
  "GSE272362-derived hypotheses for SE5 and SE7, with All-9 SE as background.\n",
  sep = ""
)

sink()

message("")
message("M5.2.4.2 complete.")
message("Priority outputs:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "HRA000437_SET_recovery_QC_summary.tsv"
  )
)
message(
  "  ",
  file.path(
    PLOT_DIR,
    "HRA000437_SET_recovery_QC_summary.png"
  )
)
message(
  "  ",
  file.path(
    PLOT_DIR,
    "HRA000437_SET_nonSE_QC.png"
  )
)
message(
  "  ",
  file.path(
    PLOT_DIR,
    "HRA000437_All9SE_slide_level_landscape.png"
  )
)
message("")
message("Combined spot-level object:")
message(
  "  ",
  file.path(
    RDS_DIR,
    "HRA000437_All12_SET_spot_predictions.rds"
  )
)
