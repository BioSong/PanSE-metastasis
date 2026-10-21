#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.3.2 — GSE272362 independent paired PT->HM SE analysis
#
# Script:
#   M5_2_3_2_GSE272362_paired_PT_HM_SE_analysis.R
#
# MAJOR REVISION
#   1) Primary paired analysis uses logit-transformed SE proportions.
#   2) Primary paired effect = logit(SE proportion in HM) - logit(SE proportion in PT).
#   3) Raw proportion change is retained for direct interpretation.
#   4) arcsin(sqrt(p)) change is retained as transformation sensitivity.
#   5) Fixes the previous data.table column-name failure by explicitly constructing
#      named composition columns and validating them before aggregation.
#   6) If the previous run already completed all 22 SpatialEcoTyper sections,
#      this script will REUSE the saved spot-level deconvolution file and will
#      NOT rerun SpatialEcoTyper.
#
# ANALYTIC POSITION
#   GSE272362 is analyzed independently as the principal spatial cohort.
#   No other spatial cohort is used to define inclusion, thresholds, or effects.
#
# PRIMARY QUESTION
#   Across genuinely paired PDAC patients, how do SE1-SE9 change from
#   primary tumor (PT) to hepatic metastasis (HM)?
#
# PRIMARY METRIC
#   DeltaLogit = logit(p_HM) - logit(p_PT)
#
#   Positive -> relative gain in HM
#   Negative -> relative loss in HM
#
# SUPPORTING METRICS
#   DeltaProportion = p_HM - p_PT
#   DeltaArcsin     = asin(sqrt(p_HM)) - asin(sqrt(p_PT))
#
# BIOLOGICAL UNIT
#   Patient, not spot.
#
# MULTIPLE HM SECTIONS
#   Multiple HM sections from one patient are first aggregated within that
#   patient/status. Primary aggregation = equal section mean.
#   Inferred-cell-number-weighted section aggregation = sensitivity.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(SpatialEcoTyper)
  library(Matrix)
  library(data.table)
  library(ggplot2)
})

set.seed(20260831)

# ------------------------------------------------------------------------------
# 0. Paths and frozen settings
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

INPUT_FILE <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362", "PDAC_Updated.rds"
)

MANIFEST_FILE <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362", "manifest",
  "GSE272362_spatial_manifest.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_2_paired_PT_HM_SE_analysis"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (!file.exists(MANIFEST_FILE)) stop("Missing manifest: ", MANIFEST_FILE)

SE_LEVELS <- paste0("SE", 1:9)
MODEL_LEVELS <- c("NonSE", SE_LEVELS)
FOCUS_SE <- c("SE5", "SE7")

NCORES <- 4L
NSAMPLE_PER_RUN <- 500L

# For logit only. This does not change the stored raw proportions.
LOGIT_EPS <- 1e-6

# Reuse output from the previous 22/22 deconvolution if available.
REUSE_EXISTING_SPOT_DECONV <- TRUE

SPOT_FILE <- file.path(
  TABLE_DIR,
  "GSE272362_PT_HM_spot_SE_deconvolution.tsv.gz"
)

SECTION_OFFICIAL_FILE <- file.path(
  TABLE_DIR,
  "GSE272362_section_SE_abundance_official.tsv"
)

SECTION_SEONLY_FILE <- file.path(
  TABLE_DIR,
  "GSE272362_section_SEonly_composition.tsv"
)

DECONV_AUDIT_FILE <- file.path(
  TABLE_DIR,
  "GSE272362_SE_deconvolution_audit.tsv"
)

# ------------------------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------------------------

safe_mean <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(mean(x, na.rm = TRUE))
}

safe_median <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
}

safe_min <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(min(x, na.rm = TRUE))
}

safe_max <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(max(x, na.rm = TRUE))
}

clip_prop <- function(p, eps = LOGIT_EPS) {
  pmin(pmax(as.numeric(p), eps), 1 - eps)
}

logit_transform <- function(p) {
  qlogis(clip_prop(p))
}

arcsin_sqrt_transform <- function(p) {
  asin(sqrt(pmin(pmax(as.numeric(p), 0), 1)))
}

weighted_fraction <- function(frac_mat, weights) {

  w <- as.numeric(weights)

  if (
    length(w) != nrow(frac_mat) ||
    any(!is.finite(w)) ||
    sum(w) <= 0
  ) {
    stop("Invalid inferred-cell weights.")
  }

  ans <- colSums(frac_mat * w) / sum(w)
  ans <- ans / sum(ans)

  ans
}

get_counts <- function(obj, assay = "Spatial") {

  if (!assay %in% Assays(obj)) {
    stop("Assay '", assay, "' not found.")
  }

  SeuratObject::LayerData(
    object = obj,
    assay = assay,
    layer = "counts"
  )
}

log2_cpm <- function(counts) {

  lib_size <- Matrix::colSums(counts)

  ok <- is.finite(lib_size) & lib_size > 0

  if (!all(ok)) {
    counts <- counts[, ok, drop = FALSE]
    lib_size <- lib_size[ok]
  }

  cpm <- counts %*% Matrix::Diagonal(
    x = as.numeric(1e6 / lib_size)
  )

  out <- log1p(cpm) / log(2)

  rownames(out) <- rownames(counts)
  colnames(out) <- colnames(counts)

  out
}

orient_sefracs <- function(sefracs, spot_names) {

  sefracs <- as.matrix(sefracs)

  if (
    nrow(sefracs) == length(spot_names) &&
    !is.null(rownames(sefracs)) &&
    all(spot_names %in% rownames(sefracs))
  ) {
    return(sefracs[spot_names, , drop = FALSE])
  }

  if (
    ncol(sefracs) == length(spot_names) &&
    !is.null(colnames(sefracs)) &&
    all(spot_names %in% colnames(sefracs))
  ) {
    z <- t(sefracs)
    return(z[spot_names, , drop = FALSE])
  }

  if (nrow(sefracs) == length(spot_names)) {
    rownames(sefracs) <- spot_names
    return(sefracs)
  }

  stop(
    "Could not align DeconvoluteSE output. dim=",
    paste(dim(sefracs), collapse = " x "),
    "; expected spots=",
    length(spot_names)
  )
}

extract_ncells <- function(x, spot_names) {

  if (is.matrix(x) || is.data.frame(x)) {

    x <- as.data.frame(x)

    if (ncol(x) != 1) {
      stop("InferNCells returned >1 column.")
    }

    v <- as.numeric(x[[1]])
    names(v) <- rownames(x)
    x <- v
  }

  old_names <- names(x)
  x <- as.numeric(x)

  if (!is.null(old_names)) names(x) <- old_names

  if (
    is.null(names(x)) ||
    length(names(x)) != length(x) ||
    all(names(x) == "")
  ) {

    if (length(x) != length(spot_names)) {
      stop("InferNCells length does not match spots.")
    }

    names(x) <- spot_names
  }

  if (!all(spot_names %in% names(x))) {

    if (length(x) == length(spot_names)) {
      names(x) <- spot_names
    } else {
      stop("Could not align InferNCells output.")
    }
  }

  x[spot_names]
}

# Explicitly constructs named columns.
# This avoids the previous:
#   data.table(..., as.list(official_w))
# ambiguity that caused NonSE/SE1-SE9 to disappear from section_dt.
make_named_section_row <- function(
    image_name,
    patient_id,
    disease_status,
    n_spots,
    sum_ncells,
    values,
    expected_names
) {

  values <- as.numeric(values)

  if (length(values) != length(expected_names)) {
    stop(
      image_name,
      ": expected ",
      length(expected_names),
      " abundance values, observed ",
      length(values)
    )
  }

  abundance_dt <- as.data.table(
    as.list(
      setNames(values, expected_names)
    )
  )

  meta_dt <- data.table(
    ImageName = image_name,
    PatientID = patient_id,
    DiseaseStatus = disease_status,
    nSpots = as.integer(n_spots),
    SumInferredNCells = as.numeric(sum_ncells)
  )

  out <- cbind(meta_dt, abundance_dt)

  missing <- setdiff(expected_names, names(out))

  if (length(missing) > 0) {
    stop(
      image_name,
      ": internal construction error; missing columns: ",
      paste(missing, collapse = ", ")
    )
  }

  out
}

validate_section_table <- function(dt, value_cols, label) {

  required <- c(
    "ImageName",
    "PatientID",
    "DiseaseStatus",
    "nSpots",
    "SumInferredNCells",
    value_cols
  )

  missing <- setdiff(required, names(dt))

  if (length(missing) > 0) {
    stop(
      label,
      " is missing required columns: ",
      paste(missing, collapse = ", "),
      "\nObserved columns:\n",
      paste(names(dt), collapse = ", ")
    )
  }

  invisible(TRUE)
}

# Reconstruct section-level composition from the spot-level file.
# This is the safest reuse path because the previous run successfully created
# named spot-level NonSE/SE1-SE9 columns before failing at patient aggregation.
rebuild_section_tables_from_spots <- function(spot_dt) {

  required <- c(
    "ImageName",
    "PatientID",
    "DiseaseStatus",
    "SET_InferredNCells",
    MODEL_LEVELS
  )

  missing <- setdiff(required, names(spot_dt))

  if (length(missing) > 0) {
    stop(
      "Existing spot deconvolution file cannot be reused; missing columns: ",
      paste(missing, collapse = ", ")
    )
  }

  official <- spot_dt[
    ,
    {
      frac <- as.matrix(.SD)
      w <- SET_InferredNCells

      vals <- weighted_fraction(
        frac,
        w
      )

      c(
        list(
          nSpots = .N,
          SumInferredNCells = sum(
            SET_InferredNCells,
            na.rm = TRUE
          )
        ),
        as.list(
          setNames(
            as.numeric(vals),
            MODEL_LEVELS
          )
        )
      )
    },
    by = .(
      ImageName,
      PatientID,
      DiseaseStatus
    ),
    .SDcols = MODEL_LEVELS
  ]

  validate_section_table(
    official,
    MODEL_LEVELS,
    "Rebuilt official section table"
  )

  # Build SE-only at SECTION level from the official composition.
  seonly <- copy(
    official[
      ,
      c(
        "ImageName",
        "PatientID",
        "DiseaseStatus",
        "nSpots",
        "SumInferredNCells",
        SE_LEVELS
      ),
      with = FALSE
    ]
  )

  denom <- rowSums(
    as.matrix(
      seonly[, ..SE_LEVELS]
    )
  )

  if (any(!is.finite(denom) | denom <= 0)) {
    stop("Invalid SE-only denominator while rebuilding section table.")
  }

  for (se in SE_LEVELS) {
    seonly[
      ,
      (se) := get(se) / denom
    ]
  }

  validate_section_table(
    seonly,
    SE_LEVELS,
    "Rebuilt SE-only section table"
  )

  list(
    official = official,
    seonly = seonly
  )
}

# Robust patient aggregation. It first validates all requested columns.
aggregate_patient <- function(
    section_dt,
    value_cols,
    aggregation = c(
      "Equal_section_mean",
      "InferredCell_weighted_sections"
    )
) {

  aggregation <- match.arg(aggregation)

  validate_section_table(
    section_dt,
    value_cols,
    paste0("Section table for ", aggregation)
  )

  if (aggregation == "Equal_section_mean") {

    out <- section_dt[
      ,
      {
        vals <- lapply(
          value_cols,
          function(v) safe_mean(get(v))
        )

        names(vals) <- value_cols

        c(
          list(
            nSections = .N,
            TotalInferredNCells = sum(
              SumInferredNCells,
              na.rm = TRUE
            )
          ),
          vals
        )
      },
      by = .(
        PatientID,
        DiseaseStatus
      )
    ]

  } else {

    out <- section_dt[
      ,
      {
        vals <- lapply(
          value_cols,
          function(v) {

            x <- get(v)
            w <- SumInferredNCells

            ok <- is.finite(x) &
              is.finite(w) &
              w > 0

            if (!any(ok)) {
              NA_real_
            } else {
              weighted.mean(
                x[ok],
                w = w[ok]
              )
            }
          }
        )

        names(vals) <- value_cols

        c(
          list(
            nSections = .N,
            TotalInferredNCells = sum(
              SumInferredNCells,
              na.rm = TRUE
            )
          ),
          vals
        )
      },
      by = .(
        PatientID,
        DiseaseStatus
      )
    ]
  }

  out[, Aggregation := aggregation]

  missing <- setdiff(value_cols, names(out))

  if (length(missing) > 0) {
    stop(
      "Patient aggregation failed; missing: ",
      paste(missing, collapse = ", ")
    )
  }

  out
}

paired_wilcox <- function(x, y) {

  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) < 3) return(NA_real_)

  suppressWarnings(
    wilcox.test(
      x[ok],
      y[ok],
      paired = TRUE,
      exact = FALSE
    )$p.value
  )
}

# ------------------------------------------------------------------------------
# 2. Manifest / paired cohort
# ------------------------------------------------------------------------------

manifest <- fread(MANIFEST_FILE)

analysis_manifest <- manifest[
  DiseaseStatus %in% c("PT", "HM")
]

analysis_manifest[
  ,
  StatusOrder := match(
    DiseaseStatus,
    c("PT", "HM")
  )
]

analysis_manifest[
  ,
  PatientNumber := suppressWarnings(
    as.integer(
      sub("^PT_", "", PatientID)
    )
  )
]

setorder(
  analysis_manifest,
  PatientNumber,
  StatusOrder,
  SectionWithinPatientStatus
)

paired_patients <- sort(
  intersect(
    analysis_manifest[
      DiseaseStatus == "PT",
      unique(PatientID)
    ],
    analysis_manifest[
      DiseaseStatus == "HM",
      unique(PatientID)
    ]
  )
)

if (length(paired_patients) < 5) {
  stop(
    "Unexpectedly few paired PT-HM patients: ",
    length(paired_patients)
  )
}

fwrite(
  analysis_manifest,
  file.path(
    TABLE_DIR,
    "GSE272362_PT_HM_analysis_manifest.tsv"
  ),
  sep = "\t"
)

fwrite(
  data.table(PatientID = paired_patients),
  file.path(
    TABLE_DIR,
    "GSE272362_primary_paired_patient_set.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 3. Obtain section-level SpatialEcoTyper compositions
#
# Preferred route:
#   reuse prior spot-level deconvolution because old run reached 22/22.
#
# Fallback:
#   rerun SpatialEcoTyper section-by-section.
# ------------------------------------------------------------------------------

reused_previous_deconvolution <- FALSE

if (
  REUSE_EXISTING_SPOT_DECONV &&
  file.exists(SPOT_FILE)
) {

  message(
    "Existing spot-level deconvolution found.\n",
    "Reusing it; SpatialEcoTyper will NOT be rerun:\n",
    SPOT_FILE
  )

  spot_all <- fread(
    SPOT_FILE,
    showProgress = TRUE
  )

  rebuilt <- rebuild_section_tables_from_spots(
    spot_all
  )

  section_official <- rebuilt$official
  section_seonly <- rebuilt$seonly

  reused_previous_deconvolution <- TRUE

  # Preserve / regenerate deconvolution audit if available.
  deconv_audit <- if (file.exists(DECONV_AUDIT_FILE)) {
    fread(DECONV_AUDIT_FILE)
  } else {
    spot_all[
      ,
      .(
        nSpots = .N,
        SumInferredNCells = sum(
          SET_InferredNCells,
          na.rm = TRUE
        )
      ),
      by = .(
        ImageName,
        PatientID,
        DiseaseStatus
      )
    ]
  }

  # Overwrite malformed section files from the previous script with repaired ones.
  fwrite(
    section_official,
    SECTION_OFFICIAL_FILE,
    sep = "\t"
  )

  fwrite(
    section_seonly,
    SECTION_SEONLY_FILE,
    sep = "\t"
  )

} else {

  if (!file.exists(INPUT_FILE)) {
    stop(
      "No reusable spot file and input object not found: ",
      INPUT_FILE
    )
  }

  message("No reusable spot-level output found; running SpatialEcoTyper.")

  set_version <- as.character(
    packageVersion("SpatialEcoTyper")
  )

  default_W_file <- file.path(
    system.file(
      "extdata",
      package = "SpatialEcoTyper"
    ),
    "Bulk_SE_Recovery_W.rds"
  )

  if (!file.exists(default_W_file)) {
    stop(
      "SpatialEcoTyper Visium model not found: ",
      default_W_file
    )
  }

  default_W <- readRDS(default_W_file)
  model_genes <- unique(
    gsub("_.*", "", rownames(default_W))
  )

  message("Reading PDAC_Updated.rds ...")
  t0 <- Sys.time()
  obj <- readRDS(INPUT_FILE)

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

  all_counts <- get_counts(
    obj,
    assay = "Spatial"
  )

  spot_list <- list()
  section_official_list <- list()
  section_seonly_list <- list()
  deconv_audit_list <- list()

  for (i in seq_len(nrow(analysis_manifest))) {

    im <- analysis_manifest$ImageName[i]
    patient <- analysis_manifest$PatientID[i]
    status <- analysis_manifest$DiseaseStatus[i]

    message(
      "\n[",
      i,
      "/",
      nrow(analysis_manifest),
      "] ",
      im,
      " | ",
      patient,
      " | ",
      status
    )

    image_cells <- intersect(
      Cells(obj[[im]]),
      colnames(all_counts)
    )

    if (!length(image_cells)) {
      stop(
        im,
        ": no image spots in Spatial counts."
      )
    }

    counts <- all_counts[
      ,
      image_cells,
      drop = FALSE
    ]

    lib <- Matrix::colSums(counts)
    counts <- counts[
      ,
      is.finite(lib) & lib > 0,
      drop = FALSE
    ]

    keep_gene <- Matrix::rowSums(counts) > 0
    counts <- counts[
      keep_gene,
      ,
      drop = FALSE
    ]

    n_model_overlap <- sum(
      rownames(counts) %in% model_genes
    )

    if (n_model_overlap < 50) {
      stop(
        im,
        ": only ",
        n_model_overlap,
        " model-overlap genes."
      )
    }

    message(
      "  spots=",
      ncol(counts),
      "; detected genes=",
      nrow(counts),
      "; model overlap=",
      n_model_overlap
    )

    normdat <- log2_cpm(counts)

    t1 <- Sys.time()

    sefracs <- SpatialEcoTyper::DeconvoluteSE(
      dat = normdat,
      scale = TRUE,
      nsample.per.run = NSAMPLE_PER_RUN,
      sum2one = TRUE,
      ncores = NCORES
    )

    elapsed_min <- as.numeric(
      difftime(
        Sys.time(),
        t1,
        units = "mins"
      )
    )

    sefracs <- orient_sefracs(
      sefracs,
      colnames(normdat)
    )

    missing_outputs <- setdiff(
      MODEL_LEVELS,
      colnames(sefracs)
    )

    if (length(missing_outputs) > 0) {
      stop(
        im,
        ": missing SE outputs: ",
        paste(
          missing_outputs,
          collapse = ", "
        )
      )
    }

    sefracs <- sefracs[
      ,
      MODEL_LEVELS,
      drop = FALSE
    ]

    ncells_raw <- SpatialEcoTyper::InferNCells(
      normdat
    )

    ncells <- extract_ncells(
      ncells_raw,
      rownames(sefracs)
    )

    official_w <- weighted_fraction(
      sefracs,
      ncells
    )

    seonly_w <- official_w[SE_LEVELS]
    seonly_w <- seonly_w / sum(seonly_w)

    # EXPLICIT named-row construction: fixes previous bug.
    section_official_list[[im]] <- make_named_section_row(
      image_name = im,
      patient_id = patient,
      disease_status = status,
      n_spots = nrow(sefracs),
      sum_ncells = sum(ncells),
      values = official_w,
      expected_names = MODEL_LEVELS
    )

    section_seonly_list[[im]] <- make_named_section_row(
      image_name = im,
      patient_id = patient,
      disease_status = status,
      n_spots = nrow(sefracs),
      sum_ncells = sum(ncells),
      values = seonly_w,
      expected_names = SE_LEVELS
    )

    spot_dt <- as.data.table(
      sefracs,
      keep.rownames = "Barcode"
    )

    spot_dt[
      ,
      SET_InferredNCells :=
        as.numeric(
          ncells[Barcode]
        )
    ]

    denom <- rowSums(
      as.matrix(
        spot_dt[, ..SE_LEVELS]
      )
    )

    if (any(!is.finite(denom) | denom <= 0)) {
      stop(im, ": invalid spot-level SE-only denominator.")
    }

    for (se in SE_LEVELS) {
      spot_dt[
        ,
        paste0("SEonly_", se) :=
          get(se) / denom
      ]
    }

    spot_dt[
      ,
      `:=`(
        ImageName = im,
        PatientID = patient,
        DiseaseStatus = status
      )
    ]

    spot_list[[im]] <- spot_dt

    deconv_audit_list[[im]] <- data.table(
      ImageName = im,
      PatientID = patient,
      DiseaseStatus = status,
      nSpots = nrow(sefracs),
      nDetectedGenes = nrow(counts),
      nModelOverlapGenes = n_model_overlap,
      MaxSumToOneDeviation = max(
        abs(
          rowSums(sefracs) - 1
        ),
        na.rm = TRUE
      ),
      SumInferredNCells = sum(ncells),
      DeconvolutionMinutes = elapsed_min
    )

    rm(
      counts,
      normdat,
      sefracs,
      ncells_raw,
      ncells,
      spot_dt
    )
    gc()
  }

  spot_all <- rbindlist(
    spot_list,
    use.names = TRUE,
    fill = TRUE
  )

  section_official <- rbindlist(
    section_official_list,
    use.names = TRUE,
    fill = TRUE
  )

  section_seonly <- rbindlist(
    section_seonly_list,
    use.names = TRUE,
    fill = TRUE
  )

  deconv_audit <- rbindlist(
    deconv_audit_list,
    use.names = TRUE,
    fill = TRUE
  )

  validate_section_table(
    section_official,
    MODEL_LEVELS,
    "Fresh official section table"
  )

  validate_section_table(
    section_seonly,
    SE_LEVELS,
    "Fresh SE-only section table"
  )

  fwrite(
    spot_all,
    SPOT_FILE,
    sep = "\t"
  )

  fwrite(
    section_official,
    SECTION_OFFICIAL_FILE,
    sep = "\t"
  )

  fwrite(
    section_seonly,
    SECTION_SEONLY_FILE,
    sep = "\t"
  )

  fwrite(
    deconv_audit,
    DECONV_AUDIT_FILE,
    sep = "\t"
  )

  rm(obj, all_counts)
  gc()
}

# Final validation regardless of route.
validate_section_table(
  section_official,
  MODEL_LEVELS,
  "Official section table"
)

validate_section_table(
  section_seonly,
  SE_LEVELS,
  "SE-only section table"
)

# ------------------------------------------------------------------------------
# 4. Patient-level aggregation
# ------------------------------------------------------------------------------

patient_official_primary <- aggregate_patient(
  section_official,
  MODEL_LEVELS,
  aggregation = "Equal_section_mean"
)

patient_official_sensitivity <- aggregate_patient(
  section_official,
  MODEL_LEVELS,
  aggregation = "InferredCell_weighted_sections"
)

patient_seonly_primary <- aggregate_patient(
  section_seonly,
  SE_LEVELS,
  aggregation = "Equal_section_mean"
)

patient_seonly_sensitivity <- aggregate_patient(
  section_seonly,
  SE_LEVELS,
  aggregation = "InferredCell_weighted_sections"
)

patient_official <- rbindlist(
  list(
    patient_official_primary,
    patient_official_sensitivity
  ),
  use.names = TRUE,
  fill = TRUE
)

patient_seonly <- rbindlist(
  list(
    patient_seonly_primary,
    patient_seonly_sensitivity
  ),
  use.names = TRUE,
  fill = TRUE
)

# Numerical renormalization after section aggregation.
for (i in seq_len(nrow(patient_official))) {

  z <- as.numeric(
    patient_official[
      i,
      ..MODEL_LEVELS
    ]
  )

  if (
    any(!is.finite(z)) ||
    sum(z) <= 0
  ) {
    stop(
      "Invalid official patient composition: ",
      patient_official$PatientID[i],
      " / ",
      patient_official$DiseaseStatus[i]
    )
  }

  patient_official[
    i,
    (MODEL_LEVELS) := as.list(
      z / sum(z)
    )
  ]
}

for (i in seq_len(nrow(patient_seonly))) {

  z <- as.numeric(
    patient_seonly[
      i,
      ..SE_LEVELS
    ]
  )

  if (
    any(!is.finite(z)) ||
    sum(z) <= 0
  ) {
    stop(
      "Invalid SE-only patient composition: ",
      patient_seonly$PatientID[i],
      " / ",
      patient_seonly$DiseaseStatus[i]
    )
  }

  patient_seonly[
    i,
    (SE_LEVELS) := as.list(
      z / sum(z)
    )
  ]
}

fwrite(
  patient_official,
  file.path(
    TABLE_DIR,
    "GSE272362_patient_SE_abundance_official.tsv"
  ),
  sep = "\t"
)

fwrite(
  patient_seonly,
  file.path(
    TABLE_DIR,
    "GSE272362_patient_SEonly_composition.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 5. Primary paired patient dataset
# ------------------------------------------------------------------------------

primary_patient <- patient_seonly[
  Aggregation == "Equal_section_mean" &
    PatientID %in% paired_patients
]

pair_complete <- primary_patient[
  ,
  .(
    nStatuses = uniqueN(DiseaseStatus),
    HasPT = any(DiseaseStatus == "PT"),
    HasHM = any(DiseaseStatus == "HM")
  ),
  by = PatientID
]

if (
  any(
    pair_complete$nStatuses != 2 |
    !pair_complete$HasPT |
    !pair_complete$HasHM
  )
) {
  stop("Incomplete PT/HM patient pair after aggregation.")
}

patient_long <- melt(
  primary_patient,
  id.vars = c(
    "PatientID",
    "DiseaseStatus",
    "nSections",
    "TotalInferredNCells",
    "Aggregation"
  ),
  measure.vars = SE_LEVELS,
  variable.name = "SE",
  value.name = "Proportion"
)

patient_long[
  ,
  LogitProportion :=
    logit_transform(Proportion)
]

patient_long[
  ,
  ArcsinSqrtProportion :=
    arcsin_sqrt_transform(Proportion)
]

# ------------------------------------------------------------------------------
# 6. Paired wide table: raw / logit / arcsine
# ------------------------------------------------------------------------------

raw_wide <- dcast(
  patient_long,
  PatientID + SE ~ DiseaseStatus,
  value.var = "Proportion"
)

logit_wide <- dcast(
  patient_long,
  PatientID + SE ~ DiseaseStatus,
  value.var = "LogitProportion"
)

asin_wide <- dcast(
  patient_long,
  PatientID + SE ~ DiseaseStatus,
  value.var = "ArcsinSqrtProportion"
)

setnames(
  raw_wide,
  c("PT", "HM"),
  c("Proportion_PT", "Proportion_HM")
)

setnames(
  logit_wide,
  c("PT", "HM"),
  c("Logit_PT", "Logit_HM")
)

setnames(
  asin_wide,
  c("PT", "HM"),
  c("Arcsin_PT", "Arcsin_HM")
)

paired_delta <- merge(
  raw_wide,
  logit_wide,
  by = c("PatientID", "SE"),
  all = TRUE
)

paired_delta <- merge(
  paired_delta,
  asin_wide,
  by = c("PatientID", "SE"),
  all = TRUE
)

paired_delta[
  ,
  DeltaProportion_HM_minus_PT :=
    Proportion_HM - Proportion_PT
]

paired_delta[
  ,
  DeltaLogit_HM_minus_PT :=
    Logit_HM - Logit_PT
]

paired_delta[
  ,
  DeltaArcsin_HM_minus_PT :=
    Arcsin_HM - Arcsin_PT
]

paired_delta[
  ,
  DirectionLogit := fifelse(
    DeltaLogit_HM_minus_PT > 0,
    "Gain_in_HM",
    fifelse(
      DeltaLogit_HM_minus_PT < 0,
      "Loss_in_HM",
      "No_change"
    )
  )
]

paired_delta[
  ,
  SameDirection_Logit_Raw :=
    sign(
      DeltaLogit_HM_minus_PT
    ) ==
    sign(
      DeltaProportion_HM_minus_PT
    )
]

paired_delta[
  ,
  SameDirection_Logit_Arcsin :=
    sign(
      DeltaLogit_HM_minus_PT
    ) ==
    sign(
      DeltaArcsin_HM_minus_PT
    )
]

paired_delta[
  ,
  PatientNumber :=
    suppressWarnings(
      as.integer(
        sub("^PT_", "", PatientID)
      )
    )
]

paired_delta[
  ,
  SEOrder := match(SE, SE_LEVELS)
]

setorder(
  paired_delta,
  PatientNumber,
  SEOrder
)

paired_delta[
  ,
  c(
    "PatientNumber",
    "SEOrder"
  ) := NULL
]

fwrite(
  paired_delta,
  file.path(
    TABLE_DIR,
    "GSE272362_paired_patient_SE_changes_logit.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 7. All-9-SE paired summary
# ------------------------------------------------------------------------------

paired_summary <- paired_delta[
  ,
  {
    p_logit <- paired_wilcox(
      Logit_PT,
      Logit_HM
    )

    list(
      nPatients = .N,

      nGainLogit = sum(
        DeltaLogit_HM_minus_PT > 0,
        na.rm = TRUE
      ),

      nLossLogit = sum(
        DeltaLogit_HM_minus_PT < 0,
        na.rm = TRUE
      ),

      DirectionConsistency = max(
        sum(
          DeltaLogit_HM_minus_PT > 0,
          na.rm = TRUE
        ),
        sum(
          DeltaLogit_HM_minus_PT < 0,
          na.rm = TRUE
        )
      ) / .N,

      MedianDeltaLogit = safe_median(
        DeltaLogit_HM_minus_PT
      ),

      MeanDeltaLogit = safe_mean(
        DeltaLogit_HM_minus_PT
      ),

      MedianDeltaProportion = safe_median(
        DeltaProportion_HM_minus_PT
      ),

      MeanDeltaProportion = safe_mean(
        DeltaProportion_HM_minus_PT
      ),

      MedianDeltaArcsin = safe_median(
        DeltaArcsin_HM_minus_PT
      ),

      nSameDirection_Logit_Raw = sum(
        SameDirection_Logit_Raw,
        na.rm = TRUE
      ),

      nSameDirection_Logit_Arcsin = sum(
        SameDirection_Logit_Arcsin,
        na.rm = TRUE
      ),

      PairedWilcoxonP_Logit = p_logit
    )
  },
  by = SE
]

paired_summary[
  ,
  FDR_all9_Logit := p.adjust(
    PairedWilcoxonP_Logit,
    method = "BH"
  )
]

paired_summary[
  ,
  SEOrder := match(
    SE,
    SE_LEVELS
  )
]

setorder(
  paired_summary,
  SEOrder
)

paired_summary[
  ,
  SEOrder := NULL
]

fwrite(
  paired_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_paired_PT_HM_logit_summary.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 8. Section-aggregation sensitivity
# ------------------------------------------------------------------------------

sensitivity_patient <- patient_seonly[
  Aggregation == "InferredCell_weighted_sections" &
    PatientID %in% paired_patients
]

sens_long <- melt(
  sensitivity_patient,
  id.vars = c(
    "PatientID",
    "DiseaseStatus",
    "Aggregation"
  ),
  measure.vars = SE_LEVELS,
  variable.name = "SE",
  value.name = "Proportion"
)

sens_long[
  ,
  LogitProportion :=
    logit_transform(Proportion)
]

sens_wide <- dcast(
  sens_long,
  PatientID + SE ~ DiseaseStatus,
  value.var = "LogitProportion"
)

setnames(
  sens_wide,
  c("PT", "HM"),
  c(
    "Logit_PT_sectionWeighted",
    "Logit_HM_sectionWeighted"
  )
)

sens_wide[
  ,
  DeltaLogit_sectionWeighted :=
    Logit_HM_sectionWeighted -
    Logit_PT_sectionWeighted
]

aggregation_sensitivity <- merge(
  paired_delta[
    ,
    .(
      PatientID,
      SE,
      DeltaLogit_equalSection =
        DeltaLogit_HM_minus_PT
    )
  ],
  sens_wide[
    ,
    .(
      PatientID,
      SE,
      DeltaLogit_sectionWeighted
    )
  ],
  by = c(
    "PatientID",
    "SE"
  ),
  all = TRUE
)

aggregation_sensitivity[
  ,
  SameDirection :=
    sign(
      DeltaLogit_equalSection
    ) ==
    sign(
      DeltaLogit_sectionWeighted
    )
]

fwrite(
  aggregation_sensitivity,
  file.path(
    TABLE_DIR,
    "GSE272362_patient_section_aggregation_logit_sensitivity.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 9. Figures
# ------------------------------------------------------------------------------

# 9a. Independent 22-section All-9-SE landscape
section_heat <- melt(
  section_seonly,
  id.vars = c(
    "ImageName",
    "PatientID",
    "DiseaseStatus",
    "nSpots",
    "SumInferredNCells"
  ),
  measure.vars = SE_LEVELS,
  variable.name = "SE",
  value.name = "Composition"
)

section_order <- analysis_manifest$ImageName

section_heat[
  ,
  ImageName := factor(
    ImageName,
    levels = rev(section_order)
  )
]

section_heat[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

p_section <- ggplot(
  section_heat,
  aes(
    x = SE,
    y = ImageName,
    fill = Composition
  )
) +
  geom_tile() +
  scale_fill_viridis_c(
    option = "C",
    name = "SE-only\ncomposition"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE272362 PT/HM All-9-SE spatial landscape",
    subtitle = "Each Visium section is represented independently; NonSE excluded and SE1-SE9 renormalized."
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_text(size = 7)
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_All22sections_All9SE_landscape.png"
  ),
  p_section,
  width = 9.5,
  height = 8.5,
  dpi = 320
)

# 9b. Patient x SE DeltaLogit heatmap
delta_heat <- copy(paired_delta)

patient_order <- paired_patients[
  order(
    suppressWarnings(
      as.integer(
        sub("^PT_", "", paired_patients)
      )
    )
  )
]

delta_heat[
  ,
  PatientID := factor(
    PatientID,
    levels = rev(patient_order)
  )
]

delta_heat[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

max_abs_logit <- max(
  abs(
    delta_heat$DeltaLogit_HM_minus_PT
  ),
  na.rm = TRUE
)

if (
  !is.finite(max_abs_logit) ||
  max_abs_logit == 0
) {
  max_abs_logit <- 1
}

p_delta_heat <- ggplot(
  delta_heat,
  aes(
    x = SE,
    y = PatientID,
    fill = DeltaLogit_HM_minus_PT
  )
) +
  geom_tile() +
  geom_text(
    aes(
      label = sprintf(
        "%+.2f",
        DeltaLogit_HM_minus_PT
      )
    ),
    size = 2.7
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#C4473A",
    midpoint = 0,
    limits = c(
      -max_abs_logit,
      max_abs_logit
    ),
    name = "Delta logit\nHM - PT"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE272362 paired PT-to-HM All-9-SE remodeling",
    subtitle = "Patient-level paired logit-proportion change; positive = relative gain in hepatic metastasis."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_paired_All9SE_DeltaLogit_heatmap.png"
  ),
  p_delta_heat,
  width = 9.2,
  height = 6.2,
  dpi = 320
)

# 9c. All-9 median DeltaLogit
summary_plot <- copy(paired_summary)

summary_plot[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

p_summary <- ggplot(
  summary_plot,
  aes(
    x = SE,
    y = MedianDeltaLogit
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(size = 3) +
  labs(
    x = NULL,
    y = "Median paired Delta logit (HM - PT)",
    title = "GSE272362 All-9-SE paired remodeling summary",
    subtitle = "Effect direction and magnitude are primary; raw proportion and arcsine changes are retained as supporting metrics."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_All9SE_median_paired_DeltaLogit.png"
  ),
  p_summary,
  width = 8.6,
  height = 4.8,
  dpi = 320
)

# 9d. SE5/SE7 raw paired proportions
focus_raw <- patient_long[
  SE %in% FOCUS_SE
]

focus_raw[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = c(
      "PT",
      "HM"
    )
  )
]

focus_raw[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_focus_raw <- ggplot(
  focus_raw,
  aes(
    x = DiseaseStatus,
    y = Proportion,
    group = PatientID
  )
) +
  geom_line(
    linewidth = 0.65,
    alpha = 0.65
  ) +
  geom_point(
    aes(shape = PatientID),
    size = 2.7
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    x = NULL,
    y = "Patient-level SE-only proportion",
    title = "GSE272362 paired SE5 / SE7 PT-to-HM profiles",
    subtitle = "Raw proportions shown for direct interpretation; multiple HM sections are aggregated within patient."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_paired_raw_proportion_profiles.png"
  ),
  p_focus_raw,
  width = 9.0,
  height = 5.0,
  dpi = 320
)

# 9e. SE5/SE7 DeltaLogit
focus_delta <- paired_delta[
  SE %in% FOCUS_SE
]

focus_delta[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_focus_delta <- ggplot(
  focus_delta,
  aes(
    x = SE,
    y = DeltaLogit_HM_minus_PT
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
      width = 0.06,
      height = 0
    )
  ) +
  labs(
    x = NULL,
    y = "Paired Delta logit (HM - PT)",
    title = "GSE272362 SE5 / SE7 paired remodeling",
    subtitle = "Each point is one biological patient."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_SE5_SE7_paired_DeltaLogit.png"
  ),
  p_focus_delta,
  width = 7.4,
  height = 4.8,
  dpi = 320
)

# 9f. Transformation-sensitivity plot
transform_long <- melt(
  paired_delta[
    ,
    .(
      PatientID,
      SE,
      DeltaLogit_HM_minus_PT,
      DeltaArcsin_HM_minus_PT
    )
  ],
  id.vars = c(
    "PatientID",
    "SE"
  ),
  measure.vars = c(
    "DeltaLogit_HM_minus_PT",
    "DeltaArcsin_HM_minus_PT"
  ),
  variable.name = "Metric",
  value.name = "Delta"
)

transform_long[
  ,
  Metric := fifelse(
    Metric == "DeltaLogit_HM_minus_PT",
    "Logit",
    "Arcsine-sqrt"
  )
]

p_transform <- ggplot(
  transform_long,
  aes(
    x = Metric,
    y = Delta,
    group = PatientID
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
    size = 1.8
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y",
    ncol = 3
  ) +
  labs(
    x = NULL,
    y = "Paired transformed-proportion change (HM - PT)",
    title = "GSE272362 transformation sensitivity across All-9 SEs",
    subtitle = "Direction agreement between logit and arcsine-sqrt transformations."
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_All9SE_logit_arcsine_sensitivity.png"
  ),
  p_transform,
  width = 9.5,
  height = 8.2,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 10. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "GSE272362_M5_2_3_2_paired_PT_HM_SE_report.txt"
)

sink(report_file)

cat("GSE272362 M5.2.3.2 — INDEPENDENT PAIRED PT->HM SE ANALYSIS\n")
cat("==========================================================\n\n")

cat("PRIMARY METRIC\n")
cat("DeltaLogit = logit(p_HM) - logit(p_PT)\n")
cat("Positive = relative gain in HM; negative = relative loss in HM.\n\n")

cat("SUPPORTING METRICS\n")
cat("DeltaProportion = raw p_HM - p_PT\n")
cat("DeltaArcsin = asin(sqrt(p_HM)) - asin(sqrt(p_PT))\n\n")

cat("DECONVOLUTION REUSE\n")
cat(
  "Existing spot-level SpatialEcoTyper output reused: ",
  reused_previous_deconvolution,
  "\n\n",
  sep = ""
)

cat("COHORT\n")
cat(
  "PT sections: ",
  sum(
    analysis_manifest$DiseaseStatus == "PT"
  ),
  "\n",
  sep = ""
)
cat(
  "HM sections: ",
  sum(
    analysis_manifest$DiseaseStatus == "HM"
  ),
  "\n",
  sep = ""
)
cat(
  "Paired biological patients: ",
  length(paired_patients),
  "\n",
  sep = ""
)
cat(
  "Patients: ",
  paste(
    paired_patients,
    collapse = ", "
  ),
  "\n\n",
  sep = ""
)

cat("SECTION TABLE VALIDATION\n")
cat(
  "Official columns present: ",
  paste(
    MODEL_LEVELS,
    collapse = ", "
  ),
  "\n",
  sep = ""
)
cat(
  "SE-only columns present: ",
  paste(
    SE_LEVELS,
    collapse = ", "
  ),
  "\n\n",
  sep = ""
)

cat("ALL-9-SE PAIRED SUMMARY\n")
print(paired_summary)
cat("\n")

cat("SE5 / SE7 FOCUS\n")
print(
  paired_summary[
    SE %in% FOCUS_SE
  ]
)
cat("\n")

cat("SE5 / SE7 PATIENT-LEVEL EFFECTS\n")
print(
  paired_delta[
    SE %in% FOCUS_SE,
    .(
      PatientID,
      SE,
      Proportion_PT,
      Proportion_HM,
      DeltaProportion_HM_minus_PT,
      DeltaLogit_HM_minus_PT,
      DeltaArcsin_HM_minus_PT,
      DirectionLogit,
      SameDirection_Logit_Raw,
      SameDirection_Logit_Arcsin
    )
  ]
)
cat("\n")

cat("INTERPRETATION BOUNDARIES\n")
cat(
  "- GSE272362 is analyzed independently.\n",
  "- All 9 SEs remain the background landscape.\n",
  "- SE5 and SE7 are prespecified upstream candidates, not selected here.\n",
  "- Primary effect = paired logit-proportion change.\n",
  "- Raw proportion and arcsine-sqrt changes test interpretability/robustness.\n",
  "- Patient is the statistical unit.\n",
  "- Multiple HM sections are aggregated within patient before pairing.\n",
  "- No liver-tumor spatial boundary is analyzed in this script.\n\n",
  sep = ""
)

cat("NEXT STEP\n")
cat(
  "After reviewing this independent paired landscape, define boundary-eligible\n",
  "HM sections using the independent RCTD Hepatocyte and Tumor Epithelial\n",
  "signals, then examine SE spatial organization along that axis.\n",
  sep = ""
)

sink()

message("M5.2.3.2 complete.")
message("Report: ", report_file)
message(
  "Main summary: ",
  file.path(
    TABLE_DIR,
    "GSE272362_All9SE_paired_PT_HM_logit_summary.tsv"
  )
)
message(
  "Main heatmap: ",
  file.path(
    PLOT_DIR,
    "GSE272362_paired_All9SE_DeltaLogit_heatmap.png"
  )
)
