# ==============================================================================
# M7_1_PDAC_Visium_DeconvoluteSE_batch_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.1 multi-site PDAC
#
# PURPOSE
#   Formal batch recovery of predefined Spatial Ecotypes in the complete human
#   GSE274557 Visium cohort.
#
#   Frozen cohort:
#     - 55 human Visium sections
#     - Core49_candidate: 49 sections (main downstream cohort)
#     - Additional_primary_multiregion: 6 sections (retained for sensitivity /
#       within-primary heterogeneity; not treated as independent primary samples)
#     - 2 PDX sections excluded
#
#   Workflow:
#     filtered_feature_bc_matrix.h5
#       -> sparse LogNormalize
#       -> SpatialEcoTyper::DeconvoluteSE()
#       -> spot-level SE1-SE9 (+ nonSE)
#       -> sample-level QC / summaries
#       -> combined 55-section spot table
#
# VERSION: v1.0
# DATE: 2026-09-08
#
# IMPORTANT VERSIONING RULE
#   Only the SCRIPT filename carries a code revision suffix (_v1.R, _v2.R, ...).
#   Output folders/files do NOT carry code-revision suffixes unless the analysis
#   itself is substantively redefined.
#
# INPUT
#   ./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025/GSE274557_RAW/
#
# MANIFEST
#   ./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025/
#       M7_0b_sample_design_annotation.tsv
#
# OUTPUT ROOT
#   ./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025/M7_1_SE_recovery/
#
# OUTPUTS
#   M7_1_processing_manifest.tsv
#   M7_1_sample_QC.tsv
#   M7_1_sample_SE_summary.tsv
#   M7_1_all_human_spot_SE_abundance.rds
#   M7_1_all_human_spot_SE_abundance.tsv.gz
#   M7_1_batch_report.txt
#   M7_1_sessionInfo.txt
#
#   cache/
#       <SampleLabel>_SE_recovery.rds
#
#   plots/
#       M7_1_dominant_class_maps.pdf
#       M7_1_SE5_abundance_maps.pdf
#       M7_1_SE7_abundance_maps.pdf
#
# DESIGN RULES
#   - No biological comparison is performed in M7.1.
#   - No spot-level QC threshold is imposed beyond the Space Ranger filtered H5.
#     Low-depth spots are counted and reported, not silently removed.
#   - Samples are processed sequentially; DeconvoluteSE may use multiple cores
#     internally.
#   - Per-sample cache files allow interrupted runs to resume safely.
#   - Core49 vs additional-primary status is retained in every output.
# ==============================================================================

VERSION <- "M7_1_PDAC_Visium_DeconvoluteSE_batch_v1.0"
cat("Running", VERSION, "\n")

# Self-parse when called through Rscript.
.args_all <- commandArgs(trailingOnly = FALSE)
.file_arg <- grep("^--file=", .args_all, value = TRUE)
if (length(.file_arg) == 1L) {
  .this_file <- sub("^--file=", "", .file_arg)
  tryCatch(
    parse(file = .this_file),
    error = function(e) stop("Self-parse failed: ", conditionMessage(e))
  )
}

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. User-editable runtime settings
# ------------------------------------------------------------------------------

NCORES <- 8L
NSAMPLE_PER_RUN <- 500L

# FALSE = reuse valid per-sample cache if present.
# TRUE  = recompute every sample from source H5.
FORCE_RERUN <- FALSE

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"
raw_dir <- file.path(source_root, "GSE274557_RAW")

std_dir <- "./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025"
manifest_file <- file.path(std_dir, "M7_0b_sample_design_annotation.tsv")

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"
out_dir <- file.path(results_root, "M7_1_SE_recovery")
cache_dir <- file.path(out_dir, "cache")
extract_root <- file.path(out_dir, "spatial_extracted")
plot_dir <- file.path(out_dir, "plots")
log_dir <- file.path(out_dir, "logs")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(extract_root, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------------------------

required_pkgs <- c(
  "data.table",
  "Matrix",
  "Seurat",
  "SpatialEcoTyper",
  "ggplot2",
  "hdf5r",
  "scales"
)

missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkgs) > 0L) {
  stop(
    "Missing required package(s): ",
    paste(missing_pkgs, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------------------------

norm_key <- function(x) {
  toupper(gsub("[^A-Z0-9]", "", as.character(x)))
}

safe_write_tsv <- function(x, path) {
  dt <- data.table::copy(data.table::as.data.table(x))
  chr_cols <- names(dt)[vapply(dt, is.character, logical(1))]
  for (cc in chr_cols) {
    data.table::set(
      dt,
      j = cc,
      value = gsub("[\t\r\n]+", " ", dt[[cc]], perl = TRUE)
    )
  }
  data.table::fwrite(
    dt,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
}

patient_number <- function(x) {
  suppressWarnings(as.integer(gsub("[^0-9]", "", x)))
}

locate_sample_file <- function(
  candidates,
  gsm,
  sample_label,
  suffix
) {
  target <- paste0(gsm, "_", sample_label, suffix)

  hit <- candidates[basename(candidates) == target]

  if (length(hit) == 1L) {
    return(hit)
  }

  # punctuation-insensitive fallback
  hit <- candidates[norm_key(basename(candidates)) == norm_key(target)]

  if (length(hit) != 1L) {
    stop(
      "Could not uniquely locate file for ", sample_label,
      " with suffix ", suffix,
      ". Found ", length(hit), " candidate(s)."
    )
  }

  hit
}

read_positions <- function(path) {
  b <- basename(path)

  if (identical(b, "tissue_positions_list.csv")) {
    x <- data.table::fread(path, header = FALSE)

    if (ncol(x) < 6L) {
      stop("Legacy tissue_positions_list.csv has fewer than 6 columns.")
    }

    x <- x[, 1:6]

    data.table::setnames(
      x,
      c(
        "Barcode",
        "InTissue",
        "ArrayRow",
        "ArrayCol",
        "PixelRow",
        "PixelCol"
      )
    )

  } else if (identical(b, "tissue_positions.csv")) {

    x <- data.table::fread(path, header = TRUE)

    required_new <- c(
      "barcode",
      "in_tissue",
      "array_row",
      "array_col",
      "pxl_row_in_fullres",
      "pxl_col_in_fullres"
    )

    if (!all(required_new %in% names(x))) {
      stop(
        "New-format tissue_positions.csv missing required columns. Found: ",
        paste(names(x), collapse = ", ")
      )
    }

    x <- x[, ..required_new]

    data.table::setnames(
      x,
      required_new,
      c(
        "Barcode",
        "InTissue",
        "ArrayRow",
        "ArrayCol",
        "PixelRow",
        "PixelCol"
      )
    )

  } else {
    stop("Unsupported tissue-position filename: ", b)
  }

  x
}

# Standardize DeconvoluteSE output to:
#   rows = spots
#   cols = SE1-SE9 (+ nonSE when present)
standardize_deconv_output <- function(
  preds_raw,
  spot_ids
) {
  preds_raw <- as.matrix(preds_raw)

  if (!is.null(rownames(preds_raw)) &&
      setequal(rownames(preds_raw), spot_ids)) {

    preds_raw <- preds_raw[spot_ids, , drop = FALSE]

  } else if (!is.null(colnames(preds_raw)) &&
             setequal(colnames(preds_raw), spot_ids)) {

    preds_raw <- t(preds_raw[, spot_ids, drop = FALSE])

  } else {
    stop(
      "DeconvoluteSE output cannot be matched to Visium spot barcodes.",
      "\nOutput dim: ", paste(dim(preds_raw), collapse = " x "),
      "\nExpected spots: ", length(spot_ids)
    )
  }

  if (is.null(colnames(preds_raw))) {
    stop("DeconvoluteSE output has no component column names.")
  }

  if (any(!is.finite(preds_raw))) {
    stop("Non-finite values detected in raw DeconvoluteSE output.")
  }

  if (any(preds_raw < -1e-10)) {
    stop("Negative abundance detected in raw DeconvoluteSE output.")
  }

  expected_se <- paste0("SE", 1:9)
  raw_components <- colnames(preds_raw)

  # Current package/model case.
  if (all(expected_se %in% raw_components)) {

    preds <- preds_raw[, expected_se, drop = FALSE]

    nonse_raw <- grep(
      "^nonSE$|^NonSE$",
      raw_components,
      value = TRUE
    )

    if (length(nonse_raw) > 1L) {
      stop("More than one nonSE-like column detected.")
    }

    if (length(nonse_raw) == 1L) {
      preds <- cbind(
        preds,
        nonSE = preds_raw[, nonse_raw, drop = TRUE]
      )
    }

    component_mode <- "Final_SE1-SE9"

  # Defensive compatibility with older 11-component model labels.
  } else if (all(sprintf("SE%02d", 1:11) %in% raw_components)) {

    x <- preds_raw[, sprintf("SE%02d", 1:11), drop = FALSE]

    preds <- cbind(
      SE1 = x[, "SE01"],
      SE2 = x[, "SE02"],
      SE3 = x[, "SE03"],
      SE4 = x[, "SE04"],
      SE5 = x[, "SE05"],
      SE6 = x[, "SE07"],
      SE7 = x[, "SE08"],
      SE8 = x[, "SE10"],
      SE9 = x[, "SE11"],
      nonSE = x[, "SE06"] + x[, "SE09"]
    )

    denom <- rowSums(preds)

    if (any(denom <= 0 | !is.finite(denom))) {
      stop("Invalid abundance sum after legacy component aggregation.")
    }

    preds <- preds / denom
    component_mode <- "Legacy_SE01-SE11_mapped_to_final"

  } else {
    stop(
      "Unexpected DeconvoluteSE component labels: ",
      paste(raw_components, collapse = ", "),
      "\nExpected either SE1-SE9 or legacy SE01-SE11."
    )
  }

  preds <- as.data.frame(preds, check.names = FALSE)

  if (!identical(rownames(preds), spot_ids)) {
    stop("Final SE abundance table is not in exact Visium barcode order.")
  }

  missing_se <- setdiff(expected_se, colnames(preds))

  if (length(missing_se) > 0L) {
    stop(
      "Final abundance table is missing: ",
      paste(missing_se, collapse = ", ")
    )
  }

  numeric_pred <- as.matrix(preds[, expected_se, drop = FALSE])

  if (any(!is.finite(numeric_pred))) {
    stop("Non-finite values detected in final SE1-SE9 abundance.")
  }

  if (any(numeric_pred < -1e-10)) {
    stop("Negative SE abundance detected in final SE1-SE9 abundance.")
  }

  list(
    preds = preds,
    component_mode = component_mode,
    raw_components = raw_components
  )
}

validate_cache <- function(
  cache_obj,
  sample_label,
  gsm
) {
  if (!is.list(cache_obj)) return(FALSE)

  req <- c("spot", "qc", "summary", "meta")
  if (!all(req %in% names(cache_obj))) return(FALSE)

  if (!identical(
    as.character(cache_obj$meta$SampleLabel),
    as.character(sample_label)
  )) return(FALSE)

  if (!identical(
    as.character(cache_obj$meta$GSM),
    as.character(gsm)
  )) return(FALSE)

  spot <- data.table::as.data.table(cache_obj$spot)

  if (!all(paste0("SE", 1:9) %in% names(spot))) return(FALSE)
  if (!"Barcode" %in% names(spot)) return(FALSE)
  if (!"CompositeSpotID" %in% names(spot)) return(FALSE)

  TRUE
}

# ------------------------------------------------------------------------------
# 3. Freeze analysis cohort from M7.0b manifest
# ------------------------------------------------------------------------------

if (!file.exists(manifest_file)) {
  stop("Manifest not found: ", manifest_file)
}

manifest <- data.table::fread(
  manifest_file,
  na.strings = c("NA", "")
)

required_manifest_cols <- c(
  "GSM",
  "SampleLabel",
  "PatientID",
  "Site",
  "AnalysisCohort",
  "IsHumanStudySample",
  "IsPDX"
)

if (!all(required_manifest_cols %in% names(manifest))) {
  stop(
    "Manifest missing required columns: ",
    paste(
      setdiff(required_manifest_cols, names(manifest)),
      collapse = ", "
    )
  )
}

human_manifest <- manifest[
  IsHumanStudySample == TRUE &
    IsPDX == FALSE
]

# Frozen design consistency checks.
if (nrow(human_manifest) != 55L) {
  stop("Expected 55 human Visium sections; found ", nrow(human_manifest), ".")
}

if (human_manifest[
  AnalysisCohort == "Core49_candidate",
  .N
] != 49L) {
  stop("Expected 49 Core49_candidate sections.")
}

if (human_manifest[
  AnalysisCohort == "Additional_primary_multiregion",
  .N
] != 6L) {
  stop("Expected 6 Additional_primary_multiregion sections.")
}

site_counts <- human_manifest[, .N, by = Site]
expected_site_counts <- c(
  Primary = 19L,
  LiM = 16L,
  LuM = 6L,
  PerM = 14L
)

for (ste in names(expected_site_counts)) {
  obs <- site_counts[Site == ste, N]
  if (length(obs) != 1L || obs != expected_site_counts[[ste]]) {
    stop(
      "Unexpected ", ste, " sample count: ",
      ifelse(length(obs) == 0L, 0L, obs),
      "; expected ", expected_site_counts[[ste]], "."
    )
  }
}

human_manifest[, PatientNumber := patient_number(PatientID)]
human_manifest[
  ,
  SiteOrder := match(Site, c("Primary", "LiM", "LuM", "PerM"))
]

data.table::setorder(
  human_manifest,
  PatientNumber,
  SiteOrder,
  SampleLabel
)

processing_manifest <- copy(human_manifest)

processing_manifest[
  ,
  `:=`(
    ProcessingOrder = seq_len(.N),
    ProcessingStatus = "Pending",
    CacheUsed = FALSE,
    ErrorMessage = NA_character_
  )
]

safe_write_tsv(
  processing_manifest,
  file.path(out_dir, "M7_1_processing_manifest.tsv")
)

cat(
  "Frozen human cohort:",
  nrow(human_manifest), "sections |",
  "Core49 =", human_manifest[
    AnalysisCohort == "Core49_candidate",
    .N
  ], "|",
  "Additional primary =", human_manifest[
    AnalysisCohort == "Additional_primary_multiregion",
    .N
  ], "\n"
)

# ------------------------------------------------------------------------------
# 4. Pre-index source files
# ------------------------------------------------------------------------------

h5_candidates <- list.files(
  raw_dir,
  pattern = "_filtered_feature_bc_matrix\\.h5$",
  full.names = TRUE,
  recursive = FALSE
)

spatial_candidates <- list.files(
  raw_dir,
  pattern = "_spatial\\.tar\\.gz$",
  full.names = TRUE,
  recursive = FALSE
)

if (length(h5_candidates) != 57L) {
  warning(
    "Expected 57 total H5 files including PDX; found ",
    length(h5_candidates), "."
  )
}

if (length(spatial_candidates) != 57L) {
  warning(
    "Expected 57 total spatial archives including PDX; found ",
    length(spatial_candidates), "."
  )
}

# ------------------------------------------------------------------------------
# 5. Load SpatialEcoTyper pretrained model once
# ------------------------------------------------------------------------------

spatialecotyper_version <- as.character(
  utils::packageVersion("SpatialEcoTyper")
)

recover_formals <- paste(
  names(formals(SpatialEcoTyper::RecoverSE)),
  collapse = ", "
)

deconv_formals <- paste(
  names(formals(SpatialEcoTyper::DeconvoluteSE)),
  collapse = ", "
)

bulk_model_file <- system.file(
  "extdata",
  "Bulk_SE_Recovery_W.rds",
  package = "SpatialEcoTyper"
)

if (identical(bulk_model_file, "") || !file.exists(bulk_model_file)) {
  stop(
    "Bulk_SE_Recovery_W.rds was not found in SpatialEcoTyper ",
    spatialecotyper_version, "."
  )
}

W_bulk <- readRDS(bulk_model_file)

if (is.null(rownames(W_bulk)) || is.null(colnames(W_bulk))) {
  stop("Bulk_SE_Recovery_W.rds lacks row/column names.")
}

model_genes <- unique(gsub("_.*", "", rownames(W_bulk)))

cat("SpatialEcoTyper version:", spatialecotyper_version, "\n")
cat(
  "Bulk model:",
  nrow(W_bulk), "features x",
  ncol(W_bulk), "components\n"
)
cat(
  "Bulk model components:",
  paste(colnames(W_bulk), collapse = ", "),
  "\n"
)

# ------------------------------------------------------------------------------
# 6. Single-sample processing function
# ------------------------------------------------------------------------------

process_one_sample <- function(info) {

  sample_label <- as.character(info$SampleLabel)
  gsm <- as.character(info$GSM)
  patient_id <- as.character(info$PatientID)
  site <- as.character(info$Site)
  analysis_cohort <- as.character(info$AnalysisCohort)

  cache_file <- file.path(
    cache_dir,
    paste0(sample_label, "_SE_recovery.rds")
  )

  if (!FORCE_RERUN && file.exists(cache_file)) {
    cached <- tryCatch(
      readRDS(cache_file),
      error = function(e) NULL
    )

    if (!is.null(cached) &&
        validate_cache(cached, sample_label, gsm)) {

      cat(
        "[CACHE]",
        sample_label, "|", site, "|", patient_id, "\n"
      )

      return(c(
        cached,
        list(cache_used = TRUE)
      ))
    }
  }

  cat(
    "\n[RUN]",
    sample_label, "|", gsm, "|", patient_id, "|", site,
    "|", analysis_cohort, "\n"
  )

  warnings_seen <- character()

  ans <- withCallingHandlers({

    h5_file <- locate_sample_file(
      h5_candidates,
      gsm,
      sample_label,
      "_filtered_feature_bc_matrix.h5"
    )

    spatial_archive <- locate_sample_file(
      spatial_candidates,
      gsm,
      sample_label,
      "_spatial.tar.gz"
    )

    # Extract spatial metadata to a sample-specific working directory.
    sample_extract_dir <- file.path(
      extract_root,
      sample_label
    )

    dir.create(
      sample_extract_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )

    existing_extracted <- list.files(
      sample_extract_dir,
      recursive = TRUE,
      full.names = TRUE
    )

    if (length(existing_extracted) == 0L) {
      # R auto-detects gzip compression; do not use deprecated compressed=.
      utils::untar(
        spatial_archive,
        exdir = sample_extract_dir
      )
    }

    all_extracted <- list.files(
      sample_extract_dir,
      recursive = TRUE,
      full.names = TRUE,
      include.dirs = FALSE
    )

    position_candidates <- all_extracted[
      basename(all_extracted) %in% c(
        "tissue_positions_list.csv",
        "tissue_positions.csv"
      )
    ]

    if (length(position_candidates) != 1L) {
      stop(
        "Expected exactly one tissue_positions file; found ",
        length(position_candidates), "."
      )
    }

    position_file <- position_candidates[1]

    # Expression matrix.
    counts <- Seurat::Read10X_h5(
      filename = h5_file,
      use.names = TRUE,
      unique.features = TRUE
    )

    if (is.list(counts) && !inherits(counts, "Matrix")) {

      if ("Gene Expression" %in% names(counts)) {
        counts <- counts[["Gene Expression"]]
      } else if (length(counts) == 1L) {
        counts <- counts[[1]]
      } else {
        stop(
          "Read10X_h5 returned multiple assays without a unique ",
          "'Gene Expression' assay."
        )
      }
    }

    if (!inherits(counts, "Matrix")) {
      counts <- Matrix::Matrix(counts, sparse = TRUE)
    }

    if (is.null(rownames(counts)) || is.null(colnames(counts))) {
      stop("Expression matrix lacks gene/spot names.")
    }

    if (anyDuplicated(colnames(counts))) {
      stop("Duplicate spot barcodes in H5.")
    }

    n_genes <- nrow(counts)
    n_spots <- ncol(counts)

    raw_total_counts <- Matrix::colSums(counts)
    raw_detected_genes <- Matrix::colSums(counts > 0)

    # Spatial coordinates.
    coords_all <- read_positions(position_file)

    if (anyDuplicated(coords_all$Barcode)) {
      stop("Duplicate barcodes in spatial coordinate file.")
    }

    missing_in_coords <- setdiff(
      colnames(counts),
      coords_all$Barcode
    )

    if (length(missing_in_coords) > 0L) {
      stop(
        length(missing_in_coords),
        " H5 barcodes missing from coordinates."
      )
    }

    coords <- coords_all[
      match(colnames(counts), Barcode)
    ]

    if (!identical(
      coords$Barcode,
      colnames(counts)
    )) {
      stop("Barcode-coordinate order mismatch after matching.")
    }

    n_in_tissue_h5 <- sum(
      coords$InTissue == 1,
      na.rm = TRUE
    )

    # Normalize exactly as validated in the Pt-4A pilot.
    normdata <- Seurat::NormalizeData(
      object = counts,
      normalization.method = "LogNormalize",
      scale.factor = 10000,
      verbose = FALSE
    )

    if (!inherits(normdata, "Matrix")) {
      normdata <- Matrix::Matrix(
        normdata,
        sparse = TRUE
      )
    }

    if (!identical(
      colnames(normdata),
      colnames(counts)
    )) {
      stop("Normalized matrix spot order changed unexpectedly.")
    }

    # Model gene overlap.
    n_overlap_model_genes <- sum(
      rownames(normdata) %in% model_genes
    )

    if (n_overlap_model_genes < 50L) {
      stop(
        "Too few model genes overlap query matrix: ",
        n_overlap_model_genes, "."
      )
    }

    # SE deconvolution.
    t0 <- Sys.time()

    preds_raw <- SpatialEcoTyper::DeconvoluteSE(
      dat = normdata,
      scale = TRUE,
      W = W_bulk,
      nsample.per.run = NSAMPLE_PER_RUN,
      sum2one = TRUE,
      ncores = NCORES
    )

    t1 <- Sys.time()

    runtime_min <- as.numeric(
      difftime(t1, t0, units = "mins")
    )

    standardized <- standardize_deconv_output(
      preds_raw,
      colnames(normdata)
    )

    preds <- standardized$preds
    component_mode <- standardized$component_mode

    expected_se <- paste0("SE", 1:9)

    pred_dt <- data.table::as.data.table(
      preds,
      keep.rownames = "Barcode"
    )

    spot <- merge(
      coords,
      pred_dt,
      by = "Barcode",
      all.x = TRUE,
      sort = FALSE
    )

    spot <- spot[
      match(colnames(counts), Barcode)
    ]

    if (!identical(
      spot$Barcode,
      colnames(counts)
    )) {
      stop("Final spot table order does not match H5 barcode order.")
    }

    spot[
      ,
      `:=`(
        GSM = gsm,
        SampleLabel = sample_label,
        PatientID = patient_id,
        Site = site,
        AnalysisCohort = analysis_cohort,
        CompositeSpotID = paste0(
          sample_label,
          "~",
          Barcode
        ),
        TotalCounts = as.numeric(
          raw_total_counts[Barcode]
        ),
        DetectedGenes = as.numeric(
          raw_detected_genes[Barcode]
        ),
        PlotX = PixelCol,
        PlotY = -PixelRow
      )
    ]

    se_mat <- as.matrix(
      spot[, ..expected_se]
    )

    spot[
      ,
      DominantSE := expected_se[
        max.col(
          se_mat,
          ties.method = "first"
        )
      ]
    ]

    nonse_col <- grep(
      "^nonSE$",
      names(spot),
      value = TRUE
    )

    class_cols <- unique(
      c(
        expected_se,
        nonse_col
      )
    )

    class_mat <- as.matrix(
      spot[, ..class_cols]
    )

    spot[
      ,
      DominantClassAll := class_cols[
        max.col(
          class_mat,
          ties.method = "first"
        )
      ]
    ]

    spot[
      ,
      SumSE1to9 := rowSums(se_mat)
    ]

    # Model composition check.
    modeled_sum <- rowSums(
      as.matrix(
        spot[, ..class_cols]
      )
    )

    if (any(!is.finite(modeled_sum))) {
      stop("Non-finite modeled composition sums.")
    }

    max_sum_error <- max(
      abs(modeled_sum - 1),
      na.rm = TRUE
    )

    # Sample-level SE summary; raw spot abundance, no inferential statistics.
    sum_cols <- c(
      expected_se,
      if ("nonSE" %in% names(spot)) "nonSE" else NULL
    )

    summary_dt <- data.table::rbindlist(
      lapply(
        sum_cols,
        function(s) {
          data.table(
            GSM = gsm,
            SampleLabel = sample_label,
            PatientID = patient_id,
            Site = site,
            AnalysisCohort = analysis_cohort,
            SE = s,
            Mean = mean(
              spot[[s]],
              na.rm = TRUE
            ),
            Median = median(
              spot[[s]],
              na.rm = TRUE
            ),
            Q25 = as.numeric(
              quantile(
                spot[[s]],
                0.25,
                na.rm = TRUE
              )
            ),
            Q75 = as.numeric(
              quantile(
                spot[[s]],
                0.75,
                na.rm = TRUE
              )
            )
          )
        }
      ),
      fill = TRUE
    )

    # Technical QC only.
    qc_dt <- data.table(
      GSM = gsm,
      SampleLabel = sample_label,
      PatientID = patient_id,
      Site = site,
      AnalysisCohort = analysis_cohort,

      nGenes = n_genes,
      nSpots = n_spots,
      nInTissue = n_in_tissue_h5,
      InTissueFraction = n_in_tissue_h5 / n_spots,

      MedianTotalCounts = median(
        raw_total_counts
      ),
      MedianDetectedGenes = median(
        raw_detected_genes
      ),
      MinTotalCounts = min(
        raw_total_counts
      ),
      MaxTotalCounts = max(
        raw_total_counts
      ),
      MinDetectedGenes = min(
        raw_detected_genes
      ),
      MaxDetectedGenes = max(
        raw_detected_genes
      ),

      nSpots_TotalCounts_lt100 = sum(
        raw_total_counts < 100
      ),
      nSpots_DetectedGenes_lt100 = sum(
        raw_detected_genes < 100
      ),

      ModelGeneOverlap = n_overlap_model_genes,
      ModelGeneTotal = length(model_genes),
      ModelGeneOverlapFraction =
        n_overlap_model_genes / length(model_genes),

      ComponentMode = component_mode,
      RuntimeMin = runtime_min,

      MedianSumSE1to9 = median(
        spot$SumSE1to9
      ),
      MaxModeledSumError = max_sum_error,

      nDominant_nonSE = if (
        "nonSE" %in% class_cols
      ) {
        sum(
          spot$DominantClassAll == "nonSE"
        )
      } else {
        0L
      },

      FractionDominant_nonSE = if (
        "nonSE" %in% class_cols
      ) {
        mean(
          spot$DominantClassAll == "nonSE"
        )
      } else {
        0
      }
    )

    # Reorder key columns.
    front_cols <- c(
      "CompositeSpotID",
      "Barcode",
      "GSM",
      "SampleLabel",
      "PatientID",
      "Site",
      "AnalysisCohort",
      "InTissue",
      "ArrayRow",
      "ArrayCol",
      "PixelRow",
      "PixelCol",
      "TotalCounts",
      "DetectedGenes",
      expected_se,
      if ("nonSE" %in% names(spot)) "nonSE" else NULL,
      "SumSE1to9",
      "DominantSE",
      "DominantClassAll",
      "PlotX",
      "PlotY"
    )

    front_cols <- unique(
      front_cols[
        front_cols %in% names(spot)
      ]
    )

    data.table::setcolorder(
      spot,
      c(
        front_cols,
        setdiff(
          names(spot),
          front_cols
        )
      )
    )

    out <- list(
      spot = spot,
      qc = qc_dt,
      summary = summary_dt,
      meta = list(
        GSM = gsm,
        SampleLabel = sample_label,
        PatientID = patient_id,
        Site = site,
        AnalysisCohort = analysis_cohort,
        ScriptVersion = VERSION,
        SpatialEcoTyperVersion = spatialecotyper_version,
        H5 = h5_file,
        SpatialArchive = spatial_archive,
        PositionFile = position_file
      )
    )

    saveRDS(
      out,
      cache_file,
      compress = TRUE
    )

    rm(
      counts,
      normdata,
      preds_raw,
      preds,
      pred_dt,
      se_mat,
      class_mat
    )
    gc(verbose = FALSE)

    out

  }, warning = function(w) {

    warnings_seen <<- c(
      warnings_seen,
      conditionMessage(w)
    )

    invokeRestart("muffleWarning")
  })

  # Per-sample warning log.
  warn_file <- file.path(
    log_dir,
    paste0(sample_label, "_warnings.txt")
  )

  if (length(warnings_seen) > 0L) {
    writeLines(
      unique(warnings_seen),
      warn_file
    )
  } else if (file.exists(warn_file)) {
    file.remove(warn_file)
  }

  ans$qc[
    ,
    WarningCount := length(
      unique(warnings_seen)
    )
  ]

  ans$meta$Warnings <- unique(
    warnings_seen
  )

  # Refresh cache including warning metadata.
  saveRDS(
    ans,
    cache_file,
    compress = TRUE
  )

  c(
    ans,
    list(cache_used = FALSE)
  )
}

# ------------------------------------------------------------------------------
# 7. Batch processing
# ------------------------------------------------------------------------------

sample_results <- vector(
  "list",
  nrow(human_manifest)
)

failures <- data.table(
  GSM = character(),
  SampleLabel = character(),
  PatientID = character(),
  Site = character(),
  ErrorMessage = character()
)

batch_start <- Sys.time()

for (i in seq_len(nrow(human_manifest))) {

  info <- human_manifest[i]

  cat(
    "\n---",
    i, "/", nrow(human_manifest),
    info$SampleLabel,
    "---\n"
  )

  res <- tryCatch(
    process_one_sample(info),
    error = function(e) {

      failures <<- data.table::rbindlist(
        list(
          failures,
          data.table(
            GSM = as.character(info$GSM),
            SampleLabel = as.character(info$SampleLabel),
            PatientID = as.character(info$PatientID),
            Site = as.character(info$Site),
            ErrorMessage = conditionMessage(e)
          )
        ),
        fill = TRUE
      )

      NULL
    }
  )

  if (is.null(res)) {

    processing_manifest[
      SampleLabel == info$SampleLabel,
      `:=`(
        ProcessingStatus = "FAILED",
        CacheUsed = FALSE,
        ErrorMessage = failures[
          SampleLabel == info$SampleLabel,
          ErrorMessage
        ][1]
      )
    ]

    cat(
      "[FAILED]",
      info$SampleLabel, "\n"
    )

  } else {

    sample_results[[i]] <- res

    processing_manifest[
      SampleLabel == info$SampleLabel,
      `:=`(
        ProcessingStatus = "SUCCESS",
        CacheUsed = isTRUE(res$cache_used),
        ErrorMessage = NA_character_
      )
    ]

    cat(
      "[SUCCESS]",
      info$SampleLabel,
      "| spots =", nrow(res$spot),
      "| runtime =", round(
        res$qc$RuntimeMin,
        3
      ), "min",
      if (isTRUE(res$cache_used)) "| cache" else "",
      "\n"
    )
  }

  safe_write_tsv(
    processing_manifest,
    file.path(
      out_dir,
      "M7_1_processing_manifest.tsv"
    )
  )
}

batch_end <- Sys.time()

# Keep only successful objects.
sample_results <- sample_results[
  !vapply(
    sample_results,
    is.null,
    logical(1)
  )
]

# ------------------------------------------------------------------------------
# 8. Aggregate successful samples
# ------------------------------------------------------------------------------

if (length(sample_results) == 0L) {
  stop("No samples completed successfully.")
}

qc_all <- data.table::rbindlist(
  lapply(
    sample_results,
    `[[`,
    "qc"
  ),
  fill = TRUE,
  use.names = TRUE
)

summary_all <- data.table::rbindlist(
  lapply(
    sample_results,
    `[[`,
    "summary"
  ),
  fill = TRUE,
  use.names = TRUE
)

spot_all <- data.table::rbindlist(
  lapply(
    sample_results,
    `[[`,
    "spot"
  ),
  fill = TRUE,
  use.names = TRUE
)

# Enforce global uniqueness after sample prefixing.
if (anyDuplicated(spot_all$CompositeSpotID)) {
  stop("Duplicate CompositeSpotID detected after batch aggregation.")
}

# Stable sample order.
qc_all[, PatientNumber := patient_number(PatientID)]
qc_all[
  ,
  SiteOrder := match(
    Site,
    c(
      "Primary",
      "LiM",
      "LuM",
      "PerM"
    )
  )
]

data.table::setorder(
  qc_all,
  PatientNumber,
  SiteOrder,
  SampleLabel
)

qc_all[, c("PatientNumber", "SiteOrder") := NULL]

summary_all[, PatientNumber := patient_number(PatientID)]
summary_all[
  ,
  SiteOrder := match(
    Site,
    c(
      "Primary",
      "LiM",
      "LuM",
      "PerM"
    )
  )
]

data.table::setorder(
  summary_all,
  PatientNumber,
  SiteOrder,
  SampleLabel,
  SE
)

summary_all[
  ,
  c(
    "PatientNumber",
    "SiteOrder"
  ) := NULL
]

# ------------------------------------------------------------------------------
# 9. Write formal M7.1 outputs
# ------------------------------------------------------------------------------

safe_write_tsv(
  qc_all,
  file.path(
    out_dir,
    "M7_1_sample_QC.tsv"
  )
)

safe_write_tsv(
  summary_all,
  file.path(
    out_dir,
    "M7_1_sample_SE_summary.tsv"
  )
)

saveRDS(
  spot_all,
  file.path(
    out_dir,
    "M7_1_all_human_spot_SE_abundance.rds"
  ),
  compress = TRUE
)

safe_write_tsv(
  spot_all,
  file.path(
    out_dir,
    "M7_1_all_human_spot_SE_abundance.tsv.gz"
  )
)

if (nrow(failures) > 0L) {
  safe_write_tsv(
    failures,
    file.path(
      out_dir,
      "M7_1_failed_samples.tsv"
    )
  )
} else {
  failed_file <- file.path(
    out_dir,
    "M7_1_failed_samples.tsv"
  )

  if (file.exists(failed_file)) {
    file.remove(failed_file)
  }
}

# ------------------------------------------------------------------------------
# 10. Compact batch spatial QC PDFs
# ------------------------------------------------------------------------------

plot_samples <- unique(
  spot_all[
    ,
    .(
      SampleLabel,
      PatientID,
      Site,
      AnalysisCohort
    )
  ]
)

plot_samples[, PatientNumber := patient_number(PatientID)]
plot_samples[
  ,
  SiteOrder := match(
    Site,
    c(
      "Primary",
      "LiM",
      "LuM",
      "PerM"
    )
  )
]

data.table::setorder(
  plot_samples,
  PatientNumber,
  SiteOrder,
  SampleLabel
)

class_levels <- c(
  paste0("SE", 1:9),
  "nonSE"
)

# A. Dominant component maps.
grDevices::pdf(
  file.path(
    plot_dir,
    "M7_1_dominant_class_maps.pdf"
  ),
  width = 8,
  height = 7,
  onefile = TRUE
)

for (smp in plot_samples$SampleLabel) {

  dd <- spot_all[
    SampleLabel == smp &
      InTissue == 1
  ]

  dd[
    ,
    DominantClassAll := factor(
      DominantClassAll,
      levels = class_levels
    )
  ]

  p <- ggplot(
    dd,
    aes(
      x = PlotX,
      y = PlotY,
      color = DominantClassAll
    )
  ) +
    geom_point(
      size = 0.55,
      alpha = 0.9
    ) +
    coord_equal() +
    scale_color_discrete(
      drop = FALSE,
      limits = class_levels
    ) +
    labs(
      title = paste0(
        smp,
        " | ",
        unique(dd$Site),
        " | dominant SE component"
      ),
      subtitle = unique(
        dd$AnalysisCohort
      ),
      x = NULL,
      y = NULL,
      color = "Class"
    ) +
    theme_void() +
    theme(
      plot.title = element_text(
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        hjust = 0.5
      ),
      legend.position = "right"
    )

  print(p)
}

grDevices::dev.off()

# B. SE5 / SE7 abundance maps with one global scale per SE.
for (se_name in c("SE5", "SE7")) {

  global_q99 <- as.numeric(
    quantile(
      spot_all[[se_name]],
      0.99,
      na.rm = TRUE
    )
  )

  if (!is.finite(global_q99) ||
      global_q99 <= 0) {
    global_q99 <- max(
      spot_all[[se_name]],
      na.rm = TRUE
    )
  }

  pdf_file <- file.path(
    plot_dir,
    paste0(
      "M7_1_",
      se_name,
      "_abundance_maps.pdf"
    )
  )

  grDevices::pdf(
    pdf_file,
    width = 7,
    height = 6,
    onefile = TRUE
  )

  for (smp in plot_samples$SampleLabel) {

    dd <- copy(
      spot_all[
        SampleLabel == smp &
          InTissue == 1
      ]
    )

    dd[
      ,
      PlotAbundance := pmin(
        get(se_name),
        global_q99
      )
    ]

    p <- ggplot(
      dd,
      aes(
        x = PlotX,
        y = PlotY,
        color = PlotAbundance
      )
    ) +
      geom_point(
        size = 0.55
      ) +
      coord_equal() +
      scale_color_viridis_c(
        limits = c(
          0,
          global_q99
        )
      ) +
      labs(
        title = paste0(
          smp,
          " | ",
          unique(dd$Site),
          " | ",
          se_name
        ),
        subtitle = paste0(
          "Common scale across 55 sections; clipped at global 99th percentile = ",
          signif(
            global_q99,
            3
          )
        ),
        x = NULL,
        y = NULL,
        color = se_name
      ) +
      theme_void() +
      theme(
        plot.title = element_text(
          hjust = 0.5
        ),
        plot.subtitle = element_text(
          hjust = 0.5
        )
      )

    print(p)
  }

  grDevices::dev.off()
}

# ------------------------------------------------------------------------------
# 11. Batch report
# ------------------------------------------------------------------------------

batch_runtime_min <- as.numeric(
  difftime(
    batch_end,
    batch_start,
    units = "mins"
  )
)

n_success <- sum(
  processing_manifest$ProcessingStatus == "SUCCESS"
)

n_failed <- sum(
  processing_manifest$ProcessingStatus == "FAILED"
)

n_cache_used <- sum(
  processing_manifest$CacheUsed,
  na.rm = TRUE
)

processed_site_counts <- qc_all[
  ,
  .N,
  by = Site
][order(match(
  Site,
  c(
    "Primary",
    "LiM",
    "LuM",
    "PerM"
  )
))]

processed_cohort_counts <- qc_all[
  ,
  .N,
  by = AnalysisCohort
]

package_versions <- vapply(
  c(
    "SpatialEcoTyper",
    "Seurat",
    "SeuratObject",
    "Matrix",
    "hdf5r",
    "data.table"
  ),
  function(p) {
    if (requireNamespace(
      p,
      quietly = TRUE
    )) {
      as.character(
        utils::packageVersion(p)
      )
    } else {
      NA_character_
    }
  },
  character(1)
)

report_lines <- c(
  paste0(
    "SCRIPT VERSION: ",
    VERSION
  ),
  "",
  "M7.1 PDAC multi-site Visium SE recovery",
  "========================================",
  "",
  "[FROZEN DESIGN]",
  paste0(
    "Human sections expected: 55"
  ),
  paste0(
    "Core49_candidate expected: 49"
  ),
  paste0(
    "Additional_primary_multiregion expected: 6"
  ),
  paste0(
    "PDX excluded: 2"
  ),
  "",
  "[BATCH STATUS]",
  paste0(
    "Successful sections: ",
    n_success
  ),
  paste0(
    "Failed sections: ",
    n_failed
  ),
  paste0(
    "Sections loaded from cache: ",
    n_cache_used
  ),
  paste0(
    "Batch wall time (min): ",
    round(
      batch_runtime_min,
      3
    )
  ),
  "",
  "[PROCESSED SITE COUNTS]",
  paste(
    capture.output(
      print(
        processed_site_counts
      )
    ),
    collapse = "\n"
  ),
  "",
  "[PROCESSED COHORT COUNTS]",
  paste(
    capture.output(
      print(
        processed_cohort_counts
      )
    ),
    collapse = "\n"
  ),
  "",
  "[COMBINED SPOT DATA]",
  paste0(
    "Total spots: ",
    nrow(spot_all)
  ),
  paste0(
    "Unique CompositeSpotID: ",
    data.table::uniqueN(
      spot_all$CompositeSpotID
    )
  ),
  paste0(
    "Median spots/section: ",
    median(
      qc_all$nSpots
    )
  ),
  paste0(
    "Range spots/section: ",
    min(
      qc_all$nSpots
    ),
    " - ",
    max(
      qc_all$nSpots
    )
  ),
  "",
  "[MODEL]",
  paste0(
    "SpatialEcoTyper version: ",
    spatialecotyper_version
  ),
  paste0(
    "RecoverSE formals: ",
    recover_formals
  ),
  paste0(
    "DeconvoluteSE formals: ",
    deconv_formals
  ),
  paste0(
    "Bulk model file: ",
    bulk_model_file
  ),
  paste0(
    "Bulk model dimensions: ",
    nrow(W_bulk),
    " x ",
    ncol(W_bulk)
  ),
  paste0(
    "Bulk model components: ",
    paste(
      colnames(W_bulk),
      collapse = ", "
    )
  ),
  "",
  "[QC OVERVIEW]",
  paste0(
    "Model gene overlap range: ",
    min(
      qc_all$ModelGeneOverlap
    ),
    " - ",
    max(
      qc_all$ModelGeneOverlap
    ),
    " / ",
    unique(
      qc_all$ModelGeneTotal
    )[1]
  ),
  paste0(
    "Median total counts/spot across section medians: ",
    round(
      median(
        qc_all$MedianTotalCounts
      ),
      2
    )
  ),
  paste0(
    "Median detected genes/spot across section medians: ",
    round(
      median(
        qc_all$MedianDetectedGenes
      ),
      2
    )
  ),
  paste0(
    "Maximum modeled-sum error across sections: ",
    signif(
      max(
        qc_all$MaxModeledSumError
      ),
      4
    )
  ),
  "",
  "[IMPORTANT]",
  "No biological comparison is performed in M7.1.",
  "No additional spot-level QC threshold is imposed in this batch.",
  "The Space Ranger filtered spots are retained, while low-depth spot counts",
  "are explicitly recorded in M7_1_sample_QC.tsv for later review.",
  "Core49_candidate remains the main downstream cohort; the six additional",
  "primary multiregion sections are retained but are not independent primary n.",
  "",
  "[FORMAL OUTPUTS]",
  file.path(
    out_dir,
    "M7_1_processing_manifest.tsv"
  ),
  file.path(
    out_dir,
    "M7_1_sample_QC.tsv"
  ),
  file.path(
    out_dir,
    "M7_1_sample_SE_summary.tsv"
  ),
  file.path(
    out_dir,
    "M7_1_all_human_spot_SE_abundance.rds"
  ),
  file.path(
    out_dir,
    "M7_1_all_human_spot_SE_abundance.tsv.gz"
  ),
  "",
  "[PACKAGE VERSIONS]",
  paste(
    paste(
      names(package_versions),
      package_versions,
      sep = ": "
    ),
    collapse = "\n"
  ),
  paste0(
    "R: ",
    R.version.string
  )
)

writeLines(
  report_lines,
  file.path(
    out_dir,
    "M7_1_batch_report.txt"
  )
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    out_dir,
    "M7_1_sessionInfo.txt"
  )
)

cat("\nBatch processing finished.\n")
cat("Successful:", n_success, "/ 55\n")
cat("Failed:", n_failed, "\n")
cat("Output directory:", out_dir, "\n")
cat(
  "Report:",
  file.path(
    out_dir,
    "M7_1_batch_report.txt"
  ),
  "\n"
)

if (n_failed > 0L) {
  stop(
    "M7.1 batch is INCOMPLETE: ",
    n_failed,
    " sample(s) failed. See M7_1_failed_samples.tsv."
  )
}

if (n_success != 55L) {
  stop(
    "M7.1 batch completed without explicit failures but success count is ",
    n_success,
    ", expected 55."
  )
}

cat(
  "\nCompleted:",
  VERSION,
  "\n"
)
