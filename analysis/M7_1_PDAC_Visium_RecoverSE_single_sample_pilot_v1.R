# ==============================================================================
# M7_1_PDAC_Visium_DeconvoluteSE_single_sample_pilot_v2.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7 multi-site PDAC
#
# PURPOSE
#   Single-sample pilot for Visium Spatial EcoTyper recovery.
#   Default pilot sample: Pt-4A (Core49 Primary PDAC).
#
#   This script ONLY establishes the technical pipeline:
#     GEO Space Ranger H5 + spatial coordinates
#       -> sparse log-normalization
#       -> SpatialEcoTyper::RecoverSE()
#       -> spot-level SE1-SE9 + nonSE abundance
#       -> barcode/coordinate QC + simple spatial maps
#
#   No cross-site comparison and no biological hypothesis testing are performed.
#
# VERSION: v2.0
# DATE: 2026-09-08
#
# OFFICIAL WORKFLOW MATCHED
#   SpatialEcoTyper Visium recovery tutorial:
#     1. Seurat::Read10X_h5()
#     2. Seurat::NormalizeData()
#     3. SpatialEcoTyper::RecoverSE(dat)
#   For Visium, RecoverSE is called WITHOUT celltypes/se_results so that
#   spot-level SE abundances are inferred directly.
#
# INPUT ROOT
#   ./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025/
#
# REQUIRED MANIFEST
#   ./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025/
#       M7_0b_sample_design_annotation.tsv
#
# OUTPUT
#   ./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025/
#       M7_1_Pt-4A_pilot_v2/
#
# NOTES
#   - Source H5 and spatial archives are never modified.
#   - Spatial archive is extracted into the result/pilot directory.
#   - A unique sample-level barcode is stored as CompositeSpotID, while the
#     original 10x barcode is retained for matching the H5 and coordinates.
#   - The dominant class including nonSE and the dominant SE among SE1-SE9 are
#     both retained; they are not interchangeable.
# ==============================================================================

VERSION <- "M7_1_PDAC_Visium_DeconvoluteSE_single_sample_pilot_v2.0"
cat("Running", VERSION, "\n")

# Self-parse when called via Rscript.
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
# 0. User-editable pilot setting
# ------------------------------------------------------------------------------

PILOT_SAMPLE <- "Pt-4A"

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"
raw_dir <- file.path(source_root, "GSE274557_RAW")

std_dir <- "./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025"
manifest_file <- file.path(std_dir, "M7_0b_sample_design_annotation.tsv")

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"
pilot_tag <- paste0("M7_1_", PILOT_SAMPLE, "_pilot_v2")
out_dir <- file.path(results_root, pilot_tag)
extract_dir <- file.path(out_dir, "spatial_extracted")
plot_dir <- file.path(out_dir, "plots")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Required packages
# ------------------------------------------------------------------------------

required_pkgs <- c(
  "data.table",
  "Matrix",
  "Seurat",
  "SpatialEcoTyper",
  "ggplot2"
)

missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing required package(s): ",
    paste(missing_pkgs, collapse = ", "),
    "\nInstall them in the current R environment before rerunning."
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(ggplot2)
})

# hdf5r is required by Seurat::Read10X_h5.
if (!requireNamespace("hdf5r", quietly = TRUE)) {
  stop("Package 'hdf5r' is required by Seurat::Read10X_h5().")
}

# ------------------------------------------------------------------------------
# 2. Load manifest and identify one pilot sample
# ------------------------------------------------------------------------------

if (!file.exists(manifest_file)) {
  stop("Manifest not found: ", manifest_file)
}

manifest <- data.table::fread(
  manifest_file,
  na.strings = c("NA", "")
)

required_manifest_cols <- c(
  "GSM", "SampleLabel", "PatientID", "Site",
  "AnalysisCohort", "IsHumanStudySample", "IsPDX"
)
stopifnot(all(required_manifest_cols %in% names(manifest)))

hit <- manifest[
  SampleLabel == PILOT_SAMPLE &
    IsHumanStudySample == TRUE &
    IsPDX == FALSE
]

if (nrow(hit) != 1L) {
  stop(
    "Expected exactly one human manifest row for PILOT_SAMPLE='",
    PILOT_SAMPLE, "', found ", nrow(hit), "."
  )
}

sample_info <- hit[1]
gsm <- sample_info$GSM
sample_label <- sample_info$SampleLabel
patient_id <- sample_info$PatientID
site <- sample_info$Site
analysis_cohort <- sample_info$AnalysisCohort

cat(
  "Pilot sample:", sample_label,
  "| GSM:", gsm,
  "| Patient:", patient_id,
  "| Site:", site,
  "| Cohort:", analysis_cohort,
  "\n"
)

if (!identical(as.character(analysis_cohort), "Core49_candidate")) {
  warning(
    "Pilot sample is not labelled Core49_candidate in the frozen manifest."
  )
}

# ------------------------------------------------------------------------------
# 3. Locate H5 and spatial archive
# ------------------------------------------------------------------------------

h5_pattern <- paste0(
  "^", gsm, "_", gsub("([\\-])", "\\\\\\1", sample_label),
  "_filtered_feature_bc_matrix\\.h5$"
)

h5_candidates <- list.files(
  raw_dir,
  pattern = "_filtered_feature_bc_matrix\\.h5$",
  full.names = TRUE,
  recursive = FALSE
)

h5_file <- h5_candidates[
  basename(h5_candidates) == paste0(
    gsm, "_", sample_label, "_filtered_feature_bc_matrix.h5"
  )
]

if (length(h5_file) != 1L) {
  # fallback: match GSM + sample label after removing punctuation
  norm_key <- function(x) toupper(gsub("[^A-Z0-9]", "", x))
  keys <- norm_key(basename(h5_candidates))
  target_key <- norm_key(
    paste0(gsm, "_", sample_label, "_filtered_feature_bc_matrix.h5")
  )
  h5_file <- h5_candidates[keys == target_key]
}

if (length(h5_file) != 1L) {
  stop(
    "Could not uniquely identify H5 file for ", sample_label,
    ". Candidates found: ", length(h5_file)
  )
}

spatial_candidates <- list.files(
  raw_dir,
  pattern = "_spatial\\.tar\\.gz$",
  full.names = TRUE,
  recursive = FALSE
)

spatial_archive <- spatial_candidates[
  basename(spatial_candidates) == paste0(
    gsm, "_", sample_label, "_spatial.tar.gz"
  )
]

if (length(spatial_archive) != 1L) {
  norm_key <- function(x) toupper(gsub("[^A-Z0-9]", "", x))
  keys <- norm_key(basename(spatial_candidates))
  target_key <- norm_key(
    paste0(gsm, "_", sample_label, "_spatial.tar.gz")
  )
  spatial_archive <- spatial_candidates[keys == target_key]
}

if (length(spatial_archive) != 1L) {
  stop(
    "Could not uniquely identify spatial archive for ", sample_label,
    ". Candidates found: ", length(spatial_archive)
  )
}

cat("H5:", h5_file, "\n")
cat("Spatial archive:", spatial_archive, "\n")

# ------------------------------------------------------------------------------
# 4. Extract spatial archive into pilot result directory
# ------------------------------------------------------------------------------

existing_extracted <- list.files(
  extract_dir,
  recursive = TRUE,
  full.names = TRUE
)

if (length(existing_extracted) == 0L) {
  utils::untar(
    spatial_archive,
    exdir = extract_dir,
    compressed = "gzip"
  )
}

all_extracted <- list.files(
  extract_dir,
  recursive = TRUE,
  full.names = TRUE,
  include.dirs = FALSE
)

if (length(all_extracted) == 0L) {
  stop("Spatial archive extraction produced no files.")
}

# Support both older tissue_positions_list.csv and newer tissue_positions.csv.
position_candidates <- all_extracted[
  basename(all_extracted) %in% c(
    "tissue_positions_list.csv",
    "tissue_positions.csv"
  )
]

if (length(position_candidates) != 1L) {
  stop(
    "Expected exactly one tissue_positions file after extraction; found ",
    length(position_candidates), ".\nFiles:\n",
    paste(all_extracted, collapse = "\n")
  )
}

position_file <- position_candidates[1]

# ------------------------------------------------------------------------------
# 5. Read raw count matrix
# ------------------------------------------------------------------------------

counts <- Seurat::Read10X_h5(
  filename = h5_file,
  use.names = TRUE,
  unique.features = TRUE
)

# Read10X_h5 can return a named list for multi-assay H5 files.
if (is.list(counts) && !inherits(counts, "Matrix")) {
  if ("Gene Expression" %in% names(counts)) {
    counts <- counts[["Gene Expression"]]
  } else if (length(counts) == 1L) {
    counts <- counts[[1]]
  } else {
    stop(
      "Read10X_h5 returned multiple assays and no 'Gene Expression' assay. ",
      "Assays: ", paste(names(counts), collapse = ", ")
    )
  }
}

if (!inherits(counts, "Matrix")) {
  counts <- Matrix::Matrix(counts, sparse = TRUE)
}

if (is.null(rownames(counts)) || is.null(colnames(counts))) {
  stop("Expression matrix must have gene rownames and spot colnames.")
}

if (anyDuplicated(colnames(counts))) {
  stop("Duplicate spot barcodes detected in the H5 matrix.")
}

n_genes <- nrow(counts)
n_spots <- ncol(counts)

cat(
  "Loaded counts:",
  format(n_genes, big.mark = ","), "genes x",
  format(n_spots, big.mark = ","), "spots\n"
)

# Raw spot QC, kept only for technical audit.
raw_total_counts <- Matrix::colSums(counts)
raw_detected_genes <- Matrix::colSums(counts > 0)

# ------------------------------------------------------------------------------
# 6. Read spatial coordinates robustly
# ------------------------------------------------------------------------------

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
  } else {
    x <- data.table::fread(path, header = TRUE)
    nm <- names(x)

    required_new <- c(
      "barcode",
      "in_tissue",
      "array_row",
      "array_col",
      "pxl_row_in_fullres",
      "pxl_col_in_fullres"
    )

    if (!all(required_new %in% nm)) {
      stop(
        "New-format tissue_positions.csv missing required columns. Found: ",
        paste(nm, collapse = ", ")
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
  }

  x
}

coords_all <- read_positions(position_file)

if (anyDuplicated(coords_all$Barcode)) {
  stop("Duplicate barcodes detected in spatial coordinate file.")
}

# The filtered H5 should correspond to in-tissue spots, but match explicitly.
missing_in_coords <- setdiff(colnames(counts), coords_all$Barcode)
extra_in_coords <- setdiff(coords_all$Barcode, colnames(counts))

if (length(missing_in_coords) > 0L) {
  stop(
    length(missing_in_coords),
    " expression barcodes are missing from the coordinate file."
  )
}

coords <- coords_all[
  match(colnames(counts), Barcode)
]

stopifnot(identical(coords$Barcode, colnames(counts)))

n_in_tissue_h5 <- sum(coords$InTissue == 1, na.rm = TRUE)

cat(
  "Coordinate match: 100%;",
  n_in_tissue_h5, "/", n_spots,
  "H5 spots marked in_tissue=1\n"
)

# Keep every H5 spot because filtered_feature_bc_matrix is already Space Ranger
# filtered output. Flag InTissue for audit rather than silently removing spots.

# ------------------------------------------------------------------------------
# 7. Normalize exactly at the level required by the official Visium tutorial
# ------------------------------------------------------------------------------

cat("Normalizing expression with Seurat::NormalizeData(LogNormalize)...\n")

normdata <- Seurat::NormalizeData(
  object = counts,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)

if (!inherits(normdata, "Matrix")) {
  normdata <- Matrix::Matrix(normdata, sparse = TRUE)
}

stopifnot(identical(colnames(normdata), colnames(counts)))
stopifnot(identical(rownames(normdata), rownames(counts)))

# ------------------------------------------------------------------------------
# 8. Infer predefined Spatial Ecotype abundances at spot level
# ------------------------------------------------------------------------------

# The current SpatialEcoTyper R source defines RecoverSE(dat, celltypes, ...)
# for cell-level recovery. Visium is handled by DeconvoluteSE(), whose
# documentation explicitly accepts log-normalized/logCPM Visium data.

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

cat("SpatialEcoTyper version:", spatialecotyper_version, "\n")
cat("RecoverSE formals:", recover_formals, "\n")
cat("DeconvoluteSE formals:", deconv_formals, "\n")

bulk_model_file <- system.file(
  "extdata",
  "Bulk_SE_Recovery_W.rds",
  package = "SpatialEcoTyper"
)

if (identical(bulk_model_file, "") || !file.exists(bulk_model_file)) {
  stop(
    "Bulk_SE_Recovery_W.rds was not found in the installed SpatialEcoTyper package.",
    "\nPackage version: ", spatialecotyper_version,
    "\nInstalled package path: ", system.file(package = "SpatialEcoTyper"),
    "\nThis pretrained bulk/Visium model is required for DeconvoluteSE()."
  )
}

W_bulk <- readRDS(bulk_model_file)

if (is.null(rownames(W_bulk)) || is.null(colnames(W_bulk))) {
  stop("Bulk_SE_Recovery_W.rds must contain a matrix with row and column names.")
}

cat(
  "Bulk SE model:",
  nrow(W_bulk), "features x", ncol(W_bulk), "components\n"
)
cat(
  "Bulk SE model components:",
  paste(colnames(W_bulk), collapse = ", "),
  "\n"
)

model_genes <- unique(gsub("_.*", "", rownames(W_bulk)))
n_overlap_model_genes <- sum(rownames(normdata) %in% model_genes)

cat(
  "Model gene overlap:",
  n_overlap_model_genes, "/", length(model_genes),
  "model genes found in query\n"
)

if (n_overlap_model_genes < 50L) {
  stop(
    "Too few model genes overlap the Visium matrix: ",
    n_overlap_model_genes,
    ". Check gene symbols / feature naming before proceeding."
  )
}

cat("Running SpatialEcoTyper::DeconvoluteSE() on Visium spots...\n")

recover_start <- Sys.time()

preds_raw <- SpatialEcoTyper::DeconvoluteSE(
  dat = normdata,
  scale = TRUE,
  W = W_bulk,
  nsample.per.run = 500,
  sum2one = TRUE,
  ncores = 8
)

recover_end <- Sys.time()
recover_minutes <- as.numeric(
  difftime(recover_end, recover_start, units = "mins")
)

preds_raw <- as.matrix(preds_raw)
spot_ids <- colnames(normdata)

# Normalize output orientation to spot x component.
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

# Preferred case: final SE1-SE9 labels.
if (all(expected_se %in% raw_components)) {

  preds <- preds_raw[, expected_se, drop = FALSE]

  nonse_raw <- grep("^nonSE$|^NonSE$", raw_components, value = TRUE)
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

# Defensive legacy compatibility: map SE01-SE11 to final SE1-SE9/nonSE.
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
  stop("Final abundance table is missing: ", paste(missing_se, collapse = ", "))
}

nonse_col <- grep(
  "^nonSE$",
  colnames(preds),
  ignore.case = FALSE,
  value = TRUE
)

numeric_pred <- as.matrix(preds[, expected_se, drop = FALSE])

if (any(!is.finite(numeric_pred))) {
  stop("Non-finite values detected in final SE1-SE9 abundance.")
}
if (any(numeric_pred < -1e-10)) {
  stop("Negative SE abundance detected in final SE1-SE9 abundance.")
}

# ------------------------------------------------------------------------------
# 9. Build spot-level output table
# ------------------------------------------------------------------------------

pred_dt <- as.data.table(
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

# Restore H5 barcode order explicitly.
spot <- spot[
  match(colnames(counts), Barcode)
]
stopifnot(identical(spot$Barcode, colnames(counts)))

spot[, SampleLabel := sample_label]
spot[, GSM := gsm]
spot[, PatientID := patient_id]
spot[, Site := site]
spot[, CompositeSpotID := paste0(sample_label, "~", Barcode)]

spot[, TotalCounts := as.numeric(raw_total_counts[Barcode])]
spot[, DetectedGenes := as.numeric(raw_detected_genes[Barcode])]

# Dominant SE among SE1-SE9 only.
se_mat <- as.matrix(spot[, ..expected_se])
spot[, DominantSE := expected_se[max.col(se_mat, ties.method = "first")]]

# Dominant modeled component across SE1-SE9 plus nonSE if present.
class_cols <- c(expected_se, nonse_col)
class_cols <- unique(class_cols[class_cols %in% names(spot)])

class_mat <- as.matrix(spot[, ..class_cols])
spot[, DominantClassAll := class_cols[max.col(class_mat, ties.method = "first")]]

# Sum of final SE1-SE9 abundances; can be <1 only when nonSE is present.
spot[, SumSE1to9 := rowSums(se_mat)]

if (length(nonse_col) == 1L) {
  spot[, nonSE := get(nonse_col)]
}

# Spatial plotting coordinates.
# Pixel Y is inverted for conventional plotting so tissue orientation is not
# vertically mirrored relative to standard image coordinates.
spot[, PlotX := PixelCol]
spot[, PlotY := -PixelRow]

# Put identifiers first.
front_cols <- c(
  "CompositeSpotID", "Barcode", "GSM", "SampleLabel", "PatientID", "Site",
  "InTissue", "ArrayRow", "ArrayCol", "PixelRow", "PixelCol",
  "TotalCounts", "DetectedGenes",
  expected_se,
  if ("nonSE" %in% names(spot)) "nonSE" else NULL,
  "SumSE1to9", "DominantSE", "DominantClassAll", "PlotX", "PlotY"
)
front_cols <- unique(front_cols[front_cols %in% names(spot)])
data.table::setcolorder(
  spot,
  c(front_cols, setdiff(names(spot), front_cols))
)

# ------------------------------------------------------------------------------
# 10. Summary tables
# ------------------------------------------------------------------------------

mean_abund <- data.table(
  SE = expected_se,
  Mean = vapply(expected_se, function(s) mean(spot[[s]], na.rm = TRUE), numeric(1)),
  Median = vapply(expected_se, function(s) median(spot[[s]], na.rm = TRUE), numeric(1)),
  Q25 = vapply(expected_se, function(s) quantile(spot[[s]], 0.25, na.rm = TRUE), numeric(1)),
  Q75 = vapply(expected_se, function(s) quantile(spot[[s]], 0.75, na.rm = TRUE), numeric(1))
)

dominant_counts <- spot[, .N, by = DominantClassAll][order(-N)]
dominant_se_counts <- spot[, .N, by = DominantSE][order(-N)]

# ------------------------------------------------------------------------------
# 11. Output files
# ------------------------------------------------------------------------------

preds_rds <- file.path(
  out_dir,
  paste0("M7_1_", sample_label, "_DeconvoluteSE_preds_v2.rds")
)
saveRDS(preds, preds_rds)

spot_file <- file.path(
  out_dir,
  paste0("M7_1_", sample_label, "_spot_SE_abundance_v2.tsv.gz")
)
data.table::fwrite(
  spot,
  spot_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

mean_file <- file.path(
  out_dir,
  paste0("M7_1_", sample_label, "_SE_summary_v2.tsv")
)
data.table::fwrite(
  mean_abund,
  mean_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

dominant_file <- file.path(
  out_dir,
  paste0("M7_1_", sample_label, "_dominant_class_counts_v2.tsv")
)
data.table::fwrite(
  dominant_counts,
  dominant_file,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

# ------------------------------------------------------------------------------
# 12. Simple spatial QC visualizations
# ------------------------------------------------------------------------------

p_dom <- ggplot(
  spot[InTissue == 1],
  aes(x = PlotX, y = PlotY, color = DominantClassAll)
) +
  geom_point(size = 0.75, alpha = 0.9) +
  coord_equal() +
  labs(
    title = paste0(
      sample_label, " | ", site,
      " | dominant SE deconvolution component"
    ),
    subtitle = if (length(nonse_col) == 1L) "SE1-SE9 + nonSE; technical pilot only" else "SE1-SE9; technical pilot only",
    x = NULL,
    y = NULL,
    color = "Class"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "right"
  )

ggsave(
  filename = file.path(
    plot_dir,
    paste0("M7_1_", sample_label, "_dominant_class_map_v2.png")
  ),
  plot = p_dom,
  width = 8,
  height = 7,
  dpi = 180
)

# Multi-page PDF: one continuous abundance map per SE.
pdf(
  file.path(
    plot_dir,
    paste0("M7_1_", sample_label, "_SE1-SE9_abundance_maps_v2.pdf")
  ),
  width = 7,
  height = 6
)

for (s in expected_se) {
  p <- ggplot(
    spot[InTissue == 1],
    aes(x = PlotX, y = PlotY, color = .data[[s]])
  ) +
    geom_point(size = 0.75) +
    coord_equal() +
    scale_color_viridis_c(option = "viridis") +
    labs(
      title = paste0(sample_label, " | ", s),
      subtitle = "Deconvolved spot-level abundance",
      x = NULL,
      y = NULL,
      color = s
    ) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5)
    )
  print(p)
}

dev.off()

# ------------------------------------------------------------------------------
# 13. QC report
# ------------------------------------------------------------------------------

row_sums_all <- NULL
if (all(class_cols %in% names(spot))) {
  row_sums_all <- rowSums(
    as.matrix(spot[, ..class_cols]),
    na.rm = TRUE
  )
}

package_versions <- vapply(
  c("SpatialEcoTyper", "Seurat", "SeuratObject", "Matrix", "hdf5r"),
  function(p) {
    if (requireNamespace(p, quietly = TRUE)) {
      as.character(utils::packageVersion(p))
    } else {
      NA_character_
    }
  },
  character(1)
)

report_lines <- c(
  paste0("VERSION: ", VERSION),
  "",
  "M7.1 single-sample Visium SE deconvolution pilot",
  "==========================================",
  "",
  "[SAMPLE]",
  paste0("SampleLabel: ", sample_label),
  paste0("GSM: ", gsm),
  paste0("PatientID: ", patient_id),
  paste0("Site: ", site),
  paste0("AnalysisCohort: ", analysis_cohort),
  "",
  "[INPUT]",
  paste0("H5: ", h5_file),
  paste0("Spatial archive: ", spatial_archive),
  paste0("Position file: ", position_file),
  paste0("Genes: ", n_genes),
  paste0("Spots in filtered H5: ", n_spots),
  paste0("H5 spots with InTissue=1: ", n_in_tissue_h5),
  paste0("Coordinate rows total: ", nrow(coords_all)),
  paste0("Coordinate-only barcodes not in filtered H5: ", length(extra_in_coords)),
  "",
  "[RAW SPOT QC]",
  paste0("Median total counts/spot: ", round(median(raw_total_counts), 2)),
  paste0("Median detected genes/spot: ", round(median(raw_detected_genes), 2)),
  paste0("Min total counts/spot: ", min(raw_total_counts)),
  paste0("Max total counts/spot: ", max(raw_total_counts)),
  "",
  "[SE DECONVOLUTION]",
  paste0("SpatialEcoTyper version: ", spatialecotyper_version),
  paste0("RecoverSE formals: ", recover_formals),
  paste0("DeconvoluteSE formals: ", deconv_formals),
  paste0("Bulk model file: ", bulk_model_file),
  paste0("Bulk model dimensions: ", nrow(W_bulk), " x ", ncol(W_bulk)),
  paste0("Bulk model raw components: ", paste(colnames(W_bulk), collapse = ", ")),
  paste0("Model gene overlap: ", n_overlap_model_genes, "/", length(model_genes)),
  paste0("Component mode: ", component_mode),
  paste0("DeconvoluteSE runtime (min): ", round(recover_minutes, 3)),
  paste0("Output rows: ", nrow(preds)),
  paste0("Output columns: ", ncol(preds)),
  paste0("Output column names: ", paste(colnames(preds), collapse = ", ")),
  paste0("All SE1-SE9 finite: ", all(is.finite(numeric_pred))),
  paste0("All SE1-SE9 non-negative: ", all(numeric_pred >= -1e-10)),
  paste0("Median Sum(SE1:SE9): ", round(median(spot$SumSE1to9), 6)),
  if (!is.null(row_sums_all)) {
    paste0(
      "Median Sum(SE1:SE9 + nonSE): ",
      round(median(row_sums_all), 6)
    )
  } else {
    "Median Sum(SE1:SE9 + nonSE): NA"
  },
  "",
  "[DOMINANT CLASS COUNTS]",
  paste(capture.output(print(dominant_counts)), collapse = "\n"),
  "",
  "[DOMINANT SE COUNTS, SE1-SE9 ONLY]",
  paste(capture.output(print(dominant_se_counts)), collapse = "\n"),
  "",
  "[MEAN/MEDIAN SE ABUNDANCE]",
  paste(capture.output(print(mean_abund)), collapse = "\n"),
  "",
  "[PACKAGE VERSIONS]",
  paste(
    paste(names(package_versions), package_versions, sep = ": "),
    collapse = "\n"
  ),
  paste0("R: ", R.version.string),
  "",
  "[OUTPUTS]",
  paste0("Predictions RDS: ", preds_rds),
  paste0("Spot SE table: ", spot_file),
  paste0("SE summary: ", mean_file),
  "",
  "[INTERPRETATION]",
  "This is a technical pilot only.",
  "Do not interpret SE5/SE7 or any other SE biologically from this single sample.",
  "The purpose is to verify H5 loading, normalization, DeconvoluteSE output,",
  "barcode-coordinate matching, and spatial map generation before batch recovery."
)

report_file <- file.path(
  out_dir,
  paste0("M7_1_", sample_label, "_pilot_QC_report_v2.txt")
)
writeLines(report_lines, report_file)

session_file <- file.path(
  out_dir,
  paste0("M7_1_", sample_label, "_sessionInfo_v2.txt")
)
writeLines(capture.output(sessionInfo()), session_file)

cat("\nCompleted:", VERSION, "\n")
cat("Pilot output directory:", out_dir, "\n")
cat("QC report:", report_file, "\n")
cat("Spot-level SE table:", spot_file, "\n")
