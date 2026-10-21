#!/usr/bin/env Rscript

# ==============================================================================
# Standardize GSE225857 spatial + author-processed scRNA files
#
# SOURCE
#   ./SE_metastasis/data/source/01_panCancer_LM/spatial/GSE225857_RAW
#
# STANDARDIZED OUTPUT
#   ./SE_metastasis/data/standardized/01_panCancer_LM/
#   ├── spatial/
#   │   └── GSE225857/
#   │       ├── manifest/
#   │       └── samples/
#   │           ├── C1_PT/
#   │           ├── C2_PT/
#   │           ├── C3_PT/
#   │           ├── C4_PT/
#   │           ├── L1_LM/
#   │           └── L2_LM/
#   └── scRNA/
#       └── GSE225857/
#           └── author_processed/
#               ├── immune/
#               └── non_immune/
#
# Design principles
#   1. NEVER modify/delete source files.
#   2. Spatial matrix triplets remain gzip-compressed:
#        barcodes.tsv.gz
#        features.tsv.gz
#        matrix.mtx.gz
#   3. Spatial image/coordinate/json files are decompressed and renamed to
#      standard Space Ranger-like filenames.
#   4. The two scRNA author-processed count/meta pairs are copied as-is.
#   5. A dataset-level sample manifest and file-completeness audit are written.
#   6. Re-running is safe: standardized files are overwritten deterministically.
# ==============================================================================

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

SRC_DIR <- file.path(
  BASE, "data", "source", "01_panCancer_LM",
  "spatial", "GSE225857_RAW"
)

STD_ROOT <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM"
)

SPATIAL_OUT <- file.path(STD_ROOT, "spatial", "GSE225857")
SCRNA_OUT   <- file.path(STD_ROOT, "scRNA", "GSE225857")

MANIFEST_DIR <- file.path(SPATIAL_OUT, "manifest")
SAMPLES_DIR  <- file.path(SPATIAL_OUT, "samples")

dir.create(MANIFEST_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SAMPLES_DIR, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(SRC_DIR)) {
  stop("Source directory not found:\n", SRC_DIR)
}

# ------------------------------------------------------------------------------
# 1. Frozen sample mapping
# ------------------------------------------------------------------------------

sample_map <- data.frame(
  Dataset = "GSE225857",
  GSM = c(
    "GSM7058756", "GSM7058757", "GSM7058758",
    "GSM7058759", "GSM7058760", "GSM7058761"
  ),
  GEO_Prefix = c("C1", "C2", "C3", "C4", "L1", "L2"),
  SampleID = c("C1_PT", "C2_PT", "C3_PT", "C4_PT", "L1_LM", "L2_LM"),
  PatientID = c("C1", "C2", "C3", "C4", "L1", "L2"),
  CancerType = "CRC",
  DiseaseStatus = c("PT", "PT", "PT", "PT", "LM", "LM"),
  TissueSite = c("Colon", "Colon", "Colon", "Colon", "Liver", "Liver"),
  SpatialGroup = c(
    "Primary", "Primary", "Primary", "Primary",
    "LiverMet", "LiverMet"
  ),
  Paired_PT_LM = FALSE,
  Platform = "10x Visium",
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# 2. File helpers
# ------------------------------------------------------------------------------

copy_file_checked <- function(src, dest) {
  if (!file.exists(src)) return(FALSE)

  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)

  ok <- file.copy(
    from = src,
    to = dest,
    overwrite = TRUE,
    copy.mode = TRUE,
    copy.date = TRUE
  )

  if (!ok) stop("Failed to copy:\n", src, "\n->\n", dest)
  TRUE
}

gunzip_copy <- function(src_gz, dest_uncompressed) {
  if (!file.exists(src_gz)) return(FALSE)

  dir.create(dirname(dest_uncompressed), recursive = TRUE, showWarnings = FALSE)

  in_con <- gzfile(src_gz, open = "rb")
  out_con <- file(dest_uncompressed, open = "wb")

  on.exit(try(close(in_con), silent = TRUE), add = TRUE)
  on.exit(try(close(out_con), silent = TRUE), add = TRUE)

  repeat {
    buf <- readBin(in_con, what = "raw", n = 1024 * 1024)
    if (length(buf) == 0) break
    writeBin(buf, out_con)
  }

  close(in_con)
  close(out_con)

  TRUE
}

file_info_row <- function(
    dataset, sample_id, category,
    standardized_relative_path, source_path,
    present, action
) {
  data.frame(
    Dataset = dataset,
    SampleID = sample_id,
    Category = category,
    StandardizedRelativePath = standardized_relative_path,
    SourceFile = basename(source_path),
    SourcePath = source_path,
    Present = present,
    Action = action,
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------------------------
# 3. Source audit
# ------------------------------------------------------------------------------

source_files <- list.files(
  SRC_DIR,
  full.names = FALSE,
  recursive = FALSE,
  all.files = FALSE
)

source_audit <- data.frame(
  FileName = source_files,
  SizeBytes = file.info(file.path(SRC_DIR, source_files))$size,
  stringsAsFactors = FALSE
)

source_audit$FileClass <- ifelse(
  grepl("^GSM7058754_immune_", source_audit$FileName),
  "scRNA_immune",
  ifelse(
    grepl("^GSM7058755_non_immune_", source_audit$FileName),
    "scRNA_non_immune",
    ifelse(
      grepl("^GSM705875[6-9]_|^GSM705876[01]_", source_audit$FileName),
      "spatial",
      "unclassified"
    )
  )
)

write.table(
  source_audit,
  file.path(MANIFEST_DIR, "GSE225857_source_file_audit.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ------------------------------------------------------------------------------
# 4. Standardize six spatial samples
# ------------------------------------------------------------------------------

matrix_suffix_map <- c(
  "barcodes.tsv.gz" = "barcodes.tsv.gz",
  "features.tsv.gz" = "features.tsv.gz",
  "matrix.mtx.gz"   = "matrix.mtx.gz"
)

spatial_suffix_map <- c(
  "tissue_positions_list.csv.gz" = "tissue_positions_list.csv",
  "scalefactors_json.json.gz"    = "scalefactors_json.json",
  "tissue_hires_image.png.gz"    = "tissue_hires_image.png",
  "tissue_lowres_image.png.gz"   = "tissue_lowres_image.png",
  "aligned_fiducials.jpg.gz"     = "aligned_fiducials.jpg",
  "detected_tissue_image.jpg.gz" = "detected_tissue_image.jpg"
)

file_manifest_rows <- list()
k <- 1L

for (i in seq_len(nrow(sample_map))) {

  gsm <- sample_map$GSM[i]
  geo_prefix <- sample_map$GEO_Prefix[i]
  sample_id <- sample_map$SampleID[i]

  sample_dir <- file.path(SAMPLES_DIR, sample_id)
  matrix_dir <- file.path(sample_dir, "filtered_feature_bc_matrix")
  spatial_dir <- file.path(sample_dir, "spatial")

  dir.create(matrix_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(spatial_dir, recursive = TRUE, showWarnings = FALSE)

  for (src_suffix in names(matrix_suffix_map)) {

    source_name <- paste0(gsm, "_", geo_prefix, ".", src_suffix)
    src <- file.path(SRC_DIR, source_name)

    dest_name <- unname(matrix_suffix_map[[src_suffix]])
    dest <- file.path(matrix_dir, dest_name)

    present <- copy_file_checked(src, dest)

    rel <- file.path(
      "samples", sample_id,
      "filtered_feature_bc_matrix",
      dest_name
    )

    file_manifest_rows[[k]] <- file_info_row(
      "GSE225857", sample_id, "matrix",
      rel, src, present, "copy_keep_gzip"
    )
    k <- k + 1L
  }

  for (src_suffix in names(spatial_suffix_map)) {

    source_name <- paste0(gsm, "_", geo_prefix, "_", src_suffix)
    src <- file.path(SRC_DIR, source_name)

    dest_name <- unname(spatial_suffix_map[[src_suffix]])
    dest <- file.path(spatial_dir, dest_name)

    present <- gunzip_copy(src, dest)

    rel <- file.path(
      "samples", sample_id,
      "spatial",
      dest_name
    )

    file_manifest_rows[[k]] <- file_info_row(
      "GSE225857", sample_id, "spatial",
      rel, src, present, "gunzip_copy"
    )
    k <- k + 1L
  }
}

file_manifest <- do.call(rbind, file_manifest_rows)

write.table(
  file_manifest,
  file.path(MANIFEST_DIR, "GSE225857_standardized_file_manifest.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ------------------------------------------------------------------------------
# 5. Standardize author-processed scRNA files
# ------------------------------------------------------------------------------

scrna_files <- data.frame(
  GSM = c(
    "GSM7058754", "GSM7058754",
    "GSM7058755", "GSM7058755"
  ),
  Group = c(
    "immune", "immune",
    "non_immune", "non_immune"
  ),
  SourceFile = c(
    "GSM7058754_immune_counts.txt.gz",
    "GSM7058754_immune_meta.txt.gz",
    "GSM7058755_non_immune_counts.txt.gz",
    "GSM7058755_non_immune_meta.txt.gz"
  ),
  DestFile = c(
    "counts.txt.gz",
    "meta.txt.gz",
    "counts.txt.gz",
    "meta.txt.gz"
  ),
  stringsAsFactors = FALSE
)

scrna_manifest <- list()

for (i in seq_len(nrow(scrna_files))) {

  group <- scrna_files$Group[i]

  dest_dir <- file.path(
    SCRNA_OUT,
    "author_processed",
    group
  )

  dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)

  src <- file.path(SRC_DIR, scrna_files$SourceFile[i])
  dest <- file.path(dest_dir, scrna_files$DestFile[i])

  present <- copy_file_checked(src, dest)

  scrna_manifest[[i]] <- data.frame(
    Dataset = "GSE225857",
    GSM = scrna_files$GSM[i],
    scRNAGroup = group,
    SourceFile = scrna_files$SourceFile[i],
    StandardizedRelativePath = file.path(
      "author_processed", group,
      scrna_files$DestFile[i]
    ),
    Present = present,
    Action = "copy_keep_gzip",
    stringsAsFactors = FALSE
  )
}

scrna_manifest <- do.call(rbind, scrna_manifest)

dir.create(SCRNA_OUT, recursive = TRUE, showWarnings = FALSE)

write.table(
  scrna_manifest,
  file.path(SCRNA_OUT, "GSE225857_scRNA_file_manifest.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ------------------------------------------------------------------------------
# 6. Add standardized paths to sample manifest
# ------------------------------------------------------------------------------

sample_map$StandardizedSampleDir <- file.path(
  "samples",
  sample_map$SampleID
)

sample_map$MatrixDir <- file.path(
  sample_map$StandardizedSampleDir,
  "filtered_feature_bc_matrix"
)

sample_map$SpatialDir <- file.path(
  sample_map$StandardizedSampleDir,
  "spatial"
)

sample_map$ExpectedFiles <- 9L

sample_completeness <- aggregate(
  Present ~ SampleID,
  data = file_manifest,
  FUN = sum
)

names(sample_completeness)[2] <- "nFilesPresent"

sample_map <- merge(
  sample_map,
  sample_completeness,
  by = "SampleID",
  all.x = TRUE,
  sort = FALSE
)

sample_order <- c("C1_PT", "C2_PT", "C3_PT", "C4_PT", "L1_LM", "L2_LM")
sample_map <- sample_map[match(sample_order, sample_map$SampleID), ]

sample_map$Complete <- sample_map$nFilesPresent == sample_map$ExpectedFiles

write.table(
  sample_map,
  file.path(MANIFEST_DIR, "GSE225857_spatial_manifest.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ------------------------------------------------------------------------------
# 7. Dataset completeness summary
# ------------------------------------------------------------------------------

summary_table <- data.frame(
  Metric = c(
    "Source files detected",
    "Spatial samples expected",
    "Spatial samples complete",
    "Spatial files expected",
    "Spatial files present",
    "scRNA files expected",
    "scRNA files present",
    "Unclassified source files"
  ),
  Value = c(
    nrow(source_audit),
    nrow(sample_map),
    sum(sample_map$Complete, na.rm = TRUE),
    nrow(sample_map) * 9L,
    sum(file_manifest$Present),
    nrow(scrna_files),
    sum(scrna_manifest$Present),
    sum(source_audit$FileClass == "unclassified")
  ),
  stringsAsFactors = FALSE
)

write.table(
  summary_table,
  file.path(MANIFEST_DIR, "GSE225857_standardization_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# ------------------------------------------------------------------------------
# 8. Human-readable report
# ------------------------------------------------------------------------------

report_file <- file.path(
  MANIFEST_DIR,
  "GSE225857_standardization_report.txt"
)

sink(report_file)

cat("GSE225857 STANDARDIZATION REPORT\n")
cat("================================\n\n")

cat("SOURCE\n")
cat(SRC_DIR, "\n\n")

cat("STANDARDIZED SPATIAL OUTPUT\n")
cat(SPATIAL_OUT, "\n\n")

cat("STANDARDIZED scRNA OUTPUT\n")
cat(SCRNA_OUT, "\n\n")

cat("SAMPLE MANIFEST\n")
print(sample_map)
cat("\n")

cat("SUMMARY\n")
print(summary_table)
cat("\n")

cat("IMPORTANT ANALYSIS NOTE\n")
cat("- Spatial cohort: 4 CRC primary slides + 2 CRC liver-metastasis slides.\n")
cat("- These six spatial samples are treated as unpaired PT vs LM samples.\n")
cat("- Source directory remains untouched.\n")
cat("- Matrix triplets remain gzip-compressed.\n")
cat("- Spatial images / coordinates / scalefactors are decompressed.\n")
cat("- scRNA immune/non-immune author-processed files are copied to the sibling scRNA tree.\n")

sink()

# ------------------------------------------------------------------------------
# 9. Final console output + hard completeness checks
# ------------------------------------------------------------------------------

cat("\nGSE225857 standardization complete.\n")
cat("Spatial output:\n  ", SPATIAL_OUT, "\n", sep = "")
cat("scRNA output:\n  ", SCRNA_OUT, "\n", sep = "")
cat("Manifest:\n  ",
    file.path(MANIFEST_DIR, "GSE225857_spatial_manifest.tsv"),
    "\n", sep = "")
cat("Report:\n  ", report_file, "\n\n", sep = "")

if (!all(sample_map$Complete)) {
  warning(
    "One or more spatial samples are incomplete. Check:\n",
    file.path(MANIFEST_DIR, "GSE225857_standardized_file_manifest.tsv")
  )
}

if (!all(scrna_manifest$Present)) {
  warning(
    "One or more scRNA author-processed files are missing. Check:\n",
    file.path(SCRNA_OUT, "GSE225857_scRNA_file_manifest.tsv")
  )
}
