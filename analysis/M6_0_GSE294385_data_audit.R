#!/usr/bin/env Rscript

# ============================================================
# M6.0 — GSE294385 minimal data-structure audit
#
# Design principle:
#   standardized/ contains only compact files needed downstream.
#   No previews, no duplicated metadata dumps, no temporary audit tables.
#
# Outputs:
#   metadata/M6_0_sample_archive_manifest.tsv
#   metadata/M6_0_archive_structure.tsv
#   reports/M6_0_data_audit_report.txt
# ============================================================

options(stringsAsFactors = FALSE, width = 220)

source_dir <- "./SE_metastasis/data/source/02_MicroMacro/GSE294385"
raw_dir    <- file.path(source_dir, "GSE294385_RAW")

std_root <- "./SE_metastasis/data/standardized/02_MicroMacro/GSE294385_CRC_MicroMacro_Visium"
metadata_dir <- file.path(std_root, "metadata")
reports_dir  <- file.path(std_root, "reports")

dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)

report_file <- file.path(reports_dir, "M6_0_data_audit_report.txt")

write_tsv <- function(x, path) {
  utils::write.table(
    x, file = path, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE, na = "NA"
  )
}

required_files <- c(
  "visium_meta_raw.rds",
  "visium_meta_after_qc.rds",
  "mmc2.xlsx",
  "mmc1.pdf",
  "Figure2A.R",
  "FigureS1B_C.R",
  "Spatial_nb_dis.R"
)

if (!dir.exists(source_dir)) stop("Source directory not found: ", source_dir)

missing_files <- required_files[
  !file.exists(file.path(source_dir, required_files))
]

if (length(missing_files)) {
  stop("Missing required source files: ", paste(missing_files, collapse = ", "))
}

if (!dir.exists(raw_dir)) {
  stop("Expected extracted sample archive directory not found: ", raw_dir)
}

# ------------------------------------------------------------
# 1. RDS structure only; do not export copies
# ------------------------------------------------------------
raw_meta <- readRDS(file.path(source_dir, "visium_meta_raw.rds"))
qc_meta  <- readRDS(file.path(source_dir, "visium_meta_after_qc.rds"))

if (!is.data.frame(raw_meta) || !is.data.frame(qc_meta)) {
  stop("visium_meta_raw.rds and visium_meta_after_qc.rds must both be data.frames.")
}

expected_cols <- c("Barcode", "Layer1", "Layer2", "Layer3")

if (!all(expected_cols %in% names(raw_meta))) {
  stop("Raw RDS missing expected columns: ",
       paste(setdiff(expected_cols, names(raw_meta)), collapse = ", "))
}

if (!all(expected_cols %in% names(qc_meta))) {
  stop("After-QC RDS missing expected columns: ",
       paste(setdiff(expected_cols, names(qc_meta)), collapse = ", "))
}

raw_key <- as.character(raw_meta$Barcode)
qc_key  <- as.character(qc_meta$Barcode)

# ------------------------------------------------------------
# 2. 37 GEO sample archives
# ------------------------------------------------------------
archives <- list.files(
  raw_dir,
  pattern = "\\.tar\\.gz$",
  full.names = TRUE,
  recursive = FALSE
)

if (!length(archives)) stop("No .tar.gz sample archives found in: ", raw_dir)

bn <- basename(archives)
rx <- regexec("^(GSM[0-9]+)_(.+)\\.tar\\.gz$", bn)
rr <- regmatches(bn, rx)

sample_manifest <- base::data.frame(
  GSM = vapply(rr, function(z) if (length(z) == 3L) z[[2]] else NA_character_, character(1)),
  SampleID = vapply(rr, function(z) if (length(z) == 3L) z[[3]] else NA_character_, character(1)),
  archive_file = bn,
  archive_path = normalizePath(archives, mustWork = FALSE),
  archive_size_MB = round(file.info(archives)$size / 1024^2, 3),
  stringsAsFactors = FALSE
)

sample_manifest$SampleSeries <- ifelse(
  grepl("^M-ST-", sample_manifest$SampleID), "M-ST",
  ifelse(grepl("^IX_", sample_manifest$SampleID), "IX", "Other")
)

sample_manifest <- sample_manifest[order(sample_manifest$GSM), , drop = FALSE]

if (any(is.na(sample_manifest$GSM)) || any(is.na(sample_manifest$SampleID))) {
  stop("At least one sample archive filename could not be parsed as GSM_SampleID.tar.gz")
}

if (anyDuplicated(sample_manifest$GSM)) stop("Duplicate GSM accession detected.")
if (anyDuplicated(sample_manifest$SampleID)) stop("Duplicate SampleID detected.")

# Preserve the damaged original GSM8903672 file in GSE294385_RAW/. When a
# verified GEO recovery copy is present, use that copy for the audit and for
# downstream M6.3 through the manifest's archive_path.
sample_manifest$archive_origin <- "GSE294385_RAW"
recovery_archive <- file.path(
  source_dir, "recovery_overrides", "GSM8903672_M-ST-17.tar.gz"
)
if (file.exists(recovery_archive)) {
  j <- which(sample_manifest$GSM == "GSM8903672" &
             sample_manifest$SampleID == "M-ST-17")
  if (length(j) != 1L) stop("GSM8903672 recovery override has no unique sample match.")
  sample_manifest$archive_path[[j]] <- normalizePath(recovery_archive, mustWork=TRUE)
  sample_manifest$archive_size_MB[[j]] <- round(file.info(recovery_archive)$size / 1024^2, 3)
  sample_manifest$archive_origin[[j]] <- "GEO_recovery_override"
}

write_tsv(
  sample_manifest,
  file.path(metadata_dir, "M6_0_sample_archive_manifest.tsv")
)

# ------------------------------------------------------------
# 3. Compact archive-structure summary; do not save member lists
# ------------------------------------------------------------
archive_structure_rows <- vector("list", nrow(sample_manifest))

for (i in seq_len(nrow(sample_manifest))) {
  members <- tryCatch(
    utils::untar(sample_manifest$archive_path[[i]], list = TRUE),
    error = function(e) structure(character(0), ERR = conditionMessage(e))
  )

  err <- attr(members, "ERR")

  if (!is.null(err)) {
    archive_structure_rows[[i]] <- base::data.frame(
      GSM = sample_manifest$GSM[[i]],
      SampleID = sample_manifest$SampleID[[i]],
      n_members = NA_integer_,
      listing_ok = FALSE,
      has_matrix_mtx = NA,
      has_barcodes = NA,
      has_features = NA,
      has_tissue_positions = NA,
      has_scalefactors_json = NA,
      has_hires_image = NA,
      has_lowres_image = NA,
      stringsAsFactors = FALSE
    )
    next
  }

  anyp <- function(pat) any(grepl(pat, members, ignore.case = TRUE))

  archive_structure_rows[[i]] <- base::data.frame(
    GSM = sample_manifest$GSM[[i]],
    SampleID = sample_manifest$SampleID[[i]],
    n_members = length(members),
    listing_ok = TRUE,
    has_matrix_mtx = anyp("matrix\\.mtx(\\.gz)?$"),
    has_barcodes = anyp("barcodes\\.tsv(\\.gz)?$"),
    has_features = anyp("(features|genes)\\.tsv(\\.gz)?$"),
    has_tissue_positions = anyp("tissue_positions(_list)?\\.csv$"),
    has_scalefactors_json = anyp("scalefactors_json\\.json$"),
    has_hires_image = anyp("tissue_hires_image\\.(png|jpg|jpeg)$"),
    has_lowres_image = anyp("tissue_lowres_image\\.(png|jpg|jpeg)$"),
    stringsAsFactors = FALSE
  )
}

archive_structure <- do.call(rbind, archive_structure_rows)

write_tsv(
  archive_structure,
  file.path(metadata_dir, "M6_0_archive_structure.tsv")
)

# ------------------------------------------------------------
# 4. Single compact report
# ------------------------------------------------------------
con <- file(report_file, open = "wt")
sink(con)

cat("============================================================\n")
cat("M6.0 GSE294385 minimal data-structure audit\n")
cat("============================================================\n\n")

cat("[SOURCE]\n")
cat("Source directory: ", source_dir, "\n", sep = "")
cat("Standardized directory: ", std_root, "\n\n", sep = "")

cat("[RDS METADATA]\n")
cat("Raw:      ", nrow(raw_meta), " spots x ", ncol(raw_meta), " columns\n", sep = "")
cat("After-QC: ", nrow(qc_meta),  " spots x ", ncol(qc_meta),  " columns\n", sep = "")
cat("Removed by QC: ", nrow(raw_meta) - nrow(qc_meta), "\n", sep = "")
cat("Columns: ", paste(names(qc_meta), collapse = ", "), "\n", sep = "")
cat("Raw unique Barcode keys: ", length(unique(raw_key)), "\n", sep = "")
cat("QC unique Barcode keys: ", length(unique(qc_key)), "\n", sep = "")
cat("QC keys absent from raw: ", length(setdiff(qc_key, raw_key)), "\n\n", sep = "")

cat("[GEO SAMPLE ARCHIVES]\n")
cat("Total: ", nrow(sample_manifest), "\n", sep = "")
cat("Unique GSM: ", length(unique(sample_manifest$GSM)), "\n", sep = "")
cat("Unique SampleID: ", length(unique(sample_manifest$SampleID)), "\n", sep = "")
cat("GEO recovery overrides: ", sum(sample_manifest$archive_origin == "GEO_recovery_override"), "\n", sep = "")
cat("M-ST: ", sum(sample_manifest$SampleSeries == "M-ST"), "\n", sep = "")
cat("IX: ", sum(sample_manifest$SampleSeries == "IX"), "\n\n", sep = "")

cat("[ARCHIVE STRUCTURE]\n")
cat("Archives listed successfully: ", sum(archive_structure$listing_ok), "/", nrow(archive_structure), "\n", sep = "")
cat("All have matrix.mtx: ", all(archive_structure$has_matrix_mtx %in% TRUE), "\n", sep = "")
cat("All have barcodes.tsv: ", all(archive_structure$has_barcodes %in% TRUE), "\n", sep = "")
cat("All have features/genes.tsv: ", all(archive_structure$has_features %in% TRUE), "\n", sep = "")
cat("All have tissue_positions: ", all(archive_structure$has_tissue_positions %in% TRUE), "\n", sep = "")
cat("All have scalefactors_json: ", all(archive_structure$has_scalefactors_json %in% TRUE), "\n", sep = "")
cat("All have hires image: ", all(archive_structure$has_hires_image %in% TRUE), "\n", sep = "")
cat("All have lowres image: ", all(archive_structure$has_lowres_image %in% TRUE), "\n\n", sep = "")

cat("[OUTPUTS]\n")
cat("metadata/M6_0_sample_archive_manifest.tsv\n")
cat("metadata/M6_0_archive_structure.tsv\n")
cat("reports/M6_0_data_audit_report.txt\n")

sink()
close(con)

rm(raw_meta, qc_meta)
gc()

cat("M6.0 completed.\n")
cat("Report: ", report_file, "\n", sep = "")
