#!/usr/bin/env Rscript

# ============================================================
# M6.1 — GSE294385 minimal sample/spot identity reconstruction
#
# Design principle:
#   Save only files needed downstream.
#
# Confirmed key:
#   Barcode = SampleID~10xBarcode
#
# Outputs:
#   metadata/M6_1_spot_metadata_after_qc.tsv.gz
#   metadata/M6_1_sample_manifest.tsv
#   reports/M6_1_identity_report.txt
#
# Raw spot metadata is used for QC/counting only and is NOT saved.
# ============================================================

options(stringsAsFactors = FALSE, width = 220)

source_dir <- "./SE_metastasis/data/source/02_MicroMacro/GSE294385"

std_root <- "./SE_metastasis/data/standardized/02_MicroMacro/GSE294385_CRC_MicroMacro_Visium"
metadata_dir <- file.path(std_root, "metadata")
reports_dir  <- file.path(std_root, "reports")

dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)

report_file <- file.path(reports_dir, "M6_1_identity_report.txt")

write_tsv <- function(x, path) {
  utils::write.table(
    x, file = path, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE, na = "NA"
  )
}

write_tsvgz <- function(x, path) {
  con <- gzfile(path, open = "wt")
  on.exit(close(con), add = TRUE)
  utils::write.table(
    x, file = con, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE, na = "NA"
  )
}

collapse_unique <- function(x) {
  x <- unique(as.character(x[!is.na(x) & trimws(as.character(x)) != ""]))
  if (!length(x)) return(NA_character_)
  paste(sort(x), collapse = ";")
}

manifest_path <- file.path(metadata_dir, "M6_0_sample_archive_manifest.tsv")
if (!file.exists(manifest_path)) {
  stop("Run M6.0 first. Missing: ", manifest_path)
}

archive_manifest <- utils::read.delim(
  manifest_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

sample_ids <- archive_manifest$SampleID
gsm_by_sample <- setNames(archive_manifest$GSM, archive_manifest$SampleID)

parse_spots <- function(path, keep_full = TRUE) {
  x <- readRDS(path)
  if (!is.data.frame(x)) stop("Expected data.frame: ", path)

  required <- c("Barcode","Layer1","Layer2","Layer3")
  miss <- setdiff(required, names(x))
  if (length(miss)) stop("Missing columns in ", basename(path), ": ", paste(miss, collapse = ", "))

  composite <- as.character(x$Barcode)
  has_sep <- grepl("~", composite, fixed = TRUE)

  sample_id <- rep(NA_character_, length(composite))
  local_barcode <- rep(NA_character_, length(composite))

  sample_id[has_sep] <- sub("~.*$", "", composite[has_sep])
  local_barcode[has_sep] <- sub("^[^~]+~", "", composite[has_sep])

  valid <- sample_id %in% sample_ids

  if (keep_full) {
    out <- base::data.frame(
      CompositeBarcode = composite,
      SampleID = sample_id,
      GSM = unname(gsm_by_sample[sample_id]),
      LocalBarcode = local_barcode,
      Layer1 = as.character(x$Layer1),
      Layer2 = as.character(x$Layer2),
      Layer3 = as.character(x$Layer3),
      stringsAsFactors = FALSE
    )
  } else {
    out <- base::data.frame(
      SampleID = sample_id,
      stringsAsFactors = FALSE
    )
  }

  list(
    data = out,
    total = nrow(x),
    no_separator = sum(!has_sep),
    invalid_sample = sum(has_sep & !valid),
    matched = sum(valid),
    duplicate_composite = sum(duplicated(composite))
  )
}

# Raw: QC/counting only, no large file saved.
raw_spot <- parse_spots(
  file.path(source_dir, "visium_meta_raw.rds"),
  keep_full = FALSE
)

# After-QC: downstream analysis metadata, save once.
qc_spot <- parse_spots(
  file.path(source_dir, "visium_meta_after_qc.rds"),
  keep_full = TRUE
)

write_tsvgz(
  qc_spot$data,
  file.path(metadata_dir, "M6_1_spot_metadata_after_qc.tsv.gz")
)

# ------------------------------------------------------------
# Sample manifest combines all compact sample-level information
# ------------------------------------------------------------
sample_manifest <- archive_manifest[, c(
  "GSM",
  "SampleID",
  "SampleSeries",
  "archive_file",
  "archive_size_MB"
)]

sample_manifest$n_spots_raw <- integer(nrow(sample_manifest))
sample_manifest$n_spots_after_qc <- integer(nrow(sample_manifest))
sample_manifest$n_removed_by_qc <- integer(nrow(sample_manifest))
sample_manifest$Layer1_observed <- NA_character_
sample_manifest$Layer2_observed <- NA_character_
sample_manifest$Layer3_observed <- NA_character_

for (i in seq_len(nrow(sample_manifest))) {
  sid <- sample_manifest$SampleID[[i]]

  nr <- sum(raw_spot$data$SampleID == sid, na.rm = TRUE)
  nq <- sum(qc_spot$data$SampleID == sid, na.rm = TRUE)

  sample_manifest$n_spots_raw[[i]] <- as.integer(nr)
  sample_manifest$n_spots_after_qc[[i]] <- as.integer(nq)
  sample_manifest$n_removed_by_qc[[i]] <- as.integer(nr - nq)

  z <- qc_spot$data[qc_spot$data$SampleID == sid, , drop = FALSE]

  sample_manifest$Layer1_observed[[i]] <- collapse_unique(z$Layer1)
  sample_manifest$Layer2_observed[[i]] <- collapse_unique(z$Layer2)
  sample_manifest$Layer3_observed[[i]] <- collapse_unique(z$Layer3)
}

write_tsv(
  sample_manifest,
  file.path(metadata_dir, "M6_1_sample_manifest.tsv")
)

# ------------------------------------------------------------
# Compact report
# ------------------------------------------------------------
con <- file(report_file, open = "wt")
sink(con)

cat("============================================================\n")
cat("M6.1 GSE294385 sample/spot identity reconstruction\n")
cat("============================================================\n\n")

cat("[IDENTITY RULE]\n")
cat("Barcode = SampleID~10xBarcode\n\n")

cat("[SPOT QC]\n")
cat("Raw spots: ", raw_spot$total, "\n", sep = "")
cat("After-QC spots: ", qc_spot$total, "\n", sep = "")
cat("Removed by QC: ", raw_spot$total - qc_spot$total, "\n", sep = "")
cat("Raw matched to known SampleID: ", raw_spot$matched, "\n", sep = "")
cat("QC matched to known SampleID: ", qc_spot$matched, "\n", sep = "")
cat("Raw unknown SampleID: ", raw_spot$invalid_sample, "\n", sep = "")
cat("QC unknown SampleID: ", qc_spot$invalid_sample, "\n", sep = "")
cat("Raw duplicate composite Barcode: ", raw_spot$duplicate_composite, "\n", sep = "")
cat("QC duplicate composite Barcode: ", qc_spot$duplicate_composite, "\n\n", sep = "")

cat("[OUTPUTS]\n")
cat("metadata/M6_1_spot_metadata_after_qc.tsv.gz\n")
cat("metadata/M6_1_sample_manifest.tsv\n")
cat("reports/M6_1_identity_report.txt\n")

sink()
close(con)

rm(raw_spot, qc_spot)
gc()

cat("M6.1 completed.\n")
cat("Report: ", report_file, "\n", sep = "")
