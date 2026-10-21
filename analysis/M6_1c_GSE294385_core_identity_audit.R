#!/usr/bin/env Rscript

# ============================================================
# M6.1c — GSE294385 core sample/spot identity audit
#
# Purpose:
#   Minimal, robust step after repeated aggregation errors.
#   This script ONLY:
#     1) inventories the 37 GEO sample archives;
#     2) lists the contents of each inner .tar.gz without extraction;
#     3) reconstructs SampleID for raw/QC spots from RDS rownames;
#     4) counts raw/QC spots per SampleID using explicit loops;
#     5) exports Layer1/2/3 value summaries per sample.
#
# It deliberately does NOT parse mmc2.xlsx yet.
# ============================================================

options(stringsAsFactors = FALSE, width = 220)

source_dir <- "./SE_metastasis/data/source/02_MicroMacro/GSE294385"
raw_dir    <- file.path(source_dir, "GSE294385_RAW")

std_root <- "./SE_metastasis/data/standardized/02_MicroMacro/GSE294385_CRC_MicroMacro_Visium"
audit_dir    <- file.path(std_root, "00_audit")
metadata_dir <- file.path(std_root, "01_metadata")
reports_dir  <- file.path(std_root, "reports")

dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)

report_file <- file.path(reports_dir, "M6_1c_core_sample_spot_identity_report.txt")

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

# ------------------------------------------------------------
# 1. Archive inventory
# ------------------------------------------------------------
if (!dir.exists(raw_dir)) {
  stop("Directory not found: ", raw_dir)
}

archives <- list.files(
  raw_dir,
  pattern = "\\.tar\\.gz$",
  full.names = TRUE,
  recursive = FALSE
)

if (length(archives) == 0L) {
  stop("No .tar.gz files found in: ", raw_dir)
}

bn <- basename(archives)
rx <- regexec("^(GSM[0-9]+)_(.+)\\.tar\\.gz$", bn)
rr <- regmatches(bn, rx)

GSM <- vapply(
  rr,
  function(z) if (length(z) == 3L) z[[2]] else NA_character_,
  character(1)
)

SampleID <- vapply(
  rr,
  function(z) if (length(z) == 3L) z[[3]] else NA_character_,
  character(1)
)

archive_manifest <- base::data.frame(
  archive_file = bn,
  archive_path = normalizePath(archives, mustWork = FALSE),
  GSM = GSM,
  SampleID = SampleID,
  size_MB = round(file.info(archives)$size / 1024^2, 3),
  stringsAsFactors = FALSE
)

archive_manifest$SampleSeries <- ifelse(
  grepl("^M-ST-", archive_manifest$SampleID),
  "M-ST",
  ifelse(grepl("^IX_", archive_manifest$SampleID), "IX", "Other")
)

archive_manifest <- archive_manifest[order(archive_manifest$GSM), , drop = FALSE]

write_tsv(
  archive_manifest,
  file.path(metadata_dir, "M6_1c_GEO_sample_archive_manifest.tsv")
)

# ------------------------------------------------------------
# 2. List each inner archive, without extracting
# ------------------------------------------------------------
nested_summary <- vector("list", nrow(archive_manifest))
nested_members <- list()

for (i in seq_len(nrow(archive_manifest))) {
  ap  <- archive_manifest$archive_path[[i]]
  gsm <- archive_manifest$GSM[[i]]
  sid <- archive_manifest$SampleID[[i]]

  members <- tryCatch(
    utils::untar(ap, list = TRUE),
    error = function(e) {
      attr(character(0), "ERR") <- conditionMessage(e)
      structure(character(0), ERR = conditionMessage(e))
    }
  )

  err <- attr(members, "ERR")

  if (!is.null(err)) {
    nested_summary[[i]] <- base::data.frame(
      GSM = gsm,
      SampleID = sid,
      n_members = NA_integer_,
      listing_ok = FALSE,
      has_filtered_h5 = NA,
      has_matrix_mtx = NA,
      has_barcodes = NA,
      has_features = NA,
      has_tissue_positions = NA,
      has_scalefactors_json = NA,
      has_hires_image = NA,
      has_lowres_image = NA,
      error = err,
      stringsAsFactors = FALSE
    )
    next
  }

  if (length(members) > 0L) {
    nested_members[[length(nested_members) + 1L]] <- base::data.frame(
      GSM = rep(gsm, length(members)),
      SampleID = rep(sid, length(members)),
      archive_member = members,
      stringsAsFactors = FALSE
    )
  }

  anyp <- function(pat) {
    any(grepl(pat, members, ignore.case = TRUE))
  }

  nested_summary[[i]] <- base::data.frame(
    GSM = gsm,
    SampleID = sid,
    n_members = length(members),
    listing_ok = TRUE,
    has_filtered_h5 = anyp("filtered_feature_bc_matrix\\.h5$"),
    has_matrix_mtx = anyp("matrix\\.mtx(\\.gz)?$"),
    has_barcodes = anyp("barcodes\\.tsv(\\.gz)?$"),
    has_features = anyp("(features|genes)\\.tsv(\\.gz)?$"),
    has_tissue_positions = anyp("tissue_positions(_list)?\\.csv$"),
    has_scalefactors_json = anyp("scalefactors_json\\.json$"),
    has_hires_image = anyp("tissue_hires_image\\.(png|jpg|jpeg)$"),
    has_lowres_image = anyp("tissue_lowres_image\\.(png|jpg|jpeg)$"),
    error = NA_character_,
    stringsAsFactors = FALSE
  )
}

nested_summary_df <- do.call(rbind, nested_summary)

if (length(nested_members) > 0L) {
  nested_members_df <- do.call(rbind, nested_members)
} else {
  nested_members_df <- base::data.frame(
    GSM = character(),
    SampleID = character(),
    archive_member = character(),
    stringsAsFactors = FALSE
  )
}

write_tsv(
  nested_summary_df,
  file.path(audit_dir, "M6_1c_nested_archive_structure_summary.tsv")
)

write_tsv(
  nested_members_df,
  file.path(audit_dir, "M6_1c_nested_archive_member_manifest.tsv")
)

# ------------------------------------------------------------
# 3. Reconstruct SampleID from RDS rownames
# ------------------------------------------------------------
sample_ids <- archive_manifest$SampleID
gsm_by_sample <- setNames(archive_manifest$GSM, archive_manifest$SampleID)

recover_spot_identity <- function(rds_path, label) {
  x <- readRDS(rds_path)

  if (!is.data.frame(x)) {
    stop(label, " is not a data.frame.")
  }

  required <- c("Barcode", "Layer1", "Layer2", "Layer3")
  missing_cols <- setdiff(required, colnames(x))

  if (length(missing_cols) > 0L) {
    stop(
      label, " missing columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  rn <- rownames(x)

  sid_out <- rep(NA_character_, length(rn))
  n_matches <- integer(length(rn))

  for (sid in sample_ids) {
    hit <- grepl(sid, rn, fixed = TRUE)
    n_matches[hit] <- n_matches[hit] + 1L
    sid_out[hit & is.na(sid_out)] <- sid
  }

  gsm_out <- unname(gsm_by_sample[sid_out])

  out <- base::data.frame(
    SpotKeyOriginal = rn,
    SampleID = sid_out,
    GSM = gsm_out,
    Barcode = as.character(x$Barcode),
    Layer1 = as.character(x$Layer1),
    Layer2 = as.character(x$Layer2),
    Layer3 = as.character(x$Layer3),
    n_SampleID_matches_in_rowname = n_matches,
    stringsAsFactors = FALSE
  )

  out$SampleBarcodeKey <- ifelse(
    is.na(out$SampleID),
    NA_character_,
    paste(out$SampleID, out$Barcode, sep = "~")
  )

  out$Rowname_equals_SampleBarcodeKey <- (
    !is.na(out$SampleBarcodeKey) &
    out$SpotKeyOriginal == out$SampleBarcodeKey
  )

  list(
    data = out,
    total = nrow(out),
    unmatched = sum(is.na(out$SampleID)),
    multi_match = sum(out$n_SampleID_matches_in_rowname > 1L),
    exact_key_match = sum(out$Rowname_equals_SampleBarcodeKey, na.rm = TRUE)
  )
}

raw_spot <- recover_spot_identity(
  file.path(source_dir, "visium_meta_raw.rds"),
  "visium_meta_raw"
)

qc_spot <- recover_spot_identity(
  file.path(source_dir, "visium_meta_after_qc.rds"),
  "visium_meta_after_qc"
)

write_tsvgz(
  raw_spot$data,
  file.path(metadata_dir, "M6_1c_spot_metadata_raw_identity.tsv.gz")
)

write_tsvgz(
  qc_spot$data,
  file.path(metadata_dir, "M6_1c_spot_metadata_after_qc_identity.tsv.gz")
)

# Diagnostic previews
write_tsv(
  raw_spot$data[seq_len(min(50L, nrow(raw_spot$data))), , drop = FALSE],
  file.path(audit_dir, "M6_1c_raw_spot_identity_preview.tsv")
)

write_tsv(
  qc_spot$data[seq_len(min(50L, nrow(qc_spot$data))), , drop = FALSE],
  file.path(audit_dir, "M6_1c_after_qc_spot_identity_preview.tsv")
)

# ------------------------------------------------------------
# 4. Count spots per SampleID WITHOUT table()/aggregate()
# ------------------------------------------------------------
sample_counts <- base::data.frame(
  GSM = archive_manifest$GSM,
  SampleID = archive_manifest$SampleID,
  n_spots_raw = integer(nrow(archive_manifest)),
  n_spots_after_qc = integer(nrow(archive_manifest)),
  n_removed_by_qc = integer(nrow(archive_manifest)),
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(sample_counts))) {
  sid <- sample_counts$SampleID[[i]]

  nr <- sum(raw_spot$data$SampleID == sid, na.rm = TRUE)
  nq <- sum(qc_spot$data$SampleID == sid, na.rm = TRUE)

  sample_counts$n_spots_raw[[i]] <- as.integer(nr)
  sample_counts$n_spots_after_qc[[i]] <- as.integer(nq)
  sample_counts$n_removed_by_qc[[i]] <- as.integer(nr - nq)
}

write_tsv(
  sample_counts,
  file.path(metadata_dir, "M6_1c_sample_spot_counts_raw_vs_qc.tsv")
)

# ------------------------------------------------------------
# 5. Layer1/2/3 summaries by SampleID WITHOUT table()/aggregate()
# ------------------------------------------------------------
layer_rows <- list()

for (sid in sample_ids) {
  z <- qc_spot$data[
    !is.na(qc_spot$data$SampleID) &
    qc_spot$data$SampleID == sid,
    ,
    drop = FALSE
  ]

  for (layer in c("Layer1", "Layer2", "Layer3")) {
    values <- as.character(z[[layer]])
    values <- values[!is.na(values) & values != ""]

    anns <- sort(unique(values))

    if (length(anns) == 0L) {
      next
    }

    for (ann in anns) {
      layer_rows[[length(layer_rows) + 1L]] <- base::data.frame(
        SampleID = sid,
        Layer = layer,
        Annotation = ann,
        n_spots = as.integer(sum(values == ann)),
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(layer_rows) > 0L) {
  layer_summary <- do.call(rbind, layer_rows)
} else {
  layer_summary <- base::data.frame(
    SampleID = character(),
    Layer = character(),
    Annotation = character(),
    n_spots = integer(),
    stringsAsFactors = FALSE
  )
}

write_tsv(
  layer_summary,
  file.path(metadata_dir, "M6_1c_after_qc_pathology_layer_counts_by_sample.tsv")
)

# ------------------------------------------------------------
# 6. QC
# ------------------------------------------------------------
qc_checks <- base::data.frame(
  check = c(
    "n_sample_archives",
    "n_unique_GSM",
    "n_unique_SampleID",
    "n_M_ST_samples",
    "n_IX_samples",
    "raw_spots_total",
    "after_qc_spots_total",
    "spots_removed_by_qc",
    "raw_spots_unmatched_to_SampleID",
    "after_qc_spots_unmatched_to_SampleID",
    "raw_spots_matching_multiple_SampleIDs",
    "after_qc_spots_matching_multiple_SampleIDs",
    "after_qc_exact_rowname_equals_sample_barcode_key",
    "nested_archives_listed_ok"
  ),
  value = c(
    nrow(archive_manifest),
    length(unique(archive_manifest$GSM)),
    length(unique(archive_manifest$SampleID)),
    sum(archive_manifest$SampleSeries == "M-ST"),
    sum(archive_manifest$SampleSeries == "IX"),
    raw_spot$total,
    qc_spot$total,
    raw_spot$total - qc_spot$total,
    raw_spot$unmatched,
    qc_spot$unmatched,
    raw_spot$multi_match,
    qc_spot$multi_match,
    qc_spot$exact_key_match,
    sum(nested_summary_df$listing_ok %in% TRUE)
  ),
  stringsAsFactors = FALSE
)

write_tsv(
  qc_checks,
  file.path(audit_dir, "M6_1c_identity_reconstruction_QC.tsv")
)

# ------------------------------------------------------------
# 7. Report
# ------------------------------------------------------------
con <- file(report_file, open = "wt")
sink(con)

cat("============================================================\n")
cat("M6.1c GSE294385 core sample / spot identity audit\n")
cat("============================================================\n\n")

cat("[ARCHIVES]\n")
cat("Total sample archives: ", nrow(archive_manifest), "\n", sep = "")
cat("Unique GSM: ", length(unique(archive_manifest$GSM)), "\n", sep = "")
cat("Unique SampleID: ", length(unique(archive_manifest$SampleID)), "\n", sep = "")
cat("M-ST: ", sum(archive_manifest$SampleSeries == "M-ST"), "\n", sep = "")
cat("IX: ", sum(archive_manifest$SampleSeries == "IX"), "\n\n", sep = "")

cat("[SPOT IDENTITY]\n")
cat("Raw spots: ", raw_spot$total, "\n", sep = "")
cat("QC spots: ", qc_spot$total, "\n", sep = "")
cat("Raw unmatched SampleID: ", raw_spot$unmatched, "\n", sep = "")
cat("QC unmatched SampleID: ", qc_spot$unmatched, "\n", sep = "")
cat("Raw multi-matches: ", raw_spot$multi_match, "\n", sep = "")
cat("QC multi-matches: ", qc_spot$multi_match, "\n", sep = "")
cat("QC exact rowname == SampleID~Barcode: ", qc_spot$exact_key_match, "\n\n", sep = "")

cat("[SAMPLE COUNTS]\n")
print(sample_counts, row.names = FALSE)
cat("\n")

cat("[INNER ARCHIVE STRUCTURE]\n")
print(nested_summary_df, row.names = FALSE)
cat("\n")

cat("[NEXT]\n")
cat("If QC spots are fully and uniquely assigned to the 37 SampleIDs,\n")
cat("we can freeze SampleID/spot identity and only then parse mmc2 patient/focus metadata.\n")
cat("No Spatial EcoTyper analysis is performed in this script.\n")

sink()
close(con)

cat("M6.1c completed.\n")
cat("Report: ", report_file, "\n", sep = "")
