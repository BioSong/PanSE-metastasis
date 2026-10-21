#!/usr/bin/env Rscript

# ============================================================
# M6.1b — GSE294385 sample / spot identity reconstruction
# Fix: robust sample-count construction (avoids as.data.frame(table()) issue)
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

report_file <- file.path(reports_dir, "M6_1b_sample_spot_identity_reconstruction_report.txt")

write_tsv <- function(x, path) {
  write.table(
    x, file = path, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE, na = "NA"
  )
}

write_tsvgz <- function(x, path) {
  con <- gzfile(path, open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(
    x, file = con, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE, na = "NA"
  )
}

collapse_unique <- function(x) {
  x <- unique(as.character(x[!is.na(x) & trimws(as.character(x)) != ""]))
  if (!length(x)) return(NA_character_)
  paste(x, collapse = ";")
}

# ------------------------------------------------------------
# 1. Inventory the 37 GEO sample archives
# ------------------------------------------------------------
if (!dir.exists(raw_dir)) {
  stop("Expected extracted directory not found: ", raw_dir)
}

archives <- list.files(
  raw_dir,
  pattern = "\\.tar\\.gz$",
  full.names = TRUE,
  recursive = FALSE
)

if (!length(archives)) {
  stop("No sample .tar.gz archives found in: ", raw_dir)
}

bn <- basename(archives)
m <- regexec("^(GSM[0-9]+)_(.+)\\.tar\\.gz$", bn)
parts <- regmatches(bn, m)

archive_manifest <- data.frame(
  archive_file = bn,
  archive_path = normalizePath(archives, mustWork = FALSE),
  GSM = vapply(parts, function(z) if (length(z) == 3) z[2] else NA_character_, character(1)),
  SampleID = vapply(parts, function(z) if (length(z) == 3) z[3] else NA_character_, character(1)),
  size_MB = round(file.info(archives)$size / 1024^2, 3),
  stringsAsFactors = FALSE
)

archive_manifest$SampleSeries <- ifelse(
  grepl("^M-ST-", archive_manifest$SampleID), "M-ST",
  ifelse(grepl("^IX_", archive_manifest$SampleID), "IX", "Other")
)

archive_manifest <- archive_manifest[order(archive_manifest$GSM), ]
write_tsv(
  archive_manifest,
  file.path(metadata_dir, "M6_1b_GEO_sample_archive_manifest.tsv")
)

# ------------------------------------------------------------
# 2. Inspect each inner .tar.gz WITHOUT extracting
# ------------------------------------------------------------
nested_rows <- list()
nested_summary_rows <- list()

for (i in seq_len(nrow(archive_manifest))) {
  ap  <- archive_manifest$archive_path[i]
  sid <- archive_manifest$SampleID[i]
  gsm <- archive_manifest$GSM[i]

  members <- tryCatch(
    utils::untar(ap, list = TRUE),
    error = function(e) structure(character(0), err = conditionMessage(e))
  )
  err <- attr(members, "err")

  if (!is.null(err)) {
    nested_summary_rows[[length(nested_summary_rows) + 1]] <- data.frame(
      GSM = gsm, SampleID = sid,
      n_members = NA_integer_, listing_ok = FALSE,
      has_filtered_h5 = NA, has_raw_h5 = NA,
      has_matrix_mtx = NA, has_barcodes = NA, has_features = NA,
      has_spatial_dir = NA, has_tissue_positions = NA,
      has_scalefactors_json = NA, has_hires_image = NA,
      has_lowres_image = NA, error = err,
      stringsAsFactors = FALSE
    )
    next
  }

  if (length(members)) {
    nested_rows[[length(nested_rows) + 1]] <- data.frame(
      GSM = gsm,
      SampleID = sid,
      archive_member = members,
      basename = basename(members),
      stringsAsFactors = FALSE
    )
  }

  anyp <- function(p) any(grepl(p, members, ignore.case = TRUE))

  nested_summary_rows[[length(nested_summary_rows) + 1]] <- data.frame(
    GSM = gsm, SampleID = sid,
    n_members = length(members),
    listing_ok = TRUE,
    has_filtered_h5 = anyp("filtered_feature_bc_matrix\\.h5$"),
    has_raw_h5 = anyp("raw_feature_bc_matrix\\.h5$"),
    has_matrix_mtx = anyp("matrix\\.mtx(\\.gz)?$"),
    has_barcodes = anyp("barcodes\\.tsv(\\.gz)?$"),
    has_features = anyp("(features|genes)\\.tsv(\\.gz)?$"),
    has_spatial_dir = anyp("(^|/)spatial(/|$)"),
    has_tissue_positions = anyp("tissue_positions(_list)?\\.csv$"),
    has_scalefactors_json = anyp("scalefactors_json\\.json$"),
    has_hires_image = anyp("tissue_hires_image\\.(png|jpg|jpeg)$"),
    has_lowres_image = anyp("tissue_lowres_image\\.(png|jpg|jpeg)$"),
    error = NA_character_,
    stringsAsFactors = FALSE
  )
}

nested_manifest <- if (length(nested_rows)) {
  do.call(rbind, nested_rows)
} else {
  data.frame(
    GSM = character(), SampleID = character(),
    archive_member = character(), basename = character(),
    stringsAsFactors = FALSE
  )
}

nested_summary <- do.call(rbind, nested_summary_rows)

write_tsv(
  nested_manifest,
  file.path(audit_dir, "M6_1b_nested_archive_member_manifest.tsv")
)
write_tsv(
  nested_summary,
  file.path(audit_dir, "M6_1b_nested_archive_structure_summary.tsv")
)

# ------------------------------------------------------------
# 3. Recover SampleID for every spot from RDS rownames
# ------------------------------------------------------------
sample_ids <- archive_manifest$SampleID[!is.na(archive_manifest$SampleID)]
gsm_by_sample <- setNames(archive_manifest$GSM, archive_manifest$SampleID)

match_sample <- function(rn) {
  out <- rep(NA_character_, length(rn))
  nmatch <- integer(length(rn))

  for (sid in sample_ids) {
    hit <- grepl(sid, rn, fixed = TRUE)
    nmatch[hit] <- nmatch[hit] + 1L
    out[hit & is.na(out)] <- sid
  }

  list(sample = out, nmatch = nmatch)
}

process_spots <- function(path) {
  x <- readRDS(path)

  if (!is.data.frame(x)) {
    stop("Expected data.frame: ", path)
  }

  req <- c("Barcode", "Layer1", "Layer2", "Layer3")
  miss <- setdiff(req, names(x))
  if (length(miss)) {
    stop(
      "Missing expected columns in ", basename(path), ": ",
      paste(miss, collapse = ", ")
    )
  }

  rn <- rownames(x)
  mt <- match_sample(rn)

  out <- data.frame(
    SpotKeyOriginal = rn,
    SampleID = mt$sample,
    GSM = unname(gsm_by_sample[mt$sample]),
    Barcode = as.character(x$Barcode),
    Layer1 = as.character(x$Layer1),
    Layer2 = as.character(x$Layer2),
    Layer3 = as.character(x$Layer3),
    n_SampleID_matches_in_rowname = mt$nmatch,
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
    spot = out,
    n_unmatched = sum(is.na(out$SampleID)),
    n_multi = sum(out$n_SampleID_matches_in_rowname > 1L),
    n_exact = sum(out$Rowname_equals_SampleBarcodeKey, na.rm = TRUE)
  )
}

raw_spot <- process_spots(file.path(source_dir, "visium_meta_raw.rds"))
qc_spot  <- process_spots(file.path(source_dir, "visium_meta_after_qc.rds"))

write_tsvgz(
  raw_spot$spot,
  file.path(metadata_dir, "M6_1b_spot_metadata_raw_identity.tsv.gz")
)
write_tsvgz(
  qc_spot$spot,
  file.path(metadata_dir, "M6_1b_spot_metadata_after_qc_identity.tsv.gz")
)

# ------------------------------------------------------------
# 4. Sample-level spot counts
#    FIXED: build two-column data.frame explicitly.
# ------------------------------------------------------------
count_by_sample <- function(df, count_name) {
  x <- as.character(df$SampleID)
  x <- x[!is.na(x) & x != ""]

  tab <- table(x)

  out <- data.frame(
    SampleID = names(tab),
    count = as.integer(tab),
    stringsAsFactors = FALSE
  )

  names(out)[2] <- count_name
  out
}

raw_counts <- count_by_sample(raw_spot$spot, "n_spots_raw")
qc_counts  <- count_by_sample(qc_spot$spot,  "n_spots_after_qc")

sample_spot_counts <- merge(
  archive_manifest[, c("GSM", "SampleID")],
  raw_counts,
  by = "SampleID",
  all.x = TRUE
)

sample_spot_counts <- merge(
  sample_spot_counts,
  qc_counts,
  by = "SampleID",
  all.x = TRUE
)

sample_spot_counts$n_removed_by_qc <- with(
  sample_spot_counts,
  ifelse(
    is.na(n_spots_raw) | is.na(n_spots_after_qc),
    NA_integer_,
    n_spots_raw - n_spots_after_qc
  )
)

sample_spot_counts <- sample_spot_counts[order(sample_spot_counts$GSM), ]

write_tsv(
  sample_spot_counts,
  file.path(metadata_dir, "M6_1b_sample_spot_counts_raw_vs_qc.tsv")
)

# ------------------------------------------------------------
# 5. Pathology Layer summaries
#    Also written without relying on names(as.data.frame(table(...))).
# ------------------------------------------------------------
make_layer_summary <- function(df, layer) {
  sid <- as.character(df$SampleID)
  ann <- as.character(df[[layer]])

  keep <- !is.na(sid) & sid != "" & !is.na(ann) & ann != ""
  sid <- sid[keep]
  ann <- ann[keep]

  if (!length(sid)) {
    return(data.frame(
      SampleID = character(),
      Layer = character(),
      Annotation = character(),
      n_spots = integer(),
      stringsAsFactors = FALSE
    ))
  }

  key <- paste(sid, ann, sep = "\t")
  tab <- table(key)

  key_parts <- strsplit(names(tab), "\t", fixed = TRUE)

  data.frame(
    SampleID = vapply(key_parts, `[`, character(1), 1),
    Layer = layer,
    Annotation = vapply(key_parts, `[`, character(1), 2),
    n_spots = as.integer(tab),
    stringsAsFactors = FALSE
  )
}

layer_summary <- do.call(
  rbind,
  lapply(c("Layer1", "Layer2", "Layer3"), function(layer) {
    make_layer_summary(qc_spot$spot, layer)
  })
)

write_tsv(
  layer_summary,
  file.path(metadata_dir, "M6_1b_after_qc_pathology_layer_counts_by_sample.tsv")
)

# ------------------------------------------------------------
# 6. Explicit mmc2 patient/sample/focus metadata from Tabs 4–7
# ------------------------------------------------------------
mmc2_path <- file.path(source_dir, "mmc2.xlsx")
focus_meta <- data.frame()
macro_meta <- data.frame()

if (file.exists(mmc2_path)) {
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Package 'readxl' is required.")
  }

  read_tab <- function(sh) {
    d <- readxl::read_excel(
      mmc2_path,
      sheet = sh,
      skip = 1,
      .name_repair = "unique"
    )
    d <- as.data.frame(d, check.names = FALSE)
    d$SourceSheet <- sh
    d
  }

  focus_meta <- do.call(rbind, lapply(c("Tab 4", "Tab 6"), read_tab))
  macro_meta <- do.call(rbind, lapply(c("Tab 5", "Tab 7"), read_tab))

  write_tsv(
    focus_meta,
    file.path(metadata_dir, "M6_1b_mmc2_focus_metadata_Tabs4_6.tsv")
  )
  write_tsv(
    macro_meta,
    file.path(metadata_dir, "M6_1b_mmc2_macro_metadata_Tabs5_7.tsv")
  )
}

patient_sample_rows <- list()

for (obj in list(focus_meta, macro_meta)) {
  if (
    nrow(obj) &&
    all(c("Patient ID", "Sample ID") %in% names(obj))
  ) {
    z <- obj[, c("Patient ID", "Sample ID", "SourceSheet"), drop = FALSE]

    z <- z[
      !is.na(z[["Sample ID"]]) &
      trimws(as.character(z[["Sample ID"]])) != "",
      ,
      drop = FALSE
    ]

    patient_sample_rows[[length(patient_sample_rows) + 1]] <- z
  }
}

if (length(patient_sample_rows)) {
  ps <- do.call(rbind, patient_sample_rows)

  patient_map <- aggregate(
    ps[, c("Patient ID", "SourceSheet"), drop = FALSE],
    by = list(SampleID = ps[["Sample ID"]]),
    FUN = collapse_unique
  )

  names(patient_map)[names(patient_map) == "Patient ID"] <- "PatientID_explicit"
  names(patient_map)[names(patient_map) == "SourceSheet"] <- "MMC2_source_sheets"
} else {
  patient_map <- data.frame(
    SampleID = character(),
    PatientID_explicit = character(),
    MMC2_source_sheets = character(),
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------
# 7. Preliminary standardized sample manifest
# ------------------------------------------------------------
layer1_map <- aggregate(
  qc_spot$spot$Layer1,
  by = list(SampleID = qc_spot$spot$SampleID),
  FUN = collapse_unique
)
names(layer1_map)[2] <- "Layer1_observed"

sample_manifest <- merge(
  archive_manifest[, c(
    "GSM", "SampleID", "SampleSeries",
    "archive_file", "size_MB"
  )],
  sample_spot_counts[, c(
    "SampleID", "n_spots_raw",
    "n_spots_after_qc", "n_removed_by_qc"
  )],
  by = "SampleID",
  all.x = TRUE
)

sample_manifest <- merge(
  sample_manifest,
  patient_map,
  by = "SampleID",
  all.x = TRUE
)

sample_manifest <- merge(
  sample_manifest,
  layer1_map,
  by = "SampleID",
  all.x = TRUE
)

sample_manifest <- sample_manifest[order(sample_manifest$GSM), ]

write_tsv(
  sample_manifest,
  file.path(metadata_dir, "M6_1b_sample_manifest_preliminary.tsv")
)

# ------------------------------------------------------------
# 8. QC checks
# ------------------------------------------------------------
qc_checks <- data.frame(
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
    nrow(raw_spot$spot),
    nrow(qc_spot$spot),
    nrow(raw_spot$spot) - nrow(qc_spot$spot),
    raw_spot$n_unmatched,
    qc_spot$n_unmatched,
    raw_spot$n_multi,
    qc_spot$n_multi,
    qc_spot$n_exact,
    sum(nested_summary$listing_ok %in% TRUE)
  ),
  stringsAsFactors = FALSE
)

write_tsv(
  qc_checks,
  file.path(audit_dir, "M6_1b_identity_reconstruction_QC.tsv")
)

# ------------------------------------------------------------
# 9. Report
# ------------------------------------------------------------
con <- file(report_file, open = "wt")
sink(con)

cat("============================================================\n")
cat("M6.1b GSE294385 sample / spot identity reconstruction\n")
cat("============================================================\n\n")

cat("[GEO SAMPLE ARCHIVES]\n")
cat("Total archives: ", nrow(archive_manifest), "\n", sep = "")
cat("Unique GSM: ", length(unique(archive_manifest$GSM)), "\n", sep = "")
cat("Unique SampleID: ", length(unique(archive_manifest$SampleID)), "\n", sep = "")
cat("M-ST series: ", sum(archive_manifest$SampleSeries == "M-ST"), "\n", sep = "")
cat("IX series: ", sum(archive_manifest$SampleSeries == "IX"), "\n\n", sep = "")

cat("[NESTED ARCHIVE STRUCTURE]\n")
print(nested_summary, row.names = FALSE)
cat("\n")

cat("[SPOT IDENTITY]\n")
cat("Raw spots: ", nrow(raw_spot$spot), "\n", sep = "")
cat("After-QC spots: ", nrow(qc_spot$spot), "\n", sep = "")
cat("Raw unmatched to SampleID: ", raw_spot$n_unmatched, "\n", sep = "")
cat("After-QC unmatched to SampleID: ", qc_spot$n_unmatched, "\n", sep = "")
cat("After-QC multi-SampleID matches: ", qc_spot$n_multi, "\n", sep = "")
cat("Rowname == SampleID~Barcode count: ", qc_spot$n_exact, "\n\n", sep = "")

cat("[SAMPLE SPOT COUNTS]\n")
print(sample_spot_counts, row.names = FALSE)
cat("\n")

cat("[PRELIMINARY SAMPLE MANIFEST]\n")
print(sample_manifest, row.names = FALSE)
cat("\n")

cat("[LIMITS]\n")
cat("- SampleID is reconstructed only from the known 37 GEO SampleIDs matched in RDS rownames.\n")
cat("- PatientID is included only when explicitly present in mmc2 Tabs 4–7.\n")
cat("- No lesion/focus ID is assigned to individual spots unless explicitly available.\n")
cat("- No organ or lesion-scale label is inferred from filename naming conventions.\n")
cat("- Inner .tar.gz files are LISTED ONLY; nothing is extracted.\n\n")

cat("[NEXT]\n")
cat("If SampleID recovery is complete and standard Visium expression/spatial outputs are present,\n")
cat("proceed to M6.2 selective extraction and standardized Visium object construction.\n")

sink()
close(con)

cat("M6.1b completed.\n")
cat("Report: ", report_file, "\n", sep = "")
