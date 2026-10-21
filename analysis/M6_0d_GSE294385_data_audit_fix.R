#!/usr/bin/env Rscript

# ============================================================
# M6.0d — GSE294385 micro/macro data audit (tar-summary fix)
#
# Fixes from M6.0:
#   1) visium_meta_raw.rds / visium_meta_after_qc.rds are data.frames,
#      not Seurat objects. They are now audited directly as spot metadata.
#   2) mmc2.xlsx contains a title row above the real column header.
#      Each sheet is now re-read with automatic header-row detection.
#   3) raw-vs-QC comparison is performed for data.frame metadata.
#   4) GSE294385_RAW.tar is listed WITHOUT extraction to inspect
#      expression/spatial file organization.
#
# This script:
#   - NEVER modifies source files.
#   - DOES NOT extract the 8-GB tar archive.
#   - DOES NOT run Spatial EcoTyper.
#   - DOES NOT infer canonical biological metadata fields.
# ============================================================

options(stringsAsFactors = FALSE, width = 220)

source_dir <- "./SE_metastasis/data/source/02_MicroMacro/GSE294385"
std_root   <- "./SE_metastasis/data/standardized/02_MicroMacro/GSE294385_CRC_MicroMacro_Visium"

audit_dir    <- file.path(std_root, "00_audit")
metadata_dir <- file.path(std_root, "01_metadata")
reports_dir  <- file.path(std_root, "reports")

dir.create(audit_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)

report_file <- file.path(reports_dir, "M6_0d_GSE294385_data_audit_report.txt")

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------
write_tsv <- function(x, path) {
  if (is.null(x)) return(invisible(NULL))
  if (is.vector(x) && !is.list(x)) x <- data.frame(value = x)
  write.table(
    x, file = path, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE, na = "NA"
  )
}

find_cols <- function(nms, patterns) {
  if (length(nms) == 0) return(character(0))
  unique(unlist(lapply(patterns, function(p) {
    grep(p, nms, ignore.case = TRUE, value = TRUE)
  })))
}

is_default_rownames <- function(x) {
  rn <- rownames(x)
  if (is.null(rn)) return(TRUE)
  identical(rn, as.character(seq_len(nrow(x))))
}

clean_names_unique <- function(x) {
  x <- trimws(as.character(x))
  x[is.na(x) | x == ""] <- "unnamed"
  make.unique(x, sep = "_")
}

# ------------------------------------------------------------
# 1. Source inventory
# ------------------------------------------------------------
if (!dir.exists(source_dir)) stop("Source directory not found: ", source_dir)

source_files <- list.files(source_dir, full.names = TRUE, recursive = FALSE)
fi <- file.info(source_files)

inventory <- data.frame(
  file_name = basename(source_files),
  full_path = normalizePath(source_files, mustWork = FALSE),
  size_bytes = fi$size,
  size_MB = round(fi$size / 1024^2, 3),
  modified_time = as.character(fi$mtime),
  extension = tools::file_ext(source_files),
  stringsAsFactors = FALSE
)
inventory <- inventory[order(inventory$file_name), ]
write_tsv(inventory, file.path(audit_dir, "M6_0_source_file_inventory.tsv"))

# ------------------------------------------------------------
# 2. mmc2.xlsx — automatic real-header detection
# ------------------------------------------------------------
xlsx_path <- file.path(source_dir, "mmc2.xlsx")
xlsx_manifest <- NULL
xlsx_clean <- list()

detect_header_row <- function(path, sheet, scan_n = 15) {
  raw <- readxl::read_excel(
    path, sheet = sheet, col_names = FALSE, n_max = scan_n,
    .name_repair = "minimal"
  )
  raw <- as.data.frame(raw, check.names = FALSE)

  nonempty <- apply(raw, 1, function(z) {
    z <- trimws(as.character(z))
    sum(!is.na(z) & z != "")
  })

  # Real header normally appears immediately after a one-cell title row.
  # Choose the FIRST row with maximal number of non-empty cells.
  max_nonempty <- max(nonempty, na.rm = TRUE)
  which(nonempty == max_nonempty)[1]
}

if (file.exists(xlsx_path)) {
  if (!requireNamespace("readxl", quietly = TRUE)) {
    stop("Package 'readxl' is required. Install with install.packages('readxl').")
  }

  sheets <- readxl::excel_sheets(xlsx_path)
  manifest_rows <- list()

  for (sh in sheets) {
    hdr <- detect_header_row(xlsx_path, sh)

    # Preview first rows without assuming header.
    raw_preview <- readxl::read_excel(
      xlsx_path, sheet = sh, col_names = FALSE, n_max = 15,
      .name_repair = "minimal"
    )
    raw_preview <- as.data.frame(raw_preview, check.names = FALSE)
    write_tsv(
      cbind(excel_row = seq_len(nrow(raw_preview)), raw_preview),
      file.path(
        audit_dir,
        paste0("M6_0b_mmc2_", gsub("[^A-Za-z0-9]+", "_", sh), "_raw_preview.tsv")
      )
    )

    # Read data beginning at detected header row.
    dat0 <- readxl::read_excel(
      xlsx_path, sheet = sh, col_names = FALSE,
      skip = hdr - 1, .name_repair = "minimal"
    )
    dat0 <- as.data.frame(dat0, check.names = FALSE)

    if (nrow(dat0) < 1) next

    header <- clean_names_unique(unlist(dat0[1, , drop = TRUE]))
    dat <- dat0[-1, , drop = FALSE]
    names(dat) <- header

    # Remove completely empty rows.
    if (nrow(dat) > 0) {
      keep <- apply(dat, 1, function(z) {
        z <- trimws(as.character(z))
        any(!is.na(z) & z != "")
      })
      dat <- dat[keep, , drop = FALSE]
    }

    xlsx_clean[[sh]] <- dat

    safe_sh <- gsub("[^A-Za-z0-9]+", "_", sh)
    write_tsv(dat, file.path(metadata_dir, paste0("mmc2_", safe_sh, "_clean.tsv")))
    write_tsv(utils::head(dat, 50),
              file.path(audit_dir, paste0("M6_0b_mmc2_", safe_sh, "_clean_preview.tsv")))

    prof <- data.frame(
      column = names(dat),
      class = vapply(dat, function(z) paste(class(z), collapse = "/"), character(1)),
      n_nonmissing = vapply(dat, function(z) sum(!is.na(z)), integer(1)),
      n_unique_nonmissing = vapply(dat, function(z) length(unique(z[!is.na(z)])), integer(1)),
      stringsAsFactors = FALSE
    )
    write_tsv(prof,
              file.path(audit_dir, paste0("M6_0b_mmc2_", safe_sh, "_clean_column_profile.tsv")))

    manifest_rows[[length(manifest_rows) + 1]] <- data.frame(
      sheet = sh,
      detected_header_excel_row = hdr,
      n_data_rows = nrow(dat),
      n_columns = ncol(dat),
      columns = paste(names(dat), collapse = " | "),
      stringsAsFactors = FALSE
    )
  }

  xlsx_manifest <- do.call(rbind, manifest_rows)
  write_tsv(xlsx_manifest, file.path(audit_dir, "M6_0b_mmc2_clean_sheet_manifest.tsv"))
}

# ------------------------------------------------------------
# 3. Direct audit of RDS data.frames
# ------------------------------------------------------------
audit_dataframe_rds <- function(path, prefix) {
  if (!file.exists(path)) stop("Missing RDS: ", path)

  obj <- readRDS(path)
  if (!is.data.frame(obj)) {
    stop(prefix, " is expected to be a data.frame after M6.0, but is: ",
         paste(class(obj), collapse = "/"))
  }

  # Basic summary.
  summary_tab <- data.frame(
    object = prefix,
    class = paste(class(obj), collapse = "/"),
    n_rows = nrow(obj),
    n_columns = ncol(obj),
    object_size_MB = round(as.numeric(object.size(obj)) / 1024^2, 2),
    default_rownames = is_default_rownames(obj),
    stringsAsFactors = FALSE
  )
  write_tsv(summary_tab, file.path(audit_dir, paste0("M6_0b_", prefix, "_summary.tsv")))

  # Column profile.
  profile <- data.frame(
    column = names(obj),
    class = vapply(obj, function(z) paste(class(z), collapse = "/"), character(1)),
    n_nonmissing = vapply(obj, function(z) sum(!is.na(z)), integer(1)),
    n_missing = vapply(obj, function(z) sum(is.na(z)), integer(1)),
    n_unique_nonmissing = vapply(obj, function(z) length(unique(z[!is.na(z)])), integer(1)),
    stringsAsFactors = FALSE
  )
  write_tsv(profile, file.path(audit_dir, paste0("M6_0b_", prefix, "_column_profile.tsv")))

  preview_n <- min(100L, nrow(obj))
  preview_idx <- seq_len(preview_n)
  preview_df <- obj[preview_idx, , drop = FALSE]
  preview_out <- cbind(
    .__rowname__ = rownames(obj)[preview_idx],
    preview_df
  )
  write_tsv(
    preview_out,
    file.path(audit_dir, paste0("M6_0c_", prefix, "_preview.tsv"))
  )

  # Biological/spatial hierarchy candidate fields.
  patterns <- c(
    "patient", "subject", "case",
    "sample", "slide", "section", "library",
    "lesion", "focus", "foci",
    "micro", "macro",
    "region", "area", "zone", "layer",
    "tumou?r", "stroma", "normal", "adjacent",
    "liver", "lung",
    "path", "annot", "hist",
    "barcode", "spot", "^bar$", "bar2",
    "tissue", "site", "organ",
    "row", "col", "image", "pixel", "coord", "x$", "y$"
  )
  cand <- find_cols(names(obj), patterns)

  candidate_rows <- list()
  for (nm in cand) {
    z <- obj[[nm]]
    tab <- tryCatch(sort(table(z, useNA = "ifany"), decreasing = TRUE),
                    error = function(e) NULL)
    top <- if (!is.null(tab)) {
      tab <- utils::head(tab, 40)
      paste(names(tab), as.integer(tab), sep = ":", collapse = " | ")
    } else ""
    candidate_rows[[length(candidate_rows) + 1]] <- data.frame(
      column = nm,
      class = paste(class(z), collapse = "/"),
      n_nonmissing = sum(!is.na(z)),
      n_unique_nonmissing = length(unique(z[!is.na(z)])),
      top_levels = top,
      stringsAsFactors = FALSE
    )
  }

  candidate_profile <- if (length(candidate_rows)) {
    do.call(rbind, candidate_rows)
  } else {
    data.frame(
      column = character(), class = character(),
      n_nonmissing = integer(), n_unique_nonmissing = integer(),
      top_levels = character()
    )
  }

  # These are the filenames requested after M6.0.
  write_tsv(
    candidate_profile,
    file.path(audit_dir,
              paste0(prefix, "_candidate_hierarchy_annotation_columns.tsv"))
  )

  role_sets <- list(
    patient_candidate = find_cols(names(obj), c("patient", "subject", "case")),
    sample_candidate = find_cols(names(obj), c("sample", "slide", "section", "library")),
    lesion_candidate = find_cols(names(obj), c("lesion", "focus", "foci")),
    lesion_scale_candidate = find_cols(names(obj), c("micro", "macro", "lesion.*scale")),
    pathology_region_candidate = find_cols(
      names(obj),
      c("region", "area", "zone", "layer", "tumou?r", "stroma",
        "normal", "adjacent", "annot", "hist", "path")
    ),
    spot_id_candidate = find_cols(
      names(obj),
      c("barcode", "spot", "^bar$", "bar2")
    ),
    spatial_coordinate_candidate = find_cols(
      names(obj),
      c("row", "col", "pixel", "coord", "image", "^x$", "^y$")
    )
  )

  role_rows <- do.call(rbind, lapply(names(role_sets), function(role) {
    x <- role_sets[[role]]
    if (!length(x)) x <- NA_character_
    data.frame(role = role, candidate_column = x, stringsAsFactors = FALSE)
  }))

  write_tsv(
    role_rows,
    file.path(audit_dir, paste0(prefix, "_hierarchy_role_candidates.tsv"))
  )

  # Full candidate spot metadata only — no expression.
  keep <- unique(c(cand))
  if (!is_default_rownames(obj)) {
    candidate_md <- cbind(.__rowname__ = rownames(obj), obj[, keep, drop = FALSE])
  } else {
    candidate_md <- obj[, keep, drop = FALSE]
  }

  write_tsv(
    candidate_md,
    file.path(metadata_dir, paste0(prefix, "_candidate_spot_metadata.tsv"))
  )

  list(
    data = obj,
    summary = summary_tab,
    profile = profile,
    candidates = cand,
    roles = role_rows
  )
}

raw_info <- audit_dataframe_rds(
  file.path(source_dir, "visium_meta_raw.rds"),
  "visium_meta_raw"
)
qc_info <- audit_dataframe_rds(
  file.path(source_dir, "visium_meta_after_qc.rds"),
  "visium_meta_after_qc"
)

# ------------------------------------------------------------
# 4. Raw vs after-QC comparison
# ------------------------------------------------------------
raw_md <- raw_info$data
qc_md  <- qc_info$data

shared_cols <- intersect(names(raw_md), names(qc_md))

# Candidate stable spot key.
id_candidates <- unique(c(
  intersect(c("bar2", "Barcode", "barcode", "spot_names", "spot", "bar"), shared_cols),
  find_cols(shared_cols, c("barcode", "spot", "^bar$", "bar2"))
))

build_key <- function(df) {
  # Prefer already-combined bar2 if available.
  if ("bar2" %in% names(df) && length(unique(df$bar2)) == nrow(df)) {
    return(as.character(df$bar2))
  }

  # Else sample + barcode/spot.
  sample_cand <- find_cols(names(df), c("^sample$", "sample"))
  barcode_cand <- find_cols(names(df), c("^Barcode$", "^barcode$", "^spot_names$", "^spot$", "^bar$"))

  if (length(sample_cand) && length(barcode_cand)) {
    k <- paste(df[[sample_cand[1]]], df[[barcode_cand[1]]], sep = "~")
    if (length(unique(k)) == length(k)) return(k)
  }

  # Non-default row names only.
  if (!is_default_rownames(df) && length(unique(rownames(df))) == nrow(df)) {
    return(rownames(df))
  }

  NULL
}

raw_key <- build_key(raw_md)
qc_key  <- build_key(qc_md)

comparison_rows <- list(
  data.frame(metric = "raw_rows", value = nrow(raw_md), stringsAsFactors = FALSE),
  data.frame(metric = "after_qc_rows", value = nrow(qc_md), stringsAsFactors = FALSE),
  data.frame(metric = "raw_columns", value = ncol(raw_md), stringsAsFactors = FALSE),
  data.frame(metric = "after_qc_columns", value = ncol(qc_md), stringsAsFactors = FALSE),
  data.frame(metric = "shared_columns", value = length(shared_cols), stringsAsFactors = FALSE)
)

if (!is.null(raw_key) && !is.null(qc_key)) {
  comparison_rows <- c(comparison_rows, list(
    data.frame(metric = "raw_unique_spot_keys", value = length(unique(raw_key)), stringsAsFactors = FALSE),
    data.frame(metric = "after_qc_unique_spot_keys", value = length(unique(qc_key)), stringsAsFactors = FALSE),
    data.frame(metric = "overlapping_spot_keys", value = length(intersect(raw_key, qc_key)), stringsAsFactors = FALSE),
    data.frame(metric = "removed_by_qc", value = length(setdiff(raw_key, qc_key)), stringsAsFactors = FALSE),
    data.frame(metric = "new_only_after_qc", value = length(setdiff(qc_key, raw_key)), stringsAsFactors = FALSE)
  ))
} else {
  comparison_rows <- c(comparison_rows, list(
    data.frame(metric = "spot_key_status", value = "No unique spot key could be established automatically", stringsAsFactors = FALSE)
  ))
}

qc_compare <- do.call(rbind, comparison_rows)
write_tsv(qc_compare, file.path(audit_dir, "M6_0_raw_vs_after_qc_comparison.tsv"))

# ------------------------------------------------------------
# 5. List GSE294385_RAW.tar WITHOUT extracting
# ------------------------------------------------------------
tar_path <- file.path(source_dir, "GSE294385_RAW.tar")
tar_manifest <- NULL

if (file.exists(tar_path)) {
  tar_files <- tryCatch(utils::untar(tar_path, list = TRUE), error = function(e) e)

  if (!inherits(tar_files, "error")) {
    tar_manifest <- data.frame(
      archive_member = tar_files,
      basename = basename(tar_files),
      extension = tools::file_ext(tar_files),
      stringsAsFactors = FALSE
    )

    # Rough sample/file prefix for inventory only; not canonical sample IDs.
    tar_manifest$prefix_before_first_underscore <- sub("_.*$", "", tar_manifest$basename)

    write_tsv(tar_manifest, file.path(audit_dir, "M6_0b_GSE294385_RAW_tar_manifest.tsv"))

    tryCatch({
      ext_tab <- sort(table(tar_manifest$extension, useNA = "ifany"), decreasing = TRUE)
      ext_summary <- data.frame(
        extension = names(ext_tab),
        n_files = as.integer(ext_tab),
        stringsAsFactors = FALSE
      )
      write_tsv(
        ext_summary,
        file.path(audit_dir, "M6_0d_GSE294385_RAW_tar_extension_summary.tsv")
      )
    }, error = function(e) {
      writeLines(
        paste("Non-fatal tar extension summary error:", conditionMessage(e)),
        file.path(audit_dir, "M6_0d_GSE294385_RAW_tar_extension_summary_ERROR.txt")
      )
    })
  } else {
    writeLines(conditionMessage(tar_files),
               file.path(audit_dir, "M6_0b_GSE294385_RAW_tar_LIST_ERROR.txt"))
  }
}

# ------------------------------------------------------------
# 6. Scan authors' R scripts for relevant metadata/file usage
# ------------------------------------------------------------
script_names <- c("Figure2A.R", "FigureS1B_C.R", "Spatial_nb_dis.R")
script_scan_rows <- list()

for (sn in script_names) {
  p <- file.path(source_dir, sn)
  if (!file.exists(p)) next
  txt <- readLines(p, warn = FALSE)

  idx <- grep(
    paste(
      c(
        "meta", "patient", "sample", "slide", "section",
        "lesion", "focus", "foci", "micro", "macro",
        "region", "tumou?r", "stroma", "normal", "liver", "lung",
        "annotation", "pathology",
        "readRDS", "load\\(", "saveRDS", "subset",
        "Barcode", "bar2", "spot_names", "loc_dat", "foci_dat"
      ),
      collapse = "|"
    ),
    txt, ignore.case = TRUE
  )

  if (length(idx)) {
    script_scan_rows[[length(script_scan_rows) + 1]] <- data.frame(
      script = sn,
      line_no = idx,
      text = trimws(txt[idx]),
      stringsAsFactors = FALSE
    )
  }
}

script_scan <- if (length(script_scan_rows)) {
  do.call(rbind, script_scan_rows)
} else {
  data.frame(script = character(), line_no = integer(), text = character())
}

write_tsv(script_scan, file.path(audit_dir, "M6_0_original_R_script_metadata_scan.tsv"))

# ------------------------------------------------------------
# 7. Compact report
# ------------------------------------------------------------
con <- file(report_file, open = "wt")
sink(con)

cat("============================================================\n")
cat("M6.0d GSE294385 micro/macro data audit — tar-summary fix\n")
cat("============================================================\n\n")

cat("[WHY M6.0 MISSED FILES]\n")
cat("Both visium_meta_raw.rds and visium_meta_after_qc.rds are data.frames,\n")
cat("whereas M6.0 exported hierarchy/spot metadata only for Seurat objects.\n")
cat("M6.0b audits these data.frames directly.\n\n")

cat("[PATHS]\n")
cat("Source:       ", source_dir, "\n", sep = "")
cat("Standardized: ", std_root, "\n\n", sep = "")

cat("[RDS OBJECTS]\n")
print(raw_info$summary, row.names = FALSE)
print(qc_info$summary, row.names = FALSE)
cat("\n")

cat("[RAW VS AFTER-QC]\n")
print(qc_compare, row.names = FALSE)
cat("\n")

cat("[AFTER-QC CANDIDATE HIERARCHY FIELDS]\n")
print(qc_info$roles, row.names = FALSE)
cat("\n")

cat("[AFTER-QC CANDIDATE FIELD DETAILS]\n")
candidate_detail_path <- file.path(
  audit_dir, "visium_meta_after_qc_candidate_hierarchy_annotation_columns.tsv"
)
cat("See:\n  ", candidate_detail_path, "\n\n", sep = "")

cat("[MMC2 CLEAN PARSING]\n")
if (!is.null(xlsx_manifest)) {
  print(xlsx_manifest, row.names = FALSE)
} else {
  cat("mmc2.xlsx not available.\n")
}
cat("\n")

cat("[RAW TAR]\n")
if (!is.null(tar_manifest)) {
  cat("Archive members: ", nrow(tar_manifest), "\n", sep = "")
  cat("Archive was LISTED ONLY; nothing was extracted.\n")
  cat("See 00_audit/M6_0b_GSE294385_RAW_tar_manifest.tsv\n")
} else {
  cat("Tar manifest unavailable.\n")
}
cat("\n")

cat("[FILES TO REVIEW NEXT]\n")
cat("00_audit/visium_meta_after_qc_hierarchy_role_candidates.tsv\n")
cat("00_audit/visium_meta_after_qc_candidate_hierarchy_annotation_columns.tsv\n")
cat("01_metadata/visium_meta_after_qc_candidate_spot_metadata.tsv\n")
cat("00_audit/M6_0_raw_vs_after_qc_comparison.tsv\n")
cat("00_audit/M6_0_original_R_script_metadata_scan.tsv\n")
cat("00_audit/M6_0b_mmc2_clean_sheet_manifest.tsv\n")
cat("00_audit/M6_0b_GSE294385_RAW_tar_manifest.tsv\n\n")

cat("[STOP]\n")
cat("Do not yet run Spatial EcoTyper or micro/macro testing.\n")
cat("Next step is to freeze the actual patient/sample/focus/region fields and determine\n")
cat("which files in the raw archive provide the expression matrix and spatial coordinates.\n")

sink()
close(con)

cat("M6.0d completed.\n")
cat("Report: ", report_file, "\n", sep = "")
