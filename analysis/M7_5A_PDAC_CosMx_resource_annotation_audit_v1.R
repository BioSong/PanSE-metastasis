# ==============================================================================
# M7_5A_PDAC_CosMx_resource_annotation_audit_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.5A CosMx data / annotation resource audit
# VERSION: v1.0
# DATE: 2026-09-10
#
# Purpose:
#   Audit local GSE277782 CosMx resources before high-resolution validation.
#   No biological hypothesis test is performed here.
#
# Data directory:
#   ./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025/CosMx
# ==============================================================================

VERSION <- "M7_5A_PDAC_CosMx_resource_annotation_audit_v1.0"
cat("Running ", VERSION, "\n", sep = "")
options(stringsAsFactors = FALSE)

cosmx_dir <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025/CosMx"
results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"
out_dir <- file.path(results_root, "M7_5A_CosMx_resource_audit")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(cosmx_dir)) stop("CosMx directory not found: ", cosmx_dir)

safe_write_tsv <- function(x, path) {
  df <- as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)
  cc <- names(df)[vapply(df, is.character, logical(1))]
  for (z in cc) {
    df[[z]] <- gsub("[\t\r\n]+", " ", df[[z]], perl = TRUE)
  }
  write.table(
    df, file = path, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE, na = "NA"
  )
}

read_csv_gz <- function(path, nrows = -1L) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  read.csv(
    con, header = TRUE, stringsAsFactors = FALSE,
    check.names = FALSE, nrows = nrows
  )
}

read_csv_gz_header <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  line <- readLines(con, n = 1L, warn = FALSE)
  if (length(line) != 1L) return(character())
  tmp <- read.csv(
    text = line, header = TRUE, stringsAsFactors = FALSE,
    check.names = FALSE, nrows = 0L
  )
  names(tmp)
}

count_gz_lines_stream <- function(path, chunk_n = 100000L) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  n <- 0L
  repeat {
    z <- readLines(con, n = chunk_n, warn = FALSE)
    if (length(z) == 0L) break
    n <- n + length(z)
  }
  n
}

compact_values <- function(x, max_n = 80L) {
  y <- unique(as.character(x))
  y <- y[!is.na(y) & nzchar(trimws(y))]
  y <- sort(y)
  if (length(y) == 0L) return("")
  if (length(y) <= max_n) return(paste(y, collapse = ";"))
  paste0(
    paste(y[seq_len(max_n)], collapse = ";"),
    ";...[", length(y), " unique]"
  )
}

candidate_metadata_columns <- function(nms) {
  pats <- c(
    "cell", "type", "cluster", "annot", "state", "caf", "fibro",
    "tumor", "tumour", "lineage", "patient", "sample", "tissue",
    "site", "slide", "fov", "coord", "^x$", "^y$", "qc"
  )
  keep <- rep(FALSE, length(nms))
  for (p in pats) keep <- keep | grepl(p, nms, ignore.case = TRUE)
  nms[keep]
}

classify_file_role <- function(filename) {
  if (grepl("CosMx_SCT_data", filename, ignore.case = TRUE))
    return("Integrated_SCT_expression")
  if (grepl("Meta\\.data_CoxMx", filename, ignore.case = TRUE))
    return("Integrated_metadata")
  if (grepl("exprMat_file", filename, ignore.case = TRUE))
    return("Slide_expression_matrix")
  if (grepl("metadata_file", filename, ignore.case = TRUE))
    return("Slide_cell_metadata")
  if (grepl("fov_positions_file", filename, ignore.case = TRUE))
    return("Slide_FOV_positions")
  if (grepl("_tx_file", filename, ignore.case = TRUE))
    return("Transcript_coordinates")
  if (grepl("polygons", filename, ignore.case = TRUE))
    return("Cell_polygons")
  if (grepl("CellLabels", filename, ignore.case = TRUE))
    return("Cell_label_images")
  if (grepl("CellOverlay", filename, ignore.case = TRUE))
    return("Cell_overlay_images")
  if (grepl("CompartmentLabels", filename, ignore.case = TRUE))
    return("Compartment_label_images")
  "Other"
}

extract_slide <- function(filename) {
  if (grepl("Slide1", filename, ignore.case = TRUE)) return("Slide1")
  if (grepl("Slide2", filename, ignore.case = TRUE)) return("Slide2")
  NA_character_
}

find_first_matching_column <- function(nms, patterns) {
  for (p in patterns) {
    hit <- nms[grepl(p, nms, ignore.case = TRUE)]
    if (length(hit) > 0L) return(hit[1])
  }
  NA_character_
}

# ------------------------------------------------------------------------------
# 1. File inventory
# ------------------------------------------------------------------------------

all_files <- list.files(cosmx_dir, full.names = TRUE, recursive = FALSE)
if (length(all_files) == 0L) stop("No files found in: ", cosmx_dir)

fi <- file.info(all_files)

inventory <- data.frame(
  Filename = basename(all_files),
  Path = all_files,
  SizeBytes = fi$size,
  SizeMB = round(fi$size / 1024^2, 3),
  Role = vapply(basename(all_files), classify_file_role, character(1)),
  Slide = vapply(basename(all_files), extract_slide, character(1)),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

inventory <- inventory[
  order(inventory$Role, inventory$Slide, inventory$Filename),
  ,
  drop = FALSE
]

safe_write_tsv(
  inventory,
  file.path(out_dir, "M7_5A_CosMx_file_inventory.tsv")
)

# ------------------------------------------------------------------------------
# 2. CSV/GZ structural audit
# ------------------------------------------------------------------------------

csv_files <- inventory[
  grepl("\\.csv\\.gz$", inventory$Filename, ignore.case = TRUE),
  ,
  drop = FALSE
]

structure_list <- list()

for (i in seq_len(nrow(csv_files))) {
  f <- csv_files$Path[i]
  fn <- csv_files$Filename[i]

  cat("[CSV ", i, "/", nrow(csv_files), "] ", fn, "\n", sep = "")

  header <- tryCatch(
    read_csv_gz_header(f),
    error = function(e) character()
  )

  exact_lines <- NA_real_
  if (
    !grepl("_tx_file", fn, ignore.case = TRUE) &&
    csv_files$SizeMB[i] <= 50
  ) {
    exact_lines <- tryCatch(
      count_gz_lines_stream(f),
      error = function(e) NA_real_
    )
  }

  structure_list[[i]] <- data.frame(
    Filename = fn,
    Role = csv_files$Role[i],
    Slide = csv_files$Slide[i],
    SizeMB = csv_files$SizeMB[i],
    HeaderReadSuccess = length(header) > 0L,
    NColumns = length(header),
    NLinesIncludingHeader = exact_lines,
    ColumnNames = paste(header, collapse = ";"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

csv_structure <- do.call(rbind, structure_list)

safe_write_tsv(
  csv_structure,
  file.path(out_dir, "M7_5A_CosMx_csv_structure.tsv")
)

# ------------------------------------------------------------------------------
# 3. Integrated metadata audit
# ------------------------------------------------------------------------------

integrated_meta_path <- inventory$Path[
  inventory$Role == "Integrated_metadata"
]

if (length(integrated_meta_path) != 1L) {
  stop(
    "Expected exactly one integrated metadata file; found ",
    length(integrated_meta_path)
  )
}

integrated_meta <- read_csv_gz(integrated_meta_path)
meta_cols <- names(integrated_meta)

meta_profile <- data.frame(
  Column = meta_cols,
  Class = vapply(
    integrated_meta,
    function(x) paste(class(x), collapse = ";"),
    character(1)
  ),
  N = vapply(integrated_meta, length, integer(1)),
  NMissing = vapply(
    integrated_meta,
    function(x) sum(is.na(x)),
    integer(1)
  ),
  NUnique = vapply(
    integrated_meta,
    function(x) length(unique(x[!is.na(x)])),
    integer(1)
  ),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

safe_write_tsv(
  meta_profile,
  file.path(out_dir, "M7_5A_integrated_metadata_column_profile.tsv")
)

cand_cols <- candidate_metadata_columns(meta_cols)
meta_value_rows <- list()

for (cc in cand_cols) {
  meta_value_rows[[length(meta_value_rows) + 1L]] <- data.frame(
    Source = "Integrated_metadata",
    Column = cc,
    NUnique = length(unique(integrated_meta[[cc]][!is.na(integrated_meta[[cc]])])),
    Values = compact_values(integrated_meta[[cc]]),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

integrated_meta_values <- if (length(meta_value_rows) > 0L) {
  do.call(rbind, meta_value_rows)
} else {
  data.frame()
}

safe_write_tsv(
  integrated_meta_values,
  file.path(out_dir, "M7_5A_integrated_metadata_candidate_values.tsv")
)

annotation_terms <- c(
  "fibroblast", "caf", "mycaf", "icaf", "apcaf",
  "tumor", "tumour", "malignant",
  "macrophage", "tam", "t cell", "b cell",
  "plasma", "endothelial", "myeloid"
)

ann_rows <- list()

for (cc in meta_cols) {
  vals <- as.character(integrated_meta[[cc]])
  n_unique <- length(unique(vals[!is.na(vals)]))
  if (n_unique > 500L) next

  vals_lower <- tolower(vals)

  for (term in annotation_terms) {
    hit <- grepl(term, vals_lower, fixed = TRUE)
    if (any(hit, na.rm = TRUE)) {
      ann_rows[[length(ann_rows) + 1L]] <- data.frame(
        Source = "Integrated_metadata",
        Column = cc,
        Term = term,
        NMatchedRows = sum(hit, na.rm = TRUE),
        MatchedValues = compact_values(vals[hit], max_n = 50L),
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
    }
  }
}

annotation_hits <- if (length(ann_rows) > 0L) {
  do.call(rbind, ann_rows)
} else {
  data.frame(
    Source = character(),
    Column = character(),
    Term = character(),
    NMatchedRows = integer(),
    MatchedValues = character(),
    stringsAsFactors = FALSE
  )
}

safe_write_tsv(
  annotation_hits,
  file.path(out_dir, "M7_5A_integrated_metadata_annotation_hits.tsv")
)

# ------------------------------------------------------------------------------
# 4. Slide-level metadata and FOV-position audit
# ------------------------------------------------------------------------------

slide_meta_files <- inventory[
  inventory$Role == "Slide_cell_metadata",
  ,
  drop = FALSE
]

slide_meta_summary_list <- list()
slide_meta_value_rows <- list()

for (i in seq_len(nrow(slide_meta_files))) {
  md <- read_csv_gz(slide_meta_files$Path[i])
  nms <- names(md)

  fov_col <- find_first_matching_column(nms, c("^fov$", "fov"))
  cell_col <- find_first_matching_column(
    nms,
    c("^cell_id$", "cell.*id", "^cell$")
  )
  x_col <- find_first_matching_column(
    nms,
    c("center.*x", "centroid.*x", "global.*x", "^x$")
  )
  y_col <- find_first_matching_column(
    nms,
    c("center.*y", "centroid.*y", "global.*y", "^y$")
  )

  slide_meta_summary_list[[length(slide_meta_summary_list) + 1L]] <- data.frame(
    Slide = slide_meta_files$Slide[i],
    Filename = slide_meta_files$Filename[i],
    NRows = nrow(md),
    NColumns = ncol(md),
    FOVColumn = fov_col,
    NUniqueFOV = if (!is.na(fov_col)) {
      length(unique(md[[fov_col]][!is.na(md[[fov_col]])]))
    } else {
      NA_integer_
    },
    CellIDColumn = cell_col,
    XColumn = x_col,
    YColumn = y_col,
    HasXY = !is.na(x_col) && !is.na(y_col),
    ColumnNames = paste(nms, collapse = ";"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  for (cc in candidate_metadata_columns(nms)) {
    slide_meta_value_rows[[length(slide_meta_value_rows) + 1L]] <- data.frame(
      Source = paste0("Slide_metadata_", slide_meta_files$Slide[i]),
      Column = cc,
      NUnique = length(unique(md[[cc]][!is.na(md[[cc]])])),
      Values = compact_values(md[[cc]]),
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }
}

slide_meta_summary <- if (length(slide_meta_summary_list) > 0L) {
  do.call(rbind, slide_meta_summary_list)
} else {
  data.frame()
}

slide_meta_values <- if (length(slide_meta_value_rows) > 0L) {
  do.call(rbind, slide_meta_value_rows)
} else {
  data.frame()
}

safe_write_tsv(
  slide_meta_summary,
  file.path(out_dir, "M7_5A_slide_cell_metadata_summary.tsv")
)

safe_write_tsv(
  slide_meta_values,
  file.path(out_dir, "M7_5A_slide_cell_metadata_candidate_values.tsv")
)

slide_fov_files <- inventory[
  inventory$Role == "Slide_FOV_positions",
  ,
  drop = FALSE
]

fov_rows <- list()

for (i in seq_len(nrow(slide_fov_files))) {
  fd <- read_csv_gz(slide_fov_files$Path[i])

  fov_rows[[length(fov_rows) + 1L]] <- data.frame(
    Slide = slide_fov_files$Slide[i],
    Filename = slide_fov_files$Filename[i],
    NRows = nrow(fd),
    NColumns = ncol(fd),
    ColumnNames = paste(names(fd), collapse = ";"),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

fov_summary <- if (length(fov_rows) > 0L) {
  do.call(rbind, fov_rows)
} else {
  data.frame()
}

safe_write_tsv(
  fov_summary,
  file.path(out_dir, "M7_5A_FOV_position_summary.tsv")
)

# ------------------------------------------------------------------------------
# 5. TAR inventory; do not extract large CellOverlay archives
# ------------------------------------------------------------------------------

tar_files <- inventory[
  grepl("\\.tar\\.gz$", inventory$Filename, ignore.case = TRUE),
  ,
  drop = FALSE
]

tar_rows <- list()

for (i in seq_len(nrow(tar_files))) {
  should_list <- (
    tar_files$Role[i] != "Cell_overlay_images" &&
    tar_files$SizeMB[i] <= 100
  )

  members <- character()

  if (should_list) {
    members <- tryCatch(
      utils::untar(tar_files$Path[i], list = TRUE),
      error = function(e) character()
    )
  }

  tar_rows[[length(tar_rows) + 1L]] <- data.frame(
    Filename = tar_files$Filename[i],
    Role = tar_files$Role[i],
    Slide = tar_files$Slide[i],
    SizeMB = tar_files$SizeMB[i],
    Listed = should_list,
    NMembers = if (should_list) length(members) else NA_integer_,
    FirstMembers = if (length(members) > 0L) {
      paste(head(members, 30L), collapse = ";")
    } else {
      ""
    },
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

tar_inventory <- if (length(tar_rows) > 0L) {
  do.call(rbind, tar_rows)
} else {
  data.frame()
}

safe_write_tsv(
  tar_inventory,
  file.path(out_dir, "M7_5A_CosMx_tar_inventory.tsv")
)

# ------------------------------------------------------------------------------
# 6. Integrated SCT structure/orientation hint
# ------------------------------------------------------------------------------

sct_path <- inventory$Path[
  inventory$Role == "Integrated_SCT_expression"
]

sct_audit <- data.frame()

if (length(sct_path) == 1L) {
  sct_header <- read_csv_gz_header(sct_path)
  sct_preview <- read_csv_gz(sct_path, nrows = 5L)
  n_sct_lines <- count_gz_lines_stream(sct_path)

  metadata_value_pool <- unique(
    unlist(
      lapply(
        integrated_meta,
        function(x) as.character(x)
      ),
      use.names = FALSE
    )
  )

  n_header_overlap <- sum(sct_header %in% metadata_value_pool)

  first_col_values <- if (ncol(sct_preview) >= 1L) {
    as.character(sct_preview[[1]])
  } else {
    character()
  }

  n_first_overlap <- sum(first_col_values %in% metadata_value_pool)

  orientation_hint <- "Orientation unresolved from lightweight audit"

  if (n_header_overlap >= 10L) {
    orientation_hint <- "Likely genes x cells; many SCT column names match metadata values"
  } else if (n_first_overlap >= 2L) {
    orientation_hint <- "Possible cells x genes; first-column values match metadata"
  }

  sct_audit <- data.frame(
    Filename = basename(sct_path),
    NLinesIncludingHeader = n_sct_lines,
    NColumns = length(sct_header),
    FirstColumnName = if (length(sct_header) > 0L) sct_header[1] else NA_character_,
    HeaderNamesMatchingAnyMetadataValue = n_header_overlap,
    FirstFiveFirstColumnValues = paste(first_col_values, collapse = ";"),
    FirstColumnValuesMatchingAnyMetadataValue = n_first_overlap,
    OrientationHint = orientation_hint,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
}

safe_write_tsv(
  sct_audit,
  file.path(out_dir, "M7_5A_integrated_SCT_structure.tsv")
)

# ------------------------------------------------------------------------------
# 7. Capability summary
# ------------------------------------------------------------------------------

has_patient_field <- any(grepl("patient|^pt$", meta_cols, ignore.case = TRUE))
has_sample_field <- any(grepl("sample", meta_cols, ignore.case = TRUE))
has_site_field <- any(grepl("site|tissue|organ", meta_cols, ignore.case = TRUE))
has_fov_field <- any(grepl("fov", meta_cols, ignore.case = TRUE))

if (nrow(slide_meta_summary) > 0L) {
  has_fov_field <- has_fov_field | any(!is.na(slide_meta_summary$FOVColumn))
  has_xy <- any(slide_meta_summary$HasXY)
} else {
  has_xy <- FALSE
}

has_annotation_like_column <- any(
  grepl("cell.*type|type|cluster|annot|state", meta_cols, ignore.case = TRUE)
)

has_fibro_caf_label <- any(annotation_hits$Term %in% c("fibroblast", "caf"))
has_caf_state_label <- any(annotation_hits$Term %in% c("mycaf", "icaf", "apcaf"))
has_tumour_label <- any(annotation_hits$Term %in% c("tumor", "tumour", "malignant"))

capability <- data.frame(
  Capability = c(
    "Integrated cell-level metadata",
    "Integrated SCT expression",
    "Patient field in integrated metadata",
    "Sample field in integrated metadata",
    "Primary/LiM or tissue/site field in integrated metadata",
    "FOV information",
    "Cell-level XY coordinates in slide metadata",
    "Annotation/cluster-like field in integrated metadata",
    "Fibroblast/CAF labels detected",
    "myCAF/iCAF/apCAF labels detected",
    "Tumour/malignant labels detected",
    "Cell polygons",
    "Transcript coordinates",
    "Compartment label images"
  ),
  Available = c(
    nrow(integrated_meta) > 0L,
    length(sct_path) == 1L,
    has_patient_field,
    has_sample_field,
    has_site_field,
    has_fov_field,
    has_xy,
    has_annotation_like_column,
    has_fibro_caf_label,
    has_caf_state_label,
    has_tumour_label,
    any(inventory$Role == "Cell_polygons"),
    any(inventory$Role == "Transcript_coordinates"),
    any(inventory$Role == "Compartment_label_images")
  ),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

safe_write_tsv(
  capability,
  file.path(out_dir, "M7_5A_CosMx_capability_summary.tsv")
)

# ------------------------------------------------------------------------------
# 8. Report
# ------------------------------------------------------------------------------

report_lines <- c(
  paste0("SCRIPT VERSION: ", VERSION),
  "",
  "M7.5A CosMx data and annotation resource audit",
  "===============================================",
  "",
  "[DATA DIRECTORY]",
  cosmx_dir,
  "",
  "[FILE INVENTORY]",
  paste(capture.output(print(inventory)), collapse = "\n"),
  "",
  "[INTEGRATED METADATA]",
  paste0("Rows: ", nrow(integrated_meta)),
  paste0("Columns: ", ncol(integrated_meta)),
  paste0("Column names: ", paste(meta_cols, collapse = ";")),
  "",
  "[INTEGRATED METADATA - CANDIDATE VALUES]",
  paste(capture.output(print(integrated_meta_values)), collapse = "\n"),
  "",
  "[ANNOTATION HITS]",
  paste(capture.output(print(annotation_hits)), collapse = "\n"),
  "",
  "[SLIDE CELL METADATA]",
  paste(capture.output(print(slide_meta_summary)), collapse = "\n"),
  "",
  "[FOV POSITION FILES]",
  paste(capture.output(print(fov_summary)), collapse = "\n"),
  "",
  "[INTEGRATED SCT STRUCTURE]",
  paste(capture.output(print(sct_audit)), collapse = "\n"),
  "",
  "[CAPABILITY SUMMARY]",
  paste(capture.output(print(capability)), collapse = "\n"),
  "",
  "[M7.5 DECISION LOGIC]",
  "1. If Patient/Sample/Site + FOV + cell-type annotation + XY are present,",
  "   M7.5 can directly use author-provided cell identities and coordinates.",
  "2. If fibroblast/CAF is annotated but myCAF/iCAF/apCAF are absent, retain",
  "   author fibroblast identity and perform only targeted CAF-state scoring",
  "   within fibroblasts using the already-audited Table S9 signatures.",
  "3. If broad fibroblast/tumour annotations are absent, do not immediately",
  "   launch a full de novo cell atlas; first assess whether a narrow targeted",
  "   annotation is feasible from the integrated SCT object.",
  "4. CellOverlay archives are optional visualization/QC resources.",
  "5. CosMx is a Primary/LiM high-resolution validation layer only."
)

writeLines(
  report_lines,
  file.path(out_dir, "M7_5A_report.txt")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "M7_5A_sessionInfo.txt")
)

cat("\nCompleted: ", VERSION, "\n", sep = "")
cat("Output directory: ", out_dir, "\n", sep = "")
