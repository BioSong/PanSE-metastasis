#!/usr/bin/env Rscript

# M0_h5ad_followup.R
# Targeted follow-up only: does NOT rerun the full audit and does NOT load the
# full 19.5 GB expression matrix into memory.
#
# Purpose:
# 1) recover the key information missing from the empty main TXT report;
# 2) compare /X and /raw/X using HDF5 metadata + a small sample of non-zero values;
# 3) verify cell IDs between H5AD /obs/_index and scPLM.metadata.txt V1;
# 4) inspect gene IDs;
# 5) re-read Supplementary Table 1 with the correct header row (skip = 1).

project_dir <- "./SE_metastasis"

h5ad_path <- file.path(
  project_dir, "data", "source", "01_panCancer_LM", "scPLM", "scPLM.h5ad"
)
metadata_path <- file.path(
  project_dir, "data", "source", "01_panCancer_LM", "scPLM", "scPLM.metadata.txt"
)
supp_path <- file.path(
  project_dir, "paper", "PanCancer_Liver_Metastasis_Supplementary",
  "Supplementary_Table1.xlsx"
)
report_dir <- file.path(project_dir, "reports")
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

report_file <- file.path(report_dir, "M0_h5ad_followup_report.txt")
supp_clean_file <- file.path(report_dir, "M0_Supplementary_Table1_clean.tsv")

required_pkgs <- c("rhdf5", "data.table", "readxl")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]
if (length(missing_pkgs) > 0) {
  stop("Missing packages: ", paste(missing_pkgs, collapse = ", "))
}

for (p in c(h5ad_path, metadata_path, supp_path)) {
  if (!file.exists(p)) stop("File not found: ", p)
}

log <- character(0)
add <- function(...) {
  log <<- c(log, paste0(...))
}
add_print <- function(x) {
  log <<- c(log, capture.output(print(x)))
}
sep <- function(title) {
  add("")
  add(paste(rep("=", 76), collapse = ""))
  add(title)
  add(paste(rep("=", 76), collapse = ""))
}

safe_attrs <- function(path) {
  tryCatch(
    rhdf5::h5readAttributes(h5ad_path, path),
    error = function(e) list(ERROR = conditionMessage(e))
  )
}

read_first <- function(path, n = 100000L) {
  info <- rhdf5::h5ls(h5ad_path, recursive = TRUE)
  hit <- info[info$group == dirname(path) & info$name == basename(path), , drop = FALSE]
  if (nrow(hit) == 0) return(NULL)

  total <- suppressWarnings(as.numeric(hit$dim[1]))
  if (!is.finite(total)) total <- n
  n <- min(as.integer(n), as.integer(total))

  rhdf5::h5read(h5ad_path, path, index = list(seq_len(n)))
}

summarize_values <- function(x, label) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  add(label)
  add("  n sampled            : ", length(x))
  if (length(x) == 0) return(invisible(NULL))

  add("  min / max            : ", signif(min(x), 7), " / ", signif(max(x), 7))
  add("  negative fraction    : ", sprintf("%.6f", mean(x < 0)))
  add("  integer-like fraction: ",
      sprintf("%.6f", mean(abs(x - round(x)) < 1e-8)))
  add("  quantiles             :")
  q <- stats::quantile(x, probs = c(0, .01, .05, .5, .95, .99, 1), na.rm = TRUE)
  add_print(q)
}

# ------------------------------------------------------------------------------
sep("M0 H5AD TARGETED FOLLOW-UP")
add("Time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
add("This script reads only metadata and small HDF5 slices.")
add("No Seurat object is created. No source file is modified.")

# ------------------------------------------------------------------------------
sep("1. /X and /raw/X HDF5 attributes")

x_attrs <- safe_attrs("/X")
raw_attrs <- safe_attrs("/raw/X")

add("/X attributes:")
add_print(x_attrs)
add("")
add("/raw/X attributes:")
add_print(raw_attrs)

# ------------------------------------------------------------------------------
sep("2. Small non-zero value sample: /X vs /raw/X")

xv <- read_first("/X/data", n = 100000L)
rv <- read_first("/raw/X/data", n = 100000L)

summarize_values(xv, "/X/data")
add("")
summarize_values(rv, "/raw/X/data")

if (!is.null(xv) && !is.null(rv) && length(xv) == length(rv)) {
  add("")
  add("First sampled non-zero values comparison:")
  add("  identical()           : ", identical(as.numeric(xv), as.numeric(rv)))
  add("  max absolute diff     : ",
      signif(max(abs(as.numeric(xv) - as.numeric(rv))), 8))
  add("  mean absolute diff    : ",
      signif(mean(abs(as.numeric(xv) - as.numeric(rv))), 8))
}

# Also compare sparse index structure on a small slice.
xi <- read_first("/X/indices", n = 100000L)
ri <- read_first("/raw/X/indices", n = 100000L)
xp <- read_first("/X/indptr", n = 10000L)
rp <- read_first("/raw/X/indptr", n = 10000L)

add("")
add("Sparse-structure sample comparison:")
add("  X vs raw indices identical: ",
    ifelse(is.null(xi) || is.null(ri), "NA", identical(xi, ri)))
add("  X vs raw indptr identical : ",
    ifelse(is.null(xp) || is.null(rp), "NA", identical(xp, rp)))

# ------------------------------------------------------------------------------
sep("3. Cell IDs: H5AD /obs/_index vs scPLM.metadata.txt")

h5_cell_ids <- rhdf5::h5read(h5ad_path, "/obs/_index")
meta <- data.table::fread(
  metadata_path,
  data.table = FALSE,
  check.names = FALSE,
  showProgress = FALSE
)

add("H5AD cell IDs       : ", length(h5_cell_ids))
add("Metadata rows       : ", nrow(meta))
add("Metadata V1 exists  : ", "V1" %in% names(meta))

if ("V1" %in% names(meta)) {
  meta_ids <- as.character(meta$V1)
  add("V1 unique           : ", !anyDuplicated(meta_ids))
  add("Same length         : ", length(h5_cell_ids) == length(meta_ids))
  add("Same order/exact ID : ",
      identical(as.character(h5_cell_ids), meta_ids))

  if (length(h5_cell_ids) == length(meta_ids)) {
    add("Same ID set         : ",
        setequal(as.character(h5_cell_ids), meta_ids))
  }

  add("")
  add("First 10 H5AD IDs:")
  add(paste(utils::head(h5_cell_ids, 10), collapse = "\n"))
  add("")
  add("First 10 metadata V1 IDs:")
  add(paste(utils::head(meta_ids, 10), collapse = "\n"))
}

# ------------------------------------------------------------------------------
sep("4. Gene IDs")

gene_ids <- rhdf5::h5read(h5ad_path, "/var/_index")
raw_gene_ids <- rhdf5::h5read(h5ad_path, "/raw/var/_index")

add("var/_index genes     : ", length(gene_ids))
add("raw/var/_index genes : ", length(raw_gene_ids))
add("Gene IDs unique      : ", !anyDuplicated(gene_ids))
add("var and raw IDs same : ",
    identical(as.character(gene_ids), as.character(raw_gene_ids)))

gh <- as.character(utils::head(gene_ids, min(5000, length(gene_ids))))
add("Ensembl-like fraction (first <=5000): ",
    sprintf("%.4f", mean(grepl("^ENSG[0-9]+", gh))))
add("")
add("First 30 gene IDs:")
add(paste(utils::head(gene_ids, 30), collapse = "\n"))

# /raw/var/features is present in this H5AD; inspect whether it duplicates _index.
features <- tryCatch(
  rhdf5::h5read(h5ad_path, "/raw/var/features"),
  error = function(e) NULL
)
if (!is.null(features)) {
  add("")
  add("raw/var/features length: ", length(features))
  add("features == raw var IDs: ",
      identical(as.character(features), as.character(raw_gene_ids)))
}

# ------------------------------------------------------------------------------
sep("5. Supplementary Table 1: correct header parsing")

sheets <- readxl::excel_sheets(supp_path)
add("Sheets: ", paste(sheets, collapse = ", "))

# First row is the title; the actual column names are on row 2.
supp <- readxl::read_excel(
  supp_path,
  sheet = sheets[1],
  skip = 1,
  .name_repair = "unique"
)

add("Clean table dimensions: ", nrow(supp), " rows x ", ncol(supp), " columns")
add("Columns:")
add(paste(names(supp), collapse = "\n"))

data.table::fwrite(
  as.data.frame(supp),
  supp_clean_file,
  sep = "\t",
  na = "NA"
)

if ("SampleID" %in% names(supp)) {
  sid <- as.character(supp$SampleID)
  suffix <- sub("^.*-", "", sid)
  add("")
  add("SampleID suffix counts:")
  add_print(sort(table(suffix), decreasing = TRUE))
}

if ("Cancer Type" %in% names(supp)) {
  add("")
  add("Cancer Type counts:")
  add_print(sort(table(supp[["Cancer Type"]], useNA = "ifany"), decreasing = TRUE))
}

# ------------------------------------------------------------------------------
sep("6. Interpretation checklist")

add("If /X and /raw/X are identical in values and sparse structure,")
add("then the public H5AD likely does not retain a second distinct expression layer.")
add("If they differ, M0.2 must determine which representation matches")
add("Spatial EcoTyper input requirements before conversion.")
add("")
add("If H5AD /obs/_index exactly matches metadata V1, V1 is the verified cell key.")
add("")
add("If Supplementary Table 1 parses to 100 samples after skip=1,")
add("use that clean table for cohort construction rather than the previous preview.")

writeLines(log, con = report_file, useBytes = TRUE)

cat("Done.\n")
cat("Report: ", report_file, "\n", sep = "")
cat("Clean Supplementary Table 1: ", supp_clean_file, "\n", sep = "")
