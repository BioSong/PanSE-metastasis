#!/usr/bin/env Rscript

# =============================================================================
# M0_h5ad_structure_audit.R
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
# Module : M0 - 数据检查、标准化与 cohort 构建
#
# PURPOSE
#   1) 只读检查 scPLM.h5ad 内部结构，不转换为 Seurat，不做生物学分析
#   2) 检查 scPLM.metadata.txt 的字段与规模
#   3) 检查 Supplementary_Table1.xlsx 的 sheet、字段与样本信息
#   4) 比较 H5AD obs 与外部 metadata 的基本一致性
#   5) 输出结构审计报告，为下一步决定使用 .X / layers / raw 中哪一层做准备
#
# IMPORTANT
#   - 不修改 scPLM.h5ad
#   - 不创建 Seurat object
#   - 不运行 Spatial EcoTyper
#   - 不自动安装 R 包
#   - 对表达层类型只给出启发式线索，不自动下结论
#
# Required packages:
#   install.packages(c("data.table", "readxl"))
#   if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#   BiocManager::install(c("anndataR", "rhdf5"))
# =============================================================================

# -----------------------------------------------------------------------------
# 0. Paths
# -----------------------------------------------------------------------------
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

report_file <- file.path(report_dir, "M0_h5ad_structure_audit.txt")
h5_tree_file <- file.path(report_dir, "M0_h5ad_hierarchy.tsv")
obs_cols_file <- file.path(report_dir, "M0_h5ad_obs_columns.tsv")
var_cols_file <- file.path(report_dir, "M0_h5ad_var_columns.tsv")
external_meta_cols_file <- file.path(report_dir, "M0_scPLM_metadata_columns.tsv")
supp_preview_file <- file.path(report_dir, "M0_Supplementary_Table1_preview.tsv")
session_file <- file.path(report_dir, "M0_sessionInfo.txt")

# -----------------------------------------------------------------------------
# 1. Helpers
# -----------------------------------------------------------------------------
timestamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S")

fmt_bytes <- function(x) {
  if (is.na(x)) return(NA_character_)
  units <- c("B", "KB", "MB", "GB", "TB")
  if (x <= 0) return("0 B")
  i <- min(floor(log(x, 1024)), length(units) - 1)
  sprintf("%.2f %s", x / (1024^i), units[i + 1])
}

section <- function(title) {
  cat("\n", paste0(rep("=", 78), collapse = ""), "\n", sep = "")
  cat(title, "\n")
  cat(paste0(rep("=", 78), collapse = ""), "\n", sep = "")
}

subsection <- function(title) cat("\n--- ", title, " ---\n", sep = "")

safe_names <- function(x) {
  tryCatch(names(x), error = function(e) character(0))
}

safe_class <- function(x) {
  tryCatch(paste(class(x), collapse = " / "), error = function(e) "ERROR")
}

safe_dim <- function(x) {
  tryCatch({
    d <- dim(x)
    if (is.null(d)) NA_character_ else paste(d, collapse = " x ")
  }, error = function(e) paste0("ERROR: ", conditionMessage(e)))
}

safe_unique_n <- function(x) {
  tryCatch(length(unique(x)), error = function(e) NA_integer_)
}

package_status <- function(pkgs) {
  data.frame(
    package = pkgs,
    installed = vapply(pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1)),
    version = vapply(
      pkgs,
      function(p) {
        if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else NA_character_
      },
      FUN.VALUE = character(1)
    ),
    stringsAsFactors = FALSE
  )
}

# Read only a very small block from a matrix.
# The diagnostic is heuristic only and must NOT be used as final proof of layer identity.
matrix_diagnostic <- function(mat, label, n_obs = 100, n_var = 100) {
  cat("\n[Small-block diagnostic] ", label, "\n", sep = "")

  d <- tryCatch(dim(mat), error = function(e) NULL)
  if (is.null(d) || length(d) != 2 || any(d == 0)) {
    cat("  Unable to determine matrix dimensions.\n")
    return(invisible(NULL))
  }

  nr <- min(n_obs, d[1])
  nc <- min(n_var, d[2])

  block <- tryCatch(
    mat[seq_len(nr), seq_len(nc), drop = FALSE],
    error = function(e) {
      cat("  Failed to read small block: ", conditionMessage(e), "\n", sep = "")
      NULL
    }
  )
  if (is.null(block)) return(invisible(NULL))

  block <- tryCatch(as.matrix(block), error = function(e) block)
  vals <- as.numeric(block)
  vals <- vals[is.finite(vals)]

  if (length(vals) == 0) {
    cat("  No finite values in inspected block.\n")
    return(invisible(NULL))
  }

  nonzero <- vals[vals != 0]
  integer_like <- if (length(nonzero) > 0) {
    mean(abs(nonzero - round(nonzero)) < 1e-8)
  } else {
    NA_real_
  }

  cat("  inspected block     : ", nr, " cells x ", nc, " genes\n", sep = "")
  cat("  min / max           : ", signif(min(vals), 6), " / ", signif(max(vals), 6), "\n", sep = "")
  cat("  zero fraction       : ", sprintf("%.4f", mean(vals == 0)), "\n", sep = "")
  cat("  negative fraction   : ", sprintf("%.4f", mean(vals < 0)), "\n", sep = "")
  cat("  integer-like nonzero: ",
      ifelse(is.na(integer_like), "NA", sprintf("%.4f", integer_like)), "\n", sep = "")
  cat("  NOTE: integer-like values may suggest counts; negative values may suggest scaled/residual data.\n")
}

find_id_candidates <- function(df, expected_n = NULL) {
  if (ncol(df) == 0) return(data.frame())
  out <- lapply(names(df), function(nm) {
    x <- df[[nm]]
    n_nonmissing <- sum(!is.na(x))
    n_unique <- length(unique(x[!is.na(x)]))
    data.frame(
      field = nm,
      class = paste(class(x), collapse = "/"),
      n_nonmissing = n_nonmissing,
      n_unique = n_unique,
      unique_fraction = if (n_nonmissing == 0) NA_real_ else n_unique / n_nonmissing,
      matches_expected_rows = if (is.null(expected_n)) NA else (n_nonmissing == expected_n),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, out)
  out[order(-out$unique_fraction), , drop = FALSE]
}

# -----------------------------------------------------------------------------
# 2. Input file checks
# -----------------------------------------------------------------------------
required_files <- c(
  scPLM_h5ad = h5ad_path,
  scPLM_metadata = metadata_path,
  Supplementary_Table1 = supp_path
)

missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop(
    "The following input files were not found:\n",
    paste(names(missing_files), missing_files, sep = " -> ", collapse = "\n"),
    "\n\nCurrent working directory: ", getwd(),
    "\nRun this script from the directory that contains the SE_metastasis folder, ",
    "or edit project_dir at the top of the script."
  )
}

# -----------------------------------------------------------------------------
# 3. Package checks
# -----------------------------------------------------------------------------
pkgs <- c("anndataR", "rhdf5", "data.table", "readxl")
pkg_stat <- package_status(pkgs)
missing_pkgs <- pkg_stat$package[!pkg_stat$installed]

if (length(missing_pkgs) > 0) {
  message("Missing packages: ", paste(missing_pkgs, collapse = ", "))
  message(
    "\nCRAN:\n",
    'install.packages(c("data.table", "readxl"))\n',
    "\nBioconductor:\n",
    'if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")\n',
    'BiocManager::install(c("anndataR", "rhdf5"))\n'
  )
  stop("Install missing packages, restart R, and rerun the script.")
}

# -----------------------------------------------------------------------------
# 4. Start report
# -----------------------------------------------------------------------------
sink(report_file, split = TRUE)
on.exit({
  while (sink.number() > 0) sink()
}, add = TRUE)

section("M0 H5AD STRUCTURE AUDIT")
cat("Project directory : ", normalizePath(project_dir), "\n", sep = "")
cat("Audit time        : ", timestamp(), "\n", sep = "")
cat("R version         : ", R.version.string, "\n", sep = "")
cat("Working directory : ", getwd(), "\n", sep = "")

subsection("Package versions")
print(pkg_stat, row.names = FALSE)

subsection("Input files")
for (nm in names(required_files)) {
  p <- required_files[[nm]]
  info <- file.info(p)
  cat(sprintf("%-24s %s\n", paste0(nm, ":"), normalizePath(p)))
  cat(sprintf("%-24s %s\n", "size:", fmt_bytes(info$size)))
  cat(sprintf("%-24s %s\n\n", "modified:", as.character(info$mtime)))
}

cat("Computing MD5 checksums. The 19.5 GB H5AD may take some time...\n")
md5 <- tools::md5sum(required_files)
print(md5)

# -----------------------------------------------------------------------------
# 5. Low-level HDF5 hierarchy audit
# -----------------------------------------------------------------------------
section("1. LOW-LEVEL HDF5 STRUCTURE")
cat("Using rhdf5::h5ls() to list the HDF5 hierarchy without loading the full matrix into RAM.\n")

h5_tree <- rhdf5::h5ls(h5ad_path, recursive = TRUE, all = TRUE)
data.table::fwrite(h5_tree, h5_tree_file, sep = "\t")

cat("\nTop-level H5AD entries:\n")
top_level <- h5_tree[h5_tree$group == "/", , drop = FALSE]
print(
  top_level[, intersect(c("group", "name", "otype", "dclass", "dim"), colnames(top_level)), drop = FALSE],
  row.names = FALSE
)
cat("\nFull hierarchy saved to:\n  ", h5_tree_file, "\n", sep = "")

all_paths <- ifelse(
  h5_tree$group == "/",
  paste0("/", h5_tree$name),
  paste0(h5_tree$group, "/", h5_tree$name)
)

cat("\nStandard AnnData components detected:\n")
standard_components <- c("X", "obs", "var", "layers", "raw", "obsm", "varm", "obsp", "varp", "uns")
for (comp in standard_components) {
  exists_comp <- any(all_paths == paste0("/", comp) | grepl(paste0("^/", comp, "/"), all_paths))
  cat(sprintf("  %-8s : %s\n", comp, ifelse(exists_comp, "YES", "NO")))
}

layer_paths <- all_paths[grepl("^/layers/", all_paths)]
layer_names_h5 <- character(0)
if (length(layer_paths) > 0) {
  layer_names_h5 <- unique(sub("^/layers/([^/]+).*$", "\\1", layer_paths))
  layer_names_h5 <- layer_names_h5[nzchar(layer_names_h5)]
}

cat("\nLayer names detected from HDF5 hierarchy:\n")
if (length(layer_names_h5) == 0) cat("  <none detected>\n") else cat("  ", paste(layer_names_h5, collapse = ", "), "\n", sep = "")
cat("\n/raw present: ", ifelse(any(grepl("^/raw(/|$)", all_paths)), "YES", "NO"), "\n", sep = "")

inspect_h5_attrs <- function(path_in_h5) {
  cat("\nAttributes for ", path_in_h5, ":\n", sep = "")
  attrs <- tryCatch(rhdf5::h5readAttributes(h5ad_path, path_in_h5), error = function(e) NULL)
  if (is.null(attrs) || length(attrs) == 0) cat("  <none or not accessible>\n") else print(attrs)
}

if (any(all_paths == "/X" | grepl("^/X/", all_paths))) inspect_h5_attrs("/X")
if (any(grepl("^/raw/X(/|$)", all_paths))) inspect_h5_attrs("/raw/X")
if (length(layer_names_h5) > 0) {
  for (ly in layer_names_h5) inspect_h5_attrs(paste0("/layers/", ly))
}

# -----------------------------------------------------------------------------
# 6. Open H5AD with anndataR in disk-backed read-only mode
# -----------------------------------------------------------------------------
section("2. anndataR DISK-BACKED AUDIT")
cat("Opening with read_h5ad(as = 'HDF5AnnData', mode = 'r').\n")
cat("This is read-only and disk-backed; no Seurat conversion is performed.\n\n")

adata <- anndataR::read_h5ad(h5ad_path, as = "HDF5AnnData", mode = "r")

cat("AnnData summary:\n")
print(adata)
cat("\nClass       : ", paste(class(adata), collapse = " / "), "\n", sep = "")
cat("Dimensions  : ", paste(dim(adata), collapse = " x "), " [cells x genes]\n", sep = "")
cat("n_obs       : ", nrow(adata), "\n", sep = "")
cat("n_vars      : ", ncol(adata), "\n", sep = "")
cat("X class     : ", safe_class(adata$X), "\n", sep = "")
cat("X dimension : ", safe_dim(adata$X), "\n", sep = "")

matrix_diagnostic(adata$X, "adata$X", n_obs = 100, n_var = 100)

# -----------------------------------------------------------------------------
# 7. H5AD obs audit
# -----------------------------------------------------------------------------
section("3. H5AD obs (CELL METADATA)")
obs <- adata$obs
cat("obs class      : ", safe_class(obs), "\n", sep = "")
cat("obs dimensions : ", paste(dim(obs), collapse = " x "), "\n", sep = "")
cat("obs columns    : ", ncol(obs), "\n", sep = "")

obs_col_table <- data.frame(
  field = names(obs),
  class = vapply(obs, function(x) paste(class(x), collapse = "/"), character(1)),
  n_missing = vapply(obs, function(x) sum(is.na(x)), numeric(1)),
  n_unique = vapply(obs, safe_unique_n, integer(1)),
  stringsAsFactors = FALSE
)
data.table::fwrite(obs_col_table, obs_cols_file, sep = "\t")

cat("\nobs column summary saved to:\n  ", obs_cols_file, "\n", sep = "")
cat("\nFirst 10 obs fields:\n")
print(utils::head(obs_col_table, 10), row.names = FALSE)

cat("\nFirst 5 cells x first 10 obs fields:\n")
print(obs[seq_len(min(5, nrow(obs))), seq_len(min(10, ncol(obs))), drop = FALSE])

obs_names <- tryCatch(adata$obs_names, error = function(e) rownames(obs))
cat("\nFirst 10 cell names:\n")
print(utils::head(obs_names, 10))
cat("\nCell names unique: ", !anyDuplicated(obs_names), "\n", sep = "")

# -----------------------------------------------------------------------------
# 8. H5AD var audit
# -----------------------------------------------------------------------------
section("4. H5AD var (GENE / FEATURE METADATA)")
var <- adata$var
cat("var class      : ", safe_class(var), "\n", sep = "")
cat("var dimensions : ", paste(dim(var), collapse = " x "), "\n", sep = "")
cat("var columns    : ", ncol(var), "\n", sep = "")

var_col_table <- data.frame(
  field = names(var),
  class = vapply(var, function(x) paste(class(x), collapse = "/"), character(1)),
  n_missing = vapply(var, function(x) sum(is.na(x)), numeric(1)),
  n_unique = vapply(var, safe_unique_n, integer(1)),
  stringsAsFactors = FALSE
)
data.table::fwrite(var_col_table, var_cols_file, sep = "\t")

cat("\nvar column summary saved to:\n  ", var_cols_file, "\n", sep = "")
cat("\nFirst 10 var fields:\n")
print(utils::head(var_col_table, 10), row.names = FALSE)

cat("\nFirst 10 genes x first 10 var fields:\n")
if (ncol(var) > 0) {
  print(var[seq_len(min(10, nrow(var))), seq_len(min(10, ncol(var))), drop = FALSE])
} else {
  cat("  var has no metadata columns.\n")
}

var_names <- tryCatch(adata$var_names, error = function(e) rownames(var))
cat("\nFirst 30 gene names:\n")
print(utils::head(var_names, 30))
cat("\nGene names unique: ", !anyDuplicated(var_names), "\n", sep = "")

gene_head <- as.character(utils::head(var_names, min(5000, length(var_names))))
ensembl_frac <- mean(grepl("^ENSG[0-9]+", gene_head))
symbol_like_frac <- mean(grepl("^[A-Za-z0-9_.-]+$", gene_head) & !grepl("^ENSG[0-9]+", gene_head))
cat("\nGene-ID heuristic (first up to 5000 features):\n")
cat("  Ensembl-like fraction : ", sprintf("%.4f", ensembl_frac), "\n", sep = "")
cat("  Symbol-like fraction  : ", sprintf("%.4f", symbol_like_frac), "\n", sep = "")
cat("  NOTE: naming heuristic only.\n")

# -----------------------------------------------------------------------------
# 9. Other AnnData components
# -----------------------------------------------------------------------------
section("5. H5AD OTHER COMPONENTS")
component_objects <- list(
  layers = adata$layers,
  obsm = adata$obsm,
  varm = adata$varm,
  obsp = adata$obsp,
  varp = adata$varp,
  uns = adata$uns
)

for (nm in names(component_objects)) {
  keys <- safe_names(component_objects[[nm]])
  cat(sprintf("%-7s : %s\n", nm,
              ifelse(length(keys) == 0, "<none / names not exposed>", paste(keys, collapse = ", "))))
}

layer_keys_r <- safe_names(adata$layers)
if (length(layer_keys_r) > 0) {
  subsection("Small-block diagnostics for layers")
  for (ly in layer_keys_r) {
    layer_obj <- tryCatch(adata$layers[[ly]], error = function(e) NULL)
    if (!is.null(layer_obj)) {
      cat("\nLayer: ", ly, "\n", sep = "")
      cat("  class: ", safe_class(layer_obj), "\n", sep = "")
      cat("  dim  : ", safe_dim(layer_obj), "\n", sep = "")
      matrix_diagnostic(layer_obj, paste0("layers[['", ly, "']]"), n_obs = 100, n_var = 100)
    }
  }
}

# -----------------------------------------------------------------------------
# 10. External scPLM.metadata.txt audit
# -----------------------------------------------------------------------------
section("6. EXTERNAL scPLM.metadata.txt")
external_meta <- data.table::fread(
  metadata_path, data.table = FALSE, check.names = FALSE, showProgress = FALSE
)

cat("Dimensions : ", paste(dim(external_meta), collapse = " x "), "\n", sep = "")
cat("Columns    : ", ncol(external_meta), "\n", sep = "")

external_col_table <- data.frame(
  field = names(external_meta),
  class = vapply(external_meta, function(x) paste(class(x), collapse = "/"), character(1)),
  n_missing = vapply(external_meta, function(x) sum(is.na(x)), numeric(1)),
  n_unique = vapply(external_meta, safe_unique_n, integer(1)),
  stringsAsFactors = FALSE
)
data.table::fwrite(external_col_table, external_meta_cols_file, sep = "\t")

cat("\nExternal metadata column summary saved to:\n  ", external_meta_cols_file, "\n", sep = "")
cat("\nAll external metadata fields:\n")
print(external_col_table, row.names = FALSE)

cat("\nFirst 5 rows x first 10 columns:\n")
print(external_meta[seq_len(min(5, nrow(external_meta))), seq_len(min(10, ncol(external_meta))), drop = FALSE])

id_candidates <- find_id_candidates(external_meta, expected_n = nrow(adata))
cat("\nPotential cell-ID fields (ranked by uniqueness):\n")
print(utils::head(id_candidates, 15), row.names = FALSE)

# -----------------------------------------------------------------------------
# 11. Compare H5AD obs and external metadata
# -----------------------------------------------------------------------------
section("7. H5AD obs vs EXTERNAL METADATA")
cat("H5AD cell count            : ", nrow(adata), "\n", sep = "")
cat("External metadata row count: ", nrow(external_meta), "\n", sep = "")
cat("Same row count             : ", nrow(adata) == nrow(external_meta), "\n", sep = "")

common_fields <- intersect(names(obs), names(external_meta))
cat("\nFields with identical names in h5ad.obs and scPLM.metadata.txt:\n")
if (length(common_fields) == 0) cat("  <none>\n") else cat("  ", paste(common_fields, collapse = "\n  "), "\n", sep = "")

exact_id_matches <- character(0)
for (nm in names(external_meta)) {
  x <- as.character(external_meta[[nm]])
  if (length(x) != length(obs_names)) next
  if (all(!is.na(x)) && length(unique(x)) == length(x)) {
    if (identical(x, as.character(obs_names))) exact_id_matches <- c(exact_id_matches, nm)
  }
}

cat("\nExternal fields exactly matching H5AD obs_names in the same order:\n")
if (length(exact_id_matches) == 0) {
  cat("  <none detected automatically>\n")
  cat("  This does not prove inconsistency; IDs may be stored/formatted differently.\n")
} else {
  cat("  ", paste(exact_id_matches, collapse = ", "), "\n", sep = "")
}

if (length(common_fields) > 0 && nrow(obs) == nrow(external_meta)) {
  concordance <- lapply(common_fields, function(nm) {
    a <- as.character(obs[[nm]])
    b <- as.character(external_meta[[nm]])
    same <- (a == b) | (is.na(a) & is.na(b))
    data.frame(
      field = nm,
      concordant_fraction = mean(same, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  concordance <- do.call(rbind, concordance)
  cat("\nSame-name field concordance (row-order based):\n")
  print(concordance, row.names = FALSE)
}

# -----------------------------------------------------------------------------
# 12. Supplementary Table 1 audit
# -----------------------------------------------------------------------------
section("8. Supplementary_Table1.xlsx")
sheets <- readxl::excel_sheets(supp_path)
cat("Sheets:\n  ", paste(sheets, collapse = "\n  "), "\n", sep = "")

for (sh in sheets) {
  dat <- readxl::read_excel(supp_path, sheet = sh, .name_repair = "minimal")
  cat("\nSheet: ", sh, "\n", sep = "")
  cat("  dimensions: ", nrow(dat), " rows x ", ncol(dat), " columns\n", sep = "")
  cat("  fields:\n    ", paste(names(dat), collapse = "\n    "), "\n", sep = "")
}

supp1 <- readxl::read_excel(supp_path, sheet = sheets[1], .name_repair = "minimal")
data.table::fwrite(as.data.frame(utils::head(supp1, 100)), supp_preview_file, sep = "\t", na = "NA")

cat("\nFirst-sheet first 100 rows saved to:\n  ", supp_preview_file, "\n", sep = "")
cat("\nFirst 10 rows of first sheet:\n")
print(utils::head(supp1, 10))

# -----------------------------------------------------------------------------
# 13. M0 interpretation checklist
# -----------------------------------------------------------------------------
section("9. WHAT TO REVIEW BEFORE M0.2")
cat(
  "Please review the following items before any Seurat conversion:\n\n",
  "1. Does n_obs match the expected ~460,337 cells?\n",
  "2. Does n_vars look like a full transcriptome gene set or a reduced feature set?\n",
  "3. Is /raw present?\n",
  "4. Which /layers are present?\n",
  "5. Does X look count-like, normalized, or scaled/residual-like?\n",
  "6. Are gene IDs HGNC symbols or Ensembl IDs?\n",
  "7. Does h5ad.obs contain the same biological metadata as scPLM.metadata.txt?\n",
  "8. Which field links external metadata to H5AD obs_names?\n",
  "9. Does Supplementary Table 1 provide PT/HM pairing cleanly?\n",
  "10. Do NOT choose the Spatial EcoTyper expression input until these are resolved.\n",
  sep = ""
)

# -----------------------------------------------------------------------------
# 14. Session information and outputs
# -----------------------------------------------------------------------------
section("10. OUTPUT FILES")
cat(
  "Main audit report:\n  ", report_file, "\n\n",
  "HDF5 hierarchy:\n  ", h5_tree_file, "\n\n",
  "H5AD obs field summary:\n  ", obs_cols_file, "\n\n",
  "H5AD var field summary:\n  ", var_cols_file, "\n\n",
  "External scPLM metadata field summary:\n  ", external_meta_cols_file, "\n\n",
  "Supplementary Table 1 preview:\n  ", supp_preview_file, "\n\n",
  "Session info:\n  ", session_file, "\n",
  sep = ""
)

capture.output(sessionInfo(), file = session_file)
cat("\nM0 structural audit completed at ", timestamp(), "\n", sep = "")
cat("No Seurat object was created and no source file was modified.\n")

sink()
cat("\nDone.\n")
cat("Main report: ", report_file, "\n", sep = "")
cat("Please inspect the report before proceeding to M0.2.\n")
