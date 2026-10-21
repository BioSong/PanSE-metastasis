#!/usr/bin/env Rscript

# ==============================================================================
# VERSION: 2026-09-03-v3
# M6.8 preparation — exact CLiM MP extraction/QC
#
# CRITICAL FIX FROM v2
#   v2 searched MP names by substring and, when several datasets contained the
#   same MP name (CLiM / CRC / CLuM), selected the column with the most gene-like
#   entries. That caused several WRONG source columns to be chosen.
#
#   v3 explicitly targets the Cancer Cell liver-metastasis program prefix:
#
#       CLiM_<MP>
#
#   Example:
#       iCAF        -> CLiM_iCAF
#       TU_CEACAM5  -> CLiM_TU_CEACAM5
#       Endo        -> CLiM_Endo
#
#   No CRC_* or CLuM_* column is allowed in the final extraction.
#
# PURPOSE / BOUNDARY
#   - SE remains the research object.
#   - MPs are supporting biological annotations only.
#   - NO MP Micro-vs-Macro differential analysis.
#   - NO MP-vs-SE correlation analysis.
#   - NO new MP/gene set construction.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

options(stringsAsFactors = FALSE, width = 240)

cat("Running M6_8 MP extraction QC VERSION 2026-09-03-v3\n")

BASE <- "./SE_metastasis"

SOURCE_DIR <- file.path(
  BASE, "data", "source", "02_MicroMacro", "GSE294385"
)

STD_ROOT <- file.path(
  BASE, "data", "standardized", "02_MicroMacro",
  "GSE294385_CRC_MicroMacro_Visium"
)

MMC3_FILE <- file.path(SOURCE_DIR, "mmc3.xlsx")

HIERARCHY_FILE <- file.path(
  STD_ROOT, "metadata",
  "M6_2_sample_hierarchy.tsv"
)

EXPR_DIR <- file.path(STD_ROOT, "expression")

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_8_MP_extraction_QC"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(MMC3_FILE)) stop("Missing input: ", MMC3_FILE)
if (!file.exists(HIERARCHY_FILE)) stop("Missing input: ", HIERARCHY_FILE)
if (!dir.exists(EXPR_DIR)) stop("Missing expression directory: ", EXPR_DIR)

if (!requireNamespace("SpatialEcoTyper", quietly = TRUE)) {
  stop("SpatialEcoTyper package is required.")
}

CLIM_MPS <- c(
  "iCAF",
  "TU_CEACAM5",
  "Hepatocyte",
  "Mac_CD68",
  "T_B",
  "myCAF",
  "Endo",
  "EP_KRT7",
  "Mac_CLEC4G",
  "Inflammatory",
  "TU_Cycling",
  "TU_SLC2A1",
  "Neutrophil",
  "SMC"
)

EXPECTED_TOP_GENES <- 50L

clean_chr <- function(x) {
  x <- as.character(x)
  x <- gsub("[\r\n\t]+", " ", x)
  x <- trimws(x)
  x[is.na(x) | x == "" | toupper(x) == "NA"] <- NA_character_
  x
}

looks_gene_symbol <- function(x) {
  x <- clean_chr(x)
  !is.na(x) &
    grepl("^[A-Za-z0-9][A-Za-z0-9.-]{1,30}$", x) &
    !grepl("^[0-9.]+$", x)
}

safe_pct <- function(n, d) {
  ifelse(is.finite(d) & d > 0, n / d, NA_real_)
}

# ------------------------------------------------------------------------------
# 1. Read Table S2 / Tab 2
# ------------------------------------------------------------------------------

tab2_raw <- suppressMessages(
  read_excel(
    MMC3_FILE,
    sheet = "Tab 2",
    col_names = FALSE,
    .name_repair = "minimal"
  )
)

tab2 <- as.data.frame(
  lapply(tab2_raw, clean_chr),
  stringsAsFactors = FALSE
)

tab2_mat <- as.matrix(tab2)
tab2_mat[is.na(tab2_mat)] <- ""

# ------------------------------------------------------------------------------
# 2. Extract ONLY exact CLiM_* columns
# ------------------------------------------------------------------------------

mp_extract_rows <- list()
header_audit_rows <- list()

for (mp in CLIM_MPS) {

  target <- paste0("CLiM_", mp)

  exact_flag <- tolower(tab2_mat) == tolower(target)
  exact_hits <- which(exact_flag, arr.ind = TRUE)

  # Diagnostic list of all cells containing the MP name, so that the report
  # explicitly shows competing CRC/CLuM labels when present.
  all_flag <- matrix(
    grepl(
      mp,
      as.vector(tab2_mat),
      fixed = TRUE,
      ignore.case = TRUE
    ),
    nrow = nrow(tab2_mat),
    ncol = ncol(tab2_mat)
  )

  all_hits <- which(all_flag, arr.ind = TRUE)

  all_candidate_text <- character(0)

  if (nrow(all_hits)) {
    all_candidate_text <- unique(
      vapply(
        seq_len(nrow(all_hits)),
        function(k) {
          clean_chr(
            tab2_mat[
              all_hits[k, "row"],
              all_hits[k, "col"]
            ]
          )
        },
        character(1)
      )
    )
  }

  if (!nrow(exact_hits)) {

    # Restricted fallback: still require a CLiM_ prefix and the MP name.
    clim_like <- which(
      matrix(
        grepl(
          paste0("^CLiM_.*", mp, ".*$"),
          as.vector(tab2_mat),
          ignore.case = TRUE
        ),
        nrow = nrow(tab2_mat),
        ncol = ncol(tab2_mat)
      ),
      arr.ind = TRUE
    )

    if (!nrow(clim_like)) {
      stop(
        "Could not locate required CLiM-specific header for ",
        mp,
        ". Target was: ", target,
        ". All MP-name candidates were: ",
        paste(all_candidate_text, collapse = " ; ")
      )
    }

    # Require uniqueness after restricted CLiM-only fallback.
    if (nrow(clim_like) > 1L) {
      stop(
        "Ambiguous CLiM-specific headers for ", mp, ": ",
        paste(
          unique(
            vapply(
              seq_len(nrow(clim_like)),
              function(k) {
                tab2_mat[
                  clim_like[k, "row"],
                  clim_like[k, "col"]
                ]
              },
              character(1)
            )
          ),
          collapse = " ; "
        )
      )
    }

    chosen <- clim_like
    match_mode <- "CLiM-restricted fallback"

  } else {

    if (nrow(exact_hits) > 1L) {
      stop(
        "Multiple exact cells equal ", target,
        "; manual inspection required."
      )
    }

    chosen <- exact_hits
    match_mode <- "Exact CLiM header"
  }

  header_row <- chosen[1, "row"]
  header_col <- chosen[1, "col"]

  header_text <- clean_chr(
    tab2_mat[header_row, header_col]
  )

  if (!grepl("^CLiM_", header_text, ignore.case = TRUE)) {
    stop(
      "Internal guard failed: selected non-CLiM header for ",
      mp, ": ", header_text
    )
  }

  below_rows <- seq.int(
    header_row + 1L,
    min(nrow(tab2), header_row + EXPECTED_TOP_GENES)
  )

  raw_vals <- clean_chr(
    tab2[
      below_rows,
      header_col,
      drop = TRUE
    ]
  )

  genes <- raw_vals[
    looks_gene_symbol(raw_vals)
  ]

  genes <- genes[!duplicated(genes)]

  header_audit_rows[[mp]] <- data.table(
    MP = mp,
    RequiredHeader = target,
    SelectedHeader = header_text,
    MatchMode = match_mode,
    HeaderRow = header_row,
    HeaderCol = header_col,
    nGenesExtracted = length(genes),
    AllCandidateHeaders = paste(
      all_candidate_text,
      collapse = ";"
    )
  )

  if (length(genes) < 20L) {
    warning(
      "Only ", length(genes),
      " gene-like entries extracted for ", mp,
      " from ", header_text
    )
  }

  if (length(genes)) {
    mp_extract_rows[[mp]] <- data.table(
      MP = mp,
      Rank = seq_along(genes),
      Gene = genes
    )
  }
}

header_audit <- rbindlist(
  header_audit_rows,
  use.names = TRUE,
  fill = TRUE
)

mp_genes <- rbindlist(
  mp_extract_rows,
  use.names = TRUE,
  fill = TRUE
)

header_audit[, MPOrder := match(MP, CLIM_MPS)]
setorder(header_audit, MPOrder)
header_audit[, MPOrder := NULL]

mp_genes[, MPOrder := match(MP, CLIM_MPS)]
setorder(mp_genes, MPOrder, Rank)
mp_genes[, MPOrder := NULL]

# Guard: every selected source MUST be CLiM_.
if (any(!grepl("^CLiM_", header_audit$SelectedHeader, ignore.case = TRUE))) {
  stop("Non-CLiM source column detected after extraction.")
}

fwrite(
  mp_genes,
  file.path(
    TABLE_DIR,
    "M6_8_author_CLiM_MP_gene_sets.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 3. Paired liver cohort
# ------------------------------------------------------------------------------

hier <- fread(HIERARCHY_FILE, showProgress = FALSE)

required_hier <- c(
  "SampleID", "PatientID",
  "Organ", "SectionMicroMacroClass"
)

miss <- setdiff(required_hier, names(hier))
if (length(miss)) {
  stop("M6.2 hierarchy missing: ", paste(miss, collapse = ", "))
}

paired <- hier[
  Organ == "Liver" &
    SectionMicroMacroClass == "Micro+Macro"
]

paired_samples <- paired$SampleID

if (length(paired_samples) != 12L) {
  warning(
    "Expected 12 paired liver Micro+Macro sections; found ",
    length(paired_samples)
  )
}

# ------------------------------------------------------------------------------
# 4. Gene coverage
# ------------------------------------------------------------------------------

coverage_rows <- list()

for (sid in paired_samples) {

  f <- file.path(EXPR_DIR, paste0(sid, ".rds"))
  if (!file.exists(f)) stop("Missing expression RDS: ", f)

  mat <- readRDS(f)
  genes_present <- rownames(mat)

  if (is.null(genes_present)) {
    stop("Expression matrix has no rownames: ", sid)
  }

  for (mp in CLIM_MPS) {

    g <- mp_genes[MP == mp, Gene]
    present <- intersect(g, genes_present)

    coverage_rows[[paste(sid, mp, sep = "||")]] <- data.table(
      SampleID = sid,
      PatientID = as.character(
        paired[SampleID == sid, PatientID][1]
      ),
      MP = mp,
      nAuthorGenes = length(g),
      nGenesPresent = length(present),
      CoverageFraction = safe_pct(length(present), length(g)),
      MissingGenes = paste(setdiff(g, genes_present), collapse = ";")
    )
  }

  rm(mat)
  gc()
}

coverage <- rbindlist(
  coverage_rows,
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  coverage,
  file.path(
    TABLE_DIR,
    "M6_8_MP_gene_coverage_by_paired_section.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 5. Overlap with SE recovery model and SE5/SE7 consensus markers
# ------------------------------------------------------------------------------

ext_dir <- system.file(
  "extdata",
  package = "SpatialEcoTyper"
)

recovery_file <- file.path(
  ext_dir, "Bulk_SE_Recovery_W.rds"
)

consensus_file <- file.path(
  ext_dir, "SE_consensus_markers.rds"
)

if (!file.exists(recovery_file)) stop("Missing Bulk_SE_Recovery_W.rds")
if (!file.exists(consensus_file)) stop("Missing SE_consensus_markers.rds")

W <- readRDS(recovery_file)

se_model_genes <- rownames(W)

if (is.null(se_model_genes)) {
  stop("Bulk_SE_Recovery_W.rds has no rownames.")
}

se_model_genes <- se_model_genes[
  !grepl("intercept", se_model_genes, ignore.case = TRUE)
]

consensus <- readRDS(consensus_file)

se5_markers <- unique(clean_chr(consensus$SE5))
se5_markers <- se5_markers[!is.na(se5_markers)]

se7_markers <- unique(clean_chr(consensus$SE7))
se7_markers <- se7_markers[!is.na(se7_markers)]

overlap_summary_rows <- list()
overlap_detail_rows <- list()

for (mp in CLIM_MPS) {

  g <- unique(mp_genes[MP == mp, Gene])

  ov_model <- intersect(g, se_model_genes)
  ov_se5 <- intersect(g, se5_markers)
  ov_se7 <- intersect(g, se7_markers)

  retained_no_model <- setdiff(g, se_model_genes)

  cov_mp <- coverage[MP == mp]

  overlap_summary_rows[[mp]] <- data.table(
    MP = mp,
    nAuthorGenes = length(g),

    MinCoverageFraction_PairedSections =
      min(cov_mp$CoverageFraction, na.rm = TRUE),

    MedianCoverageFraction_PairedSections =
      median(cov_mp$CoverageFraction, na.rm = TRUE),

    nOverlap_SERecoveryModel = length(ov_model),

    FractionOverlap_SERecoveryModel =
      safe_pct(length(ov_model), length(g)),

    nGenesRetained_AfterRemovingSEModel =
      length(retained_no_model),

    FractionRetained_AfterRemovingSEModel =
      safe_pct(length(retained_no_model), length(g)),

    nOverlap_SE5Consensus = length(ov_se5),
    nOverlap_SE7Consensus = length(ov_se7),

    Overlap_SERecoveryModel = paste(ov_model, collapse = ";"),
    Overlap_SE5Consensus = paste(ov_se5, collapse = ";"),
    Overlap_SE7Consensus = paste(ov_se7, collapse = ";")
  )

  for (gene in g) {
    overlap_detail_rows[[paste(mp, gene, sep = "||")]] <- data.table(
      MP = mp,
      Gene = gene,
      In_SERecoveryModel = gene %in% se_model_genes,
      In_SE5Consensus = gene %in% se5_markers,
      In_SE7Consensus = gene %in% se7_markers
    )
  }
}

overlap_summary <- rbindlist(
  overlap_summary_rows,
  use.names = TRUE,
  fill = TRUE
)

overlap_detail <- rbindlist(
  overlap_detail_rows,
  use.names = TRUE,
  fill = TRUE
)

overlap_summary[, MPOrder := match(MP, CLIM_MPS)]
setorder(overlap_summary, MPOrder)
overlap_summary[, MPOrder := NULL]

overlap_detail[, MPOrder := match(MP, CLIM_MPS)]
setorder(overlap_detail, MPOrder, Gene)
overlap_detail[, MPOrder := NULL]

fwrite(
  overlap_summary,
  file.path(
    TABLE_DIR,
    "M6_8_MP_SE_overlap_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  overlap_detail,
  file.path(
    TABLE_DIR,
    "M6_8_MP_SE_overlap_detail.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 6. Report
# ------------------------------------------------------------------------------

coverage_summary <- coverage[
  ,
  .(
    nSections = .N,
    MinCoverage = min(CoverageFraction, na.rm = TRUE),
    MedianCoverage = median(CoverageFraction, na.rm = TRUE),
    MaxCoverage = max(CoverageFraction, na.rm = TRUE)
  ),
  by = MP
]

coverage_summary[, MPOrder := match(MP, CLIM_MPS)]
setorder(coverage_summary, MPOrder)
coverage_summary[, MPOrder := NULL]

report_file <- file.path(
  REPORT_DIR,
  "M6_8_MP_extraction_QC_report.txt"
)

con <- file(report_file, open = "wt")
sink(con)

cat("============================================================\n")
cat("M6.8 preparation — exact CLiM MP extraction/QC\n")
cat("VERSION: 2026-09-03-v3\n")
cat("============================================================\n\n")

cat("[CRITICAL SOURCE GUARD]\n")
cat("Every MP must be extracted from a CLiM_* column.\n")
cat("CRC_* and CLuM_* columns are explicitly excluded.\n\n")

cat("[HEADER / EXTRACTION AUDIT]\n")
print(header_audit, row.names = FALSE)
cat("\n")

cat("[MP GENE COVERAGE IN 12 PAIRED LIVER SECTIONS]\n")
print(coverage_summary, row.names = FALSE)
cat("\n")

cat("[OVERLAP WITH SE RESOURCES]\n")
print(overlap_summary, row.names = FALSE)
cat("\n")

cat("[ANALYTICAL BOUNDARY]\n")
cat("SE remains the research object; MPs are biological anchors only.\n")
cat("No MP Micro-vs-Macro differential analysis and no MP-vs-SE correlation analysis.\n")

sink()
close(con)

cat("M6.8 MP extraction/QC v3 completed.\n")
cat("Report: ", report_file, "\n", sep = "")
