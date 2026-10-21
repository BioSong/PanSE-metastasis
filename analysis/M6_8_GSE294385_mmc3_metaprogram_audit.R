#!/usr/bin/env Rscript

# ==============================================================================
# M6.8 — GSE294385 Table S2 (mmc3) metaprogram/signature audit
#
# PURPOSE
#   Inspect the downloaded Cancer Cell Table S2 (mmc3.xlsx) and determine:
#     1) which sheets contain author-defined metaprograms / gene signatures;
#     2) whether MP names and gene lists are directly reusable;
#     3) which resources can serve as independent biological anchors for M6.
#
#   This is a resource audit only. It performs NO differential analysis,
#   NO correlation analysis, and NO new gene-set construction.
#
# INPUT
#   ./SE_metastasis/data/source/02_MicroMacro/GSE294385/mmc3*.xlsx
#
# OUTPUT
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_8_biological_anchoring_audit/
#       tables/
#         M6_8_mmc3_sheet_inventory.tsv
#         M6_8_mmc3_keyword_hits.tsv
#         M6_8_mmc3_known_MP_hits.tsv
#         M6_8_mmc3_gene_list_candidate_blocks.tsv
#       reports/
#         M6_8_mmc3_metaprogram_audit_report.txt
#
# NOTE
#   The script intentionally does not "guess" final gene sets. It identifies
#   candidate author-defined resources for a subsequent exact extraction step.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

options(stringsAsFactors = FALSE, width = 240)

BASE <- "./SE_metastasis"

SOURCE_DIR <- file.path(
  BASE, "data", "source", "02_MicroMacro", "GSE294385"
)

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_8_biological_anchoring_audit"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Locate mmc3 / Table S2
# ------------------------------------------------------------------------------

xlsx_files <- list.files(
  SOURCE_DIR,
  pattern = "\\.xlsx$",
  full.names = TRUE,
  ignore.case = TRUE
)

mmc3_candidates <- xlsx_files[
  grepl(
    "mmc3|supplement-2|supplement_2|table[ _-]*s2",
    basename(xlsx_files),
    ignore.case = TRUE
  )
]

if (!length(mmc3_candidates)) {
  stop(
    "Could not locate Table S2/mmc3 xlsx in: ",
    SOURCE_DIR,
    "\nAvailable xlsx files:\n",
    paste(basename(xlsx_files), collapse = "\n")
  )
}

# Prefer exact mmc3.xlsx if present.
exact <- mmc3_candidates[
  tolower(basename(mmc3_candidates)) == "mmc3.xlsx"
]

MMC3_FILE <- if (length(exact)) {
  exact[[1]]
} else {
  mmc3_candidates[[1]]
}

message("Using Table S2 file: ", MMC3_FILE)

# ------------------------------------------------------------------------------
# 2. Definitions
# ------------------------------------------------------------------------------

known_mps <- c(
  "TU_CEACAM5",
  "TU_Cycling",
  "TU_SLC2A1",
  "myCAF",
  "iCAF",
  "SMC",
  "Endo",
  "Mac_CD68",
  "Mac_CLEC4G",
  "T_B"
)

keywords <- c(
  "metaprogram",
  "meta-program",
  "metaprograms",
  "NMF",
  "signature",
  "gene signature",
  "feature gene",
  "top gene",
  "marker",
  "myCAF",
  "iCAF",
  "Mac_CD68",
  "Mac_CLEC4G",
  "T_B",
  "TU_CEACAM5",
  "TU_Cycling",
  "TU_SLC2A1",
  "SMC",
  "Endo",
  "quiescence",
  "stemness",
  "CytoTRACE",
  "exhaustion",
  "immunosuppress",
  "neighborhood",
  "proximity",
  "ligand",
  "receptor"
)

looks_gene_symbol <- function(x) {
  x <- trimws(as.character(x))
  ok <- grepl(
    "^[A-Z0-9][A-Z0-9.-]{1,20}$",
    x
  )
  # Exclude obvious numeric-only values.
  ok & !grepl("^[0-9.]+$", x)
}

row_excerpt <- function(row_values, max_chars = 260) {
  vals <- trimws(as.character(row_values))
  vals <- vals[!is.na(vals) & vals != ""]
  if (!length(vals)) return("")
  out <- paste(vals, collapse = " | ")
  substr(out, 1, max_chars)
}

# ------------------------------------------------------------------------------
# 3. Sheet inventory + scans
# ------------------------------------------------------------------------------

sheets <- excel_sheets(MMC3_FILE)

sheet_rows <- list()
keyword_rows <- list()
mp_rows <- list()
gene_block_rows <- list()

for (sh in sheets) {

  raw <- suppressMessages(
    read_excel(
      MMC3_FILE,
      sheet = sh,
      col_names = FALSE,
      .name_repair = "minimal"
    )
  )

  if (!nrow(raw) || !ncol(raw)) {
    sheet_rows[[sh]] <- data.table(
      Sheet = sh,
      nRows = nrow(raw),
      nCols = ncol(raw),
      nNonEmptyCells = 0L,
      FirstNonEmptyRow = NA_integer_,
      FirstNonEmptyExcerpt = NA_character_
    )
    next
  }

  z <- as.data.frame(
    lapply(
      raw,
      function(v) {
        out <- as.character(v)
        out[is.na(out)] <- ""
        trimws(out)
      }
    ),
    stringsAsFactors = FALSE
  )

  nonempty_mat <- as.matrix(z) != ""
  n_nonempty <- sum(nonempty_mat)

  row_nonempty <- rowSums(nonempty_mat) > 0
  first_row <- if (any(row_nonempty)) which(row_nonempty)[1] else NA_integer_

  sheet_rows[[sh]] <- data.table(
    Sheet = sh,
    nRows = nrow(z),
    nCols = ncol(z),
    nNonEmptyCells = n_nonempty,
    FirstNonEmptyRow = first_row,
    FirstNonEmptyExcerpt = if (is.finite(first_row)) {
      row_excerpt(z[first_row, , drop = TRUE])
    } else {
      NA_character_
    }
  )

  row_text <- apply(
    z,
    1,
    function(v) paste(v[v != ""], collapse = " | ")
  )

  # ---------------------------------------------------------------------------
  # 3a. Generic keyword scan
  # ---------------------------------------------------------------------------

  for (kw in keywords) {

    hits <- grep(
      kw,
      row_text,
      ignore.case = TRUE,
      fixed = FALSE
    )

    if (!length(hits)) next

    for (rr in hits) {
      keyword_rows[[
        paste(sh, kw, rr, sep = "||")
      ]] <- data.table(
        Sheet = sh,
        Keyword = kw,
        Row = rr,
        Excerpt = substr(
          row_text[[rr]],
          1,
          320
        )
      )
    }
  }

  # ---------------------------------------------------------------------------
  # 3b. Exact known-MP scan
  # ---------------------------------------------------------------------------

  for (mp in known_mps) {

    hits <- grep(
      mp,
      row_text,
      ignore.case = TRUE,
      fixed = TRUE
    )

    if (!length(hits)) next

    for (rr in hits) {
      mp_rows[[
        paste(sh, mp, rr, sep = "||")
      ]] <- data.table(
        Sheet = sh,
        MP = mp,
        Row = rr,
        Excerpt = substr(
          row_text[[rr]],
          1,
          360
        )
      )
    }
  }

  # ---------------------------------------------------------------------------
  # 3c. Candidate gene-list blocks
  #
  # We do NOT treat these as final gene sets.
  # A row is flagged when it contains >=3 gene-symbol-like cells.
  # This is only to locate likely author-defined lists for exact extraction.
  # ---------------------------------------------------------------------------

  for (rr in seq_len(nrow(z))) {

    vals <- unlist(
      z[rr, , drop = TRUE],
      use.names = FALSE
    )

    vals <- vals[
      !is.na(vals) &
        vals != ""
    ]

    if (!length(vals)) next

    gene_flags <- looks_gene_symbol(vals)
    n_gene_like <- sum(gene_flags)

    if (n_gene_like < 3L) next

    context_start <- max(1L, rr - 1L)
    context_end <- min(nrow(z), rr + 1L)

    context <- paste(
      vapply(
        context_start:context_end,
        function(r2) {
          paste0(
            "[row ", r2, "] ",
            row_excerpt(
              z[r2, , drop = TRUE],
              max_chars = 240
            )
          )
        },
        character(1)
      ),
      collapse = " || "
    )

    gene_block_rows[[
      paste(sh, rr, sep = "||")
    ]] <- data.table(
      Sheet = sh,
      Row = rr,
      nNonEmptyCells = length(vals),
      nGeneLikeCells = n_gene_like,
      GeneLikePreview = paste(
        head(
          vals[gene_flags],
          20
        ),
        collapse = ";"
      ),
      Context = substr(
        context,
        1,
        720
      )
    )
  }
}

sheet_inventory <- rbindlist(
  sheet_rows,
  use.names = TRUE,
  fill = TRUE
)

keyword_hits <- if (length(keyword_rows)) {
  rbindlist(
    keyword_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table(
    Sheet = character(),
    Keyword = character(),
    Row = integer(),
    Excerpt = character()
  )
}

known_mp_hits <- if (length(mp_rows)) {
  rbindlist(
    mp_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table(
    Sheet = character(),
    MP = character(),
    Row = integer(),
    Excerpt = character()
  )
}

gene_candidates <- if (length(gene_block_rows)) {
  rbindlist(
    gene_block_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table(
    Sheet = character(),
    Row = integer(),
    nNonEmptyCells = integer(),
    nGeneLikeCells = integer(),
    GeneLikePreview = character(),
    Context = character()
  )
}

setorder(
  sheet_inventory,
  Sheet
)

setorder(
  keyword_hits,
  Sheet,
  Row,
  Keyword
)

setorder(
  known_mp_hits,
  Sheet,
  Row,
  MP
)

setorder(
  gene_candidates,
  Sheet,
  Row
)

# ------------------------------------------------------------------------------
# 4. Save compact tables
# ------------------------------------------------------------------------------

fwrite(
  sheet_inventory,
  file.path(
    TABLE_DIR,
    "M6_8_mmc3_sheet_inventory.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  keyword_hits,
  file.path(
    TABLE_DIR,
    "M6_8_mmc3_keyword_hits.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  known_mp_hits,
  file.path(
    TABLE_DIR,
    "M6_8_mmc3_known_MP_hits.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  gene_candidates,
  file.path(
    TABLE_DIR,
    "M6_8_mmc3_gene_list_candidate_blocks.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 5. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "M6_8_mmc3_metaprogram_audit_report.txt"
)

mp_summary <- known_mp_hits[
  ,
  .(
    nRows = .N,
    Sheets = paste(
      sort(unique(Sheet)),
      collapse = ";"
    )
  ),
  by = MP
]

present_mps <- intersect(
  known_mps,
  unique(
    known_mp_hits$MP
  )
)

missing_mps <- setdiff(
  known_mps,
  present_mps
)

con <- file(
  report_file,
  open = "wt"
)

sink(con)

cat("============================================================\n")
cat("M6.8 GSE294385 Table S2 (mmc3) metaprogram/signature audit\n")
cat("============================================================\n\n")

cat("[SOURCE]\n")
cat("File: ", MMC3_FILE, "\n", sep = "")
cat("Sheets: ", paste(sheets, collapse = ", "), "\n\n", sep = "")

cat("[SHEET INVENTORY]\n")
print(
  sheet_inventory,
  row.names = FALSE
)
cat("\n")

cat("[KNOWN CANCER CELL METAPROGRAMS]\n")
cat("Known MP names queried: ",
    paste(known_mps, collapse = ", "),
    "\n", sep = "")
cat("Detected: ",
    if (length(present_mps)) {
      paste(present_mps, collapse = ", ")
    } else {
      "none"
    },
    "\n", sep = "")
cat("Not detected by exact name: ",
    if (length(missing_mps)) {
      paste(missing_mps, collapse = ", ")
    } else {
      "none"
    },
    "\n\n", sep = "")

if (nrow(mp_summary)) {
  print(
    mp_summary,
    row.names = FALSE
  )
}
cat("\n")

cat("[KEYWORD HIT SUMMARY]\n")
if (nrow(keyword_hits)) {
  kw_summary <- keyword_hits[
    ,
    .(
      nRows = uniqueN(Row),
      Sheets = paste(
        sort(unique(Sheet)),
        collapse = ";"
      )
    ),
    by = Keyword
  ]
  setorder(
    kw_summary,
    -nRows,
    Keyword
  )
  print(
    kw_summary,
    row.names = FALSE
  )
} else {
  cat("No keyword hits.\n")
}
cat("\n")

cat("[CANDIDATE AUTHOR-DEFINED GENE-LIST BLOCKS]\n")
cat("Rows containing >=3 gene-symbol-like cells: ",
    nrow(gene_candidates), "\n", sep = "")
if (nrow(gene_candidates)) {
  print(
    head(
      gene_candidates,
      80
    ),
    row.names = FALSE
  )
  if (nrow(gene_candidates) > 80L) {
    cat("... truncated in report; full table saved to TSV.\n")
  }
}
cat("\n")

cat("[INTERPRETATION BOUNDARY]\n")
cat("- This audit does not define final MP gene sets.\n")
cat("- Exact author-defined labels/lists will be extracted only after their table structure\n")
cat("  is verified from the candidate rows/sheets.\n")
cat("- No differential expression, MP-vs-SE correlation, or new state screening is performed.\n")
cat("- If Table S2 provides explicit MP/signature gene sets, they will be treated as independent\n")
cat("  biological anchors for M6 rather than reconstructed from literature or selected ad hoc.\n\n")

cat("[NEXT DECISION]\n")
cat("Use the detected author-defined MP/signature resources to design an SE-centered spatial\n")
cat("architecture analysis, prioritizing cross-compartment program organization and network\n")
cat("rewiring over repeated abundance-difference or correlation analyses.\n")

sink()
close(con)

cat("mmc3 audit completed.\n")
cat("Report: ", report_file, "\n", sep = "")
