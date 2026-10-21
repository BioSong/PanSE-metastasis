# ==============================================================================
# M7_4B_PDAC_TME_signature_resource_audit_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.4B targeted TME signature-resource audit
#
# PURPOSE
#   Identify the exact author-released Supplementary Table 9 TME signatures
#   before formal SE-centered spatial anchoring.
#
#   This audit is intentionally narrow. It does NOT score the Visium data and
#   does NOT perform a broad TME screen.
#
#   Candidate biological families are pre-specified from prior SE results:
#     SE5: fibroblast / CAF states first; macrophage as a secondary comparator
#     SE7: lymphoid + macrophage / myeloid states
#
#   The audit checks which of these are actually available in the PDAC Nature
#   2025 supplementary resources and extracts the corresponding gene lists.
#
# VERSION: v1.0
# DATE: 2026-09-10
# ==============================================================================

VERSION <- "M7_4B_PDAC_TME_signature_resource_audit_v1.0"
cat("Running ", VERSION, "\n", sep = "")
options(stringsAsFactors = FALSE)

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"
results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"
out_dir <- file.path(
  results_root,
  "M7_4B_TME_signature_resource_audit"
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("Missing required package: data.table")
}
if (!requireNamespace("readxl", quietly = TRUE)) {
  stop(
    "Missing required package: readxl\n",
    "Install once with: conda install -c conda-forge r-readxl"
  )
}

suppressPackageStartupMessages({
  library(data.table)
})

safe_write_tsv <- function(x, path) {
  dt <- copy(as.data.table(x))

  chr_cols <- names(dt)[vapply(dt, is.character, logical(1))]
  for (cc in chr_cols) {
    set(
      dt,
      j = cc,
      value = gsub("[\t\r\n]+", " ", dt[[cc]], perl = TRUE)
    )
  }

  fwrite(
    dt,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
}

normalize_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

candidate_terms <- c(
  "myCAF",
  "iCAF",
  "apCAF",
  "CAF",
  "fibroblast",
  "myofibroblast",
  "T cell",
  "T-cell",
  "B cell",
  "B-cell",
  "plasma",
  "macrophage",
  "TAM",
  "angio",
  "IFN-TAM",
  "inflam-TAM",
  "LA-TAM",
  "reg-TAM",
  "prolif-TAM",
  "RTM-TAM",
  "neutrophil",
  "endothelial",
  "SMC",
  "smooth muscle"
)

# ------------------------------------------------------------------------------
# 1. Find supplementary Excel workbooks
# ------------------------------------------------------------------------------

xlsx_files <- list.files(
  source_root,
  pattern = "\\.xlsx$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(xlsx_files) == 0L) {
  stop(
    "No .xlsx file found under: ",
    source_root
  )
}

xlsx_audit <- data.table(
  Path = xlsx_files,
  Filename = basename(xlsx_files)
)

xlsx_audit[
  ,
  LikelySupplementaryTables := grepl(
    "supp|table|1.?10",
    Filename,
    ignore.case = TRUE
  )
]

safe_write_tsv(
  xlsx_audit,
  file.path(
    out_dir,
    "M7_4B_TME_xlsx_inventory.tsv"
  )
)

# Prefer filenames indicating supplementary tables, but inspect all if needed.
preferred_files <- xlsx_audit[
  LikelySupplementaryTables == TRUE,
  Path
]

if (length(preferred_files) == 0L) {
  preferred_files <- xlsx_files
}

# ------------------------------------------------------------------------------
# 2. Inventory sheets and search candidate terms across all cells
# ------------------------------------------------------------------------------

sheet_inventory_list <- list()
term_hit_list <- list()
preview_list <- list()

sheet_idx <- 1L
hit_idx <- 1L
preview_idx <- 1L

for (wb in preferred_files) {
  sheets <- readxl::excel_sheets(wb)

  for (sh in sheets) {
    dat <- tryCatch(
      {
        readxl::read_excel(
          wb,
          sheet = sh,
          col_names = TRUE,
          .name_repair = "unique"
        )
      },
      error = function(e) {
        NULL
      }
    )

    if (is.null(dat)) {
      sheet_inventory_list[[sheet_idx]] <- data.table(
        Workbook = wb,
        Sheet = sh,
        ReadSuccess = FALSE,
        NRow = NA_integer_,
        NCol = NA_integer_,
        ColumnNames = NA_character_
      )
      sheet_idx <- sheet_idx + 1L
      next
    }

    dt <- as.data.table(dat)

    sheet_inventory_list[[sheet_idx]] <- data.table(
      Workbook = wb,
      Sheet = sh,
      ReadSuccess = TRUE,
      NRow = nrow(dt),
      NCol = ncol(dt),
      ColumnNames = paste(names(dt), collapse = ";")
    )
    sheet_idx <- sheet_idx + 1L

    if (nrow(dt) > 0L && ncol(dt) > 0L) {
      pv <- copy(head(dt, 20L))
      pv[
        ,
        `:=`(
          AuditWorkbook = basename(wb),
          AuditSheet = sh,
          AuditRow = seq_len(.N)
        )
      ]
      setcolorder(
        pv,
        c(
          "AuditWorkbook",
          "AuditSheet",
          "AuditRow",
          setdiff(
            names(pv),
            c("AuditWorkbook", "AuditSheet", "AuditRow")
          )
        )
      )
      preview_list[[preview_idx]] <- pv
      preview_idx <- preview_idx + 1L
    }

    if (nrow(dt) == 0L || ncol(dt) == 0L) {
      next
    }

    for (cc in names(dt)) {
      values <- normalize_text(dt[[cc]])

      for (term in candidate_terms) {
        hit <- grepl(
          term,
          values,
          ignore.case = TRUE,
          fixed = TRUE
        )

        if (any(hit)) {
          rows <- which(hit)

          for (rr in rows) {
            term_hit_list[[hit_idx]] <- data.table(
              Workbook = wb,
              Sheet = sh,
              Row = rr,
              Column = cc,
              Term = term,
              CellValue = values[rr]
            )
            hit_idx <- hit_idx + 1L
          }
        }
      }
    }
  }
}

sheet_inventory <- rbindlist(
  sheet_inventory_list,
  fill = TRUE,
  use.names = TRUE
)

term_hits <- if (length(term_hit_list) > 0L) {
  rbindlist(
    term_hit_list,
    fill = TRUE,
    use.names = TRUE
  )
} else {
  data.table(
    Workbook = character(),
    Sheet = character(),
    Row = integer(),
    Column = character(),
    Term = character(),
    CellValue = character()
  )
}

preview_all <- if (length(preview_list) > 0L) {
  rbindlist(
    preview_list,
    fill = TRUE,
    use.names = TRUE
  )
} else {
  data.table()
}

safe_write_tsv(
  sheet_inventory,
  file.path(
    out_dir,
    "M7_4B_TME_sheet_inventory.tsv"
  )
)

safe_write_tsv(
  term_hits,
  file.path(
    out_dir,
    "M7_4B_TME_candidate_term_hits.tsv"
  )
)

safe_write_tsv(
  preview_all,
  file.path(
    out_dir,
    "M7_4B_TME_sheet_preview.tsv"
  )
)

# ------------------------------------------------------------------------------
# 3. Identify likely Supplementary Table 9 sheet(s)
# ------------------------------------------------------------------------------

sheet_scores <- copy(sheet_inventory[ReadSuccess == TRUE])

sheet_scores[
  ,
  `:=`(
    NameSuggestsTable9 = grepl(
      "(table|sheet|supp).*9|^9$|table.?9|s9",
      Sheet,
      ignore.case = TRUE
    ),
    CandidateHitCount = 0L
  )
]

if (nrow(term_hits) > 0L) {
  hit_count <- term_hits[
    ,
    .N,
    by = .(
      Workbook,
      Sheet
    )
  ]

  sheet_scores <- merge(
    sheet_scores,
    hit_count,
    by = c("Workbook", "Sheet"),
    all.x = TRUE,
    all.y = FALSE
  )

  sheet_scores[
    is.na(N),
    N := 0L
  ]

  sheet_scores[
    ,
    CandidateHitCount := N
  ]

  sheet_scores[
    ,
    N := NULL
  ]
}

sheet_scores[
  ,
  LikelyTable9 := NameSuggestsTable9 |
    CandidateHitCount >= 3L
]

setorder(
  sheet_scores,
  -LikelyTable9,
  -NameSuggestsTable9,
  -CandidateHitCount
)

safe_write_tsv(
  sheet_scores,
  file.path(
    out_dir,
    "M7_4B_TME_Table9_candidate_sheets.tsv"
  )
)

# ------------------------------------------------------------------------------
# 4. If a single likely Table 9 is found, export it in full
# ------------------------------------------------------------------------------

likely <- sheet_scores[
  LikelyTable9 == TRUE
]

full_table9 <- NULL
selected_workbook <- NA_character_
selected_sheet <- NA_character_

if (nrow(likely) >= 1L) {
  selected_workbook <- likely$Workbook[1]
  selected_sheet <- likely$Sheet[1]

  full_table9 <- as.data.table(
    readxl::read_excel(
      selected_workbook,
      sheet = selected_sheet,
      col_names = TRUE,
      .name_repair = "unique"
    )
  )

  safe_write_tsv(
    full_table9,
    file.path(
      out_dir,
      "M7_4B_TME_selected_Table9_full.tsv"
    )
  )
}

# ------------------------------------------------------------------------------
# 5. Report
# ------------------------------------------------------------------------------

report <- c(
  paste0("SCRIPT VERSION: ", VERSION),
  "",
  "M7.4B targeted TME signature-resource audit",
  "============================================",
  "",
  "[RATIONALE]",
  "M7.4B does not prespecify myCAF/TGFB as the only answer.",
  "Candidate TME families are constrained by prior SE biology:",
  "SE5 -> fibroblast/CAF family first; macrophage as secondary comparator.",
  "SE7 -> lymphoid + macrophage/myeloid family.",
  "The exact signatures should come from dataset-native author resources where",
  "possible, rather than from an arbitrary marker list.",
  "",
  "[XLSX INVENTORY]",
  paste(
    capture.output(print(xlsx_audit)),
    collapse = "\n"
  ),
  "",
  "[LIKELY TABLE 9 SHEETS]",
  paste(
    capture.output(print(head(sheet_scores, 20L))),
    collapse = "\n"
  ),
  "",
  "[SELECTED TABLE 9]",
  paste0("Workbook: ", selected_workbook),
  paste0("Sheet: ", selected_sheet),
  "",
  "[CANDIDATE TERM SUMMARY]",
  if (nrow(term_hits) > 0L) {
    paste(
      capture.output(
        print(
          term_hits[
            ,
            .N,
            by = .(Term)
          ][
            order(-N)
          ]
        )
      ),
      collapse = "\n"
    )
  } else {
    "No candidate TME terms found."
  },
  "",
  "[NEXT DECISION]",
  "Use the selected Table 9 gene sets to build a pre-specified, limited TME panel",
  "for spatial anchoring against the frozen M7.3B SE5/SE7 contrasts.",
  "Do not expand to all available TME signatures simply because they exist."
)

writeLines(
  report,
  file.path(
    out_dir,
    "M7_4B_TME_signature_resource_audit_report.txt"
  )
)

cat("\nCompleted: ", VERSION, "\n", sep = "")
cat("Output directory: ", out_dir, "\n", sep = "")
