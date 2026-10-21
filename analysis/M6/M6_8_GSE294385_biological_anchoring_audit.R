#!/usr/bin/env Rscript

# ==============================================================================
# M6.8 pre-analysis audit — biological anchoring resources for SE5 / SE7
#
# PURPOSE
#   Before targeted biological decomposition, determine exactly what fixed,
#   reusable biological resources are available locally.
#
#   This is NOT a new result module and performs no micro/macro hypothesis test.
#
# QUESTIONS
#   1) What are the official constituent lineages/states of SE5 and SE7?
#   2) Does the installed SpatialEcoTyper package contain consensus-marker
#      resources that can be used without inventing ad hoc gene sets?
#   3) What micro/macro biology/signature resources are actually present in
#      GSE294385 mmc2.xlsx?
#
# OUTPUT
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_8_biological_anchoring_audit/
#       tables/
#         M6_8_SE5_SE7_reference_architecture.tsv
#         M6_8_SpatialEcoTyper_extdata_inventory.tsv
#         M6_8_mmc2_biology_term_scan.tsv
#       reports/
#         M6_8_biological_anchoring_audit_report.txt
#
# STORAGE
#   Compact audit only. No expression matrices or large temporary objects saved.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
})

BASE <- "./SE_metastasis"

SOURCE_DIR <- file.path(
  BASE, "data", "source", "02_MicroMacro", "GSE294385"
)

MMC2_FILE <- file.path(
  SOURCE_DIR, "mmc2.xlsx"
)

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_8_biological_anchoring_audit"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_ARCH <- file.path(
  TABLE_DIR,
  "M6_8_SE5_SE7_reference_architecture.tsv"
)

OUT_EXT <- file.path(
  TABLE_DIR,
  "M6_8_SpatialEcoTyper_extdata_inventory.tsv"
)

OUT_MMC2 <- file.path(
  TABLE_DIR,
  "M6_8_mmc2_biology_term_scan.tsv"
)

OUT_REPORT <- file.path(
  REPORT_DIR,
  "M6_8_biological_anchoring_audit_report.txt"
)

if (!requireNamespace("SpatialEcoTyper", quietly = TRUE)) {
  stop("SpatialEcoTyper is required.")
}

# ------------------------------------------------------------------------------
# 1. Official SpatialEcoTyper reference architecture
# ------------------------------------------------------------------------------

ext_dir <- system.file(
  "extdata",
  package = "SpatialEcoTyper"
)

if (!nzchar(ext_dir) || !dir.exists(ext_dir)) {
  stop("SpatialEcoTyper extdata directory not found.")
}

state_file <- file.path(
  ext_dir,
  "SE_CellStates.rds"
)

if (!file.exists(state_file)) {
  stop("Missing official SE_CellStates.rds: ", state_file)
}

states <- as.character(readRDS(state_file))

state_dt <- data.table(
  StateKey = states
)

state_dt[
  ,
  InitSE := sub(
    "_.*$",
    "",
    StateKey
  )
]

state_dt[
  ,
  CellType := sub(
    "^[^_]+_",
    "",
    StateKey
  )
]

semap <- c(
  SE01 = "SE1",
  SE02 = "SE2",
  SE03 = "SE3",
  SE04 = "SE4",
  SE05 = "SE5",
  SE06 = "NonSE",
  SE07 = "SE6",
  SE08 = "SE7",
  SE09 = "NonSE",
  SE10 = "SE8",
  SE11 = "SE9",
  NonSE = "NonSE"
)

state_dt[
  ,
  FinalSE := unname(
    semap[InitSE]
  )
]

focus_arch <- state_dt[
  FinalSE %in% c("SE5", "SE7")
]

setorder(
  focus_arch,
  FinalSE,
  CellType
)

fwrite(
  focus_arch,
  OUT_ARCH,
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 2. Inventory SpatialEcoTyper extdata
# ------------------------------------------------------------------------------

ext_files <- list.files(
  ext_dir,
  full.names = TRUE,
  recursive = FALSE
)

ext_inv <- data.table(
  FileName = basename(ext_files),
  Extension = tools::file_ext(ext_files),
  SizeBytes = file.info(ext_files)$size
)

ext_inv[
  ,
  RelevantToAnchoring :=
    grepl(
      "state|marker|consensus|merscope|recovery|W",
      FileName,
      ignore.case = TRUE
    )
]

ext_inv[
  ,
  RDS_Class := NA_character_
]

ext_inv[
  ,
  RDS_DimOrLength := NA_character_
]

ext_inv[
  ,
  RDS_NamesPreview := NA_character_
]

for (i in seq_len(nrow(ext_inv))) {

  if (
    tolower(ext_inv$Extension[[i]]) != "rds"
  ) {
    next
  }

  f <- file.path(
    ext_dir,
    ext_inv$FileName[[i]]
  )

  obj <- tryCatch(
    readRDS(f),
    error = function(e) NULL
  )

  if (is.null(obj)) next

  ext_inv$RDS_Class[[i]] <-
    paste(class(obj), collapse = ";")

  if (!is.null(dim(obj))) {
    ext_inv$RDS_DimOrLength[[i]] <-
      paste(dim(obj), collapse = " x ")
  } else {
    ext_inv$RDS_DimOrLength[[i]] <-
      as.character(length(obj))
  }

  nm <- names(obj)

  if (is.null(nm) && !is.null(colnames(obj))) {
    nm <- colnames(obj)
  }

  if (is.null(nm) && !is.null(rownames(obj))) {
    nm <- rownames(obj)
  }

  if (!is.null(nm)) {
    ext_inv$RDS_NamesPreview[[i]] <-
      paste(
        head(nm, 20),
        collapse = ";"
      )
  }

  rm(obj)
}

setorder(
  ext_inv,
  -RelevantToAnchoring,
  FileName
)

fwrite(
  ext_inv,
  OUT_EXT,
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 3. Inspect consensus-marker object in detail if available
# ------------------------------------------------------------------------------

consensus_file <- file.path(
  ext_dir,
  "SE_consensus_markers.rds"
)

consensus_info <- list(
  Exists = file.exists(consensus_file),
  Class = NA_character_,
  DimOrLength = NA_character_,
  NamesPreview = NA_character_,
  Structure = NA_character_
)

if (consensus_info$Exists) {

  consensus_obj <- readRDS(
    consensus_file
  )

  consensus_info$Class <-
    paste(
      class(consensus_obj),
      collapse = ";"
    )

  consensus_info$DimOrLength <-
    if (!is.null(dim(consensus_obj))) {
      paste(
        dim(consensus_obj),
        collapse = " x "
      )
    } else {
      as.character(
        length(consensus_obj)
      )
    }

  nm <- names(consensus_obj)

  if (is.null(nm) &&
      !is.null(colnames(consensus_obj))) {
    nm <- colnames(consensus_obj)
  }

  if (is.null(nm) &&
      !is.null(rownames(consensus_obj))) {
    nm <- rownames(consensus_obj)
  }

  if (!is.null(nm)) {
    consensus_info$NamesPreview <-
      paste(
        head(nm, 40),
        collapse = ";"
      )
  }

  consensus_info$Structure <-
    paste(
      capture.output(
        str(
          consensus_obj,
          max.level = 2,
          give.attr = FALSE
        )
      ),
      collapse = "\n"
    )

  rm(consensus_obj)
}

# ------------------------------------------------------------------------------
# 4. Scan mmc2.xlsx for biology/signature resources
# ------------------------------------------------------------------------------

terms <- c(
  "metaprogram",
  "NMF",
  "myCAF",
  "iCAF",
  "T_B",
  "Mac_CD68",
  "micrometast",
  "macrometast",
  "quiescence",
  "stem",
  "CytoTRACE",
  "exhaust",
  "immunosuppress",
  "PDCD1",
  "TOX",
  "GZMB",
  "COL4A1",
  "FAP",
  "APOE",
  "STAT1",
  "signature",
  "gene"
)

mmc2_scan_list <- list()
sheet_inventory <- character(0)

if (file.exists(MMC2_FILE)) {

  sheets <- excel_sheets(
    MMC2_FILE
  )

  sheet_inventory <- sheets

  for (sh in sheets) {

    z <- suppressMessages(
      read_excel(
        MMC2_FILE,
        sheet = sh,
        col_names = FALSE,
        .name_repair = "minimal"
      )
    )

    if (!nrow(z) || !ncol(z)) next

    zc <- as.data.frame(
      lapply(
        z,
        function(v) {
          ifelse(
            is.na(v),
            "",
            as.character(v)
          )
        }
      ),
      stringsAsFactors = FALSE
    )

    row_text <- apply(
      zc,
      1,
      paste,
      collapse = " | "
    )

    for (term in terms) {

      hit <- grep(
        term,
        row_text,
        ignore.case = TRUE
      )

      mmc2_scan_list[[
        paste(sh, term, sep = "||")
      ]] <- data.table(
        Sheet = sh,
        Term = term,
        nMatchingRows = length(hit),
        FirstMatchingRow = if (length(hit)) {
          hit[[1]]
        } else {
          NA_integer_
        },
        FirstMatchExcerpt = if (length(hit)) {
          substr(
            row_text[hit[[1]]],
            1,
            240
          )
        } else {
          NA_character_
        }
      )
    }
  }
}

mmc2_scan <- if (length(mmc2_scan_list)) {
  rbindlist(
    mmc2_scan_list,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table(
    Sheet = character(),
    Term = character(),
    nMatchingRows = integer(),
    FirstMatchingRow = integer(),
    FirstMatchExcerpt = character()
  )
}

setorder(
  mmc2_scan,
  -nMatchingRows,
  Sheet,
  Term
)

fwrite(
  mmc2_scan,
  OUT_MMC2,
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 5. Report
# ------------------------------------------------------------------------------

positive_mmc2 <- mmc2_scan[
  nMatchingRows > 0
]

relevant_ext <- ext_inv[
  RelevantToAnchoring == TRUE
]

con <- file(
  OUT_REPORT,
  open = "wt"
)

sink(con)

cat("============================================================\n")
cat("M6.8 pre-analysis audit — SE5/SE7 biological anchoring\n")
cat("============================================================\n\n")

cat("[PURPOSE]\n")
cat("This audit fixes the biological resources before any targeted decomposition.\n")
cat("No micro/macro statistical test is performed here.\n\n")

cat("[OFFICIAL SE5 / SE7 REFERENCE ARCHITECTURE]\n")
print(
  focus_arch,
  row.names = FALSE
)
cat("\n")

cat("SE5 lineages: ",
    paste(
      sort(
        unique(
          focus_arch[
            FinalSE == "SE5",
            CellType
          ]
        )
      ),
      collapse = ", "
    ),
    "\n",
    sep = ""
)

cat("SE7 lineages: ",
    paste(
      sort(
        unique(
          focus_arch[
            FinalSE == "SE7",
            CellType
          ]
        )
      ),
      collapse = ", "
    ),
    "\n\n",
    sep = ""
)

cat("[SPATIALECOTYPER EXTDATA — RELEVANT FILES]\n")
print(
  relevant_ext,
  row.names = FALSE
)
cat("\n")

cat("[SE_consensus_markers.rds]\n")
cat("Exists: ", consensus_info$Exists, "\n", sep = "")
cat("Class: ", consensus_info$Class, "\n", sep = "")
cat("Dim/length: ", consensus_info$DimOrLength, "\n", sep = "")
cat("Names preview: ", consensus_info$NamesPreview, "\n\n", sep = "")
cat("Structure:\n")
cat(consensus_info$Structure, "\n\n")

cat("[GSE294385 mmc2.xlsx]\n")
if (length(sheet_inventory)) {
  cat(
    "Sheets: ",
    paste(
      sheet_inventory,
      collapse = ", "
    ),
    "\n\n",
    sep = ""
  )
} else {
  cat("mmc2.xlsx not available.\n\n")
}

if (nrow(positive_mmc2)) {
  cat("Biology/signature term hits:\n")
  print(
    positive_mmc2,
    row.names = FALSE
  )
} else {
  cat("No requested biology/signature terms were found.\n")
}
cat("\n")

cat("[DECISION RULE FOR THE NEXT STEP]\n")
cat("1. If official consensus markers are available in a usable SE-specific form,\n")
cat("   use only SE5/SE7 marker programs for targeted biological anchoring.\n")
cat("2. If mmc2 contains author-provided micro/macro programs/signatures, use them\n")
cat("   as independent biological anchors rather than inventing new gene sets.\n")
cat("3. Do not perform a new 38-state screen.\n")
cat("4. Do not infer single-cell state abundance directly from 55-um Visium spots\n")
cat("   unless the package provides an explicit mixed-spot model for that purpose.\n")
cat("5. The next biological analysis should explain the already-established\n")
cat("   SE5/SE7 ecological remodeling, not re-select new SEs or cell states.\n")

sink()
close(con)

cat("M6.8 biological anchoring audit completed.\n")
cat("Report: ", OUT_REPORT, "\n", sep = "")
