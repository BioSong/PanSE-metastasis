#!/usr/bin/env Rscript

# ==============================================================================
# M6.6 — GSE294385 design audit for the second-layer deepening
#
# PURPOSE
#   Before adding new analyses, audit whether the downloaded GSE294385 data can
#   support a deeper "Primary -> Micro -> Macro" ecological-state analysis and
#   whether author-provided evolutionary annotations (CNV/clone/CytoTRACE etc.)
#   are locally available.
#
# THIS IS A DESIGN AUDIT, NOT A BIOLOGICAL RESULT MODULE.
#
# INPUTS
#   standardized M6.2 sample hierarchy
#   source/mmc2.xlsx
#   source/*.R author scripts
#
# OUTPUTS
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_6_design_audit/
#       tables/M6_6_patient_state_availability.tsv
#       tables/M6_6_local_evolutionary_resource_scan.tsv
#       reports/M6_6_design_audit_report.txt
#
# STORAGE PRINCIPLE
#   Only compact downstream decision files are written.
# ==============================================================================

options(stringsAsFactors = FALSE, width = 220)

BASE <- "./SE_metastasis"

SOURCE_DIR <- file.path(
  BASE, "data", "source", "02_MicroMacro", "GSE294385"
)

STD_ROOT <- file.path(
  BASE, "data", "standardized", "02_MicroMacro",
  "GSE294385_CRC_MicroMacro_Visium"
)

HIERARCHY_FILE <- file.path(
  STD_ROOT, "metadata", "M6_2_sample_hierarchy.tsv"
)

MMC2_FILE <- file.path(SOURCE_DIR, "mmc2.xlsx")

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_6_design_audit"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

OUT_PATIENT <- file.path(
  TABLE_DIR, "M6_6_patient_state_availability.tsv"
)

OUT_SCAN <- file.path(
  TABLE_DIR, "M6_6_local_evolutionary_resource_scan.tsv"
)

OUT_REPORT <- file.path(
  REPORT_DIR, "M6_6_design_audit_report.txt"
)

write_tsv <- function(x, path) {
  utils::write.table(
    x, file = path, sep = "\t", quote = FALSE,
    row.names = FALSE, col.names = TRUE, na = "NA"
  )
}

trim_chr <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  x
}

collapse_unique <- function(x) {
  x <- sort(unique(trim_chr(x)))
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  paste(x, collapse = ";")
}

if (!file.exists(HIERARCHY_FILE)) {
  stop("Missing frozen hierarchy: ", HIERARCHY_FILE)
}

hier <- utils::read.delim(
  HIERARCHY_FILE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_cols <- c(
  "SampleID", "PatientID", "Organ",
  "SectionMicroMacroClass", "Layer3_observed"
)

miss <- setdiff(required_cols, names(hier))
if (length(miss)) {
  stop(
    "M6_2 hierarchy missing columns: ",
    paste(miss, collapse = ", ")
  )
}

hier$SampleID <- trim_chr(hier$SampleID)
hier$PatientID <- trim_chr(hier$PatientID)
hier$Organ <- trim_chr(hier$Organ)
hier$SectionMicroMacroClass <- trim_chr(hier$SectionMicroMacroClass)

# ------------------------------------------------------------------------------
# 1. Patient-level state availability
#
# State definitions:
#   Primary CRC  = Organ == Colon
#   Liver Micro  = liver section with micro tumor
#   Liver Macro  = liver section with macro tumor
#   Lung Micro   = lung section with micro tumor
#   Lung Macro   = lung section with macro tumor
#
# These derive from the frozen pathology hierarchy and do not infer chronology.
# ------------------------------------------------------------------------------

l3 <- ifelse(
  is.na(hier$Layer3_observed),
  "",
  hier$Layer3_observed
)

hier$HasMicroTumor <- grepl(
  "micrometastasis tumor",
  l3,
  ignore.case = TRUE
)

hier$HasMacroTumor <- grepl(
  "macrometastasis tumor",
  l3,
  ignore.case = TRUE
)

patients <- sort(unique(hier$PatientID))
patients <- patients[!is.na(patients)]

patient_rows <- list()

for (pid in patients) {

  z <- hier[hier$PatientID == pid, , drop = FALSE]

  primary_ids <- z$SampleID[z$Organ == "Colon"]

  liver_micro_ids <- z$SampleID[
    z$Organ == "Liver" &
      z$HasMicroTumor
  ]

  liver_macro_ids <- z$SampleID[
    z$Organ == "Liver" &
      z$HasMacroTumor
  ]

  lung_micro_ids <- z$SampleID[
    z$Organ == "Lung" &
      z$HasMicroTumor
  ]

  lung_macro_ids <- z$SampleID[
    z$Organ == "Lung" &
      z$HasMacroTumor
  ]

  patient_rows[[pid]] <- data.frame(
    PatientID = pid,

    nPrimaryCRC = length(primary_ids),
    PrimaryCRC_SampleID = collapse_unique(primary_ids),

    nLiverMicroSections = length(liver_micro_ids),
    LiverMicro_SampleID = collapse_unique(liver_micro_ids),

    nLiverMacroSections = length(liver_macro_ids),
    LiverMacro_SampleID = collapse_unique(liver_macro_ids),

    nLungMicroSections = length(lung_micro_ids),
    LungMicro_SampleID = collapse_unique(lung_micro_ids),

    nLungMacroSections = length(lung_macro_ids),
    LungMacro_SampleID = collapse_unique(lung_macro_ids),

    HasPrimary = length(primary_ids) > 0L,
    HasLiverMicro = length(liver_micro_ids) > 0L,
    HasLiverMacro = length(liver_macro_ids) > 0L,

    HasPrimary_LiverMicro = (
      length(primary_ids) > 0L &&
      length(liver_micro_ids) > 0L
    ),

    HasPrimary_LiverMacro = (
      length(primary_ids) > 0L &&
      length(liver_macro_ids) > 0L
    ),

    HasLiverMicro_LiverMacro = (
      length(liver_micro_ids) > 0L &&
      length(liver_macro_ids) > 0L
    ),

    HasPrimary_LiverMicro_LiverMacro = (
      length(primary_ids) > 0L &&
      length(liver_micro_ids) > 0L &&
      length(liver_macro_ids) > 0L
    ),

    stringsAsFactors = FALSE
  )
}

patient_state <- do.call(rbind, patient_rows)
rownames(patient_state) <- NULL

write_tsv(
  patient_state,
  OUT_PATIENT
)

# ------------------------------------------------------------------------------
# 2. Scan locally available author resources for evolutionary annotations
#
# We do not infer that a resource is absent from the publication; this scan only
# asks whether the downloaded LOCAL files/scripts explicitly contain evidence of
# reusable CNV/clone/CytoTRACE/evolutionary objects or code.
# ------------------------------------------------------------------------------

scan_terms <- c(
  "CNV",
  "infercnv",
  "copykat",
  "clone",
  "clonal",
  "phylo",
  "phylogeny",
  "CytoTRACE",
  "stemness",
  "quiescence",
  "SOX2",
  "SOX9",
  "Ki67",
  "LCM",
  "WGS"
)

r_files <- list.files(
  SOURCE_DIR,
  pattern = "\\.[Rr]$",
  full.names = TRUE,
  recursive = TRUE
)

scan_rows <- list()

if (length(r_files)) {

  for (f in r_files) {

    txt <- tryCatch(
      readLines(
        f,
        warn = FALSE,
        encoding = "UTF-8"
      ),
      error = function(e) character(0)
    )

    if (!length(txt)) next

    for (term in scan_terms) {

      hit_idx <- grep(
        term,
        txt,
        ignore.case = TRUE
      )

      scan_rows[[length(scan_rows) + 1L]] <- data.frame(
        file_name = basename(f),
        search_term = term,
        n_matching_lines = length(hit_idx),
        first_matching_line = if (length(hit_idx)) hit_idx[[1]] else NA_integer_,
        first_match_excerpt = if (length(hit_idx)) {
          substr(
            trimws(txt[hit_idx[[1]]]),
            1L,
            180L
          )
        } else {
          NA_character_
        },
        stringsAsFactors = FALSE
      )
    }
  }
}

resource_scan <- if (length(scan_rows)) {
  do.call(rbind, scan_rows)
} else {
  data.frame(
    file_name = character(),
    search_term = character(),
    n_matching_lines = integer(),
    first_matching_line = integer(),
    first_match_excerpt = character(),
    stringsAsFactors = FALSE
  )
}

write_tsv(
  resource_scan,
  OUT_SCAN
)

# ------------------------------------------------------------------------------
# 3. Optional mmc2 sheet inventory (report only, no extra TSV)
# ------------------------------------------------------------------------------

mmc2_sheets <- character(0)

if (
  file.exists(MMC2_FILE) &&
    requireNamespace("readxl", quietly = TRUE)
) {
  mmc2_sheets <- readxl::excel_sheets(MMC2_FILE)
}

# ------------------------------------------------------------------------------
# 4. Decision summary
# ------------------------------------------------------------------------------

n_patients <- nrow(patient_state)

n_primary <- sum(patient_state$HasPrimary)
n_liver_micro <- sum(patient_state$HasLiverMicro)
n_liver_macro <- sum(patient_state$HasLiverMacro)

n_primary_micro <- sum(
  patient_state$HasPrimary_LiverMicro
)

n_primary_macro <- sum(
  patient_state$HasPrimary_LiverMacro
)

n_micro_macro <- sum(
  patient_state$HasLiverMicro_LiverMacro
)

n_triple <- sum(
  patient_state$HasPrimary_LiverMicro_LiverMacro
)

positive_scan <- resource_scan[
  resource_scan$n_matching_lines > 0L,
  ,
  drop = FALSE
]

positive_terms <- sort(
  unique(
    positive_scan$search_term
  )
)

positive_files <- sort(
  unique(
    positive_scan$file_name
  )
)

# ------------------------------------------------------------------------------
# 5. Report
# ------------------------------------------------------------------------------

con <- file(
  OUT_REPORT,
  open = "wt"
)

sink(con)

cat("============================================================\n")
cat("M6.6 GSE294385 design audit for second-layer deepening\n")
cat("============================================================\n\n")

cat("[PURPOSE]\n")
cat("This is a design audit, not a new biological result module.\n")
cat("It tests whether the downloaded data support a deeper Primary -> Micro -> Macro\n")
cat("ecological-state analysis and whether reusable evolutionary annotations are\n")
cat("locally available in the downloaded author scripts.\n\n")

cat("[PATIENT-LEVEL STATE AVAILABILITY]\n")
cat("Patients represented: ", n_patients, "\n", sep = "")
cat("Patients with Primary CRC Visium: ", n_primary, "\n", sep = "")
cat("Patients with liver micro-bearing section(s): ", n_liver_micro, "\n", sep = "")
cat("Patients with liver macro-bearing section(s): ", n_liver_macro, "\n", sep = "")
cat("Patients with Primary + Liver Micro: ", n_primary_micro, "\n", sep = "")
cat("Patients with Primary + Liver Macro: ", n_primary_macro, "\n", sep = "")
cat("Patients with Liver Micro + Liver Macro: ", n_micro_macro, "\n", sep = "")
cat("Patients with Primary + Liver Micro + Liver Macro: ", n_triple, "\n\n", sep = "")

cat("Patient-level availability table:\n")
print(
  patient_state,
  row.names = FALSE
)
cat("\n")

cat("[LOCAL AUTHOR-RESOURCE SCAN]\n")
cat("R scripts scanned: ", length(r_files), "\n", sep = "")
cat("Search terms with >=1 local script hit: ",
    if (length(positive_terms)) paste(positive_terms, collapse = ", ") else "none",
    "\n", sep = "")
cat("Files with >=1 local script hit: ",
    if (length(positive_files)) paste(positive_files, collapse = ", ") else "none",
    "\n\n", sep = "")

if (nrow(positive_scan)) {
  print(
    positive_scan[
      ,
      c(
        "file_name",
        "search_term",
        "n_matching_lines",
        "first_matching_line",
        "first_match_excerpt"
      ),
      drop = FALSE
    ],
    row.names = FALSE
  )
} else {
  cat("No requested evolutionary terms were found in the local R scripts.\n")
}
cat("\n")

cat("[MMC2]\n")
if (length(mmc2_sheets)) {
  cat("Available sheets: ", paste(mmc2_sheets, collapse = ", "), "\n\n", sep = "")
} else {
  cat("mmc2.xlsx sheet inventory not available in this run.\n\n")
}

cat("[INTERPRETATION BOUNDARY]\n")
cat("- 'Primary -> Micro -> Macro' here refers to availability of cross-sectional states,\n")
cat("  not a directly observed temporal lineage.\n")
cat("- Patient-matched state availability is necessary for paired ecological-state analysis,\n")
cat("  but does not by itself establish clonal ancestry.\n")
cat("- A negative local script scan does NOT mean the publication lacks CNV/clone/CytoTRACE\n")
cat("  analyses; it means reusable local objects/code were not found in the downloaded scripts.\n\n")

cat("[NEXT DECISION]\n")
if (n_triple >= 3L) {
  cat("The downloaded Visium cohort contains a patient-matched Primary + Liver Micro + Liver Macro\n")
  cat("subset large enough to justify a focused three-state ecological analysis.\n")
} else {
  cat("The fully patient-matched Primary + Liver Micro + Liver Macro subset is small.\n")
  cat("A three-state analysis should therefore avoid relying only on fully matched triples and\n")
  cat("may need a mixed paired/partially matched design if pursued.\n")
}

if (nrow(positive_scan)) {
  cat("Local author scripts contain potentially relevant evolutionary terms; inspect these hits\n")
  cat("before deciding whether CNV/clone/CytoTRACE can be integrated directly.\n")
} else {
  cat("No reusable evolutionary resource was detected in the local R scripts; do not assume such\n")
  cat("annotations are locally available without checking other downloaded/public source files.\n")
}

sink()
close(con)

cat("M6.6 design audit completed.\n")
cat("Report: ", OUT_REPORT, "\n", sep = "")
