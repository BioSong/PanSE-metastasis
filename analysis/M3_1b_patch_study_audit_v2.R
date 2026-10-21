# ============================================================
# M3.1b — Patch study provenance audit
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
#
# Purpose
# -------
# Fix the M3.1 study/status audit when Study_accession is empty/NA
# but the actual study provenance is stored in the Dataset column.
#
# This script:
#   1) DOES NOT rerun M0-M2.
#   2) DOES NOT change patient-level CLR inputs or cancer centroids.
#   3) DOES NOT perform any M3 convergence inference.
#   4) Uses Full-8 only for the current audit.
#   5) Uses Study_accession when available; otherwise falls back to Dataset.
#
# Outputs
# -------
# M3_1_study_status_sample_audit_corrected.tsv
# M3_1_cancer_study_overlap_audit_corrected.tsv
# M3_1_study_audit_patch_report.txt
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
})

# ------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------

PROJECT_DIR <- "./SE_metastasis"

M3_INPUT_DIR <- file.path(
  PROJECT_DIR,
  "results/01_panCancer_LM/M3_host_organ_convergence/M3_1_input"
)

INPUT_FILE <- file.path(
  M3_INPUT_DIR,
  "M3_1_study_status_sample_audit.tsv"
)

OUT_SAMPLE <- file.path(
  M3_INPUT_DIR,
  "M3_1_study_status_sample_audit_corrected.tsv"
)

OUT_CANCER <- file.path(
  M3_INPUT_DIR,
  "M3_1_cancer_study_overlap_audit_corrected.tsv"
)

OUT_REPORT <- file.path(
  M3_INPUT_DIR,
  "M3_1_study_audit_patch_report.txt"
)

FULL8 <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

# ------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------

assert_true <- function(x, msg) {
  if (!isTRUE(x)) stop(msg, call. = FALSE)
}

clean_chr <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL", "<NA>")] <- NA_character_
  x
}

collapse_unique <- function(x) {
  x <- clean_chr(x)
  x <- sort(unique(x[!is.na(x)]))
  if (length(x) == 0L) NA_character_ else paste(x, collapse = ";")
}

# ------------------------------------------------------------
# 2. Read existing M3.1 sample-level study audit
# ------------------------------------------------------------

cat("Reading existing M3.1 study/status sample audit ...\n")

assert_true(
  file.exists(INPUT_FILE),
  paste0("Input file not found:\n", INPUT_FILE)
)

dt <- fread(INPUT_FILE)

required_cols <- c("CancerType", "DiseaseStatus")
missing_required <- setdiff(required_cols, names(dt))
assert_true(
  length(missing_required) == 0L,
  paste("Missing required columns:", paste(missing_required, collapse = ", "))
)

assert_true(
  "Dataset" %in% names(dt) || "Study_accession" %in% names(dt),
  "Neither Dataset nor Study_accession is present in the audit table."
)

if (!"Study_accession" %in% names(dt)) {
  dt[, Study_accession := NA_character_]
}
if (!"Dataset" %in% names(dt)) {
  dt[, Dataset := NA_character_]
}

dt[, Study_accession := clean_chr(Study_accession)]
dt[, Dataset := clean_chr(Dataset)]

# ------------------------------------------------------------
# 3. Build corrected study provenance field
# ------------------------------------------------------------

cat("Resolving study provenance using Study_accession -> Dataset fallback ...\n")

dt[, StudySource := fifelse(
  !is.na(Study_accession),
  Study_accession,
  Dataset
)]

dt[, StudySourceField := fifelse(
  !is.na(Study_accession),
  "Study_accession",
  fifelse(!is.na(Dataset), "Dataset", NA_character_)
)]

# Current patch is intentionally restricted to Full-8 PT/HM.
dt_full8 <- dt[
  CancerType %in% FULL8 &
    DiseaseStatus %in% c("PT", "HM")
]

assert_true(
  nrow(dt_full8) > 0L,
  "No Full-8 PT/HM rows were found in the existing M3.1 study audit."
)

assert_true(
  !anyNA(dt_full8$StudySource),
  paste0(
    "Some Full-8 PT/HM rows still have unresolved study provenance ",
    "after Study_accession -> Dataset fallback."
  )
)

# Keep original columns and append corrected provenance columns.
fwrite(dt_full8, OUT_SAMPLE, sep = "\t", quote = FALSE, na = "NA")

# ------------------------------------------------------------
# 4. Cancer-level PT/HM study-overlap audit
# ------------------------------------------------------------

cat("Building corrected Full-8 cancer-level study overlap audit ...\n")

audit <- rbindlist(lapply(FULL8, function(ca) {

  sub <- dt_full8[CancerType == ca]

  pt <- sort(unique(sub[DiseaseStatus == "PT" & !is.na(StudySource), StudySource]))
  hm <- sort(unique(sub[DiseaseStatus == "HM" & !is.na(StudySource), StudySource]))
  shared <- intersect(pt, hm)

  overlap_class <- if (length(pt) == 0L || length(hm) == 0L) {
    "missing_status"
  } else if (length(shared) == 0L) {
    "no_shared_study"
  } else if (setequal(pt, hm)) {
    "complete_overlap"
  } else {
    "partial_overlap"
  }

  data.table(
    CancerType = ca,
    PT_StudySources = if (length(pt)) paste(pt, collapse = ";") else NA_character_,
    HM_StudySources = if (length(hm)) paste(hm, collapse = ";") else NA_character_,
    Shared_StudySources = if (length(shared)) paste(shared, collapse = ";") else NA_character_,
    nPT_Studies = length(pt),
    nHM_Studies = length(hm),
    nShared_Studies = length(shared),
    StudyStatusOverlap = overlap_class,
    PotentialStudyStatusConfounding = overlap_class %in% c(
      "no_shared_study", "missing_status"
    )
  )
}))

fwrite(audit, OUT_CANCER, sep = "\t", quote = FALSE, na = "NA")

# ------------------------------------------------------------
# 5. Text report
# ------------------------------------------------------------

n_from_study <- dt_full8[StudySourceField == "Study_accession", .N]
n_from_dataset <- dt_full8[StudySourceField == "Dataset", .N]

report_lines <- c(
  "M3.1b — Corrected study provenance audit",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
  "",
  "SCOPE",
  "- Full-8 PT/HM only.",
  "- No CLR values, centroids, patient definitions, or M2 results were changed.",
  "- No M3 convergence inference was performed.",
  "",
  "PROVENANCE RESOLUTION",
  paste0("- Rows using Study_accession directly: ", n_from_study),
  paste0("- Rows using Dataset fallback: ", n_from_dataset),
  paste0("- Unresolved Full-8 PT/HM rows: ", dt_full8[is.na(StudySource), .N]),
  "",
  "FULL-8 STUDY / STATUS OVERLAP",
  capture.output(print(audit)),
  "",
  "INTERPRETATION",
  "- complete_overlap: PT and HM use the same set of study sources.",
  "- partial_overlap: PT and HM share at least one study source, but not all.",
  "- no_shared_study: PT and HM are from non-overlapping study sources.",
  "- PotentialStudyStatusConfounding is flagged only for no_shared_study/missing_status.",
  "",
  "OUTPUTS",
  OUT_SAMPLE,
  OUT_CANCER
)

writeLines(report_lines, con = OUT_REPORT, useBytes = TRUE)

cat("\nDone.\n")
cat("Corrected sample audit:\n", OUT_SAMPLE, "\n")
cat("Corrected cancer-level audit:\n", OUT_CANCER, "\n")
cat("Patch report:\n", OUT_REPORT, "\n")
