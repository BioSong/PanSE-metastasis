#!/usr/bin/env Rscript

# =============================================================================
# M3_1_freeze_analysis_inputs_and_design_audit_v3.R
#
# PROJECT
#   Pan-cancer spatial ecotype rewiring during metastatic progression
#
# PURPOSE
#   Freeze the M3 analysis inputs and audit the study design before any formal
#   host-organ convergence test is run.
#
#   This script deliberately does NOT:
#     - read the 460k-cell atlas;
#     - rerun Spatial EcoTyper;
#     - recompute M0-M2 results;
#     - calculate PT-PT vs HM-HM distances;
#     - run permutation tests / PERMANOVA;
#     - create any new composite score/index.
#
# ANALYSIS CONTRACT FROZEN HERE
#   1) Primary M3 comparison uses the 8 PT-HM-comparable metastatic-origin
#      cancers: CRC, PDAC, GC, UVM, LUAD, TNBC, PNET, SINET.
#   2) Primary biological unit is the patient; cancer/status centroids are
#      patient-equal means of the frozen patient-level CLR coordinates.
#   3) Main coordinate system is the complete SE1-SE9 CLR space generated in
#      M2 using the already-frozen pseudocount of 0.5.
#   4) Core-6 sensitivity cohort is predefined as CRC, PDAC, GC, UVM, LUAD,
#      TNBC. PNET/SINET remain in the Full-8 analysis but are explicitly marked
#      as singleton-origin sensitivity concerns.
#   5) HCC and ICC are retained as liver ecological reference cancers; healthy
#      liver is restricted to Normal + TissueSite == Liver + DiseaseStatus == NT.
#      These references are NOT included in the symmetric PT-HM convergence
#      test. Their detailed biological interpretation belongs to M5 Liver imprint.
#   6) PDAC04-HM remains in the frozen primary input but is flagged for mandatory
#      exclusion sensitivity because it contains the only low-recovery HM unit
#      identified in Part 1.
#   7) Study/status structure is audited explicitly before M3 inference.
#
# EXPECTED PROJECT ROOT
#   ./SE_metastasis
#
# KEY INPUTS
#   M2.1 patient/sample SE tables
#   M2.4 patient-status QC flags
#   M2.5 paired patient index
#   M0 paired PT-HM index (cross-check only)
#
# OUTPUT ROOT
#   ./SE_metastasis/results/01_panCancer_LM/M3_host_organ_convergence/
#     M3_1_input/
#
# MAIN OUTPUTS
#   M3_1_analysis_manifest.tsv
#   M3_1_contract.tsv
#   M3_1_input_file_manifest.tsv
#   M3_1_patient_full8_CLR.tsv
#   M3_1_patient_core6_CLR.tsv
#   M3_1_cancer_status_centroids.tsv
#   M3_1_cancer_status_counts.tsv
#   M3_1_paired_patient_index.tsv
#   M3_1_patient_status_QC.tsv
#   M3_1_study_status_sample_audit.tsv
#   M3_1_cancer_study_overlap_audit.tsv
#   M3_1_liver_reference_patient_CLR.tsv
#   M3_1_liver_reference_manifest.tsv
#   reports/M3_1_input_freeze_and_design_audit_report.txt
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

M2_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M2_SE_landscape"
)

M21_DIR <- file.path(M2_ROOT, "M2_1_quantification")
M24_DIR <- file.path(M2_ROOT, "M2_4_rewiring")
M25_DIR <- file.path(M2_ROOT, "M2_5_paired")

M3_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M3_host_organ_convergence"
)
OUT_DIR <- file.path(M3_ROOT, "M3_1_input")
REPORT_DIR <- file.path(project_dir, "reports")

for (d in c(M3_ROOT, OUT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

REPORT_FILE <- file.path(
  REPORT_DIR,
  "M3_1_input_freeze_and_design_audit_report.txt"
)

PTHM_COMPARABLE_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

CORE6_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC"
)

LIVER_REFERENCE_CANCERS <- c("HCC", "ICC")
FINAL_SES <- paste0("SE", 1:9)
STATUS_LEVELS <- c("PT", "HM")

EXPECTED_PAIRED_PATIENTS <- c(
  "CRC01", "CRC02", "CRC03",
  "PDAC01", "PDAC02", "PDAC03",
  "GC01", "GC02",
  "UVM04", "UVM05",
  "PNET01", "SINET01"
)

EXPECTED_FULL8_PATIENT_STATUS_UNITS <- 59L
EXPECTED_FULL8_PT_UNITS <- 34L
EXPECTED_FULL8_HM_UNITS <- 25L
EXPECTED_FULL8_PAIRED_PATIENTS <- 12L
EXPECTED_CORE6_PAIRED_PATIENTS <- 10L

LOW_RECOVERY_THRESHOLD <- 20L
PRIMARY_CLR_PSEUDOCOUNT <- 0.5
CLR_SUM_TOL <- 1e-8
FRACTION_SUM_TOL <- 1e-8


# -----------------------------------------------------------------------------
# 1. PACKAGES
# -----------------------------------------------------------------------------

required_pkgs <- c("data.table")
missing_pkgs <- required_pkgs[
  !vapply(
    required_pkgs,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing required package(s): ",
    paste(missing_pkgs, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(data.table)
})


# -----------------------------------------------------------------------------
# 2. HELPERS
# -----------------------------------------------------------------------------

msg <- function(...) {
  cat(paste0(...), "\n")
}

collapse_unique <- function(x, sep = ";") {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  x <- sort(unique(x))
  if (length(x) == 0) return(NA_character_)
  paste(x, collapse = sep)
}

as_logical_safe <- function(x) {
  if (is.logical(x)) return(x)
  z <- tolower(trimws(as.character(x)))
  out <- rep(NA, length(z))
  out[z %in% c("true", "t", "1", "yes", "y")] <- TRUE
  out[z %in% c("false", "f", "0", "no", "n")] <- FALSE
  out
}

write_tsv <- function(x, path) {
  data.table::fwrite(
    x,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
}

stop_missing_cols <- function(x, required, label) {
  miss <- setdiff(required, names(x))
  if (length(miss) > 0) {
    stop(
      label,
      " is missing required columns:\n",
      paste(miss, collapse = "\n")
    )
  }
}

assert_true <- function(condition, message_text) {
  if (!isTRUE(condition)) stop(message_text)
}

resolve_input <- function(preferred_path, search_root, filename) {
  if (file.exists(preferred_path)) {
    return(normalizePath(preferred_path, winslash = "/", mustWork = TRUE))
  }

  if (!dir.exists(search_root)) {
    stop(
      "Preferred input not found and search root does not exist:\n",
      preferred_path,
      "\nSearch root: ", search_root
    )
  }

  hits <- list.files(
    search_root,
    recursive = TRUE,
    full.names = TRUE
  )
  hits <- hits[basename(hits) == filename]


  if (length(hits) == 0) {
    stop(
      "Required input not found:\n",
      preferred_path,
      "\nNo unique fallback match for: ", filename
    )
  }

  if (length(hits) > 1) {
    stop(
      "Multiple fallback matches found for ", filename,
      ". Refusing to guess:\n",
      paste(hits, collapse = "\n")
    )
  }

  normalizePath(hits, winslash = "/", mustWork = TRUE)
}

file_manifest_row <- function(label, path, role) {
  fi <- file.info(path)
  data.table(
    InputLabel = label,
    Path = path,
    Role = role,
    FileSizeBytes = as.numeric(fi$size),
    ModifiedTime = format(fi$mtime, "%Y-%m-%d %H:%M:%S %z"),
    MD5 = unname(tools::md5sum(path))
  )
}

clr_to_fraction <- function(x) {
  if (any(!is.finite(x))) return(rep(NA_real_, length(x)))
  z <- exp(x)
  z / sum(z)
}

split_semicolon_values <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(character())
  z <- unlist(strsplit(as.character(x), ";", fixed = TRUE), use.names = FALSE)
  z <- trimws(z)
  sort(unique(z[!is.na(z) & nzchar(z)]))
}


# -----------------------------------------------------------------------------
# 3. RESOLVE INPUT FILES
# -----------------------------------------------------------------------------

msg("Resolving frozen Part 1 inputs ...")

patient_long_file <- resolve_input(
  file.path(M21_DIR, "M2_1_patient_SE_master_long.tsv.gz"),
  M2_ROOT,
  "M2_1_patient_SE_master_long.tsv.gz"
)

patient_clr_matrix_file <- resolve_input(
  file.path(M21_DIR, "M2_1_patient_SE_matrix_CLR.tsv"),
  M2_ROOT,
  "M2_1_patient_SE_matrix_CLR.tsv"
)

sample_long_file <- resolve_input(
  file.path(M21_DIR, "M2_1_sample_SE_master_long.tsv.gz"),
  M2_ROOT,
  "M2_1_sample_SE_master_long.tsv.gz"
)

patient_qc_file <- resolve_input(
  file.path(M24_DIR, "M2_4_patient_status_QC_flags.tsv"),
  M2_ROOT,
  "M2_4_patient_status_QC_flags.tsv"
)

paired_m25_file <- resolve_input(
  file.path(M25_DIR, "M2_5_paired_patient_index.tsv"),
  M2_ROOT,
  "M2_5_paired_patient_index.tsv"
)

paired_m0_file <- resolve_input(
  file.path(
    project_dir,
    "metadata", "harmonized", "01_panCancer_LM",
    "paired_PT_HM_index.tsv"
  ),
  file.path(project_dir, "metadata"),
  "paired_PT_HM_index.tsv"
)

input_manifest <- rbindlist(list(
  file_manifest_row(
    "M2_patient_SE_long",
    patient_long_file,
    "Primary source of frozen patient-status SE1-SE9 CLR coordinates"
  ),
  file_manifest_row(
    "M2_patient_CLR_wide",
    patient_clr_matrix_file,
    "Independent frozen wide-table cross-check of patient CLR coordinates"
  ),
  file_manifest_row(
    "M2_sample_SE_long",
    sample_long_file,
    "Sample-level provenance and study/status design audit only"
  ),
  file_manifest_row(
    "M2_patient_status_QC",
    patient_qc_file,
    "Low-recovery sensitivity flags inherited from M2.4"
  ),
  file_manifest_row(
    "M2_paired_index",
    paired_m25_file,
    "Frozen paired PT-HM patient index from M2.5"
  ),
  file_manifest_row(
    "M0_paired_index",
    paired_m0_file,
    "Independent M0 paired-patient cross-check"
  )
), use.names = TRUE)

write_tsv(
  input_manifest,
  file.path(OUT_DIR, "M3_1_input_file_manifest.tsv")
)


# -----------------------------------------------------------------------------
# 4. READ INPUTS
# -----------------------------------------------------------------------------

msg("Reading frozen patient/sample-level tables ...")

patient_se <- fread(
  patient_long_file,
  na.strings = c("NA", "")
)

patient_clr_existing <- fread(
  patient_clr_matrix_file,
  na.strings = c("NA", "")
)

sample_se <- fread(
  sample_long_file,
  na.strings = c("NA", "")
)

patient_qc <- fread(
  patient_qc_file,
  na.strings = c("NA", "")
)

paired_m25 <- fread(
  paired_m25_file,
  na.strings = c("NA", "")
)

paired_m0 <- fread(
  paired_m0_file,
  na.strings = c("NA", "")
)

stop_missing_cols(
  patient_se,
  c(
    "CancerType", "PatientID", "DiseaseStatus", "SE", "CLR",
    "PatientStatusID", "nSamples", "SampleIDs", "Dataset",
    "Study_accession", "TissueSite", "nTotalCells_sum",
    "nEligibleCells_sum", "nRecoveredSE_sum",
    "RecoveryPctAmongEligible_mean", "Fraction_arithmetic",
    "Occupancy_arithmetic", "AitchisonCenterFraction"
  ),
  "M2 patient SE long table"
)

stop_missing_cols(
  sample_se,
  c(
    "CancerType", "PatientID", "SampleID", "DiseaseStatus", "SE",
    "CLR", "Dataset", "Study_accession", "TissueSite",
    "nTotalCells", "nEligibleCells", "nRecoveredSE",
    "RecoveryPctAmongEligible"
  ),
  "M2 sample SE long table"
)

stop_missing_cols(
  patient_qc,
  c(
    "CancerType", "PatientID", "DiseaseStatus",
    "nSamples", "MinSampleRecoveredSE",
    "TotalRecoveredSEAcrossSamples", "AnyLowRecoverySample"
  ),
  "M2 patient-status QC table"
)

stop_missing_cols(
  paired_m25,
  c("CancerType", "PatientID"),
  "M2.5 paired index"
)

stop_missing_cols(
  paired_m0,
  c("CancerType", "PatientID"),
  "M0 paired index"
)

patient_qc[, AnyLowRecoverySample := as_logical_safe(AnyLowRecoverySample)]


# -----------------------------------------------------------------------------
# 5. BASIC INTEGRITY CHECKS ON FROZEN PATIENT CLR DATA
# -----------------------------------------------------------------------------

msg("Auditing frozen patient-status CLR structure ...")

if (anyDuplicated(patient_se[, .(CancerType, PatientID, DiseaseStatus, SE)])) {
  stop("Duplicated CancerType/PatientID/DiseaseStatus/SE rows in patient SE table.")
}

if (!all(patient_se$SE %in% FINAL_SES)) {
  bad <- sort(unique(patient_se$SE[!patient_se$SE %in% FINAL_SES]))
  stop("Unexpected SE labels in patient SE table: ", paste(bad, collapse = ", "))
}

se_coverage_check <- patient_se[
  ,
  .(
    nSE = uniqueN(SE),
    SEs = collapse_unique(SE)
  ),
  by = .(CancerType, PatientID, DiseaseStatus, PatientStatusID)
]

bad_se_coverage <- se_coverage_check[nSE != 9L]
if (nrow(bad_se_coverage) > 0) {
  stop(
    "Some patient-status units do not contain all 9 SE coordinates.\n",
    paste(capture.output(print(bad_se_coverage)), collapse = "\n")
  )
}

nonfinite_clr <- patient_se[!is.finite(CLR)]
if (nrow(nonfinite_clr) > 0) {
  stop("Non-finite CLR values detected in frozen patient SE table.")
}

clr_closure_check <- patient_se[
  ,
  .(
    CLRsum = sum(CLR),
    CenterFractionSum = sum(AitchisonCenterFraction)
  ),
  by = .(CancerType, PatientID, DiseaseStatus, PatientStatusID)
]

if (max(abs(clr_closure_check$CLRsum), na.rm = TRUE) > CLR_SUM_TOL) {
  stop(
    "Patient-level CLR closure check failed. Max |sum(CLR)| = ",
    signif(max(abs(clr_closure_check$CLRsum), na.rm = TRUE), 6)
  )
}

if (
  max(
    abs(clr_closure_check$CenterFractionSum - 1),
    na.rm = TRUE
  ) > FRACTION_SUM_TOL
) {
  stop(
    "Patient-level Aitchison-center fraction closure check failed. Max deviation = ",
    signif(
      max(
        abs(clr_closure_check$CenterFractionSum - 1),
        na.rm = TRUE
      ),
      6
    )
  )
}


# -----------------------------------------------------------------------------
# 6. REBUILD FROZEN WIDE PATIENT CLR TABLE AND CROSS-CHECK M2 OUTPUT
# -----------------------------------------------------------------------------

msg("Rebuilding wide patient CLR table for exact cross-check ...")

patient_meta <- unique(
  patient_se[
    ,
    .(
      CancerType,
      PatientID,
      DiseaseStatus,
      PatientStatusID,
      nSamples,
      SampleIDs,
      Dataset,
      Study_accession,
      TissueSite,
      nTotalCells_sum,
      nEligibleCells_sum,
      nRecoveredSE_sum,
      RecoveryPctAmongEligible_mean
    )
  ]
)

if (anyDuplicated(patient_meta[, .(CancerType, PatientID, DiseaseStatus)])) {
  stop("Patient-status metadata are not unique after collapsing SE rows.")
}

patient_clr_rebuilt <- dcast(
  patient_se,
  CancerType + PatientID + DiseaseStatus + PatientStatusID ~ SE,
  value.var = "CLR"
)

existing_required <- c(
  "CancerType", "PatientID", "DiseaseStatus", "PatientStatusID", FINAL_SES
)
stop_missing_cols(
  patient_clr_existing,
  existing_required,
  "Existing M2 patient CLR matrix"
)

existing_core <- copy(patient_clr_existing[, ..existing_required])
rebuilt_core <- copy(patient_clr_rebuilt[, ..existing_required])

# fread()/dcast() may preserve slightly different column attributes or ordering
# between the frozen wide table and the same data rebuilt from the long table.
# For an input-freeze audit we therefore compare biological keys explicitly,
# align rows by those keys, and then compare the CLR values.  PatientStatusID is
# treated as a redundant identifier and is checked against the canonical ID.
key_cols <- c("CancerType", "PatientID", "DiseaseStatus")

for (nm in c(key_cols, "PatientStatusID")) {
  existing_core[, (nm) := trimws(as.character(get(nm)))]
  rebuilt_core[, (nm) := trimws(as.character(get(nm)))]
}

existing_core[
  ,
  CanonicalPatientStatusID := paste(
    CancerType, PatientID, DiseaseStatus, sep = "::"
  )
]
rebuilt_core[
  ,
  CanonicalPatientStatusID := paste(
    CancerType, PatientID, DiseaseStatus, sep = "::"
  )
]

bad_existing_id <- existing_core[
  PatientStatusID != CanonicalPatientStatusID |
    is.na(PatientStatusID)
]
bad_rebuilt_id <- rebuilt_core[
  PatientStatusID != CanonicalPatientStatusID |
    is.na(PatientStatusID)
]

if (nrow(bad_existing_id) > 0 || nrow(bad_rebuilt_id) > 0) {
  id_diag <- rbindlist(
    list(
      if (nrow(bad_existing_id) > 0) {
        bad_existing_id[
          ,
          .(
            Source = "existing_wide",
            CancerType,
            PatientID,
            DiseaseStatus,
            PatientStatusID,
            CanonicalPatientStatusID
          )
        ]
      },
      if (nrow(bad_rebuilt_id) > 0) {
        bad_rebuilt_id[
          ,
          .(
            Source = "rebuilt_from_long",
            CancerType,
            PatientID,
            DiseaseStatus,
            PatientStatusID,
            CanonicalPatientStatusID
          )
        ]
      }
    ),
    use.names = TRUE,
    fill = TRUE
  )
  write_tsv(
    id_diag,
    file.path(OUT_DIR, "M3_1_CLR_PatientStatusID_mismatch.tsv")
  )
  stop(
    "PatientStatusID does not match the canonical CancerType::PatientID::DiseaseStatus ",
    "identifier. Diagnostic written to M3_1_CLR_PatientStatusID_mismatch.tsv."
  )
}

if (anyDuplicated(existing_core[, ..key_cols])) {
  stop("Existing M2 patient CLR matrix contains duplicated biological keys.")
}
if (anyDuplicated(rebuilt_core[, ..key_cols])) {
  stop("Rebuilt patient CLR matrix contains duplicated biological keys.")
}

existing_keys <- unique(existing_core[, ..key_cols])
rebuilt_keys <- unique(rebuilt_core[, ..key_cols])

key_compare <- merge(
  existing_keys[, PresentExisting := TRUE],
  rebuilt_keys[, PresentRebuilt := TRUE],
  by = key_cols,
  all = TRUE,
  sort = TRUE
)
key_compare[is.na(PresentExisting), PresentExisting := FALSE]
key_compare[is.na(PresentRebuilt), PresentRebuilt := FALSE]

key_mismatch <- key_compare[PresentExisting != PresentRebuilt]
if (nrow(key_mismatch) > 0) {
  write_tsv(
    key_mismatch,
    file.path(OUT_DIR, "M3_1_CLR_key_mismatch.tsv")
  )
  stop(
    "Existing M2 patient CLR matrix and rebuilt long-table matrix contain different ",
    "biological keys. Diagnostic written to M3_1_CLR_key_mismatch.tsv."
  )
}

# Align the two frozen representations by biological key before numeric comparison.
existing_cmp <- existing_core[
  ,
  c(key_cols, FINAL_SES),
  with = FALSE
]
rebuilt_cmp <- rebuilt_core[
  ,
  c(key_cols, FINAL_SES),
  with = FALSE
]

setnames(
  existing_cmp,
  FINAL_SES,
  paste0(FINAL_SES, "_existing")
)
setnames(
  rebuilt_cmp,
  FINAL_SES,
  paste0(FINAL_SES, "_rebuilt")
)

clr_cmp <- merge(
  existing_cmp,
  rebuilt_cmp,
  by = key_cols,
  all = FALSE,
  sort = TRUE
)

clr_diff_mat <- sapply(
  FINAL_SES,
  function(se) {
    abs(
      clr_cmp[[paste0(se, "_existing")]] -
        clr_cmp[[paste0(se, "_rebuilt")]]
    )
  }
)

max_clr_difference <- max(clr_diff_mat, na.rm = TRUE)

if (!is.finite(max_clr_difference) || max_clr_difference > 1e-12) {
  diff_rows <- copy(clr_cmp[, ..key_cols])
  diff_rows[
    ,
    MaxAbsCLRDiff := apply(clr_diff_mat, 1, max, na.rm = TRUE)
  ]
  diff_rows <- diff_rows[
    !is.finite(MaxAbsCLRDiff) | MaxAbsCLRDiff > 1e-12
  ]
  write_tsv(
    diff_rows,
    file.path(OUT_DIR, "M3_1_CLR_value_mismatch.tsv")
  )
  stop(
    "Existing M2 patient CLR matrix disagrees with M2 patient long table after ",
    "key alignment. Max absolute difference = ", signif(max_clr_difference, 6),
    ". Diagnostic written to M3_1_CLR_value_mismatch.tsv."
  )
}

# Use the canonical PatientStatusID downstream.
existing_core[, PatientStatusID := CanonicalPatientStatusID]
rebuilt_core[, PatientStatusID := CanonicalPatientStatusID]
existing_core[, CanonicalPatientStatusID := NULL]
rebuilt_core[, CanonicalPatientStatusID := NULL]

patient_wide <- merge(
  patient_meta,
  patient_clr_rebuilt,
  by = c("CancerType", "PatientID", "DiseaseStatus", "PatientStatusID"),
  all = FALSE,
  sort = FALSE
)


# -----------------------------------------------------------------------------
# 7. DEFINE ANALYSIS ROLES WITHOUT DROPPING REFERENCE CONTEXTS
# -----------------------------------------------------------------------------

msg("Assigning frozen M3 cohort roles ...")

analysis_manifest <- data.table(
  CancerType = c(
    PTHM_COMPARABLE_CANCERS,
    LIVER_REFERENCE_CANCERS,
    "Normal"
  )
)

analysis_manifest[, `:=`(
  IsMalignantCancerType = CancerType != "Normal",
  Include_Full8_PrimaryM3 = CancerType %in% PTHM_COMPARABLE_CANCERS,
  Include_Core6_Sensitivity = CancerType %in% CORE6_CANCERS,
  Include_LiverEcologyReference = CancerType %in% c(LIVER_REFERENCE_CANCERS, "Normal"),
  Include_M3_PrimaryConvergence = CancerType %in% PTHM_COMPARABLE_CANCERS,
  Include_M5_LiverImprint = CancerType %in% c(LIVER_REFERENCE_CANCERS, "Normal")
)]

analysis_manifest[, Role := fcase(
  CancerType %in% CORE6_CANCERS,
  "PT-HM comparable metastatic origin; Full-8 primary + Core-6 sensitivity",
  CancerType %in% c("PNET", "SINET"),
  "PT-HM comparable metastatic origin; Full-8 primary; singleton-origin sensitivity",
  CancerType %in% LIVER_REFERENCE_CANCERS,
  "Primary liver cancer / liver ecological reference; not in symmetric PT-HM convergence test",
  CancerType == "Normal",
  "Multi-tissue normal context; only healthy liver subset is a liver ecological reference",
  default = "Unassigned"
)]

analysis_manifest[, Notes := fcase(
  CancerType == "PNET",
  "One patient; two PT samples were already patient-aggregated in M2",
  CancerType == "SINET",
  "One paired patient; retain for pan-cancer breadth but interpret cancer-level sensitivity carefully",
  CancerType == "HCC",
  "Retain PT/PN as liver ecology reference; detailed liver-imprint analysis deferred to M5",
  CancerType == "ICC",
  "Retain PT/PN as liver ecology reference; detailed liver-imprint analysis deferred to M5",
  CancerType == "Normal",
  "Do not treat all Normal samples as liver; healthy liver requires TissueSite=Liver and DiseaseStatus=NT",
  default = ""
)]

write_tsv(
  analysis_manifest,
  file.path(OUT_DIR, "M3_1_analysis_manifest.tsv")
)

contract <- data.table(
  Setting = c(
    "M3_research_object",
    "Primary_inference_unit",
    "Primary_coordinate_system",
    "SE_dimensions",
    "Frozen_CLR_pseudocount",
    "Primary_PT_HM_comparable_cancers",
    "Core6_sensitivity_cancers",
    "Primary_statuses",
    "Paired_support",
    "Low_recovery_threshold",
    "Mandatory_low_recovery_sensitivity",
    "HCC_ICC_role",
    "Healthy_liver_definition",
    "Formal_convergence_statistics_run_in_M3_1",
    "New_composite_score_or_index_created"
  ),
  Value = c(
    "Cross-cancer similarity/dispersion structure of SE composition from PT to HM",
    "Patient for biological replication; cancer/status centroid for cancer-equal M3 primary structure",
    "Frozen patient-level SE1-SE9 CLR coordinates",
    "SE1-SE9 (complete composition; no PCA truncation)",
    as.character(PRIMARY_CLR_PSEUDOCOUNT),
    paste(PTHM_COMPARABLE_CANCERS, collapse = ","),
    paste(CORE6_CANCERS, collapse = ","),
    "PT,HM",
    "12 true PT-HM paired patients",
    as.character(LOW_RECOVERY_THRESHOLD),
    "Exclude PDAC04-HM in sensitivity analysis, but retain in frozen primary input",
    "Liver ecological references only; excluded from symmetric M3 PT-HM convergence inference",
    "CancerType=Normal & TissueSite=Liver & DiseaseStatus=NT",
    "FALSE",
    "FALSE"
  )
)

write_tsv(
  contract,
  file.path(OUT_DIR, "M3_1_contract.tsv")
)


# -----------------------------------------------------------------------------
# 8. FREEZE FULL-8 AND CORE-6 PATIENT CLR INPUTS
# -----------------------------------------------------------------------------

msg("Freezing Full-8 and Core-6 patient CLR inputs ...")

full8 <- patient_wide[
  CancerType %in% PTHM_COMPARABLE_CANCERS &
    DiseaseStatus %in% STATUS_LEVELS
]

full8 <- merge(
  full8,
  patient_qc,
  by = c("CancerType", "PatientID", "DiseaseStatus"),
  all.x = TRUE,
  sort = FALSE,
  suffixes = c("", "_M24QC")
)

if (any(is.na(full8$AnyLowRecoverySample))) {
  stop("Some Full-8 patient-status units do not have an M2.4 low-recovery QC flag.")
}

full8[, `:=`(
  Include_Full8 = TRUE,
  Include_Core6 = CancerType %in% CORE6_CANCERS,
  SingletonOriginCancer = CancerType %in% c("PNET", "SINET"),
  IsPairedPatient = PatientID %in% EXPECTED_PAIRED_PATIENTS,
  MandatoryExcludeLowRecoverySensitivity = (
    CancerType == "PDAC" & PatientID == "PDAC04" & DiseaseStatus == "HM"
  )
)]

full8[, CancerOrder := match(CancerType, PTHM_COMPARABLE_CANCERS)]
full8[, StatusOrder := match(DiseaseStatus, STATUS_LEVELS)]
setorder(full8, CancerOrder, StatusOrder, PatientID)

n_full8_units <- nrow(full8)
n_full8_pt <- full8[DiseaseStatus == "PT", .N]
n_full8_hm <- full8[DiseaseStatus == "HM", .N]

assert_true(
  n_full8_units == EXPECTED_FULL8_PATIENT_STATUS_UNITS,
  paste0(
    "Expected ", EXPECTED_FULL8_PATIENT_STATUS_UNITS,
    " Full-8 patient-status units, found ", n_full8_units, "."
  )
)

assert_true(
  n_full8_pt == EXPECTED_FULL8_PT_UNITS,
  paste0("Expected ", EXPECTED_FULL8_PT_UNITS, " PT units, found ", n_full8_pt, ".")
)

assert_true(
  n_full8_hm == EXPECTED_FULL8_HM_UNITS,
  paste0("Expected ", EXPECTED_FULL8_HM_UNITS, " HM units, found ", n_full8_hm, ".")
)

write_tsv(
  full8,
  file.path(OUT_DIR, "M3_1_patient_full8_CLR.tsv")
)

core6 <- copy(full8[Include_Core6 == TRUE])
write_tsv(
  core6,
  file.path(OUT_DIR, "M3_1_patient_core6_CLR.tsv")
)


# -----------------------------------------------------------------------------
# 9. FREEZE PAIRED INDEX AND CROSS-CHECK M0 / M2.5 / PATIENT TABLE
# -----------------------------------------------------------------------------

msg("Cross-checking the 12 true paired PT-HM patients ...")

paired_from_full8 <- full8[
  ,
  .(
    HasPT = any(DiseaseStatus == "PT"),
    HasHM = any(DiseaseStatus == "HM"),
    nStatus = uniqueN(DiseaseStatus),
    PT_SampleIDs_M3 = collapse_unique(SampleIDs[DiseaseStatus == "PT"]),
    HM_SampleIDs_M3 = collapse_unique(SampleIDs[DiseaseStatus == "HM"]),
    AnyLowRecoveryInPair = any(AnyLowRecoverySample %in% TRUE)
  ),
  by = .(CancerType, PatientID)
][HasPT & HasHM]

paired_from_full8[, PairOrder := match(PatientID, EXPECTED_PAIRED_PATIENTS)]
setorder(paired_from_full8, PairOrder)

assert_true(
  nrow(paired_from_full8) == EXPECTED_FULL8_PAIRED_PATIENTS,
  paste0(
    "Expected ", EXPECTED_FULL8_PAIRED_PATIENTS,
    " paired patients from frozen Full-8 input, found ", nrow(paired_from_full8), "."
  )
)

assert_true(
  setequal(paired_from_full8$PatientID, EXPECTED_PAIRED_PATIENTS),
  paste0(
    "Frozen Full-8 paired patient IDs do not match the expected 12 patients.\nFound: ",
    paste(sort(paired_from_full8$PatientID), collapse = ", ")
  )
)

assert_true(
  setequal(unique(paired_m25$PatientID), EXPECTED_PAIRED_PATIENTS),
  "M2.5 paired index does not match the expected 12 paired patients."
)

assert_true(
  setequal(unique(paired_m0$PatientID), EXPECTED_PAIRED_PATIENTS),
  "M0 paired index does not match the expected 12 paired patients."
)

paired_m25_key <- unique(paired_m25[, .(CancerType, PatientID)])
paired_m0_key <- unique(paired_m0[, .(CancerType, PatientID)])
paired_m3_key <- unique(paired_from_full8[, .(CancerType, PatientID)])

setorder(paired_m25_key, CancerType, PatientID)
setorder(paired_m0_key, CancerType, PatientID)
setorder(paired_m3_key, CancerType, PatientID)

assert_true(
  identical(paired_m25_key, paired_m3_key),
  "M2.5 paired CancerType/PatientID keys disagree with frozen M3 inputs."
)
assert_true(
  identical(paired_m0_key, paired_m3_key),
  "M0 paired CancerType/PatientID keys disagree with frozen M3 inputs."
)

assert_true(
  paired_from_full8[CancerType %in% CORE6_CANCERS, .N] == EXPECTED_CORE6_PAIRED_PATIENTS,
  paste0(
    "Expected ", EXPECTED_CORE6_PAIRED_PATIENTS,
    " Core-6 paired patients."
  )
)

write_tsv(
  paired_from_full8,
  file.path(OUT_DIR, "M3_1_paired_patient_index.tsv")
)


# -----------------------------------------------------------------------------
# 10. FREEZE CANCER x STATUS COUNTS AND PATIENT-EQUAL CENTROIDS
# -----------------------------------------------------------------------------

msg("Freezing cancer/status counts and patient-equal CLR centroids ...")

cancer_status_counts <- full8[
  ,
  .(
    nPatients = uniqueN(PatientID),
    nPatientStatusUnits = .N,
    nSamples = sum(nSamples),
    nLowRecoveryPatientStatus = sum(AnyLowRecoverySample %in% TRUE),
    nPairedPatients = uniqueN(PatientID[IsPairedPatient]),
    StudyAccessions = collapse_unique(Study_accession),
    Datasets = collapse_unique(Dataset)
  ),
  by = .(CancerType, DiseaseStatus)
]

cancer_status_counts[, `:=`(
  Include_Full8 = TRUE,
  Include_Core6 = CancerType %in% CORE6_CANCERS,
  CancerOrder = match(CancerType, PTHM_COMPARABLE_CANCERS),
  StatusOrder = match(DiseaseStatus, STATUS_LEVELS)
)]
setorder(cancer_status_counts, CancerOrder, StatusOrder)

write_tsv(
  cancer_status_counts,
  file.path(OUT_DIR, "M3_1_cancer_status_counts.tsv")
)

centroid_long <- patient_se[
  CancerType %in% PTHM_COMPARABLE_CANCERS &
    DiseaseStatus %in% STATUS_LEVELS,
  .(
    CLR = mean(CLR),
    nPatients = uniqueN(PatientID)
  ),
  by = .(CancerType, DiseaseStatus, SE)
]

centroid_wide <- dcast(
  centroid_long,
  CancerType + DiseaseStatus + nPatients ~ SE,
  value.var = "CLR"
)

clr_centroid_matrix <- as.matrix(centroid_wide[, ..FINAL_SES])
centroid_clr_sum <- rowSums(clr_centroid_matrix)

if (max(abs(centroid_clr_sum), na.rm = TRUE) > CLR_SUM_TOL) {
  stop("Cancer/status CLR centroid closure check failed.")
}

centroid_frac_matrix <- t(
  apply(
    clr_centroid_matrix,
    1,
    clr_to_fraction
  )
)

colnames(centroid_frac_matrix) <- paste0("Fraction_", FINAL_SES)
centroid_frac_dt <- as.data.table(centroid_frac_matrix)
centroids <- cbind(centroid_wide, centroid_frac_dt)

centroids[, `:=`(
  Include_Full8 = TRUE,
  Include_Core6 = CancerType %in% CORE6_CANCERS,
  CancerOrder = match(CancerType, PTHM_COMPARABLE_CANCERS),
  StatusOrder = match(DiseaseStatus, STATUS_LEVELS)
)]
setorder(centroids, CancerOrder, StatusOrder)

write_tsv(
  centroids,
  file.path(OUT_DIR, "M3_1_cancer_status_centroids.tsv")
)


# -----------------------------------------------------------------------------
# 11. STUDY / STATUS DESIGN AUDIT
# -----------------------------------------------------------------------------

msg("Auditing CancerType x PT/HM x study structure ...")

sample_meta <- unique(
  sample_se[
    ,
    .(
      CancerType,
      PatientID,
      SampleID,
      DiseaseStatus,
      Dataset,
      Study_accession,
      TissueSite,
      nTotalCells,
      nEligibleCells,
      nRecoveredSE,
      RecoveryPctAmongEligible
    )
  ]
)

if (anyDuplicated(sample_meta$SampleID)) {
  dup <- sample_meta[duplicated(SampleID) | duplicated(SampleID, fromLast = TRUE)]
  stop(
    "SampleID is not unique after collapsing M2 sample x SE rows.\n",
    paste(capture.output(print(dup)), collapse = "\n")
  )
}

study_status_sample_audit <- sample_meta[
  CancerType %in% PTHM_COMPARABLE_CANCERS &
    DiseaseStatus %in% STATUS_LEVELS,
  .(
    nSamples = .N,
    nPatients = uniqueN(PatientID),
    SampleIDs = collapse_unique(SampleID),
    PatientIDs = collapse_unique(PatientID),
    TotalRecoveredSE = sum(nRecoveredSE),
    MinRecoveredSE = min(nRecoveredSE),
    MedianRecoveredSE = as.numeric(stats::median(nRecoveredSE))
  ),
  by = .(
    CancerType,
    DiseaseStatus,
    Dataset,
    Study_accession
  )
]

study_status_sample_audit[, `:=`(
  CancerOrder = match(CancerType, PTHM_COMPARABLE_CANCERS),
  StatusOrder = match(DiseaseStatus, STATUS_LEVELS)
)]
setorder(
  study_status_sample_audit,
  CancerOrder,
  StatusOrder,
  Study_accession,
  Dataset
)

write_tsv(
  study_status_sample_audit,
  file.path(OUT_DIR, "M3_1_study_status_sample_audit.tsv")
)

cancer_study_overlap <- rbindlist(lapply(
  PTHM_COMPARABLE_CANCERS,
  function(cancer) {
    z <- sample_meta[
      CancerType == cancer & DiseaseStatus %in% STATUS_LEVELS
    ]

    pt_study <- sort(unique(z[DiseaseStatus == "PT", Study_accession]))
    hm_study <- sort(unique(z[DiseaseStatus == "HM", Study_accession]))
    pt_study <- pt_study[!is.na(pt_study) & nzchar(pt_study)]
    hm_study <- hm_study[!is.na(hm_study) & nzchar(hm_study)]

    shared <- intersect(pt_study, hm_study)

    overlap_class <- if (length(pt_study) == 0 || length(hm_study) == 0) {
      "unresolved_missing_study"
    } else if (length(shared) == 0) {
      "no_PT_HM_study_overlap"
    } else if (
      setequal(pt_study, hm_study)
    ) {
      "complete_PT_HM_study_overlap"
    } else {
      "partial_PT_HM_study_overlap"
    }

    data.table(
      CancerType = cancer,
      PT_StudyAccessions = if (length(pt_study)) paste(pt_study, collapse = ";") else NA_character_,
      HM_StudyAccessions = if (length(hm_study)) paste(hm_study, collapse = ";") else NA_character_,
      Shared_StudyAccessions = if (length(shared)) paste(shared, collapse = ";") else NA_character_,
      nPTStudies = length(pt_study),
      nHMStudies = length(hm_study),
      nSharedStudies = length(shared),
      StudyStatusOverlap = overlap_class,
      PotentialStudyStatusConfounding = overlap_class %in% c(
        "no_PT_HM_study_overlap",
        "unresolved_missing_study"
      )
    )
  }
))

cancer_study_overlap[, CancerOrder := match(CancerType, PTHM_COMPARABLE_CANCERS)]
setorder(cancer_study_overlap, CancerOrder)

write_tsv(
  cancer_study_overlap,
  file.path(OUT_DIR, "M3_1_cancer_study_overlap_audit.tsv")
)


# -----------------------------------------------------------------------------
# 12. FREEZE LOW-RECOVERY QC FLAGS FOR M3 SENSITIVITY
# -----------------------------------------------------------------------------

msg("Freezing patient-status QC flags ...")

m3_patient_qc <- patient_qc[
  CancerType %in% PTHM_COMPARABLE_CANCERS &
    DiseaseStatus %in% STATUS_LEVELS
]

m3_patient_qc[, `:=`(
  Include_Full8 = TRUE,
  Include_Core6 = CancerType %in% CORE6_CANCERS,
  MandatoryExcludeLowRecoverySensitivity = (
    CancerType == "PDAC" & PatientID == "PDAC04" & DiseaseStatus == "HM"
  )
)]

low_recovery_units <- m3_patient_qc[AnyLowRecoverySample %in% TRUE]

assert_true(
  nrow(low_recovery_units) == 1L,
  paste0(
    "Expected exactly one low-recovery Full-8 patient-status unit from Part 1, found ",
    nrow(low_recovery_units), "."
  )
)

assert_true(
  low_recovery_units$CancerType == "PDAC" &&
    low_recovery_units$PatientID == "PDAC04" &&
    low_recovery_units$DiseaseStatus == "HM",
  "The frozen low-recovery unit is not PDAC04-HM as expected from Part 1."
)

write_tsv(
  m3_patient_qc,
  file.path(OUT_DIR, "M3_1_patient_status_QC.tsv")
)


# -----------------------------------------------------------------------------
# 13. FREEZE LIVER ECOLOGY REFERENCE INPUTS WITHOUT USING THEM IN PRIMARY M3
# -----------------------------------------------------------------------------

msg("Freezing HCC/ICC/healthy-liver reference inputs for later liver-imprint work ...")

reference_patient_long <- patient_se[
  (
    CancerType %in% LIVER_REFERENCE_CANCERS &
      DiseaseStatus %in% c("PT", "PN")
  ) |
    (
      CancerType == "Normal" &
      DiseaseStatus == "NT" &
      TissueSite == "Liver"
    )
]

reference_patient_wide <- dcast(
  reference_patient_long,
  CancerType + PatientID + DiseaseStatus + PatientStatusID +
    nSamples + SampleIDs + Dataset + Study_accession + TissueSite +
    nTotalCells_sum + nEligibleCells_sum + nRecoveredSE_sum +
    RecoveryPctAmongEligible_mean ~ SE,
  value.var = "CLR"
)

reference_patient_wide[, ReferenceClass := fcase(
  CancerType == "HCC" & DiseaseStatus == "PT", "HCC_primary",
  CancerType == "HCC" & DiseaseStatus == "PN", "HCC_adjacent_non_tumor",
  CancerType == "ICC" & DiseaseStatus == "PT", "ICC_primary",
  CancerType == "ICC" & DiseaseStatus == "PN", "ICC_adjacent_non_tumor",
  CancerType == "Normal" & TissueSite == "Liver" & DiseaseStatus == "NT", "Healthy_liver",
  default = "Other_reference"
)]

reference_patient_wide[, `:=`(
  Include_M3_PrimaryConvergence = FALSE,
  PlannedRole = "Liver ecological reference; detailed comparison deferred to M5 Liver imprint"
)]

setorder(reference_patient_wide, ReferenceClass, CancerType, PatientID, DiseaseStatus)

write_tsv(
  reference_patient_wide,
  file.path(OUT_DIR, "M3_1_liver_reference_patient_CLR.tsv")
)

reference_manifest <- reference_patient_wide[
  ,
  .(
    nPatients = uniqueN(PatientID),
    nPatientStatusUnits = .N,
    nSamples = sum(nSamples),
    SampleIDs = collapse_unique(SampleIDs),
    StudyAccessions = collapse_unique(Study_accession)
  ),
  by = .(ReferenceClass, CancerType, DiseaseStatus)
]

write_tsv(
  reference_manifest,
  file.path(OUT_DIR, "M3_1_liver_reference_manifest.tsv")
)


# -----------------------------------------------------------------------------
# 14. FINAL INTERNAL CONSISTENCY CHECKS
# -----------------------------------------------------------------------------

msg("Running final M3.1 freeze checks ...")

# Full-8 contains exactly the intended 8 PT-HM-comparable cancer origins.
assert_true(
  setequal(unique(full8$CancerType), PTHM_COMPARABLE_CANCERS),
  "Full-8 frozen input does not contain exactly the 8 intended PT-HM-comparable cancers."
)

# Every Full-8 cancer must have both PT and HM.
status_by_cancer <- full8[
  ,
  .(
    HasPT = any(DiseaseStatus == "PT"),
    HasHM = any(DiseaseStatus == "HM")
  ),
  by = CancerType
]
assert_true(
  all(status_by_cancer$HasPT & status_by_cancer$HasHM),
  "At least one Full-8 cancer is missing PT or HM patient-level data."
)

# Exactly two cancer-status centroids per Full-8 cancer.
centroid_count_check <- centroids[, .N, by = CancerType]
assert_true(
  all(centroid_count_check$N == 2L),
  "Each Full-8 cancer should have exactly one PT centroid and one HM centroid."
)

# PNET/SINET are explicitly singleton-origin cancers.
singleton_check <- full8[
  CancerType %in% c("PNET", "SINET"),
  uniqueN(PatientID),
  by = CancerType
]
assert_true(
  all(singleton_check$V1 == 1L),
  "PNET/SINET are expected to contain one unique patient each in this frozen cohort."
)

# No primary M3 table should contain HCC/ICC/Normal.
assert_true(
  !any(full8$CancerType %in% c("HCC", "ICC", "Normal")),
  "HCC/ICC/Normal leaked into the primary Full-8 M3 input."
)

# Liver references are preserved separately.
assert_true(
  all(c("HCC", "ICC", "Normal") %in% unique(reference_patient_wide$CancerType)),
  "Expected HCC, ICC and healthy-liver Normal references were not all preserved."
)


# -----------------------------------------------------------------------------
# 15. WRITE QC REPORT
# -----------------------------------------------------------------------------

msg("Writing M3.1 QC/design report ...")

full8_patient_n <- uniqueN(full8$PatientID)
core6_patient_n <- uniqueN(core6$PatientID)
full8_pair_n <- nrow(paired_from_full8)
core6_pair_n <- paired_from_full8[CancerType %in% CORE6_CANCERS, .N]

full8_status_counts <- full8[
  ,
  .(nPatientStatusUnits = .N),
  by = DiseaseStatus
]

reference_summary_lines <- capture.output(
  print(
    reference_manifest[
      order(ReferenceClass)
    ]
  )
)

study_overlap_lines <- capture.output(
  print(
    cancer_study_overlap[
      ,
      .(
        CancerType,
        PT_StudyAccessions,
        HM_StudyAccessions,
        Shared_StudyAccessions,
        StudyStatusOverlap,
        PotentialStudyStatusConfounding
      )
    ]
  )
)

cancer_count_lines <- capture.output(
  print(
    cancer_status_counts[
      ,
      .(
        CancerType,
        DiseaseStatus,
        nPatients,
        nSamples,
        nLowRecoveryPatientStatus,
        nPairedPatients
      )
    ]
  )
)

input_manifest_lines <- capture.output(
  print(
    input_manifest[
      ,
      .(
        InputLabel,
        FileSizeBytes,
        ModifiedTime,
        MD5,
        Path
      )
    ]
  )
)

report_lines <- c(
  "M3.1 — Freeze analysis inputs & design audit",
  "Project: Pan-cancer spatial ecotype rewiring during metastatic progression",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
  "",
  "SCOPE",
  "- M0-M2 were treated as frozen.",
  "- No cell-level atlas was read.",
  "- No Spatial EcoTyper recovery was rerun.",
  "- No PT-PT/HM-HM distance test, permutation, PERMANOVA, or other formal M3 inference was performed.",
  "- No new composite score/index was created.",
  "",
  "PRIMARY M3 RESEARCH OBJECT",
  paste(
    "Cross-cancer similarity/dispersion structure of the complete SE1-SE9",
    "composition from primary tumors (PT) to liver metastases (HM)."
  ),
  "",
  "FROZEN COORDINATE",
  "- Patient-level SE1-SE9 CLR coordinates inherited from M2.1.",
  paste0("- Frozen CLR pseudocount: ", PRIMARY_CLR_PSEUDOCOUNT, "."),
  "- Patient remains the biological replication unit.",
  "- Cancer/status centroids are patient-equal means of CLR coordinates.",
  "",
  "PRIMARY PT-HM-COMPARABLE CANCERS (FULL-8)",
  paste(PTHM_COMPARABLE_CANCERS, collapse = ", "),
  paste0("Patients: ", full8_patient_n),
  paste0("Patient-status units: ", n_full8_units),
  paste0("PT patient-status units: ", n_full8_pt),
  paste0("HM patient-status units: ", n_full8_hm),
  paste0("True paired PT-HM patients: ", full8_pair_n),
  "",
  "PREDEFINED CORE-6 SENSITIVITY COHORT",
  paste(CORE6_CANCERS, collapse = ", "),
  paste0("Patients: ", core6_patient_n),
  paste0("Patient-status units: ", nrow(core6)),
  paste0("True paired PT-HM patients: ", core6_pair_n),
  "",
  "SINGLETON-ORIGIN CANCERS",
  "- PNET: retained in Full-8; one patient; cancer-level sensitivity must be interpreted cautiously.",
  "- SINET: retained in Full-8; one patient; cancer-level sensitivity must be interpreted cautiously.",
  "",
  "LOW-RECOVERY SENSITIVITY",
  paste0("- Threshold inherited from M2.4: nRecoveredSE < ", LOW_RECOVERY_THRESHOLD, " cells/sample."),
  paste0(
    "- Frozen Full-8 low-recovery unit: ",
    low_recovery_units$CancerType, "/",
    low_recovery_units$PatientID, "/",
    low_recovery_units$DiseaseStatus,
    "; min sample recovered SE = ", low_recovery_units$MinSampleRecoveredSE,
    "; total recovered SE across samples = ", low_recovery_units$TotalRecoveredSEAcrossSamples, "."
  ),
  "- PDAC04-HM remains in the primary frozen input and must be excluded in a mandatory sensitivity analysis later.",
  "",
  "PAIRED PATIENT CROSS-CHECK",
  paste0("- M0 paired index: ", uniqueN(paired_m0$PatientID), " patients."),
  paste0("- M2.5 paired index: ", uniqueN(paired_m25$PatientID), " patients."),
  paste0("- Re-derived from M3 Full-8 input: ", nrow(paired_from_full8), " patients."),
  "- All three paired indexes match exactly at CancerType + PatientID level.",
  "- None of the 12 paired patients is removed in M3.1.",
  "",
  "PATIENT CLR INTEGRITY",
  paste0("- Maximum |patient CLR sum|: ", signif(max(abs(clr_closure_check$CLRsum)), 6)),
  paste0(
    "- Maximum patient Aitchison-center fraction closure deviation: ",
    signif(max(abs(clr_closure_check$CenterFractionSum - 1)), 6)
  ),
  paste0("- Max absolute difference vs frozen M2 wide CLR matrix: ", signif(max_clr_difference, 6)),
  "- All frozen Full-8 patient-status units contain all 9 SE coordinates.",
  "",
  "CANCER x STATUS COUNTS",
  cancer_count_lines,
  "",
  "STUDY / STATUS AUDIT",
  study_overlap_lines,
  "",
  "Interpretation note:",
  "- This table is an audit only. Potential study/status confounding is not corrected in M3.1.",
  "- Later M3 inference must preserve cancer-equal interpretation and report study-related sensitivity where feasible.",
  "",
  "LIVER ECOLOGY REFERENCES PRESERVED BUT EXCLUDED FROM PRIMARY M3 CONVERGENCE",
  reference_summary_lines,
  "",
  "Reference-role note:",
  "- HCC/ICC PT and PN are retained as liver ecological reference contexts.",
  "- Healthy liver is restricted to CancerType=Normal, TissueSite=Liver, DiseaseStatus=NT.",
  "- Detailed comparison of HM structure with HCC/ICC/healthy or adjacent liver is deferred to M5 Liver imprint.",
  "",
  "INPUT FILE FREEZE (MD5)",
  input_manifest_lines,
  "",
  "KEY OUTPUTS",
  file.path(OUT_DIR, "M3_1_analysis_manifest.tsv"),
  file.path(OUT_DIR, "M3_1_contract.tsv"),
  file.path(OUT_DIR, "M3_1_input_file_manifest.tsv"),
  file.path(OUT_DIR, "M3_1_patient_full8_CLR.tsv"),
  file.path(OUT_DIR, "M3_1_patient_core6_CLR.tsv"),
  file.path(OUT_DIR, "M3_1_cancer_status_centroids.tsv"),
  file.path(OUT_DIR, "M3_1_cancer_status_counts.tsv"),
  file.path(OUT_DIR, "M3_1_paired_patient_index.tsv"),
  file.path(OUT_DIR, "M3_1_patient_status_QC.tsv"),
  file.path(OUT_DIR, "M3_1_study_status_sample_audit.tsv"),
  file.path(OUT_DIR, "M3_1_cancer_study_overlap_audit.tsv"),
  file.path(OUT_DIR, "M3_1_liver_reference_patient_CLR.tsv"),
  file.path(OUT_DIR, "M3_1_liver_reference_manifest.tsv"),
  "",
  "NEXT STEP",
  paste(
    "M3.2 should use these frozen inputs to describe and test whether",
    "different PT-HM-comparable cancer types become more similar in SE composition after liver metastasis."
  ),
  "Do not reinterpret M2 Shannon diversity contraction as evidence of cross-cancer convergence."
)

writeLines(report_lines, REPORT_FILE, useBytes = TRUE)


# -----------------------------------------------------------------------------
# 16. SESSION INFO
# -----------------------------------------------------------------------------

capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "M3_1_sessionInfo.txt")
)

msg("M3.1 input freeze completed successfully.")
msg("Output directory: ", OUT_DIR)
msg("Report: ", REPORT_FILE)
