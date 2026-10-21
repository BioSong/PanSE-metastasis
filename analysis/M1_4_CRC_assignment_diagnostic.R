#!/usr/bin/env Rscript

# =============================================================================
# M1_4_CRC_assignment_diagnostic.R
#
# PURPOSE
# Diagnose WHY CRC cells become final NonSE without rerunning RecoverSE.
#
# Uses the already-saved cell-level output:
#   results/01_panCancer_LM/M1_SE_recovery/CRC/
#       CRC_SE_recovery_celllevel.rds
#
# It decomposes final NonSE into:
#   1) prediction score below threshold
#   2) high-confidence initial state is NOT one of the official
#      SE-specific/conserved lineage x SE states
#   3) initial SE maps to an excluded/non-retained ecotype
#
# It also simulates threshold sensitivity (0, 0.4, 0.5, 0.6, 0.7)
# from the existing InitSE + PredScore + official state list, so no NMF
# prediction needs to be rerun.
#
# OUTPUTS:
#   CRC_reference_SE_specific_states.tsv
#   CRC_reference_state_count_by_lineage.tsv
#   CRC_NonSE_reason_by_lineage.tsv
#   CRC_InitSE_distribution_by_lineage.tsv
#   CRC_threshold_sensitivity.tsv
#   M1_4_CRC_assignment_diagnostic_report.txt
# =============================================================================

project_dir <- "./SE_metastasis"
CANCER <- "CRC"
CURRENT_THRESHOLD <- 0.60
THRESHOLDS <- c(0, 0.4, 0.5, 0.6, 0.7)

if (!requireNamespace("SpatialEcoTyper", quietly = TRUE)) {
  stop("SpatialEcoTyper is required.")
}
if (!requireNamespace("data.table", quietly = TRUE)) {
  stop("data.table is required.")
}

result_dir <- file.path(
  project_dir, "results", "01_panCancer_LM", "M1_SE_recovery", CANCER
)
report_dir <- file.path(project_dir, "reports")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

pred_file <- file.path(result_dir, "CRC_SE_recovery_celllevel.rds")

out_states <- file.path(result_dir, "CRC_reference_SE_specific_states.tsv")
out_state_counts <- file.path(result_dir, "CRC_reference_state_count_by_lineage.tsv")
out_reasons <- file.path(result_dir, "CRC_NonSE_reason_by_lineage.tsv")
out_initse <- file.path(result_dir, "CRC_InitSE_distribution_by_lineage.tsv")
out_threshold <- file.path(result_dir, "CRC_threshold_sensitivity.tsv")
out_report <- file.path(report_dir, "M1_4_CRC_assignment_diagnostic_report.txt")

if (!file.exists(pred_file)) {
  stop("Prediction file not found: ", pred_file)
}

cat("SpatialEcoTyper version: ",
    as.character(utils::packageVersion("SpatialEcoTyper")), "\n", sep = "")

cat("Reading saved CRC RecoverSE output...\n")
pred <- data.table::as.data.table(readRDS(pred_file))

required <- c(
  "CellID", "SpatialEcoTyperCellType", "InitSE", "SE", "PredScore"
)
miss <- setdiff(required, names(pred))
if (length(miss) > 0) {
  stop("Missing columns: ", paste(miss, collapse = ", "))
}

# -------------------------------------------------------------------------
# Official SE-specific/conserved state list bundled with SpatialEcoTyper
# -------------------------------------------------------------------------

state_file <- file.path(
  system.file("extdata", package = "SpatialEcoTyper"),
  "SE_CellStates.rds"
)
if (!file.exists(state_file)) {
  stop("Official SE_CellStates.rds not found in installed package.")
}

states <- readRDS(state_file)
states <- as.character(states)

# Parse state strings of the form SE01_CD4T, etc.
state_dt <- data.table::data.table(StateKey = states)
state_dt[, InitSE := sub("_.*$", "", StateKey)]
state_dt[, CellType := sub("^[^_]+_", "", StateKey)]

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

state_dt[, FinalSE := unname(semap[InitSE])]
data.table::setorder(state_dt, CellType, InitSE)

data.table::fwrite(
  state_dt, out_states, sep = "\t", quote = FALSE, na = "NA"
)

state_counts <- state_dt[
  ,
  .(
    nReferenceSpecificStates = .N,
    ReferenceStates = paste(StateKey, collapse = ";"),
    FinalSEsRepresented = paste(sort(unique(FinalSE)), collapse = ";")
  ),
  by = CellType
]
data.table::setorder(state_counts, CellType)

data.table::fwrite(
  state_counts, out_state_counts, sep = "\t", quote = FALSE, na = "NA"
)

# -------------------------------------------------------------------------
# Reconstruct the exact filtering logic
# -------------------------------------------------------------------------

pred[, StateKey := paste0(InitSE, "_", SpatialEcoTyperCellType)]
pred[, ReferenceSESpecificState := StateKey %in% states]
pred[, InitSE_FinalMap := unname(semap[InitSE])]
pred[is.na(InitSE_FinalMap), InitSE_FinalMap := "NonSE"]

# Diagnostic cause at the current 0.6 threshold.
# Order mirrors the meaningful decision tree:
# score gate -> reference specificity gate -> retained final ecotype.
pred[, AssignmentReason := data.table::fcase(
  PredScore < CURRENT_THRESHOLD,
  "Low_PredScore",
  !ReferenceSESpecificState,
  "HighScore_but_not_reference_SE_specific_state",
  InitSE_FinalMap == "NonSE",
  "HighScore_specific_state_but_initial_SE_excluded",
  default = "Retained_SE1_to_SE9"
)]

reason_summary <- pred[
  ,
  .(nCells = .N),
  by = .(SpatialEcoTyperCellType, AssignmentReason)
]
reason_summary[
  ,
  FractionWithinLineage := nCells / sum(nCells),
  by = SpatialEcoTyperCellType
]
reason_summary[
  ,
  PctWithinLineage := 100 * FractionWithinLineage
]
data.table::setorder(
  reason_summary, SpatialEcoTyperCellType, AssignmentReason
)

data.table::fwrite(
  reason_summary, out_reasons, sep = "\t", quote = FALSE, na = "NA"
)

# Initial SE distribution can reveal whether B/NK preferentially land in
# SE06/SE09 or lineage-SE combinations that were never validated.
initse_summary <- pred[
  ,
  .(nCells = .N),
  by = .(SpatialEcoTyperCellType, InitSE)
]
initse_summary[
  ,
  PctWithinLineage := 100 * nCells / sum(nCells),
  by = SpatialEcoTyperCellType
]
initse_summary[, FinalMap := unname(semap[InitSE])]
initse_summary[, ReferenceStateSpecific :=
                 paste0(InitSE, "_", SpatialEcoTyperCellType) %in% states]

data.table::setorder(initse_summary, SpatialEcoTyperCellType, InitSE)
data.table::fwrite(
  initse_summary, out_initse, sep = "\t", quote = FALSE, na = "NA"
)

# -------------------------------------------------------------------------
# Threshold sensitivity WITHOUT rerunning NMF
# -------------------------------------------------------------------------

simulate_threshold <- function(thr) {
  tmp <- pred[, .(
    SpatialEcoTyperCellType,
    PredScore,
    ReferenceSESpecificState,
    InitSE_FinalMap
  )]

  tmp[, SimFinalSE := data.table::fifelse(
    PredScore >= thr &
      ReferenceSESpecificState &
      InitSE_FinalMap != "NonSE",
    InitSE_FinalMap,
    "NonSE"
  )]

  by_lineage <- tmp[
    ,
    .(
      Threshold = thr,
      nCells = .N,
      nAssignedSE1to9 = sum(SimFinalSE != "NonSE"),
      AssignedPct = 100 * mean(SimFinalSE != "NonSE"),
      NonSEPct = 100 * mean(SimFinalSE == "NonSE"),
      MedianPredScore = stats::median(PredScore, na.rm = TRUE)
    ),
    by = SpatialEcoTyperCellType
  ]

  overall <- tmp[
    ,
    .(
      SpatialEcoTyperCellType = "ALL_ELIGIBLE",
      Threshold = thr,
      nCells = .N,
      nAssignedSE1to9 = sum(SimFinalSE != "NonSE"),
      AssignedPct = 100 * mean(SimFinalSE != "NonSE"),
      NonSEPct = 100 * mean(SimFinalSE == "NonSE"),
      MedianPredScore = stats::median(PredScore, na.rm = TRUE)
    )
  ]

  data.table::rbindlist(list(overall, by_lineage), use.names = TRUE)
}

threshold_dt <- data.table::rbindlist(
  lapply(THRESHOLDS, simulate_threshold),
  use.names = TRUE
)
data.table::setorder(threshold_dt, Threshold, SpatialEcoTyperCellType)

data.table::fwrite(
  threshold_dt, out_threshold, sep = "\t", quote = FALSE, na = "NA"
)

# -------------------------------------------------------------------------
# Global summary
# -------------------------------------------------------------------------

global_reason <- pred[
  ,
  .(nCells = .N),
  by = AssignmentReason
]
global_reason[, Pct := 100 * nCells / sum(nCells)]
data.table::setorder(global_reason, -nCells)

cat("\nGlobal assignment-reason summary:\n")
print(global_reason)

cat("\nReference SE-specific state counts by lineage:\n")
print(state_counts)

cat("\nThreshold sensitivity (overall):\n")
print(threshold_dt[SpatialEcoTyperCellType == "ALL_ELIGIBLE"])

report_lines <- c(
  "M1.4 CRC ASSIGNMENT DIAGNOSTIC",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste0("SpatialEcoTyper version: ",
         as.character(utils::packageVersion("SpatialEcoTyper"))),
  paste0("Cells evaluated: ", nrow(pred)),
  "",
  "GLOBAL ASSIGNMENT REASONS",
  paste(capture.output(print(global_reason)), collapse = "\n"),
  "",
  "REFERENCE SE-SPECIFIC STATE COUNTS BY LINEAGE",
  paste(capture.output(print(state_counts)), collapse = "\n"),
  "",
  "THRESHOLD SENSITIVITY - ALL ELIGIBLE CELLS",
  paste(capture.output(
    print(threshold_dt[SpatialEcoTyperCellType == "ALL_ELIGIBLE"])
  ), collapse = "\n"),
  "",
  "INTERPRETATION GUIDE",
  "Low_PredScore:",
  "  NMF prediction confidence is below the selected threshold.",
  "",
  "HighScore_but_not_reference_SE_specific_state:",
  "  The cell confidently matches an initial SE component, but that",
  "  lineage x initial-SE combination is not in the official",
  "  SE_CellStates.rds list of conserved SE-specific states.",
  "",
  "HighScore_specific_state_but_initial_SE_excluded:",
  "  Rare/unexpected category: state passes specificity but its initial",
  "  ecotype maps to NonSE (e.g. excluded initial ecotype).",
  "",
  "Retained_SE1_to_SE9:",
  "  Cell passes score threshold and maps to an official conserved",
  "  SE-specific lineage x SE state.",
  "",
  "FILES",
  paste0("Reference state list: ", out_states),
  paste0("Reference state counts: ", out_state_counts),
  paste0("NonSE reasons: ", out_reasons),
  paste0("InitSE distribution: ", out_initse),
  paste0("Threshold sensitivity: ", out_threshold)
)

writeLines(report_lines, out_report, useBytes = TRUE)

cat("\nDone.\n")
cat("Report: ", out_report, "\n", sep = "")
cat("Threshold sensitivity: ", out_threshold, "\n", sep = "")
cat("NonSE reason table: ", out_reasons, "\n", sep = "")
