#!/usr/bin/env Rscript

# ==============================================================================
# VERSION: 2026-09-03-v2
# M6.8C — GSE294385 SE5/SE7 biological synthesis across Primary, Micro, Macro
#
# v2 FIX
#   In v1, patient_profile had already been parsed into Side/MPHeader. Later,
#   merging it with liver_specific_map (which also contained Side/MPHeader)
#   created Side.x/Side.y and MPHeader.x/MPHeader.y. The subsequent data.table
#   grouping by Side therefore failed with:
#       object 'Side' not found
#
#   v2 does not re-merge duplicate annotation columns. Non-homologous liver
#   programs are selected directly from the already-parsed patient_profile.

#
# PURPOSE
#   Synthesize the biological meaning of the two prespecified focal ecotypes
#   (SE5 and SE7) without starting a new MP-centered screen.
#
#   This module aligns:
#     Primary CRC  -> CRC_* metaprograms
#     Liver lesions -> CLiM_* metaprograms
#
#   through the 9 author-supported CRC<->CLiM homologous MP families already
#   established in the M6.8 correspondence audit.
#
#   It then separates:
#     1) homologous/common-family biological context;
#     2) liver-specific/non-homologous program recruitment.
#
# BIOLOGICAL BOUNDARY
#   - SE5 / SE7 remain the research objects.
#   - MP families are biological anchors only.
#   - No new MP discovery or screening.
#   - No per-MP significance testing.
#   - No direct numeric "CRC_MP vs CLiM_MP" differential test, because the
#     site-specific signatures were independently defined.
#   - Cross-state comparisons are structural/descriptive.
#   - Micro is NOT assumed to be a mandatory temporal intermediate of Macro.
#
# INPUTS
#   M6.8B:
#     M6_8B_patient_context_profiles.tsv
#     M6_8B_state_context_summary.tsv
#     M6_8B_micro_macro_profile_rewiring.tsv
#
#   M6.8 correspondence:
#     M6_8_CRC_CLiM_best_matches.tsv
#
# OUTPUT
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_8C_SE_biological_synthesis/
#       tables/
#         M6_8C_homologous_family_map.tsv
#         M6_8C_patient_homologous_profiles.tsv
#         M6_8C_state_homologous_summary.tsv
#         M6_8C_homologous_synthesis_matrix.tsv
#         M6_8C_triple_patient_profile_similarity.tsv
#         M6_8C_triple_patient_profile_similarity_summary.tsv
#         M6_8C_liver_specific_program_summary.tsv
#       objects/
#         M6_8C_synthesis_object.rds
#       reports/
#         M6_8C_SE_biological_synthesis_report.txt
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

options(stringsAsFactors = FALSE, width = 280)

cat("Running M6.8C SE biological synthesis VERSION 2026-09-03-v2\n")

BASE <- "./SE_metastasis"

M68B_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_8B_SE_conditioned_interface_context"
)

PATIENT_PROFILE_FILE <- file.path(
  M68B_DIR, "tables",
  "M6_8B_patient_context_profiles.tsv"
)

STATE_SUMMARY_FILE <- file.path(
  M68B_DIR, "tables",
  "M6_8B_state_context_summary.tsv"
)

REWIRING_FILE <- file.path(
  M68B_DIR, "tables",
  "M6_8B_micro_macro_profile_rewiring.tsv"
)

CORRESP_FILE <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_8_CRC_CLiM_MP_correspondence", "tables",
  "M6_8_CRC_CLiM_best_matches.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_8C_SE_biological_synthesis"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
OBJ_DIR <- file.path(OUT_DIR, "objects")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, OBJ_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

for (f in c(
  PATIENT_PROFILE_FILE,
  STATE_SUMMARY_FILE,
  REWIRING_FILE,
  CORRESP_FILE
)) {
  if (!file.exists(f)) {
    stop("Missing required input: ", f)
  }
}

FOCAL_SES <- c("SE5", "SE7")
STATE_ORDER <- c("Primary", "Micro", "Macro")

# ------------------------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------------------------

as_flag <- function(x) {

  if (is.logical(x)) return(x)

  z <- tolower(trimws(as.character(x)))

  z %in% c(
    "true", "t", "1", "yes", "y"
  )
}

parse_feature <- function(x) {

  sp <- tstrsplit(
    x,
    "::",
    fixed = TRUE
  )

  if (length(sp) != 2L) {
    stop("Unexpected Feature format; expected Side::MPHeader.")
  }

  data.table(
    Side = sp[[1]],
    MPHeader = sp[[2]]
  )
}

sign_label <- function(x) {

  fifelse(
    is.na(x),
    "NA",
    fifelse(
      x > 0,
      "+",
      fifelse(
        x < 0,
        "-",
        "0"
      )
    )
  )
}

safe_spearman <- function(x, y) {

  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) < 3L) {
    return(NA_real_)
  }

  suppressWarnings(
    cor(
      x[ok],
      y[ok],
      method = "spearman"
    )
  )
}

# ------------------------------------------------------------------------------
# 2. Load inputs
# ------------------------------------------------------------------------------

patient_profile <- fread(
  PATIENT_PROFILE_FILE,
  showProgress = FALSE
)

state_summary <- fread(
  STATE_SUMMARY_FILE,
  showProgress = FALSE
)

rewiring <- fread(
  REWIRING_FILE,
  showProgress = FALSE
)

corr <- fread(
  CORRESP_FILE,
  showProgress = FALSE
)

required_patient <- c(
  "PatientID",
  "Organ",
  "SignatureSite",
  "State",
  "SE",
  "Feature",
  "ContextDelta"
)

required_corr <- c(
  "CLiM_MP",
  "Best_CRC_MP",
  "ReciprocalBest",
  "SameAuthorFamily"
)

miss <- setdiff(
  required_patient,
  names(patient_profile)
)

if (length(miss)) {
  stop(
    "M6.8B patient profile missing: ",
    paste(miss, collapse = ", ")
  )
}

miss <- setdiff(
  required_corr,
  names(corr)
)

if (length(miss)) {
  stop(
    "M6.8 correspondence table missing: ",
    paste(miss, collapse = ", ")
  )
}

# Keep focal SEs only.
patient_profile <- patient_profile[
  SE %in% FOCAL_SES
]

state_summary <- state_summary[
  SE %in% FOCAL_SES
]

rewiring <- rewiring[
  SE %in% FOCAL_SES
]

# ------------------------------------------------------------------------------
# 3. Freeze the 9 homologous CRC<->CLiM MP families
cat("[M6.8C] Step 3: homologous family map\n")
# ------------------------------------------------------------------------------

corr[
  ,
  ReciprocalBest_flag :=
    as_flag(
      ReciprocalBest
    )
]

corr[
  ,
  SameAuthorFamily_flag :=
    as_flag(
      SameAuthorFamily
    )
]

homol <- corr[
  ReciprocalBest_flag &
    SameAuthorFamily_flag
]

if (nrow(homol) != 9L) {
  stop(
    "Expected exactly 9 reciprocal-best, same-family CRC<->CLiM MP pairs; found ",
    nrow(homol),
    ". Recheck M6.8 correspondence audit before continuing."
  )
}

family_col <- if (
  "CLiM_AuthorFamily" %in%
    names(homol)
) {
  "CLiM_AuthorFamily"
} else {
  NA_character_
}

homol_map <- homol[
  ,
  .(
    Family = if (
      !is.na(family_col) &&
        !all(
          is.na(
            get(
              family_col
            )
          )
        )
    ) {
      as.character(
        get(
          family_col
        )
      )
    } else {
      sub(
        "^CLiM_",
        "",
        CLiM_MP
      )
    },
    CRC_MP = Best_CRC_MP,
    CLiM_MP = CLiM_MP,
    Jaccard = Best_Jaccard,
    nIntersection = nIntersection
  )
]

# Any blank family label falls back to CLiM base name.
homol_map[
  is.na(Family) |
    Family == "",
  Family :=
    sub(
      "^CLiM_",
      "",
      CLiM_MP
    )
]

setorder(
  homol_map,
  -Jaccard,
  Family
)

fwrite(
  homol_map,
  file.path(
    TABLE_DIR,
    "M6_8C_homologous_family_map.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# Long mapping table for joining site-matched MP headers.
map_long <- rbindlist(
  list(
    homol_map[
      ,
      .(
        SignatureSite = "CRC",
        MPHeader = CRC_MP,
        Family
      )
    ],
    homol_map[
      ,
      .(
        SignatureSite = "CLiM",
        MPHeader = CLiM_MP,
        Family
      )
    ]
  ),
  use.names = TRUE,
  fill = TRUE
)

if (
  anyDuplicated(
    map_long[
      ,
      .(
        SignatureSite,
        MPHeader
      )
    ]
  )
) {
  stop("Duplicate site-specific MPHeader in homologous family map.")
}

# ------------------------------------------------------------------------------
# 4. Parse M6.8B features and align homologous families
cat("[M6.8C] Step 4: parse and align homologous features\n")
# ------------------------------------------------------------------------------

feat_parts <- parse_feature(
  patient_profile$Feature
)

patient_profile[
  ,
  `:=`(
    Side = feat_parts$Side,
    MPHeader = feat_parts$MPHeader
  )
]

patient_homol <- merge(
  patient_profile,
  map_long,
  by = c(
    "SignatureSite",
    "MPHeader"
  ),
  all = FALSE,
  sort = FALSE
)

if (!nrow(patient_homol)) {
  stop("No homologous-family patient profiles after mapping.")
}

required_homol_cols <- c(
  "PatientID", "State", "SE", "Side",
  "Family", "MPHeader", "ContextDelta"
)

missing_homol_cols <- setdiff(
  required_homol_cols,
  names(patient_homol)
)

if (length(missing_homol_cols)) {
  stop(
    "patient_homol missing required columns: ",
    paste(missing_homol_cols, collapse = ", "),
    "\nAvailable columns: ",
    paste(names(patient_homol), collapse = ", ")
  )
}

patient_homol[
  ,
  FeatureFamily :=
    paste0(
      Side,
      "::",
      Family
    )
]

setorder(
  patient_homol,
  PatientID,
  State,
  SE,
  Side,
  Family
)

fwrite(
  patient_homol[
    ,
    .(
      PatientID,
      Organ,
      SignatureSite,
      State,
      SE,
      Side,
      Family,
      MPHeader,
      FeatureFamily,
      ContextDelta,
      ContextZ,
      nSections,
      MedianSectionSpatialNullP,
      nEdgesTotal
    )
  ],
  file.path(
    TABLE_DIR,
    "M6_8C_patient_homologous_profiles.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 5. State-level homologous-family summary
cat("[M6.8C] Step 5: state-level homologous summary\n")
#
# No cross-site P values. This is a structural alignment of biological context.
# ------------------------------------------------------------------------------
state_homol <- patient_homol[
  ,
  .(
    nPatients = uniqueN(
      PatientID
    ),
    MedianContextDelta = median(
      ContextDelta,
      na.rm = TRUE
    ),
    MeanContextDelta = mean(
      ContextDelta,
      na.rm = TRUE
    ),
    FractionPositive = mean(
      ContextDelta > 0,
      na.rm = TRUE
    ),
    FractionNegative = mean(
      ContextDelta < 0,
      na.rm = TRUE
    )
  ),
  by = .(
    State,
    SE,
    Side,
    Family
  )
]

state_homol[
  ,
  AbsMedianContextDelta :=
    abs(
      MedianContextDelta
    )
]

state_homol[
  ,
  RankAbsWithinStateSE :=
    frank(
      -AbsMedianContextDelta,
      ties.method = "min"
    ),
  by = .(
    State,
    SE
  )
]

setorder(
  state_homol,
  State,
  SE,
  RankAbsWithinStateSE,
  Side,
  Family
)

fwrite(
  state_homol,
  file.path(
    TABLE_DIR,
    "M6_8C_state_homologous_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 6. Build a compact synthesis matrix across Primary / Micro / Macro
cat("[M6.8C] Step 6: synthesis matrix\n")
#
# Values remain the state-specific median ContextDelta.
# They are NOT subjected to direct numeric cross-site hypothesis tests.
# ------------------------------------------------------------------------------
synth <- dcast(
  state_homol,
  SE + Side + Family ~ State,
  value.var = "MedianContextDelta"
)

for (nm in STATE_ORDER) {
  if (!nm %in% names(synth)) {
    synth[
      ,
      (nm) := NA_real_
    ]
  }
}

frac_pos <- dcast(
  state_homol,
  SE + Side + Family ~ State,
  value.var = "FractionPositive"
)

setnames(
  frac_pos,
  intersect(
    STATE_ORDER,
    names(frac_pos)
  ),
  paste0(
    intersect(
      STATE_ORDER,
      names(frac_pos)
    ),
    "_FractionPositive"
  )
)

synth <- merge(
  synth,
  frac_pos,
  by = c(
    "SE",
    "Side",
    "Family"
  ),
  all = TRUE,
  sort = FALSE
)

synth[
  ,
  SignPattern :=
    paste0(
      "P",
      sign_label(
        Primary
      ),
      "|Mi",
      sign_label(
        Micro
      ),
      "|Ma",
      sign_label(
        Macro
      )
    )
]

synth[
  ,
  MeanAbsAcrossStates :=
    rowMeans(
      cbind(
        abs(
          Primary
        ),
        abs(
          Micro
        ),
        abs(
          Macro
        )
      ),
      na.rm = TRUE
    )
]

setorder(
  synth,
  SE,
  -MeanAbsAcrossStates,
  Side,
  Family
)

fwrite(
  synth,
  file.path(
    TABLE_DIR,
    "M6_8C_homologous_synthesis_matrix.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 7. Matched triple-state patient profile similarity
cat("[M6.8C] Step 7: triple-state profile similarity\n")
#
# Only the 9 homologous families x 2 sides = 18 aligned biological dimensions.
# Spearman rho is descriptive and asks whether the RELATIVE biological-context
# architecture of a focal SE is retained across states.
#
# No P values are calculated.
# ------------------------------------------------------------------------------
triple_counts <- patient_homol[
  ,
  .(
    nStates = uniqueN(
      State
    )
  ),
  by = .(
    PatientID,
    SE
  )
]

triple_keys <- triple_counts[
  nStates == 3L
]

triple_rows <- list()
kk <- 0L

state_pairs <- list(
  c(
    "Primary",
    "Micro"
  ),
  c(
    "Primary",
    "Macro"
  ),
  c(
    "Micro",
    "Macro"
  )
)

for (ii in seq_len(nrow(triple_keys))) {

  pid <- triple_keys$PatientID[[ii]]
  se_name <- triple_keys$SE[[ii]]

  x <- patient_homol[
    PatientID == pid &
      SE == se_name
  ]

  wide <- dcast(
    x,
    FeatureFamily ~ State,
    value.var = "ContextDelta"
  )

  expected_features <- sort(
    unique(
      patient_homol[
        SE == se_name,
        FeatureFamily
      ]
    )
  )

  if (
    !all(
      expected_features %in%
        wide$FeatureFamily
    )
  ) {
    next
  }

  for (pair in state_pairs) {

    a <- pair[[1]]
    b <- pair[[2]]

    if (
      !all(
        c(
          a,
          b
        ) %in%
          names(
            wide
          )
      )
    ) {
      next
    }

    rho <- safe_spearman(
      wide[[a]],
      wide[[b]]
    )

    kk <- kk + 1L

    triple_rows[[kk]] <- data.table(
      PatientID = pid,
      SE = se_name,
      StateA = a,
      StateB = b,
      Pair = paste0(
        a,
        "_vs_",
        b
      ),
      nAlignedFeatures = nrow(
        wide
      ),
      SpearmanRho = rho
    )
  }
}

triple_similarity <- rbindlist(
  triple_rows,
  use.names = TRUE,
  fill = TRUE
)

setorder(
  triple_similarity,
  SE,
  Pair,
  PatientID
)

fwrite(
  triple_similarity,
  file.path(
    TABLE_DIR,
    "M6_8C_triple_patient_profile_similarity.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

triple_similarity_summary <- triple_similarity[
  ,
  .(
    nPatients = uniqueN(
      PatientID
    ),
    MedianRho = median(
      SpearmanRho,
      na.rm = TRUE
    ),
    MinRho = min(
      SpearmanRho,
      na.rm = TRUE
    ),
    MaxRho = max(
      SpearmanRho,
      na.rm = TRUE
    ),
    FractionPositive = mean(
      SpearmanRho > 0,
      na.rm = TRUE
    )
  ),
  by = .(
    SE,
    Pair
  )
]

setorder(
  triple_similarity_summary,
  SE,
  Pair
)

fwrite(
  triple_similarity_summary,
  file.path(
    TABLE_DIR,
    "M6_8C_triple_patient_profile_similarity_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 8. Liver-specific / non-homologous CLiM programs
cat("[M6.8C] Step 8: liver-specific programs\n")
#
# These are NOT interpreted as "new SEs". They are candidate lower-level
# biological components that can be recruited into an already-defined SE
# ecology after metastatic relocation.
# ------------------------------------------------------------------------------
all_liver_features <- unique(
  patient_profile[
    SignatureSite == "CLiM",
    Feature
  ]
)

liver_feat_parts <- parse_feature(
  all_liver_features
)

liver_feature_map <- data.table(
  Feature = all_liver_features,
  Side = liver_feat_parts$Side,
  MPHeader = liver_feat_parts$MPHeader
)

homol_clim_headers <- homol_map$CLiM_MP

liver_specific_map <- liver_feature_map[
  !MPHeader %in%
    homol_clim_headers
]

# patient_profile already contains Side and MPHeader from Step 4.
# Do NOT merge liver_specific_map back into it, because doing so would create
# Side.x/Side.y and MPHeader.x/MPHeader.y.
liver_specific_pp <- patient_profile[
  SignatureSite == "CLiM" &
    State %in% c("Micro", "Macro") &
    MPHeader %in% liver_specific_map$MPHeader
]

required_liver_cols <- c(
  "SE", "State", "Side", "MPHeader",
  "PatientID", "ContextDelta"
)

missing_liver_cols <- setdiff(
  required_liver_cols,
  names(liver_specific_pp)
)

if (length(missing_liver_cols)) {
  stop(
    "Liver-specific patient table missing columns after direct filtering: ",
    paste(missing_liver_cols, collapse = ", ")
  )
}

liver_specific_summary <- liver_specific_pp[
  ,
  .(
    nPatients = uniqueN(
      PatientID
    ),
    MedianContextDelta = median(
      ContextDelta,
      na.rm = TRUE
    ),
    MeanContextDelta = mean(
      ContextDelta,
      na.rm = TRUE
    ),
    FractionPositive = mean(
      ContextDelta > 0,
      na.rm = TRUE
    )
  ),
  by = .(
    SE,
    State,
    Side,
    MPHeader
  )
]

# Add descriptive Macro-Micro contribution from the already-frozen M6.8B test.
rewire_parts <- parse_feature(
  rewiring$Feature
)

rewiring[
  ,
  `:=`(
    Side = rewire_parts$Side,
    MPHeader = rewire_parts$MPHeader
  )
]

if (!all(c("Side", "MPHeader") %in% names(rewiring))) {
  stop("Failed to parse Side / MPHeader in M6.8B rewiring table.")
}

rewire_specific <- rewiring[
  MPHeader %in%
    liver_specific_map$MPHeader,
  .(
    SE,
    Side,
    MPHeader,
    MedianDelta_MacroMinusMicro,
    FractionPatientsPositive_MacroMinusMicro =
      FractionPatientsPositive,
    WholeProfileExactP
  )
]

liver_specific_summary <- merge(
  liver_specific_summary,
  rewire_specific,
  by = c(
    "SE",
    "Side",
    "MPHeader"
  ),
  all.x = TRUE,
  sort = FALSE
)

liver_specific_summary[
  ,
  AbsMedianContextDelta :=
    abs(
      MedianContextDelta
    )
]

setorder(
  liver_specific_summary,
  SE,
  State,
  -AbsMedianContextDelta,
  Side,
  MPHeader
)

fwrite(
  liver_specific_summary,
  file.path(
    TABLE_DIR,
    "M6_8C_liver_specific_program_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 9. Save synthesis object
# ------------------------------------------------------------------------------

synthesis_object <- list(
  homologous_family_map =
    homol_map,
  patient_homologous_profiles =
    patient_homol,
  state_homologous_summary =
    state_homol,
  homologous_synthesis_matrix =
    synth,
  triple_patient_profile_similarity =
    triple_similarity,
  triple_patient_profile_similarity_summary =
    triple_similarity_summary,
  liver_specific_program_summary =
    liver_specific_summary
)

saveRDS(
  synthesis_object,
  file.path(
    OBJ_DIR,
    "M6_8C_synthesis_object.rds"
  ),
  compress = "gzip"
)

# ------------------------------------------------------------------------------
# 10. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "M6_8C_SE_biological_synthesis_report.txt"
)

con <- file(
  report_file,
  open = "wt"
)

sink(con)

cat("============================================================\n")
cat("M6.8C SE5/SE7 biological synthesis\n")
cat("VERSION: 2026-09-03-v2\n")
cat("============================================================\n\n")

cat("[ANALYTICAL BOUNDARY]\n")
cat("- SE5 / SE7 are the research objects.\n")
cat("- MPs are lower-level biological anchors only.\n")
cat("- No new MP screen and no per-MP significance testing.\n")
cat("- CRC_* and CLiM_* signatures are site-matched definitions; their raw\n")
cat("  numeric scores are not treated as directly interchangeable signatures.\n")
cat("- Cross-state synthesis is based on homologous biological families and\n")
cat("  relative SE-conditioned context organization.\n")
cat("- Micro is not assumed to be a mandatory temporal intermediate of Macro.\n\n")

cat("[HOMOLOGOUS CRC <-> CLiM MP FAMILIES]\n")
cat("Number of frozen homologous families: ", nrow(homol_map), "\n", sep = "")
print(
  homol_map,
  row.names = FALSE
)
cat("\n")

cat("[PATIENT COUNTS]\n")
print(
  unique(
    patient_homol[
      ,
      .(
        State,
        SE,
        nPatients =
          uniqueN(
            PatientID
          )
      )
    ]
  ),
  row.names = FALSE
)
cat("\n")

cat("[STATE-ALIGNED HOMOLOGOUS BIOLOGICAL CONTEXT]\n")
cat("Median ContextDelta is shown descriptively for the 18 aligned dimensions\n")
cat("(9 homologous MP families x Tumor/Stroma side).\n")
cat("Positive values indicate selective representation around the interface\n")
cat("carrying the focal SE relative to the density-only boundary baseline.\n\n")

for (se_name in FOCAL_SES) {

  cat("---- ", se_name, " ----\n", sep = "")

  z <- synth[
    SE == se_name
  ][
    order(
      -MeanAbsAcrossStates
    )
  ]

  print(
    z[
      ,
      .(
        Side,
        Family,
        Primary,
        Micro,
        Macro,
        SignPattern,
        MeanAbsAcrossStates
      )
    ],
    row.names = FALSE
  )

  cat("\n")
}

cat("[MATCHED TRIPLE-STATE PROFILE SIMILARITY]\n")
cat("Five patient-matched Primary/Micro/Macro cases are expected.\n")
cat("Spearman rho compares the relative 18-dimensional homologous-family\n")
cat("architecture within the same patient and focal SE. These are descriptive\n")
cat("structural summaries; no cross-state P values are calculated.\n\n")

print(
  triple_similarity_summary,
  row.names = FALSE
)
cat("\n")

cat("[LIVER-SPECIFIC / NON-HOMOLOGOUS CLiM PROGRAMS]\n")
cat("These programs have no frozen 1:1 CRC counterpart in the correspondence\n")
cat("audit. They are interpreted only as candidate host-conditioned lower-level\n")
cat("components of an already-defined SE ecology.\n\n")

cat("Programs detected:\n")
print(
  unique(
    liver_specific_map[
      ,
      .(
        MPHeader
      )
    ]
  ),
  row.names = FALSE
)
cat("\n")

for (se_name in FOCAL_SES) {

  cat("---- ", se_name, " ----\n", sep = "")

  z <- liver_specific_summary[
    SE == se_name
  ]

  print(
    z[
      order(
        State,
        -AbsMedianContextDelta
      ),
      .(
        State,
        Side,
        MPHeader,
        nPatients,
        MedianContextDelta,
        FractionPositive,
        MedianDelta_MacroMinusMicro,
        FractionPatientsPositive_MacroMinusMicro
      )
    ],
    row.names = FALSE
  )

  cat("\n")
}

cat("[M6.8B WHOLE-PROFILE REWIRING CONTEXT]\n")

for (se_name in FOCAL_SES) {

  z <- rewiring[
    SE == se_name
  ]

  if (!nrow(z)) next

  cat(
    se_name,
    ": nPatients=",
    unique(
      z$nPatients
    ),
    ", whole-profile exact P=",
    signif(
      unique(
        z$WholeProfileExactP
      ),
      6
    ),
    "\n",
    sep = ""
  )
}

cat("\n")

cat("[INTERPRETATION RULES]\n")
cat("1. Homologous-family persistence across states supports conservation of a\n")
cat("   higher-order biological identity of the focal SE, but does not imply that\n")
cat("   the underlying CRC_* and CLiM_* transcriptional signatures are identical.\n")
cat("2. Changes in partner-family organization within a focal SE are interpreted\n")
cat("   as site-/state-conditioned reorganization of that SE biology.\n")
cat("3. Positive recruitment of non-homologous liver programs in Macro relative\n")
cat("   to Micro can support host-conditioned integration, but not causal host-cell\n")
cat("   recruitment or direct cell-cell interaction.\n")
cat("4. M6.8C is a synthesis module. It does not create a new biological endpoint\n")
cat("   beyond the established SE5 / SE7 remodeling patterns.\n\n")

cat("[NEXT]\n")
cat("Use the synthesis to decide the minimum M5 biological back-annotation needed\n")
cat("to connect broader Primary->liver-metastasis SE5/SE7 spatial remodeling with\n")
cat("the biological architectures resolved here. Do not mechanically project the\n")
cat("CRC/CLiM MP signatures into unrelated M5 datasets.\n")

sink()
close(con)

message("M6.8C completed.")
message("Results: ", OUT_DIR)
message("Report:  ", report_file)
