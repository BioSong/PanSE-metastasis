#!/usr/bin/env Rscript

# =============================================================================
# M3_M4_study_overlap_sensitivity_v4.R
#
# Pan-cancer Spatial Ecotype project
# Study-overlap sensitivity for M3/M4
#
# IMPORTANT
# ---------
# This version follows the frozen M0-M2/M3 handoff design.
# It DOES NOT read the 460k-cell scPLM object, DOES NOT rerun RecoverSE,
# and DOES NOT recalculate CLR from cell counts.
#
# It reuses:
#   1) harmonized sample metadata
#   2) frozen M2 patient-level CLR coordinates
#
# Scientific question
# -------------------
# Are the two conclusions most vulnerable to study-status confounding still
# directionally supported when PT and HM are compared only within study
# sources that contain BOTH disease states?
#
# The two prespecified conclusions are:
#   A. HM shows greater cross-cancer Aitchison separation than PT.
#   B. SE7 tends to increase and SE5 tends to decrease from PT to HM.
#
# Design
# ------
# 1) Full-8 remains the primary cancer set.
# 2) Identify cancer x study strata containing both PT and HM patients.
# 3) Within each retained cancer x study stratum, balance PT and HM patient
#    numbers to min(nPT, nHM).
# 4) Repeat the balancing 10,000 times.
# 5) Recalculate:
#      - cancer-status CLR centroids
#      - inter-cancer Aitchison distances
#      - cancer-level SE5 and SE7 DeltaCLR
# 6) Emphasize effect direction, magnitude and resampling consistency.
#    This is a sensitivity analysis, not a new significance screen.
#
# Expected source files
# ---------------------
# metadata/harmonized/01_panCancer_LM/sample_metadata_master.tsv
#
# results/01_panCancer_LM/M2_SE_landscape/M2_1_quantification/
#   M2_1_patient_SE_matrix_CLR.tsv
#
# If an expected path is absent, the script searches PROJECT_ROOT for the
# exact basename and requires a unique match.
#
# Outputs
# -------
# study_overlap_audit.tsv
# study_overlap_resampling_summary.tsv
# study_overlap_SE5_SE7_by_cancer.tsv
# study_overlap_sensitivity.pdf
#
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

set.seed(20260928)

# -----------------------------------------------------------------------------
# 0. Configuration
# -----------------------------------------------------------------------------

PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"

SAMPLE_META_FILE <- file.path(
  PROJECT_ROOT,
  "metadata",
  "harmonized",
  "01_panCancer_LM",
  "sample_metadata_master.tsv"
)

PATIENT_CLR_FILE <- file.path(
  PROJECT_ROOT,
  "results",
  "01_panCancer_LM",
  "M2_SE_landscape",
  "M2_1_quantification",
  "M2_1_patient_SE_matrix_CLR.tsv"
)

OUT_DIR <- file.path(
  PROJECT_ROOT,
  "results",
  "01_panCancer_LM",
  "M3_M4_study_overlap_sensitivity"
)

N_ITER <- 10000L

FULL8 <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

AUDIT_OUT <- file.path(
  OUT_DIR,
  "study_overlap_audit.tsv"
)

SUMMARY_OUT <- file.path(
  OUT_DIR,
  "study_overlap_resampling_summary.tsv"
)

SE_OUT <- file.path(
  OUT_DIR,
  "study_overlap_SE5_SE7_by_cancer.tsv"
)

PDF_OUT <- file.path(
  OUT_DIR,
  "study_overlap_sensitivity.pdf"
)

# -----------------------------------------------------------------------------
# 1. Helpers
# -----------------------------------------------------------------------------

normalize_name <- function(x) {
  tolower(gsub("[^a-z0-9]", "", x))
}

clean_chr <- function(x) {
  trimws(as.character(x))
}

find_col <- function(nms, aliases, required = TRUE, label = "column") {
  nn <- normalize_name(nms)
  aa <- normalize_name(aliases)

  idx <- match(aa, nn)
  idx <- idx[!is.na(idx)]

  if (length(idx) > 0L) {
    return(nms[idx[1]])
  }

  if (required) {
    stop(
      "Could not identify ", label, ".\n",
      "Tried aliases: ", paste(aliases, collapse = ", "), "\n\n",
      "Available columns:\n  ",
      paste(nms, collapse = "\n  ")
    )
  }

  NA_character_
}

locate_exact_basename <- function(root, basename_target) {
  pattern <- paste0(
    "^",
    gsub("\\.", "\\\\.", basename_target),
    "$"
  )

  hits <- list.files(
    root,
    pattern = pattern,
    recursive = TRUE,
    full.names = TRUE
  )

  if (length(hits) == 0L) {
    stop(
      "Could not locate file '", basename_target,
      "' under:\n  ", root
    )
  }

  if (length(hits) > 1L) {
    stop(
      "Multiple copies of '", basename_target,
      "' were found.\n",
      "Please set the path explicitly near the top of the script:\n\n  ",
      paste(hits, collapse = "\n  ")
    )
  }

  hits[1]
}

resolve_input_file <- function(expected_path, root) {
  if (file.exists(expected_path)) {
    return(expected_path)
  }

  message(
    "Expected path not found:\n  ",
    expected_path,
    "\nSearching project directory by basename..."
  )

  locate_exact_basename(
    root,
    basename(expected_path)
  )
}

read_table_auto <- function(path) {
  if (!file.exists(path)) {
    stop("File not found: ", path)
  }

  fread(
    path,
    data.table = TRUE,
    check.names = FALSE
  )
}

standardize_status <- function(x) {
  raw <- clean_chr(x)
  key <- toupper(gsub("[^A-Z0-9]", "", raw))

  pt_alias <- c(
    "PT",
    "PRIMARY",
    "PRIMARYTUMOR",
    "PRIMARYTUMOUR",
    "PRIMARYCANCER",
    "PRIMARYLESION"
  )

  hm_alias <- c(
    "HM",
    "LIVERMETASTASIS",
    "LIVERMETASTASES",
    "HEPATICMETASTASIS",
    "HEPATICMETASTASES",
    "LIVERMET",
    "HEPATICMET"
  )

  out <- fifelse(
    key %in% pt_alias,
    "PT",
    fifelse(
      key %in% hm_alias,
      "HM",
      NA_character_
    )
  )

  out
}

parse_status_from_stage <- function(x) {
  raw <- toupper(clean_chr(x))

  out <- fifelse(
    grepl("(^|[-_])PT$", raw),
    "PT",
    fifelse(
      grepl("(^|[-_])HM$", raw),
      "HM",
      NA_character_
    )
  )

  out
}

find_se_clr_cols <- function(nms) {
  nn <- normalize_name(nms)
  out <- character(9)

  for (k in 1:9) {
    candidates <- normalize_name(
      c(
        paste0("SE", k),
        paste0("CLR_SE", k),
        paste0("SE", k, "_CLR"),
        paste0("CLR.SE", k)
      )
    )

    idx <- which(nn %in% candidates)

    if (length(idx) == 0L) {
      stop(
        "Could not identify CLR column for SE", k, ".\n",
        "Available columns:\n  ",
        paste(nms, collapse = "\n  ")
      )
    }

    if (length(idx) > 1L) {
      # Prefer an explicitly CLR-labelled name when available.
      clr_idx <- idx[grepl("clr", nn[idx])]

      if (length(clr_idx) == 1L) {
        idx <- clr_idx
      } else {
        stop(
          "Multiple candidate columns were found for SE", k, ":\n  ",
          paste(nms[idx], collapse = "\n  ")
        )
      }
    }

    out[k] <- nms[idx[1]]
  }

  out
}

q025 <- function(x) {
  unname(
    quantile(
      x,
      probs = 0.025,
      na.rm = TRUE,
      type = 8
    )
  )
}

q975 <- function(x) {
  unname(
    quantile(
      x,
      probs = 0.975,
      na.rm = TRUE,
      type = 8
    )
  )
}

# -----------------------------------------------------------------------------
# 2. Resolve source files
# -----------------------------------------------------------------------------

SAMPLE_META_FILE <- resolve_input_file(
  SAMPLE_META_FILE,
  PROJECT_ROOT
)

PATIENT_CLR_FILE <- resolve_input_file(
  PATIENT_CLR_FILE,
  PROJECT_ROOT
)

message("\nUsing sample metadata:\n  ", SAMPLE_META_FILE)
message("\nUsing frozen patient CLR matrix:\n  ", PATIENT_CLR_FILE)

# -----------------------------------------------------------------------------
# 3. Harmonized sample metadata
# -----------------------------------------------------------------------------

sample_raw <- read_table_auto(SAMPLE_META_FILE)

sample_col <- find_col(
  names(sample_raw),
  c(
    "SampleID",
    "sample_id",
    "Sample",
    "sample",
    "Sample_accession",
    "10.Sample_accession"
  ),
  label = "sample ID column in sample_metadata_master.tsv"
)

patient_col <- find_col(
  names(sample_raw),
  c(
    "PatientID",
    "patient_id",
    "Patient",
    "patient",
    "06.Patient_ID"
  ),
  label = "patient ID column in sample_metadata_master.tsv"
)

cancer_col <- find_col(
  names(sample_raw),
  c(
    "CancerType",
    "cancer_type",
    "Cancer",
    "cancer",
    "Cancer_types",
    "00.Cancer_types"
  ),
  label = "cancer type column in sample_metadata_master.tsv"
)

study_col <- find_col(
  names(sample_raw),
  c(
    "StudyID",
    "study_id",
    "Study",
    "study",
    "Study_accession",
    "09.Study_accession",
    "Dataset",
    "dataset",
    "SourceStudy",
    "source_study"
  ),
  label = "study/source column in sample_metadata_master.tsv"
)

status_col <- find_col(
  names(sample_raw),
  c(
    "DiseaseStatus",
    "disease_status",
    "Status",
    "status",
    "PT_HM",
    "pt_hm",
    "SampleStatus",
    "sample_status",
    "Cell_states",
    "05.Cell_states"
  ),
  required = FALSE
)

stage_col <- find_col(
  names(sample_raw),
  c(
    "PatientStage",
    "patient_stage",
    "Patient_stages",
    "07.Patient_stages"
  ),
  required = FALSE
)

sample_meta <- sample_raw[
  ,
  .(
    sample_id = clean_chr(get(sample_col)),
    patient_id = clean_chr(get(patient_col)),
    cancer_type = toupper(clean_chr(get(cancer_col))),
    study_id = clean_chr(get(study_col))
  )
]

if (!is.na(status_col)) {
  sample_meta[, status := standardize_status(sample_raw[[status_col]])]
} else if (!is.na(stage_col)) {
  sample_meta[, status := parse_status_from_stage(sample_raw[[stage_col]])]
} else {
  stop(
    "No explicit PT/HM status column and no patient-stage column were found ",
    "in sample_metadata_master.tsv."
  )
}

sample_meta <- sample_meta[
  !is.na(status) &
    cancer_type %in% FULL8 &
    nzchar(sample_id) &
    nzchar(patient_id) &
    nzchar(study_id)
]

if (nrow(sample_meta) == 0L) {
  stop(
    "No Full-8 PT/HM records remained after filtering ",
    "sample_metadata_master.tsv."
  )
}

# Verify that each sample maps uniquely.
sample_conflict <- sample_meta[
  ,
  .N,
  by = sample_id
][N > 1L]

if (nrow(sample_conflict) > 0L) {
  # Multiple rows are harmless if identical metadata were duplicated.
  tmp_unique <- unique(sample_meta)

  tmp_conflict <- tmp_unique[
    ,
    .N,
    by = sample_id
  ][N > 1L]

  if (nrow(tmp_conflict) > 0L) {
    stop(
      "Some sample IDs map to multiple patient/cancer/study/status combinations:\n  ",
      paste(head(tmp_conflict$sample_id, 30), collapse = "\n  ")
    )
  }

  sample_meta <- tmp_unique
} else {
  sample_meta <- unique(sample_meta)
}

# -----------------------------------------------------------------------------
# 4. Cancer x study x status audit
# -----------------------------------------------------------------------------

patient_study_manifest <- unique(
  sample_meta[
    ,
    .(
      patient_id,
      cancer_type,
      study_id,
      status
    )
  ]
)

audit_long <- patient_study_manifest[
  ,
  .(
    n_patients = uniqueN(patient_id)
  ),
  by = .(
    cancer_type,
    study_id,
    status
  )
]

audit <- dcast(
  audit_long,
  cancer_type + study_id ~ status,
  value.var = "n_patients",
  fill = 0
)

if (!"PT" %in% names(audit)) {
  audit[, PT := 0L]
}

if (!"HM" %in% names(audit)) {
  audit[, HM := 0L]
}

audit[
  ,
  overlap_PT_HM := PT > 0 & HM > 0
]

audit[
  ,
  n_balance := pmin(PT, HM)
]

audit[
  ,
  cancer_has_overlap := any(overlap_PT_HM),
  by = cancer_type
]

audit[
  ,
  inclusion_reason := fifelse(
    overlap_PT_HM,
    "Included: same study contains PT and HM",
    fifelse(
      PT > 0 & HM == 0,
      "Excluded: PT only in this study",
      fifelse(
        HM > 0 & PT == 0,
        "Excluded: HM only in this study",
        "Excluded"
      )
    )
  )
]

setorder(
  audit,
  cancer_type,
  study_id
)

fwrite(
  audit,
  AUDIT_OUT,
  sep = "\t"
)

message("\nStudy-overlap audit written to:\n  ", AUDIT_OUT)

overlap_strata <- audit[
  overlap_PT_HM == TRUE,
  .(
    cancer_type,
    study_id,
    n_PT = PT,
    n_HM = HM,
    n_balance
  )
]

retained_cancers <- sort(
  unique(
    overlap_strata$cancer_type
  )
)

message(
  "\nCancer types with at least one within-study PT/HM overlap:\n  ",
  ifelse(
    length(retained_cancers) > 0L,
    paste(retained_cancers, collapse = ", "),
    "<none>"
  )
)

if (length(retained_cancers) < 2L) {
  stop(
    "Fewer than two cancer types contain within-study PT/HM overlap. ",
    "The audit table has been written; cross-cancer sensitivity cannot ",
    "be performed with the current study structure."
  )
}

# -----------------------------------------------------------------------------
# 5. Frozen M2 patient-level CLR matrix
# -----------------------------------------------------------------------------

clr_raw <- read_table_auto(PATIENT_CLR_FILE)

clr_patient_col <- find_col(
  names(clr_raw),
  c(
    "PatientID",
    "patient_id",
    "Patient",
    "patient",
    "06.Patient_ID"
  ),
  label = "patient ID column in M2 patient CLR matrix"
)

clr_cancer_col <- find_col(
  names(clr_raw),
  c(
    "CancerType",
    "cancer_type",
    "Cancer",
    "cancer"
  ),
  label = "cancer type column in M2 patient CLR matrix"
)

clr_status_col <- find_col(
  names(clr_raw),
  c(
    "DiseaseStatus",
    "disease_status",
    "Status",
    "status",
    "PT_HM",
    "pt_hm"
  ),
  required = FALSE
)

clr_stage_col <- find_col(
  names(clr_raw),
  c(
    "PatientStage",
    "patient_stage",
    "PatientStatus",
    "patient_status",
    "Patient_stages",
    "07.Patient_stages"
  ),
  required = FALSE
)

se_cols_original <- find_se_clr_cols(
  names(clr_raw)
)

clr_dt <- clr_raw[
  ,
  c(
    clr_patient_col,
    clr_cancer_col,
    se_cols_original
  ),
  with = FALSE
]

setnames(
  clr_dt,
  c(
    clr_patient_col,
    clr_cancer_col,
    se_cols_original
  ),
  c(
    "patient_id",
    "cancer_type",
    paste0("CLR_SE", 1:9)
  )
)

clr_dt[
  ,
  patient_id := clean_chr(patient_id)
]

clr_dt[
  ,
  cancer_type := toupper(clean_chr(cancer_type))
]

if (!is.na(clr_status_col)) {
  clr_dt[
    ,
    status := standardize_status(
      clr_raw[[clr_status_col]]
    )
  ]
} else if (!is.na(clr_stage_col)) {
  clr_dt[
    ,
    status := parse_status_from_stage(
      clr_raw[[clr_stage_col]]
    )
  ]
} else {
  stop(
    "Could not identify PT/HM status in M2_1_patient_SE_matrix_CLR.tsv."
  )
}

for (cc in paste0("CLR_SE", 1:9)) {
  suppressWarnings(
    clr_dt[
      ,
      (cc) := as.numeric(get(cc))
    ]
  )

  if (anyNA(clr_dt[[cc]])) {
    stop(
      "Missing or non-numeric values detected in ",
      cc,
      " of the frozen patient CLR matrix."
    )
  }
}

clr_dt <- clr_dt[
  !is.na(status) &
    cancer_type %in% FULL8
]

# Patient x cancer x status should be unique because M2 already froze
# patient-level equal-weight aggregation.
clr_dup <- clr_dt[
  ,
  .N,
  by = .(
    patient_id,
    cancer_type,
    status
  )
][N > 1L]

if (nrow(clr_dup) > 0L) {
  stop(
    "The frozen patient CLR matrix contains duplicate rows for the same ",
    "patient/cancer/status combination. This should be audited rather than ",
    "silently re-aggregated.\n  ",
    paste(
      head(
        paste(
          clr_dup$patient_id,
          clr_dup$cancer_type,
          clr_dup$status,
          sep = " | "
        ),
        30
      ),
      collapse = "\n  "
    )
  )
}

# -----------------------------------------------------------------------------
# 6. Attach study source to the frozen patient-status CLR records
# -----------------------------------------------------------------------------

patient_status_study <- unique(
  patient_study_manifest[
    ,
    .(
      patient_id,
      cancer_type,
      status,
      study_id
    )
  ]
)

study_count_check <- patient_status_study[
  ,
  .(
    n_studies = uniqueN(study_id)
  ),
  by = .(
    patient_id,
    cancer_type,
    status
  )
][n_studies > 1L]

if (nrow(study_count_check) > 0L) {
  stop(
    "At least one frozen patient-status CLR record corresponds to samples ",
    "from more than one study source. Because the M2 CLR value is already ",
    "aggregated at patient-status level, it cannot be assigned uniquely to ",
    "a study stratum.\n\nAffected records:\n  ",
    paste(
      head(
        paste(
          study_count_check$patient_id,
          study_count_check$cancer_type,
          study_count_check$status,
          sep = " | "
        ),
        30
      ),
      collapse = "\n  "
    ),
    "\n\nIf this occurs, use the frozen M2 sample-level CLR table for this ",
    "sensitivity rather than reprocessing cells."
  )
}

analysis_dt <- merge(
  clr_dt,
  patient_status_study,
  by = c(
    "patient_id",
    "cancer_type",
    "status"
  ),
  all = FALSE
)

if (nrow(analysis_dt) == 0L) {
  stop(
    "No patient-status records overlap between the harmonized sample metadata ",
    "and the frozen M2 patient CLR matrix."
  )
}

# Restrict to retained cancer x study strata.
analysis_dt <- merge(
  analysis_dt,
  overlap_strata[
    ,
    .(
      cancer_type,
      study_id,
      n_balance
    )
  ],
  by = c(
    "cancer_type",
    "study_id"
  ),
  all = FALSE
)

if (nrow(analysis_dt) == 0L) {
  stop(
    "No frozen patient CLR records remain after study-overlap restriction."
  )
}

clr_cols <- paste0("CLR_SE", 1:9)

# Verify the patient counts used for balancing against the audit.
count_verify <- analysis_dt[
  ,
  .(
    n_patients = uniqueN(patient_id)
  ),
  by = .(
    cancer_type,
    study_id,
    status
  )
]

count_verify_wide <- dcast(
  count_verify,
  cancer_type + study_id ~ status,
  value.var = "n_patients",
  fill = 0
)

count_verify_wide <- merge(
  overlap_strata,
  count_verify_wide,
  by = c(
    "cancer_type",
    "study_id"
  ),
  all.x = TRUE
)

if (
  any(
    count_verify_wide$PT != count_verify_wide$n_PT |
      count_verify_wide$HM != count_verify_wide$n_HM
  )
) {
  warning(
    "Patient counts in the frozen CLR matrix do not exactly match the ",
    "harmonized sample-metadata audit for at least one overlap stratum. ",
    "The analysis will use the patients actually present in BOTH sources."
  )

  # Re-freeze balancing numbers from the intersected analysis table.
  overlap_strata <- count_verify_wide[
    ,
    .(
      cancer_type,
      study_id,
      n_PT = PT,
      n_HM = HM,
      n_balance = pmin(PT, HM)
    )
  ]

  overlap_strata <- overlap_strata[
    n_balance > 0
  ]

  retained_cancers <- sort(
    unique(
      overlap_strata$cancer_type
    )
  )

  analysis_dt[, n_balance := NULL]

  analysis_dt <- merge(
    analysis_dt,
    overlap_strata[
      ,
      .(
        cancer_type,
        study_id,
        n_balance
      )
    ],
    by = c(
      "cancer_type",
      "study_id"
    ),
    all = FALSE
  )
}

if (length(retained_cancers) < 2L) {
  stop(
    "Fewer than two cancers remain after intersecting harmonized metadata ",
    "with the frozen M2 patient CLR matrix."
  )
}

# -----------------------------------------------------------------------------
# 7. Analysis functions
# -----------------------------------------------------------------------------

make_balanced_centroids <- function(dt, strata, clr_names) {
  selected <- vector(
    "list",
    nrow(strata)
  )

  for (i in seq_len(nrow(strata))) {
    cc <- strata$cancer_type[i]
    ss <- strata$study_id[i]
    nn <- strata$n_balance[i]

    d <- dt[
      cancer_type == cc &
        study_id == ss
    ]

    pt_ids <- unique(
      d[
        status == "PT",
        patient_id
      ]
    )

    hm_ids <- unique(
      d[
        status == "HM",
        patient_id
      ]
    )

    if (
      length(pt_ids) < nn ||
        length(hm_ids) < nn
    ) {
      stop(
        "Internal balancing error in stratum ",
        cc, " | ", ss
      )
    }

    pt_take <- sample(
      pt_ids,
      size = nn,
      replace = FALSE
    )

    hm_take <- sample(
      hm_ids,
      size = nn,
      replace = FALSE
    )

    selected[[i]] <- d[
      (status == "PT" & patient_id %in% pt_take) |
        (status == "HM" & patient_id %in% hm_take)
    ]
  }

  selected_dt <- rbindlist(
    selected,
    use.names = TRUE
  )

  # Equal patient weight after within-study PT/HM balancing.
  selected_dt[
    ,
    lapply(
      .SD,
      mean
    ),
    by = .(
      cancer_type,
      status
    ),
    .SDcols = clr_names
  ]
}

make_expected_centroids <- function(dt, strata, clr_names) {
  # Deterministic descriptive estimate corresponding to the expected value
  # of repeated simple random sampling within each study stratum.
  study_centroids <- dt[
    ,
    lapply(
      .SD,
      mean
    ),
    by = .(
      cancer_type,
      study_id,
      status
    ),
    .SDcols = clr_names
  ]

  study_centroids <- merge(
    study_centroids,
    strata[
      ,
      .(
        cancer_type,
        study_id,
        n_balance
      )
    ],
    by = c(
      "cancer_type",
      "study_id"
    ),
    all = FALSE
  )

  study_centroids[
    ,
    lapply(
      .SD,
      function(x) {
        weighted.mean(
          x,
          w = n_balance
        )
      }
    ),
    by = .(
      cancer_type,
      status
    ),
    .SDcols = clr_names
  ]
}

calc_pairwise_distances <- function(centroids, clr_names) {
  pt <- centroids[
    status == "PT"
  ]

  hm <- centroids[
    status == "HM"
  ]

  common <- sort(
    intersect(
      pt$cancer_type,
      hm$cancer_type
    )
  )

  if (length(common) < 2L) {
    stop(
      "Fewer than two cancers are represented in both PT and HM centroids."
    )
  }

  pt <- pt[
    cancer_type %in% common
  ]

  hm <- hm[
    cancer_type %in% common
  ]

  setorder(
    pt,
    cancer_type
  )

  setorder(
    hm,
    cancer_type
  )

  if (!identical(pt$cancer_type, hm$cancer_type)) {
    stop(
      "PT and HM cancer ordering differs unexpectedly."
    )
  }

  m_pt <- as.matrix(
    pt[
      ,
      ..clr_names
    ]
  )

  m_hm <- as.matrix(
    hm[
      ,
      ..clr_names
    ]
  )

  rownames(m_pt) <- pt$cancer_type
  rownames(m_hm) <- hm$cancer_type

  # Euclidean distance in CLR coordinates = Aitchison distance.
  d_pt <- as.matrix(
    dist(
      m_pt,
      method = "euclidean"
    )
  )

  d_hm <- as.matrix(
    dist(
      m_hm,
      method = "euclidean"
    )
  )

  idx <- which(
    lower.tri(d_pt),
    arr.ind = TRUE
  )

  out <- data.table(
    cancer1 = rownames(d_pt)[idx[, 1]],
    cancer2 = colnames(d_pt)[idx[, 2]],
    PT_distance = d_pt[idx],
    HM_distance = d_hm[idx]
  )

  out[
    ,
    delta_distance := HM_distance - PT_distance
  ]

  out
}

calc_se_delta <- function(centroids) {
  tmp <- centroids[
    ,
    .(
      cancer_type,
      status,
      SE5 = CLR_SE5,
      SE7 = CLR_SE7
    )
  ]

  wide <- dcast(
    tmp,
    cancer_type ~ status,
    value.var = c(
      "SE5",
      "SE7"
    )
  )

  wide[
    ,
    deltaCLR_SE5 := SE5_HM - SE5_PT
  ]

  wide[
    ,
    deltaCLR_SE7 := SE7_HM - SE7_PT
  ]

  wide
}

# -----------------------------------------------------------------------------
# 8. Deterministic descriptive estimate
# -----------------------------------------------------------------------------

fixed_centroids <- make_expected_centroids(
  dt = analysis_dt,
  strata = overlap_strata,
  clr_names = clr_cols
)

fixed_pairs <- calc_pairwise_distances(
  fixed_centroids,
  clr_cols
)

fixed_se <- calc_se_delta(
  fixed_centroids
)

fixed_summary <- list(
  mean_distance_PT = mean(
    fixed_pairs$PT_distance
  ),
  mean_distance_HM = mean(
    fixed_pairs$HM_distance
  ),
  delta_mean_distance = mean(
    fixed_pairs$delta_distance
  ),
  n_pairs_HM_gt_PT = sum(
    fixed_pairs$delta_distance > 0
  ),
  proportion_pairs_HM_gt_PT = mean(
    fixed_pairs$delta_distance > 0
  ),
  median_SE5_delta = median(
    fixed_se$deltaCLR_SE5
  ),
  proportion_cancers_SE5_negative = mean(
    fixed_se$deltaCLR_SE5 < 0
  ),
  median_SE7_delta = median(
    fixed_se$deltaCLR_SE7
  ),
  proportion_cancers_SE7_positive = mean(
    fixed_se$deltaCLR_SE7 > 0
  )
)

# -----------------------------------------------------------------------------
# 9. 10,000 within-study balanced resampling iterations
# -----------------------------------------------------------------------------

iteration_stats <- vector(
  "list",
  N_ITER
)

iteration_se <- vector(
  "list",
  N_ITER
)

for (b in seq_len(N_ITER)) {
  cent <- make_balanced_centroids(
    dt = analysis_dt,
    strata = overlap_strata,
    clr_names = clr_cols
  )

  pair_dt <- calc_pairwise_distances(
    cent,
    clr_cols
  )

  se_dt <- calc_se_delta(
    cent
  )

  iteration_stats[[b]] <- data.table(
    iteration = b,

    mean_distance_PT = mean(
      pair_dt$PT_distance
    ),

    mean_distance_HM = mean(
      pair_dt$HM_distance
    ),

    delta_mean_distance = mean(
      pair_dt$delta_distance
    ),

    n_pairs_HM_gt_PT = sum(
      pair_dt$delta_distance > 0
    ),

    proportion_pairs_HM_gt_PT = mean(
      pair_dt$delta_distance > 0
    ),

    median_SE5_delta = median(
      se_dt$deltaCLR_SE5
    ),

    proportion_cancers_SE5_negative = mean(
      se_dt$deltaCLR_SE5 < 0
    ),

    median_SE7_delta = median(
      se_dt$deltaCLR_SE7
    ),

    proportion_cancers_SE7_positive = mean(
      se_dt$deltaCLR_SE7 > 0
    )
  )

  iteration_se[[b]] <- rbind(
    se_dt[
      ,
      .(
        iteration = b,
        cancer_type,
        SE = "SE5",
        deltaCLR = deltaCLR_SE5
      )
    ],

    se_dt[
      ,
      .(
        iteration = b,
        cancer_type,
        SE = "SE7",
        deltaCLR = deltaCLR_SE7
      )
    ]
  )

  if (b %% 1000L == 0L) {
    message(
      "Completed ",
      b,
      " / ",
      N_ITER,
      " study-balanced iterations."
    )
  }
}

iteration_stats <- rbindlist(
  iteration_stats,
  use.names = TRUE
)

iteration_se <- rbindlist(
  iteration_se,
  use.names = TRUE
)

# -----------------------------------------------------------------------------
# 10. Summary tables
# -----------------------------------------------------------------------------

summarize_metric <- function(
    x,
    metric_name,
    fixed_value = NA_real_,
    expected_direction = NA_character_) {

  expected_frequency <- NA_real_

  if (!is.na(expected_direction)) {
    if (expected_direction == "positive") {
      expected_frequency <- mean(
        x > 0,
        na.rm = TRUE
      )
    } else if (expected_direction == "negative") {
      expected_frequency <- mean(
        x < 0,
        na.rm = TRUE
      )
    }
  }

  data.table(
    metric = metric_name,
    fixed_study_matched_estimate = fixed_value,
    resampling_median = median(
      x,
      na.rm = TRUE
    ),
    resampling_q025 = q025(x),
    resampling_q975 = q975(x),
    expected_direction = expected_direction,
    expected_direction_frequency = expected_frequency
  )
}

summary_out <- rbindlist(
  list(
    summarize_metric(
      iteration_stats$mean_distance_PT,
      "mean_intercancer_distance_PT",
      fixed_summary$mean_distance_PT
    ),

    summarize_metric(
      iteration_stats$mean_distance_HM,
      "mean_intercancer_distance_HM",
      fixed_summary$mean_distance_HM
    ),

    summarize_metric(
      iteration_stats$delta_mean_distance,
      "delta_mean_intercancer_distance_HM_minus_PT",
      fixed_summary$delta_mean_distance,
      "positive"
    ),

    summarize_metric(
      iteration_stats$n_pairs_HM_gt_PT,
      "n_cancer_pairs_with_HM_distance_gt_PT",
      fixed_summary$n_pairs_HM_gt_PT
    ),

    summarize_metric(
      iteration_stats$proportion_pairs_HM_gt_PT,
      "proportion_cancer_pairs_with_HM_distance_gt_PT",
      fixed_summary$proportion_pairs_HM_gt_PT
    ),

    summarize_metric(
      iteration_stats$median_SE5_delta,
      "median_cancer_level_deltaCLR_SE5",
      fixed_summary$median_SE5_delta,
      "negative"
    ),

    summarize_metric(
      iteration_stats$proportion_cancers_SE5_negative,
      "proportion_cancers_with_SE5_deltaCLR_negative",
      fixed_summary$proportion_cancers_SE5_negative
    ),

    summarize_metric(
      iteration_stats$median_SE7_delta,
      "median_cancer_level_deltaCLR_SE7",
      fixed_summary$median_SE7_delta,
      "positive"
    ),

    summarize_metric(
      iteration_stats$proportion_cancers_SE7_positive,
      "proportion_cancers_with_SE7_deltaCLR_positive",
      fixed_summary$proportion_cancers_SE7_positive
    )
  )
)

summary_out[
  ,
  n_iterations := N_ITER
]

summary_out[
  ,
  n_retained_cancers := length(retained_cancers)
]

summary_out[
  ,
  retained_cancers := paste(
    retained_cancers,
    collapse = ";"
  )
]

summary_out[
  ,
  n_overlap_cancer_study_strata := nrow(
    overlap_strata
  )
]

fwrite(
  summary_out,
  SUMMARY_OUT,
  sep = "\t"
)

# Cancer-specific SE5/SE7 estimates.
se_resample_summary <- iteration_se[
  ,
  .(
    resampling_median_deltaCLR = median(
      deltaCLR
    ),
    resampling_q025 = q025(
      deltaCLR
    ),
    resampling_q975 = q975(
      deltaCLR
    ),
    expected_direction_frequency = if (
      unique(SE) == "SE5"
    ) {
      mean(deltaCLR < 0)
    } else {
      mean(deltaCLR > 0)
    }
  ),
  by = .(
    cancer_type,
    SE
  )
]

fixed_se_long <- rbind(
  fixed_se[
    ,
    .(
      cancer_type,
      SE = "SE5",
      fixed_study_matched_deltaCLR = deltaCLR_SE5
    )
  ],

  fixed_se[
    ,
    .(
      cancer_type,
      SE = "SE7",
      fixed_study_matched_deltaCLR = deltaCLR_SE7
    )
  ]
)

se_by_cancer <- merge(
  fixed_se_long,
  se_resample_summary,
  by = c(
    "cancer_type",
    "SE"
  ),
  all = TRUE
)

setorder(
  se_by_cancer,
  SE,
  cancer_type
)

fwrite(
  se_by_cancer,
  SE_OUT,
  sep = "\t"
)

# -----------------------------------------------------------------------------
# 11. Compact supplementary PDF
# -----------------------------------------------------------------------------

pdf(
  PDF_OUT,
  width = 7.2,
  height = 5.6,
  onefile = TRUE
)

# Page 1. Study-overlap audit
audit_plot <- copy(
  audit
)

audit_plot[
  ,
  label := paste0(
    "PT=", PT,
    "\nHM=", HM
  )
]

audit_plot[
  ,
  overlap_label := ifelse(
    overlap_PT_HM,
    "PT+HM overlap",
    "No overlap"
  )
]

p1 <- ggplot(
  audit_plot,
  aes(
    x = study_id,
    y = cancer_type,
    fill = overlap_label
  )
) +
  geom_tile(
    linewidth = 0.3
  ) +
  geom_text(
    aes(
      label = label
    ),
    size = 2.6
  ) +
  labs(
    x = "Study source",
    y = "Cancer type",
    title = "Study overlap for primary and liver-metastatic samples"
  ) +
  theme_bw(
    base_size = 9
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.title = element_blank(),
    panel.grid = element_blank()
  )

print(p1)

# Page 2. Cross-cancer distances
pair_plot_dt <- melt(
  fixed_pairs[
    ,
    .(
      pair = paste(
        cancer1,
        cancer2,
        sep = "–"
      ),
      PT = PT_distance,
      HM = HM_distance
    )
  ],
  id.vars = "pair",
  variable.name = "status",
  value.name = "Aitchison_distance"
)

p2 <- ggplot(
  pair_plot_dt,
  aes(
    x = status,
    y = Aitchison_distance,
    group = pair
  )
) +
  geom_line(
    alpha = 0.45
  ) +
  geom_point(
    size = 1.8
  ) +
  labs(
    x = NULL,
    y = "Inter-cancer Aitchison distance",
    title = "Cross-cancer separation after study matching"
  ) +
  theme_bw(
    base_size = 9
  ) +
  theme(
    panel.grid.minor = element_blank()
  )

print(p2)

# Page 3. SE5 and SE7 DeltaCLR
se_plot_dt <- copy(
  fixed_se_long
)

se_plot_dt[
  ,
  cancer_type := factor(
    cancer_type,
    levels = rev(
      sort(
        unique(
          cancer_type
        )
      )
    )
  )
]

p3 <- ggplot(
  se_plot_dt,
  aes(
    x = fixed_study_matched_deltaCLR,
    y = cancer_type
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.4
  ) +
  geom_point(
    size = 2
  ) +
  facet_wrap(
    ~SE,
    ncol = 2,
    scales = "free_x"
  ) +
  labs(
    x = "HM minus PT DeltaCLR",
    y = "Cancer type",
    title = "SE5 and SE7 remodeling after study matching"
  ) +
  theme_bw(
    base_size = 9
  ) +
  theme(
    panel.grid.minor = element_blank()
  )

print(p3)

dev.off()

# -----------------------------------------------------------------------------
# 12. Console summary
# -----------------------------------------------------------------------------

main_delta <- summary_out[
  metric == "delta_mean_intercancer_distance_HM_minus_PT"
]

se5_main <- summary_out[
  metric == "median_cancer_level_deltaCLR_SE5"
]

se7_main <- summary_out[
  metric == "median_cancer_level_deltaCLR_SE7"
]

cat("\n============================================================\n")
cat("M3/M4 study-overlap sensitivity completed\n")
cat("============================================================\n")

cat(
  "Retained cancers: ",
  paste(
    retained_cancers,
    collapse = ", "
  ),
  "\n",
  sep = ""
)

cat(
  "Retained cancer x study strata: ",
  nrow(
    overlap_strata
  ),
  "\n",
  sep = ""
)

cat(
  "Study-balanced iterations: ",
  N_ITER,
  "\n\n",
  sep = ""
)

cat(
  "Cross-cancer mean Aitchison distance, HM minus PT\n",
  "  fixed study-matched estimate = ",
  sprintf(
    "%.4f",
    main_delta$fixed_study_matched_estimate
  ),
  "\n",
  "  resampling median = ",
  sprintf(
    "%.4f",
    main_delta$resampling_median
  ),
  "\n",
  "  2.5%-97.5% range = ",
  sprintf(
    "%.4f",
    main_delta$resampling_q025
  ),
  " to ",
  sprintf(
    "%.4f",
    main_delta$resampling_q975
  ),
  "\n",
  "  positive in ",
  sprintf(
    "%.2f%%",
    100 *
      main_delta$expected_direction_frequency
  ),
  " of iterations\n\n",
  sep = ""
)

cat(
  "SE5 median cancer-level DeltaCLR\n",
  "  fixed study-matched estimate = ",
  sprintf(
    "%.4f",
    se5_main$fixed_study_matched_estimate
  ),
  "\n",
  "  resampling median = ",
  sprintf(
    "%.4f",
    se5_main$resampling_median
  ),
  "\n",
  "  2.5%-97.5% range = ",
  sprintf(
    "%.4f",
    se5_main$resampling_q025
  ),
  " to ",
  sprintf(
    "%.4f",
    se5_main$resampling_q975
  ),
  "\n",
  "  negative in ",
  sprintf(
    "%.2f%%",
    100 *
      se5_main$expected_direction_frequency
  ),
  " of iterations\n\n",
  sep = ""
)

cat(
  "SE7 median cancer-level DeltaCLR\n",
  "  fixed study-matched estimate = ",
  sprintf(
    "%.4f",
    se7_main$fixed_study_matched_estimate
  ),
  "\n",
  "  resampling median = ",
  sprintf(
    "%.4f",
    se7_main$resampling_median
  ),
  "\n",
  "  2.5%-97.5% range = ",
  sprintf(
    "%.4f",
    se7_main$resampling_q025
  ),
  " to ",
  sprintf(
    "%.4f",
    se7_main$resampling_q975
  ),
  "\n",
  "  positive in ",
  sprintf(
    "%.2f%%",
    100 *
      se7_main$expected_direction_frequency
  ),
  " of iterations\n\n",
  sep = ""
)

cat("Outputs\n")
cat("  ", AUDIT_OUT, "\n", sep = "")
cat("  ", SUMMARY_OUT, "\n", sep = "")
cat("  ", SE_OUT, "\n", sep = "")
cat("  ", PDF_OUT, "\n", sep = "")
