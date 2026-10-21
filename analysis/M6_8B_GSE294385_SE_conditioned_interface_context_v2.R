#!/usr/bin/env Rscript

# ==============================================================================
# VERSION: 2026-09-03-v2
# M6.8B — GSE294385 SE-conditioned malignant–stromal biological context
#
# CORE QUESTION
#   What multicellular biological-program context spatially carries SE5 and SE7,
#   and does that SE-associated context reorganize between Micro and Macro?
#
# BIOLOGICAL BOUNDARY
#   - SE5 / SE7 are the ONLY entry points and research objects.
#   - MPs are supporting biological annotations.
#   - No standalone MP abundance comparison.
#   - No MP-vs-SE correlation screen.
#   - No per-MP Micro-vs-Macro significance screen.
#   - Micro is not assumed to be a simple early state of Macro.
#
# INPUT
#   M6.8A objects:
#     <SampleID>_SE_MP_context.rds
#
# CONCEPT
#   For each pathology state (Primary / Micro / Macro):
#
#   1) reconstruct true Visium hex-grid Tumor<->Stroma boundary edges;
#   2) standardize site-matched MP scores within that state;
#   3) represent each boundary edge by:
#          Tumor-side MP program vector
#          Stroma-side MP program vector
#   4) for SE5 or SE7, weight each edge by the SE cell mass carried by both
#      endpoints:
#
#          w_SE(edge) =
#            SE(tumor) * nCells(tumor) +
#            SE(stroma) * nCells(stroma)
#
#      and compare with a density-only baseline:
#
#          w_base(edge) =
#            nCells(tumor) + nCells(stroma)
#
#   5) the SE-conditioned interface-context vector is:
#
#          weightedMean(edge programs, w_SE)
#            -
#          weightedMean(edge programs, w_base)
#
#      Positive values indicate programs selectively represented around the
#      spatial interface carrying that SE, beyond generic boundary composition.
#
# SPATIAL NULL
#   Within each state and compartment separately, SE values are permuted across
#   spots while pathology, MP fields, nCells and spatial geometry remain fixed.
#   This tests whether the observed SE-conditioned interface architecture
#   exceeds that expected from SE abundance distribution alone.
#
# FORMAL M6.8B ENDPOINT
#   Micro-vs-Macro remodeling is tested only once per focal SE at the WHOLE
#   28-dimensional interface-profile level (14 CLiM MPs x Tumor/Stroma side)
#   using an exact patient-level sign-flip test.
#
#   No individual MP receives a Micro-vs-Macro P value.
#
# OUTPUT
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_8B_SE_conditioned_interface_context/
#       tables/
#         M6_8B_boundary_support_audit.tsv
#         M6_8B_section_context_profiles.tsv
#         M6_8B_patient_context_profiles.tsv
#         M6_8B_state_context_summary.tsv
#         M6_8B_micro_macro_profile_rewiring.tsv
#       objects/
#         M6_8B_patient_context_profiles.rds
#       reports/
#         M6_8B_SE_conditioned_interface_context_report.txt
#
# NOTE
#   Primary CRC is retained here as a biological reference state, but formal
#   cross-site Primary/Micro/Macro synthesis will be handled separately after
#   M6.8B is evaluated.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

options(stringsAsFactors = FALSE, width = 260)

set.seed(20260903)

# ------------------------------------------------------------------------------
# 0. Paths / parameters
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

M68A_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_8A_site_matched_MP_annotation"
)

M68A_OBJ_DIR <- file.path(
  M68A_DIR, "objects"
)

M68A_COHORT_FILE <- file.path(
  M68A_DIR, "tables",
  "M6_8A_analysis_cohort.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_8B_SE_conditioned_interface_context"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
OBJ_DIR <- file.path(OUT_DIR, "objects")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, OBJ_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (!dir.exists(M68A_OBJ_DIR)) {
  stop("Missing M6.8A object directory: ", M68A_OBJ_DIR)
}

if (!file.exists(M68A_COHORT_FILE)) {
  stop("Missing M6.8A cohort table: ", M68A_COHORT_FILE)
}

FOCAL_SES <- c("SE5", "SE7")

N_PERM <- 1000L

# Small Micro lesions can contain very few interface spots.
# These thresholds are QC boundaries, not biological selection criteria.
MIN_BOUNDARY_EDGES <- 5L
MIN_TUMOR_BOUNDARY_SPOTS <- 3L
MIN_STROMA_BOUNDARY_SPOTS <- 3L

# Visium hex-grid immediate-neighbor deltas in array_row / array_col.
HEX_DELTAS <- data.table(
  dr = c(0L, 0L, 1L, 1L, -1L, -1L),
  dc = c(2L, -2L, 1L, -1L, 1L, -1L)
)

# ------------------------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------------------------

safe_weighted_mean <- function(x, w) {

  ok <- is.finite(x) & is.finite(w) & w >= 0

  if (!any(ok)) return(NA_real_)

  sw <- sum(w[ok])

  if (!is.finite(sw) || sw <= 0) return(NA_real_)

  sum(x[ok] * w[ok]) / sw
}

weighted_vector_mean <- function(mat, w) {

  if (!nrow(mat)) {
    return(
      rep(
        NA_real_,
        ncol(mat)
      )
    )
  }

  if (length(w) != nrow(mat)) {
    stop("Weight length does not equal number of matrix rows.")
  }

  sw <- sum(w)

  if (!is.finite(sw) || sw <= 0) {
    return(
      rep(
        NA_real_,
        ncol(mat)
      )
    )
  }

  as.numeric(
    colSums(
      mat * w
    ) / sw
  )
}

zscore_state_mp <- function(score_mat) {

  score_mat <- as.matrix(score_mat)

  mu <- colMeans(
    score_mat,
    na.rm = TRUE
  )

  s <- apply(
    score_mat,
    2,
    sd,
    na.rm = TRUE
  )

  bad <- !is.finite(s) | s <= 0

  s[bad] <- 1

  z <- sweep(
    score_mat,
    2,
    mu,
    "-"
  )

  z <- sweep(
    z,
    2,
    s,
    "/"
  )

  if (any(bad)) {
    z[
      ,
      bad
    ] <- 0
  }

  z
}

build_tumor_stroma_edges <- function(dt_state) {

  tumor <- dt_state[
    Compartment == "Tumor"
  ]

  stroma <- dt_state[
    Compartment == "Stroma"
  ]

  if (!nrow(tumor) || !nrow(stroma)) {
    return(
      data.table()
    )
  }

  stromakey <- stroma[
    ,
    .(
      s_barcode = CompositeBarcode,
      s_row = array_row,
      s_col = array_col
    )
  ]

  stromakey[
    ,
    key := paste(
      s_row,
      s_col,
      sep = ":"
    )
  ]

  key_to_stroma <- setNames(
    stromakey$s_barcode,
    stromakey$key
  )

  edge_rows <- vector(
    "list",
    nrow(tumor)
  )

  kk <- 0L

  for (ii in seq_len(nrow(tumor))) {

    rr <- tumor$array_row[[ii]]
    cc <- tumor$array_col[[ii]]

    keys <- paste(
      rr + HEX_DELTAS$dr,
      cc + HEX_DELTAS$dc,
      sep = ":"
    )

    hits <- unname(
      key_to_stroma[keys]
    )

    hits <- hits[
      !is.na(hits)
    ]

    if (!length(hits)) next

    kk <- kk + 1L

    edge_rows[[kk]] <- data.table(
      TumorBarcode = tumor$CompositeBarcode[[ii]],
      StromaBarcode = hits
    )
  }

  if (kk == 0L) {
    return(
      data.table()
    )
  }

  edges <- rbindlist(
    edge_rows[
      seq_len(kk)
    ],
    use.names = TRUE,
    fill = TRUE
  )

  unique(edges)
}

make_edge_feature_matrix <- function(
    dt_state,
    score_z,
    edges,
    mp_names) {

  idx <- setNames(
    seq_len(nrow(dt_state)),
    dt_state$CompositeBarcode
  )

  ti <- unname(
    idx[edges$TumorBarcode]
  )

  si <- unname(
    idx[edges$StromaBarcode]
  )

  if (
    anyNA(ti) ||
    anyNA(si)
  ) {
    stop("Could not map edge endpoints back to state spots.")
  }

  tumor_mat <- score_z[
    ti,
    mp_names,
    drop = FALSE
  ]

  stroma_mat <- score_z[
    si,
    mp_names,
    drop = FALSE
  ]

  colnames(tumor_mat) <- paste0(
    "TumorSide::",
    mp_names
  )

  colnames(stroma_mat) <- paste0(
    "StromaSide::",
    mp_names
  )

  feature_mat <- cbind(
    tumor_mat,
    stroma_mat
  )

  list(
    feature_mat = feature_mat,
    tumor_idx = ti,
    stroma_idx = si
  )
}

compute_context_one_se <- function(
    dt_state,
    edges,
    feature_mat,
    tumor_idx,
    stroma_idx,
    se_name,
    n_perm = 1000L) {

  se_all <- dt_state[[se_name]]

  nc_all <- dt_state$InferredNCells

  if (
    any(!is.finite(se_all)) ||
    any(!is.finite(nc_all))
  ) {
    stop("Non-finite SE or InferredNCells values.")
  }

  se_t <- se_all[
    tumor_idx
  ]

  se_s <- se_all[
    stroma_idx
  ]

  nc_t <- nc_all[
    tumor_idx
  ]

  nc_s <- nc_all[
    stroma_idx
  ]

  w_base <- nc_t + nc_s

  w_se <- se_t * nc_t +
    se_s * nc_s

  baseline <- weighted_vector_mean(
    feature_mat,
    w_base
  )

  observed <- weighted_vector_mean(
    feature_mat,
    w_se
  )

  delta <- observed - baseline

  tumor_all_idx <- which(
    dt_state$Compartment == "Tumor"
  )

  stroma_all_idx <- which(
    dt_state$Compartment == "Stroma"
  )

  perm_delta <- matrix(
    NA_real_,
    nrow = n_perm,
    ncol = ncol(feature_mat),
    dimnames = list(
      NULL,
      colnames(feature_mat)
    )
  )

  for (bb in seq_len(n_perm)) {

    se_perm <- se_all

    se_perm[
      tumor_all_idx
    ] <- sample(
      se_all[
        tumor_all_idx
      ],
      replace = FALSE
    )

    se_perm[
      stroma_all_idx
    ] <- sample(
      se_all[
        stroma_all_idx
      ],
      replace = FALSE
    )

    w_perm <- se_perm[
      tumor_idx
    ] * nc_t +
      se_perm[
        stroma_idx
      ] * nc_s

    perm_delta[
      bb,
    ] <- weighted_vector_mean(
      feature_mat,
      w_perm
    ) - baseline
  }

  null_mean <- colMeans(
    perm_delta,
    na.rm = TRUE
  )

  null_sd <- apply(
    perm_delta,
    2,
    sd,
    na.rm = TRUE
  )

  z <- (
    delta - null_mean
  ) / null_sd

  z[
    !is.finite(z)
  ] <- NA_real_

  obs_norm <- sqrt(
    sum(
      delta^2,
      na.rm = TRUE
    )
  )

  perm_norm <- sqrt(
    rowSums(
      perm_delta^2,
      na.rm = TRUE
    )
  )

  global_p <- (
    1 +
      sum(
        perm_norm >= obs_norm
      )
  ) / (
    1 +
      length(perm_norm)
  )

  data.table(
    Feature = colnames(feature_mat),
    BaselineMean = baseline,
    SEConditionedMean = observed,
    ContextDelta = delta,
    NullMean = null_mean,
    NullSD = null_sd,
    ContextZ = z,
    GlobalObservedNorm = obs_norm,
    GlobalSpatialNullP = global_p
  )
}

exact_signflip_profile_test <- function(
    patient_wide,
    feature_cols) {

  n <- nrow(patient_wide)

  if (n < 2L) {
    return(
      list(
        n = n,
        statistic = NA_real_,
        p = NA_real_,
        mean_delta = rep(
          NA_real_,
          length(feature_cols)
        )
      )
    )
  }

  dmat <- as.matrix(
    patient_wide[
      ,
      ..feature_cols
    ]
  )

  obs_mean <- colMeans(
    dmat
  )

  obs_t <- sqrt(
    sum(
      obs_mean^2
    )
  )

  # Exact enumeration for n <= 15.
  if (n <= 15L) {

    sign_grid <- expand.grid(
      rep(
        list(c(-1, 1)),
        n
      ),
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )

    signs <- as.matrix(sign_grid)

    tperm <- apply(
      signs,
      1,
      function(sg) {
        m <- colMeans(
          dmat * sg
        )
        sqrt(
          sum(
            m^2
          )
        )
      }
    )

    p <- sum(
      tperm >= obs_t - 1e-12
    ) / length(tperm)

  } else {

    nperm <- 10000L

    tperm <- replicate(
      nperm,
      {
        sg <- sample(
          c(-1, 1),
          n,
          replace = TRUE
        )
        m <- colMeans(
          dmat * sg
        )
        sqrt(
          sum(
            m^2
          )
        )
      }
    )

    p <- (
      1 +
        sum(
          tperm >= obs_t
        )
    ) / (
      1 +
        nperm
    )
  }

  list(
    n = n,
    statistic = obs_t,
    p = p,
    mean_delta = obs_mean
  )
}

# ------------------------------------------------------------------------------
# 2. Load cohort
# ------------------------------------------------------------------------------

cohort <- fread(
  M68A_COHORT_FILE,
  showProgress = FALSE
)

required_cohort <- c(
  "SampleID",
  "PatientID",
  "Organ",
  "SignatureSite"
)

miss <- setdiff(
  required_cohort,
  names(cohort)
)

if (length(miss)) {
  stop(
    "M6.8A cohort table missing: ",
    paste(
      miss,
      collapse = ", "
    )
  )
}

# ------------------------------------------------------------------------------
# 3. Section/state SE-conditioned interface profiles
# ------------------------------------------------------------------------------

support_rows <- list()
profile_rows <- list()

rr_support <- 0L
rr_profile <- 0L

for (ii in seq_len(nrow(cohort))) {

  sid <- cohort$SampleID[[ii]]
  pid <- as.character(
    cohort$PatientID[[ii]]
  )

  message(
    "[",
    ii,
    "/",
    nrow(cohort),
    "] ",
    sid
  )

  obj_file <- file.path(
    M68A_OBJ_DIR,
    paste0(
      sid,
      "_SE_MP_context.rds"
    )
  )

  if (!file.exists(obj_file)) {
    stop(
      "Missing M6.8A object: ",
      obj_file
    )
  }

  obj <- readRDS(
    obj_file
  )

  dt <- as.data.table(
    copy(
      obj$spot_context
    )
  )

  score <- as.matrix(
    obj$MP_scores
  )

  if (
    is.null(
      rownames(score)
    ) ||
    !all(
      dt$CompositeBarcode %in%
        rownames(score)
    )
  ) {
    stop(
      "Could not align MP scores and spot context: ",
      sid
    )
  }

  score <- score[
    dt$CompositeBarcode,
    ,
    drop = FALSE
  ]

  states <- intersect(
    c(
      "Primary",
      "Micro",
      "Macro"
    ),
    unique(
      dt$State
    )
  )

  for (state_name in states) {

    keep <- which(
      dt$State == state_name &
        dt$Compartment %in%
          c(
            "Tumor",
            "Stroma"
          )
    )

    dt_state <- copy(
      dt[
        keep
      ]
    )

    score_state <- score[
      keep,
      ,
      drop = FALSE
    ]

    n_tumor <- sum(
      dt_state$Compartment ==
        "Tumor"
    )

    n_stroma <- sum(
      dt_state$Compartment ==
        "Stroma"
    )

    edges <- build_tumor_stroma_edges(
      dt_state
    )

    n_edges <- nrow(
      edges
    )

    n_tumor_boundary <- if (
      n_edges
    ) {
      uniqueN(
        edges$TumorBarcode
      )
    } else {
      0L
    }

    n_stroma_boundary <- if (
      n_edges
    ) {
      uniqueN(
        edges$StromaBarcode
      )
    } else {
      0L
    }

    support_ok <-
      n_edges >=
        MIN_BOUNDARY_EDGES &&
      n_tumor_boundary >=
        MIN_TUMOR_BOUNDARY_SPOTS &&
      n_stroma_boundary >=
        MIN_STROMA_BOUNDARY_SPOTS

    rr_support <- rr_support +
      1L

    support_rows[[
      rr_support
    ]] <- data.table(
      SampleID = sid,
      PatientID = pid,
      Organ = cohort$Organ[[ii]],
      SignatureSite =
        cohort$SignatureSite[[ii]],
      State = state_name,
      nStateSpots =
        nrow(dt_state),
      nTumorSpots =
        n_tumor,
      nStromaSpots =
        n_stroma,
      nTumorStromaEdges =
        n_edges,
      nTumorBoundarySpots =
        n_tumor_boundary,
      nStromaBoundarySpots =
        n_stroma_boundary,
      SupportOK = support_ok
    )

    if (!support_ok) {
      next
    }

    score_z <- zscore_state_mp(
      score_state
    )

    mp_names <- colnames(
      score_z
    )

    edge_obj <- make_edge_feature_matrix(
      dt_state = dt_state,
      score_z = score_z,
      edges = edges,
      mp_names = mp_names
    )

    for (se_name in FOCAL_SES) {

      context <- compute_context_one_se(
        dt_state = dt_state,
        edges = edges,
        feature_mat =
          edge_obj$feature_mat,
        tumor_idx =
          edge_obj$tumor_idx,
        stroma_idx =
          edge_obj$stroma_idx,
        se_name = se_name,
        n_perm = N_PERM
      )

      context[
        ,
        `:=`(
          SampleID = sid,
          PatientID = pid,
          Organ =
            cohort$Organ[[ii]],
          SignatureSite =
            cohort$SignatureSite[[ii]],
          State = state_name,
          SE = se_name,
          nTumorStromaEdges =
            n_edges,
          nTumorBoundarySpots =
            n_tumor_boundary,
          nStromaBoundarySpots =
            n_stroma_boundary
        )
      ]

      rr_profile <- rr_profile +
        1L

      profile_rows[[
        rr_profile
      ]] <- context
    }
  }

  rm(
    obj,
    dt,
    score
  )

  gc()
}

support_dt <- rbindlist(
  support_rows,
  use.names = TRUE,
  fill = TRUE
)

section_profile <- rbindlist(
  profile_rows,
  use.names = TRUE,
  fill = TRUE
)

setorder(
  support_dt,
  PatientID,
  SampleID,
  State
)

setorder(
  section_profile,
  PatientID,
  SampleID,
  State,
  SE,
  Feature
)

fwrite(
  support_dt,
  file.path(
    TABLE_DIR,
    "M6_8B_boundary_support_audit.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  section_profile,
  file.path(
    TABLE_DIR,
    "M6_8B_section_context_profiles.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 4. Patient-level aggregation
#
# Equal mean of section-level ContextDelta within Patient x State x SE x Feature.
# Section-level spatial-null statistics remain descriptive QC and are not pooled
# as inferential P values.
# ------------------------------------------------------------------------------

patient_profile <- section_profile[
  ,
  .(
    ContextDelta = mean(
      ContextDelta,
      na.rm = TRUE
    ),
    ContextZ = mean(
      ContextZ,
      na.rm = TRUE
    ),
    nSections = uniqueN(
      SampleID
    ),
    MedianSectionSpatialNullP =
      median(
        GlobalSpatialNullP,
        na.rm = TRUE
      ),
    nEdgesTotal =
      sum(
        unique(
          nTumorStromaEdges
        )
      )
  ),
  by = .(
    PatientID,
    Organ,
    SignatureSite,
    State,
    SE,
    Feature
  )
]

setorder(
  patient_profile,
  PatientID,
  State,
  SE,
  Feature
)

fwrite(
  patient_profile,
  file.path(
    TABLE_DIR,
    "M6_8B_patient_context_profiles.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

saveRDS(
  patient_profile,
  file.path(
    OBJ_DIR,
    "M6_8B_patient_context_profiles.rds"
  ),
  compress = "gzip"
)

# ------------------------------------------------------------------------------
# 5. State-level biological-context summary
#
# Descriptive only: median architecture and directional consistency across
# patients. No per-MP P values are calculated.
# ------------------------------------------------------------------------------

state_summary <- patient_profile[
  ,
  .(
    nPatients = uniqueN(
      PatientID
    ),
    MedianContextDelta =
      median(
        ContextDelta,
        na.rm = TRUE
      ),
    MeanContextDelta =
      mean(
        ContextDelta,
        na.rm = TRUE
      ),
    FractionPositive =
      mean(
        ContextDelta > 0,
        na.rm = TRUE
      ),
    FractionNegative =
      mean(
        ContextDelta < 0,
        na.rm = TRUE
      )
  ),
  by = .(
    Organ,
    SignatureSite,
    State,
    SE,
    Feature
  )
]

state_summary[
  ,
  AbsMedianContextDelta :=
    abs(
      MedianContextDelta
    )
]

setorder(
  state_summary,
  State,
  SE,
  -AbsMedianContextDelta,
  Feature
)

fwrite(
  state_summary,
  file.path(
    TABLE_DIR,
    "M6_8B_state_context_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 6. Formal Micro-vs-Macro whole-profile remodeling test
#
# Liver only, 14 CLiM MPs x Tumor/Stroma side = 28 dimensions.
# Patient is the biological n. Multiple sections are already equally averaged
# within patient.
#
# Test statistic:
#   Euclidean norm of the patient-mean (Macro - Micro) profile.
#
# Null:
#   exact patient-level sign flip.
#
# One global P value per focal SE; no individual MP testing.
# ------------------------------------------------------------------------------

rewiring_rows <- list()

liver_pp <- patient_profile[
  Organ == "Liver" &
    State %in%
      c(
        "Micro",
        "Macro"
      )
]

for (se_name in FOCAL_SES) {

  x <- liver_pp[
    SE == se_name
  ]

  wide <- dcast(
    x,
    PatientID + Feature ~ State,
    value.var = "ContextDelta"
  )

  wide <- wide[
    is.finite(Micro) &
      is.finite(Macro)
  ]

  wide[
    ,
    Delta_MacroMinusMicro :=
      Macro - Micro
  ]

  patient_ids <- sort(
    unique(
      wide$PatientID
    )
  )

  feature_names <- sort(
    unique(
      wide$Feature
    )
  )

  complete_patients <- patient_ids[
    vapply(
      patient_ids,
      function(pid) {
        y <- wide[
          PatientID == pid
        ]
        all(
          feature_names %in%
            y$Feature
        )
      },
      logical(1)
    )
  ]

  dwide <- dcast(
    wide[
      PatientID %in%
        complete_patients
    ],
    PatientID ~ Feature,
    value.var =
      "Delta_MacroMinusMicro"
  )

  feature_cols <- setdiff(
    names(dwide),
    "PatientID"
  )

  test <- exact_signflip_profile_test(
    dwide,
    feature_cols
  )

  detail <- data.table(
    SE = se_name,
    Feature = feature_cols,
    nPatients = test$n,
    MeanDelta_MacroMinusMicro =
      test$mean_delta,
    MedianDelta_MacroMinusMicro =
      vapply(
        feature_cols,
        function(ff) {
          median(
            dwide[[ff]],
            na.rm = TRUE
          )
        },
        numeric(1)
      ),
    FractionPatientsPositive =
      vapply(
        feature_cols,
        function(ff) {
          mean(
            dwide[[ff]] > 0,
            na.rm = TRUE
          )
        },
        numeric(1)
      ),
    WholeProfileStatistic =
      test$statistic,
    WholeProfileExactP =
      test$p
  )

  detail[
    ,
    AbsMedianDelta :=
      abs(
        MedianDelta_MacroMinusMicro
      )
  ]

  rewiring_rows[[
    se_name
  ]] <- detail
}

rewiring_dt <- rbindlist(
  rewiring_rows,
  use.names = TRUE,
  fill = TRUE
)

setorder(
  rewiring_dt,
  SE,
  -AbsMedianDelta,
  Feature
)

fwrite(
  rewiring_dt,
  file.path(
    TABLE_DIR,
    "M6_8B_micro_macro_profile_rewiring.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 7. Compact report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "M6_8B_SE_conditioned_interface_context_report.txt"
)

con <- file(
  report_file,
  open = "wt"
)

sink(con)

cat("============================================================\n")
cat("M6.8B GSE294385 SE-conditioned malignant-stromal context\n")
cat("============================================================\n\n")

cat("[ANALYTICAL OBJECT]\n")
cat("SE5 / SE7 are the research objects.\n")
cat("MPs are site-matched biological annotations of the Tumor<->Stroma interface.\n")
cat("No standalone MP abundance comparison, MP-SE correlation screen, or\n")
cat("individual MP Micro-vs-Macro significance test is performed.\n\n")

cat("[INTERFACE DEFINITION]\n")
cat("Immediate Visium hex-grid Tumor<->Stroma edges within the same pathology state.\n")
cat("Hex neighbor deltas: (0,+/-2), (+/-1,+/-1).\n")
cat("Each edge is represented by standardized Tumor-side and Stroma-side MP scores.\n")
cat("SE-conditioned context = SE-cell-mass-weighted edge-program mean minus\n")
cat("density-only edge-program baseline.\n\n")

cat("[SPATIAL NULL]\n")
cat("SE values are permuted within State x Compartment while MP fields,\n")
cat("pathology, nCells and spatial geometry remain fixed.\n")
cat("Permutations per State x SE: ", N_PERM, "\n\n", sep = "")

cat("[BOUNDARY SUPPORT]\n")
cat("Minimum support criteria:\n")
cat("  Tumor-Stroma edges >= ", MIN_BOUNDARY_EDGES, "\n", sep = "")
cat("  unique Tumor boundary spots >= ", MIN_TUMOR_BOUNDARY_SPOTS, "\n", sep = "")
cat("  unique Stroma boundary spots >= ", MIN_STROMA_BOUNDARY_SPOTS, "\n\n", sep = "")

cat("State-section support summary:\n")
print(
  support_dt[
    ,
    .(
      nStateSections = .N,
      nSupported = sum(
        SupportOK
      ),
      MedianEdges = median(
        nTumorStromaEdges
      ),
      MinEdges = min(
        nTumorStromaEdges
      ),
      MaxEdges = max(
        nTumorStromaEdges
      )
    ),
    by = State
  ],
  row.names = FALSE
)
cat("\n")

cat("[PATIENT-LEVEL SAMPLE SIZE]\n")
print(
  unique(
    patient_profile[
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

cat("[TOP SE-CONDITIONED BIOLOGICAL CONTEXTS]\n")
cat("Top features are ranked descriptively by |median patient-level ContextDelta|.\n")
cat("Positive = preferentially represented around the interface carrying the SE.\n")
cat("Negative = relatively depleted around that SE-associated interface.\n\n")

for (state_name in c("Primary", "Micro", "Macro")) {

  for (se_name in FOCAL_SES) {

    z <- state_summary[
      State == state_name &
        SE == se_name
    ][
      order(
        -AbsMedianContextDelta
      )
    ]

    if (!nrow(z)) next

    cat(
      state_name,
      " | ",
      se_name,
      "\n",
      sep = ""
    )

    print(
      head(
        z[
          ,
          .(
            Feature,
            nPatients,
            MedianContextDelta,
            FractionPositive
          )
        ],
        8
      ),
      row.names = FALSE
    )

    cat("\n")
  }
}

cat("[FORMAL MICRO-vs-MACRO WHOLE-PROFILE TEST]\n")
cat("Patient is the biological n; multiple sections are equally averaged within patient.\n")
cat("28-dimensional CLiM interface architecture (14 MPs x Tumor/Stroma side).\n")
cat("One exact sign-flip P value per SE; no per-MP P values.\n\n")

for (se_name in FOCAL_SES) {

  z <- rewiring_dt[
    SE == se_name
  ]

  if (!nrow(z)) next

  cat(
    se_name,
    ": nPatients=",
    unique(
      z$nPatients
    ),
    ", statistic=",
    signif(
      unique(
        z$WholeProfileStatistic
      ),
      5
    ),
    ", exact P=",
    signif(
      unique(
        z$WholeProfileExactP
      ),
      5
    ),
    "\n",
    sep = ""
  )

  cat(
    "Largest descriptive Macro-Micro contributions:\n"
  )

  print(
    head(
      z[
        order(
          -AbsMedianDelta
        ),
        .(
          Feature,
          MedianDelta_MacroMinusMicro,
          FractionPatientsPositive
        )
      ],
      8
    ),
    row.names = FALSE
  )

  cat("\n")
}

cat("[INTERPRETATION BOUNDARY]\n")
cat("- M6.8B identifies biological programs spatially associated with SE5/SE7 interfaces.\n")
cat("- It does not establish direct cell-cell interaction or causal mediation.\n")
cat("- Micro is treated as a distinct ecological state, not a mandatory temporal\n")
cat("  intermediate between Primary and Macro.\n")
cat("- Cross-site Primary/Micro/Macro synthesis is deferred until these results\n")
cat("  are evaluated, so that M5 can later be supplemented only where biologically justified.\n")

sink()
close(con)

message("M6.8B completed.")
message("Results: ", OUT_DIR)
message("Report:  ", report_file)
