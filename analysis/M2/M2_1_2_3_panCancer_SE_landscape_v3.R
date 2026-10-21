#!/usr/bin/env Rscript

# =============================================================================
# M2_1_2_3_panCancer_SE_landscape_v3.R
#
# Project:
#   Pan-cancer spatial ecotype rewiring during metastatic progression
#
# Module:
#   M2.1  Sample/patient-level SE master quantification
#   M2.2  SE prevalence, completeness, and compositional diversity
#   M2.3  Sample/patient-level SE ecological space (CLR/Aitchison/PCA)
#
# PURPOSE
#   Build the quantitative "landscape" layer that follows M0 + M1 and supports
#   Figure 1 / Supplementary landscape panels.
#
# IMPORTANT
#   - NO RecoverSE rerun.
#   - NO PT-vs-HM hypothesis testing in this script.
#   - NO new SE clustering/subtyping.
#   - Patient remains the biological unit for patient-level summaries.
#   - SE composition is treated as compositional data using CLR/Aitchison.
#   - Prevalence and completeness thresholds are exported as sensitivities;
#     this script does NOT choose a final biological threshold.
#
# INPUT
#   ./SE_metastasis/results/01_panCancer_LM/M1_SE_recovery/<Cancer>/
#       <Cancer>_cell_metadata_with_SE_recovery.tsv.gz
#
# Spatial EcoTyper reference:
#   <R library>/SpatialEcoTyper/extdata/SE_CellStates.rds
#
# OUTPUT ROOT
#   ./SE_metastasis/results/01_panCancer_LM/M2_SE_landscape/
#
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET",
  "HCC", "ICC", "Normal"
)

METASTATIC_ORIGIN_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

FINAL_SES <- paste0("SE", 1:9)

SE_LINEAGES <- c(
  "B", "Plasma",
  "CD4T", "CD8T", "NK",
  "DC", "Macrophage",
  "Fibroblast", "Endothelial"
)

EXPECTED_SPATIALECOTYPER_VERSION <- "1.0.3"
STRICT_VERSION <- TRUE

# Count-level pseudocount used before closure + CLR.
# Kept small relative to observed SE cell counts.
CLR_PSEUDOCOUNT <- 0.5

# Sensitivity thresholds only. No final threshold is selected here.
PREVALENCE_FRACTION_THRESHOLDS <- c(0, 0.01, 0.05)
COMPLETENESS_CELL_THRESHOLDS <- c(1L, 3L, 5L)

# Exploratory PCA QC flag only; samples are NOT deleted from master tables.
PCA_MIN_RECOVERED_CELLS <- 20L

# Stable colors / shapes for draft plots.
STATUS_COLORS <- c(
  PT = "#4E79A7",
  HM = "#E15759",
  PN = "#59A14F",
  NT = "#9C9C9C"
)

CANCER_SHAPES <- c(
  CRC = 16,
  PDAC = 17,
  GC = 15,
  UVM = 18,
  LUAD = 8,
  TNBC = 3,
  PNET = 7,
  SINET = 4,
  HCC = 0,
  ICC = 1,
  Normal = 2
)


# -----------------------------------------------------------------------------
# 1. PACKAGES
# -----------------------------------------------------------------------------

required_pkgs <- c(
  "SpatialEcoTyper",
  "data.table",
  "ggplot2"
)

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
  library(ggplot2)
})

installed_se_version <- as.character(
  utils::packageVersion("SpatialEcoTyper")
)

if (
  STRICT_VERSION &&
  installed_se_version != EXPECTED_SPATIALECOTYPER_VERSION
) {
  stop(
    "SpatialEcoTyper version mismatch.\n",
    "Expected: ", EXPECTED_SPATIALECOTYPER_VERSION, "\n",
    "Installed: ", installed_se_version, "\n",
    "Stopped to keep M2 reference architecture consistent with M1."
  )
}


# -----------------------------------------------------------------------------
# 2. PATHS
# -----------------------------------------------------------------------------

m1_root <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M1_SE_recovery"
)

m2_root <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M2_SE_landscape"
)

m21_dir <- file.path(m2_root, "M2_1_quantification")
m22_dir <- file.path(m2_root, "M2_2_landscape")
m23_dir <- file.path(m2_root, "M2_3_ecological_space")
plot_dir <- file.path(m2_root, "plots")
report_dir <- file.path(project_dir, "reports")

for (d in c(
  m2_root, m21_dir, m22_dir, m23_dir,
  plot_dir, report_dir
)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

report_file <- file.path(
  report_dir,
  "M2_1_2_3_panCancer_SE_landscape_report.txt"
)


# -----------------------------------------------------------------------------
# 3. HELPERS
# -----------------------------------------------------------------------------

msg <- function(...) {
  cat(
    paste0(...),
    "\n"
  )
}

collapse_unique <- function(x) {
  x <- unique(
    as.character(
      x[!is.na(x)]
    )
  )
  x <- x[nzchar(x)]
  if (length(x) == 0) {
    return(NA_character_)
  }
  paste(
    sort(x),
    collapse = ";"
  )
}

closure <- function(x) {
  s <- sum(x)
  if (!is.finite(s) || s <= 0) {
    return(rep(NA_real_, length(x)))
  }
  x / s
}

clr_transform <- function(counts, pseudocount = 0.5) {
  z <- counts + pseudocount
  p <- z / sum(z)
  lp <- log(p)
  lp - mean(lp)
}

aitchison_center_from_clr <- function(clr_vec) {
  z <- exp(clr_vec)
  z / sum(z)
}

shannon_diversity <- function(p) {
  p <- p[is.finite(p) & p > 0]
  if (length(p) == 0) {
    return(NA_real_)
  }
  -sum(p * log(p))
}

simpson_diversity <- function(p) {
  p <- p[is.finite(p) & p > 0]
  if (length(p) == 0) {
    return(NA_real_)
  }
  1 - sum(p^2)
}

safe_median <- function(x) {
  if (length(x) == 0 || all(is.na(x))) {
    return(NA_real_)
  }
  # data.table >= 1.18 requires each grouped result column to have
  # exactly the same type across groups. median(integer_vector) may
  # return integer for some groups and double for others, so force
  # a stable double return type.
  as.numeric(
    stats::median(
      x,
      na.rm = TRUE
    )
  )
}

safe_mean <- function(x) {
  if (length(x) == 0 || all(is.na(x))) {
    return(NA_real_)
  }
  mean(
    x,
    na.rm = TRUE
  )
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) {
    return(NA_real_)
  }
  stats::sd(x)
}

write_tsv <- function(x, path) {
  fwrite(
    x,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
}

write_tsvgz <- function(x, path) {
  fwrite(
    x,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA",
    compress = "gzip"
  )
}

save_plot <- function(
  p,
  basename,
  width,
  height,
  dpi = 320
) {
  ggsave(
    file.path(
      plot_dir,
      paste0(basename, ".pdf")
    ),
    p,
    width = width,
    height = height,
    bg = "white",
    useDingbats = FALSE
  )

  ggsave(
    file.path(
      plot_dir,
      paste0(basename, ".png")
    ),
    p,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
}


# -----------------------------------------------------------------------------
# 4. OFFICIAL SPATIAL ECOTYPER REFERENCE STATE ARCHITECTURE
# -----------------------------------------------------------------------------

msg(
  "Reading official Spatial EcoTyper SE-specific state architecture ..."
)

state_file <- file.path(
  system.file(
    "extdata",
    package = "SpatialEcoTyper"
  ),
  "SE_CellStates.rds"
)

if (!file.exists(state_file)) {
  stop(
    "Official SE_CellStates.rds not found: ",
    state_file
  )
}

states <- as.character(
  readRDS(state_file)
)

reference_states <- data.table(
  StateKey = states
)

reference_states[
  ,
  InitSE := sub(
    "_.*$",
    "",
    StateKey
  )
]

reference_states[
  ,
  CellType := sub(
    "^[^_]+_",
    "",
    StateKey
  )
]

# Same mapping already audited in M1.4.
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

reference_states[
  ,
  FinalSE := unname(
    semap[InitSE]
  )
]

reference_states <- reference_states[
  FinalSE %in% FINAL_SES
]

setorder(
  reference_states,
  FinalSE,
  CellType
)

if (nrow(reference_states) != 38L) {
  warning(
    "Expected 38 official SE-specific states, observed ",
    nrow(reference_states),
    ". Inspect the reference file before interpretation."
  )
}

reference_se_lineages <- reference_states[
  ,
  .(
    nExpectedLineages = uniqueN(CellType),
    ExpectedLineages = paste(
      sort(
        unique(CellType)
      ),
      collapse = ";"
    ),
    ExpectedStateKeys = paste(
      sort(
        unique(StateKey)
      ),
      collapse = ";"
    )
  ),
  by = FinalSE
]

reference_se_lineages[
  ,
  SEOrder := match(
    FinalSE,
    FINAL_SES
  )
]

setorder(
  reference_se_lineages,
  SEOrder
)

write_tsv(
  reference_states,
  file.path(
    m21_dir,
    "M2_1_reference_SE_specific_states.tsv"
  )
)

write_tsv(
  reference_se_lineages,
  file.path(
    m21_dir,
    "M2_1_reference_SE_lineages.tsv"
  )
)


# -----------------------------------------------------------------------------
# 5. READ ALL FINAL M1 CELL-LEVEL METADATA
# -----------------------------------------------------------------------------

msg(
  "Reading M1 recovery metadata across all cohorts ..."
)

cell_list <- vector(
  "list",
  length(CANCERS)
)

names(cell_list) <- CANCERS

for (cancer in CANCERS) {

  f <- file.path(
    m1_root,
    cancer,
    paste0(
      cancer,
      "_cell_metadata_with_SE_recovery.tsv.gz"
    )
  )

  if (!file.exists(f)) {
    stop(
      "Required M1 file not found: ",
      f
    )
  }

  msg(
    "  ",
    cancer
  )

  z <- fread(
    f,
    data.table = TRUE,
    showProgress = FALSE,
    na.strings = c(
      "NA",
      ""
    )
  )

  required_cols <- c(
    "CellID",
    "PatientID",
    "SampleID",
    "CancerType",
    "DiseaseStatus",
    "SE_eligible",
    "SpatialEcoTyperCellType",
    "InitSE",
    "SE",
    "PredScore"
  )

  miss <- setdiff(
    required_cols,
    names(z)
  )

  if (length(miss) > 0) {
    stop(
      cancer,
      " missing columns: ",
      paste(
        miss,
        collapse = ", "
      )
    )
  }

  if (!"TissueSite" %in% names(z)) {
    z[
      ,
      TissueSite := NA_character_
    ]
  }

  if (!"Dataset" %in% names(z)) {
    z[
      ,
      Dataset := NA_character_
    ]
  }

  if (!"Study_accession" %in% names(z)) {
    z[
      ,
      Study_accession := NA_character_
    ]
  }

  z[
    ,
    FinalSESpecific := SE %in% FINAL_SES
  ]

  cell_list[[cancer]] <- z
}

cell <- rbindlist(
  cell_list,
  use.names = TRUE,
  fill = TRUE
)

rm(cell_list)
invisible(gc())

if (anyDuplicated(cell$CellID)) {
  stop(
    "Duplicated CellID after merging cancer cohorts."
  )
}

msg(
  "Merged cells: ",
  format(
    nrow(cell),
    big.mark = ","
  )
)


# =============================================================================
# M2.1 — MASTER QUANTIFICATION
# =============================================================================


# -----------------------------------------------------------------------------
# 6. SAMPLE-LEVEL KEYS AND QC TOTALS
# -----------------------------------------------------------------------------

msg(
  "M2.1: building sample-level SE master table ..."
)

sample_key <- cell[
  ,
  .(
    Dataset = collapse_unique(Dataset),
    Study_accession = collapse_unique(
      Study_accession
    ),
    PatientID = collapse_unique(
      PatientID
    ),
    CancerType = collapse_unique(
      CancerType
    ),
    TissueSite = collapse_unique(
      TissueSite
    ),
    DiseaseStatus = collapse_unique(
      DiseaseStatus
    )
  ),
  by = SampleID
]

bad_sample_meta <- sample_key[
  grepl(
    ";",
    PatientID,
    fixed = TRUE
  ) |
    grepl(
      ";",
      CancerType,
      fixed = TRUE
    ) |
    grepl(
      ";",
      DiseaseStatus,
      fixed = TRUE
    )
]

if (nrow(bad_sample_meta) > 0) {
  warning(
    "Some SampleIDs map to multiple PatientID/CancerType/DiseaseStatus values. ",
    "Inspect M2 report."
  )
}

sample_qc <- cell[
  ,
  .(
    nTotalCells = .N,
    nEligibleCells = sum(
      SE_eligible == TRUE,
      na.rm = TRUE
    ),
    nRecoveredSE = sum(
      FinalSESpecific,
      na.rm = TRUE
    ),
    nFinalNonSE_eligible = sum(
      SE_eligible == TRUE &
        SE == "NonSE",
      na.rm = TRUE
    ),
    nEligibleLineages = uniqueN(
      SpatialEcoTyperCellType[
        SE_eligible == TRUE &
          SpatialEcoTyperCellType %in% SE_LINEAGES
      ]
    ),
    nRecoveredLineages = uniqueN(
      SpatialEcoTyperCellType[
        FinalSESpecific == TRUE
      ]
    ),
    MedianPredScore_eligible = safe_median(
      PredScore[
        SE_eligible == TRUE
      ]
    ),
    MedianPredScore_recovered = safe_median(
      PredScore[
        FinalSESpecific == TRUE
      ]
    )
  ),
  by = SampleID
]

sample_qc[
  ,
  `:=`(
    EligiblePct = 100 *
      nEligibleCells /
      nTotalCells,
    RecoveryPctAmongEligible = data.table::fifelse(
      nEligibleCells > 0,
      100 *
        nRecoveredSE /
        nEligibleCells,
      NA_real_
    )
  )
]

sample_qc <- merge(
  sample_key,
  sample_qc,
  by = "SampleID",
  all = TRUE,
  sort = FALSE
)

write_tsv(
  sample_qc,
  file.path(
    m21_dir,
    "M2_1_sample_QC.tsv"
  )
)


# -----------------------------------------------------------------------------
# 7. SAMPLE x SE COUNTS
# -----------------------------------------------------------------------------

sample_se_counts <- cell[
  FinalSESpecific == TRUE,
  .(
    nSECells = .N
  ),
  by = .(
    SampleID,
    SE
  )
]

sample_grid <- CJ(
  SampleID = sample_qc$SampleID,
  SE = FINAL_SES,
  unique = TRUE
)

sample_se <- merge(
  sample_grid,
  sample_se_counts,
  by = c(
    "SampleID",
    "SE"
  ),
  all.x = TRUE,
  sort = FALSE
)

sample_se[
  is.na(nSECells),
  nSECells := 0L
]

sample_se <- merge(
  sample_se,
  sample_qc,
  by = "SampleID",
  all.x = TRUE,
  sort = FALSE
)

sample_se[
  ,
  `:=`(
    Fraction_amongRecoveredSE =
      data.table::fifelse(
        nRecoveredSE > 0,
        nSECells /
          nRecoveredSE,
        NA_real_
      ),
    Occupancy_amongEligible =
      data.table::fifelse(
        nEligibleCells > 0,
        nSECells /
          nEligibleCells,
        NA_real_
      ),
    Fraction_allCells =
      data.table::fifelse(
        nTotalCells > 0,
        nSECells /
          nTotalCells,
        NA_real_
      )
  )
]

# CLR: calculate across all 9 SEs within each sample.
sample_se[
  ,
  c(
    "PseudoComposition",
    "CLR"
  ) := {

    ord <- match(
      FINAL_SES,
      SE
    )

    counts <- nSECells[ord]

    clr <- clr_transform(
      counts,
      pseudocount = CLR_PSEUDOCOUNT
    )

    pseudo_comp <- closure(
      counts +
        CLR_PSEUDOCOUNT
    )

    inv <- match(
      SE,
      FINAL_SES
    )

    list(
      pseudo_comp[inv],
      clr[inv]
    )

  },
  by = SampleID
]

sample_se[
  ,
  SEOrder := match(
    SE,
    FINAL_SES
  )
]

setorder(
  sample_se,
  CancerType,
  DiseaseStatus,
  PatientID,
  SampleID,
  SEOrder
)

sample_se_master_file <- file.path(
  m21_dir,
  "M2_1_sample_SE_master_long.tsv.gz"
)

write_tsvgz(
  sample_se,
  sample_se_master_file
)


# -----------------------------------------------------------------------------
# 8. SAMPLE MATRICES
# -----------------------------------------------------------------------------

sample_fraction_matrix <- dcast(
  sample_se,
  Dataset +
    Study_accession +
    PatientID +
    SampleID +
    CancerType +
    TissueSite +
    DiseaseStatus +
    nTotalCells +
    nEligibleCells +
    nRecoveredSE +
    RecoveryPctAmongEligible ~ SE,
  value.var = "Fraction_amongRecoveredSE"
)

sample_occupancy_matrix <- dcast(
  sample_se,
  Dataset +
    Study_accession +
    PatientID +
    SampleID +
    CancerType +
    TissueSite +
    DiseaseStatus +
    nTotalCells +
    nEligibleCells +
    nRecoveredSE +
    RecoveryPctAmongEligible ~ SE,
  value.var = "Occupancy_amongEligible"
)

sample_clr_matrix <- dcast(
  sample_se,
  Dataset +
    Study_accession +
    PatientID +
    SampleID +
    CancerType +
    TissueSite +
    DiseaseStatus +
    nTotalCells +
    nEligibleCells +
    nRecoveredSE +
    RecoveryPctAmongEligible ~ SE,
  value.var = "CLR"
)

write_tsv(
  sample_fraction_matrix,
  file.path(
    m21_dir,
    "M2_1_sample_SE_matrix_fraction.tsv"
  )
)

write_tsv(
  sample_occupancy_matrix,
  file.path(
    m21_dir,
    "M2_1_sample_SE_matrix_occupancy.tsv"
  )
)

write_tsv(
  sample_clr_matrix,
  file.path(
    m21_dir,
    "M2_1_sample_SE_matrix_CLR.tsv"
  )
)


# -----------------------------------------------------------------------------
# 9. PATIENT-STATUS LEVEL
#
# Important:
#   Patient-level CLR = equal-weight mean of sample-level CLR coordinates.
#   This is the Aitchison-geometric aggregation of replicate samples.
#
#   Descriptive Fraction_arithmetic is also retained for easy interpretation.
# -----------------------------------------------------------------------------

msg(
  "M2.1: building patient-status level SE table ..."
)

patient_se <- sample_se[
  ,
  .(
    nSamples = uniqueN(
      SampleID
    ),
    SampleIDs = collapse_unique(
      SampleID
    ),
    Dataset = collapse_unique(
      Dataset
    ),
    Study_accession = collapse_unique(
      Study_accession
    ),
    TissueSite = collapse_unique(
      TissueSite
    ),
    nTotalCells_sum = sum(
      nTotalCells
    ),
    nEligibleCells_sum = sum(
      nEligibleCells
    ),
    nRecoveredSE_sum = sum(
      nRecoveredSE
    ),
    RecoveryPctAmongEligible_mean = mean(
      unique(
        data.table(
          SampleID,
          RecoveryPctAmongEligible
        )
      )$RecoveryPctAmongEligible,
      na.rm = TRUE
    ),
    Fraction_arithmetic = safe_mean(
      Fraction_amongRecoveredSE
    ),
    Occupancy_arithmetic = safe_mean(
      Occupancy_amongEligible
    ),
    CLR = safe_mean(
      CLR
    )
  ),
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus,
    SE
  )
]

# Recover Aitchison-center composition from the mean CLR.
patient_se[
  ,
  AitchisonCenterFraction := {

    ord <- match(
      FINAL_SES,
      SE
    )

    clr_vec <- CLR[ord]

    cen <- aitchison_center_from_clr(
      clr_vec
    )

    inv <- match(
      SE,
      FINAL_SES
    )

    cen[inv]

  },
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus
  )
]

patient_se[
  ,
  PatientStatusID := paste(
    CancerType,
    PatientID,
    DiseaseStatus,
    sep = "::"
  )
]

patient_se[
  ,
  SEOrder := match(
    SE,
    FINAL_SES
  )
]

setorder(
  patient_se,
  CancerType,
  DiseaseStatus,
  PatientID,
  SEOrder
)

patient_se_master_file <- file.path(
  m21_dir,
  "M2_1_patient_SE_master_long.tsv.gz"
)

write_tsvgz(
  patient_se,
  patient_se_master_file
)

patient_clr_matrix <- dcast(
  patient_se,
  CancerType +
    PatientID +
    DiseaseStatus +
    PatientStatusID +
    nSamples +
    SampleIDs +
    TissueSite +
    RecoveryPctAmongEligible_mean ~ SE,
  value.var = "CLR"
)

patient_fraction_matrix <- dcast(
  patient_se,
  CancerType +
    PatientID +
    DiseaseStatus +
    PatientStatusID +
    nSamples +
    SampleIDs +
    TissueSite +
    RecoveryPctAmongEligible_mean ~ SE,
  value.var = "Fraction_arithmetic"
)

patient_center_matrix <- dcast(
  patient_se,
  CancerType +
    PatientID +
    DiseaseStatus +
    PatientStatusID +
    nSamples +
    SampleIDs +
    TissueSite +
    RecoveryPctAmongEligible_mean ~ SE,
  value.var = "AitchisonCenterFraction"
)

write_tsv(
  patient_clr_matrix,
  file.path(
    m21_dir,
    "M2_1_patient_SE_matrix_CLR.tsv"
  )
)

write_tsv(
  patient_fraction_matrix,
  file.path(
    m21_dir,
    "M2_1_patient_SE_matrix_fraction_arithmetic.tsv"
  )
)

write_tsv(
  patient_center_matrix,
  file.path(
    m21_dir,
    "M2_1_patient_SE_matrix_AitchisonCenter.tsv"
  )
)


# =============================================================================
# M2.2 — PREVALENCE / COMPLETENESS / DIVERSITY
# =============================================================================


# -----------------------------------------------------------------------------
# 10. SAMPLE x SE x LINEAGE STATE COUNTS FOR COMPLETENESS
# -----------------------------------------------------------------------------

msg(
  "M2.2: calculating SE state completeness ..."
)

sample_state_counts <- cell[
  FinalSESpecific == TRUE,
  .(
    nStateCells = .N
  ),
  by = .(
    SampleID,
    SE,
    SpatialEcoTyperCellType
  )
]

# Expand each sample to all official final-SE x expected-lineage pairs.
# Avoid merge(by = NULL), which is not supported by recent data.table versions.
reference_expected <- unique(
  reference_states[
    ,
    .(
      SE = FinalSE,
      SpatialEcoTyperCellType = CellType
    )
  ]
)

expected_grid <- data.table::CJ(
  SampleID = unique(sample_se$SampleID),
  RefIndex = seq_len(nrow(reference_expected)),
  unique = TRUE
)

expected_grid[
  ,
  `:=`(
    SE = reference_expected$SE[RefIndex],
    SpatialEcoTyperCellType =
      reference_expected$SpatialEcoTyperCellType[RefIndex]
  )
]

expected_grid[
  ,
  RefIndex := NULL
]

sample_state_complete <- merge(
  expected_grid,
  sample_state_counts,
  by = c(
    "SampleID",
    "SE",
    "SpatialEcoTyperCellType"
  ),
  all.x = TRUE,
  sort = FALSE
)

sample_state_complete[
  is.na(nStateCells),
  nStateCells := 0L
]

# Add sample metadata.
sample_state_complete <- merge(
  sample_state_complete,
  sample_qc[
    ,
    .(
      SampleID,
      Dataset,
      Study_accession,
      PatientID,
      CancerType,
      TissueSite,
      DiseaseStatus
    )
  ],
  by = "SampleID",
  all.x = TRUE,
  sort = FALSE
)

# Long presence table for all sensitivity thresholds.
completeness_presence <- rbindlist(
  lapply(
    COMPLETENESS_CELL_THRESHOLDS,
    function(thr) {
      sample_state_complete[
        ,
        .(
          SampleID,
          Dataset,
          Study_accession,
          PatientID,
          CancerType,
          TissueSite,
          DiseaseStatus,
          SE,
          SpatialEcoTyperCellType,
          nStateCells,
          MinCellsThreshold = thr,
          StateObserved = nStateCells >= thr
        )
      ]
    }
  ),
  use.names = TRUE
)

write_tsvgz(
  completeness_presence,
  file.path(
    m22_dir,
    "M2_2_sample_SE_expected_state_presence.tsv.gz"
  )
)

sample_completeness <- completeness_presence[
  ,
  .(
    nExpectedLineages = .N,
    nObservedLineages = sum(
      StateObserved
    ),
    Completeness = mean(
      StateObserved
    ),
    ObservedLineages = paste(
      sort(
        SpatialEcoTyperCellType[
          StateObserved == TRUE
        ]
      ),
      collapse = ";"
    )
  ),
  by = .(
    SampleID,
    Dataset,
    Study_accession,
    PatientID,
    CancerType,
    TissueSite,
    DiseaseStatus,
    SE,
    MinCellsThreshold
  )
]

sample_completeness <- merge(
  sample_completeness,
  sample_se[
    ,
    .(
      SampleID,
      SE,
      nSECells,
      Fraction_amongRecoveredSE,
      Occupancy_amongEligible
    )
  ],
  by = c(
    "SampleID",
    "SE"
  ),
  all.x = TRUE,
  sort = FALSE
)

write_tsv(
  sample_completeness,
  file.path(
    m22_dir,
    "M2_2_sample_SE_completeness_long.tsv"
  )
)

# Patient-equal completeness:
# first average replicate samples within patient/status, then average patients.
patient_completeness <- sample_completeness[
  ,
  .(
    nSamples = uniqueN(SampleID),
    MeanSampleCompleteness = safe_mean(Completeness),
    MedianSampleCompleteness = safe_median(Completeness),
    MeanSEFraction = safe_mean(Fraction_amongRecoveredSE),
    MeanSEOccupancy = safe_mean(Occupancy_amongEligible)
  ),
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus,
    TissueSite,
    SE,
    MinCellsThreshold
  )
]

group_completeness <- patient_completeness[
  ,
  .(
    nPatients = uniqueN(PatientID),
    MeanPatientCompleteness = safe_mean(MeanSampleCompleteness),
    MedianPatientCompleteness = safe_median(MeanSampleCompleteness),
    SDPatientCompleteness = safe_sd(MeanSampleCompleteness),
    MeanPatientSEFraction = safe_mean(MeanSEFraction)
  ),
  by = .(
    CancerType,
    DiseaseStatus,
    TissueSite,
    SE,
    MinCellsThreshold
  )
]

write_tsv(
  patient_completeness,
  file.path(
    m22_dir,
    "M2_2_patient_SE_completeness_long.tsv"
  )
)

write_tsv(
  group_completeness,
  file.path(
    m22_dir,
    "M2_2_group_SE_completeness.tsv"
  )
)


# -----------------------------------------------------------------------------
# 11. SAMPLE DIVERSITY METRICS
# -----------------------------------------------------------------------------

msg(
  "M2.2: calculating sample SE diversity ..."
)

sample_diversity <- sample_se[
  ,
  {

    ord <- match(
      FINAL_SES,
      SE
    )

    p <- Fraction_amongRecoveredSE[ord]
    names(p) <- FINAL_SES

    if (
      all(
        is.na(p)
      )
    ) {
      list(
        Shannon = NA_real_,
        ShannonNormalized = NA_real_,
        EffectiveNumberSE = NA_real_,
        Simpson = NA_real_,
        Richness_any = NA_integer_,
        Richness_1pct = NA_integer_,
        Richness_5pct = NA_integer_,
        DominantSE = NA_character_,
        DominantFraction = NA_real_,
        Top2Fraction = NA_real_
      )
    } else {

      p[
        is.na(p)
      ] <- 0

      H <- shannon_diversity(
        p
      )

      ordp <- order(
        p,
        decreasing = TRUE
      )

      list(
        Shannon = H,
        ShannonNormalized = H /
          log(
            length(
              FINAL_SES
            )
          ),
        EffectiveNumberSE = exp(H),
        Simpson = simpson_diversity(
          p
        ),
        Richness_any = sum(
          p > 0
        ),
        Richness_1pct = sum(
          p >= 0.01
        ),
        Richness_5pct = sum(
          p >= 0.05
        ),
        DominantSE = names(p)[
          which.max(p)
        ],
        DominantFraction = max(
          p
        ),
        Top2Fraction = sum(
          p[
            ordp[
              seq_len(
                min(
                  2,
                  length(ordp)
                )
              )
            ]
          ]
        )
      )
    }

  },
  by = .(
    SampleID,
    Dataset,
    Study_accession,
    PatientID,
    CancerType,
    TissueSite,
    DiseaseStatus,
    nTotalCells,
    nEligibleCells,
    nRecoveredSE,
    RecoveryPctAmongEligible
  )
]

write_tsv(
  sample_diversity,
  file.path(
    m22_dir,
    "M2_2_sample_SE_diversity.tsv"
  )
)


# -----------------------------------------------------------------------------
# 12. PATIENT DIVERSITY
# Use Aitchison-center composition for formal compositional diversity summary.
# Arithmetic composition remains available in M2.1.
# -----------------------------------------------------------------------------

msg(
  "M2.2: calculating patient SE diversity ..."
)

patient_diversity <- patient_se[
  ,
  {

    ord <- match(
      FINAL_SES,
      SE
    )

    p <- AitchisonCenterFraction[ord]
    names(p) <- FINAL_SES

    H <- shannon_diversity(
      p
    )

    ordp <- order(
      p,
      decreasing = TRUE
    )

    list(
      Shannon = H,
      ShannonNormalized = H /
        log(
          length(
            FINAL_SES
          )
        ),
      EffectiveNumberSE = exp(H),
      Simpson = simpson_diversity(
        p
      ),
      Richness_1pct = sum(
        p >= 0.01
      ),
      Richness_5pct = sum(
        p >= 0.05
      ),
      DominantSE = names(p)[
        which.max(p)
      ],
      DominantFraction = max(
        p
      ),
      Top2Fraction = sum(
        p[
          ordp[
            seq_len(
              min(
                2,
                length(ordp)
              )
            )
          ]
        ]
      )
    )

  },
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus,
    PatientStatusID,
    nSamples,
    SampleIDs,
    TissueSite,
    RecoveryPctAmongEligible_mean
  )
]

write_tsv(
  patient_diversity,
  file.path(
    m22_dir,
    "M2_2_patient_SE_diversity.tsv"
  )
)


# -----------------------------------------------------------------------------
# 13. PATIENT-LEVEL PREVALENCE SENSITIVITY
#
# Presence is defined on patient-level Aitchison-center fraction:
#   threshold 0     => > 0
#   threshold 0.01  => >= 1%
#   threshold 0.05  => >= 5%
#
# Note:
#   With CLR pseudocount, AitchisonCenterFraction is always >0.
#   Therefore prevalence must use the descriptive arithmetic patient fraction,
#   which preserves true observed zeros.
# -----------------------------------------------------------------------------

msg(
  "M2.2: calculating patient-level SE prevalence ..."
)

patient_presence_long <- rbindlist(
  lapply(
    PREVALENCE_FRACTION_THRESHOLDS,
    function(thr) {

      zz <- patient_se[
        ,
        .(
          CancerType,
          PatientID,
          DiseaseStatus,
          PatientStatusID,
          TissueSite,
          SE,
          Fraction_arithmetic,
          ThresholdFraction = thr
        )
      ]

      if (thr == 0) {
        zz[
          ,
          Present := is.finite(
            Fraction_arithmetic
          ) &
            Fraction_arithmetic > 0
        ]
      } else {
        zz[
          ,
          Present := is.finite(
            Fraction_arithmetic
          ) &
            Fraction_arithmetic >= thr
        ]
      }

      zz
    }
  ),
  use.names = TRUE
)

prevalence_group <- patient_presence_long[
  ,
  .(
    nPatients = uniqueN(
      PatientID
    ),
    nPresentPatients = sum(
      Present
    ),
    Prevalence = mean(
      Present
    ),
    MeanPatientFraction = safe_mean(
      Fraction_arithmetic
    ),
    MedianPatientFraction = safe_median(
      Fraction_arithmetic
    )
  ),
  by = .(
    CancerType,
    DiseaseStatus,
    TissueSite,
    SE,
    ThresholdFraction
  )
]

write_tsv(
  patient_presence_long,
  file.path(
    m22_dir,
    "M2_2_patient_SE_presence_sensitivity.tsv"
  )
)

write_tsv(
  prevalence_group,
  file.path(
    m22_dir,
    "M2_2_group_SE_prevalence.tsv"
  )
)


# -----------------------------------------------------------------------------
# 14. GROUP HETEROGENEITY / DIVERSITY SUMMARY
# Descriptive only; no significance tests here.
# -----------------------------------------------------------------------------

group_diversity_summary <- patient_diversity[
  ,
  .(
    nPatients = .N,
    MeanShannon = safe_mean(
      Shannon
    ),
    SDShannon = safe_sd(
      Shannon
    ),
    MedianShannon = safe_median(
      Shannon
    ),
    MeanEffectiveNumberSE = safe_mean(
      EffectiveNumberSE
    ),
    MeanDominantFraction = safe_mean(
      DominantFraction
    ),
    MeanTop2Fraction = safe_mean(
      Top2Fraction
    )
  ),
  by = .(
    CancerType,
    DiseaseStatus,
    TissueSite
  )
]

write_tsv(
  group_diversity_summary,
  file.path(
    m22_dir,
    "M2_2_group_diversity_summary.tsv"
  )
)


# =============================================================================
# M2.3 — CLR / AITCHISON ECOLOGICAL SPACE
# =============================================================================


# -----------------------------------------------------------------------------
# 15. SAMPLE-LEVEL PCA — ALL 100 SAMPLES
# -----------------------------------------------------------------------------

msg(
  "M2.3: sample-level CLR PCA across all samples ..."
)

sample_meta_pca <- unique(
  sample_se[
    ,
    .(
      SampleID,
      Dataset,
      Study_accession,
      PatientID,
      CancerType,
      TissueSite,
      DiseaseStatus,
      nTotalCells,
      nEligibleCells,
      nRecoveredSE,
      RecoveryPctAmongEligible
    )
  ]
)

sample_clr_wide <- dcast(
  sample_se,
  SampleID ~ SE,
  value.var = "CLR"
)

sample_clr_wide <- sample_clr_wide[
  match(
    sample_meta_pca$SampleID,
    SampleID
  )
]

if (!identical(
  sample_clr_wide$SampleID,
  sample_meta_pca$SampleID
)) {
  stop(
    "Sample CLR matrix and metadata are not aligned."
  )
}

sample_clr_numeric <- as.matrix(
  sample_clr_wide[
    ,
    ..FINAL_SES
  ]
)

rownames(
  sample_clr_numeric
) <- sample_clr_wide$SampleID

sample_pca <- prcomp(
  sample_clr_numeric,
  center = TRUE,
  scale. = FALSE
)

sample_pca_scores <- data.table(
  SampleID = rownames(
    sample_pca$x
  ),
  PC1 = sample_pca$x[
    ,
    1
  ],
  PC2 = sample_pca$x[
    ,
    2
  ],
  PC3 = sample_pca$x[
    ,
    3
  ]
)

sample_pca_scores <- merge(
  sample_meta_pca,
  sample_pca_scores,
  by = "SampleID",
  all.x = TRUE,
  sort = FALSE
)

sample_pca_scores[
  ,
  PCA_QC_pass := nRecoveredSE >=
    PCA_MIN_RECOVERED_CELLS
]

sample_pca_loadings <- data.table(
  SE = rownames(
    sample_pca$rotation
  ),
  PC1 = sample_pca$rotation[
    ,
    1
  ],
  PC2 = sample_pca$rotation[
    ,
    2
  ],
  PC3 = sample_pca$rotation[
    ,
    3
  ]
)

sample_pca_variance <- data.table(
  PC = paste0(
    "PC",
    seq_along(
      sample_pca$sdev
    )
  ),
  VarianceExplained = sample_pca$sdev^2 /
    sum(
      sample_pca$sdev^2
    )
)

write_tsv(
  sample_pca_scores,
  file.path(
    m23_dir,
    "M2_3_sample_PCA_scores_all100.tsv"
  )
)

write_tsv(
  sample_pca_loadings,
  file.path(
    m23_dir,
    "M2_3_sample_PCA_loadings_all100.tsv"
  )
)

write_tsv(
  sample_pca_variance,
  file.path(
    m23_dir,
    "M2_3_sample_PCA_variance_all100.tsv"
  )
)

# Sample Aitchison distance = Euclidean distance in CLR space.
sample_aitchison <- as.matrix(
  stats::dist(
    sample_clr_numeric,
    method = "euclidean"
  )
)

sample_aitchison_dt <- data.table(
  SampleID = rownames(
    sample_aitchison
  )
)

sample_aitchison_dt <- cbind(
  sample_aitchison_dt,
  as.data.table(
    sample_aitchison
  )
)

write_tsv(
  sample_aitchison_dt,
  file.path(
    m23_dir,
    "M2_3_sample_Aitchison_distance_all100.tsv"
  )
)


# -----------------------------------------------------------------------------
# 16. PATIENT-LEVEL CORE PT/HM PCA
# -----------------------------------------------------------------------------

msg(
  "M2.3: patient-level CLR PCA for metastatic-origin PT/HM cohorts ..."
)

core_patient <- patient_se[
  CancerType %in%
    METASTATIC_ORIGIN_CANCERS &
    DiseaseStatus %in%
    c(
      "PT",
      "HM"
    )
]

core_meta <- unique(
  core_patient[
    ,
    .(
      PatientStatusID,
      CancerType,
      PatientID,
      DiseaseStatus,
      nSamples,
      SampleIDs,
      TissueSite,
      RecoveryPctAmongEligible_mean
    )
  ]
)

core_clr_wide <- dcast(
  core_patient,
  PatientStatusID ~ SE,
  value.var = "CLR"
)

core_clr_wide <- core_clr_wide[
  match(
    core_meta$PatientStatusID,
    PatientStatusID
  )
]

if (!identical(
  core_clr_wide$PatientStatusID,
  core_meta$PatientStatusID
)) {
  stop(
    "Patient CLR matrix and metadata are not aligned."
  )
}

core_clr_numeric <- as.matrix(
  core_clr_wide[
    ,
    ..FINAL_SES
  ]
)

rownames(
  core_clr_numeric
) <- core_clr_wide$PatientStatusID

core_pca <- prcomp(
  core_clr_numeric,
  center = TRUE,
  scale. = FALSE
)

core_pca_scores <- data.table(
  PatientStatusID = rownames(
    core_pca$x
  ),
  PC1 = core_pca$x[
    ,
    1
  ],
  PC2 = core_pca$x[
    ,
    2
  ],
  PC3 = core_pca$x[
    ,
    3
  ]
)

core_pca_scores <- merge(
  core_meta,
  core_pca_scores,
  by = "PatientStatusID",
  all.x = TRUE,
  sort = FALSE
)

core_pca_loadings <- data.table(
  SE = rownames(
    core_pca$rotation
  ),
  PC1 = core_pca$rotation[
    ,
    1
  ],
  PC2 = core_pca$rotation[
    ,
    2
  ],
  PC3 = core_pca$rotation[
    ,
    3
  ]
)

core_pca_variance <- data.table(
  PC = paste0(
    "PC",
    seq_along(
      core_pca$sdev
    )
  ),
  VarianceExplained = core_pca$sdev^2 /
    sum(
      core_pca$sdev^2
    )
)

write_tsv(
  core_pca_scores,
  file.path(
    m23_dir,
    "M2_3_patient_PCA_scores_core_PTHM.tsv"
  )
)

write_tsv(
  core_pca_loadings,
  file.path(
    m23_dir,
    "M2_3_patient_PCA_loadings_core_PTHM.tsv"
  )
)

write_tsv(
  core_pca_variance,
  file.path(
    m23_dir,
    "M2_3_patient_PCA_variance_core_PTHM.tsv"
  )
)

core_aitchison <- as.matrix(
  stats::dist(
    core_clr_numeric,
    method = "euclidean"
  )
)

core_aitchison_dt <- data.table(
  PatientStatusID = rownames(
    core_aitchison
  )
)

core_aitchison_dt <- cbind(
  core_aitchison_dt,
  as.data.table(
    core_aitchison
  )
)

write_tsv(
  core_aitchison_dt,
  file.path(
    m23_dir,
    "M2_3_patient_Aitchison_distance_core_PTHM.tsv"
  )
)


# -----------------------------------------------------------------------------
# 17. DESCRIPTIVE GROUP CENTROIDS + DISPERSION
# No formal convergence test yet.
# -----------------------------------------------------------------------------

msg(
  "M2.3: calculating descriptive group centroids and dispersion ..."
)

core_clr_long <- core_patient[
  ,
  .(
    CancerType,
    PatientID,
    DiseaseStatus,
    PatientStatusID,
    SE,
    CLR
  )
]

group_centroids <- core_clr_long[
  ,
  .(
    CentroidCLR = mean(
      CLR
    )
  ),
  by = .(
    CancerType,
    DiseaseStatus,
    SE
  )
]

core_with_centroid <- merge(
  core_clr_long,
  group_centroids,
  by = c(
    "CancerType",
    "DiseaseStatus",
    "SE"
  ),
  all.x = TRUE,
  sort = FALSE
)

patient_dist_to_group_centroid <- core_with_centroid[
  ,
  .(
    AitchisonDistanceToGroupCentroid = sqrt(
      sum(
        (
          CLR -
            CentroidCLR
        )^2
      )
    )
  ),
  by = .(
    CancerType,
    PatientID,
    DiseaseStatus,
    PatientStatusID
  )
]

group_dispersion <- patient_dist_to_group_centroid[
  ,
  .(
    nPatients = .N,
    MeanDistanceToCentroid = safe_mean(
      AitchisonDistanceToGroupCentroid
    ),
    MedianDistanceToCentroid = safe_median(
      AitchisonDistanceToGroupCentroid
    ),
    SDDistanceToCentroid = safe_sd(
      AitchisonDistanceToGroupCentroid
    )
  ),
  by = .(
    CancerType,
    DiseaseStatus
  )
]

write_tsv(
  group_centroids,
  file.path(
    m23_dir,
    "M2_3_group_CLR_centroids_core_PTHM.tsv"
  )
)

write_tsv(
  patient_dist_to_group_centroid,
  file.path(
    m23_dir,
    "M2_3_patient_distance_to_group_centroid.tsv"
  )
)

write_tsv(
  group_dispersion,
  file.path(
    m23_dir,
    "M2_3_group_Aitchison_dispersion_descriptive.tsv"
  )
)


# -----------------------------------------------------------------------------
# 18. PAIRED PT-HM CONNECTORS IN PCA SPACE
# Descriptive only.
# -----------------------------------------------------------------------------

paired_connector <- core_pca_scores[
  ,
  .(
    HasPT = any(
      DiseaseStatus == "PT"
    ),
    HasHM = any(
      DiseaseStatus == "HM"
    ),
    PT_PC1 = safe_mean(
      PC1[
        DiseaseStatus == "PT"
      ]
    ),
    PT_PC2 = safe_mean(
      PC2[
        DiseaseStatus == "PT"
      ]
    ),
    HM_PC1 = safe_mean(
      PC1[
        DiseaseStatus == "HM"
      ]
    ),
    HM_PC2 = safe_mean(
      PC2[
        DiseaseStatus == "HM"
      ]
    )
  ),
  by = .(
    CancerType,
    PatientID
  )
][
  HasPT == TRUE &
    HasHM == TRUE
]

write_tsv(
  paired_connector,
  file.path(
    m23_dir,
    "M2_3_paired_PT_HM_PCA_connectors.tsv"
  )
)


# =============================================================================
# DRAFT LANDSCAPE PLOTS
# =============================================================================


# -----------------------------------------------------------------------------
# 19. DRAFT PREVALENCE DOT PLOT
# Color = mean observed patient fraction
# Size  = prevalence using >=1% descriptive threshold
# -----------------------------------------------------------------------------

msg(
  "Creating M2.2 draft prevalence landscape plot ..."
)

prev_plot_dt <- prevalence_group[
  ThresholdFraction == 0.01 &
    (
      (
        CancerType %in%
          METASTATIC_ORIGIN_CANCERS &
          DiseaseStatus %in%
          c(
            "PT",
            "HM"
          )
      ) |
        (
          CancerType %in%
            c(
              "HCC",
              "ICC"
            ) &
            DiseaseStatus %in%
            c(
              "PT",
              "PN"
            )
        ) |
        (
          CancerType == "Normal" &
            DiseaseStatus == "NT" &
            TissueSite == "Liver"
        )
    )
]

prev_plot_dt[
  ,
  Group := paste(
    CancerType,
    DiseaseStatus,
    sep = "_"
  )
]

main_group_order <- c(
  as.vector(
    rbind(
      paste0(
        METASTATIC_ORIGIN_CANCERS,
        "_PT"
      ),
      paste0(
        METASTATIC_ORIGIN_CANCERS,
        "_HM"
      )
    )
  ),
  "HCC_PT",
  "HCC_PN",
  "ICC_PT",
  "ICC_PN",
  "Normal_NT"
)

prev_plot_dt[
  ,
  Group := factor(
    Group,
    levels = rev(
      main_group_order
    )
  )
]

prev_plot_dt[
  ,
  SE := factor(
    SE,
    levels = FINAL_SES
  )
]

p_prev <- ggplot(
  prev_plot_dt,
  aes(
    x = SE,
    y = Group
  )
) +
  geom_point(
    aes(
      size = Prevalence,
      color = MeanPatientFraction
    ),
    alpha = 0.9
  ) +
  scale_size_continuous(
    range = c(
      1,
      8
    ),
    limits = c(
      0,
      1
    ),
    labels = scales::percent_format(
      accuracy = 1
    ),
    name = "Patient prevalence\n(>=1% SE fraction)"
  ) +
  scale_color_gradient(
    low = "#F3F6FA",
    high = "#245A9B",
    labels = scales::percent_format(
      accuracy = 1
    ),
    name = "Mean patient\nSE fraction"
  ) +
  theme_bw(
    base_size = 10.5
  ) +
  theme(
    panel.grid.minor = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(
      face = "bold"
    ),
    plot.title = element_text(
      face = "bold"
    )
  ) +
  labs(
    title = "M2.2 draft: pan-cancer SE prevalence landscape",
    subtitle = "Descriptive patient-level prevalence; no significance testing."
  )

save_plot(
  p_prev,
  "M2_2_SE_prevalence_dotplot_draft",
  width = 9.2,
  height = 8.2
)


# -----------------------------------------------------------------------------
# 20. DRAFT CORE CLR-PCA
# -----------------------------------------------------------------------------

msg(
  "Creating M2.3 draft CLR-PCA plot ..."
)

pc1_pct <- 100 *
  core_pca_variance[
    PC == "PC1",
    VarianceExplained
  ]

pc2_pct <- 100 *
  core_pca_variance[
    PC == "PC2",
    VarianceExplained
  ]

p_pca <- ggplot() +
  geom_segment(
    data = paired_connector,
    aes(
      x = PT_PC1,
      y = PT_PC2,
      xend = HM_PC1,
      yend = HM_PC2
    ),
    color = "#B8B8B8",
    linewidth = 0.45,
    alpha = 0.75
  ) +
  geom_point(
    data = core_pca_scores,
    aes(
      x = PC1,
      y = PC2,
      color = DiseaseStatus,
      shape = CancerType
    ),
    size = 3.0,
    alpha = 0.88,
    stroke = 0.8
  ) +
  scale_color_manual(
    values = STATUS_COLORS[
      c(
        "PT",
        "HM"
      )
    ],
    drop = FALSE
  ) +
  scale_shape_manual(
    values = CANCER_SHAPES[
      METASTATIC_ORIGIN_CANCERS
    ],
    drop = FALSE
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(
      face = "bold"
    ),
    legend.position = "right"
  ) +
  labs(
    title = "M2.3 draft: patient-level SE ecological space",
    subtitle = "CLR-PCA; grey lines connect paired PT-HM patients. Descriptive landscape only.",
    x = sprintf(
      "PC1 (%.1f%%)",
      pc1_pct
    ),
    y = sprintf(
      "PC2 (%.1f%%)",
      pc2_pct
    ),
    color = "Status",
    shape = "Cancer type"
  )

save_plot(
  p_pca,
  "M2_3_CLR_PCA_core_PTHM_draft",
  width = 9.2,
  height = 7.2
)


# -----------------------------------------------------------------------------
# 21. DRAFT PATIENT DIVERSITY PLOT
# -----------------------------------------------------------------------------

msg(
  "Creating M2.2 draft diversity plot ..."
)

div_plot_dt <- patient_diversity[
  CancerType %in%
    METASTATIC_ORIGIN_CANCERS &
    DiseaseStatus %in%
    c(
      "PT",
      "HM"
    )
]

div_plot_dt[
  ,
  CancerType := factor(
    CancerType,
    levels = METASTATIC_ORIGIN_CANCERS
  )
]

p_div <- ggplot(
  div_plot_dt,
  aes(
    x = CancerType,
    y = ShannonNormalized,
    color = DiseaseStatus
  )
) +
  geom_point(
    position = position_jitterdodge(
      jitter.width = 0.12,
      dodge.width = 0.45
    ),
    size = 2.3,
    alpha = 0.8
  ) +
  stat_summary(
    aes(
      group = DiseaseStatus
    ),
    fun = mean,
    geom = "crossbar",
    width = 0.45,
    position = position_dodge(
      width = 0.45
    ),
    linewidth = 0.45,
    color = "#333333"
  ) +
  scale_color_manual(
    values = STATUS_COLORS[
      c(
        "PT",
        "HM"
      )
    ]
  ) +
  coord_cartesian(
    ylim = c(
      0,
      1
    )
  ) +
  theme_bw(
    base_size = 10.5
  ) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 30,
      hjust = 1
    )
  ) +
  labs(
    title = "M2.2 draft: within-patient SE compositional diversity",
    subtitle = "Normalized Shannon diversity; descriptive only.",
    x = NULL,
    y = "Normalized Shannon diversity",
    color = "Status"
  )

save_plot(
  p_div,
  "M2_2_SE_diversity_draft",
  width = 8.8,
  height = 5.6
)


# =============================================================================
# REPORT
# =============================================================================

msg(
  "Writing M2.1-M2.3 report ..."
)

n_patient_status <- uniqueN(
  patient_se$PatientStatusID
)

n_core_patient_status <- uniqueN(
  core_pca_scores$PatientStatusID
)

n_pairs <- nrow(
  paired_connector
)

reference_summary_text <- paste(
  capture.output(
    print(
      reference_se_lineages[
        ,
        .(
          FinalSE,
          nExpectedLineages,
          ExpectedLineages
        )
      ]
    )
  ),
  collapse = "\n"
)

sample_qc_summary <- sample_qc[
  ,
  .(
    nSamples = .N,
    MedianEligibleCells = safe_median(
      nEligibleCells
    ),
    MinEligibleCells = min(
      nEligibleCells
    ),
    MedianRecoveredSECells = safe_median(
      nRecoveredSE
    ),
    MinRecoveredSECells = min(
      nRecoveredSE
    ),
    MedianRecoveryPct = safe_median(
      RecoveryPctAmongEligible
    )
  ),
  by = .(
    CancerType,
    DiseaseStatus
  )
]

low_recovery_samples <- sample_qc[
  nRecoveredSE <
    PCA_MIN_RECOVERED_CELLS
]

report_lines <- c(
  "M2.1 + M2.2 + M2.3 PAN-CANCER SE LANDSCAPE REPORT",
  paste0(
    "Generated: ",
    format(
      Sys.time(),
      "%Y-%m-%d %H:%M:%S"
    )
  ),
  paste0(
    "SpatialEcoTyper version: ",
    installed_se_version
  ),
  "",
  "SCOPE",
  "M2.1 = sample/patient SE quantification",
  "M2.2 = prevalence, completeness, diversity",
  "M2.3 = CLR/Aitchison ecological space",
  "No PT-vs-HM significance testing was performed.",
  "",
  "REFERENCE ARCHITECTURE",
  paste0(
    "Official SE-specific states loaded: ",
    nrow(
      reference_states
    )
  ),
  reference_summary_text,
  "",
  "M2.1 SUMMARY",
  paste0(
    "Cells read: ",
    format(
      nrow(cell),
      big.mark = ","
    )
  ),
  paste0(
    "Samples: ",
    uniqueN(
      sample_se$SampleID
    )
  ),
  paste0(
    "Patient-status units: ",
    n_patient_status
  ),
  paste0(
    "CLR pseudocount: ",
    CLR_PSEUDOCOUNT
  ),
  "",
  "SAMPLE QC BY CANCER/STATUS",
  paste(
    capture.output(
      print(
        sample_qc_summary
      )
    ),
    collapse = "\n"
  ),
  "",
  "M2.2 THRESHOLD SENSITIVITY",
  paste0(
    "Prevalence fractions exported: ",
    paste(
      PREVALENCE_FRACTION_THRESHOLDS,
      collapse = ", "
    )
  ),
  paste0(
    "Completeness cell thresholds exported: ",
    paste(
      COMPLETENESS_CELL_THRESHOLDS,
      collapse = ", "
    )
  ),
  "No single prevalence/completeness threshold is frozen in this script.",
  "",
  "M2.3 ECOLOGICAL SPACE",
  paste0(
    "All-sample PCA units: ",
    nrow(
      sample_pca_scores
    )
  ),
  paste0(
    "Core PT/HM patient-status PCA units: ",
    n_core_patient_status
  ),
  paste0(
    "Paired PT-HM connectors: ",
    n_pairs
  ),
  paste0(
    "PC1 variance (core): ",
    sprintf(
      "%.2f%%",
      pc1_pct
    )
  ),
  paste0(
    "PC2 variance (core): ",
    sprintf(
      "%.2f%%",
      pc2_pct
    )
  ),
  "",
  "EXPLORATORY PCA QC FLAG",
  paste0(
    "Flag threshold: nRecoveredSE < ",
    PCA_MIN_RECOVERED_CELLS
  ),
  paste0(
    "Flagged samples: ",
    nrow(
      low_recovery_samples
    )
  ),
  if (
    nrow(
      low_recovery_samples
    ) > 0
  ) {
    paste(
      capture.output(
        print(
          low_recovery_samples[
            ,
            .(
              CancerType,
              PatientID,
              SampleID,
              DiseaseStatus,
              nEligibleCells,
              nRecoveredSE,
              RecoveryPctAmongEligible
            )
          ]
        )
      ),
      collapse = "\n"
    )
  } else {
    "No samples flagged."
  },
  "",
  "KEY OUTPUTS",
  paste0(
    "Sample SE master: ",
    sample_se_master_file
  ),
  paste0(
    "Patient SE master: ",
    patient_se_master_file
  ),
  paste0(
    "M2.2 prevalence: ",
    file.path(
      m22_dir,
      "M2_2_group_SE_prevalence.tsv"
    )
  ),
  paste0(
    "M2.2 sample completeness: ",
    file.path(
      m22_dir,
      "M2_2_sample_SE_completeness_long.tsv"
    )
  ),
  paste0(
    "M2.2 group completeness: ",
    file.path(
      m22_dir,
      "M2_2_group_SE_completeness.tsv"
    )
  ),
  paste0(
    "M2.2 diversity: ",
    file.path(
      m22_dir,
      "M2_2_patient_SE_diversity.tsv"
    )
  ),
  paste0(
    "M2.3 core PCA: ",
    file.path(
      m23_dir,
      "M2_3_patient_PCA_scores_core_PTHM.tsv"
    )
  ),
  paste0(
    "M2.3 group dispersion: ",
    file.path(
      m23_dir,
      "M2_3_group_Aitchison_dispersion_descriptive.tsv"
    )
  ),
  "",
  "DRAFT PLOTS",
  file.path(
    plot_dir,
    "M2_2_SE_prevalence_dotplot_draft.png"
  ),
  file.path(
    plot_dir,
    "M2_2_SE_diversity_draft.png"
  ),
  file.path(
    plot_dir,
    "M2_3_CLR_PCA_core_PTHM_draft.png"
  )
)

writeLines(
  report_lines,
  report_file,
  useBytes = TRUE
)

msg("")
msg("Done.")
msg(
  "Report: ",
  report_file
)
msg(
  "M2 root: ",
  m2_root
)
