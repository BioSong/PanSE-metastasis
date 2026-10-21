# ==============================================================================
# M7_4A_PDAC_malignant_lineage_anchoring_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.4A malignant-lineage anchoring of SE5 / SE7 remodeling
#
# PURPOSE
#   Use the authors' published PDAC malignant-lineage composition
#   (Classical / Intermediate / Basal; patient-site composition from the authors' Figure 3B input)
#   as a SUPPORTING biological layer for the frozen focal ecotypes SE5 and SE7.
#
# BIOLOGICAL QUESTIONS
#   Analysis 1:
#     What malignant-lineage composition is present across Primary / LiM / LuM /
#     PerM in the formal M7 cohort?  This is an anchoring/QC layer only.
#
#   Analysis 2:
#     Within patients, do Primary -> metastatic-site changes in SE5 / SE7 CLR
#     track Primary -> metastatic-site changes in malignant lineage fractions?
#     This directly asks whether M7.2 SE remodeling is tightly coupled to
#     malignant-lineage plasticity.
#
#   Analysis 3:
#     Within each site, do malignant-lineage fractions track the M7.3B spatial
#     realization of SE5 / SE7 (Edge-Core, Juxta-Edge, Juxta-Distal3-4)?
#
# INTERPRETATION BOUNDARY
#   This module does NOT repeat the Nature paper's lineage-plasticity analysis as
#   a new research object.  Malignant lineage is used only to explain / anchor
#   predefined SE5 / SE7 behavior.
#
# FORMAL COHORT
#   Core49_candidate excluding Pt-1B = 48 sections.
#   Same-patient same-site SE sections are equal-weight averaged; author lineage composition is taken from the patient-site Figure 3B object.
#   Patient is the inferential unit.
#
# SE QUANTITY FOR ANALYSIS 2
#   Reconstruct the same 9-SE compositional quantity used in M7.2:
#     section mean SE1-SE9
#       -> equal-weight same-patient same-site aggregation
#       -> renormalize SE1-SE9 to sum 1
#       -> CLR
#       -> metastatic site minus matched Primary
#
# SENSITIVITY
#   Main: all Space Ranger filtered spots.
#   Sensitivity: DetectedGenes >=200.
#
# VERSION: v5.0
# DATE: 2026-09-09
#
# VERSIONING RULE
#   Only script filenames carry _v1/_v2...
#   Output filenames remain unversioned unless the analysis itself changes.
# ==============================================================================

VERSION <- "M7_4A_PDAC_malignant_lineage_anchoring_v5.0"
cat("Running ", VERSION, "\n", sep = "")

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. Paths / settings
# ------------------------------------------------------------------------------

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"

m71_spot_rds <- file.path(
  results_root,
  "M7_1_SE_recovery",
  "M7_1_all_human_spot_SE_abundance.rds"
)

m73a_region_rds <- file.path(
  results_root,
  "M7_3A_tumour_boundary",
  "M7_3A_all_samples_spot_regions.rds"
)

m73b_contrast_file <- file.path(
  results_root,
  "M7_3B_SE5_SE7_spatial_axis",
  "M7_3B_patient_site_spatial_contrasts.tsv"
)

out_dir <- file.path(
  results_root,
  "M7_4A_malignant_lineage_anchoring"
)

plot_dir <- file.path(
  out_dir,
  "plots"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

EXPECTED_FORMAL_SECTIONS <- 48L

SE_COLS <- paste0(
  "SE",
  1:9
)

FOCAL_SES <- c(
  "SE5",
  "SE7"
)

LINEAGES <- c(
  "Classical",
  "Intermediate",
  "Basal"
)

SITE_LEVELS <- c(
  "Primary",
  "LiM",
  "LuM",
  "PerM"
)

MET_SITES <- c(
  "LiM",
  "LuM",
  "PerM"
)

SPATIAL_CONTRASTS <- c(
  "Edge_minus_Core",
  "Juxta_minus_Edge",
  "Juxta_minus_Distal3_4"
)

ANALYSIS_SETS <- data.frame(
  AnalysisSet = c(
    "Main_AllSpots",
    "Sensitivity_Genes_ge_200"
  ),
  MinDetectedGenes = c(
    0L,
    200L
  ),
  stringsAsFactors = FALSE
)

CLR_EPS <- 1e-8

# ------------------------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------------------------

required_pkgs <- c(
  "data.table",
  "ggplot2"
)

missing_pkgs <- required_pkgs[
  !vapply(
    required_pkgs,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_pkgs) > 0L) {
  stop(
    "Missing required package(s): ",
    paste(
      missing_pkgs,
      collapse = ", "
    )
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------------------------

safe_write_tsv <- function(
  x,
  path
) {
  dt <- copy(
    as.data.table(
      x
    )
  )

  chr_cols <- names(dt)[
    vapply(
      dt,
      is.character,
      logical(1)
    )
  ]

  for (cc in chr_cols) {
    set(
      dt,
      j = cc,
      value = gsub(
        "[\t\r\n]+",
        " ",
        dt[[cc]],
        perl = TRUE
      )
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

norm_key <- function(
  x
) {
  toupper(
    gsub(
      "[^A-Z0-9]",
      "",
      as.character(
        x
      )
    )
  )
}

patient_number <- function(
  x
) {
  suppressWarnings(
    as.integer(
      gsub(
        "[^0-9]",
        "",
        x
      )
    )
  )
}

site_from_author_tissue <- function(
  x
) {
  y <- as.character(
    x
  )

  out <- rep(
    NA_character_,
    length(
      y
    )
  )

  out[
    y %in% c(
      "Pri",
      "Primary"
    )
  ] <- "Primary"

  out[
    y %in% c(
      "LiM",
      "Liver"
    )
  ] <- "LiM"

  out[
    y %in% c(
      "LuM",
      "Lung"
    )
  ] <- "LuM"

  out[
    y %in% c(
      "PerM",
      "Peritoneal"
    )
  ] <- "PerM"

  out
}

safe_spearman <- function(
  x,
  y
) {
  ok <- is.finite(
    x
  ) &
    is.finite(
      y
    )

  x <- x[
    ok
  ]

  y <- y[
    ok
  ]

  n <- length(
    x
  )

  if (n < 4L ||
      stats::sd(
        x
      ) == 0 ||
      stats::sd(
        y
      ) == 0) {
    return(
      c(
        N = n,
        Rho = NA_real_,
        P = NA_real_
      )
    )
  }

  z <- suppressWarnings(
    stats::cor.test(
      x,
      y,
      method = "spearman",
      exact = FALSE
    )
  )

  c(
    N = n,
    Rho = unname(
      z$estimate
    ),
    P = z$p.value
  )
}

find_figure3b_rdata <- function(
  root
) {
  exact_hits <- list.files(
    root,
    pattern = "^Figure 3B_input\\.Rdata$",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )

  if (length(
    exact_hits
  ) == 1L) {
    return(
      exact_hits
    )
  }

  if (length(
    exact_hits
  ) > 1L) {
    stop(
      "Multiple Figure 3B_input.Rdata files found:\n",
      paste(
        exact_hits,
        collapse = "\n"
      )
    )
  }

  # Fallback: inspect RData files and find one containing T_violin_combo.
  candidates <- list.files(
    root,
    pattern = "\\.[Rr][Dd]ata$",
    recursive = TRUE,
    full.names = TRUE
  )

  object_hits <- character()

  for (f in candidates) {
    e <- new.env(
      parent = emptyenv()
    )

    ok <- tryCatch(
      {
        load(
          f,
          envir = e
        )
        TRUE
      },
      error = function(
        e
      ) {
        FALSE
      }
    )

    if (ok &&
        exists(
          "T_violin_combo",
          envir = e,
          inherits = FALSE
        )) {
      object_hits <- c(
        object_hits,
        f
      )
    }
  }

  preferred <- object_hits[
    grepl(
      "Figure.?3B",
      basename(
        object_hits
      ),
      ignore.case = TRUE
    )
  ]

  if (length(
    preferred
  ) == 1L) {
    return(
      preferred
    )
  }

  if (length(
    object_hits
  ) == 1L) {
    return(
      object_hits
    )
  }

  stop(
    "Could not uniquely identify the author Figure 3B RData containing ",
    "T_violin_combo."
  )
}

author_patient_id <- function(
  x
) {
  digits <- gsub(
    "[^0-9]",
    "",
    as.character(
      x
    )
  )

  if (any(
    digits == ""
  )) {
    stop(
      "Could not parse one or more author Pt values into patient IDs."
    )
  }

  paste0(
    "Pt-",
    as.integer(
      digits
    )
  )
}

add_clr_columns <- function(
  dt,
  se_cols,
  eps = 1e-8
) {
  out <- copy(
    dt
  )

  mat <- as.matrix(
    out[
      ,
      ..se_cols
    ]
  )

  if (any(
    !is.finite(
      mat
    )
  )) {
    stop(
      "Non-finite SE values encountered before CLR transformation."
    )
  }

  row_totals <- rowSums(
    mat
  )

  if (any(
    row_totals <= 0
  )) {
    stop(
      "One or more patient-site 9-SE profiles have non-positive total abundance."
    )
  }

  prop <- mat / row_totals

  if (any(
    prop <= 0
  )) {
    prop[
      prop <= 0
    ] <- eps

    prop <- prop / rowSums(
      prop
    )
  }

  clr <- log(
    prop
  )

  clr <- clr - rowMeans(
    clr
  )

  for (j in seq_along(
    se_cols
  )) {
    set(
      out,
      j = paste0(
        se_cols[j],
        "_CLR"
      ),
      value = clr[
        ,
        j
      ]
    )
  }

  out
}

# ------------------------------------------------------------------------------
# 3. Load formal section metadata from M7.3A
# ------------------------------------------------------------------------------

if (!file.exists(
  m73a_region_rds
)) {
  stop(
    "M7.3A region RDS not found: ",
    m73a_region_rds
  )
}

region_spot <- as.data.table(
  readRDS(
    m73a_region_rds
  )
)

required_region_cols <- c(
  "SampleLabel",
  "PatientID",
  "Site"
)

missing_region_cols <- setdiff(
  required_region_cols,
  names(
    region_spot
  )
)

if (length(
  missing_region_cols
) > 0L) {
  stop(
    "M7.3A region object missing columns: ",
    paste(
      missing_region_cols,
      collapse = ", "
    )
  )
}

formal_sections <- unique(
  region_spot[
    ,
    .(
      SampleLabel,
      PatientID,
      Site
    )
  ]
)

if (nrow(
  formal_sections
) != EXPECTED_FORMAL_SECTIONS) {
  stop(
    "Expected ",
    EXPECTED_FORMAL_SECTIONS,
    " formal sections; found ",
    nrow(
      formal_sections
    ),
    "."
  )
}

# ------------------------------------------------------------------------------
# 4. Load author malignant-lineage composition at the patient-site level
# ------------------------------------------------------------------------------

# Figure 3B is the correct author object for M7.4A because the original code
# explicitly performs paired comparisons using:
#   id = "Pt"
#   x  = "Tissue"
#   y  = "Percentage"
# Thus T_violin_combo already represents the patient x metastatic-site lineage
# layer needed here.  This avoids trying to map Figure 3A display sample names
# (e.g. Pri/LiM-1/LiM-2 style labels) back to our Pt-1A/Pt-1B section labels.

figure3b_rdata <- find_figure3b_rdata(
  source_root
)

cat(
  "Author lineage RData: ",
  figure3b_rdata,
  "\n",
  sep = ""
)

author_env <- new.env(
  parent = emptyenv()
)

load(
  figure3b_rdata,
  envir = author_env
)

if (!exists(
  "T_violin_combo",
  envir = author_env,
  inherits = FALSE
)) {
  stop(
    "T_violin_combo not found in: ",
    figure3b_rdata
  )
}

lineage_raw <- as.data.table(
  get(
    "T_violin_combo",
    envir = author_env,
    inherits = FALSE
  )
)

# Follow the authors' Figure 3B code exactly at this step:
#   T_violin_combo <- na.omit(T_violin_combo)
# The released object contains rows with missing values that the original
# analysis explicitly removes before splitting by malignant lineage.
n_author_rows_before_naomit <- nrow(
  lineage_raw
)

lineage_raw <- na.omit(
  lineage_raw
)

n_author_rows_after_naomit <- nrow(
  lineage_raw
)

cat(
  "Author T_violin_combo rows: ",
  n_author_rows_before_naomit,
  " -> ",
  n_author_rows_after_naomit,
  " after na.omit\n",
  sep = ""
)

required_lineage_cols <- c(
  "Pt",
  "Tissue",
  "Lineage",
  "Percentage"
)

missing_lineage_cols <- setdiff(
  required_lineage_cols,
  names(
    lineage_raw
  )
)

if (length(
  missing_lineage_cols
) > 0L) {
  stop(
    "T_violin_combo missing columns: ",
    paste(
      missing_lineage_cols,
      collapse = ", "
    )
  )
}

lineage_raw[
  ,
  `:=`(
    PatientID = author_patient_id(
      Pt
    ),
    Site = site_from_author_tissue(
      Tissue
    ),
    Lineage = as.character(
      Lineage
    ),
    AuthorPercentage = suppressWarnings(
      as.numeric(
        as.character(
          Percentage
        )
      )
    )
  )
]

if (anyNA(
  lineage_raw$Site
)) {
  stop(
    "Unresolved author Tissue label(s): ",
    paste(
      unique(
        lineage_raw[
          is.na(
            Site
          ),
          Tissue
        ]
      ),
      collapse = ", "
    )
  )
}

unexpected_lineages <- setdiff(
  unique(
    lineage_raw$Lineage
  ),
  LINEAGES
)

if (length(
  unexpected_lineages
) > 0L) {
  stop(
    "Unexpected malignant lineage label(s): ",
    paste(
      unexpected_lineages,
      collapse = ", "
    )
  )
}

bad_percentage <- lineage_raw[
  !is.finite(
    AuthorPercentage
  ) |
    AuthorPercentage < 0
]

if (nrow(
  bad_percentage
) > 0L) {
  stop(
    "Invalid Percentage values remain after author-style na.omit. ",
    "First problematic rows:\n",
    paste(
      capture.output(
        print(
          head(
            bad_percentage,
            10
          )
        )
      ),
      collapse = "\n"
    )
  )
}

# Figure 3B should contain one observation per Pt x Tissue x Lineage.
lineage_duplicate_audit <- lineage_raw[
  ,
  .N,
  by = .(
    PatientID,
    Site,
    Lineage
  )
]

if (any(
  lineage_duplicate_audit$N != 1L
)) {
  stop(
    "Unexpected duplicate Pt x Tissue x Lineage rows in T_violin_combo. ",
    "Please inspect M7_4A author input before continuing."
  )
}

# The released Percentage scale itself is irrelevant for our correlation
# analysis.  Normalize the three author lineage values within each patient-site
# so Classical + Intermediate + Basal = 1 exactly.
lineage_author_long <- lineage_raw[
  ,
  .(
    AuthorPercentage = AuthorPercentage[1]
  ),
  by = .(
    PatientID,
    Site,
    Lineage
  )
]

lineage_author_long[
  ,
  PercentageSum := sum(
    AuthorPercentage
  ),
  by = .(
    PatientID,
    Site
  )
]

if (any(
  lineage_author_long$PercentageSum <= 0
)) {
  stop(
    "One or more author patient-site observations have non-positive lineage sum."
  )
}

lineage_author_long[
  ,
  LineageFraction := AuthorPercentage /
    PercentageSum
]

percentage_audit <- lineage_author_long[
  ,
  .(
    SumAuthorPercentage = unique(
      PercentageSum
    ),
    SumNormalizedFraction = sum(
      LineageFraction
    )
  ),
  by = .(
    PatientID,
    Site
  )
]

lineage_author_wide <- dcast(
  lineage_author_long,
  PatientID + Site ~ Lineage,
  value.var = "LineageFraction"
)

for (lin in LINEAGES) {
  if (!lin %in% names(
    lineage_author_wide
  )) {
    stop(
      "Lineage column absent after reshape: ",
      lin
    )
  }
}

lineage_author_wide[
  ,
  LineageSum := Classical +
    Intermediate +
    Basal
]

if (any(
  abs(
    lineage_author_wide$LineageSum - 1
  ) > 1e-8
)) {
  stop(
    "Internal error: normalized author lineage fractions do not sum to 1."
  )
}

# Restrict to the formal M7 patient-site observations represented by the 48
# sections.  Pt-1B and any patient-site it uniquely represented were already
# removed at the M7.3A cohort-definition stage.
formal_patient_site <- unique(
  formal_sections[
    ,
    .(
      PatientID,
      Site
    )
  ]
)

lineage_patient_site <- merge(
  formal_patient_site,
  lineage_author_wide[
    ,
    .(
      PatientID,
      Site,
      Classical,
      Intermediate,
      Basal,
      LineageSum
    )
  ],
  by = c(
    "PatientID",
    "Site"
  ),
  all.x = TRUE,
  all.y = FALSE,
  sort = FALSE
)

missing_lineage_patient_sites <- lineage_patient_site[
  !is.finite(
    Classical
  ) |
    !is.finite(
      Intermediate
    ) |
    !is.finite(
      Basal
    ),
  .(
    PatientID,
    Site
  )
]

lineage_missing_audit <- copy(
  missing_lineage_patient_sites
)

if (nrow(
  lineage_missing_audit
) > 0L) {
  lineage_missing_audit[
    ,
    Reason := "Absent from author Figure 3B lineage object after author-style na.omit"
  ]

  cat(
    "Author lineage unavailable for ",
    nrow(
      lineage_missing_audit
    ),
    " formal patient-site observation(s): ",
    paste(
      paste0(
        lineage_missing_audit$PatientID,
        "|",
        lineage_missing_audit$Site
      ),
      collapse = ", "
    ),
    "\n",
    sep = ""
  )
}

# Do not impute author lineage composition.  Retain only patient-site observations
# with complete Classical / Intermediate / Basal values for lineage-anchoring
# analyses.  Missingness affects only the relevant M7.4A comparison, not the
# underlying M7.2 / M7.3 cohort.
lineage_patient_site_complete <- lineage_patient_site[
  is.finite(
    Classical
  ) &
    is.finite(
      Intermediate
    ) &
    is.finite(
      Basal
    )
]

# Attach section provenance from the formal M7 cohort for audit only.
section_provenance <- formal_sections[
  ,
  .(
    nSections = .N,
    SectionLabels = paste(
      sort(
        SampleLabel
      ),
      collapse = ";"
    )
  ),
  by = .(
    PatientID,
    Site
  )
]

lineage_patient_site_complete <- merge(
  lineage_patient_site_complete,
  section_provenance,
  by = c(
    "PatientID",
    "Site"
  ),
  all.x = TRUE,
  all.y = FALSE
)

# Keep the complete object as the analysis-ready patient-site lineage table.
lineage_patient_site <- lineage_patient_site_complete

# ------------------------------------------------------------------------------
# 5. Reconstruct patient-site 9-SE CLR profiles from M7.1
# ------------------------------------------------------------------------------

if (!file.exists(
  m71_spot_rds
)) {
  stop(
    "M7.1 spot SE abundance RDS not found: ",
    m71_spot_rds
  )
}

se_spot <- as.data.table(
  readRDS(
    m71_spot_rds
  )
)

required_se_cols <- c(
  "SampleLabel",
  "DetectedGenes",
  SE_COLS
)

missing_se_cols <- setdiff(
  required_se_cols,
  names(
    se_spot
  )
)

if (length(
  missing_se_cols
) > 0L) {
  stop(
    "M7.1 spot object missing columns: ",
    paste(
      missing_se_cols,
      collapse = ", "
    )
  )
}

se_spot <- se_spot[
  SampleLabel %in% formal_sections$SampleLabel
]

if (uniqueN(
  se_spot$SampleLabel
) != EXPECTED_FORMAL_SECTIONS) {
  stop(
    "M7.1 filtered data do not contain all 48 formal sections."
  )
}

se_patient_site_sets <- list()
delta_sets <- list()

for (i in seq_len(
  nrow(
    ANALYSIS_SETS
  )
)) {
  analysis_set <- ANALYSIS_SETS$AnalysisSet[i]
  min_genes <- ANALYSIS_SETS$MinDetectedGenes[i]

  dd <- se_spot[
    DetectedGenes >= min_genes
  ]

  section_mean <- dd[
    ,
    lapply(
      .SD,
      mean,
      na.rm = TRUE
    ),
    by = SampleLabel,
    .SDcols = SE_COLS
  ]

  section_mean <- merge(
    formal_sections[
      ,
      .(
        SampleLabel,
        PatientID,
        Site
      )
    ],
    section_mean,
    by = "SampleLabel",
    all.x = TRUE,
    all.y = FALSE,
    sort = FALSE
  )

  missing_section_estimates <- section_mean[
    !complete.cases(
      section_mean[
        ,
        ..SE_COLS
      ]
    ),
    SampleLabel
  ]

  if (length(
    missing_section_estimates
  ) > 0L) {
    stop(
      "No usable SE estimate after filtering for section(s): ",
      paste(
        missing_section_estimates,
        collapse = ", "
      ),
      " in analysis set ",
      analysis_set
    )
  }

  patient_site_mean <- section_mean[
    ,
    lapply(
      .SD,
      mean,
      na.rm = TRUE
    ),
    by = .(
      PatientID,
      Site
    ),
    .SDcols = SE_COLS
  ]

  patient_site_mean <- add_clr_columns(
    patient_site_mean,
    SE_COLS,
    CLR_EPS
  )

  patient_site_mean[
    ,
    `:=`(
      AnalysisSet = analysis_set,
      MinDetectedGenes = min_genes
    )
  ]

  se_patient_site_sets[[analysis_set]] <- patient_site_mean

  primary <- patient_site_mean[
    Site == "Primary",
    .(
      PatientID,
      Primary_SE5_CLR = SE5_CLR,
      Primary_SE7_CLR = SE7_CLR
    )
  ]

  metastasis <- patient_site_mean[
    Site %in% MET_SITES,
    .(
      PatientID,
      Site,
      SE5_CLR,
      SE7_CLR
    )
  ]

  delta_se <- merge(
    metastasis,
    primary,
    by = "PatientID",
    all.x = TRUE,
    all.y = FALSE
  )

  if (anyNA(
    delta_se$Primary_SE5_CLR
  ) ||
      anyNA(
        delta_se$Primary_SE7_CLR
      )) {
    stop(
      "Matched Primary CLR missing for one or more metastatic patient-site pairs."
    )
  }

  delta_se[
    ,
    `:=`(
      DeltaSE5_CLR = SE5_CLR -
        Primary_SE5_CLR,
      DeltaSE7_CLR = SE7_CLR -
        Primary_SE7_CLR,
      AnalysisSet = analysis_set,
      MinDetectedGenes = min_genes
    )
  ]

  delta_sets[[analysis_set]] <- delta_se
}

se_patient_site <- rbindlist(
  se_patient_site_sets,
  fill = TRUE,
  use.names = TRUE
)

se_delta <- rbindlist(
  delta_sets,
  fill = TRUE,
  use.names = TRUE
)

# ------------------------------------------------------------------------------
# 6. Matched Primary -> metastasis lineage changes
# ------------------------------------------------------------------------------

lineage_primary <- lineage_patient_site[
  Site == "Primary",
  .(
    PatientID,
    Primary_Classical = Classical,
    Primary_Intermediate = Intermediate,
    Primary_Basal = Basal
  )
]

lineage_met <- lineage_patient_site[
  Site %in% MET_SITES,
  .(
    PatientID,
    Site,
    Classical,
    Intermediate,
    Basal
  )
]

lineage_delta <- merge(
  lineage_met,
  lineage_primary,
  by = "PatientID",
  all.x = TRUE,
  all.y = FALSE
)

if (anyNA(
  lineage_delta$Primary_Classical
) ||
    anyNA(
      lineage_delta$Primary_Intermediate
    ) ||
    anyNA(
      lineage_delta$Primary_Basal
    )) {
  stop(
    "Matched Primary malignant-lineage composition missing for one or more metastatic patient-site pairs."
  )
}

lineage_delta[
  ,
  `:=`(
    DeltaClassical = Classical -
      Primary_Classical,
    DeltaIntermediate = Intermediate -
      Primary_Intermediate,
    DeltaBasal = Basal -
      Primary_Basal
  )
]

delta_merged <- merge(
  se_delta,
  lineage_delta,
  by = c(
    "PatientID",
    "Site"
  ),
  all = FALSE
)

# Audit SE-delta patient-sites that are unavailable for lineage anchoring.
delta_lineage_missing_audit <- unique(
  se_delta[
    !paste(
      PatientID,
      Site,
      sep = "|"
    ) %in%
      paste(
        lineage_delta$PatientID,
        lineage_delta$Site,
        sep = "|"
      ),
    .(
      PatientID,
      Site
    )
  ]
)

if (nrow(
  delta_lineage_missing_audit
) > 0L) {
  delta_lineage_missing_audit[
    ,
    Reason := "Author malignant-lineage composition unavailable"
  ]
}

# ------------------------------------------------------------------------------
# 7. Analysis 1: lineage composition summary
# ------------------------------------------------------------------------------

lineage_long <- melt(
  lineage_patient_site,
  id.vars = c(
    "PatientID",
    "Site",
    "nSections",
    "SectionLabels"
  ),
  measure.vars = LINEAGES,
  variable.name = "Lineage",
  value.name = "Fraction"
)

lineage_site_summary <- lineage_long[
  ,
  .(
    NPatients = uniqueN(
      PatientID
    ),
    Median = median(
      Fraction
    ),
    Q1 = as.numeric(
      quantile(
        Fraction,
        probs = 0.25,
        names = FALSE
      )
    ),
    Q3 = as.numeric(
      quantile(
        Fraction,
        probs = 0.75,
        names = FALSE
      )
    )
  ),
  by = .(
    Site,
    Lineage
  )
]

lineage_site_summary[
  ,
  SiteOrder := match(
    Site,
    SITE_LEVELS
  )
]

lineage_site_summary[
  ,
  LineageOrder := match(
    Lineage,
    LINEAGES
  )
]

setorder(
  lineage_site_summary,
  SiteOrder,
  LineageOrder
)

lineage_site_summary[
  ,
  c(
    "SiteOrder",
    "LineageOrder"
  ) := NULL
]

# ------------------------------------------------------------------------------
# 8. Analysis 2: delta lineage vs delta SE CLR
# ------------------------------------------------------------------------------

delta_corr_rows <- list()
idx <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  for (site_name in MET_SITES) {
    dd <- delta_merged[
      AnalysisSet == analysis_set &
        Site == site_name
    ]

    for (se_name in FOCAL_SES) {
      se_col <- paste0(
        "Delta",
        se_name,
        "_CLR"
      )

      for (lin in LINEAGES) {
        lin_col <- paste0(
          "Delta",
          lin
        )

        z <- safe_spearman(
          dd[[lin_col]],
          dd[[se_col]]
        )

        delta_corr_rows[[idx]] <- data.table(
          AnalysisSet = analysis_set,
          Site = site_name,
          SE = se_name,
          Lineage = lin,
          N = as.integer(
            z["N"]
          ),
          Rho = unname(
            z["Rho"]
          ),
          P = unname(
            z["P"]
          )
        )

        idx <- idx + 1L
      }
    }
  }
}

delta_lineage_SE_correlations <- rbindlist(
  delta_corr_rows,
  fill = TRUE
)

# Reproduce the known M7.2 SE5 delta medians as an internal audit.
m72_reproduction <- se_delta[
  AnalysisSet == "Main_AllSpots",
  .(
    N = .N,
    MedianDeltaSE5_CLR = median(
      DeltaSE5_CLR
    ),
    SE5_Positive = sum(
      DeltaSE5_CLR > 0
    ),
    SE5_Negative = sum(
      DeltaSE5_CLR < 0
    ),
    MedianDeltaSE7_CLR = median(
      DeltaSE7_CLR
    ),
    SE7_Positive = sum(
      DeltaSE7_CLR > 0
    ),
    SE7_Negative = sum(
      DeltaSE7_CLR < 0
    )
  ),
  by = Site
]

# ------------------------------------------------------------------------------
# 9. Analysis 3: lineage composition vs M7.3B spatial realization
# ------------------------------------------------------------------------------

if (!file.exists(
  m73b_contrast_file
)) {
  stop(
    "M7.3B patient-site spatial contrast file not found: ",
    m73b_contrast_file
  )
}

spatial_contrast <- fread(
  m73b_contrast_file,
  na.strings = c(
    "NA",
    ""
  )
)

required_contrast_cols <- c(
  "AnalysisSet",
  "PatientID",
  "Site",
  "SE",
  "Contrast",
  "Delta"
)

missing_contrast_cols <- setdiff(
  required_contrast_cols,
  names(
    spatial_contrast
  )
)

if (length(
  missing_contrast_cols
) > 0L) {
  stop(
    "M7.3B contrast file missing columns: ",
    paste(
      missing_contrast_cols,
      collapse = ", "
    )
  )
}

spatial_contrast_focus <- spatial_contrast[
  SE %in% FOCAL_SES &
    Contrast %in% SPATIAL_CONTRASTS
]

spatial_lineage <- merge(
  spatial_contrast_focus,
  lineage_patient_site[
    ,
    .(
      PatientID,
      Site,
      Classical,
      Intermediate,
      Basal
    )
  ],
  by = c(
    "PatientID",
    "Site"
  ),
  all = FALSE
)

spatial_lineage_missing_audit <- unique(
  spatial_contrast_focus[
    !paste(
      PatientID,
      Site,
      sep = "|"
    ) %in%
      paste(
        lineage_patient_site$PatientID,
        lineage_patient_site$Site,
        sep = "|"
      ),
    .(
      PatientID,
      Site
    )
  ]
)

if (nrow(
  spatial_lineage_missing_audit
) > 0L) {
  spatial_lineage_missing_audit[
    ,
    Reason := "Author malignant-lineage composition unavailable"
  ]
}

spatial_corr_rows <- list()
idx <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  for (site_name in SITE_LEVELS) {
    for (se_name in FOCAL_SES) {
      for (contrast_name in SPATIAL_CONTRASTS) {
        dd <- spatial_lineage[
          AnalysisSet == analysis_set &
            Site == site_name &
            SE == se_name &
            Contrast == contrast_name &
            is.finite(
              Delta
            )
        ]

        for (lin in LINEAGES) {
          z <- safe_spearman(
            dd[[lin]],
            dd$Delta
          )

          spatial_corr_rows[[idx]] <- data.table(
            AnalysisSet = analysis_set,
            Site = site_name,
            SE = se_name,
            Contrast = contrast_name,
            Lineage = lin,
            N = as.integer(
              z["N"]
            ),
            Rho = unname(
              z["Rho"]
            ),
            P = unname(
              z["P"]
            )
          )

          idx <- idx + 1L
        }
      }
    }
  }
}

spatial_lineage_correlations <- rbindlist(
  spatial_corr_rows,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 10. Sensitivity agreement
# ------------------------------------------------------------------------------

main_delta_corr <- delta_lineage_SE_correlations[
  AnalysisSet == "Main_AllSpots",
  .(
    Site,
    SE,
    Lineage,
    MainRho = Rho,
    MainP = P
  )
]

sens_delta_corr <- delta_lineage_SE_correlations[
  AnalysisSet == "Sensitivity_Genes_ge_200",
  .(
    Site,
    SE,
    Lineage,
    SensRho = Rho,
    SensP = P
  )
]

delta_corr_sensitivity <- merge(
  main_delta_corr,
  sens_delta_corr,
  by = c(
    "Site",
    "SE",
    "Lineage"
  ),
  all = TRUE
)

delta_corr_sensitivity[
  ,
  `:=`(
    SignAgreement = fifelse(
      is.finite(
        MainRho
      ) &
        is.finite(
          SensRho
        ),
      sign(
        MainRho
      ) == sign(
        SensRho
      ),
      NA
    ),
    AbsRhoDifference = abs(
      MainRho - SensRho
    )
  )
]

main_spatial_corr <- spatial_lineage_correlations[
  AnalysisSet == "Main_AllSpots",
  .(
    Site,
    SE,
    Contrast,
    Lineage,
    MainRho = Rho,
    MainP = P
  )
]

sens_spatial_corr <- spatial_lineage_correlations[
  AnalysisSet == "Sensitivity_Genes_ge_200",
  .(
    Site,
    SE,
    Contrast,
    Lineage,
    SensRho = Rho,
    SensP = P
  )
]

spatial_corr_sensitivity <- merge(
  main_spatial_corr,
  sens_spatial_corr,
  by = c(
    "Site",
    "SE",
    "Contrast",
    "Lineage"
  ),
  all = TRUE
)

spatial_corr_sensitivity[
  ,
  `:=`(
    SignAgreement = fifelse(
      is.finite(
        MainRho
      ) &
        is.finite(
          SensRho
        ),
      sign(
        MainRho
      ) == sign(
        SensRho
      ),
      NA
    ),
    AbsRhoDifference = abs(
      MainRho - SensRho
    )
  )
]

# ------------------------------------------------------------------------------
# 11. Save tables
# ------------------------------------------------------------------------------

safe_write_tsv(
  percentage_audit,
  file.path(
    out_dir,
    "M7_4A_author_percentage_audit.tsv"
  )
)

safe_write_tsv(
  lineage_duplicate_audit,
  file.path(
    out_dir,
    "M7_4A_author_lineage_duplicate_audit.tsv"
  )
)

safe_write_tsv(
  lineage_patient_site,
  file.path(
    out_dir,
    "M7_4A_patient_site_lineage_composition.tsv"
  )
)

safe_write_tsv(
  lineage_missing_audit,
  file.path(
    out_dir,
    "M7_4A_author_lineage_missing_audit.tsv"
  )
)

safe_write_tsv(
  delta_lineage_missing_audit,
  file.path(
    out_dir,
    "M7_4A_delta_lineage_missing_audit.tsv"
  )
)

safe_write_tsv(
  spatial_lineage_missing_audit,
  file.path(
    out_dir,
    "M7_4A_spatial_lineage_missing_audit.tsv"
  )
)

safe_write_tsv(
  lineage_site_summary,
  file.path(
    out_dir,
    "M7_4A_lineage_site_summary.tsv"
  )
)

safe_write_tsv(
  se_patient_site,
  file.path(
    out_dir,
    "M7_4A_patient_site_9SE_CLR.tsv"
  )
)

safe_write_tsv(
  delta_merged,
  file.path(
    out_dir,
    "M7_4A_matched_delta_SE_lineage.tsv"
  )
)

safe_write_tsv(
  m72_reproduction,
  file.path(
    out_dir,
    "M7_4A_M7_2_delta_reproduction.tsv"
  )
)

safe_write_tsv(
  delta_lineage_SE_correlations,
  file.path(
    out_dir,
    "M7_4A_delta_lineage_SE_correlations.tsv"
  )
)

safe_write_tsv(
  spatial_lineage,
  file.path(
    out_dir,
    "M7_4A_spatial_contrast_lineage_data.tsv"
  )
)

safe_write_tsv(
  spatial_lineage_correlations,
  file.path(
    out_dir,
    "M7_4A_spatial_lineage_correlations.tsv"
  )
)

safe_write_tsv(
  delta_corr_sensitivity,
  file.path(
    out_dir,
    "M7_4A_delta_correlation_sensitivity.tsv"
  )
)

safe_write_tsv(
  spatial_corr_sensitivity,
  file.path(
    out_dir,
    "M7_4A_spatial_correlation_sensitivity.tsv"
  )
)

# ------------------------------------------------------------------------------
# 12. Plots
# ------------------------------------------------------------------------------

lineage_long[
  ,
  Site := factor(
    Site,
    levels = SITE_LEVELS
  )
]

lineage_long[
  ,
  Lineage := factor(
    Lineage,
    levels = LINEAGES
  )
]

# A. Supporting overview of author malignant-lineage composition.
p_lineage <- ggplot(
  lineage_long,
  aes(
    x = Site,
    y = Fraction
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.55
  ) +
  geom_jitter(
    width = 0.08,
    height = 0,
    size = 1.6,
    alpha = 0.7
  ) +
  facet_wrap(
    ~Lineage,
    nrow = 1
  ) +
  labs(
    title = "Author malignant-lineage composition in the formal M7 cohort",
    subtitle = "Supporting biological layer; patient-site estimates",
    x = NULL,
    y = "Lineage fraction"
  ) +
  theme_bw()

ggsave(
  file.path(
    plot_dir,
    "M7_4A_A_lineage_composition_overview.pdf"
  ),
  p_lineage,
  width = 9.5,
  height = 3.8
)

# B/C. Basal change vs matched SE remodeling.
main_delta_plot <- delta_merged[
  AnalysisSet == "Main_AllSpots"
]

main_delta_plot[
  ,
  Site := factor(
    Site,
    levels = MET_SITES
  )
]

p_delta_se5 <- ggplot(
  main_delta_plot,
  aes(
    x = DeltaBasal,
    y = DeltaSE5_CLR
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.35
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.35
  ) +
  geom_point(
    size = 2
  ) +
  facet_wrap(
    ~Site,
    scales = "free"
  ) +
  labs(
    title = "Matched malignant Basal-lineage change vs SE5 remodeling",
    subtitle = "Primary -> metastatic site; patient is the unit",
    x = "Delta Basal fraction",
    y = "Delta SE5 CLR"
  ) +
  theme_bw()

ggsave(
  file.path(
    plot_dir,
    "M7_4A_B_delta_Basal_vs_SE5.pdf"
  ),
  p_delta_se5,
  width = 9,
  height = 4
)

p_delta_se7 <- ggplot(
  main_delta_plot,
  aes(
    x = DeltaBasal,
    y = DeltaSE7_CLR
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.35
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.35
  ) +
  geom_point(
    size = 2
  ) +
  facet_wrap(
    ~Site,
    scales = "free"
  ) +
  labs(
    title = "Matched malignant Basal-lineage change vs SE7 remodeling",
    subtitle = "Primary -> metastatic site; patient is the unit",
    x = "Delta Basal fraction",
    y = "Delta SE7 CLR"
  ) +
  theme_bw()

ggsave(
  file.path(
    plot_dir,
    "M7_4A_C_delta_Basal_vs_SE7.pdf"
  ),
  p_delta_se7,
  width = 9,
  height = 4
)

# D. Concise correlation map for matched SE remodeling.
main_delta_corr_plot <- delta_lineage_SE_correlations[
  AnalysisSet == "Main_AllSpots"
]

main_delta_corr_plot[
  ,
  Site := factor(
    Site,
    levels = MET_SITES
  )
]

main_delta_corr_plot[
  ,
  Lineage := factor(
    Lineage,
    levels = LINEAGES
  )
]

p_delta_corr <- ggplot(
  main_delta_corr_plot,
  aes(
    x = Lineage,
    y = Rho,
    shape = SE
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.35
  ) +
  geom_point(
    size = 3
  ) +
  facet_wrap(
    ~Site
  ) +
  coord_cartesian(
    ylim = c(
      -1,
      1
    )
  ) +
  labs(
    title = "Malignant-lineage change vs SE5 / SE7 remodeling",
    subtitle = "Spearman rho within each metastatic site",
    x = NULL,
    y = "Spearman rho",
    shape = "SE"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 30,
      hjust = 1
    )
  )

ggsave(
  file.path(
    plot_dir,
    "M7_4A_D_delta_lineage_SE_correlations.pdf"
  ),
  p_delta_corr,
  width = 8.5,
  height = 4
)

# E. SE5 spatial realization vs Basal fraction.
main_spatial_basal <- spatial_lineage[
  AnalysisSet == "Main_AllSpots" &
    SE == "SE5" &
    Site %in% SITE_LEVELS &
    is.finite(
      Delta
    )
]

main_spatial_basal[
  ,
  Site := factor(
    Site,
    levels = SITE_LEVELS
  )
]

main_spatial_basal[
  ,
  Contrast := factor(
    Contrast,
    levels = SPATIAL_CONTRASTS
  )
]

p_spatial_se5 <- ggplot(
  main_spatial_basal,
  aes(
    x = Basal,
    y = Delta
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.35
  ) +
  geom_point(
    size = 1.8
  ) +
  facet_grid(
    Contrast ~ Site,
    scales = "free"
  ) +
  labs(
    title = "SE5 spatial realization vs malignant Basal-lineage fraction",
    subtitle = "Patient-site estimates",
    x = "Basal fraction",
    y = "SE5 spatial contrast"
  ) +
  theme_bw()

ggsave(
  file.path(
    plot_dir,
    "M7_4A_E_SE5_spatial_contrast_vs_Basal.pdf"
  ),
  p_spatial_se5,
  width = 10,
  height = 7
)

# F. SE7 spatial realization vs Basal fraction.
main_spatial_basal_se7 <- spatial_lineage[
  AnalysisSet == "Main_AllSpots" &
    SE == "SE7" &
    Site %in% SITE_LEVELS &
    is.finite(
      Delta
    )
]

main_spatial_basal_se7[
  ,
  Site := factor(
    Site,
    levels = SITE_LEVELS
  )
]

main_spatial_basal_se7[
  ,
  Contrast := factor(
    Contrast,
    levels = SPATIAL_CONTRASTS
  )
]

p_spatial_se7 <- ggplot(
  main_spatial_basal_se7,
  aes(
    x = Basal,
    y = Delta
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.35
  ) +
  geom_point(
    size = 1.8
  ) +
  facet_grid(
    Contrast ~ Site,
    scales = "free"
  ) +
  labs(
    title = "SE7 spatial realization vs malignant Basal-lineage fraction",
    subtitle = "Patient-site estimates",
    x = "Basal fraction",
    y = "SE7 spatial contrast"
  ) +
  theme_bw()

ggsave(
  file.path(
    plot_dir,
    "M7_4A_F_SE7_spatial_contrast_vs_Basal.pdf"
  ),
  p_spatial_se7,
  width = 10,
  height = 7
)

# ------------------------------------------------------------------------------
# 13. Report
# ------------------------------------------------------------------------------

main_delta_corr_report <- delta_lineage_SE_correlations[
  AnalysisSet == "Main_AllSpots"
]

main_spatial_corr_report <- spatial_lineage_correlations[
  AnalysisSet == "Main_AllSpots"
]

report_lines <- c(
  paste0(
    "SCRIPT VERSION: ",
    VERSION
  ),
  "",
  "M7.4A malignant-lineage anchoring of SE5 / SE7",
  "================================================",
  "",
  "[AUTHOR INPUT]",
  paste0(
    "RData: ",
    figure3b_rdata
  ),
  "Object: T_violin_combo",
  paste0(
    "Rows before author-style na.omit: ",
    n_author_rows_before_naomit
  ),
  paste0(
    "Rows after author-style na.omit: ",
    n_author_rows_after_naomit
  ),
  paste0(
    "Unique author patient-site observations: ",
    uniqueN(
      lineage_raw[
        ,
        paste(
          PatientID,
          Site
        )
      ]
    )
  ),
  "Required lineages: Classical / Intermediate / Basal",
  "The Figure 3B object is used because the original author code performs paired",
  "comparisons with id='Pt' and x='Tissue', matching the patient-site unit needed",
  "for M7.4A. The three Percentage values are normalized within each patient-site",
  "to sum exactly to 1; their original scale is retained only for audit.",
  "",
  "[AUTHOR PERCENTAGE AUDIT]",
  paste(
    capture.output(
      print(
        percentage_audit
      )
    ),
    collapse = "\n"
  ),
  "",
  "[FORMAL M7 MAPPING]",
  paste0(
    "Formal patient-site observations with usable author Figure 3B lineage data: ",
    nrow(
      lineage_patient_site
    ),
    "/",
    nrow(
      formal_patient_site
    )
  ),
  "Author-lineage missingness is not imputed. Missing patient-sites are excluded",
  "only from the corresponding M7.4A lineage-anchoring analyses.",
  paste(
    capture.output(
      print(
        lineage_missing_audit
      )
    ),
    collapse = "\n"
  ),
  "Section labels are retained only as provenance; lineage itself is analyzed at",
  "the patient-site level supplied by the authors.",
  "",
  "[ANALYSIS 1 - LINEAGE COMPOSITION]",
  "Purpose: describe the author malignant-lineage context of the formal M7",
  "patient-site observations. This is an anchoring/QC analysis, not a repeat of",
  "the original paper's lineage-plasticity study.",
  "",
  paste(
    capture.output(
      print(
        lineage_site_summary
      )
    ),
    collapse = "\n"
  ),
  "",
  "[M7.2 INTERNAL REPRODUCTION]",
  "Purpose: verify that the newly reconstructed patient-site 9-SE CLR profiles",
  "recover the previously observed M7.2 SE5 / SE7 remodeling directions before",
  "using them for lineage anchoring.",
  "",
  paste(
    capture.output(
      print(
        m72_reproduction
      )
    ),
    collapse = "\n"
  ),
  "",
  "[ANALYSIS 2 - MATCHED LINEAGE CHANGE VS SE REMODELING]",
  "Purpose: test whether Primary -> metastatic-site SE5 / SE7 CLR changes track",
  "matched changes in Classical / Intermediate / Basal malignant-lineage",
  "fractions within each metastatic site.",
  "",
  paste(
    capture.output(
      print(
        main_delta_corr_report
      )
    ),
    collapse = "\n"
  ),
  "",
  "[ANALYSIS 3 - LINEAGE COMPOSITION VS SPATIAL REALIZATION]",
  "Purpose: test whether the M7.3B SE5 / SE7 spatial contrasts are associated",
  "with the contemporaneous malignant-lineage composition at each site.",
  "",
  paste(
    capture.output(
      print(
        main_spatial_corr_report
      )
    ),
    collapse = "\n"
  ),
  "",
  "[SENSITIVITY - DELTA CORRELATIONS]",
  paste(
    capture.output(
      print(
        delta_corr_sensitivity
      )
    ),
    collapse = "\n"
  ),
  "",
  "[INTERPRETATION RULES]",
  "1. Malignant lineage is a supporting layer; SE5 / SE7 remain the focal objects.",
  "2. Site-specific correlations are emphasized; pooled patient-site P values",
  "   are intentionally not used because patients contribute multiple sites.",
  "3. With LuM n=6, effect direction and magnitude are more informative than",
  "   nominal significance.",
  "4. Correlation indicates coupling, not mechanistic mediation.",
  "5. Weak lineage correlation supports non-redundancy but does not by itself",
  "   prove that SE biology is lineage-independent.",
  "6. Author-lineage missing patient-sites are not imputed; they remain in the",
  "   underlying M7.2/M7.3 analyses but are absent only from lineage anchoring.",
  "",
  "[NEXT]",
  "Use these results to decide whether M7.4B should prioritize SE5 CAF/myCAF-TGFb",
  "anchoring, SE7 immune/macrophage anchoring, or both."
)

writeLines(
  report_lines,
  file.path(
    out_dir,
    "M7_4A_report.txt"
  )
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    out_dir,
    "M7_4A_sessionInfo.txt"
  )
)

cat(
  "\nCompleted: ",
  VERSION,
  "\n",
  sep = ""
)

cat(
  "Output directory: ",
  out_dir,
  "\n",
  sep = ""
)
