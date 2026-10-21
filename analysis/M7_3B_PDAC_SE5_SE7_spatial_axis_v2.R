# ==============================================================================
# M7_3B_PDAC_SE5_SE7_spatial_axis_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.3B SE5 / SE7 across the tumour-boundary spatial axis
#
# PURPOSE
#   Quantify how the frozen focal ecotypes SE5 and SE7 are spatially organized
#   relative to the reconstructed tumour boundary across Primary / LiM / LuM /
#   PerM.
#
# CORE BIOLOGICAL QUESTIONS
#   1) Where are SE5 and SE7 positioned along the spatial axis?
#   2) Is tumour-side boundary enrichment present?
#   3) Is there a shift across the tumour boundary?
#   4) Is Juxta enriched relative to more distal non-tumour tissue?
#   5) Do LiM and LuM, which share SE5↓ / SE7↑ at the sample-composition level
#      in M7.2, realize those changes through similar spatial organization?
#
# FORMAL SPATIAL AXIS
#   Tumour Core
#   Tumour Inter
#   Tumour Edge
#   Juxta
#   Distal 3-4
#   Distal 5-6
#   Distal >=7
#
# STATISTICAL UNIT
#   Spot -> section x region mean SE abundance
#        -> same-patient same-site sections are equal-weight averaged
#        -> patient is the inferential unit
#
# IMPORTANT
#   - Different regions can contain very different numbers of spots.
#   - Spot number affects precision, NOT patient weight.
#   - No downsampling is performed.
#   - A section-region is considered usable when >=20 spots are available.
#   - Missing regions do NOT cause whole-patient exclusion.
#
# SE QUANTITY
#   Main spatial quantity = original spot-level DeconvoluteSE abundance for SE5
#   or SE7. CLR is NOT used here because the question is spatial localization of
#   a recovered SE component within a section, rather than global 9-SE
#   compositional geometry.
#
# SENSITIVITY
#   Main: all Space Ranger filtered spots
#   Sensitivity: DetectedGenes >=200
#   Spatial-region labels are NOT recalculated in the sensitivity analysis.
#
# VERSION: v2.0
# DATE: 2026-09-09
#
# VERSIONING RULE
#   Only script filenames carry _v1/_v2...
#   Output filenames stay unversioned unless the analysis itself changes.
# ==============================================================================

VERSION <- "M7_3B_PDAC_SE5_SE7_spatial_axis_v2.0"
cat("Running ", VERSION, "\n", sep = "")

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. Paths / settings
# ------------------------------------------------------------------------------

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"

m71_dir <- file.path(
  results_root,
  "M7_1_SE_recovery"
)

m71_spot_rds <- file.path(
  m71_dir,
  "M7_1_all_human_spot_SE_abundance.rds"
)

m73a_dir <- file.path(
  results_root,
  "M7_3A_tumour_boundary"
)

m73a_region_rds <- file.path(
  m73a_dir,
  "M7_3A_all_samples_spot_regions.rds"
)

out_dir <- file.path(
  results_root,
  "M7_3B_SE5_SE7_spatial_axis"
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

EXPECTED_SECTIONS <- 48L
MIN_SPOTS_PER_SECTION_REGION <- 20L

REGION_LEVELS <- c(
  "Tumour Core",
  "Tumour Inter",
  "Tumour Edge",
  "Juxta",
  "Distal 3-4",
  "Distal 5-6",
  "Distal >=7"
)

SITE_LEVELS <- c(
  "Primary",
  "LiM",
  "LuM",
  "PerM"
)

FOCAL_SES <- c(
  "SE5",
  "SE7"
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

# Direct, biologically interpretable contrasts.
CONTRASTS <- data.frame(
  Contrast = c(
    "Edge_minus_Core",
    "Juxta_minus_Edge",
    "Juxta_minus_Distal3_4"
  ),
  RegionA = c(
    "Tumour Edge",
    "Juxta",
    "Juxta"
  ),
  RegionB = c(
    "Tumour Core",
    "Tumour Edge",
    "Distal 3-4"
  ),
  stringsAsFactors = FALSE
)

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

safe_wilcox_onesample <- function(
  x
) {
  x <- x[
    is.finite(
      x
    )
  ]

  if (length(x) < 2L) {
    return(
      c(
        N = length(x),
        Median = ifelse(
          length(x) == 0L,
          NA_real_,
          median(x)
        ),
        Positive = sum(
          x > 0
        ),
        Negative = sum(
          x < 0
        ),
        Zero = sum(
          x == 0
        ),
        P = NA_real_
      )
    )
  }

  z <- suppressWarnings(
    wilcox.test(
      x,
      mu = 0,
      alternative = "two.sided",
      exact = FALSE
    )
  )

  c(
    N = length(x),
    Median = median(x),
    Positive = sum(x > 0),
    Negative = sum(x < 0),
    Zero = sum(x == 0),
    P = z$p.value
  )
}

safe_wilcox_paired <- function(
  x,
  y
) {
  ok <- is.finite(x) &
    is.finite(y)

  x <- x[ok]
  y <- y[ok]

  if (length(x) < 2L) {
    return(
      c(
        N = length(x),
        MedianDifference = ifelse(
          length(x) == 0L,
          NA_real_,
          median(
            x - y
          )
        ),
        P = NA_real_
      )
    )
  }

  z <- suppressWarnings(
    wilcox.test(
      x,
      y,
      paired = TRUE,
      alternative = "two.sided",
      exact = FALSE
    )
  )

  c(
    N = length(x),
    MedianDifference = median(
      x - y
    ),
    P = z$p.value
  )
}

# ------------------------------------------------------------------------------
# 3. Load and merge M7.1 SE abundance with M7.3A spatial regions
# ------------------------------------------------------------------------------

if (!file.exists(
  m71_spot_rds
)) {
  stop(
    "M7.1 spot SE abundance RDS not found: ",
    m71_spot_rds
  )
}

if (!file.exists(
  m73a_region_rds
)) {
  stop(
    "M7.3A spatial-region RDS not found: ",
    m73a_region_rds
  )
}

se_spot <- as.data.table(
  readRDS(
    m71_spot_rds
  )
)

region_spot <- as.data.table(
  readRDS(
    m73a_region_rds
  )
)

required_se_cols <- c(
  "CompositeSpotID",
  "SampleLabel",
  "PatientID",
  "Site",
  "DetectedGenes",
  "SE5",
  "SE7"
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
    "M7.1 spot object missing required columns: ",
    paste(
      missing_se_cols,
      collapse = ", "
    )
  )
}

required_region_cols <- c(
  "CompositeSpotID",
  "SampleLabel",
  "PatientID",
  "Site",
  "SpatialRegion"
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
    "M7.3A region object missing required columns: ",
    paste(
      missing_region_cols,
      collapse = ", "
    )
  )
}

if (uniqueN(
  region_spot$SampleLabel
) != EXPECTED_SECTIONS) {
  stop(
    "Expected ",
    EXPECTED_SECTIONS,
    " M7.3A sections; found ",
    uniqueN(
      region_spot$SampleLabel
    ),
    "."
  )
}

if (uniqueN(
  region_spot$CompositeSpotID
) != nrow(
  region_spot
)) {
  stop(
    "M7.3A CompositeSpotID is not unique."
  )
}

if (uniqueN(
  se_spot$CompositeSpotID
) != nrow(
  se_spot
)) {
  stop(
    "M7.1 CompositeSpotID is not unique."
  )
}

# Preserve region-side sample metadata as the formal cohort definition.
region_keep <- region_spot[
  ,
  .(
    CompositeSpotID,
    SampleLabel,
    PatientID,
    Site,
    SpatialRegion
  )
]

se_keep <- se_spot[
  ,
  .(
    CompositeSpotID,
    DetectedGenes,
    SE5,
    SE7
  )
]

dat <- merge(
  region_keep,
  se_keep,
  by = "CompositeSpotID",
  all.x = TRUE,
  all.y = FALSE,
  sort = FALSE
)

if (nrow(
  dat
) != nrow(
  region_keep
)) {
  stop(
    "Merged row count differs from formal M7.3A spot count."
  )
}

if (anyNA(
  dat$DetectedGenes
) ||
    anyNA(
      dat$SE5
    ) ||
    anyNA(
      dat$SE7
    )) {
  stop(
    "One or more M7.3A formal spots failed to match M7.1 SE abundance."
  )
}

if (uniqueN(
  dat$SampleLabel
) != EXPECTED_SECTIONS) {
  stop(
    "Merged data do not contain all ",
    EXPECTED_SECTIONS,
    " formal sections."
  )
}

dat[
  ,
  SpatialRegion := factor(
    as.character(
      SpatialRegion
    ),
    levels = REGION_LEVELS
  )
]

cat(
  "Merged formal spot count: ",
  nrow(dat),
  "\n",
  sep = ""
)

cat(
  "Formal section count: ",
  uniqueN(
    dat$SampleLabel
  ),
  "\n",
  sep = ""
)

# ------------------------------------------------------------------------------
# 4. Section x region summaries
# ------------------------------------------------------------------------------

section_region_list <- list()

for (i in seq_len(
  nrow(
    ANALYSIS_SETS
  )
)) {
  analysis_set <- ANALYSIS_SETS$AnalysisSet[i]
  min_genes <- ANALYSIS_SETS$MinDetectedGenes[i]

  dd <- dat[
    DetectedGenes >= min_genes
  ]

  sec_observed <- dd[
    ,
    .(
      nSpots = .N,
      MeanSE5 = mean(
        SE5,
        na.rm = TRUE
      ),
      MeanSE7 = mean(
        SE7,
        na.rm = TRUE
      )
    ),
    by = .(
      SampleLabel,
      PatientID,
      Site,
      SpatialRegion
    )
  ]

  # Complete every formal section x region combination so that absent regions
  # contribute nSpots=0 to availability denominators rather than disappearing.
  section_meta <- unique(
    dat[
      ,
      .(
        SampleLabel,
        PatientID,
        Site
      )
    ]
  )

  # Explicitly expand each formal section to all seven spatial regions.
  # Do not use merge(..., by = NULL): recent data.table versions require a
  # non-empty 'by' vector for merge.data.table.
  sec_grid <- section_meta[
    ,
    .(
      SpatialRegion = factor(
        REGION_LEVELS,
        levels = REGION_LEVELS
      )
    ),
    by = .(
      SampleLabel,
      PatientID,
      Site
    )
  ]

  sec <- merge(
    sec_grid,
    sec_observed,
    by = c(
      "SampleLabel",
      "PatientID",
      "Site",
      "SpatialRegion"
    ),
    all.x = TRUE,
    sort = FALSE
  )

  sec[
    is.na(
      nSpots
    ),
    nSpots := 0L
  ]

  sec[
    ,
    `:=`(
      AnalysisSet = analysis_set,
      MinDetectedGenes = min_genes,
      Eligible = nSpots >= MIN_SPOTS_PER_SECTION_REGION
    )
  ]

  section_region_list[[analysis_set]] <- sec
}

section_region <- rbindlist(
  section_region_list,
  fill = TRUE,
  use.names = TRUE
)

# ------------------------------------------------------------------------------
# 5. Region availability / spot-count QC
# ------------------------------------------------------------------------------

availability <- section_region[
  ,
  .(
    nSectionRegions = .N,
    nEligible = sum(
      Eligible
    ),
    EligibilityRate = mean(
      Eligible
    ),
    MedianSpots = median(
      nSpots
    ),
    MinSpots = min(
      nSpots
    ),
    MaxSpots = max(
      nSpots
    )
  ),
  by = .(
    AnalysisSet,
    Site,
    SpatialRegion
  )
]

availability[
  ,
  SiteOrder := match(
    Site,
    SITE_LEVELS
  )
]

availability[
  ,
  RegionOrder := match(
    as.character(
      SpatialRegion
    ),
    REGION_LEVELS
  )
]

setorder(
  availability,
  AnalysisSet,
  SiteOrder,
  RegionOrder
)

availability[
  ,
  c(
    "SiteOrder",
    "RegionOrder"
  ) := NULL
]

# ------------------------------------------------------------------------------
# 6. Patient x site x region summaries
#    Equal-section weighting for same-site multiple sections
# ------------------------------------------------------------------------------

eligible_section_region <- section_region[
  Eligible == TRUE
]

patient_site_region <- eligible_section_region[
  ,
  .(
    nSectionsUsed = .N,
    SectionLabels = paste(
      sort(
        SampleLabel
      ),
      collapse = ";"
    ),
    MeanSE5 = mean(
      MeanSE5,
      na.rm = TRUE
    ),
    MeanSE7 = mean(
      MeanSE7,
      na.rm = TRUE
    ),
    MeanRegionSpotsPerSection = mean(
      nSpots
    )
  ),
  by = .(
    AnalysisSet,
    MinDetectedGenes,
    PatientID,
    Site,
    SpatialRegion
  )
]

patient_site_region[
  ,
  PatientNumber := patient_number(
    PatientID
  )
]

patient_site_region[
  ,
  SiteOrder := match(
    Site,
    SITE_LEVELS
  )
]

patient_site_region[
  ,
  RegionOrder := match(
    as.character(
      SpatialRegion
    ),
    REGION_LEVELS
  )
]

setorder(
  patient_site_region,
  AnalysisSet,
  PatientNumber,
  SiteOrder,
  RegionOrder
)

patient_site_region[
  ,
  c(
    "PatientNumber",
    "SiteOrder",
    "RegionOrder"
  ) := NULL
]

# ------------------------------------------------------------------------------
# 7. Site-level spatial profiles
# ------------------------------------------------------------------------------

profile_long <- rbindlist(
  list(
    patient_site_region[
      ,
      .(
        AnalysisSet,
        PatientID,
        Site,
        SpatialRegion,
        SE = "SE5",
        Value = MeanSE5
      )
    ],
    patient_site_region[
      ,
      .(
        AnalysisSet,
        PatientID,
        Site,
        SpatialRegion,
        SE = "SE7",
        Value = MeanSE7
      )
    ]
  ),
  fill = TRUE
)

site_profile_summary <- profile_long[
  ,
  .(
    NPatients = uniqueN(
      PatientID
    ),
    Median = median(
      Value,
      na.rm = TRUE
    ),
    Q1 = as.numeric(
      quantile(
        Value,
        probs = 0.25,
        na.rm = TRUE,
        names = FALSE
      )
    ),
    Q3 = as.numeric(
      quantile(
        Value,
        probs = 0.75,
        na.rm = TRUE,
        names = FALSE
      )
    )
  ),
  by = .(
    AnalysisSet,
    Site,
    SpatialRegion,
    SE
  )
]

site_profile_summary[
  ,
  SiteOrder := match(
    Site,
    SITE_LEVELS
  )
]

site_profile_summary[
  ,
  RegionOrder := match(
    as.character(
      SpatialRegion
    ),
    REGION_LEVELS
  )
]

setorder(
  site_profile_summary,
  AnalysisSet,
  SE,
  SiteOrder,
  RegionOrder
)

site_profile_summary[
  ,
  c(
    "SiteOrder",
    "RegionOrder"
  ) := NULL
]

# ------------------------------------------------------------------------------
# 8. Direct spatial contrasts
# ------------------------------------------------------------------------------

wide <- dcast(
  patient_site_region,
  AnalysisSet +
    MinDetectedGenes +
    PatientID +
    Site ~ SpatialRegion,
  value.var = c(
    "MeanSE5",
    "MeanSE7"
  )
)

contrast_rows <- list()
idx <- 1L

for (r in seq_len(
  nrow(
    wide
  )
)) {
  for (se_name in FOCAL_SES) {
    for (j in seq_len(
      nrow(
        CONTRASTS
      )
    )) {
      contrast_name <- CONTRASTS$Contrast[j]
      region_a <- CONTRASTS$RegionA[j]
      region_b <- CONTRASTS$RegionB[j]

      col_a <- paste0(
        se_name,
        "_",
        region_a
      )

      col_b <- paste0(
        se_name,
        "_",
        region_b
      )

      # dcast value columns are prefixed by value.var names.
      col_a <- paste0(
        "Mean",
        se_name,
        "_",
        region_a
      )

      col_b <- paste0(
        "Mean",
        se_name,
        "_",
        region_b
      )

      value_a <- if (
        col_a %in% names(
          wide
        )
      ) {
        wide[[col_a]][r]
      } else {
        NA_real_
      }

      value_b <- if (
        col_b %in% names(
          wide
        )
      ) {
        wide[[col_b]][r]
      } else {
        NA_real_
      }

      delta <- if (
        is.finite(
          value_a
        ) &&
          is.finite(
            value_b
          )
      ) {
        value_a - value_b
      } else {
        NA_real_
      }

      contrast_rows[[idx]] <- data.table(
        AnalysisSet = wide$AnalysisSet[r],
        MinDetectedGenes = wide$MinDetectedGenes[r],
        PatientID = wide$PatientID[r],
        Site = wide$Site[r],
        SE = se_name,
        Contrast = contrast_name,
        RegionA = region_a,
        RegionB = region_b,
        RegionAValue = value_a,
        RegionBValue = value_b,
        Delta = delta
      )

      idx <- idx + 1L
    }
  }
}

patient_site_contrasts <- rbindlist(
  contrast_rows,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 9. Site-level contrast summaries
# ------------------------------------------------------------------------------

contrast_summary_rows <- list()
idx <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  for (site_name in SITE_LEVELS) {
    for (se_name in FOCAL_SES) {
      for (contrast_name in CONTRASTS$Contrast) {
        vals <- patient_site_contrasts[
          AnalysisSet == analysis_set &
            Site == site_name &
            SE == se_name &
            Contrast == contrast_name,
          Delta
        ]

        z <- safe_wilcox_onesample(
          vals
        )

        contrast_summary_rows[[idx]] <- data.table(
          AnalysisSet = analysis_set,
          Site = site_name,
          SE = se_name,
          Contrast = contrast_name,
          N = as.integer(
            z["N"]
          ),
          MedianDelta = unname(
            z["Median"]
          ),
          Positive = as.integer(
            z["Positive"]
          ),
          Negative = as.integer(
            z["Negative"]
          ),
          Zero = as.integer(
            z["Zero"]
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

site_contrast_summary <- rbindlist(
  contrast_summary_rows,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 10. Matched cross-site comparison of spatial contrasts
#     Describes whether spatial realization differs between sites
# ------------------------------------------------------------------------------

matched_rows <- list()
idx <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  dd <- patient_site_contrasts[
    AnalysisSet == analysis_set &
      is.finite(
        Delta
      )
  ]

  for (se_name in FOCAL_SES) {
    for (contrast_name in CONTRASTS$Contrast) {
      xx <- dd[
        SE == se_name &
          Contrast == contrast_name
      ]

      for (site_pair in list(
        c(
          "LiM",
          "LuM"
        ),
        c(
          "LiM",
          "PerM"
        ),
        c(
          "LuM",
          "PerM"
        )
      )) {
        s1 <- site_pair[1]
        s2 <- site_pair[2]

        a <- xx[
          Site == s1,
          .(
            PatientID,
            Delta1 = Delta
          )
        ]

        b <- xx[
          Site == s2,
          .(
            PatientID,
            Delta2 = Delta
          )
        ]

        mm <- merge(
          a,
          b,
          by = "PatientID",
          all = FALSE
        )

        if (nrow(
          mm
        ) == 0L) {
          next
        }

        z <- safe_wilcox_paired(
          mm$Delta1,
          mm$Delta2
        )

        matched_rows[[idx]] <- data.table(
          AnalysisSet = analysis_set,
          SE = se_name,
          Contrast = contrast_name,
          Site1 = s1,
          Site2 = s2,
          SitePair = paste0(
            s1,
            "_vs_",
            s2
          ),
          N = as.integer(
            z["N"]
          ),
          MedianDelta_Site1 = median(
            mm$Delta1,
            na.rm = TRUE
          ),
          MedianDelta_Site2 = median(
            mm$Delta2,
            na.rm = TRUE
          ),
          Median_Site1_minus_Site2 = unname(
            z["MedianDifference"]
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

matched_cross_site_contrasts <- rbindlist(
  matched_rows,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 11. Main-vs-sensitivity sign agreement for direct contrasts
# ------------------------------------------------------------------------------

main_contrast <- patient_site_contrasts[
  AnalysisSet == "Main_AllSpots" &
    is.finite(
      Delta
    ),
  .(
    PatientID,
    Site,
    SE,
    Contrast,
    MainDelta = Delta
  )
]

sens_contrast <- patient_site_contrasts[
  AnalysisSet == "Sensitivity_Genes_ge_200" &
    is.finite(
      Delta
    ),
  .(
    PatientID,
    Site,
    SE,
    Contrast,
    SensDelta = Delta
  )
]

contrast_sensitivity <- merge(
  main_contrast,
  sens_contrast,
  by = c(
    "PatientID",
    "Site",
    "SE",
    "Contrast"
  ),
  all = FALSE
)

contrast_sensitivity_summary <- contrast_sensitivity[
  ,
  .(
    N = .N,
    SignAgreement = mean(
      sign(
        MainDelta
      ) == sign(
        SensDelta
      )
    ),
    MedianAbsDifference = median(
      abs(
        MainDelta - SensDelta
      ),
      na.rm = TRUE
    )
  ),
  by = .(
    Site,
    SE,
    Contrast
  )
]

# ------------------------------------------------------------------------------
# 12. Save tables
# ------------------------------------------------------------------------------

safe_write_tsv(
  section_region,
  file.path(
    out_dir,
    "M7_3B_section_region_SE5_SE7.tsv"
  )
)

safe_write_tsv(
  availability,
  file.path(
    out_dir,
    "M7_3B_region_availability.tsv"
  )
)

safe_write_tsv(
  patient_site_region,
  file.path(
    out_dir,
    "M7_3B_patient_site_region_SE5_SE7.tsv"
  )
)

safe_write_tsv(
  site_profile_summary,
  file.path(
    out_dir,
    "M7_3B_site_spatial_profile_summary.tsv"
  )
)

safe_write_tsv(
  patient_site_contrasts,
  file.path(
    out_dir,
    "M7_3B_patient_site_spatial_contrasts.tsv"
  )
)

safe_write_tsv(
  site_contrast_summary,
  file.path(
    out_dir,
    "M7_3B_site_spatial_contrast_summary.tsv"
  )
)

safe_write_tsv(
  matched_cross_site_contrasts,
  file.path(
    out_dir,
    "M7_3B_matched_cross_site_spatial_contrasts.tsv"
  )
)

safe_write_tsv(
  contrast_sensitivity_summary,
  file.path(
    out_dir,
    "M7_3B_contrast_sensitivity_summary.tsv"
  )
)

# ------------------------------------------------------------------------------
# 13. Main-analysis plots
# ------------------------------------------------------------------------------

main_profile <- profile_long[
  AnalysisSet == "Main_AllSpots"
]

main_profile[
  ,
  SpatialRegion := factor(
    as.character(
      SpatialRegion
    ),
    levels = REGION_LEVELS
  )
]

# A. SE5 full spatial profile.
p_se5 <- ggplot(
  main_profile[
    SE == "SE5"
  ],
  aes(
    x = SpatialRegion,
    y = Value,
    group = PatientID
  )
) +
  geom_line(
    alpha = 0.25,
    linewidth = 0.45
  ) +
  geom_point(
    alpha = 0.40,
    size = 1.2
  ) +
  stat_summary(
    aes(
      group = 1
    ),
    fun = median,
    geom = "line",
    linewidth = 1.0
  ) +
  stat_summary(
    aes(
      group = 1
    ),
    fun = median,
    geom = "point",
    size = 2.2
  ) +
  facet_wrap(
    ~Site,
    scales = "free_y"
  ) +
  labs(
    title = "SE5 across the tumour-boundary spatial axis",
    subtitle = "Patient-level profiles; same-site multiple sections are equal-weight averaged",
    x = NULL,
    y = "Mean spot-level SE5 abundance"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    )
  )

ggsave(
  file.path(
    plot_dir,
    "M7_3B_A_SE5_spatial_profile.pdf"
  ),
  p_se5,
  width = 11,
  height = 7
)

# B. SE7 full spatial profile.
p_se7 <- ggplot(
  main_profile[
    SE == "SE7"
  ],
  aes(
    x = SpatialRegion,
    y = Value,
    group = PatientID
  )
) +
  geom_line(
    alpha = 0.25,
    linewidth = 0.45
  ) +
  geom_point(
    alpha = 0.40,
    size = 1.2
  ) +
  stat_summary(
    aes(
      group = 1
    ),
    fun = median,
    geom = "line",
    linewidth = 1.0
  ) +
  stat_summary(
    aes(
      group = 1
    ),
    fun = median,
    geom = "point",
    size = 2.2
  ) +
  facet_wrap(
    ~Site,
    scales = "free_y"
  ) +
  labs(
    title = "SE7 across the tumour-boundary spatial axis",
    subtitle = "Patient-level profiles; same-site multiple sections are equal-weight averaged",
    x = NULL,
    y = "Mean spot-level SE7 abundance"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    )
  )

ggsave(
  file.path(
    plot_dir,
    "M7_3B_B_SE7_spatial_profile.pdf"
  ),
  p_se7,
  width = 11,
  height = 7
)

# C. Direct spatial contrasts.
main_contrast_plot <- patient_site_contrasts[
  AnalysisSet == "Main_AllSpots" &
    is.finite(
      Delta
    )
]

main_contrast_plot[
  ,
  Contrast := factor(
    Contrast,
    levels = CONTRASTS$Contrast
  )
]

main_contrast_plot[
  ,
  Site := factor(
    Site,
    levels = SITE_LEVELS
  )
]

p_contrast <- ggplot(
  main_contrast_plot,
  aes(
    x = Site,
    y = Delta
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.4
  ) +
  geom_boxplot(
    width = 0.5,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.08,
    height = 0,
    size = 1.8
  ) +
  facet_grid(
    SE ~ Contrast,
    scales = "free_y"
  ) +
  labs(
    title = "Direct SE5 / SE7 spatial contrasts",
    subtitle = "Patient is the statistical unit",
    x = NULL,
    y = "Difference in mean SE abundance"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 20,
      hjust = 1
    )
  )

ggsave(
  file.path(
    plot_dir,
    "M7_3B_C_spatial_contrasts.pdf"
  ),
  p_contrast,
  width = 12,
  height = 7
)

# D. Region availability.
main_availability <- availability[
  AnalysisSet == "Main_AllSpots"
]

main_availability[
  ,
  SpatialRegion := factor(
    as.character(
      SpatialRegion
    ),
    levels = REGION_LEVELS
  )
]

main_availability[
  ,
  Site := factor(
    Site,
    levels = SITE_LEVELS
  )
]

p_avail <- ggplot(
  main_availability,
  aes(
    x = SpatialRegion,
    y = EligibilityRate
  )
) +
  geom_col() +
  facet_wrap(
    ~Site
  ) +
  coord_cartesian(
    ylim = c(
      0,
      1
    )
  ) +
  labs(
    title = "Availability of section-region estimates",
    subtitle = paste0(
      "Eligible = >= ",
      MIN_SPOTS_PER_SECTION_REGION,
      " spots per section-region"
    ),
    x = NULL,
    y = "Eligible section proportion"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    )
  )

ggsave(
  file.path(
    plot_dir,
    "M7_3B_D_region_availability.pdf"
  ),
  p_avail,
  width = 10,
  height = 6
)

# ------------------------------------------------------------------------------
# 14. Report
# ------------------------------------------------------------------------------

main_profile_table <- site_profile_summary[
  AnalysisSet == "Main_AllSpots"
]

main_contrast_table <- site_contrast_summary[
  AnalysisSet == "Main_AllSpots"
]

main_matched_table <- matched_cross_site_contrasts[
  AnalysisSet == "Main_AllSpots"
]

report_lines <- c(
  paste0(
    "SCRIPT VERSION: ",
    VERSION
  ),
  "",
  "M7.3B SE5 / SE7 across the tumour-boundary spatial axis",
  "========================================================",
  "",
  "[ANALYSIS DESIGN]",
  "Formal cohort: 48 M7.3A sections (Core49_candidate excluding Pt-1B).",
  "Spatial regions are frozen from M7.3A and are not recalculated here.",
  paste0(
    "Minimum usable section-region size: ",
    MIN_SPOTS_PER_SECTION_REGION,
    " spots."
  ),
  "Spot number affects estimate precision but not patient weight.",
  "Same-patient same-site multiple sections are equal-weight averaged.",
  "Patient is the inferential unit.",
  "",
  "[SE QUANTITY]",
  "Main quantity: mean original spot-level DeconvoluteSE abundance of SE5 / SE7.",
  "CLR is not used for this spatial-localization analysis.",
  "",
  "[SPATIAL AXIS]",
  paste(
    REGION_LEVELS,
    collapse = " -> "
  ),
  "",
  "[DIRECT CONTRASTS]",
  "Edge_minus_Core: tumour-side boundary enrichment.",
  "Juxta_minus_Edge: shift across the tumour boundary.",
  "Juxta_minus_Distal3_4: juxta enrichment on the non-tumour side.",
  "",
  "[REGION AVAILABILITY - MAIN]",
  paste(
    capture.output(
      print(
        availability[
          AnalysisSet == "Main_AllSpots"
        ]
      )
    ),
    collapse = "\n"
  ),
  "",
  "[SITE SPATIAL PROFILES - MAIN]",
  paste(
    capture.output(
      print(
        main_profile_table
      )
    ),
    collapse = "\n"
  ),
  "",
  "[DIRECT SPATIAL CONTRASTS - MAIN]",
  paste(
    capture.output(
      print(
        main_contrast_table
      )
    ),
    collapse = "\n"
  ),
  "",
  "[MATCHED CROSS-SITE CONTRAST COMPARISONS - MAIN]",
  paste(
    capture.output(
      print(
        main_matched_table
      )
    ),
    collapse = "\n"
  ),
  "",
  "[GENES>=200 SENSITIVITY]",
  paste(
    capture.output(
      print(
        contrast_sensitivity_summary
      )
    ),
    collapse = "\n"
  ),
  "",
  "[INTERPRETATION BOUNDARIES]",
  "1. Do not compare raw spot counts as biological abundance.",
  "2. Do not treat spots as independent biological replicates.",
  "3. A missing Core / Distal region removes only that specific contrast.",
  "4. Spatial contrasts are interpreted together with the full region profile.",
  "5. No new SE screening is performed; SE5 and SE7 remain the frozen focal SEs.",
  "",
  "[NEXT]",
  "Interpret the full spatial profiles first, then use the direct contrasts to",
  "decide whether LiM / LuM share the same spatial realization and whether PerM",
  "differs at the tumour boundary."
)

writeLines(
  report_lines,
  file.path(
    out_dir,
    "M7_3B_report.txt"
  )
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    out_dir,
    "M7_3B_sessionInfo.txt"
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
