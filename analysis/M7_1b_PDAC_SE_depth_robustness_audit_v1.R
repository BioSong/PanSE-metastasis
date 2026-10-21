# ==============================================================================
# M7_1b_PDAC_SE_depth_robustness_audit_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.1b depth robustness audit
#
# PURPOSE
#   Technical robustness audit of the formal M7.1 Visium SE recovery.
#
#   This script does NOT rerun SpatialEcoTyper.
#   It uses the existing combined spot-level result:
#     M7_1_all_human_spot_SE_abundance.rds
#
#   Main questions:
#     1) How many spots are retained under light transcript-complexity filters?
#     2) Does each sample's 9-SE composition remain stable after filtering?
#     3) Are SE5 / SE7 estimates stable?
#     4) Does the across-sample association between sequencing depth and SE
#        abundance attenuate after filtering?
#
# VERSION: v1.0
# DATE: 2026-09-08
#
# VERSIONING RULE
#   Only the SCRIPT filename carries a code-revision suffix (_v1.R, _v2.R, ...).
#   Output folders/files do NOT carry code-revision suffixes.
#
# INPUT
#   ./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025/M7_1_SE_recovery/
#       M7_1_all_human_spot_SE_abundance.rds
#       M7_1_sample_QC.tsv
#
# OUTPUT
#   ./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025/
#       M7_1_SE_recovery/depth_robustness/
#
#       M7_1b_sample_retention.tsv
#       M7_1b_sample_profiles_by_filter.tsv
#       M7_1b_profile_stability.tsv
#       M7_1b_depth_SE_associations.tsv
#       M7_1b_QC_report.txt
#
#       plots/
#         M7_1b_spot_retention_by_filter.pdf
#         M7_1b_profile_stability_by_filter.pdf
#         M7_1b_SE5_filter_stability.pdf
#         M7_1b_SE7_filter_stability.pdf
#         M7_1b_depth_association_diagnostic.pdf
#
# ANALYSIS RULES
#   - No biological Primary/LiM/LuM/PerM comparison is performed here.
#   - Core49 is used for across-sample depth-association diagnostics.
#   - All 55 human sections are retained for per-sample robustness assessment.
#   - Additional primary multiregion sections are never treated as independent
#     biological n in the association analysis.
#   - DetectedGenes thresholds are sensitivity conditions, NOT final QC cutoffs.
# ==============================================================================

VERSION <- "M7_1b_PDAC_SE_depth_robustness_audit_v1.0"
cat("Running", VERSION, "\n")

# Self-parse when called via Rscript.
.args_all <- commandArgs(trailingOnly = FALSE)
.file_arg <- grep("^--file=", .args_all, value = TRUE)
if (length(.file_arg) == 1L) {
  .this_file <- sub("^--file=", "", .file_arg)
  tryCatch(
    parse(file = .this_file),
    error = function(e) stop("Self-parse failed: ", conditionMessage(e))
  )
}

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. Settings
# ------------------------------------------------------------------------------

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"
m71_dir <- file.path(results_root, "M7_1_SE_recovery")

spot_rds <- file.path(
  m71_dir,
  "M7_1_all_human_spot_SE_abundance.rds"
)

sample_qc_file <- file.path(
  m71_dir,
  "M7_1_sample_QC.tsv"
)

out_dir <- file.path(
  m71_dir,
  "depth_robustness"
)

plot_dir <- file.path(
  out_dir,
  "plots"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# Sensitivity conditions.
# "All" means all Space Ranger filtered spots retained in M7.1.
FILTERS <- data.frame(
  Filter = c(
    "All",
    "Genes_ge_100",
    "Genes_ge_200",
    "Genes_ge_500"
  ),
  MinDetectedGenes = c(
    0L,
    100L,
    200L,
    500L
  ),
  stringsAsFactors = FALSE
)

MIN_SPOTS_FOR_PROFILE <- 20L

# Small pseudocount for 9-SE CLR/Aitchison calculations.
CLR_PSEUDOCOUNT <- 1e-8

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
    paste(missing_pkgs, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------------------------

safe_write_tsv <- function(x, path) {
  dt <- copy(as.data.table(x))

  chr_cols <- names(dt)[
    vapply(dt, is.character, logical(1))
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

clr_transform <- function(x, pseudocount = CLR_PSEUDOCOUNT) {
  x <- as.numeric(x)

  if (any(!is.finite(x))) {
    return(rep(NA_real_, length(x)))
  }

  if (any(x < 0)) {
    stop("Negative values supplied to clr_transform().")
  }

  x <- x + pseudocount
  x <- x / sum(x)

  lx <- log(x)
  lx - mean(lx)
}

aitchison_distance <- function(x, y) {
  cx <- clr_transform(x)
  cy <- clr_transform(y)

  if (any(!is.finite(cx)) || any(!is.finite(cy))) {
    return(NA_real_)
  }

  sqrt(sum((cx - cy)^2))
}

safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) < 4L) {
    return(c(rho = NA_real_, p = NA_real_, n = sum(ok)))
  }

  if (length(unique(x[ok])) < 2L ||
      length(unique(y[ok])) < 2L) {
    return(c(rho = NA_real_, p = NA_real_, n = sum(ok)))
  }

  z <- suppressWarnings(
    cor.test(
      x[ok],
      y[ok],
      method = "spearman",
      exact = FALSE
    )
  )

  c(
    rho = unname(z$estimate),
    p = z$p.value,
    n = sum(ok)
  )
}

patient_number <- function(x) {
  suppressWarnings(
    as.integer(
      gsub("[^0-9]", "", x)
    )
  )
}

# ------------------------------------------------------------------------------
# 3. Load M7.1 formal outputs
# ------------------------------------------------------------------------------

if (!file.exists(spot_rds)) {
  stop(
    "Combined spot-level RDS not found: ",
    spot_rds
  )
}

if (!file.exists(sample_qc_file)) {
  stop(
    "Sample QC table not found: ",
    sample_qc_file
  )
}

spot <- readRDS(spot_rds)
spot <- as.data.table(spot)

sample_qc <- fread(
  sample_qc_file,
  na.strings = c("NA", "")
)

expected_se <- paste0("SE", 1:9)

required_spot_cols <- c(
  "CompositeSpotID",
  "Barcode",
  "GSM",
  "SampleLabel",
  "PatientID",
  "Site",
  "AnalysisCohort",
  "DetectedGenes",
  expected_se
)

missing_spot_cols <- setdiff(
  required_spot_cols,
  names(spot)
)

if (length(missing_spot_cols) > 0L) {
  stop(
    "Spot RDS missing required columns: ",
    paste(missing_spot_cols, collapse = ", ")
  )
}

if (nrow(spot) != 142641L) {
  warning(
    "Expected 142,641 combined human spots from M7.1 report; found ",
    nrow(spot), "."
  )
}

if (uniqueN(spot$SampleLabel) != 55L) {
  stop(
    "Expected 55 human sections; found ",
    uniqueN(spot$SampleLabel), "."
  )
}

if (anyDuplicated(spot$CompositeSpotID)) {
  stop("Duplicate CompositeSpotID detected.")
}

# Freeze sample metadata from spot object.
sample_meta <- unique(
  spot[
    ,
    .(
      GSM,
      SampleLabel,
      PatientID,
      Site,
      AnalysisCohort
    )
  ]
)

if (nrow(sample_meta) != 55L) {
  stop(
    "Expected exactly one metadata row per section; found ",
    nrow(sample_meta), "."
  )
}

sample_meta[, PatientNumber := patient_number(PatientID)]
sample_meta[
  ,
  SiteOrder := match(
    Site,
    c("Primary", "LiM", "LuM", "PerM")
  )
]

setorder(
  sample_meta,
  PatientNumber,
  SiteOrder,
  SampleLabel
)

sample_order <- sample_meta$SampleLabel

# ------------------------------------------------------------------------------
# 4. Recompute sample profiles under each depth filter
# ------------------------------------------------------------------------------

retention_list <- list()
profile_list <- list()

for (i in seq_len(nrow(FILTERS))) {

  filter_name <- FILTERS$Filter[i]
  min_genes <- FILTERS$MinDetectedGenes[i]

  cat(
    "Filter:",
    filter_name,
    "| DetectedGenes >=",
    min_genes,
    "\n"
  )

  dd <- spot[
    DetectedGenes >= min_genes
  ]

  # Per-sample retention.
  ret <- dd[
    ,
    .(
      nRetainedSpots = .N,
      MedianDetectedGenes_Retained = median(
        DetectedGenes,
        na.rm = TRUE
      ),
      MedianTotalCounts_Retained = if (
        "TotalCounts" %in% names(dd)
      ) {
        median(
          TotalCounts,
          na.rm = TRUE
        )
      } else {
        NA_real_
      }
    ),
    by = .(
      GSM,
      SampleLabel,
      PatientID,
      Site,
      AnalysisCohort
    )
  ]

  total_by_sample <- spot[
    ,
    .(
      nOriginalSpots = .N
    ),
    by = SampleLabel
  ]

  ret <- merge(
    ret,
    total_by_sample,
    by = "SampleLabel",
    all.x = TRUE,
    sort = FALSE
  )

  ret[
    ,
    RetainedFraction := nRetainedSpots / nOriginalSpots
  ]

  ret[, Filter := filter_name]
  ret[, MinDetectedGenes := min_genes]

  retention_list[[filter_name]] <- ret

  # Only compute a sample profile when enough retained spots remain.
  prof <- dd[
    ,
    c(
      list(
        nRetainedSpots = .N
      ),
      lapply(
        .SD,
        mean,
        na.rm = TRUE
      )
    ),
    by = .(
      GSM,
      SampleLabel,
      PatientID,
      Site,
      AnalysisCohort
    ),
    .SDcols = c(
      expected_se,
      if ("nonSE" %in% names(dd)) "nonSE" else NULL
    )
  ]

  prof[
    nRetainedSpots < MIN_SPOTS_FOR_PROFILE,
    c(
      expected_se,
      if ("nonSE" %in% names(prof)) "nonSE" else NULL
    ) := NA_real_
  ]

  prof[, Filter := filter_name]
  prof[, MinDetectedGenes := min_genes]

  profile_list[[filter_name]] <- prof
}

retention_all <- rbindlist(
  retention_list,
  fill = TRUE,
  use.names = TRUE
)

profiles_all <- rbindlist(
  profile_list,
  fill = TRUE,
  use.names = TRUE
)

# Complete all sample x filter combinations, so samples with 0 retained spots
# are visible rather than silently disappearing.
all_grid <- CJ(
  SampleLabel = sample_order,
  Filter = FILTERS$Filter,
  unique = TRUE
)

all_grid <- merge(
  all_grid,
  sample_meta[
    ,
    .(
      GSM,
      SampleLabel,
      PatientID,
      Site,
      AnalysisCohort
    )
  ],
  by = "SampleLabel",
  all.x = TRUE,
  sort = FALSE
)

all_grid <- merge(
  all_grid,
  FILTERS,
  by = "Filter",
  all.x = TRUE,
  sort = FALSE
)

retention_all <- merge(
  all_grid,
  retention_all[
    ,
    .(
      SampleLabel,
      Filter,
      nRetainedSpots,
      MedianDetectedGenes_Retained,
      MedianTotalCounts_Retained,
      nOriginalSpots,
      RetainedFraction
    )
  ],
  by = c("SampleLabel", "Filter"),
  all.x = TRUE,
  sort = FALSE
)

retention_all[
  is.na(nRetainedSpots),
  `:=`(
    nRetainedSpots = 0L,
    RetainedFraction = 0
  )
]

profiles_all <- merge(
  all_grid,
  profiles_all[
    ,
    c(
      "SampleLabel",
      "Filter",
      "nRetainedSpots",
      expected_se,
      if ("nonSE" %in% names(profiles_all)) "nonSE" else NULL
    ),
    with = FALSE
  ],
  by = c("SampleLabel", "Filter"),
  all.x = TRUE,
  sort = FALSE
)

# ------------------------------------------------------------------------------
# 5. Profile stability relative to the unfiltered M7.1 result
# ------------------------------------------------------------------------------

all_profile <- profiles_all[
  Filter == "All",
  c(
    "SampleLabel",
    expected_se,
    if ("nonSE" %in% names(profiles_all)) "nonSE" else NULL
  ),
  with = FALSE
]

setnames(
  all_profile,
  old = expected_se,
  new = paste0(expected_se, "_All")
)

if ("nonSE" %in% names(all_profile)) {
  setnames(
    all_profile,
    "nonSE",
    "nonSE_All"
  )
}

profiles_for_stability <- merge(
  profiles_all,
  all_profile,
  by = "SampleLabel",
  all.x = TRUE,
  sort = FALSE
)

stability_list <- vector(
  "list",
  nrow(profiles_for_stability)
)

for (i in seq_len(nrow(profiles_for_stability))) {

  z <- profiles_for_stability[i]

  current_vec <- as.numeric(
    z[
      ,
      ..expected_se
    ]
  )

  baseline_vec <- as.numeric(
    z[
      ,
      paste0(expected_se, "_All"),
      with = FALSE
    ]
  )

  stability_list[[i]] <- data.table(
    GSM = z$GSM,
    SampleLabel = z$SampleLabel,
    PatientID = z$PatientID,
    Site = z$Site,
    AnalysisCohort = z$AnalysisCohort,
    Filter = z$Filter,
    MinDetectedGenes = z$MinDetectedGenes,
    nRetainedSpots = z$nRetainedSpots,

    AitchisonDistance_to_All = if (
      all(is.finite(current_vec)) &&
      all(is.finite(baseline_vec))
    ) {
      aitchison_distance(
        current_vec,
        baseline_vec
      )
    } else {
      NA_real_
    },

    SE5_Mean = z$SE5,
    SE5_All = z$SE5_All,
    SE5_DeltaRaw = z$SE5 - z$SE5_All,

    SE7_Mean = z$SE7,
    SE7_All = z$SE7_All,
    SE7_DeltaRaw = z$SE7 - z$SE7_All,

    SumSE1to9 = if (
      all(is.finite(current_vec))
    ) {
      sum(current_vec)
    } else {
      NA_real_
    },

    nonSE_Mean = if (
      "nonSE" %in% names(z)
    ) {
      z$nonSE
    } else {
      NA_real_
    },

    nonSE_All = if (
      "nonSE_All" %in% names(z)
    ) {
      z$nonSE_All
    } else {
      NA_real_
    },

    nonSE_DeltaRaw = if (
      all(
        c(
          "nonSE",
          "nonSE_All"
        ) %in% names(z)
      )
    ) {
      z$nonSE - z$nonSE_All
    } else {
      NA_real_
    }
  )
}

stability_all <- rbindlist(
  stability_list,
  fill = TRUE
)

stability_all <- merge(
  stability_all,
  retention_all[
    ,
    .(
      SampleLabel,
      Filter,
      nOriginalSpots,
      RetainedFraction,
      MedianDetectedGenes_Retained,
      MedianTotalCounts_Retained
    )
  ],
  by = c(
    "SampleLabel",
    "Filter"
  ),
  all.x = TRUE,
  sort = FALSE
)

# ------------------------------------------------------------------------------
# 6. Across-sample depth-SE association diagnostics
# ------------------------------------------------------------------------------

# Use the ORIGINAL M7.1 sample median depth as the technical depth axis.
depth_meta <- sample_qc[
  ,
  .(
    SampleLabel,
    OriginalMedianDetectedGenes = MedianDetectedGenes,
    OriginalMedianTotalCounts = MedianTotalCounts
  )
]

profiles_depth <- merge(
  profiles_all,
  depth_meta,
  by = "SampleLabel",
  all.x = TRUE,
  sort = FALSE
)

# Only Core49 for association tests to avoid overweighting the 4 patients with
# additional primary regions.
core_profiles <- profiles_depth[
  AnalysisCohort == "Core49_candidate"
]

association_rows <- list()
idx <- 1L

for (filter_name in FILTERS$Filter) {

  dd_filter <- core_profiles[
    Filter == filter_name
  ]

  # Overall Core49 and site-stratified diagnostics.
  strata <- c(
    "Core49_all",
    "Primary",
    "LiM",
    "LuM",
    "PerM"
  )

  for (stratum in strata) {

    dd <- if (stratum == "Core49_all") {
      dd_filter
    } else {
      dd_filter[Site == stratum]
    }

    for (se_name in c(expected_se, "nonSE")) {

      if (!se_name %in% names(dd)) {
        next
      }

      z <- safe_spearman(
        dd$OriginalMedianDetectedGenes,
        dd[[se_name]]
      )

      association_rows[[idx]] <- data.table(
        Filter = filter_name,
        Stratum = stratum,
        SE = se_name,
        Rho_vs_OriginalMedianDetectedGenes = unname(z["rho"]),
        P = unname(z["p"]),
        N = as.integer(z["n"])
      )

      idx <- idx + 1L
    }
  }
}

association_all <- rbindlist(
  association_rows,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 7. Ordered outputs
# ------------------------------------------------------------------------------

filter_levels <- FILTERS$Filter

retention_all[
  ,
  Filter := factor(
    Filter,
    levels = filter_levels
  )
]

stability_all[
  ,
  Filter := factor(
    Filter,
    levels = filter_levels
  )
]

profiles_all[
  ,
  Filter := factor(
    Filter,
    levels = filter_levels
  )
]

association_all[
  ,
  Filter := factor(
    Filter,
    levels = filter_levels
  )
]

for (dt_name in c(
  "retention_all",
  "stability_all",
  "profiles_all"
)) {

  dt <- get(dt_name)

  dt[, PatientNumber := patient_number(PatientID)]
  dt[
    ,
    SiteOrder := match(
      Site,
      c("Primary", "LiM", "LuM", "PerM")
    )
  ]

  setorderv(
    dt,
    c(
      "PatientNumber",
      "SiteOrder",
      "SampleLabel",
      "Filter"
    )
  )

  dt[
    ,
    c(
      "PatientNumber",
      "SiteOrder"
    ) := NULL
  ]

  assign(
    dt_name,
    dt,
    envir = .GlobalEnv
  )
}

setorder(
  association_all,
  Filter,
  Stratum,
  SE
)

safe_write_tsv(
  retention_all,
  file.path(
    out_dir,
    "M7_1b_sample_retention.tsv"
  )
)

safe_write_tsv(
  profiles_all,
  file.path(
    out_dir,
    "M7_1b_sample_profiles_by_filter.tsv"
  )
)

safe_write_tsv(
  stability_all,
  file.path(
    out_dir,
    "M7_1b_profile_stability.tsv"
  )
)

safe_write_tsv(
  association_all,
  file.path(
    out_dir,
    "M7_1b_depth_SE_associations.tsv"
  )
)

# ------------------------------------------------------------------------------
# 8. QC plots
# ------------------------------------------------------------------------------

# Plot order.
plot_order <- sample_order

# A. Retained spot fraction.
p_ret <- ggplot(
  retention_all[
    Filter != "All"
  ],
  aes(
    x = factor(
      SampleLabel,
      levels = plot_order
    ),
    y = RetainedFraction,
    shape = Filter
  )
) +
  geom_point(
    size = 1.8,
    alpha = 0.85
  ) +
  coord_cartesian(
    ylim = c(0, 1)
  ) +
  labs(
    title = "Spot retention under transcript-complexity filters",
    x = "Sample",
    y = "Retained fraction",
    shape = "Filter"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 6
    )
  )

ggsave(
  file.path(
    plot_dir,
    "M7_1b_spot_retention_by_filter.pdf"
  ),
  p_ret,
  width = 12,
  height = 5
)

# B. Aitchison distance from unfiltered 9-SE profile.
p_ait <- ggplot(
  stability_all[
    Filter != "All"
  ],
  aes(
    x = factor(
      SampleLabel,
      levels = plot_order
    ),
    y = AitchisonDistance_to_All,
    shape = Filter
  )
) +
  geom_point(
    size = 1.8,
    alpha = 0.85
  ) +
  labs(
    title = "9-SE compositional stability after depth filtering",
    subtitle = "Aitchison distance from each sample's unfiltered M7.1 profile",
    x = "Sample",
    y = "Aitchison distance to All",
    shape = "Filter"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 6
    )
  )

ggsave(
  file.path(
    plot_dir,
    "M7_1b_profile_stability_by_filter.pdf"
  ),
  p_ait,
  width = 12,
  height = 5
)

# C/D. SE5 and SE7 raw mean changes.
for (se_name in c("SE5", "SE7")) {

  y_col <- paste0(se_name, "_Mean")
  y_all_col <- paste0(se_name, "_All")

  dd <- copy(
    stability_all
  )

  # Baseline + threshold profiles in long form.
  plot_dt <- rbindlist(
    list(
      unique(
        dd[
          ,
          .(
            SampleLabel,
            PatientID,
            Site,
            AnalysisCohort,
            Filter = factor(
              "All",
              levels = filter_levels
            ),
            Value = get(
              y_all_col
            )
          )
        ]
      ),
      dd[
        Filter != "All",
        .(
          SampleLabel,
          PatientID,
          Site,
          AnalysisCohort,
          Filter,
          Value = get(
            y_col
          )
        )
      ]
    ),
    fill = TRUE
  )

  plot_dt[
    ,
    Filter := factor(
      Filter,
      levels = filter_levels
    )
  ]

  p <- ggplot(
    plot_dt,
    aes(
      x = Filter,
      y = Value,
      group = SampleLabel
    )
  ) +
    geom_line(
      alpha = 0.25
    ) +
    geom_point(
      size = 0.9,
      alpha = 0.65
    ) +
    labs(
      title = paste0(
        se_name,
        " sample-mean stability across depth filters"
      ),
      x = NULL,
      y = paste0(
        "Mean ",
        se_name,
        " abundance"
      )
    ) +
    theme_bw()

  ggsave(
    file.path(
      plot_dir,
      paste0(
        "M7_1b_",
        se_name,
        "_filter_stability.pdf"
      )
    ),
    p,
    width = 7,
    height = 5
  )
}

# E. Diagnostic depth associations for selected SEs.
assoc_plot_dt <- association_all[
  Stratum == "Core49_all" &
    SE %in% c(
      "SE1",
      "SE5",
      "SE7",
      "SE8",
      "nonSE"
    )
]

p_assoc <- ggplot(
  assoc_plot_dt,
  aes(
    x = Filter,
    y = Rho_vs_OriginalMedianDetectedGenes,
    group = SE,
    linetype = SE
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.4
  ) +
  geom_line(
    linewidth = 0.7
  ) +
  geom_point(
    size = 1.8
  ) +
  coord_cartesian(
    ylim = c(-1, 1)
  ) +
  labs(
    title = "Depth association after spot-complexity filtering",
    subtitle = "Core49; Spearman rho against original section median detected genes",
    x = NULL,
    y = "Spearman rho",
    linetype = "Component"
  ) +
  theme_bw()

ggsave(
  file.path(
    plot_dir,
    "M7_1b_depth_association_diagnostic.pdf"
  ),
  p_assoc,
  width = 8,
  height = 5
)

# ------------------------------------------------------------------------------
# 9. Summary report
# ------------------------------------------------------------------------------

# Worst retention by threshold.
ret_summary <- retention_all[
  Filter != "All",
  .(
    MinRetainedFraction = min(
      RetainedFraction,
      na.rm = TRUE
    ),
    MedianRetainedFraction = median(
      RetainedFraction,
      na.rm = TRUE
    ),
    nSamples_lt50pct = sum(
      RetainedFraction < 0.5,
      na.rm = TRUE
    ),
    nSamples_lt20pct = sum(
      RetainedFraction < 0.2,
      na.rm = TRUE
    )
  ),
  by = Filter
]

# Profile stability summary.
stab_summary <- stability_all[
  Filter != "All",
  .(
    MedianAitchison = median(
      AitchisonDistance_to_All,
      na.rm = TRUE
    ),
    Q90Aitchison = as.numeric(
      quantile(
        AitchisonDistance_to_All,
        0.90,
        na.rm = TRUE
      )
    ),
    MaxAitchison = max(
      AitchisonDistance_to_All,
      na.rm = TRUE
    ),
    MedianAbsDeltaSE5 = median(
      abs(SE5_DeltaRaw),
      na.rm = TRUE
    ),
    MaxAbsDeltaSE5 = max(
      abs(SE5_DeltaRaw),
      na.rm = TRUE
    ),
    MedianAbsDeltaSE7 = median(
      abs(SE7_DeltaRaw),
      na.rm = TRUE
    ),
    MaxAbsDeltaSE7 = max(
      abs(SE7_DeltaRaw),
      na.rm = TRUE
    )
  ),
  by = Filter
]

# Top unstable samples at the strongest filter.
top_unstable <- stability_all[
  Filter == "Genes_ge_500"
][
  order(
    -AitchisonDistance_to_All
  )
][
  1:min(
    10L,
    .N
  ),
  .(
    SampleLabel,
    PatientID,
    Site,
    AnalysisCohort,
    RetainedFraction,
    AitchisonDistance_to_All,
    SE5_DeltaRaw,
    SE7_DeltaRaw
  )
]

# Core49 depth association table for selected components.
assoc_selected <- association_all[
  Stratum == "Core49_all" &
    SE %in% c(
      "SE1",
      "SE5",
      "SE7",
      "SE8",
      "nonSE"
    )
][
  order(
    SE,
    Filter
  )
]

report_lines <- c(
  paste0(
    "SCRIPT VERSION: ",
    VERSION
  ),
  "",
  "M7.1b PDAC Visium SE depth robustness audit",
  "============================================",
  "",
  "[INPUT]",
  paste0(
    "Combined human spots: ",
    nrow(spot)
  ),
  paste0(
    "Human sections: ",
    uniqueN(spot$SampleLabel)
  ),
  paste0(
    "Core49 sections: ",
    uniqueN(
      spot[
        AnalysisCohort == "Core49_candidate",
        SampleLabel
      ]
    )
  ),
  "",
  "[FILTERS]",
  paste(
    paste0(
      FILTERS$Filter,
      ": DetectedGenes >= ",
      FILTERS$MinDetectedGenes
    ),
    collapse = "\n"
  ),
  "",
  "[SPOT RETENTION]",
  paste(
    capture.output(
      print(ret_summary)
    ),
    collapse = "\n"
  ),
  "",
  "[9-SE PROFILE STABILITY]",
  "Aitchison distance is calculated on the sample-mean SE1-SE9 composition",
  "after renormalizing the 9 SE components to sum to one.",
  paste(
    capture.output(
      print(stab_summary)
    ),
    collapse = "\n"
  ),
  "",
  "[MOST CHANGED SAMPLES AT Genes_ge_500]",
  paste(
    capture.output(
      print(top_unstable)
    ),
    collapse = "\n"
  ),
  "",
  "[CORE49 DEPTH ASSOCIATION DIAGNOSTIC]",
  "Spearman rho uses the original M7.1 section median detected-gene depth.",
  "This is a technical diagnostic, not a biological inference.",
  paste(
    capture.output(
      print(assoc_selected)
    ),
    collapse = "\n"
  ),
  "",
  "[INTERPRETATION RULES]",
  "1. Genes>=100/200/500 are sensitivity conditions, not finalized QC cutoffs.",
  "2. A small Aitchison distance means the sample's 9-SE composition is stable",
  "   to removal of low-complexity spots.",
  "3. SE5/SE7 raw mean deltas are reported separately because these are the",
  "   frozen dual main SE lines from M4 onward.",
  "4. Core49 only is used for across-sample depth-association diagnostics.",
  "5. No sample is automatically excluded by this script.",
  "",
  "[NEXT DECISION]",
  "If most sections retain stable 9-SE profiles and only isolated low-depth",
  "sections are unstable, flag those sections for exclusion/sensitivity rather",
  "than changing the entire M7.1 pipeline.",
  "If many sections show substantial profile shifts or depth associations remain",
  "strong after filtering, do not proceed directly to cross-site inference;",
  "revisit Visium SE quantification / depth calibration first."
)

writeLines(
  report_lines,
  file.path(
    out_dir,
    "M7_1b_QC_report.txt"
  )
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    out_dir,
    "M7_1b_sessionInfo.txt"
  )
)

cat("\nCompleted:", VERSION, "\n")
cat("Output directory:", out_dir, "\n")
cat(
  "Report:",
  file.path(
    out_dir,
    "M7_1b_QC_report.txt"
  ),
  "\n"
)
