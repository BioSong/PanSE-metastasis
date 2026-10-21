# ==============================================================================
# M7_2_PDAC_cross_site_SE_remodeling_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.2 formal cross-site SE remodeling
#
# PURPOSE
#   A. Test whether liver-established metastatic SE remodeling principles
#      generalize to LiM / LuM / PerM in a within-patient design.
#   B. Distinguish remodeling magnitude from remodeling direction.
#   C. Use same-patient same-organ different-locus samples as an internal
#      reference for ordinary lesion heterogeneity.
#
# VERSION: v1.0
# DATE: 2026-09-09
#
# VERSIONING RULE
#   Only the SCRIPT filename carries a code-revision suffix.
#   Output folders/files do NOT carry code-revision suffixes unless the analysis
#   itself is substantively redefined.
#
# FROZEN ANALYSIS RULES
#   1) Core49_candidate is the main design base.
#   2) Pt-1B is excluded from main inference because M7.1b identified it as a
#      severe low-complexity outlier with unstable 9-SE composition.
#   3) The cohort is NOT renamed "Core48"; original cohort labels are retained.
#   4) Six additional primary multiregion sections are excluded from main M7.2.
#   5) Patient is the biological unit.
#   6) Same-patient same-site multiple metastatic sections are aggregated with
#      EQUAL SECTION WEIGHT before patient-site comparison.
#   7) nonSE is excluded from 9-SE CLR/Aitchison geometry.
#   8) Main analysis uses all Space Ranger filtered spots.
#   9) DetectedGenes >=200 is a parallel sensitivity analysis, not the main set.
#  10) SE5 and SE7 are the frozen focal SEs; all-9 is ecological background.
# ==============================================================================

VERSION <- "M7_2_PDAC_cross_site_SE_remodeling_v1.0"
cat("Running", VERSION, "\n")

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
# 0. Paths and settings
# ------------------------------------------------------------------------------

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"
m71_dir <- file.path(results_root, "M7_1_SE_recovery")
spot_rds <- file.path(m71_dir, "M7_1_all_human_spot_SE_abundance.rds")

out_dir <- file.path(results_root, "M7_2_cross_site_SE_remodeling")
plot_dir <- file.path(out_dir, "plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

EXCLUDED_SAMPLE <- "Pt-1B"

ANALYSIS_SETS <- data.frame(
  AnalysisSet = c("Main_AllSpots", "Sensitivity_Genes_ge_200"),
  MinDetectedGenes = c(0L, 200L),
  stringsAsFactors = FALSE
)

MIN_SPOTS_PER_SECTION <- 20L
CLR_PSEUDOCOUNT <- 1e-8
MET_SITE_ORDER <- c("LiM", "LuM", "PerM")
ALL_SITE_ORDER <- c("Primary", MET_SITE_ORDER)
expected_se <- paste0("SE", 1:9)

# ------------------------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------------------------

required_pkgs <- c("data.table", "ggplot2")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs) > 0L) {
  stop("Missing required package(s): ", paste(missing_pkgs, collapse = ", "))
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
  chr_cols <- names(dt)[vapply(dt, is.character, logical(1))]
  for (cc in chr_cols) {
    set(dt, j = cc, value = gsub("[\t\r\n]+", " ", dt[[cc]], perl = TRUE))
  }
  fwrite(dt, path, sep = "\t", quote = FALSE, na = "NA")
}

patient_number <- function(x) {
  suppressWarnings(as.integer(gsub("[^0-9]", "", x)))
}

close_composition <- function(x) {
  x <- as.numeric(x)
  if (any(!is.finite(x))) return(rep(NA_real_, length(x)))
  if (any(x < 0)) stop("Negative values supplied to close_composition().")
  s <- sum(x)
  if (!is.finite(s) || s <= 0) return(rep(NA_real_, length(x)))
  x / s
}

clr_transform <- function(x, pseudocount = CLR_PSEUDOCOUNT) {
  p <- close_composition(x)
  if (any(!is.finite(p))) return(rep(NA_real_, length(p)))
  p <- p + pseudocount
  p <- p / sum(p)
  lp <- log(p)
  lp - mean(lp)
}

aitchison_distance <- function(x, y) {
  cx <- clr_transform(x)
  cy <- clr_transform(y)
  if (any(!is.finite(cx)) || any(!is.finite(cy))) return(NA_real_)
  sqrt(sum((cx - cy)^2))
}

normalized_shannon <- function(x) {
  p <- close_composition(x)
  if (any(!is.finite(p))) return(NA_real_)
  p <- p[p > 0]
  if (length(p) == 0L) return(NA_real_)
  -sum(p * log(p)) / log(9)
}

cosine_similarity <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (!all(is.finite(x)) || !all(is.finite(y))) return(NA_real_)
  nx <- sqrt(sum(x^2))
  ny <- sqrt(sum(y^2))
  if (nx <= 0 || ny <= 0) return(NA_real_)
  sum(x * y) / (nx * ny)
}

angle_degrees <- function(cosine) {
  if (!is.finite(cosine)) return(NA_real_)
  cosine <- min(1, max(-1, cosine))
  acos(cosine) * 180 / pi
}

safe_wilcox_onesample <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) {
    return(c(
      N = length(x),
      Median = ifelse(length(x) == 0L, NA_real_, median(x)),
      Positive = sum(x > 0),
      Negative = sum(x < 0),
      Zero = sum(x == 0),
      P = NA_real_
    ))
  }
  z <- suppressWarnings(
    wilcox.test(x, mu = 0, alternative = "two.sided", exact = FALSE)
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

safe_wilcox_paired <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 2L) {
    return(c(
      N = length(x),
      MedianDelta = ifelse(length(x) == 0L, NA_real_, median(y - x)),
      P = NA_real_
    ))
  }
  z <- suppressWarnings(
    wilcox.test(x, y, paired = TRUE, alternative = "two.sided", exact = FALSE)
  )
  c(N = length(x), MedianDelta = median(y - x), P = z$p.value)
}

# ------------------------------------------------------------------------------
# 3. Load M7.1 spot-level output and freeze Core49 base
# ------------------------------------------------------------------------------

if (!file.exists(spot_rds)) stop("M7.1 combined spot RDS not found: ", spot_rds)

spot <- as.data.table(readRDS(spot_rds))

required_cols <- c(
  "CompositeSpotID", "Barcode", "GSM", "SampleLabel", "PatientID", "Site",
  "AnalysisCohort", "DetectedGenes", expected_se
)
missing_cols <- setdiff(required_cols, names(spot))
if (length(missing_cols) > 0L) {
  stop("Spot object missing required columns: ", paste(missing_cols, collapse = ", "))
}
if (uniqueN(spot$SampleLabel) != 55L) {
  stop("Expected 55 human sections; found ", uniqueN(spot$SampleLabel), ".")
}

core_spot <- spot[AnalysisCohort == "Core49_candidate"]
if (uniqueN(core_spot$SampleLabel) != 49L) stop("Expected 49 Core49 sections.")
if (!EXCLUDED_SAMPLE %in% unique(core_spot$SampleLabel)) {
  stop("Frozen excluded sample ", EXCLUDED_SAMPLE, " is absent.")
}
core_spot <- core_spot[SampleLabel != EXCLUDED_SAMPLE]

cat(
  "Core49 design base after frozen QC exclusion:",
  uniqueN(core_spot$SampleLabel), "sections\n"
)

# ------------------------------------------------------------------------------
# 4. Section-level 9-SE profiles
# ------------------------------------------------------------------------------

section_profile_list <- list()

for (i in seq_len(nrow(ANALYSIS_SETS))) {
  analysis_set <- ANALYSIS_SETS$AnalysisSet[i]
  min_genes <- ANALYSIS_SETS$MinDetectedGenes[i]

  dd <- core_spot[DetectedGenes >= min_genes]

  sec <- dd[
    ,
    c(
      list(
        nRetainedSpots = .N,
        MeanNonSE = if ("nonSE" %in% names(dd)) mean(nonSE, na.rm = TRUE) else NA_real_
      ),
      lapply(.SD, mean, na.rm = TRUE)
    ),
    by = .(GSM, SampleLabel, PatientID, Site, AnalysisCohort),
    .SDcols = expected_se
  ]

  if (uniqueN(sec$SampleLabel) != 48L) {
    missing_sections <- setdiff(unique(core_spot$SampleLabel), unique(sec$SampleLabel))
    stop(
      "Analysis set ", analysis_set,
      " lost whole section(s): ", paste(missing_sections, collapse = ", ")
    )
  }

  if (any(sec$nRetainedSpots < MIN_SPOTS_PER_SECTION)) {
    bad <- sec[nRetainedSpots < MIN_SPOTS_PER_SECTION, SampleLabel]
    stop(
      "Analysis set ", analysis_set, " has section(s) with <",
      MIN_SPOTS_PER_SECTION, " retained spots: ", paste(bad, collapse = ", ")
    )
  }

  for (r in seq_len(nrow(sec))) {
    p <- close_composition(unlist(sec[r, ..expected_se]))
    for (j in seq_along(expected_se)) {
      sec[r, (paste0(expected_se[j], "_Comp")) := p[j]]
    }

    clr <- clr_transform(p)
    for (j in seq_along(expected_se)) {
      sec[r, (paste0(expected_se[j], "_CLR")) := clr[j]]
    }

    sec[r, Shannon9 := normalized_shannon(p)]
  }

  sec[, `:=`(AnalysisSet = analysis_set, MinDetectedGenes = min_genes)]
  section_profile_list[[analysis_set]] <- sec
}

section_profiles <- rbindlist(section_profile_list, fill = TRUE, use.names = TRUE)

# ------------------------------------------------------------------------------
# 5. Patient-site equal-section-weight aggregation
# ------------------------------------------------------------------------------

comp_cols <- paste0(expected_se, "_Comp")

patient_site_profiles <- section_profiles[
  ,
  c(
    list(
      nSectionsAtSite = .N,
      SectionLabels = paste(sort(SampleLabel), collapse = ";"),
      MeanRetainedSpotsPerSection = mean(nRetainedSpots),
      MeanNonSE = mean(MeanNonSE, na.rm = TRUE)
    ),
    lapply(.SD, mean, na.rm = TRUE)
  ),
  by = .(AnalysisSet, MinDetectedGenes, PatientID, Site),
  .SDcols = comp_cols
]

for (r in seq_len(nrow(patient_site_profiles))) {
  p <- close_composition(unlist(patient_site_profiles[r, ..comp_cols]))

  for (j in seq_along(expected_se)) {
    patient_site_profiles[r, (paste0(expected_se[j], "_Comp")) := p[j]]
  }

  clr <- clr_transform(p)
  for (j in seq_along(expected_se)) {
    patient_site_profiles[r, (paste0(expected_se[j], "_CLR")) := clr[j]]
  }

  patient_site_profiles[r, Shannon9 := normalized_shannon(p)]
}

patient_site_profiles[, PatientNumber := patient_number(PatientID)]
patient_site_profiles[, SiteOrder := match(Site, ALL_SITE_ORDER)]
setorder(patient_site_profiles, AnalysisSet, PatientNumber, SiteOrder)
patient_site_profiles[, c("PatientNumber", "SiteOrder") := NULL]

# ------------------------------------------------------------------------------
# 6. Primary -> metastatic-site paired remodeling
# ------------------------------------------------------------------------------

delta_rows <- list()
idx <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  dd <- patient_site_profiles[AnalysisSet == analysis_set]

  for (pid in unique(dd$PatientID)) {
    pri <- dd[PatientID == pid & Site == "Primary"]
    if (nrow(pri) != 1L) next

    pri_comp <- as.numeric(pri[, ..comp_cols])
    pri_clr <- as.numeric(
      pri[, paste0(expected_se, "_CLR"), with = FALSE]
    )

    for (met_site in MET_SITE_ORDER) {
      met <- dd[PatientID == pid & Site == met_site]
      if (nrow(met) != 1L) next

      met_comp <- as.numeric(met[, ..comp_cols])
      met_clr <- as.numeric(
        met[, paste0(expected_se, "_CLR"), with = FALSE]
      )
      dclr <- met_clr - pri_clr

      row <- data.table(
        AnalysisSet = analysis_set,
        PatientID = pid,
        MetSite = met_site,
        PrimarySections = pri$SectionLabels,
        MetSections = met$SectionLabels,
        nMetSections = met$nSectionsAtSite,
        PrimaryShannon9 = pri$Shannon9,
        MetShannon9 = met$Shannon9,
        DeltaShannon9 = met$Shannon9 - pri$Shannon9,
        Aitchison_Primary_to_Met = aitchison_distance(pri_comp, met_comp)
      )

      for (j in seq_along(expected_se)) {
        row[, (paste0("DeltaCLR_", expected_se[j])) := dclr[j]]
        row[, (paste0("PrimaryComp_", expected_se[j])) := pri_comp[j]]
        row[, (paste0("MetComp_", expected_se[j])) := met_comp[j]]
      }

      delta_rows[[idx]] <- row
      idx <- idx + 1L
    }
  }
}

primary_to_met <- rbindlist(delta_rows, fill = TRUE)

# ------------------------------------------------------------------------------
# 7. Site-level summaries
# ------------------------------------------------------------------------------

site_summary_rows <- list()
idx <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  for (met_site in MET_SITE_ORDER) {
    dd <- primary_to_met[
      AnalysisSet == analysis_set & MetSite == met_site
    ]

    sh <- safe_wilcox_onesample(dd$DeltaShannon9)
    site_summary_rows[[idx]] <- data.table(
      AnalysisSet = analysis_set,
      MetSite = met_site,
      Quantity = "DeltaShannon9",
      N = as.integer(sh["N"]),
      Median = unname(sh["Median"]),
      Positive = as.integer(sh["Positive"]),
      Negative = as.integer(sh["Negative"]),
      Zero = as.integer(sh["Zero"]),
      P = unname(sh["P"])
    )
    idx <- idx + 1L

    site_summary_rows[[idx]] <- data.table(
      AnalysisSet = analysis_set,
      MetSite = met_site,
      Quantity = "Aitchison_Primary_to_Met",
      N = sum(is.finite(dd$Aitchison_Primary_to_Met)),
      Median = median(dd$Aitchison_Primary_to_Met, na.rm = TRUE),
      Positive = NA_integer_,
      Negative = NA_integer_,
      Zero = NA_integer_,
      P = NA_real_
    )
    idx <- idx + 1L

    for (se_name in c("SE5", "SE7")) {
      z <- safe_wilcox_onesample(
        dd[[paste0("DeltaCLR_", se_name)]]
      )

      site_summary_rows[[idx]] <- data.table(
        AnalysisSet = analysis_set,
        MetSite = met_site,
        Quantity = paste0("DeltaCLR_", se_name),
        N = as.integer(z["N"]),
        Median = unname(z["Median"]),
        Positive = as.integer(z["Positive"]),
        Negative = as.integer(z["Negative"]),
        Zero = as.integer(z["Zero"]),
        P = unname(z["P"])
      )
      idx <- idx + 1L
    }

    # All-9 ecological background; descriptive only.
    for (se_name in expected_se) {
      vals <- dd[[paste0("DeltaCLR_", se_name)]]

      site_summary_rows[[idx]] <- data.table(
        AnalysisSet = analysis_set,
        MetSite = met_site,
        Quantity = paste0("BackgroundMedian_DeltaCLR_", se_name),
        N = sum(is.finite(vals)),
        Median = median(vals, na.rm = TRUE),
        Positive = sum(vals > 0, na.rm = TRUE),
        Negative = sum(vals < 0, na.rm = TRUE),
        Zero = sum(vals == 0, na.rm = TRUE),
        P = NA_real_
      )
      idx <- idx + 1L
    }
  }
}

site_summary <- rbindlist(site_summary_rows, fill = TRUE)

# ------------------------------------------------------------------------------
# 8. Shared vs site-dependent remodeling direction
# ------------------------------------------------------------------------------

direction_rows <- list()
idx <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  dd <- primary_to_met[AnalysisSet == analysis_set]

  for (pid in unique(dd$PatientID)) {
    pp <- dd[PatientID == pid]
    sites <- intersect(MET_SITE_ORDER, pp$MetSite)
    if (length(sites) < 2L) next

    pairs <- combn(sites, 2, simplify = FALSE)

    for (pair in pairs) {
      a <- pp[MetSite == pair[1]]
      b <- pp[MetSite == pair[2]]

      va <- as.numeric(
        a[, paste0("DeltaCLR_", expected_se), with = FALSE]
      )
      vb <- as.numeric(
        b[, paste0("DeltaCLR_", expected_se), with = FALSE]
      )

      cs <- cosine_similarity(va, vb)

      direction_rows[[idx]] <- data.table(
        AnalysisSet = analysis_set,
        PatientID = pid,
        Site1 = pair[1],
        Site2 = pair[2],
        SitePair = paste(pair, collapse = "_vs_"),
        CosineSimilarity = cs,
        AngleDegrees = angle_degrees(cs),
        Magnitude1 = sqrt(sum(va^2)),
        Magnitude2 = sqrt(sum(vb^2))
      )
      idx <- idx + 1L
    }
  }
}

direction_similarity <- rbindlist(direction_rows, fill = TRUE)

# Site-level median delta-vector similarity.
site_median_rows <- list()
idx <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  dd <- primary_to_met[AnalysisSet == analysis_set]
  med_vecs <- list()

  for (met_site in MET_SITE_ORDER) {
    temp <- dd[MetSite == met_site]
    med_vecs[[met_site]] <- vapply(
      expected_se,
      function(se_name) {
        median(temp[[paste0("DeltaCLR_", se_name)]], na.rm = TRUE)
      },
      numeric(1)
    )
  }

  site_pairs <- combn(MET_SITE_ORDER, 2, simplify = FALSE)

  for (pair in site_pairs) {
    cs <- cosine_similarity(med_vecs[[pair[1]]], med_vecs[[pair[2]]])

    site_median_rows[[idx]] <- data.table(
      AnalysisSet = analysis_set,
      Site1 = pair[1],
      Site2 = pair[2],
      SitePair = paste(pair, collapse = "_vs_"),
      CosineSimilarity = cs,
      AngleDegrees = angle_degrees(cs)
    )
    idx <- idx + 1L
  }
}

site_median_similarity <- rbindlist(site_median_rows, fill = TRUE)

# ------------------------------------------------------------------------------
# 9. Same-organ different-locus vs cross-organ heterogeneity
# ------------------------------------------------------------------------------

same_organ_rows <- list()
same_cross_rows <- list()
idx_same <- 1L
idx_cross <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  sec <- section_profiles[
    AnalysisSet == analysis_set & Site %in% MET_SITE_ORDER
  ]

  dup_groups <- sec[
    ,
    .N,
    by = .(PatientID, Site)
  ][N > 1L]

  for (g in seq_len(nrow(dup_groups))) {
    pid <- dup_groups$PatientID[g]
    dup_site <- dup_groups$Site[g]

    dups <- sec[PatientID == pid & Site == dup_site]
    if (nrow(dups) != 2L) {
      stop(
        "Expected exactly two same-organ sections for ",
        pid, " / ", dup_site, "; found ", nrow(dups), "."
      )
    }

    p1 <- as.numeric(dups[1, ..comp_cols])
    p2 <- as.numeric(dups[2, ..comp_cols])
    same_dist <- aitchison_distance(p1, p2)

    same_organ_rows[[idx_same]] <- data.table(
      AnalysisSet = analysis_set,
      PatientID = pid,
      DuplicateSite = dup_site,
      Section1 = dups$SampleLabel[1],
      Section2 = dups$SampleLabel[2],
      SameOrganAitchison = same_dist
    )
    idx_same <- idx_same + 1L

    other_sites <- setdiff(
      unique(sec[PatientID == pid, Site]),
      dup_site
    )

    cross_distances <- numeric()
    cross_labels <- character()

    if (length(other_sites) > 0L) {
      for (other_site in other_sites) {
        other <- sec[PatientID == pid & Site == other_site]

        for (i_dup in seq_len(nrow(dups))) {
          for (i_other in seq_len(nrow(other))) {
            pd <- as.numeric(dups[i_dup, ..comp_cols])
            po <- as.numeric(other[i_other, ..comp_cols])

            cross_distances <- c(
              cross_distances,
              aitchison_distance(pd, po)
            )

            cross_labels <- c(
              cross_labels,
              paste0(
                dups$SampleLabel[i_dup],
                "_vs_",
                other$SampleLabel[i_other]
              )
            )
          }
        }
      }
    }

    same_cross_rows[[idx_cross]] <- data.table(
      AnalysisSet = analysis_set,
      PatientID = pid,
      DuplicateSite = dup_site,
      SameOrganAitchison = same_dist,
      nOtherMetSites = length(other_sites),
      OtherMetSites = if (
        length(other_sites) > 0L
      ) paste(sort(other_sites), collapse = ";") else NA_character_,
      nCrossOrganSectionPairs = length(cross_distances),
      CrossOrganMeanAitchison = if (
        length(cross_distances) > 0L
      ) mean(cross_distances) else NA_real_,
      CrossOrganMedianAitchison = if (
        length(cross_distances) > 0L
      ) median(cross_distances) else NA_real_,
      CrossMinusSame = if (
        length(cross_distances) > 0L
      ) mean(cross_distances) - same_dist else NA_real_,
      CrossPairLabels = if (
        length(cross_labels) > 0L
      ) paste(cross_labels, collapse = ";") else NA_character_
    )
    idx_cross <- idx_cross + 1L
  }
}

same_organ_distances <- rbindlist(same_organ_rows, fill = TRUE)
same_vs_cross <- rbindlist(same_cross_rows, fill = TRUE)

same_cross_test_list <- list()

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  dd <- same_vs_cross[
    AnalysisSet == analysis_set & is.finite(CrossOrganMeanAitchison)
  ]

  z <- safe_wilcox_paired(
    dd$SameOrganAitchison,
    dd$CrossOrganMeanAitchison
  )

  same_cross_test_list[[analysis_set]] <- data.table(
    AnalysisSet = analysis_set,
    N = as.integer(z["N"]),
    MedianCrossMinusSame = unname(z["MedianDelta"]),
    P = unname(z["P"]),
    PositiveCrossMinusSame = sum(dd$CrossMinusSame > 0, na.rm = TRUE),
    NegativeCrossMinusSame = sum(dd$CrossMinusSame < 0, na.rm = TRUE)
  )
}

same_cross_test <- rbindlist(same_cross_test_list, fill = TRUE)

# ------------------------------------------------------------------------------
# 10. Save outputs
# ------------------------------------------------------------------------------

for (dt_name in c(
  "section_profiles",
  "patient_site_profiles",
  "primary_to_met",
  "direction_similarity",
  "same_organ_distances",
  "same_vs_cross"
)) {
  dt <- get(dt_name)

  if ("PatientID" %in% names(dt)) {
    dt[, PatientNumber := patient_number(PatientID)]
  }
  if ("Site" %in% names(dt)) {
    dt[, SiteOrder := match(Site, ALL_SITE_ORDER)]
  }
  if ("MetSite" %in% names(dt)) {
    dt[, MetSiteOrder := match(MetSite, MET_SITE_ORDER)]
  }

  order_cols <- intersect(
    c(
      "AnalysisSet",
      "PatientNumber",
      "SiteOrder",
      "MetSiteOrder",
      "SampleLabel",
      "PatientID"
    ),
    names(dt)
  )
  if (length(order_cols) > 0L) setorderv(dt, order_cols)

  drop_cols <- intersect(
    c("PatientNumber", "SiteOrder", "MetSiteOrder"),
    names(dt)
  )
  if (length(drop_cols) > 0L) dt[, (drop_cols) := NULL]

  assign(dt_name, dt)
}

safe_write_tsv(
  section_profiles,
  file.path(out_dir, "M7_2_section_profiles.tsv")
)
safe_write_tsv(
  patient_site_profiles,
  file.path(out_dir, "M7_2_patient_site_profiles.tsv")
)
safe_write_tsv(
  primary_to_met,
  file.path(out_dir, "M7_2_primary_to_met_deltas.tsv")
)
safe_write_tsv(
  site_summary,
  file.path(out_dir, "M7_2_site_summary.tsv")
)
safe_write_tsv(
  direction_similarity,
  file.path(out_dir, "M7_2_remodeling_direction_similarity.tsv")
)
safe_write_tsv(
  site_median_similarity,
  file.path(out_dir, "M7_2_site_median_delta_similarity.tsv")
)
safe_write_tsv(
  same_organ_distances,
  file.path(out_dir, "M7_2_same_organ_duplicate_distances.tsv")
)
safe_write_tsv(
  same_vs_cross,
  file.path(out_dir, "M7_2_same_vs_cross_organ_heterogeneity.tsv")
)
safe_write_tsv(
  same_cross_test,
  file.path(out_dir, "M7_2_same_vs_cross_organ_test.tsv")
)

# ------------------------------------------------------------------------------
# 11. Main-analysis plots
# ------------------------------------------------------------------------------

main_delta <- primary_to_met[AnalysisSet == "Main_AllSpots"]

# A. Diversity narrowing / expansion.
pA <- ggplot(
  main_delta,
  aes(x = MetSite, y = DeltaShannon9)
) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_boxplot(width = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.08, height = 0, size = 2) +
  scale_x_discrete(limits = MET_SITE_ORDER) +
  labs(
    title = "Within-patient change in 9-SE compositional diversity",
    subtitle = "Metastatic site minus matched Primary",
    x = NULL,
    y = expression(Delta*" normalized Shannon")
  ) +
  theme_bw()

ggsave(
  file.path(plot_dir, "M7_2A_diversity_narrowing.pdf"),
  pA,
  width = 6.5,
  height = 5
)

# B. Frozen SE5 / SE7 paired CLR changes.
se57_long <- rbindlist(
  list(
    main_delta[
      ,
      .(PatientID, MetSite, SE = "SE5", DeltaCLR = DeltaCLR_SE5)
    ],
    main_delta[
      ,
      .(PatientID, MetSite, SE = "SE7", DeltaCLR = DeltaCLR_SE7)
    ]
  )
)

pB <- ggplot(
  se57_long,
  aes(x = MetSite, y = DeltaCLR)
) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_boxplot(width = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.08, height = 0, size = 2) +
  facet_wrap(~SE, scales = "free_y") +
  scale_x_discrete(limits = MET_SITE_ORDER) +
  labs(
    title = "Frozen SE5 / SE7 remodeling across metastatic sites",
    subtitle = "Within-patient CLR change: metastatic site minus Primary",
    x = NULL,
    y = expression(Delta*"CLR")
  ) +
  theme_bw()

ggsave(
  file.path(plot_dir, "M7_2B_SE5_SE7_paired_changes.pdf"),
  pB,
  width = 8,
  height = 4.5
)

# C. All-9 ecological background.
all9_bg <- rbindlist(
  lapply(
    MET_SITE_ORDER,
    function(site_name) {
      dd <- main_delta[MetSite == site_name]

      rbindlist(
        lapply(
          expected_se,
          function(se_name) {
            data.table(
              MetSite = site_name,
              SE = se_name,
              MedianDeltaCLR = median(
                dd[[paste0("DeltaCLR_", se_name)]],
                na.rm = TRUE
              )
            )
          }
        )
      )
    }
  )
)

all9_bg[, SE := factor(SE, levels = expected_se)]

pC <- ggplot(
  all9_bg,
  aes(
    x = SE,
    y = MedianDeltaCLR,
    group = MetSite,
    linetype = MetSite
  )
) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2) +
  labs(
    title = "9-SE remodeling background",
    subtitle = "Median within-patient CLR change for each metastatic site",
    x = NULL,
    y = "Median Delta CLR",
    linetype = "Metastatic site"
  ) +
  theme_bw()

ggsave(
  file.path(plot_dir, "M7_2C_all9_delta_background.pdf"),
  pC,
  width = 8,
  height = 5
)

# D. Remodeling direction similarity.
main_direction <- direction_similarity[
  AnalysisSet == "Main_AllSpots"
]

pD <- ggplot(
  main_direction,
  aes(x = SitePair, y = CosineSimilarity)
) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_boxplot(width = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.08, height = 0, size = 2) +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(
    title = "Within-patient similarity of metastatic SE remodeling directions",
    subtitle = "Cosine similarity between Primary-to-site 9D CLR change vectors",
    x = NULL,
    y = "Cosine similarity"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1)
  )

ggsave(
  file.path(plot_dir, "M7_2D_remodeling_direction_similarity.pdf"),
  pD,
  width = 7,
  height = 5
)

# E. Same-organ different-locus versus cross-organ divergence.
main_same_cross <- same_vs_cross[
  AnalysisSet == "Main_AllSpots" &
    is.finite(CrossOrganMeanAitchison)
]

same_cross_long <- rbindlist(
  list(
    main_same_cross[
      ,
      .(
        PatientID,
        DuplicateSite,
        Comparison = "Same-organ different loci",
        Aitchison = SameOrganAitchison
      )
    ],
    main_same_cross[
      ,
      .(
        PatientID,
        DuplicateSite,
        Comparison = "Cross-organ metastases",
        Aitchison = CrossOrganMeanAitchison
      )
    ]
  )
)

same_cross_long[
  ,
  Comparison := factor(
    Comparison,
    levels = c(
      "Same-organ different loci",
      "Cross-organ metastases"
    )
  )
]

pE <- ggplot(
  same_cross_long,
  aes(x = Comparison, y = Aitchison, group = PatientID)
) +
  geom_line(alpha = 0.6) +
  geom_point(size = 2.5) +
  labs(
    title = "Within-patient same-organ versus cross-organ SE divergence",
    subtitle = "Patients with both a duplicated metastatic site and another metastatic organ",
    x = NULL,
    y = "Aitchison distance"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 15, hjust = 1)
  )

ggsave(
  file.path(plot_dir, "M7_2E_same_vs_cross_organ_heterogeneity.pdf"),
  pE,
  width = 7,
  height = 5
)

# ------------------------------------------------------------------------------
# 12. Formal report
# ------------------------------------------------------------------------------

main_counts <- main_delta[
  ,
  .N,
  by = MetSite
][order(match(MetSite, MET_SITE_ORDER))]

main_key_summary <- site_summary[
  AnalysisSet == "Main_AllSpots" &
    Quantity %in% c(
      "DeltaShannon9",
      "DeltaCLR_SE5",
      "DeltaCLR_SE7",
      "Aitchison_Primary_to_Met"
    )
][order(match(MetSite, MET_SITE_ORDER), Quantity)]

main_direction_summary <- direction_similarity[
  AnalysisSet == "Main_AllSpots",
  .(
    N = .N,
    MedianCosine = median(CosineSimilarity, na.rm = TRUE),
    MedianAngle = median(AngleDegrees, na.rm = TRUE),
    PositiveCosine = sum(CosineSimilarity > 0, na.rm = TRUE),
    NegativeCosine = sum(CosineSimilarity < 0, na.rm = TRUE)
  ),
  by = SitePair
]

main_same_cross_test <- same_cross_test[
  AnalysisSet == "Main_AllSpots"
]

# Main vs Genes>=200 sign agreement for Shannon / SE5 / SE7.
sens_compare <- merge(
  primary_to_met[
    AnalysisSet == "Main_AllSpots",
    .(
      PatientID,
      MetSite,
      Main_DeltaShannon9 = DeltaShannon9,
      Main_DeltaCLR_SE5 = DeltaCLR_SE5,
      Main_DeltaCLR_SE7 = DeltaCLR_SE7
    )
  ],
  primary_to_met[
    AnalysisSet == "Sensitivity_Genes_ge_200",
    .(
      PatientID,
      MetSite,
      Sens_DeltaShannon9 = DeltaShannon9,
      Sens_DeltaCLR_SE5 = DeltaCLR_SE5,
      Sens_DeltaCLR_SE7 = DeltaCLR_SE7
    )
  ],
  by = c("PatientID", "MetSite"),
  all = FALSE
)

sensitivity_agreement <- sens_compare[
  ,
  .(
    N = .N,
    ShannonSignAgreement = mean(
      sign(Main_DeltaShannon9) == sign(Sens_DeltaShannon9)
    ),
    SE5SignAgreement = mean(
      sign(Main_DeltaCLR_SE5) == sign(Sens_DeltaCLR_SE5)
    ),
    SE7SignAgreement = mean(
      sign(Main_DeltaCLR_SE7) == sign(Sens_DeltaCLR_SE7)
    )
  ),
  by = MetSite
]

report_lines <- c(
  paste0("SCRIPT VERSION: ", VERSION),
  "",
  "M7.2 PDAC cross-site SE remodeling",
  "==================================",
  "",
  "[ANALYSIS DESIGN]",
  "Base cohort: Core49_candidate",
  paste0("Frozen QC exclusion: ", EXCLUDED_SAMPLE),
  "Additional primary multiregion sections: excluded from main M7.2 comparison",
  "Biological unit: patient",
  "Same-site multiple metastatic sections: equal-section-weight aggregation",
  "Compositional geometry: SE1-SE9 only; nonSE excluded from CLR/Aitchison",
  "Main spot set: all Space Ranger filtered spots",
  "Sensitivity: DetectedGenes >=200",
  "",
  "[MATCHED PATIENT COUNTS]",
  paste(capture.output(print(main_counts)), collapse = "\n"),
  "",
  "[MAIN KEY SUMMARIES]",
  paste(capture.output(print(main_key_summary)), collapse = "\n"),
  "",
  "[WITHIN-PATIENT REMODELING DIRECTION SIMILARITY]",
  paste(capture.output(print(main_direction_summary)), collapse = "\n"),
  "",
  "[SITE-LEVEL MEDIAN DELTA-VECTOR SIMILARITY]",
  paste(
    capture.output(
      print(
        site_median_similarity[
          AnalysisSet == "Main_AllSpots"
        ]
      )
    ),
    collapse = "\n"
  ),
  "",
  "[SAME-ORGAN DIFFERENT-LOCUS VS CROSS-ORGAN]",
  paste(capture.output(print(main_same_cross_test)), collapse = "\n"),
  "",
  "[GENES>=200 SENSITIVITY SIGN AGREEMENT]",
  paste(capture.output(print(sensitivity_agreement)), collapse = "\n"),
  "",
  "[INTERPRETATION BOUNDARIES]",
  "1. M7.2 does not presuppose conservation or organ conditioning.",
  "2. SE5/SE7 are the frozen focal SEs; all-9 summaries provide ecological context.",
  "3. Primary-to-Met Aitchison distance measures remodeling magnitude; cosine",
  "   similarity compares remodeling direction. These are distinct questions.",
  "4. Same-organ duplicate lesions provide an internal lesion-heterogeneity reference.",
  "5. No malignant-lineage, metaprogram, pathway or TME-state interpretation is",
  "   introduced in M7.2; those layers are reserved for later SE-centered explanation.",
  "",
  "[NEXT STEP]",
  "Interpret M7.2 first. Depending on whether remodeling is shared, site-dependent,",
  "or mixed, M7.3 will test the spatial organization of frozen SE5/SE7 across sites."
)

writeLines(
  report_lines,
  file.path(out_dir, "M7_2_report.txt")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "M7_2_sessionInfo.txt")
)

cat("\nCompleted:", VERSION, "\n")
cat("Output directory:", out_dir, "\n")
cat("Report:", file.path(out_dir, "M7_2_report.txt"), "\n")
