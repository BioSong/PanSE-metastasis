#!/usr/bin/env Rscript

# ==============================================================================
# M5.1b — liver-reference consistency audit
# Purpose:
#   针对 M5.1 中 HCC-primary 与其他 liver references 不一致的问题，判断：
#   1) HCC-primary 的 SE5/SE7 patient-level 分布是否内部稳定；
#   2) 是否存在同一患者 HCC/ICC primary vs adjacent/PN 的配对变化；
#   3) HCC-primary 的差异是否主要集中于 SE5/SE7，还是 9-SE 全局生态差异；
#   4) SE5 的 CLR 结果是否得到 raw fraction / occupancy 的支持。
#
# Project root is fixed as:
#   ./SE_metastasis
#
# Important boundaries:
#   - This is an audit/sensitivity module, not a new SE screen.
#   - Primary focus remains SE5, with SE7 as comparator.
#   - HCC-primary, ICC-primary, HCC-adjacent, ICC-adjacent, healthy liver remain separate.
#   - Healthy liver n is small and descriptive only.
#   - No pooled "liver reference" is created.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

M3_INPUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M3_host_organ_convergence", "M3_1_input"
)

REF_CLR_FILE <- file.path(M3_INPUT_DIR, "M3_1_liver_reference_patient_CLR.tsv")
REF_MANIFEST_FILE <- file.path(M3_INPUT_DIR, "M3_1_liver_reference_manifest.tsv")

RAW_PATIENT_FILE <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M2_SE_landscape", "M2_1_quantification",
  "M2_1_patient_SE_master_long.tsv.gz"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_1b_reference_consistency_audit"
)
TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(REF_CLR_FILE)) stop("Missing: ", REF_CLR_FILE)
if (!file.exists(REF_MANIFEST_FILE)) warning("Missing manifest: ", REF_MANIFEST_FILE)

SE_LEVELS <- paste0("SE", 1:9)
FOCUS_SE <- c("SE5", "SE7")
REF_LEVELS <- c(
  "Healthy_liver",
  "HCC_adjacent",
  "ICC_adjacent",
  "HCC_primary",
  "ICC_primary"
)

# ------------------------------------------------------------------------------
# 1. Helper functions
# ------------------------------------------------------------------------------

pick_col <- function(dt, candidates, required = FALSE, label = NULL) {
  hit <- candidates[candidates %in% names(dt)]
  if (length(hit) > 0) return(hit[1])
  if (required) {
    stop(
      "Cannot identify field",
      if (!is.null(label)) paste0(" [", label, "]") else "",
      ". Candidates: ", paste(candidates, collapse = ", "),
      "\nAvailable fields: ", paste(names(dt), collapse = ", ")
    )
  }
  NA_character_
}

std_status <- function(x) {
  z <- toupper(trimws(as.character(x)))
  z[z %in% c("PRIMARY", "PRIMARY_TUMOR", "PRIMARY TUMOR", "TUMOR", "T")] <- "PT"
  z[z %in% c("ADJACENT", "ADJ", "PARA", "PARATUMOR", "PARA-TUMOR",
             "PN", "NON-TUMOR", "NON_TUMOR", "NORMAL_ADJACENT", "NONTUMOR")] <- "PN"
  z[z %in% c("LIVER_METASTASIS", "LIVER METASTASIS", "LM", "METASTASIS", "MET")] <- "HM"
  z
}

first_nonmissing <- function(x) {
  x <- x[!is.na(x) & nzchar(as.character(x))]
  if (length(x) == 0) return(NA)
  x[1]
}

make_reference_group <- function(dt) {
  cancer_col <- pick_col(
    dt, c("CancerType", "Cancer", "cancer_type"),
    required = TRUE, label = "CancerType"
  )
  status_col <- pick_col(
    dt, c("DiseaseStatus", "Status", "disease_status"),
    required = FALSE
  )
  tissue_col <- pick_col(
    dt, c("TissueSite", "Tissue", "Organ", "tissue_site"),
    required = FALSE
  )
  preg_col <- pick_col(
    dt, c("ReferenceGroup", "Reference", "ReferenceLabel", "RefGroup"),
    required = FALSE
  )

  cancer <- toupper(trimws(as.character(dt[[cancer_col]])))
  status <- if (!is.na(status_col)) std_status(dt[[status_col]]) else rep(NA_character_, nrow(dt))
  tissue <- if (!is.na(tissue_col)) toupper(trimws(as.character(dt[[tissue_col]]))) else rep(NA_character_, nrow(dt))

  g <- rep(NA_character_, nrow(dt))

  if (!is.na(preg_col)) {
    raw <- toupper(gsub("[^A-Z0-9]+", "_", trimws(as.character(dt[[preg_col]]))))
    g[grepl("^HCC.*(PRIMARY|PT|TUMOU?R)$|^HCC_PRIMARY$", raw)] <- "HCC_primary"
    g[grepl("^ICC.*(PRIMARY|PT|TUMOU?R)$|^ICC_PRIMARY$", raw)] <- "ICC_primary"
    g[grepl("^HCC.*(PN|ADJ|ADJACENT|NON)", raw)] <- "HCC_adjacent"
    g[grepl("^ICC.*(PN|ADJ|ADJACENT|NON)", raw)] <- "ICC_adjacent"
    g[grepl("HEALTHY.*LIVER|NORMAL.*LIVER|LIVER.*HEALTHY|LIVER.*NORMAL", raw)] <- "Healthy_liver"
  }

  g[is.na(g) & cancer == "HCC" & status == "PT"] <- "HCC_primary"
  g[is.na(g) & cancer == "ICC" & status == "PT"] <- "ICC_primary"
  g[is.na(g) & cancer == "HCC" & status == "PN"] <- "HCC_adjacent"
  g[is.na(g) & cancer == "ICC" & status == "PN"] <- "ICC_adjacent"
  g[is.na(g) & cancer == "NORMAL" & tissue == "LIVER"] <- "Healthy_liver"

  g
}

theme_m5 <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    legend.position = "right"
  )

safe_wilcox_paired <- function(x, y) {
  ok <- complete.cases(x, y)
  if (sum(ok) < 2) return(NA_real_)
  suppressWarnings(wilcox.test(x[ok], y[ok], paired = TRUE, exact = FALSE)$p.value)
}

# ------------------------------------------------------------------------------
# 2. Load frozen reference CLR and enrich metadata from manifest
# ------------------------------------------------------------------------------

ref <- fread(REF_CLR_FILE)
manifest <- if (file.exists(REF_MANIFEST_FILE)) fread(REF_MANIFEST_FILE) else NULL

missing_se <- setdiff(SE_LEVELS, names(ref))
if (length(missing_se) > 0) {
  stop("Reference CLR file lacks: ", paste(missing_se, collapse = ", "))
}

patient_col <- pick_col(
  ref, c("PatientID", "Patient", "patient_id"),
  required = TRUE, label = "PatientID"
)
if (patient_col != "PatientID") setnames(ref, patient_col, "PatientID")

# Add useful manifest metadata if needed
if (!is.null(manifest)) {
  man_patient <- pick_col(
    manifest, c("PatientID", "Patient", "patient_id"),
    required = FALSE
  )
  if (!is.na(man_patient)) {
    if (man_patient != "PatientID") setnames(manifest, man_patient, "PatientID")

    candidate_meta <- intersect(
      c(
        "PatientID",
        "CancerType", "Cancer", "cancer_type",
        "DiseaseStatus", "Status", "disease_status",
        "TissueSite", "Tissue", "Organ", "tissue_site",
        "ReferenceGroup", "Reference", "ReferenceLabel", "RefGroup",
        "Dataset", "Study_accession", "StudyAccession"
      ),
      names(manifest)
    )

    man_small <- manifest[
      , lapply(.SD, first_nonmissing),
      by = PatientID,
      .SDcols = setdiff(candidate_meta, "PatientID")
    ]

    add_cols <- setdiff(names(man_small), c("PatientID", names(ref)))
    if (length(add_cols) > 0) {
      ref <- merge(
        ref,
        man_small[, c("PatientID", add_cols), with = FALSE],
        by = "PatientID",
        all.x = TRUE,
        sort = FALSE
      )
    }
  }
}

ref[, ReferenceGroup := make_reference_group(ref)]
ref <- ref[ReferenceGroup %in% REF_LEVELS]

if (nrow(ref) == 0) stop("No recognized liver reference rows.")

ref[, ReferenceGroup := factor(ReferenceGroup, levels = REF_LEVELS)]

# Save input audit
ref_counts <- ref[, .(nPatients = uniqueN(PatientID)), by = ReferenceGroup]
fwrite(ref_counts, file.path(TABLE_DIR, "M5_1b_reference_patient_counts.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# 3. Audit 1 — patient-level CLR distributions for SE5/SE7
# ------------------------------------------------------------------------------

ref_focus_long <- melt(
  ref,
  id.vars = c("PatientID", "ReferenceGroup"),
  measure.vars = FOCUS_SE,
  variable.name = "SE",
  value.name = "CLR"
)
ref_focus_long[, SE := factor(SE, levels = FOCUS_SE)]

focus_stats <- ref_focus_long[
  , .(
    nPatients = uniqueN(PatientID),
    MedianCLR = median(CLR, na.rm = TRUE),
    MeanCLR = mean(CLR, na.rm = TRUE),
    SD_CLR = sd(CLR, na.rm = TRUE),
    IQR_CLR = IQR(CLR, na.rm = TRUE),
    MinCLR = min(CLR, na.rm = TRUE),
    MaxCLR = max(CLR, na.rm = TRUE)
  ),
  by = .(SE, ReferenceGroup)
]

fwrite(
  focus_stats,
  file.path(TABLE_DIR, "M5_1b_SE5_SE7_reference_patient_distribution_summary.tsv"),
  sep = "\t"
)

p_focus_dist <- ggplot(
  ref_focus_long,
  aes(x = ReferenceGroup, y = CLR)
) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.10, height = 0, size = 2.0, alpha = 0.8) +
  facet_wrap(~SE, scales = "free_y", ncol = 1) +
  labs(
    x = NULL,
    y = "Patient-level CLR",
    title = "M5.1b patient-level liver-reference distributions",
    subtitle = "SE5 is the primary audit target; SE7 is shown as a comparator."
  ) +
  theme_m5 +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(
  file.path(PLOT_DIR, "M5_1b_SE5_SE7_reference_patient_distributions.png"),
  p_focus_dist, width = 8.5, height = 7.0, dpi = 320
)
ggsave(
  file.path(PLOT_DIR, "M5_1b_SE5_SE7_reference_patient_distributions.pdf"),
  p_focus_dist, width = 8.5, height = 7.0
)

# ------------------------------------------------------------------------------
# 4. Audit 2 — paired primary vs adjacent/PN within HCC / ICC
# ------------------------------------------------------------------------------

# Extract cancer and status if available; otherwise infer from ReferenceGroup
cancer_col <- pick_col(ref, c("CancerType", "Cancer", "cancer_type"), required = FALSE)
status_col <- pick_col(ref, c("DiseaseStatus", "Status", "disease_status"), required = FALSE)

ref[, CancerAudit := fifelse(
  ReferenceGroup %in% c("HCC_primary", "HCC_adjacent"), "HCC",
  fifelse(ReferenceGroup %in% c("ICC_primary", "ICC_adjacent"), "ICC", NA_character_)
)]
ref[, StatusAudit := fifelse(
  ReferenceGroup %in% c("HCC_primary", "ICC_primary"), "PT",
  fifelse(ReferenceGroup %in% c("HCC_adjacent", "ICC_adjacent"), "PN", NA_character_)
)]

pairable <- ref[
  !is.na(CancerAudit) & StatusAudit %in% c("PT", "PN")
]

pair_counts <- pairable[
  , .(nStatus = uniqueN(StatusAudit)),
  by = .(CancerAudit, PatientID)
]
paired_ids <- pair_counts[nStatus == 2]

fwrite(
  paired_ids,
  file.path(TABLE_DIR, "M5_1b_primary_adjacent_paired_patient_index.tsv"),
  sep = "\t"
)

if (nrow(paired_ids) > 0) {
  pair_dt <- pairable[
    paired_ids,
    on = .(CancerAudit, PatientID),
    nomatch = 0
  ]

  pair_long <- melt(
    pair_dt,
    id.vars = c("CancerAudit", "PatientID", "StatusAudit"),
    measure.vars = SE_LEVELS,
    variable.name = "SE",
    value.name = "CLR"
  )

  pair_wide <- dcast(
    pair_long,
    CancerAudit + PatientID + SE ~ StatusAudit,
    value.var = "CLR"
  )

  if (all(c("PT", "PN") %in% names(pair_wide))) {
    pair_wide[, Delta_Tumor_minus_Adjacent := PT - PN]

    fwrite(
      pair_wide,
      file.path(TABLE_DIR, "M5_1b_primary_minus_adjacent_CLR_by_patient_SE.tsv"),
      sep = "\t"
    )

    pair_summary <- pair_wide[
      , .(
        nPairs = .N,
        MedianDelta = median(Delta_Tumor_minus_Adjacent, na.rm = TRUE),
        MeanDelta = mean(Delta_Tumor_minus_Adjacent, na.rm = TRUE),
        nTumorHigher = sum(Delta_Tumor_minus_Adjacent > 0, na.rm = TRUE),
        nTumorLower = sum(Delta_Tumor_minus_Adjacent < 0, na.rm = TRUE),
        PairedWilcoxonP = safe_wilcox_paired(PT, PN)
      ),
      by = .(CancerAudit, SE)
    ]

    fwrite(
      pair_summary,
      file.path(TABLE_DIR, "M5_1b_primary_adjacent_CLR_paired_summary.tsv"),
      sep = "\t"
    )

    # Focus plot SE5 / SE7
    p_pair_focus <- ggplot(
      pair_long[SE %in% FOCUS_SE],
      aes(
        x = factor(StatusAudit, levels = c("PN", "PT")),
        y = CLR,
        group = interaction(CancerAudit, PatientID)
      )
    ) +
      geom_line(alpha = 0.65) +
      geom_point(size = 2.2) +
      facet_grid(SE ~ CancerAudit, scales = "free_y") +
      labs(
        x = NULL,
        y = "Patient-level CLR",
        title = "Paired liver tumor versus adjacent tissue",
        subtitle = "Within-patient paired audit where both primary tumor and adjacent/PN are available."
      ) +
      theme_m5

    ggsave(
      file.path(PLOT_DIR, "M5_1b_SE5_SE7_primary_adjacent_paired_CLR.png"),
      p_pair_focus, width = 8.5, height = 6.0, dpi = 320
    )
    ggsave(
      file.path(PLOT_DIR, "M5_1b_SE5_SE7_primary_adjacent_paired_CLR.pdf"),
      p_pair_focus, width = 8.5, height = 6.0
    )

    # All 9 SE: tumor-adjacent paired delta
    p_pair_all <- ggplot(
      pair_wide,
      aes(
        x = factor(SE, levels = SE_LEVELS),
        y = Delta_Tumor_minus_Adjacent
      )
    ) +
      geom_hline(yintercept = 0, linewidth = 0.35) +
      geom_boxplot(outlier.shape = NA) +
      geom_jitter(width = 0.10, size = 1.8, alpha = 0.75) +
      facet_wrap(~CancerAudit, nrow = 1, scales = "free_y") +
      labs(
        x = NULL,
        y = "CLR difference: primary tumor - adjacent",
        title = "All-9-SE paired tumor–adjacent remodeling",
        subtitle = "Used to assess whether the HCC discrepancy is SE5-specific or reflects broader ecological remodeling."
      ) +
      theme_m5

    ggsave(
      file.path(PLOT_DIR, "M5_1b_all9SE_primary_minus_adjacent_CLR.png"),
      p_pair_all, width = 10.0, height = 4.8, dpi = 320
    )
    ggsave(
      file.path(PLOT_DIR, "M5_1b_all9SE_primary_minus_adjacent_CLR.pdf"),
      p_pair_all, width = 10.0, height = 4.8
    )
  }
} else {
  warning("No same-patient primary–adjacent pairs were found in the frozen liver-reference data.")
}

# ------------------------------------------------------------------------------
# 5. Audit 3 — all-9-SE reference profiles / HCC specificity
# ------------------------------------------------------------------------------

ref_all_long <- melt(
  ref,
  id.vars = c("PatientID", "ReferenceGroup"),
  measure.vars = SE_LEVELS,
  variable.name = "SE",
  value.name = "CLR"
)

ref_centroid <- ref_all_long[
  , .(
    RefCLR = mean(CLR, na.rm = TRUE),
    MedianCLR = median(CLR, na.rm = TRUE),
    nPatients = uniqueN(PatientID)
  ),
  by = .(ReferenceGroup, SE)
]

fwrite(
  ref_centroid,
  file.path(TABLE_DIR, "M5_1b_all9SE_reference_centroids.tsv"),
  sep = "\t"
)

p_ref_all <- ggplot(
  ref_centroid,
  aes(
    x = factor(SE, levels = SE_LEVELS),
    y = RefCLR,
    group = ReferenceGroup,
    shape = ReferenceGroup
  )
) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.2) +
  labs(
    x = NULL,
    y = "Patient-equal CLR centroid",
    title = "All-9-SE liver-reference profiles",
    subtitle = "HCC-primary should be interpreted as a liver-tumor ecology if its divergence is broad rather than SE5-specific.",
    shape = "Reference group"
  ) +
  theme_m5

ggsave(
  file.path(PLOT_DIR, "M5_1b_all9SE_reference_profiles.png"),
  p_ref_all, width = 9.0, height = 5.2, dpi = 320
)
ggsave(
  file.path(PLOT_DIR, "M5_1b_all9SE_reference_profiles.pdf"),
  p_ref_all, width = 9.0, height = 5.2
)

# Explicit HCC-primary vs HCC-adjacent contrast if both exist
hcc_contrast <- dcast(
  ref_centroid[ReferenceGroup %in% c("HCC_primary", "HCC_adjacent")],
  SE ~ ReferenceGroup,
  value.var = "RefCLR"
)

if (all(c("HCC_primary", "HCC_adjacent") %in% names(hcc_contrast))) {
  hcc_contrast[, HCC_primary_minus_adjacent := HCC_primary - HCC_adjacent]
  hcc_contrast[, AbsDifference := abs(HCC_primary_minus_adjacent)]
  hcc_contrast[, RankAbsDifference := frank(-AbsDifference, ties.method = "min")]

  fwrite(
    hcc_contrast[order(RankAbsDifference)],
    file.path(TABLE_DIR, "M5_1b_HCC_primary_vs_adjacent_all9SE_contrast.tsv"),
    sep = "\t"
  )
}

# ------------------------------------------------------------------------------
# 6. Audit 4 — raw fraction / occupancy support
# ------------------------------------------------------------------------------

raw_available <- file.exists(RAW_PATIENT_FILE)

if (raw_available) {
  raw <- fread(RAW_PATIENT_FILE)

  raw_patient_col <- pick_col(
    raw, c("PatientID", "Patient", "patient_id"),
    required = TRUE, label = "raw PatientID"
  )
  raw_cancer_col <- pick_col(
    raw, c("CancerType", "Cancer", "cancer_type"),
    required = TRUE, label = "raw CancerType"
  )
  raw_status_col <- pick_col(
    raw, c("DiseaseStatus", "Status", "disease_status"),
    required = TRUE, label = "raw DiseaseStatus"
  )
  raw_se_col <- pick_col(
    raw, c("FinalSE", "SE", "SpatialEcotype", "Ecotype"),
    required = TRUE, label = "raw SE"
  )

  fraction_col <- pick_col(
    raw,
    c(
      "Fraction_amongRecoveredSE",
      "FractionAmongRecoveredSE",
      "Fraction_RecoveredSE",
      "SEFraction",
      "Fraction"
    ),
    required = FALSE
  )
  occupancy_col <- pick_col(
    raw,
    c(
      "Occupancy_amongEligible",
      "OccupancyAmongEligible",
      "Occupancy",
      "SEOccupancy"
    ),
    required = FALSE
  )

  setnames(
    raw,
    c(raw_patient_col, raw_cancer_col, raw_status_col, raw_se_col),
    c("PatientID", "CancerType", "DiseaseStatus", "SE")
  )

  raw[, CancerType := toupper(trimws(as.character(CancerType)))]
  raw[, DiseaseStatus := std_status(DiseaseStatus)]
  raw[, SE := as.character(SE)]

  raw_ref <- raw[
    (CancerType %in% c("HCC", "ICC") & DiseaseStatus %in% c("PT", "PN")) |
      (CancerType == "NORMAL")
  ]

  # Build reference group. For Normal rows, restrict to frozen healthy-liver IDs.
  raw_ref[, ReferenceGroup := fifelse(
    CancerType == "HCC" & DiseaseStatus == "PT", "HCC_primary",
    fifelse(
      CancerType == "HCC" & DiseaseStatus == "PN", "HCC_adjacent",
      fifelse(
        CancerType == "ICC" & DiseaseStatus == "PT", "ICC_primary",
        fifelse(
          CancerType == "ICC" & DiseaseStatus == "PN", "ICC_adjacent",
          NA_character_
        )
      )
    )
  )]

  healthy_ids <- ref[ReferenceGroup == "Healthy_liver", unique(PatientID)]
  raw_ref[
    is.na(ReferenceGroup) & CancerType == "NORMAL" & PatientID %in% healthy_ids,
    ReferenceGroup := "Healthy_liver"
  ]

  raw_ref <- raw_ref[
    ReferenceGroup %in% REF_LEVELS & SE %in% FOCUS_SE
  ]

  measure_cols <- c()
  if (!is.na(fraction_col)) {
    setnames(raw_ref, fraction_col, "Fraction_amongRecoveredSE")
    measure_cols <- c(measure_cols, "Fraction_amongRecoveredSE")
  }
  if (!is.na(occupancy_col)) {
    setnames(raw_ref, occupancy_col, "Occupancy_amongEligible")
    measure_cols <- c(measure_cols, "Occupancy_amongEligible")
  }

  if (length(measure_cols) > 0) {
    raw_long <- melt(
      raw_ref,
      id.vars = c("PatientID", "CancerType", "DiseaseStatus", "SE", "ReferenceGroup"),
      measure.vars = measure_cols,
      variable.name = "Measure",
      value.name = "Value"
    )
    raw_long[, ReferenceGroup := factor(ReferenceGroup, levels = REF_LEVELS)]
    raw_long[, SE := factor(SE, levels = FOCUS_SE)]

    raw_summary <- raw_long[
      , .(
        nPatients = uniqueN(PatientID),
        Median = median(Value, na.rm = TRUE),
        Mean = mean(Value, na.rm = TRUE),
        SD = sd(Value, na.rm = TRUE),
        IQR = IQR(Value, na.rm = TRUE)
      ),
      by = .(SE, Measure, ReferenceGroup)
    ]

    fwrite(
      raw_summary,
      file.path(TABLE_DIR, "M5_1b_SE5_SE7_raw_fraction_occupancy_summary.tsv"),
      sep = "\t"
    )

    p_raw <- ggplot(
      raw_long,
      aes(x = ReferenceGroup, y = Value)
    ) +
      geom_boxplot(outlier.shape = NA, width = 0.6) +
      geom_jitter(width = 0.10, size = 1.8, alpha = 0.8) +
      facet_grid(SE ~ Measure, scales = "free_y") +
      labs(
        x = NULL,
        y = NULL,
        title = "Raw fraction / occupancy support for SE5 and SE7",
        subtitle = "Supportive descriptive analysis to check whether CLR patterns reflect the underlying SE abundance representation."
      ) +
      theme_m5 +
      theme(axis.text.x = element_text(angle = 30, hjust = 1))

    ggsave(
      file.path(PLOT_DIR, "M5_1b_SE5_SE7_raw_fraction_occupancy.png"),
      p_raw, width = 10.5, height = 7.0, dpi = 320
    )
    ggsave(
      file.path(PLOT_DIR, "M5_1b_SE5_SE7_raw_fraction_occupancy.pdf"),
      p_raw, width = 10.5, height = 7.0
    )

    # Paired raw primary-adjacent when possible
    raw_pair_index <- unique(
      raw_ref[
        CancerType %in% c("HCC", "ICC") & DiseaseStatus %in% c("PT", "PN"),
        .(CancerType, PatientID, DiseaseStatus)
      ]
    )[
      , .(nStatus = uniqueN(DiseaseStatus)),
      by = .(CancerType, PatientID)
    ][nStatus == 2]

    if (nrow(raw_pair_index) > 0) {
      raw_pair <- raw_long[
        raw_pair_index,
        on = .(CancerType, PatientID),
        nomatch = 0
      ]

      raw_pair_wide <- dcast(
        raw_pair,
        CancerType + PatientID + SE + Measure ~ DiseaseStatus,
        value.var = "Value"
      )

      if (all(c("PT", "PN") %in% names(raw_pair_wide))) {
        raw_pair_wide[, Delta_Tumor_minus_Adjacent := PT - PN]

        fwrite(
          raw_pair_wide,
          file.path(TABLE_DIR, "M5_1b_primary_minus_adjacent_raw_by_patient_SE.tsv"),
          sep = "\t"
        )

        p_raw_pair <- ggplot(
          raw_pair,
          aes(
            x = factor(DiseaseStatus, levels = c("PN", "PT")),
            y = Value,
            group = interaction(CancerType, PatientID)
          )
        ) +
          geom_line(alpha = 0.65) +
          geom_point(size = 2) +
          facet_grid(SE + CancerType ~ Measure, scales = "free_y") +
          labs(
            x = NULL,
            y = NULL,
            title = "Paired raw fraction / occupancy: tumor versus adjacent"
          ) +
          theme_m5

        ggsave(
          file.path(PLOT_DIR, "M5_1b_SE5_SE7_primary_adjacent_paired_raw.png"),
          p_raw_pair, width = 10.5, height = 8.0, dpi = 320
        )
      }
    }
  } else {
    warning(
      "Raw patient master file was found, but fraction/occupancy columns could not be recognized.\n",
      "Available fields: ", paste(names(raw), collapse = ", ")
    )
  }
} else {
  warning(
    "Raw patient file not found: ", RAW_PATIENT_FILE,
    "\nCLR audits will run, but raw fraction/occupancy support will be skipped."
  )
}

# ------------------------------------------------------------------------------
# 7. Automated report
# ------------------------------------------------------------------------------

report_file <- file.path(REPORT_DIR, "M5_1b_reference_consistency_audit_report.txt")

sink(report_file)

cat("M5.1b — LIVER-REFERENCE CONSISTENCY AUDIT\n")
cat("========================================\n\n")

cat("PURPOSE\n")
cat("Assess why HCC-primary differs from other liver references in M5.1,\n")
cat("with SE5 as the primary target and SE7 as a comparator.\n\n")

cat("REFERENCE COUNTS\n")
print(ref_counts)
cat("\n")

cat("SE5 / SE7 PATIENT-LEVEL DISTRIBUTION SUMMARY\n")
print(focus_stats)
cat("\n")

cat("PRIMARY-ADJACENT PAIR AVAILABILITY\n")
if (exists("paired_ids") && nrow(paired_ids) > 0) {
  print(paired_ids)
  cat("\n")
  if (exists("pair_summary")) {
    cat("PAIRED CLR SUMMARY\n")
    print(pair_summary[SE %in% FOCUS_SE])
    cat("\n")
  }
} else {
  cat("No same-patient primary-adjacent pairs identified.\n\n")
}

cat("HCC PRIMARY VS ADJACENT — ALL 9 SE\n")
if (exists("hcc_contrast") &&
    all(c("HCC_primary", "HCC_adjacent") %in% names(hcc_contrast))) {
  print(hcc_contrast[order(RankAbsDifference)])
} else {
  cat("HCC-primary vs HCC-adjacent centroid contrast unavailable.\n")
}
cat("\n\n")

cat("RAW SUPPORT\n")
cat("Raw patient file exists: ", raw_available, "\n", sep = "")
if (raw_available && exists("measure_cols")) {
  cat("Recognized raw measures: ", paste(measure_cols, collapse = ", "), "\n", sep = "")
}
cat("\n")

cat("INTERPRETATION GUIDE\n")
cat("A) If HCC-primary patients are internally consistent and paired HCC tumor-vs-adjacent\n")
cat("   shows a reproducible SE5 shift, the HCC discrepancy is likely biological rather than\n")
cat("   driven by a few outliers.\n")
cat("B) If HCC-primary differs from HCC-adjacent across many SEs, HCC-primary should be\n")
cat("   treated as a distinct primary-liver-tumor ecology, not a direct proxy for baseline liver.\n")
cat("C) If the discrepancy is concentrated on SE5, this supports an HCC-specific SE5 remodeling.\n")
cat("D) If CLR and raw fraction/occupancy agree, the SE5 pattern is less likely to be a pure\n")
cat("   compositional-coordinate artifact.\n")
cat("E) If HCC-primary is highly variable or a result is driven by one/few patients, downgrade\n")
cat("   HCC-primary as an unstable reference rather than forcing a biological interpretation.\n")

sink()

message("M5.1b complete.")
message("Report: ", report_file)
message("Key plot 1: ",
        file.path(PLOT_DIR, "M5_1b_SE5_SE7_reference_patient_distributions.png"))
message("Key plot 2: ",
        file.path(PLOT_DIR, "M5_1b_all9SE_reference_profiles.png"))
if (exists("pair_summary")) {
  message("Key plot 3: ",
          file.path(PLOT_DIR, "M5_1b_SE5_SE7_primary_adjacent_paired_CLR.png"))
}
