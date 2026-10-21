#!/usr/bin/env Rscript

# ==============================================================================
# M5.1c — SE5 raw fraction / occupancy support
#
# Purpose:
#   Complete the final sensitivity check for M5.1:
#   determine whether the SE5 CLR pattern is also visible in the original
#   abundance representations (raw fraction and occupancy).
#
# Key design:
#   - Focus ONLY on SE5.
#   - Use SAMPLE-level M2 master, then average samples equally within each
#     PatientID x DiseaseStatus x SE. This matches the frozen M2 design for
#     patient-level descriptive raw quantities.
#   - Analyze five liver-reference contexts separately:
#       Healthy_liver
#       HCC_adjacent
#       ICC_adjacent
#       HCC_primary
#       ICC_primary
#   - Perform paired primary-vs-adjacent analysis where same-patient pairs exist.
#   - No new SE screening; this is supportive/descriptive only.
#
# Project root:
#   ./SE_metastasis
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

M2_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M2_SE_landscape", "M2_1_quantification"
)

SAMPLE_MASTER <- file.path(M2_DIR, "M2_1_sample_SE_master_long.tsv.gz")

M3_INPUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M3_host_organ_convergence", "M3_1_input"
)

REF_CLR_FILE <- file.path(M3_INPUT_DIR, "M3_1_liver_reference_patient_CLR.tsv")
REF_MANIFEST_FILE <- file.path(M3_INPUT_DIR, "M3_1_liver_reference_manifest.tsv")

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_1c_SE5_raw_support"
)
TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

for (f in c(SAMPLE_MASTER, REF_CLR_FILE)) {
  if (!file.exists(f)) stop("Missing input: ", f)
}

REF_LEVELS <- c(
  "Healthy_liver",
  "HCC_adjacent",
  "ICC_adjacent",
  "HCC_primary",
  "ICC_primary"
)

# ------------------------------------------------------------------------------
# 1. Helpers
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

  z[z %in% c("PRIMARY", "PRIMARY_TUMOR", "PRIMARY TUMOR",
             "TUMOR", "T")] <- "PT"

  z[z %in% c("ADJACENT", "ADJ", "PARA", "PARATUMOR",
             "PARA-TUMOR", "PN", "NON-TUMOR", "NON_TUMOR",
             "NORMAL_ADJACENT", "NONTUMOR")] <- "PN"

  z[z %in% c("NORMAL", "HEALTHY", "NN", "NT")] <- "NT"

  z
}

safe_paired_wilcox <- function(x, y) {
  ok <- complete.cases(x, y)
  if (sum(ok) < 2) return(NA_real_)
  suppressWarnings(
    wilcox.test(x[ok], y[ok], paired = TRUE, exact = FALSE)$p.value
  )
}

theme_m5 <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1),
    legend.position = "right"
  )

# ------------------------------------------------------------------------------
# 2. Read sample-level M2 master
# ------------------------------------------------------------------------------

dt <- fread(SAMPLE_MASTER)

message("Input fields:")
message(paste(names(dt), collapse = ", "))

sample_col <- pick_col(
  dt, c("SampleID", "Sample", "sample_id"),
  required = TRUE, label = "SampleID"
)

patient_col <- pick_col(
  dt, c("PatientID", "Patient", "patient_id"),
  required = TRUE, label = "PatientID"
)

cancer_col <- pick_col(
  dt, c("CancerType", "Cancer", "cancer_type"),
  required = TRUE, label = "CancerType"
)

status_col <- pick_col(
  dt, c("DiseaseStatus", "Status", "disease_status"),
  required = TRUE, label = "DiseaseStatus"
)

se_col <- pick_col(
  dt, c("FinalSE", "SE", "SpatialEcotype", "Ecotype"),
  required = TRUE, label = "SE"
)

tissue_col <- pick_col(
  dt, c("TissueSite", "Tissue", "Organ", "tissue_site"),
  required = FALSE
)

setnames(
  dt,
  c(sample_col, patient_col, cancer_col, status_col, se_col),
  c("SampleID", "PatientID", "CancerType", "DiseaseStatus", "SE")
)

dt[, CancerType := toupper(trimws(as.character(CancerType)))]
dt[, DiseaseStatus := std_status(DiseaseStatus)]
dt[, SE := toupper(trimws(as.character(SE)))]

# ------------------------------------------------------------------------------
# 3. Identify or reconstruct raw fraction / occupancy
# ------------------------------------------------------------------------------

fraction_col <- pick_col(
  dt,
  c(
    "Fraction_amongRecoveredSE",
    "fraction_amongRecoveredSE",
    "FractionAmongRecoveredSE",
    "SEFraction",
    "Fraction"
  ),
  required = FALSE
)

occupancy_col <- pick_col(
  dt,
  c(
    "Occupancy_amongEligible",
    "occupancy_amongEligible",
    "OccupancyAmongEligible",
    "SEOccupancy",
    "Occupancy"
  ),
  required = FALSE
)

# If direct fields are absent, reconstruct from sample-level counts.
n_se_col <- pick_col(
  dt,
  c("nSECells", "N_SE_cells", "nSE", "SECells"),
  required = FALSE
)

n_recovered_col <- pick_col(
  dt,
  c("nRecoveredSE", "N_RecoveredSE", "RecoveredSECells"),
  required = FALSE
)

n_eligible_col <- pick_col(
  dt,
  c("nEligibleCells", "nEligible", "N_EligibleCells", "EligibleCells"),
  required = FALSE
)

if (!is.na(fraction_col)) {
  dt[, Fraction_amongRecoveredSE := as.numeric(get(fraction_col))]
} else {
  if (is.na(n_se_col) || is.na(n_recovered_col)) {
    stop(
      "Could not find Fraction_amongRecoveredSE and could not reconstruct it.\n",
      "Need nSECells and nRecoveredSE.\n",
      "Available fields: ", paste(names(dt), collapse = ", ")
    )
  }

  dt[, Fraction_amongRecoveredSE :=
       fifelse(
         as.numeric(get(n_recovered_col)) > 0,
         as.numeric(get(n_se_col)) / as.numeric(get(n_recovered_col)),
         NA_real_
       )]
}

if (!is.na(occupancy_col)) {
  dt[, Occupancy_amongEligible := as.numeric(get(occupancy_col))]
} else {
  if (is.na(n_se_col) || is.na(n_eligible_col)) {
    stop(
      "Could not find Occupancy_amongEligible and could not reconstruct it.\n",
      "Need nSECells and nEligibleCells.\n",
      "Available fields: ", paste(names(dt), collapse = ", ")
    )
  }

  dt[, Occupancy_amongEligible :=
       fifelse(
         as.numeric(get(n_eligible_col)) > 0,
         as.numeric(get(n_se_col)) / as.numeric(get(n_eligible_col)),
         NA_real_
       )]
}

# Save field audit
field_audit <- data.table(
  Item = c(
    "Fraction source",
    "Occupancy source",
    "nSECells field",
    "nRecoveredSE field",
    "nEligibleCells field"
  ),
  Value = c(
    ifelse(is.na(fraction_col), "reconstructed", fraction_col),
    ifelse(is.na(occupancy_col), "reconstructed", occupancy_col),
    ifelse(is.na(n_se_col), "not used/not found", n_se_col),
    ifelse(is.na(n_recovered_col), "not used/not found", n_recovered_col),
    ifelse(is.na(n_eligible_col), "not used/not found", n_eligible_col)
  )
)

fwrite(
  field_audit,
  file.path(TABLE_DIR, "M5_1c_raw_field_audit.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 4. Restrict to SE5 and assign liver-reference groups
# ------------------------------------------------------------------------------

se5 <- dt[SE == "SE5"]

if (nrow(se5) == 0) stop("No SE5 rows found in sample master.")

# Healthy liver IDs are taken from frozen M3 reference input, not guessed from
# all Normal tissues.
ref_clr <- fread(REF_CLR_FILE)

ref_patient_col <- pick_col(
  ref_clr, c("PatientID", "Patient", "patient_id"),
  required = TRUE, label = "reference PatientID"
)

if (ref_patient_col != "PatientID") {
  setnames(ref_clr, ref_patient_col, "PatientID")
}

ref_cancer_col <- pick_col(
  ref_clr, c("CancerType", "Cancer", "cancer_type"),
  required = TRUE, label = "reference CancerType"
)

ref_status_col <- pick_col(
  ref_clr, c("DiseaseStatus", "Status", "disease_status"),
  required = FALSE
)

ref_tissue_col <- pick_col(
  ref_clr, c("TissueSite", "Tissue", "Organ", "tissue_site"),
  required = FALSE
)

ref_clr[, refCancer := toupper(trimws(as.character(get(ref_cancer_col))))]

if (!is.na(ref_tissue_col)) {
  ref_clr[, refTissue := toupper(trimws(as.character(get(ref_tissue_col))))]
} else {
  ref_clr[, refTissue := NA_character_]
}

healthy_ids <- ref_clr[
  refCancer == "NORMAL" & refTissue == "LIVER",
  unique(PatientID)
]

# Fallback: if TissueSite was not retained in CLR file, use manifest.
if (length(healthy_ids) == 0 && file.exists(REF_MANIFEST_FILE)) {
  man <- fread(REF_MANIFEST_FILE)

  man_patient_col <- pick_col(
    man, c("PatientID", "Patient", "patient_id"),
    required = TRUE, label = "manifest PatientID"
  )
  man_cancer_col <- pick_col(
    man, c("CancerType", "Cancer", "cancer_type"),
    required = TRUE, label = "manifest CancerType"
  )
  man_tissue_col <- pick_col(
    man, c("TissueSite", "Tissue", "Organ", "tissue_site"),
    required = TRUE, label = "manifest TissueSite"
  )

  man[, tmpCancer := toupper(trimws(as.character(get(man_cancer_col))))]
  man[, tmpTissue := toupper(trimws(as.character(get(man_tissue_col))))]

  healthy_ids <- unique(
    man[tmpCancer == "NORMAL" & tmpTissue == "LIVER", get(man_patient_col)]
  )
}

if (length(healthy_ids) == 0) {
  stop("Could not identify frozen healthy-liver PatientIDs.")
}

se5[, ReferenceGroup := fifelse(
  CancerType == "HCC" & DiseaseStatus == "PT", "HCC_primary",
  fifelse(
    CancerType == "HCC" & DiseaseStatus == "PN", "HCC_adjacent",
    fifelse(
      CancerType == "ICC" & DiseaseStatus == "PT", "ICC_primary",
      fifelse(
        CancerType == "ICC" & DiseaseStatus == "PN", "ICC_adjacent",
        fifelse(
          PatientID %in% healthy_ids, "Healthy_liver",
          NA_character_
        )
      )
    )
  )
)]

se5 <- se5[ReferenceGroup %in% REF_LEVELS]
se5[, ReferenceGroup := factor(ReferenceGroup, levels = REF_LEVELS)]

if (nrow(se5) == 0) stop("No SE5 liver-reference samples identified.")

# ------------------------------------------------------------------------------
# 5. Aggregate SAMPLE -> PATIENT-STATUS using equal-weight arithmetic mean
# ------------------------------------------------------------------------------

patient_se5 <- se5[
  ,
  .(
    nSamples = uniqueN(SampleID),
    Fraction_amongRecoveredSE = mean(Fraction_amongRecoveredSE, na.rm = TRUE),
    Occupancy_amongEligible = mean(Occupancy_amongEligible, na.rm = TRUE)
  ),
  by = .(
    PatientID,
    CancerType,
    DiseaseStatus,
    ReferenceGroup
  )
]

fwrite(
  patient_se5,
  file.path(TABLE_DIR, "M5_1c_SE5_patient_level_raw_metrics.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 6. Reference-group summaries
# ------------------------------------------------------------------------------

summary_dt <- patient_se5[
  ,
  .(
    nPatients = uniqueN(PatientID),

    FractionMedian = median(Fraction_amongRecoveredSE, na.rm = TRUE),
    FractionMean = mean(Fraction_amongRecoveredSE, na.rm = TRUE),
    FractionIQR = IQR(Fraction_amongRecoveredSE, na.rm = TRUE),
    FractionSD = sd(Fraction_amongRecoveredSE, na.rm = TRUE),

    OccupancyMedian = median(Occupancy_amongEligible, na.rm = TRUE),
    OccupancyMean = mean(Occupancy_amongEligible, na.rm = TRUE),
    OccupancyIQR = IQR(Occupancy_amongEligible, na.rm = TRUE),
    OccupancySD = sd(Occupancy_amongEligible, na.rm = TRUE)
  ),
  by = ReferenceGroup
]

fwrite(
  summary_dt,
  file.path(TABLE_DIR, "M5_1c_SE5_raw_reference_summary.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 7. Paired HCC / ICC primary vs adjacent
# ------------------------------------------------------------------------------

pair_candidates <- patient_se5[
  CancerType %in% c("HCC", "ICC") &
    DiseaseStatus %in% c("PT", "PN")
]

pair_index <- pair_candidates[
  ,
  .(nStatus = uniqueN(DiseaseStatus)),
  by = .(CancerType, PatientID)
][nStatus == 2]

fwrite(
  pair_index,
  file.path(TABLE_DIR, "M5_1c_SE5_primary_adjacent_pair_index.tsv"),
  sep = "\t"
)

paired_long <- pair_candidates[
  pair_index,
  on = .(CancerType, PatientID),
  nomatch = 0
]

paired_fraction <- dcast(
  paired_long,
  CancerType + PatientID ~ DiseaseStatus,
  value.var = "Fraction_amongRecoveredSE"
)

paired_occupancy <- dcast(
  paired_long,
  CancerType + PatientID ~ DiseaseStatus,
  value.var = "Occupancy_amongEligible"
)

if (all(c("PT", "PN") %in% names(paired_fraction))) {
  paired_fraction[, Delta_Tumor_minus_Adjacent := PT - PN]
}

if (all(c("PT", "PN") %in% names(paired_occupancy))) {
  paired_occupancy[, Delta_Tumor_minus_Adjacent := PT - PN]
}

fwrite(
  paired_fraction,
  file.path(TABLE_DIR, "M5_1c_SE5_paired_fraction.tsv"),
  sep = "\t"
)

fwrite(
  paired_occupancy,
  file.path(TABLE_DIR, "M5_1c_SE5_paired_occupancy.tsv"),
  sep = "\t"
)

paired_summary <- rbindlist(
  lapply(c("HCC", "ICC"), function(ca) {

    f <- paired_fraction[CancerType == ca]
    o <- paired_occupancy[CancerType == ca]

    data.table(
      CancerType = ca,
      nPairs = nrow(f),

      FractionMedianDelta =
        if (nrow(f) > 0) median(f$Delta_Tumor_minus_Adjacent, na.rm = TRUE) else NA_real_,
      FractionTumorHigher =
        if (nrow(f) > 0) sum(f$Delta_Tumor_minus_Adjacent > 0, na.rm = TRUE) else 0L,
      FractionTumorLower =
        if (nrow(f) > 0) sum(f$Delta_Tumor_minus_Adjacent < 0, na.rm = TRUE) else 0L,
      FractionPairedWilcoxonP =
        if (nrow(f) > 1) safe_paired_wilcox(f$PT, f$PN) else NA_real_,

      OccupancyMedianDelta =
        if (nrow(o) > 0) median(o$Delta_Tumor_minus_Adjacent, na.rm = TRUE) else NA_real_,
      OccupancyTumorHigher =
        if (nrow(o) > 0) sum(o$Delta_Tumor_minus_Adjacent > 0, na.rm = TRUE) else 0L,
      OccupancyTumorLower =
        if (nrow(o) > 0) sum(o$Delta_Tumor_minus_Adjacent < 0, na.rm = TRUE) else 0L,
      OccupancyPairedWilcoxonP =
        if (nrow(o) > 1) safe_paired_wilcox(o$PT, o$PN) else NA_real_
    )
  }),
  fill = TRUE
)

fwrite(
  paired_summary,
  file.path(TABLE_DIR, "M5_1c_SE5_paired_raw_summary.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 8. Plot: five reference groups
# ------------------------------------------------------------------------------

plot_long <- melt(
  patient_se5,
  id.vars = c("PatientID", "CancerType", "DiseaseStatus", "ReferenceGroup"),
  measure.vars = c("Fraction_amongRecoveredSE", "Occupancy_amongEligible"),
  variable.name = "Measure",
  value.name = "Value"
)

plot_long[, Measure := factor(
  Measure,
  levels = c("Fraction_amongRecoveredSE", "Occupancy_amongEligible"),
  labels = c("Fraction among recovered SE", "Occupancy among eligible cells")
)]

p_ref <- ggplot(
  plot_long,
  aes(x = ReferenceGroup, y = Value)
) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.10, size = 2.0, alpha = 0.8) +
  facet_wrap(~Measure, scales = "free_y", ncol = 1) +
  labs(
    x = NULL,
    y = "Patient-level raw SE5 abundance",
    title = "SE5 raw abundance across liver-reference contexts",
    subtitle = "Sample-level raw metrics were averaged equally within each patient-status."
  ) +
  theme_m5

ggsave(
  file.path(PLOT_DIR, "M5_1c_SE5_raw_reference_distributions.png"),
  p_ref, width = 8.5, height = 7.0, dpi = 320
)

ggsave(
  file.path(PLOT_DIR, "M5_1c_SE5_raw_reference_distributions.pdf"),
  p_ref, width = 8.5, height = 7.0
)

# ------------------------------------------------------------------------------
# 9. Plot: paired HCC/ICC primary vs adjacent
# ------------------------------------------------------------------------------

if (nrow(paired_long) > 0) {

  paired_plot <- melt(
    paired_long,
    id.vars = c("CancerType", "PatientID", "DiseaseStatus"),
    measure.vars = c("Fraction_amongRecoveredSE", "Occupancy_amongEligible"),
    variable.name = "Measure",
    value.name = "Value"
  )

  paired_plot[, Measure := factor(
    Measure,
    levels = c("Fraction_amongRecoveredSE", "Occupancy_amongEligible"),
    labels = c("Fraction among recovered SE", "Occupancy among eligible cells")
  )]

  paired_plot[, DiseaseStatus := factor(
    DiseaseStatus,
    levels = c("PN", "PT"),
    labels = c("Adjacent/PN", "Primary tumor")
  )]

  p_pair <- ggplot(
    paired_plot,
    aes(
      x = DiseaseStatus,
      y = Value,
      group = interaction(CancerType, PatientID)
    )
  ) +
    geom_line(alpha = 0.7) +
    geom_point(size = 2.2) +
    facet_grid(Measure ~ CancerType, scales = "free_y") +
    labs(
      x = NULL,
      y = "Patient-level raw SE5 abundance",
      title = "Paired SE5 raw abundance: liver tumor versus adjacent tissue",
      subtitle = "Same-patient primary–adjacent pairs only."
    ) +
    theme_m5 +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

  ggsave(
    file.path(PLOT_DIR, "M5_1c_SE5_primary_adjacent_paired_raw.png"),
    p_pair, width = 9.0, height = 6.5, dpi = 320
  )

  ggsave(
    file.path(PLOT_DIR, "M5_1c_SE5_primary_adjacent_paired_raw.pdf"),
    p_pair, width = 9.0, height = 6.5
  )
}

# ------------------------------------------------------------------------------
# 10. Automated report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "M5_1c_SE5_raw_support_report.txt"
)

sink(report_file)

cat("M5.1c — SE5 RAW FRACTION / OCCUPANCY SUPPORT\n")
cat("============================================\n\n")

cat("PURPOSE\n")
cat("Check whether the SE5 CLR reference pattern is supported by raw fraction and occupancy.\n\n")

cat("FIELD AUDIT\n")
print(field_audit)
cat("\n")

cat("HEALTHY LIVER IDS\n")
cat(paste(healthy_ids, collapse = ", "), "\n\n")

cat("REFERENCE-GROUP SUMMARY\n")
print(summary_dt)
cat("\n")

cat("PRIMARY-ADJACENT PAIR INDEX\n")
print(pair_index)
cat("\n")

cat("PAIRED RAW SUMMARY\n")
print(paired_summary)
cat("\n")

cat("INTERPRETATION GUIDE\n")
cat("- If HCC-primary shows higher SE5 raw fraction/occupancy than HCC-adjacent,\n")
cat("  especially in paired patients, this supports the CLR finding that HCC tumor\n")
cat("  ecology actively raises SE5 relative to adjacent liver.\n")
cat("- If healthy/adjacent liver remain relatively SE5-low in raw metrics, this\n")
cat("  supports the interpretation that M4 recurrent SE5 loss is concordant with\n")
cat("  non-tumor hepatic ecology.\n")
cat("- Raw metrics are supportive/descriptive; CLR remains the primary compositional\n")
cat("  representation for inferential interpretation.\n")

sink()

message("M5.1c complete.")
message("Report: ", report_file)
message("Key plot: ",
        file.path(PLOT_DIR, "M5_1c_SE5_raw_reference_distributions.png"))
message("Paired plot: ",
        file.path(PLOT_DIR, "M5_1c_SE5_primary_adjacent_paired_raw.png"))
