#!/usr/bin/env Rscript

# =============================================================================
# M4_3_recurrent_vs_origin_conditioned_remodeling.R
#
# Question:
#   For SE dimensions prioritized by M4.2, is PT->HM remodeling recurrent
#   across cancer origins, or predominantly origin-conditioned?
#
# Primary scope: Full-8 only.
# Focus: SE2, SE6, SE7; SE8 is a retained-pattern comparator.
#
# Reuses frozen M2.4 outputs; no differential tests are rerun.
# No new score/index and no arbitrary shared/remodeled cutoff is created.
# =============================================================================

project_dir <- "./SE_metastasis"

M2_ROOT <- file.path(project_dir, "results", "01_panCancer_LM", "M2_SE_landscape")
M24_DIR <- file.path(M2_ROOT, "M2_4_rewiring")
M4_ROOT <- file.path(project_dir, "results", "01_panCancer_LM", "M4_origin_SE_organization")
M42_DIR <- file.path(M4_ROOT, "M4_2_origin_pattern_preservation")

OUT_DIR <- file.path(M4_ROOT, "M4_3_remodeling_pattern")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")
for (d in c(OUT_DIR, PLOT_DIR, REPORT_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

FULL8_CANCERS <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET")
FINAL_SES <- paste0("SE", 1:9)
FOCUS_SES <- c("SE2", "SE6", "SE7", "SE8")

required_pkgs <- c("data.table", "ggplot2")
miss <- required_pkgs[!vapply(required_pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))]
if (length(miss)) stop("Missing package(s): ", paste(miss, collapse = ", "))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

write_tsv <- function(x, f) fwrite(x, f, sep = "\t", quote = FALSE, na = "NA")
safe_median <- function(x) { x <- x[is.finite(x)]; if (!length(x)) NA_real_ else median(x) }
safe_mean <- function(x) { x <- x[is.finite(x)]; if (!length(x)) NA_real_ else mean(x) }
collapse_names <- function(x) { x <- unique(x[!is.na(x) & nzchar(x)]); if (!length(x)) "None" else paste(x, collapse = ", ") }
direction_label <- function(x, tol = 1e-12) {
  ifelse(!is.finite(x), NA_character_, ifelse(x > tol, "Increase", ifelse(x < -tol, "Decrease", "Zero")))
}

contrast_file <- file.path(M24_DIR, "M2_4_cancer_SE_contrasts_main.tsv")
paired_file <- file.path(M24_DIR, "M2_4_paired_patient_deltaSE.tsv")
m42_file <- file.path(M42_DIR, "M4_2_perSE_origin_pattern_preservation.tsv")
for (f in c(contrast_file, paired_file, m42_file)) if (!file.exists(f)) stop("Required input not found: ", f)

contrast <- fread(contrast_file, na.strings = c("NA", ""))
paired <- fread(paired_file, na.strings = c("NA", ""))
m42 <- fread(m42_file, na.strings = c("NA", ""))

req_contrast <- c("CancerType", "SE", "nPT", "nHM", "DeltaCLR_Median", "DeltaCLR_Mean", "EvidenceTier")
req_paired <- c("CancerType", "PatientID", "SE", "DeltaCLR")
req_m42 <- c("Cohort", "SE", "SpearmanRho", "ExactPermutationP")
for (x in req_contrast) if (!x %in% names(contrast)) stop("Missing M2.4 contrast column: ", x)
for (x in req_paired) if (!x %in% names(paired)) stop("Missing M2.4 paired column: ", x)
for (x in req_m42) if (!x %in% names(m42)) stop("Missing M4.2 column: ", x)

contrast <- contrast[CancerType %in% FULL8_CANCERS & SE %in% FINAL_SES]
paired <- paired[CancerType %in% FULL8_CANCERS & SE %in% FINAL_SES]
m42_full8 <- m42[Cohort == "Full-8" & SE %in% FINAL_SES]

if (!setequal(unique(contrast$CancerType), FULL8_CANCERS)) stop("Full-8 cancer set mismatch in M2.4 contrasts.")
if (anyDuplicated(contrast[, .(CancerType, SE)])) stop("Duplicated CancerType x SE rows in M2.4 contrasts.")
if (anyDuplicated(paired[, .(CancerType, PatientID, SE)])) stop("Duplicated paired patient x SE rows.")
if (!all(FOCUS_SES %in% contrast$SE) || !all(FOCUS_SES %in% m42_full8$SE)) stop("Focused SE missing from inputs.")

# -----------------------------------------------------------------------------
# Full 9-SE context (descriptive only)
# -----------------------------------------------------------------------------
contrast[, Direction := direction_label(DeltaCLR_Median)]

all_se_summary <- contrast[, .(
  nCancers = .N,
  nIncrease = sum(Direction == "Increase", na.rm = TRUE),
  nDecrease = sum(Direction == "Decrease", na.rm = TRUE),
  nZero = sum(Direction == "Zero", na.rm = TRUE),
  MedianCancerDeltaCLR = safe_median(DeltaCLR_Median),
  MeanCancerDeltaCLR = safe_mean(DeltaCLR_Mean),
  IncreasingCancers = collapse_names(CancerType[Direction == "Increase"]),
  DecreasingCancers = collapse_names(CancerType[Direction == "Decrease"])
), by = SE]

all_se_summary <- merge(
  all_se_summary,
  m42_full8[, .(SE, SpearmanRho, ExactPermutationP)],
  by = "SE", all.x = TRUE, sort = FALSE
)
all_se_summary[, SEOrder := match(SE, FINAL_SES)]
setorder(all_se_summary, SEOrder)
write_tsv(all_se_summary, file.path(OUT_DIR, "M4_3_allSE_direction_context.tsv"))

# -----------------------------------------------------------------------------
# Focused cancer-level effects
# -----------------------------------------------------------------------------
focus_cancer <- copy(contrast[SE %in% FOCUS_SES])
focus_cancer[, Direction := direction_label(DeltaCLR_Median)]
focus_cancer[, CancerOrder := match(CancerType, FULL8_CANCERS)]
focus_cancer[, SEOrder := match(SE, FOCUS_SES)]
setorder(focus_cancer, SEOrder, CancerOrder)
write_tsv(focus_cancer, file.path(OUT_DIR, "M4_3_selected_SE_cancer_effects.tsv"))

# -----------------------------------------------------------------------------
# Focused paired-patient support
# -----------------------------------------------------------------------------
focus_paired <- copy(paired[SE %in% FOCUS_SES])
focus_paired[, Direction := direction_label(DeltaCLR)]
focus_paired[, PatientLabel := paste0(CancerType, " | ", PatientID)]
focus_paired[, SEOrder := match(SE, FOCUS_SES)]
setorder(focus_paired, SEOrder, CancerType, PatientID)
write_tsv(focus_paired, file.path(OUT_DIR, "M4_3_selected_SE_paired_patient_deltas.tsv"))

# -----------------------------------------------------------------------------
# Focused summary; deliberately no automatic biological classification
# -----------------------------------------------------------------------------
summary_cancer <- focus_cancer[, .(
  nCancers = .N,
  nIncrease = sum(Direction == "Increase", na.rm = TRUE),
  nDecrease = sum(Direction == "Decrease", na.rm = TRUE),
  nZero = sum(Direction == "Zero", na.rm = TRUE),
  MedianCancerDeltaCLR = safe_median(DeltaCLR_Median),
  MeanCancerDeltaCLR = safe_mean(DeltaCLR_Mean),
  IncreasingCancers = collapse_names(CancerType[Direction == "Increase"]),
  DecreasingCancers = collapse_names(CancerType[Direction == "Decrease"]),
  Tier1Cancers = collapse_names(CancerType[EvidenceTier == "Tier1_inferential"]),
  Tier2Cancers = collapse_names(CancerType[EvidenceTier == "Tier2_directional"]),
  Tier3Cancers = collapse_names(CancerType[EvidenceTier == "Tier3_individual_only"])
), by = SE]

summary_paired <- focus_paired[, .(
  nPairedPatients = uniqueN(paste(CancerType, PatientID, sep = "||")),
  nPairedIncrease = sum(Direction == "Increase", na.rm = TRUE),
  nPairedDecrease = sum(Direction == "Decrease", na.rm = TRUE),
  nPairedZero = sum(Direction == "Zero", na.rm = TRUE),
  MedianPairedDeltaCLR = safe_median(DeltaCLR),
  IncreasingPairedPatients = collapse_names(PatientLabel[Direction == "Increase"]),
  DecreasingPairedPatients = collapse_names(PatientLabel[Direction == "Decrease"])
), by = SE]

focus_summary <- merge(summary_cancer, summary_paired, by = "SE", all = TRUE, sort = FALSE)
focus_summary <- merge(
  focus_summary,
  m42_full8[SE %in% FOCUS_SES, .(SE, SpearmanRho, ExactPermutationP)],
  by = "SE", all.x = TRUE, sort = FALSE
)
focus_summary[, SEOrder := match(SE, FOCUS_SES)]
setorder(focus_summary, SEOrder)
write_tsv(focus_summary, file.path(OUT_DIR, "M4_3_selected_SE_direction_summary.tsv"))

# -----------------------------------------------------------------------------
# Figure A: cancer-level effect pattern
# -----------------------------------------------------------------------------
plot_cancer <- copy(focus_cancer)
plot_cancer[, CancerType := factor(CancerType, levels = rev(FULL8_CANCERS))]
plot_cancer[, SE := factor(SE, levels = FOCUS_SES)]
plot_cancer[, EvidenceTier := factor(
  EvidenceTier,
  levels = c("Tier1_inferential", "Tier2_directional", "Tier3_individual_only")
)]

p1 <- ggplot(plot_cancer, aes(x = DeltaCLR_Median, y = CancerType, shape = EvidenceTier)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = DeltaCLR_Median, yend = CancerType), linewidth = 0.55, alpha = 0.55) +
  geom_point(size = 2.8, stroke = 0.8) +
  facet_wrap(~SE, nrow = 1, scales = "free_x") +
  scale_shape_manual(
    values = c("Tier1_inferential" = 16, "Tier2_directional" = 17, "Tier3_individual_only" = 15),
    labels = c("Tier 1: nPT/nHM >= 3", "Tier 2: nPT/nHM >= 2", "Tier 3: individual only")
  ) +
  labs(
    x = expression(Delta * "CLR (HM - PT)"), y = NULL, shape = NULL,
    title = "Cancer-specific remodeling of selected SE dimensions",
    subtitle = "Frozen M2.4 patient-level CLR contrasts; SE8 is a retained-pattern comparator."
  ) +
  theme_classic(base_size = 10.8) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        legend.position = "top", plot.title.position = "plot",
        panel.spacing = grid::unit(1.0, "lines"))

ggsave(file.path(PLOT_DIR, "M4_3_selected_SE_cancer_effects_draft.png"), p1,
       width = 11, height = 5.2, dpi = 320, bg = "white")
ggsave(file.path(PLOT_DIR, "M4_3_selected_SE_cancer_effects_draft.pdf"), p1,
       width = 11, height = 5.2, device = cairo_pdf, bg = "white")

# -----------------------------------------------------------------------------
# Figure B: paired-patient support
# -----------------------------------------------------------------------------
patient_order <- unique(focus_paired[order(CancerType, PatientID), PatientLabel])
plot_paired <- copy(focus_paired)
plot_paired[, PatientLabel := factor(PatientLabel, levels = rev(patient_order))]
plot_paired[, SE := factor(SE, levels = FOCUS_SES)]

p2 <- ggplot(plot_paired, aes(x = DeltaCLR, y = PatientLabel)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = DeltaCLR, yend = PatientLabel), linewidth = 0.45, alpha = 0.5) +
  geom_point(size = 2.4) +
  facet_wrap(~SE, nrow = 1, scales = "free_x") +
  labs(
    x = expression("Paired patient " * Delta * "CLR (HM - PT)"), y = NULL,
    title = "Within-patient support for selected SE remodeling patterns",
    subtitle = "Matched PT-HM patients only; descriptive support for the cancer-level pattern."
  ) +
  theme_classic(base_size = 10.2) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        plot.title.position = "plot", panel.spacing = grid::unit(1.0, "lines"))

ggsave(file.path(PLOT_DIR, "M4_3_selected_SE_paired_support_draft.png"), p2,
       width = 11, height = 6.2, dpi = 320, bg = "white")
ggsave(file.path(PLOT_DIR, "M4_3_selected_SE_paired_support_draft.pdf"), p2,
       width = 11, height = 6.2, device = cairo_pdf, bg = "white")

# -----------------------------------------------------------------------------
# Report
# -----------------------------------------------------------------------------
report_lines <- c(
  "M4.3 — RECURRENT VERSUS ORIGIN-CONDITIONED SE REMODELING",
  "Project: Pan-cancer spatial ecotype rewiring during metastatic progression",
  "",
  "BIOLOGICAL QUESTION",
  "For SE dimensions prioritized by M4.2, is PT-to-HM remodeling directionally recurrent across cancer origins, or do different origins show opposing changes?",
  "",
  "SCOPE",
  "Primary analysis: Full-8.",
  paste0("Focused SEs: ", paste(FOCUS_SES, collapse = ", "), "."),
  "SE2, SE6 and SE7 represent distinct forms of reorganization identified in M4.2; SE8 is a retained-pattern comparator.",
  "",
  "BOUNDARIES",
  "All PT-HM cancer-level contrasts are reused from frozen M2.4; no differential test is rerun.",
  "No arbitrary cutoff is used to label an SE as recurrent or origin-conditioned.",
  "Evidence tiers are retained so single-patient cancers remain visible without being treated as equivalent inferential evidence.",
  "",
  "SELECTED-SE SUMMARY",
  paste(capture.output(print(focus_summary[, .(
    SE, SpearmanRho, ExactPermutationP,
    nIncrease, nDecrease, MedianCancerDeltaCLR,
    nPairedPatients, nPairedIncrease, nPairedDecrease, MedianPairedDeltaCLR,
    IncreasingCancers, DecreasingCancers
  )])), collapse = "\n"),
  "",
  "INTERPRETATION",
  "Mixed positive and negative cancer-level DeltaCLR values support origin-conditioned remodeling.",
  "Broad directional agreement may be described as a recurrent tendency only when the effect pattern is clearly concordant; the script assigns no category automatically.",
  "",
  "NEXT STEP",
  "M4.4 should be triggered only for one or a few biologically informative SE contrasts and will inspect official constituent cell states as targeted biological anchoring, not as a new 38-state screen.",
  "",
  "KEY OUTPUTS",
  file.path(OUT_DIR, "M4_3_selected_SE_direction_summary.tsv"),
  file.path(OUT_DIR, "M4_3_selected_SE_cancer_effects.tsv"),
  file.path(OUT_DIR, "M4_3_selected_SE_paired_patient_deltas.tsv"),
  file.path(OUT_DIR, "M4_3_allSE_direction_context.tsv"),
  file.path(PLOT_DIR, "M4_3_selected_SE_cancer_effects_draft.png"),
  file.path(PLOT_DIR, "M4_3_selected_SE_paired_support_draft.png")
)

writeLines(report_lines, file.path(REPORT_DIR, "M4_3_remodeling_pattern_report.txt"), useBytes = TRUE)

cat("M4.3 completed.\n")
cat("Report: ", file.path(REPORT_DIR, "M4_3_remodeling_pattern_report.txt"), "\n", sep = "")
cat("Summary: ", file.path(OUT_DIR, "M4_3_selected_SE_direction_summary.tsv"), "\n", sep = "")
cat("Cancer-level plot: ", file.path(PLOT_DIR, "M4_3_selected_SE_cancer_effects_draft.png"), "\n", sep = "")
cat("Paired plot: ", file.path(PLOT_DIR, "M4_3_selected_SE_paired_support_draft.png"), "\n", sep = "")
