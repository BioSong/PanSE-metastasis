###############################################################################
# Fig5D_PDAC_same_vs_cross_site_v1.R
# Figure 5D | PDAC multi-site SE composition
# Matched same-organ different-locus versus cross-organ Aitchison distance
#
# Data provenance: frozen M7.2 Main_AllSpots results, patient as the unit.
# Cross-organ values = CrossOrganMeanAitchison (NOT the median).
# Excludes Pt-5 (same-site repeat only; no cross-organ comparison).
# No new statistical tests, distances, or biological definitions.
#
# Input:
#   results/03_MultiOrgan/PDAC_Nature2025/M7_2_cross_site_SE_remodeling/
#     M7_2_same_vs_cross_organ_heterogeneity.tsv
#     M7_2_same_vs_cross_organ_test.tsv
#
# Output:
#   Figures/Figure 5/Figure 5D/
#     Fig5D_PDAC_same_vs_cross_site_v1.pdf
#     Fig5D_PDAC_same_vs_cross_site_v1.png
#     Fig5D_patient_plotdata_v1.tsv
#     Fig5D_QA_v1.txt
###############################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

# --- 0. File paths and appearance ---------------------------------------------
PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"

RESULT_DIR <- file.path(PROJECT_ROOT, "results", "03_MultiOrgan",
                        "PDAC_Nature2025", "M7_2_cross_site_SE_remodeling")
DATA_FILE <- file.path(RESULT_DIR, "M7_2_same_vs_cross_organ_heterogeneity.tsv")
TEST_FILE <- file.path(RESULT_DIR, "M7_2_same_vs_cross_organ_test.tsv")

OUT_DIR <- file.path(PROJECT_ROOT, "Figures", "Figure 5", "Figure 5D")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT <- "Arial"
FIG_WIDTH_MM <- 67
FIG_HEIGHT_MM <- 48

COL_CONNECT <- "#AFBAC3"
COL_SAME_OUTLINE <- "#687785"
COL_CROSS <- "#4E79A7"   # consistent with the PDAC multi-site palette
COL_CROSS_OUTLINE <- "#375571"
COL_TEXT <- "#282828"

for (f in c(DATA_FILE, TEST_FILE)) {
  if (!file.exists(f)) {
    stop("Required frozen M7.2 input file missing:\n", f, call. = FALSE)
  }
}

# --- 1. Read frozen results ----------------------------------------------------
raw <- fread(DATA_FILE, sep = "\t", na.strings = c("NA", "", "NaN"))
test_raw <- fread(TEST_FILE, sep = "\t", na.strings = c("NA", "", "NaN"))

required_data <- c("AnalysisSet", "PatientID", "DuplicateSite",
                   "SameOrganAitchison", "nCrossOrganSectionPairs",
                   "CrossOrganMeanAitchison", "CrossMinusSame")
required_test <- c("AnalysisSet", "N", "MedianCrossMinusSame", "P",
                   "PositiveCrossMinusSame", "NegativeCrossMinusSame")

missing_data <- setdiff(required_data, names(raw))
missing_test <- setdiff(required_test, names(test_raw))
if (length(missing_data)) {
  stop("Input data missing columns: ", paste(missing_data, collapse = ", "), call. = FALSE)
}
if (length(missing_test)) {
  stop("Input test table missing columns: ", paste(missing_test, collapse = ", "), call. = FALSE)
}

# Exact values, no aggressive regex substitution.
main <- copy(raw[trimws(AnalysisSet) == "Main_AllSpots"])
tst  <- copy(test_raw[trimws(AnalysisSet) == "Main_AllSpots"])
if (nrow(tst) != 1L) {
  stop("Expected exactly one Main_AllSpots row in M7.2 test table.", call. = FALSE)
}

if (nrow(main) != 6L || uniqueN(main$PatientID) != 6L) {
  stop("Expected six distinct-patient same-organ repeated-site records in main analysis; found ",
       nrow(main), " rows and ", uniqueN(main$PatientID), " patients.", call. = FALSE)
}

# Pt-5 has no cross-organ comparator; retain its exclusion in QA only.
no_cross <- main[is.na(CrossOrganMeanAitchison) |
                   is.na(nCrossOrganSectionPairs) | nCrossOrganSectionPairs == 0L]
if (nrow(no_cross) != 1L || no_cross$PatientID != "Pt-5") {
  stop("Expected only Pt-5 to lack cross-organ pairing. Found: ",
       paste(no_cross$PatientID, collapse = ", "), call. = FALSE)
}

plot_dt <- main[!(PatientID %in% no_cross$PatientID)]
if (anyDuplicated(plot_dt$PatientID)) {
  stop("PatientID is duplicated in the matched data.", call. = FALSE)
}
num_cols <- c("SameOrganAitchison", "CrossOrganMeanAitchison", "CrossMinusSame")
for (nm in num_cols) {
  if (!is.numeric(plot_dt[[nm]]) || any(!is.finite(plot_dt[[nm]]))) {
    stop("Non-finite/non-numeric matched values in: ", nm, call. = FALSE)
  }
}

# M7.2 defined CrossMinusSame using the mean of section-pair distances.
max_d_err <- max(abs(plot_dt$CrossOrganMeanAitchison -
                     plot_dt$SameOrganAitchison - plot_dt$CrossMinusSame))
if (max_d_err > 1e-8) {
  stop("CrossMinusSame does not match mean cross-organ minus same-organ values.",
       call. = FALSE)
}

plot_dt[, PatientNum := as.integer(sub("^Pt-", "", PatientID))]
if (anyNA(plot_dt$PatientNum)) stop("Unexpected patient identifiers.", call. = FALSE)
setorder(plot_dt, PatientNum)

# Cross-check the exact frozen test outputs.
N <- nrow(plot_dt)
median_delta <- median(plot_dt$CrossMinusSame)
pos_n <- sum(plot_dt$CrossMinusSame > 0)
neg_n <- sum(plot_dt$CrossMinusSame < 0)
if (N != 5L || tst$N != N ||
    abs(median_delta - tst$MedianCrossMinusSame) > 1e-8 ||
    pos_n != tst$PositiveCrossMinusSame ||
    neg_n != tst$NegativeCrossMinusSame) {
  stop("Main-result summary does not match the frozen M7.2 test table.", call. = FALSE)
}
# Known-value guard against inadvertent use of the sensitivity cohort.
if (abs(median_delta - 0.231978492031456) > 1e-7 || pos_n != 5L ||
    abs(tst$P - 0.059058) > 1e-5) {
  stop("M7.2 Main_AllSpots result is inconsistent with the frozen report.",
       call. = FALSE)
}

message("[QA] paired patients: ", N,
        " | median cross-minus-same: ", round(median_delta, 6),
        " | positive: ", pos_n, "/", N,
        " | frozen P: ", signif(tst$P, 4))

# --- 2. Export exact plot values ----------------------------------------------
export <- plot_dt[, .(PatientID, DuplicateSite,
                      SameOrganAitchison, CrossOrganMeanAitchison,
                      CrossMinusSame, nCrossOrganSectionPairs)]
fwrite(export, file.path(OUT_DIR, "Fig5D_patient_plotdata_v1.tsv"), sep = "\t")

qa_lines <- c(
  "Figure 5D | Main_AllSpots frozen analysis",
  paste("Source:", DATA_FILE),
  paste("Statistical check:", TEST_FILE),
  paste("Same-organ-only patient excluded:", paste(no_cross$PatientID, collapse = ", ")),
  paste("Patients included:", paste(plot_dt$PatientID, collapse = ", ")),
  paste("N:", N),
  paste("All positive cross-minus-same:", pos_n, "/", N),
  sprintf("Median CrossMinusSame: %.9f", median_delta),
  sprintf("P in frozen test table: %.9f", tst$P),
  "Cross-organ comparator is CrossOrganMeanAitchison, not CrossOrganMedianAitchison.",
  "No statistics were re-tested or recomputed beyond QA summaries."
)
writeLines(qa_lines, file.path(OUT_DIR, "Fig5D_QA_v1.txt"))

# --- 3. Horizontal paired dumbbell plot ---------------------------------------
# The two distance estimates per patient are connected on their shared row.
patient_order <- plot_dt$PatientID
plot_dt[, PatientPlot := factor(PatientID, levels = rev(patient_order))]

points_long <- rbindlist(list(
  plot_dt[, .(PatientPlot, Type = "Same-site", Distance = SameOrganAitchison)],
  plot_dt[, .(PatientPlot, Type = "Cross-site mean", Distance = CrossOrganMeanAitchison)]
))
points_long[, Type := factor(Type, levels = c("Same-site", "Cross-site mean"))]

p <- ggplot() +
  geom_segment(
    data = plot_dt,
    aes(x = SameOrganAitchison, xend = CrossOrganMeanAitchison,
        y = PatientPlot, yend = PatientPlot),
    colour = COL_CONNECT, linewidth = 0.72, lineend = "round"
  ) +
  geom_point(
    data = points_long,
    aes(x = Distance, y = PatientPlot, fill = Type),
    shape = 21, size = 2.7, stroke = 0.65, colour = COL_CROSS_OUTLINE
  ) +
  scale_fill_manual(
    values = c("Same-site" = "white", "Cross-site mean" = COL_CROSS),
    breaks = c("Same-site", "Cross-site mean"),
    name = NULL
  ) +
  scale_x_continuous(
    limits = c(0, 0.90),
    breaks = c(0, 0.2, 0.4, 0.6, 0.8),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_discrete(expand = expansion(add = 0.50)) +
  labs(x = "Aitchison distance", y = NULL) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE,
                             override.aes = list(shape = 21, size = 2.7,
                                                 colour = COL_CROSS_OUTLINE))) +
  theme_classic(base_size = 7, base_family = FONT) +
  theme(
    axis.text.x = element_text(size = 6.5, colour = COL_TEXT),
    axis.text.y = element_text(size = 7.0, colour = COL_TEXT),
    axis.title.x = element_text(size = 7.0, colour = COL_TEXT,
                                margin = margin(t = 5, unit = "pt")),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.x = element_line(linewidth = 0.35, colour = COL_TEXT),
    axis.ticks.x = element_line(linewidth = 0.30, colour = COL_TEXT),
    legend.position = "bottom",
    legend.justification = "center",
    legend.text = element_text(size = 6.5, colour = COL_TEXT),
    legend.key.width = unit(3.5, "mm"),
    legend.key.height = unit(3.2, "mm"),
    legend.spacing.x = unit(1.5, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    plot.margin = margin(2, 3, 1, 2, unit = "mm")
  )

# --- 4. Save -------------------------------------------------------------------
pdf_path <- file.path(OUT_DIR, "Fig5D_PDAC_same_vs_cross_site_v1.pdf")
png_path <- file.path(OUT_DIR, "Fig5D_PDAC_same_vs_cross_site_v1.png")

pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

ggsave(filename = pdf_path, plot = p,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm",
       device = pdf_device, bg = "white")
ggsave(filename = png_path, plot = p,
       width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM, units = "mm",
       dpi = 600, bg = "white")

message("[DONE] ", pdf_path)
message("[DONE] ", png_path)
message("[DONE] ", file.path(OUT_DIR, "Fig5D_patient_plotdata_v1.tsv"))
