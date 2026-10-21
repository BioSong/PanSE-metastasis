#!/usr/bin/env Rscript
# =============================================================================
# Figure 4C: paired Micro–Macro SE5/SE7 coordinates (v3)
#
# Plot-only revision of Figure 4C using M6.5 frozen patient-level CLR values.
# Lines, directional counts, medians, and frozen Wilcoxon P values are now all
# on the SAME CLR scale. This resolves the previous proportion/logit mismatch.
#
# Input tables (frozen M6.5):
#   M6_5_patient_pair_deltas.tsv
#   M6_5_SE5_SE7_prespecified_tests.tsv
#
# Output:
#   ./SE_metastasis/Figures/Figure 4/Figure 4C/
#
# No figure title; Arial 7 pt; SE5 orange, SE7 purple.
# No new inferential tests and no modification of frozen M6.5 outputs.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

# ----------------------------------------------------------------------------
# 1. Directories and frozen input
# ----------------------------------------------------------------------------
BASE <- "./SE_metastasis"
IN_DIR <- file.path(BASE, "results", "02_MicroMacro", "GSE294385",
                    "M6_5_micro_macro_paired_remodeling", "tables")
OUT_DIR <- file.path(BASE, "Figures", "Figure 4", "Figure 4C")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

PAIR_FILE <- file.path(IN_DIR, "M6_5_patient_pair_deltas.tsv")
TEST_FILE <- file.path(IN_DIR, "M6_5_SE5_SE7_prespecified_tests.tsv")

for (f in c(PAIR_FILE, TEST_FILE)) {
  if (!file.exists(f)) stop("Missing frozen M6.5 input file: ", f)
}

patient_raw <- fread(PAIR_FILE, showProgress = FALSE)
test_raw <- fread(TEST_FILE, showProgress = FALSE)

required_patient <- c(
  "PatientID", "AnalysisLevel", "SE", "MicroCLR", "MacroCLR",
  "DeltaCLR_MacroMinusMicro"
)
required_test <- c(
  "AnalysisLevel", "SE", "nPatients", "MedianDeltaCLR",
  "PositivePatients", "NegativePatients", "WilcoxonP_descriptive"
)

for (obj in c("patient_raw", "test_raw")) {
  z <- get(obj)
  required <- if (obj == "patient_raw") required_patient else required_test
  missing <- setdiff(required, names(z))
  if (length(missing)) {
    stop(obj, " missing: ", paste(missing, collapse = ", "),
         "\nAvailable: ", paste(names(z), collapse = ", "))
  }
}

# ----------------------------------------------------------------------------
# 2. Exact patient-level values and frozen formal results
# ----------------------------------------------------------------------------
pat <- patient_raw[
  AnalysisLevel == "WholeLesion" & SE %in% c("SE5", "SE7"),
  .(
    PatientID = as.character(PatientID),
    SE = as.character(SE),
    MicroCLR = as.numeric(MicroCLR),
    MacroCLR = as.numeric(MacroCLR),
    DeltaCLR = as.numeric(DeltaCLR_MacroMinusMicro)
  )
]

if (nrow(pat) != 20L || anyDuplicated(pat, by = c("PatientID", "SE"))) {
  stop("Patient table must contain one row per patient x SE (10 x 2).")
}
if (any(!is.finite(as.matrix(pat[, .(MicroCLR, MacroCLR, DeltaCLR)])))) {
  stop("Non-finite CLR values in frozen patient table.")
}
if (any(abs(pat$MacroCLR - pat$MicroCLR - pat$DeltaCLR) > 1e-7)) {
  stop("Patient-level MicroCLR, MacroCLR and DeltaCLR disagree.")
}

nbyse <- pat[, .(n = uniqueN(PatientID)), by = SE]
if (nrow(nbyse) != 2L || any(nbyse$n != 10L)) {
  stop("Expected exactly 10 paired patients per SE.")
}
if (!setequal(pat[SE == "SE5", PatientID], pat[SE == "SE7", PatientID])) {
  stop("SE5 and SE7 patient sets differ.")
}

# All paired-line directions are defined on the SAME CLR scale as the test.
pat[, ExpectedDirection := ifelse(SE == "SE5", DeltaCLR > 0, DeltaCLR < 0)]
pat[, DrawGroup := ifelse(ExpectedDirection, SE, "Other")]

frozen <- test_raw[
  AnalysisLevel == "WholeLesion" & SE %in% c("SE5", "SE7"),
  .(
    SE = as.character(SE),
    nPatients = as.integer(nPatients),
    MedianDeltaCLR = as.numeric(MedianDeltaCLR),
    PositivePatients = as.integer(PositivePatients),
    NegativePatients = as.integer(NegativePatients),
    P_frozen = as.numeric(WilcoxonP_descriptive)
  )
]

if (nrow(frozen) != 2L || anyDuplicated(frozen$SE)) {
  stop("Expected one frozen WholeLesion row per SE in prespecified tests.")
}
if (any(!is.finite(frozen$P_frozen)) || any(frozen$nPatients != 10L)) {
  stop("Frozen formal test P values or sample counts are invalid.")
}

observed <- pat[, .(
  n = .N,
  positive = sum(DeltaCLR > 0),
  negative = sum(DeltaCLR < 0),
  median_delta = median(DeltaCLR),
  ymin = min(c(MicroCLR, MacroCLR)),
  ymax = max(c(MicroCLR, MacroCLR))
), by = SE]

ann <- merge(observed, frozen, by = "SE", sort = FALSE)
if (any(ann$n != ann$nPatients |
        ann$positive != ann$PositivePatients |
        ann$negative != ann$NegativePatients |
        abs(ann$median_delta - ann$MedianDeltaCLR) > 1e-7)) {
  stop("Patient CLR directions/medians do not agree with frozen M6.5 tests.")
}

# Frozen observations: SE5 increases 10/10, SE7 decreases 9/10.
if (ann[SE == "SE5", positive] != 10L ||
    ann[SE == "SE7", negative] != 9L) {
  stop("Unexpected directional count: check the frozen cohort before plotting.")
}

ann[, n_direction := ifelse(SE == "SE5", positive, negative)]
ann[, Label := sprintf("%d/%d  |  P = %.5f", n_direction, n, P_frozen)]

# Add headroom for statistics WITHOUT forcing p labels onto data points.
ann[, range_y := pmax(ymax - ymin, 0.2)]
ann[, label_y := ymax + 0.16 * range_y]

# ----------------------------------------------------------------------------
# 3. Plotting data and descriptive medians
# ----------------------------------------------------------------------------
long <- melt(
  pat,
  id.vars = c("PatientID", "SE", "DeltaCLR", "ExpectedDirection", "DrawGroup"),
  measure.vars = c("MicroCLR", "MacroCLR"),
  variable.name = "State", value.name = "CLR"
)
long[, State := factor(ifelse(State == "MicroCLR", "Micro", "Macro"),
                       levels = c("Micro", "Macro"))]
long[, SE := factor(SE, levels = c("SE5", "SE7"))]
long[, DrawGroup := factor(DrawGroup, levels = c("SE5", "SE7", "Other"))]
ann[, SE := factor(SE, levels = c("SE5", "SE7"))]

# Graphic summaries only; no tests are computed here.
medians <- long[, .(MedianCLR = median(CLR)), by = .(SE, State)]

SE_COLORS <- c(SE5 = "#E3A42A", SE7 = "#8E67C7", Other = "#B9B9B9")
SE_FILLS <- c(SE5 = "#E3A42A", SE7 = "#8E67C7", Other = "white")

# ----------------------------------------------------------------------------
# 4. Main plot
# ----------------------------------------------------------------------------
p <- ggplot(long, aes(x = State, y = CLR, group = PatientID)) +
  geom_line(aes(colour = DrawGroup), linewidth = 0.38, alpha = 0.85) +
  geom_point(aes(fill = DrawGroup), shape = 21, size = 1.75,
             colour = "#4B4B4B", stroke = 0.30) +
  geom_point(data = medians,
             aes(x = State, y = MedianCLR),
             inherit.aes = FALSE, shape = 95, size = 5.1,
             colour = "black") +
  geom_text(data = ann,
            aes(x = 1.5, y = label_y, label = Label),
            inherit.aes = FALSE,
            family = "Arial", size = 6.5 / 2.845276,
            colour = "#292929", hjust = 0.5, vjust = 0) +
  facet_wrap(~ SE, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = SE_COLORS, drop = FALSE, guide = "none") +
  scale_fill_manual(values = SE_FILLS, drop = FALSE, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.08))) +
  labs(x = NULL, y = "SE composition (CLR)") +
  theme_classic(base_family = "Arial", base_size = 7) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 7, face = "bold", colour = "black"),
    axis.text.x = element_text(size = 7, colour = "black"),
    axis.text.y = element_text(size = 7, colour = "black"),
    axis.title.y = element_text(size = 7, colour = "black"),
    axis.line = element_line(linewidth = 0.33),
    axis.ticks = element_line(linewidth = 0.27),
    axis.ticks.length = unit(1.2, "mm"),
    panel.spacing = unit(4.5, "mm"),
    plot.margin = margin(1.5, 1.7, 1.5, 1.5, unit = "mm")
  )

# ----------------------------------------------------------------------------
# 5. Output (new v3 filenames; v2 is retained)
# ----------------------------------------------------------------------------
PDF_FILE <- file.path(OUT_DIR, "Fig4C_Micro_Macro_SE5_SE7_paired_v3.pdf")
PNG_FILE <- file.path(OUT_DIR, "Fig4C_Micro_Macro_SE5_SE7_paired_v3.png")

ggsave(PDF_FILE, p, width = 68, height = 43, units = "mm", device = cairo_pdf)
ggsave(PNG_FILE, p, width = 68, height = 43, units = "mm", dpi = 600, bg = "white")

fwrite(long, file.path(OUT_DIR, "Fig4C_patient_paired_plotdata_v3.tsv"), sep = "\t")
fwrite(ann, file.path(OUT_DIR, "Fig4C_frozen_test_annotations_v3.tsv"), sep = "\t")

cat("\nFigure 4C v3 completed.\n")
cat("Patient CLR and frozen paired Wilcoxon tests are on the same scale.\n")
print(ann[, .(SE, n, n_direction, median_delta, P_frozen)])
cat("Output directory: ", OUT_DIR, "\n", sep = "")
