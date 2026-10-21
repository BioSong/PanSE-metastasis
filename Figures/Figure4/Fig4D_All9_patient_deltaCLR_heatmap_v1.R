#!/usr/bin/env Rscript
# =============================================================================
# Fig4D_All9_patient_deltaCLR_heatmap_v1.R
# Figure 4D | Micro - Macro All-9 SE reorganization (GSE294385)
#
# Frozen M6.5 results only; no SE recovery or inferential tests are rerun.
# Each patient contributes one equally weighted Micro/Macro contrast.
# Main matrix: patient-level DeltaCLR = MacroCLR - MicroCLR.
# Right marginal column: the frozen median DeltaCLR across patients.
#
# Important biological boundary: All-9 is contextual structure, not a
# new SE-screening or prioritization exercise.
#
# Output path: ./SE_metastasis/Figures/Figure 4/Figure 4D/
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
  library(grid)
})

# -----------------------------------------------------------------------------
# 0. Paths (same M6.5 folder as Figure 4C)
# -----------------------------------------------------------------------------
BASE <- "./SE_metastasis"
M65 <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_5_micro_macro_paired_remodeling", "tables"
)
PATIENT_FILE <- file.path(M65, "M6_5_patient_pair_deltas.tsv")
SUMMARY_FILE <- file.path(M65, "M6_5_All9_background_summary.tsv")
OUT_DIR <- file.path(BASE, "Figures", "Figure 4", "Figure 4D")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

for (f in c(PATIENT_FILE, SUMMARY_FILE)) {
  if (!file.exists(f)) stop("Missing frozen M6.5 input: ", f)
}

# -----------------------------------------------------------------------------
# 1. Read exact frozen fields, without schema inference
# -----------------------------------------------------------------------------
patient <- fread(PATIENT_FILE, showProgress = FALSE)
summary <- fread(SUMMARY_FILE, showProgress = FALSE)

need_p <- c("PatientID", "AnalysisLevel", "SE", "DeltaCLR_MacroMinusMicro")
need_s <- c("AnalysisLevel", "SE", "MedianDeltaCLR", "nPatients")
if (length(setdiff(need_p, names(patient))) > 0L) {
  stop("Patient table missing: ", paste(setdiff(need_p, names(patient)), collapse = ", "))
}
if (length(setdiff(need_s, names(summary))) > 0L) {
  stop("Summary table missing: ", paste(setdiff(need_s, names(summary)), collapse = ", "))
}

SE_LEVELS <- paste0("SE", 1:9)
patient <- patient[
  AnalysisLevel == "WholeLesion" & SE %in% SE_LEVELS,
  .(
    PatientID = as.character(PatientID),
    SE = as.character(SE),
    DeltaCLR = as.numeric(DeltaCLR_MacroMinusMicro)
  )
]
summary <- summary[
  AnalysisLevel == "WholeLesion" & SE %in% SE_LEVELS,
  .(
    SE = as.character(SE),
    MedianDeltaCLR = as.numeric(MedianDeltaCLR),
    nPatients = as.integer(nPatients)
  )
]

# Exact accounting: 10 paired patients, 9 SE coordinates per patient.
if (any(!is.finite(patient$DeltaCLR))) {
  stop("Nonfinite DeltaCLR in patient-level frozen results.")
}
if (uniqueN(patient$PatientID) != 10L || nrow(patient) != 90L) {
  stop("Expected 10 patients x 9 SEs (90 rows); found ",
       uniqueN(patient$PatientID), " patients / ", nrow(patient), " rows.")
}
if (anyDuplicated(patient, by = c("PatientID", "SE")) > 0L) {
  stop("Duplicate patient-SE rows in M6.5 table.")
}
if (nrow(summary) != 9L || anyDuplicated(summary$SE) > 0L ||
    !setequal(summary$SE, SE_LEVELS)) {
  stop("Frozen All-9 summary must have exactly one row for each SE1-SE9.")
}
if (!all(summary$nPatients == 10L)) {
  stop("Expected nPatients=10 in each frozen WholeLesion summary row.")
}

# Verify that plot's marginal column agrees with the FROZEN summary.
check <- patient[, .(PlotMedian = median(DeltaCLR)), by = SE]
check <- merge(check, summary, by = "SE", all = TRUE)
if (any(!is.finite(check$MedianDeltaCLR)) ||
    any(abs(check$PlotMedian - check$MedianDeltaCLR) > 1e-7)) {
  stop("Patient data and frozen M6.5 medians disagree; inspect inputs.")
}

# -----------------------------------------------------------------------------
# 2. Plot coordinates
# -----------------------------------------------------------------------------
# Ascending numeric patient order, avoiding lexicographic P1,P10,P11,P2.
patient_ids <- unique(patient$PatientID)
patient_ids <- patient_ids[order(suppressWarnings(as.numeric(patient_ids)), patient_ids)]
if (anyNA(suppressWarnings(as.numeric(patient_ids)))) {
  stop("Expected numeric patient IDs for the Figure 4D axis.")
}

patient[, x := match(PatientID, patient_ids)]
# SE1 at top, SE9 at bottom.
patient[, y := match(SE, rev(SE_LEVELS))]

# A separated marginal median strip is kept within the SAME data panel.
N <- length(patient_ids)
summary[, x := N + 1.47]
summary[, y := match(SE, rev(SE_LEVELS))]
summary[, NumericLabel := sprintf("%+.2f", MedianDeltaCLR)]

# Clip extreme values symmetrically in the color scale, but not in the TSVs.
all_values <- c(patient$DeltaCLR, summary$MedianDeltaCLR)
fill_limit <- as.numeric(quantile(abs(all_values), 0.98, na.rm = TRUE))
if (!is.finite(fill_limit) || fill_limit <= 0) {
  fill_limit <- max(abs(all_values), na.rm = TRUE)
}
if (!is.finite(fill_limit) || fill_limit <= 0) fill_limit <- 1

# -----------------------------------------------------------------------------
# 3. Figure. No per-panel title, no redundant statistical caption.
# -----------------------------------------------------------------------------
# Small narrow colored strokes only identify the prespecified SE5/SE7 rows.
# All heatmap tile colors encode SIGNED CLR (red +, blue -).
se_highlights <- data.table(
  SE = c("SE5", "SE7"),
  y = match(c("SE5", "SE7"), rev(SE_LEVELS)),
  col = c("#E3A42A", "#8E67C7")
)

p <- ggplot() +
  geom_tile(
    data = patient,
    aes(x = x, y = y, fill = DeltaCLR),
    width = 0.92, height = 0.86,
    colour = "white", linewidth = 0.22
  ) +
  annotate(
    "segment", x = N + 0.70, xend = N + 0.70,
    y = 0.55, yend = 9.45,
    linewidth = 0.35, colour = "grey65"
  ) +
  geom_tile(
    data = summary,
    aes(x = x, y = y, fill = MedianDeltaCLR),
    width = 0.67, height = 0.86,
    colour = "white", linewidth = 0.22
  ) +
  geom_text(
    data = summary,
    aes(x = x + 0.46, y = y, label = NumericLabel),
    inherit.aes = FALSE,
    hjust = 0,
    family = "Arial", size = 6.1 / 2.845276,
    colour = "grey20"
  ) +
  geom_segment(
    data = se_highlights,
    aes(x = 0.45, xend = 0.45, y = y - 0.40, yend = y + 0.40,
        colour = SE),
    inherit.aes = FALSE,
    linewidth = 1.25,
    lineend = "butt"
  ) +
  scale_colour_manual(
    values = c(SE5 = "#E3A42A", SE7 = "#8E67C7"),
    guide = "none"
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "#FAFAFA",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-fill_limit, fill_limit),
    oob = squish,
    name = expression(Delta*"CLR (Macro - Micro)"),
    guide = guide_colourbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(28, "mm"),
      barheight = unit(2.3, "mm"),
      ticks = TRUE
    )
  ) +
  scale_x_continuous(
    breaks = c(seq_len(N), N + 1.47),
    labels = c(paste0("P", patient_ids), "Median"),
    limits = c(0.20, N + 2.35),
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(
    breaks = seq_along(SE_LEVELS),
    labels = rev(SE_LEVELS),
    limits = c(0.45, 9.55),
    expand = expansion(mult = 0)
  ) +
  labs(x = NULL, y = NULL) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_family = "Arial", base_size = 7) +
  theme(
    plot.title = element_blank(),
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 6.5, colour = "black", margin = margin(t = 2)),
    axis.text.y = element_text(size = 7, colour = "black", margin = margin(r = 2)),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 6.5),
    legend.text = element_text(size = 6.0),
    legend.box.spacing = unit(0.3, "mm"),
    plot.margin = margin(t = 1.8, r = 1.8, b = 1.0, l = 1.6, unit = "mm")
  )

# -----------------------------------------------------------------------------
# 4. Export at publication working size
# -----------------------------------------------------------------------------
PDF_FILE <- file.path(OUT_DIR, "Fig4D_All9_patient_deltaCLR_heatmap_v1.pdf")
PNG_FILE <- file.path(OUT_DIR, "Fig4D_All9_patient_deltaCLR_heatmap_v1.png")

ggsave(PDF_FILE, plot = p, width = 104, height = 58,
       units = "mm", device = cairo_pdf, bg = "white")
ggsave(PNG_FILE, plot = p, width = 104, height = 58,
       units = "mm", dpi = 600, bg = "white")

fwrite(
  patient[, .(PatientID, SE, DeltaCLR)],
  file.path(OUT_DIR, "Fig4D_patient_deltaCLR_plotdata_v1.tsv"), sep = "\t"
)
fwrite(
  summary[, .(SE, nPatients, MedianDeltaCLR)],
  file.path(OUT_DIR, "Fig4D_median_deltaCLR_plotdata_v1.tsv"), sep = "\t"
)

cat("\n[Figure 4D] Complete.\n")
cat("Whole-lesion, 10 patients x 9 SEs; Macro - Micro DeltaCLR.\n")
cat("Signed color range +/-", format(fill_limit, digits = 3), "\n")
cat("Results: ", OUT_DIR, "\n", sep = "")
