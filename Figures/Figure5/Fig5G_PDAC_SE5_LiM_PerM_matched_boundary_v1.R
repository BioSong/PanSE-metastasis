#!/usr/bin/env Rscript
# =============================================================================
# Fig5G_PDAC_SE5_LiM_PerM_matched_boundary_v1.R
# Figure 5G | Matched LiM-vs-PerM SE5 tumour-boundary contrast in PDAC
#
# Left : paired patient x metastatic-site signed heatstrip showing the frozen
#        SE5 (Juxta - Tumour Edge) abundance contrasts.
# Right: patient-level paired change [PerM - LiM], horizontal bars.
#
# The inferential unit is the PATIENT, not a section or spatial spot.
# N = 10 matched patients. Frozen paired Wilcoxon P is read from M7.3B.
# There are no recomputed tests, no new SE deconvolution and no smoothing.
#
# Required pre-existing M7.3B results below PDAC_Nature2025:
#   M7_3B_patient_site_spatial_contrasts.tsv
#   M7_3B_matched_cross_site_spatial_contrasts.tsv
#
# Output: SE_metastasis/Figures/Figure 5/Figure 5G/
# No panel title / letter. Arial, 600-dpi PNG and vector PDF.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(scales)
})

# -----------------------------------------------------------------------------
# 0. Inputs and appearance
# -----------------------------------------------------------------------------
PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results", "03_MultiOrgan",
                          "PDAC_Nature2025")
OUT_DIR <- file.path(PROJECT_ROOT, "Figures", "Figure 5", "Figure 5G")
OUT_PREFIX <- "Fig5G_PDAC_SE5_LiM_PerM_matched_boundary_v1"

# Override only if multiple copies or non-standard file locations exist.
PATIENT_TABLE_OVERRIDE <- NULL
MATCHED_TABLE_OVERRIDE <- NULL

FONT <- "Arial"
FIG_WIDTH_MM <- 105
FIG_HEIGHT_MM <- 77
DPI <- 600

# Diverging heatmap is centered at the biological null (Juxta - Edge = 0).
HEAT_NEG <- "#4E83B1"  # blue: lower in Juxta than tumour edge
HEAT_MID <- "#FAFAFA"
HEAT_POS <- "#C96F73"  # red: higher in Juxta than tumour edge
DIFF_BAR <- "#C57579"  # positive PerM - LiM within-patient difference
DIFF_MEDIAN <- "#272727"
TEXT_COLOR <- "#2A2A2A"

find_unique_input <- function(filename, override = NULL) {
  if (!is.null(override)) {
    if (!file.exists(override)) stop("Input override does not exist: ", override,
                                     call. = FALSE)
    return(normalizePath(override, mustWork = TRUE))
  }
  if (!dir.exists(RESULTS_ROOT)) {
    stop("M7 results directory is missing: ", RESULTS_ROOT, call. = FALSE)
  }
  escaped <- gsub("\\.", "[.]", filename)
  hits <- list.files(RESULTS_ROOT, pattern = paste0("^", escaped, "$"),
                     full.names = TRUE, recursive = TRUE)
  hits <- unique(normalizePath(hits[file.exists(hits)], mustWork = TRUE))
  if (length(hits) != 1L) {
    stop("Expected exactly one instance of ", filename,
         " under ", RESULTS_ROOT, "; found ", length(hits), ".\n",
         if (length(hits)) paste(hits, collapse = "\n") else
           "Please check whether M7.3B results were restored.",
         call. = FALSE)
  }
  hits[[1L]]
}

require_cols <- function(dt, columns, label) {
  missing <- setdiff(columns, names(dt))
  if (length(missing)) {
    stop(label, " missing column(s): ", paste(missing, collapse = ", "),
         call. = FALSE)
  }
}

F_PAT <- find_unique_input("M7_3B_patient_site_spatial_contrasts.tsv",
                           PATIENT_TABLE_OVERRIDE)
F_SUM <- find_unique_input("M7_3B_matched_cross_site_spatial_contrasts.tsv",
                           MATCHED_TABLE_OVERRIDE)
message("[INPUT] Patient data: ", F_PAT)
message("[INPUT] Frozen paired summary: ", F_SUM)

# -----------------------------------------------------------------------------
# 1. Extract frozen SE5 Juxta - Tumour Edge patient contrasts
# -----------------------------------------------------------------------------
raw <- fread(F_PAT, sep = "\t", showProgress = FALSE)
summary_raw <- fread(F_SUM, sep = "\t", showProgress = FALSE)

require_cols(raw, c("AnalysisSet", "MinDetectedGenes", "PatientID", "Site",
                    "SE", "Contrast", "RegionA", "RegionB", "Delta"),
             "Patient contrasts")
require_cols(summary_raw,
             c("AnalysisSet", "SE", "Contrast", "Site1", "Site2",
               "SitePair", "N", "MedianDelta_Site1", "MedianDelta_Site2",
               "Median_Site1_minus_Site2", "P"),
             "Frozen matched summary")

pat <- copy(raw[
  trimws(as.character(AnalysisSet)) == "Main_AllSpots" &
    as.integer(MinDetectedGenes) == 0L &
    trimws(as.character(SE)) == "SE5" &
    trimws(as.character(Contrast)) == "Juxta_minus_Edge" &
    trimws(as.character(Site)) %in% c("LiM", "PerM")
])
if (nrow(pat) < 20L) {
  stop("Insufficient patient-site contrasts for matched Figure 5G.",
       call. = FALSE)
}
if (any(trimws(as.character(pat$RegionA)) != "Juxta") ||
    any(trimws(as.character(pat$RegionB)) != "Tumour Edge") ||
    any(!is.finite(pat$Delta))) {
  stop("Patient data do not represent finite Juxta - Tumour Edge contrasts.",
       call. = FALSE)
}
if (anyDuplicated(pat, by = c("PatientID", "Site"))) {
  stop("Duplicate patient-site contrasts; cannot construct exact pairs.",
       call. = FALSE)
}

li <- pat[Site == "LiM", .(PatientID = as.character(PatientID),
                            LiM = as.numeric(Delta))]
pe <- pat[Site == "PerM", .(PatientID = as.character(PatientID),
                             PerM = as.numeric(Delta))]
paired <- merge(li, pe, by = "PatientID", all = FALSE, sort = FALSE)
paired[, PerM_minus_LiM := PerM - LiM]

s <- copy(summary_raw[
  trimws(as.character(AnalysisSet)) == "Main_AllSpots" &
    trimws(as.character(SE)) == "SE5" &
    trimws(as.character(Contrast)) == "Juxta_minus_Edge" &
    trimws(as.character(SitePair)) == "LiM_vs_PerM" &
    trimws(as.character(Site1)) == "LiM" &
    trimws(as.character(Site2)) == "PerM"
])
if (nrow(s) != 1L) {
  stop("Exactly one frozen Main_AllSpots LiM_vs_PerM SE5 contrast is required.",
       call. = FALSE)
}

# Verify the summary's paired denominator and MEDIAN OF PATIENT DIFFERENCES.
# Note: median(PerM-LiM) differs from median(PerM)-median(LiM).
if (nrow(paired) != 10L || as.integer(s$N) != 10L ||
    any(!is.finite(paired$PerM_minus_LiM)) ||
    any(paired$PerM_minus_LiM <= 0) ||
    abs(median(paired$LiM) - as.numeric(s$MedianDelta_Site1)) > 2e-7 ||
    abs(median(paired$PerM) - as.numeric(s$MedianDelta_Site2)) > 2e-7 ||
    abs(median(paired$LiM - paired$PerM) -
        as.numeric(s$Median_Site1_minus_Site2)) > 2e-7 ||
    abs(as.numeric(s$P) - 0.005921537) > 2e-7) {
  stop("Figure 5G paired patient data disagree with the frozen M7.3B summary.",
       call. = FALSE)
}

# Ascending magnitude: ggplot's y=1 is bottom, hence largest change on top.
setorder(paired, PerM_minus_LiM)
paired[, PlotY := seq_len(.N)]
paired[, PatientLabel := as.character(PatientID)]

message(sprintf("[QA] n=%d paired patients; all=%d have PerM > LiM",
                nrow(paired), sum(paired$PerM_minus_LiM > 0)))
message(sprintf("[QA] Median LiM=%.6f | PerM=%.6f | paired difference=+%.6f | P=%.7f",
                median(paired$LiM), median(paired$PerM),
                median(paired$PerM_minus_LiM), as.numeric(s$P)))

# -----------------------------------------------------------------------------
# 2. Prepare two coordinated views of the SAME ten patient pairs
# -----------------------------------------------------------------------------
heat <- rbindlist(list(
  paired[, .(PatientID, PlotY, Site = "LiM", SpatialDelta = LiM)],
  paired[, .(PatientID, PlotY, Site = "PerM", SpatialDelta = PerM)]
))
heat[, SiteX := match(Site, c("LiM", "PerM"))]

heat_cap <- ceiling(max(abs(heat$SpatialDelta), na.rm = TRUE) * 100) / 100
heat_cap <- max(0.05, heat_cap)
bar_max <- max(0.07, ceiling(max(paired$PerM_minus_LiM) * 100) / 100)
median_diff <- median(paired$PerM_minus_LiM)

# Shared patient row interval across the two component plots.
y_limits <- c(0.45, nrow(paired) + 0.55)

common_theme <- theme_classic(base_family = FONT, base_size = 7) +
  theme(
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    panel.grid = element_blank(),
    axis.line.x = element_line(colour = "#404040", linewidth = 0.28),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.ticks.x = element_line(colour = "#585858", linewidth = 0.25),
    axis.ticks.length = unit(1, "mm"),
    axis.text = element_text(colour = TEXT_COLOR, size = 6.5),
    axis.title.x = element_text(colour = TEXT_COLOR, size = 7.0,
                                margin = margin(t = 1.3, unit = "mm")),
    plot.margin = margin(t = 1.5, r = 2, b = 0.5, l = 1, unit = "mm"),
    legend.title = element_text(size = 6.5, colour = TEXT_COLOR),
    legend.text = element_text(size = 6.2, colour = TEXT_COLOR),
    legend.key.height = unit(2.2, "mm"),
    legend.key.width = unit(14, "mm")
  )

# Left: signed changes in Juxta vs tumour Edge for each site and patient.
plot_heat <- ggplot(heat, aes(x = SiteX, y = PlotY, fill = SpatialDelta)) +
  geom_tile(width = 0.78, height = 0.72, colour = "white", linewidth = 0.2) +
  scale_fill_gradient2(low = HEAT_NEG, mid = HEAT_MID, high = HEAT_POS,
                       midpoint = 0,
                       limits = c(-heat_cap, heat_cap),
                       oob = scales::squish,
                       name = "SE5\nJuxta - Edge",
                       breaks = c(-heat_cap, 0, heat_cap),
                       labels = function(z) sprintf("%+.2f", z),
                       guide = guide_colorbar(title.position = "top",
                                              title.hjust = 0.5,
                                              barwidth = unit(29, "mm"),
                                              barheight = unit(2.5, "mm"))) +
  scale_x_continuous(breaks = c(1, 2), labels = c("LiM", "PerM"),
                     limits = c(0.52, 2.48), expand = c(0, 0),
                     position = "top") +
  scale_y_continuous(breaks = paired$PlotY,
                     labels = paired$PatientLabel,
                     limits = y_limits, expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  common_theme +
  theme(axis.text.y = element_text(size = 6.9),
        axis.text.x.top = element_text(size = 7.1, face = "bold"),
        axis.ticks.x.top = element_blank(),
        axis.line.x.top = element_blank(),
        axis.line.x.bottom = element_blank(),
        legend.position = "bottom",
        plot.margin = margin(t = 1.5, r = 1.0, b = 0.5, l = 1.2,
                             unit = "mm"))

# Right: one bar per PATIENT, paired difference in their two spatial contrasts.
# All bars are positive in the frozen M7.3B results; no invented null model.
plot_bars <- ggplot(paired) +
  geom_rect(aes(xmin = 0, xmax = PerM_minus_LiM,
                ymin = PlotY - 0.30, ymax = PlotY + 0.30),
            fill = DIFF_BAR, colour = NA) +
  geom_vline(xintercept = median_diff, linetype = "22",
             colour = DIFF_MEDIAN, linewidth = 0.40) +
  scale_x_continuous(limits = c(0, bar_max + 0.003),
                     breaks = c(0, 0.02, 0.04, 0.06),
                     labels = function(x) sprintf("%.2f", x),
                     expand = c(0, 0), position = "bottom") +
  scale_y_continuous(limits = y_limits, expand = c(0, 0)) +
  labs(x = "PerM - LiM", y = NULL) +
  common_theme +
  theme(axis.text.y = element_blank(),
        plot.margin = margin(t = 1.5, r = 2.0, b = 0.5, l = 0,
                             unit = "mm"))

annotation <- sprintf(
  "10/10 patients  |  median PerM - LiM +%.4f  |  paired P = %.4f",
  median_diff, as.numeric(s$P)
)
combined <- (plot_heat | plot_bars) +
  plot_layout(widths = c(0.97, 1.13), guides = "collect") +
  plot_annotation(caption = annotation) &
  theme(
    legend.position = "bottom",
    plot.caption = element_text(family = FONT, size = 6.0, colour = TEXT_COLOR,
                                hjust = 0.5, margin = margin(t = 1.8, unit = "mm"))
  )

# -----------------------------------------------------------------------------
# 3. Save print-ready figure and compact QA
# -----------------------------------------------------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

png_file <- file.path(OUT_DIR, paste0(OUT_PREFIX, ".png"))
pdf_file <- file.path(OUT_DIR, paste0(OUT_PREFIX, ".pdf"))
qa_file  <- file.path(OUT_DIR, paste0(OUT_PREFIX, "_QA.tsv"))

fwrite(paired[, .(PatientID, JuxtaMinusEdge_LiM = LiM,
                   JuxtaMinusEdge_PerM = PerM,
                   Paired_PerM_minus_LiM = PerM_minus_LiM)],
       qa_file, sep = "\t")

ggsave(png_file, plot = combined, width = FIG_WIDTH_MM,
       height = FIG_HEIGHT_MM, units = "mm", dpi = DPI, bg = "white")

# cairo_pdf embeds text as vector glyphs where supported.
if (capabilities("cairo")) {
  ggsave(pdf_file, plot = combined, width = FIG_WIDTH_MM,
         height = FIG_HEIGHT_MM, units = "mm", device = grDevices::cairo_pdf,
         bg = "white")
} else {
  ggsave(pdf_file, plot = combined, width = FIG_WIDTH_MM,
         height = FIG_HEIGHT_MM, units = "mm", bg = "white")
}

message("[OUTPUT] ", png_file)
message("[OUTPUT] ", pdf_file)
message("[OUTPUT] ", qa_file)
message("[DONE] Figure 5G v1 completed (frozen M7.3B, 10 matched patients).")
