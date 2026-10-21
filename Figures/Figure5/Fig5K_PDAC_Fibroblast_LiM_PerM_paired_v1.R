###############################################################################
# Figure 6B | Fibroblast cross-boundary spatial contrast in matched PDAC sites
# Script v2
#
# Updated per user request:
# 1) replace horizontal end-caps with circular points;
# 2) reduce spacing between LiM and PerM groups;
# 3) keep only paired P-value annotation;
# 4) simplify y-axis label to a single line.
#
# Patient-matched LiM versus PerM Juxta - Edge signature-score differences.
# Source: frozen M7.4B Main_AllSpots patient-site contrasts.
# The P value is taken from the M7.4B original paired-site summary/report;
# this script does not repeat inferential testing or change the analysis set.
#
# Outputs SVG (svglite, editable text), PDF (vector), PNG (600 dpi).
# Directory: SE_metastasis/Figures/Figure 6/Figure 6B/
###############################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(svglite)
})

# ---- Paths -------------------------------------------------------------------
PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
DATA_ROOT <- file.path(PROJECT_ROOT, "results", "03_MultiOrgan", "PDAC_Nature2025",
                       "M7_4B_TME_spatial_anchoring")
INPUT_MATCHED_OVERRIDE <- NULL
INPUT_PATIENT_SITE_OVERRIDE <- NULL
OUTPUT_DIR <- file.path(PROJECT_ROOT, "Figures", "Figure 6", "Figure 6B")
OUTPUT_STEM <- "Fig6B_PDAC_Fibroblast_LiM_PerM_paired"

FROZEN_PAIRED_P <- 0.008045237

FIG_W_MM <- 72
FIG_H_MM <- 67
DPI <- 600
FONT_FAMILY <- "Arial"
INK <- "#252525"
BLUE <- "#4E79A7"
RED  <- "#D06E71"
POSITIVE_PATH <- "#8E9EAB"
NEGATIVE_PATH <- "#B58562"
ZERO_LINE <- "#A6ACB4"

locate_input <- function(basename_exact, override = NULL, optional = FALSE) {
  if (!is.null(override) && nzchar(override)) {
    if (!file.exists(override)) stop("Override not found: ", override, call. = FALSE)
    return(normalizePath(override, mustWork = TRUE))
  }
  if (!dir.exists(DATA_ROOT)) stop("Result folder not found: ", DATA_ROOT, call. = FALSE)
  p <- file.path(DATA_ROOT, basename_exact)
  if (file.exists(p)) return(normalizePath(p, mustWork = TRUE))
  if (isTRUE(optional)) return(NA_character_)
  stop("Input file not found at the frozen path: ", p,
       "\nIf its directory is different, set the INPUT_*_OVERRIDE above.", call. = FALSE)
}

matched_file <- locate_input("M7_4B_matched_cross_site_TME_contrasts.tsv",
                             INPUT_MATCHED_OVERRIDE)
patient_file <- locate_input("M7_4B_patient_site_spatial_contrasts.tsv",
                             INPUT_PATIENT_SITE_OVERRIDE)
summary_file <- locate_input("M7_4B_matched_cross_site_TME_summary.tsv", optional = TRUE)
message("[INPUT] matched comparisons: ", matched_file)
message("[INPUT] patient-site: ", patient_file)
message("[INPUT] frozen summary: ", if (is.na(summary_file)) "not available; report P used" else summary_file)

mat <- fread(matched_file)
site <- fread(patient_file)
required_mat <- c("PatientID", "DeltaA", "DeltaB", "AnalysisSet", "Signature", "Contrast",
                  "SiteA", "SiteB", "Difference_A_minus_B")
required_site <- c("PatientID", "Site", "AnalysisSet", "Signature", "Contrast", "Delta")
if (length(setdiff(required_mat, names(mat))) > 0L) {
  stop("Missing columns in matched data: ",
       paste(setdiff(required_mat, names(mat)), collapse = ", "), call. = FALSE)
}
if (length(setdiff(required_site, names(site))) > 0L) {
  stop("Missing columns in patient-site data: ",
       paste(setdiff(required_site, names(site)), collapse = ", "), call. = FALSE)
}
for (nm in c("PatientID", "AnalysisSet", "Signature", "Contrast", "SiteA", "SiteB")) {
  set(mat, j = nm, value = trimws(as.character(mat[[nm]])))
}
for (nm in c("PatientID", "AnalysisSet", "Signature", "Contrast", "Site")) {
  set(site, j = nm, value = trimws(as.character(site[[nm]])))
}

# ---- Exact frozen comparison -------------------------------------------------
q <- mat[AnalysisSet == "Main_AllSpots" & Signature == "Fibroblast" &
         Contrast == "Juxta_minus_Edge" & SiteA == "LiM" & SiteB == "PerM"]
if (nrow(q) != 10L || anyDuplicated(q$PatientID)) {
  stop("Expected exactly 10 unique paired patients; found ", nrow(q), call. = FALSE)
}
q[, PerM_minus_LiM := DeltaB - DeltaA]
if (any(!is.finite(as.matrix(q[, .(DeltaA, DeltaB, PerM_minus_LiM)])))) {
  stop("Missing/nonfinite values in paired contrast data", call. = FALSE)
}
if (any(abs(q$Difference_A_minus_B + q$PerM_minus_LiM) > 1e-8)) {
  stop("Frozen Difference_A_minus_B is inconsistent with DeltaA and DeltaB", call. = FALSE)
}

raw_site <- site[AnalysisSet == "Main_AllSpots" & Signature == "Fibroblast" &
                 Contrast == "Juxta_minus_Edge" & Site %in% c("LiM", "PerM")]
if (anyDuplicated(raw_site[, .(PatientID, Site)])) {
  stop("Unexpected duplicate patient-site rows in patient-site input", call. = FALSE)
}
checks <- merge(q[, .(PatientID, DeltaA, DeltaB)],
                raw_site[Site == "LiM", .(PatientID, CheckLiM = Delta)],
                by = "PatientID", all.x = TRUE)
checks <- merge(checks, raw_site[Site == "PerM", .(PatientID, CheckPerM = Delta)],
                by = "PatientID", all.x = TRUE)
if (nrow(checks) != 10L || anyNA(checks) ||
    any(abs(checks$DeltaA - checks$CheckLiM) > 1e-8) ||
    any(abs(checks$DeltaB - checks$CheckPerM) > 1e-8)) {
  stop("Patient-site cross-check failed. Do not plot unmatched or different-analysis values.", call. = FALSE)
}

paired_p <- FROZEN_PAIRED_P
if (!is.na(summary_file)) {
  sums <- fread(summary_file)
  summary_req <- c("AnalysisSet", "Signature", "Contrast", "SiteA", "SiteB", "N", "P")
  if (length(setdiff(summary_req, names(sums)))) {
    stop("Original matched summary missing required fields", call. = FALSE)
  }
  sm <- sums[AnalysisSet == "Main_AllSpots" & Signature == "Fibroblast" &
             Contrast == "Juxta_minus_Edge" & SiteA == "LiM" & SiteB == "PerM"]
  if (nrow(sm) != 1L || sm$N[[1L]] != 10L || !is.finite(sm$P[[1L]])) {
    stop("Unexpected matched-summary row for Main_AllSpots/Fibroblast", call. = FALSE)
  }
  paired_p <- sm$P[[1L]]
}

paired_n <- nrow(q)
number_up <- sum(q$PerM_minus_LiM > 0)
med_lim <- median(q$DeltaA)
med_perm <- median(q$DeltaB)
med_diff <- median(q$PerM_minus_LiM)
if (number_up != 9L || abs(med_lim - (-0.0824550846)) > 1e-5 ||
    abs(med_perm - 0.0771228268) > 1e-5 ||
    abs(med_diff - 0.1878839638) > 1e-5) {
  stop("Paired patient values differ from frozen M7.4B evidence", call. = FALSE)
}
message(sprintf("[QA] n = %d, PerM > LiM in %d/%d patients", paired_n, number_up, paired_n))
message(sprintf("[QA] medians paired LiM %.4f / PerM %.4f; median paired shift %.4f; P %.5f",
                med_lim, med_perm, med_diff, paired_p))

# ---- Paired slope plot -------------------------------------------------------
q[, Direction := ifelse(PerM_minus_LiM > 0, "Higher in PerM", "Lower in PerM")]
q[, Direction := factor(Direction, levels = c("Higher in PerM", "Lower in PerM"))]

points_dt <- rbind(
  q[, .(PatientID, Site = "LiM", x = 1.00, Delta = DeltaA, Fill = BLUE)],
  q[, .(PatientID, Site = "PerM", x = 1.52, Delta = DeltaB, Fill = RED)]
)
points_dt[, Site := factor(Site, levels = c("LiM", "PerM"))]

p_text <- sprintf("Paired P = %.4f", paired_p)

p <- ggplot(q) +
  geom_hline(yintercept = 0, linewidth = 0.36, linetype = "dashed", color = ZERO_LINE) +
  geom_segment(aes(x = 1.00, xend = 1.52, y = DeltaA, yend = DeltaB, color = Direction),
               linewidth = 0.72, alpha = 0.82, lineend = "round") +
  geom_point(data = points_dt,
             aes(x = x, y = Delta, fill = Site),
             shape = 21, size = 3.35, stroke = 0.48, color = "#4B4B4B",
             inherit.aes = FALSE) +
  scale_fill_manual(values = c(LiM = BLUE, PerM = RED), guide = "none") +
  scale_color_manual(values = c("Higher in PerM" = POSITIVE_PATH,
                                "Lower in PerM" = NEGATIVE_PATH), guide = "none") +
  scale_x_continuous(breaks = c(1.00, 1.52), labels = c("LiM", "PerM"),
                     limits = c(0.83, 1.69), expand = expansion(mult = 0)) +
  labs(x = NULL, y = "Fibroblast (Juxta − Edge)") +
  annotate("text", x = 1.26, y = -0.585, label = p_text,
           family = FONT_FAMILY, size = 2.55, color = INK) +
  coord_cartesian(ylim = c(-0.70, 0.315), clip = "off") +
  theme_classic(base_family = FONT_FAMILY, base_size = 7) +
  theme(
    panel.grid = element_blank(),
    axis.line.x = element_line(color = INK, linewidth = 0.42),
    axis.line.y = element_line(color = INK, linewidth = 0.42),
    axis.ticks.x = element_blank(),
    axis.ticks.y = element_line(color = INK, linewidth = 0.3),
    axis.text.x = element_text(size = 8, color = INK, face = "bold", margin = margin(t = 4)),
    axis.text.y = element_text(size = 7, color = INK),
    axis.title.y = element_text(size = 7.4, color = INK, margin = margin(r = 6)),
    plot.margin = margin(5, 5, 4, 4, unit = "mm")
  )

# ---- Export ------------------------------------------------------------------
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
pdf_path <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".pdf"))
svg_path <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".svg"))
png_path <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".png"))

save_figure <- function(path, device, ...) {
  ggplot2::ggsave(path, plot = p,
                  width = FIG_W_MM, height = FIG_H_MM, units = "mm",
                  bg = "white", device = device, ...)
}

save_figure(svg_path, svglite::svglite, fix_text_size = FALSE)
if (isTRUE(capabilities("cairo"))) {
  save_figure(pdf_path, grDevices::cairo_pdf)
} else {
  save_figure(pdf_path, grDevices::pdf)
}
save_figure(png_path, "png", dpi = DPI)
message("[OUTPUT] ", svg_path)
message("[OUTPUT] ", pdf_path)
message("[OUTPUT] ", png_path)
message("[DONE] Figure 6B v2")
