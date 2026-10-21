#!/usr/bin/env Rscript
# =============================================================================
# Figure 5B | Patient-level Primary-to-metastasis SE Aitchison distance
# Fig5B_PDAC_PrimaryMet_Aitchison_patient_v5.R
#
# Source files (M7.2 frozen analyses):
#   M7_2_primary_to_met_deltas.tsv
#   M7_2_site_summary.tsv
#
# Observational unit: patient × metastatic site (not tissue section/spot).
# Main cohort: AnalysisSet == "Main_AllSpots" ONLY.
# LiM 11 patients; LuM 6; PerM 12; 29 observations total.
# Graphic: centered patient dot plot + overlaid group median and IQR; no title.
# No tests across sites, no recomputation of SE compositions/distances.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

# --- 0. Configuration ---------------------------------------------------------
ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
M7_DIR <- file.path(
  ROOT, "results", "03_MultiOrgan", "PDAC_Nature2025",
  "M7_2_cross_site_SE_remodeling"
)
DELTA_FILE <- file.path(M7_DIR, "M7_2_primary_to_met_deltas.tsv")
SUMMARY_FILE <- file.path(M7_DIR, "M7_2_site_summary.tsv")

# Optional only if your existing frozen files are elsewhere:
DELTA_FILE_OVERRIDE <- NA_character_
SUMMARY_FILE_OVERRIDE <- NA_character_
if (!is.na(DELTA_FILE_OVERRIDE) && nzchar(DELTA_FILE_OVERRIDE)) {
  DELTA_FILE <- DELTA_FILE_OVERRIDE
}
if (!is.na(SUMMARY_FILE_OVERRIDE) && nzchar(SUMMARY_FILE_OVERRIDE)) {
  SUMMARY_FILE <- SUMMARY_FILE_OVERRIDE
}

OUT_DIR <- file.path(ROOT, "Figures", "Figure 5", "Figure 5B")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_BASE <- "Fig5B_PDAC_PrimaryMet_Aitchison_patient_v5"

SITES <- c("LiM", "LuM", "PerM")
SITE_COLS <- c(LiM = "#4E79A7", LuM = "#5BA89A", PerM = "#D06E71")
EXPECTED_N <- c(LiM = 11L, LuM = 6L, PerM = 12L)
FONT <- "Arial"
WIDTH_MM <- 58
HEIGHT_MM <- 53

for (f in c(DELTA_FILE, SUMMARY_FILE)) {
  if (!file.exists(f)) stop("Frozen M7.2 file not found: ", f, call. = FALSE)
}

# --- 1. Read exact confirmed source schemas ----------------------------------
message("[INPUT] patient-site results: ", DELTA_FILE)
raw <- fread(DELTA_FILE, sep = "\t", na.strings = c("", "NA", "NaN"),
             showProgress = FALSE)

required <- c("AnalysisSet", "PatientID", "MetSite", "Aitchison_Primary_to_Met")
missing_cols <- setdiff(required, names(raw))
if (length(missing_cols)) {
  stop("M7.2 patient table missing: ", paste(missing_cols, collapse = ", "),
       call. = FALSE)
}

# IMPORTANT: direct equality on the confirmed values. Do NOT apply the prior
# faulty regex that removed uppercase letters before calling tolower().
raw[, AnalysisSet := trimws(as.character(AnalysisSet))]
raw[, PatientID := trimws(as.character(PatientID))]
raw[, MetSite := trimws(as.character(MetSite))]

message("[QA] AnalysisSet distribution:")
print(raw[, .N, by = AnalysisSet][order(AnalysisSet)])
main <- raw[AnalysisSet == "Main_AllSpots"]
if (nrow(main) != 29L) {
  stop("Expected exactly 29 Main_AllSpots patient-site rows, found ",
       nrow(main), ". No sensitivity analysis rows substituted.",
       call. = FALSE)
}

if (anyNA(main$PatientID) || any(!nzchar(main$PatientID)) ||
    anyNA(main$MetSite) || any(!main$MetSite %in% SITES)) {
  stop("Main_AllSpots contains missing patient IDs or unrecognized MetSite labels: ",
       paste(unique(main$MetSite), collapse = ", "), call. = FALSE)
}

plot_dt <- main[, .(
  PatientID = PatientID,
  Site = MetSite,
  Aitchison = as.numeric(Aitchison_Primary_to_Met)
)]

if (anyNA(plot_dt$Aitchison) || any(!is.finite(plot_dt$Aitchison)) ||
    any(plot_dt$Aitchison < 0)) {
  stop("The main analysis contains invalid Aitchison distances.",
       call. = FALSE)
}

# This frozen table is already patient-level. Reject duplicates instead of
# silently aggregating or treating repeated rows as distinct patients.
if (anyDuplicated(plot_dt, by = c("PatientID", "Site")) != 0L) {
  stop("Duplicate patient-site rows found in Main_AllSpots.", call. = FALSE)
}

observed_n <- plot_dt[, .(N = uniqueN(PatientID)), by = Site]
observed_n <- setNames(observed_n$N, observed_n$Site)
if (!setequal(names(observed_n), SITES) ||
    any(observed_n[SITES] != EXPECTED_N[SITES])) {
  stop("Frozen paired counts mismatch. Observed: ",
       paste(names(observed_n), observed_n, sep = "=", collapse = ", "),
       "; expected LiM=11, LuM=6, PerM=12.", call. = FALSE)
}
message("[QA] Main_AllSpots n by site: ",
        paste(SITES, observed_n[SITES], sep = "=", collapse = "; "))

# --- 2. Summarize and cross-check independent frozen M7.2 summary ------------
summary_dt <- plot_dt[, .(
  N = .N,
  Median = stats::median(Aitchison),
  Q1 = as.numeric(stats::quantile(Aitchison, 0.25, names = FALSE)),
  Q3 = as.numeric(stats::quantile(Aitchison, 0.75, names = FALSE)),
  Minimum = min(Aitchison),
  Maximum = max(Aitchison)
), by = Site]
summary_dt[, SiteIndex := match(Site, SITES)]
setorder(summary_dt, SiteIndex)

message("[INPUT] site summary: ", SUMMARY_FILE)
ref <- fread(SUMMARY_FILE, sep = "\t", na.strings = c("", "NA", "NaN"),
             showProgress = FALSE)
summary_required <- c("AnalysisSet", "MetSite", "Quantity", "N", "Median")
missing_ref_cols <- setdiff(summary_required, names(ref))
if (length(missing_ref_cols)) {
  stop("M7.2 summary missing: ", paste(missing_ref_cols, collapse = ", "),
       call. = FALSE)
}
ref[, AnalysisSet := trimws(as.character(AnalysisSet))]
ref[, MetSite := trimws(as.character(MetSite))]
ref[, Quantity := trimws(as.character(Quantity))]

ref_main <- ref[
  AnalysisSet == "Main_AllSpots" &
  Quantity == "Aitchison_Primary_to_Met" &
  MetSite %in% SITES,
  .(Site = MetSite, RefN = as.integer(N), RefMedian = as.numeric(Median))
]
if (nrow(ref_main) != 3L || anyDuplicated(ref_main$Site)) {
  stop("Could not uniquely identify 3 main-cohort Aitchison rows in M7_2_site_summary.tsv.",
       call. = FALSE)
}
qa <- merge(summary_dt, ref_main, by = "Site", all = TRUE, sort = FALSE)
if (nrow(qa) != 3L || anyNA(qa$RefN) || anyNA(qa$RefMedian) ||
    any(qa$N != qa$RefN) || any(abs(qa$Median - qa$RefMedian) > 1e-9)) {
  print(qa)
  stop("Calculated patient-level summaries do not match the frozen M7.2 summary.",
       call. = FALSE)
}
message("[QA] Exact agreement with M7_2_site_summary.tsv:")
print(qa[, .(Site, N, Median, Q1, Q3)])

# --- 3. Export QA and plot data ----------------------------------------------
fwrite(plot_dt,
       file.path(OUT_DIR, "Fig5B_patient_plotdata_v5.tsv"), sep = "\t")
fwrite(qa[order(match(Site, SITES))],
       file.path(OUT_DIR, "Fig5B_summary_QA_v5.tsv"), sep = "\t")

# --- 4. Plot -----------------------------------------------------------------
# Unified layout: individual patients, IQR and median share the same site center.
# Horizontal offsets are visualization-only and do not alter distances.
plot_dt[, SiteIndex := match(Site, SITES)]
setorder(plot_dt, SiteIndex, PatientID)
set.seed(20261014)
plot_dt[, x_point := SiteIndex + runif(.N, -0.17, 0.17), by = Site]
summary_dt[, `:=`(
  x_iqr = SiteIndex,
  x_med_left = SiteIndex - 0.13,
  x_med_right = SiteIndex + 0.13
)]

p <- ggplot() +
  # IQR line is CENTERED on the patient distribution, not offset to one side.
  geom_segment(
    data = summary_dt,
    aes(x = x_iqr, xend = x_iqr, y = Q1, yend = Q3),
    linewidth = 1.60, colour = "#C7CDD2", lineend = "butt"
  ) +
  # Individual matched patient-site observations.
  geom_point(
    data = plot_dt,
    aes(x = x_point, y = Aitchison, fill = Site),
    shape = 21, size = 1.85, stroke = 0.31,
    colour = "#434A50", alpha = 0.92
  ) +
  # Median deliberately above the points for a clean black reference mark.
  geom_segment(
    data = summary_dt,
    aes(x = x_med_left, xend = x_med_right,
        y = Median, yend = Median),
    linewidth = 0.75, colour = "#232323", lineend = "butt"
  ) +
  scale_fill_manual(values = SITE_COLS, breaks = SITES, guide = "none") +
  scale_x_continuous(
    breaks = 1:3,
    labels = paste0(SITES, "\nn=", EXPECTED_N[SITES]),
    limits = c(0.56, 3.44),
    expand = expansion(mult = 0)
  ) +
  scale_y_continuous(
    limits = c(0, NA),
    breaks = scales::breaks_pretty(n = 4),
    expand = expansion(mult = c(0, 0.06))
  ) +
  labs(x = NULL, y = "Primary–metastasis\nAitchison distance") +
  theme_classic(base_family = FONT, base_size = 7) +
  theme(
    plot.title = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 7, colour = "#222222",
                                margin = margin(r = 3)),
    axis.text.x = element_text(size = 7, colour = "#222222",
                               margin = margin(t = 2)),
    axis.text.y = element_text(size = 6.3, colour = "#222222"),
    axis.line = element_line(linewidth = 0.38, colour = "#222222"),
    axis.ticks = element_line(linewidth = 0.30, colour = "#222222"),
    axis.ticks.length = grid::unit(1.15, "mm"),
    panel.grid = element_blank(),
    plot.margin = margin(2.2, 2.5, 2.0, 2.8, unit = "mm")
  )

# --- 5. Save -----------------------------------------------------------------
pdf_file <- file.path(OUT_DIR, paste0(OUT_BASE, ".pdf"))
png_file <- file.path(OUT_DIR, paste0(OUT_BASE, ".png"))
if (isTRUE(capabilities("cairo"))) {
  ggsave(pdf_file, p, width = WIDTH_MM, height = HEIGHT_MM,
         units = "mm", device = cairo_pdf, bg = "white")
} else {
  ggsave(pdf_file, p, width = WIDTH_MM, height = HEIGHT_MM,
         units = "mm", device = "pdf", bg = "white")
}
ggsave(png_file, p, width = WIDTH_MM, height = HEIGHT_MM,
       units = "mm", dpi = 600, bg = "white")
message("[DONE] Figure 5B v5 saved to: ", OUT_DIR)
