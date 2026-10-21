#!/usr/bin/env Rscript
# =============================================================================
# Fig5F_PDAC_SE5_boundary_profiles_v1.R
# Figure 5F | PDAC SE5 spatial profile across the tumour-host boundary
#
# Frozen source: M7_3B_report.txt, section [SITE SPATIAL PROFILES - MAIN].
# We plot its PATIENT-LEVEL site medians and quartiles verbatim, NOT spot means,
# NOT CLR, and NOT a reanalysis. This avoids guessing the unprovided RDS/TSV
# schema and reproduces the frozen M7.3B results exactly.
#
# Ordered spatial bins: Core -> Inter -> Edge | Juxta -> D3-4 -> D5-6 -> D>=7.
# Dotted separator marks the tumour-bed/non-tumour boundary. Spacing between
# bins is ordinal rather than a measured physical distance.
#
# Output: SE_metastasis/Figures/Figure 5/Figure 5F/
# No plot title/panel letter; Arial; print-ready PDF + 600 dpi PNG.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

# --- 0. Paths / settings -------------------------------------------------------
BASE <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
RESULTS <- file.path(BASE, "results", "03_MultiOrgan", "PDAC_Nature2025")
OUT_DIR <- file.path(BASE, "Figures", "Figure 5", "Figure 5F")
OUT_PREFIX <- "Fig5F_PDAC_SE5_boundary_profiles_v1"

# Specify a full path here only if the report is stored outside RESULTS.
REPORT_OVERRIDE <- NULL

FONT_FAMILY <- "Arial"
WIDTH_MM <- 101
HEIGHT_MM <- 59
DPI <- 600

# Same site colors as Figure 5A-5D.
SITE_LEVELS <- c("Primary", "LiM", "LuM", "PerM")
SITE_COLORS <- c(
  Primary = "#7A7A7A",
  LiM     = "#4E79A7",
  LuM     = "#5BA89A",
  PerM    = "#D06E71"
)
REGIONS <- c("Tumour Core", "Tumour Inter", "Tumour Edge", "Juxta",
             "Distal 3-4", "Distal 5-6", "Distal >=7")
REGION_LABELS <- c("Core", "Inter", "Edge", "Juxta", "D3–4", "D5–6", "D≥7")

# --- 1. Read and parse the FROZEN site-level profile ---------------------------
if (is.null(REPORT_OVERRIDE)) {
  candidates <- list.files(
    RESULTS,
    pattern = "^M7_3B_report[.]txt$",
    full.names = TRUE,
    recursive = TRUE
  )
  candidates <- candidates[file.exists(candidates)]
  if (length(candidates) != 1L) {
    stop(
      "Expected one M7_3B_report.txt under:\n  ", RESULTS,
      "\nFound ", length(candidates), ".\nCandidates: ",
      paste(candidates, collapse = " | "),
      "\nSet REPORT_OVERRIDE to its actual path if necessary.",
      call. = FALSE
    )
  }
  REPORT_FILE <- candidates[1L]
} else {
  REPORT_FILE <- REPORT_OVERRIDE
}
if (!file.exists(REPORT_FILE)) {
  stop("M7.3B report is missing: ", REPORT_FILE, call. = FALSE)
}
message("[INPUT] ", REPORT_FILE)
lines <- readLines(REPORT_FILE, warn = FALSE, encoding = "UTF-8")
lines <- trimws(lines, which = "right")

start_idx <- which(trimws(lines) == "[SITE SPATIAL PROFILES - MAIN]")
end_idx <- which(trimws(lines) == "[DIRECT SPATIAL CONTRASTS - MAIN]")
if (length(start_idx) != 1L || length(end_idx) != 1L ||
    end_idx <= start_idx + 1L) {
  stop("Frozen M7.3B site-profile block is not intact.", call. = FALSE)
}
block <- lines[seq.int(start_idx + 1L, end_idx - 1L)]

# data.table prints Median and Q1 in the first block, and Q3 below it.
# Parse both by explicit printed row number; NEVER by incidental line position.
row_pattern <- paste0(
  "^\\s*([0-9]+):\\s+Main_AllSpots\\s+",
  "(Primary|LiM|LuM|PerM)\\s+",
  "(Tumour Core|Tumour Inter|Tumour Edge|Juxta|Distal 3-4|Distal 5-6|Distal >=7)",
  "\\s+(SE5|SE7)\\s+([0-9]+)\\s+",
  "([-+]?[0-9]*\\.?[0-9]+)\\s+([-+]?[0-9]*\\.?[0-9]+)\\s*$"
)
row_matches <- regmatches(block, regexec(row_pattern, block, perl = TRUE))
row_matched <- row_matches[lengths(row_matches) == 8L]
if (length(row_matched) != 56L) {
  stop("Expected 56 frozen site/SE/region median-Q1 rows, found ",
       length(row_matched), ". Please inspect M7_3B_report.txt.", call. = FALSE)
}
values <- as.data.table(do.call(rbind, lapply(row_matched, function(z) z[-1L])))
setnames(values, c("RowID", "Site", "SpatialRegion", "SE", "NPatients",
                   "Median", "Q1"))
values[, `:=`(
  RowID = as.integer(RowID),
  NPatients = as.integer(NPatients),
  Median = as.numeric(Median),
  Q1 = as.numeric(Q1)
)]

q3_pattern <- "^\\s*([0-9]+):\\s+([-+]?[0-9]*\\.?[0-9]+)\\s*$"
q3_matches <- regmatches(block, regexec(q3_pattern, block, perl = TRUE))
q3_matched <- q3_matches[lengths(q3_matches) == 3L]
if (length(q3_matched) != 56L) {
  stop("Expected 56 frozen Q3 values, found ", length(q3_matched),
       ". Please inspect the Q3 block in M7_3B_report.txt.", call. = FALSE)
}
q3_dt <- as.data.table(do.call(rbind, lapply(q3_matched, function(z) z[-1L])))
setnames(q3_dt, c("RowID", "Q3"))
q3_dt[, `:=`(RowID = as.integer(RowID), Q3 = as.numeric(Q3))]
if (!identical(sort(values$RowID), seq_len(56L)) ||
    !identical(sort(q3_dt$RowID), seq_len(56L))) {
  stop("Printed M7.3B report row indices 1-56 are incomplete or duplicated.",
       call. = FALSE)
}
profile <- merge(values, q3_dt, by = "RowID", all = FALSE, sort = FALSE)

if (nrow(profile) != 56L || anyNA(profile) ||
    any(profile$Q1 > profile$Median + 1e-10) ||
    any(profile$Q3 < profile$Median - 1e-10) ||
    any(profile$NPatients < 1L) ||
    any(profile$Q1 < 0 | profile$Q3 > 1)) {
  stop("Frozen profile data failed median/IQR/range QA.", call. = FALSE)
}
if (anyDuplicated(profile, by = c("Site", "SpatialRegion", "SE"))) {
  stop("Duplicate site/region/SE rows in frozen report.", call. = FALSE)
}

# --- 2. Select SE5 / main cohort ----------------------------------------------
p <- copy(profile[SE == "SE5"])
if (nrow(p) != 28L ||
    !setequal(p$Site, SITE_LEVELS) ||
    !setequal(p$SpatialRegion, REGIONS) ||
    any(p[, .N, by = Site]$N != 7L)) {
  stop("SE5 should include four sites x seven regions, once each.", call. = FALSE)
}

# Hard guard for known frozen median values to catch incorrect report selection.
expected <- data.table(
  Site = c("Primary", "LiM", "LiM", "LiM", "LuM", "PerM", "PerM", "PerM"),
  SpatialRegion = c("Juxta", "Tumour Edge", "Juxta", "Distal >=7",
                    "Tumour Edge", "Tumour Edge", "Juxta", "Distal >=7"),
  ExpectedMedian = c(0.14662599, 0.11735862, 0.10875396, 0.08501121,
                     0.12698565, 0.13057989, 0.14696315, 0.12409438)
)
chk <- merge(expected, p[, .(Site, SpatialRegion, Median)],
             by = c("Site", "SpatialRegion"), all.x = TRUE)
if (nrow(chk) != nrow(expected) || anyNA(chk$Median) ||
    any(abs(chk$Median - chk$ExpectedMedian) > 2e-7)) {
  stop("The supplied report differs from the frozen M7.3B SE5 medians.",
       call. = FALSE)
}

p[, `:=`(
  Site = factor(Site, levels = SITE_LEVELS),
  RegionID = match(SpatialRegion, REGIONS)
)]
setorder(p, Site, RegionID)
message("[QA] 28 frozen patient-level SE5 site-region summaries verified.")

# --- 3. Construct profile curves with patient IQR shading ---------------------
# Alternating backgrounds designate tumour versus non-tumour geometry only.
# Curves link ORDERED region categories, not exact distances in micrometres.
fig <- ggplot(p, aes(x = RegionID, y = Median, group = Site, colour = Site)) +
  annotate("rect", xmin = 0.5, xmax = 3.5, ymin = -Inf, ymax = Inf,
           fill = "#F4F5F6", alpha = 0.72) +
  annotate("rect", xmin = 3.5, xmax = 7.5, ymin = -Inf, ymax = Inf,
           fill = "#FBFBFC", alpha = 1) +
  geom_ribbon(aes(ymin = Q1, ymax = Q3, fill = Site),
              alpha = 0.105, linewidth = 0, colour = NA,
              show.legend = FALSE) +
  geom_vline(xintercept = 3.5, colour = "#9AA1A8",
             linetype = "22", linewidth = 0.37) +
  geom_line(linewidth = 0.76, lineend = "round") +
  geom_point(size = 1.35, stroke = 0) +
  scale_colour_manual(values = SITE_COLORS, breaks = SITE_LEVELS,
                      name = NULL, drop = FALSE) +
  scale_fill_manual(values = SITE_COLORS, breaks = SITE_LEVELS,
                    name = NULL, drop = FALSE) +
  scale_x_continuous(breaks = seq_along(REGIONS), labels = REGION_LABELS,
                     limits = c(0.70, 7.30), expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0.06, 0.10, 0.14, 0.18),
                     labels = function(x) sprintf("%.2f", x),
                     expand = c(0, 0)) +
  coord_cartesian(ylim = c(0.055, 0.185), clip = "off") +
  labs(x = NULL, y = "SE5 abundance") +
  theme_classic(base_family = FONT_FAMILY, base_size = 7) +
  theme(
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    axis.text = element_text(colour = "#2C2C2C", size = 6.4),
    axis.text.x = element_text(size = 6.1, margin = margin(t = 1.8, unit = "mm")),
    axis.title.y = element_text(size = 7.2, colour = "#222222",
                                margin = margin(r = 1.9, unit = "mm")),
    axis.ticks = element_line(linewidth = 0.28, colour = "#444444"),
    axis.ticks.length = unit(1.1, "mm"),
    axis.line = element_line(linewidth = 0.38, colour = "#222222"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.key.width = unit(5.5, "mm"),
    legend.key.height = unit(2.1, "mm"),
    legend.text = element_text(size = 6.6, colour = "#222222"),
    legend.spacing.x = unit(1, "mm"),
    plot.margin = margin(t = 1, r = 2, b = 0.8, l = 1.3, unit = "mm"),
    panel.grid = element_blank()
  ) +
  guides(colour = guide_legend(override.aes = list(linewidth = 0.85,
                                                   shape = 16, size = 1.65),
                               nrow = 1))

# --- 4. Export source data, plot, and QA ---------------------------------------
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
plot_tsv <- file.path(OUT_DIR, paste0(OUT_PREFIX, "_frozen_medians_IQR.tsv"))
fwrite(p[, .(Site, SpatialRegion, RegionID, NPatients, Median, Q1, Q3)],
       plot_tsv, sep = "\t")

png_path <- file.path(OUT_DIR, paste0(OUT_PREFIX, ".png"))
pdf_path <- file.path(OUT_DIR, paste0(OUT_PREFIX, ".pdf"))

ggsave(png_path, fig, width = WIDTH_MM, height = HEIGHT_MM,
       units = "mm", dpi = DPI, bg = "white")

if (capabilities("cairo")) {
  ggsave(pdf_path, fig, width = WIDTH_MM, height = HEIGHT_MM,
         units = "mm", device = grDevices::cairo_pdf, bg = "white")
} else {
  ggsave(pdf_path, fig, width = WIDTH_MM, height = HEIGHT_MM,
         units = "mm", device = grDevices::pdf, bg = "white")
}

qa_path <- file.path(OUT_DIR, paste0(OUT_PREFIX, "_QA.txt"))
writeLines(c(
  paste("Frozen source:", REPORT_FILE),
  "Profile: Main_AllSpots / SE5 / original spot-level DeconvoluteSE abundance",
  "Summary unit: patient; median and IQR were read from frozen M7.3B report",
  "Sites: Primary, LiM, LuM, PerM",
  "Regions: Tumour Core, Tumour Inter, Tumour Edge, Juxta, Distal 3-4, Distal 5-6, Distal >=7",
  "28 of 28 required site x region records validated",
  "No new hypothesis testing, smoothing, or spot-level reanalysis",
  paste("Output PDF:", pdf_path),
  paste("Output PNG:", png_path)
), qa_path)
message("[OUTPUT] ", png_path)
message("[OUTPUT] ", pdf_path)
message("[OUTPUT] ", plot_tsv)
message("[DONE] Figure 5F v1.")
