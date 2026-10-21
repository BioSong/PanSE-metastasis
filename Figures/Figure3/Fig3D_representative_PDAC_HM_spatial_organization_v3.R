#!/usr/bin/env Rscript

# Figure 3A — Representative PDAC liver-metastasis spatial organization
# Version: v3
#
# Final design:
#   - Fixed representative section: IU_PDA_HM10 after candidate review.
#   - Four aligned views: spatial context | host-lesion position | SE5 | SE7.
#   - SE5/SE7 receive more horizontal space than the two reference maps.
#   - Lowest SE signal is grayed for visualization only; analysis values are unchanged.
#
# Output:
#   ./SE_metastasis/Figures/Figure 3/Figure 3A/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

# -----------------------------------------------------------------------------
# 0. Locate project
# -----------------------------------------------------------------------------
REL_BASE <- file.path(
  "results", "01_panCancer_LM", "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362"
)

REL_SE_SPOTS <- file.path(
  REL_BASE,
  "M5_2_3_4_SE_host_lesion_spatial_organization", "tables",
  "GSE272362_HM_principal_axis_SE_spots.tsv.gz"
)

REL_K10_SPOTS <- file.path(
  REL_BASE,
  "M5_2_3_6_1_published_K10_identity_sanity_audit", "tables",
  "GSE272362_published_K10_principal_axis_spots.tsv.gz"
)

REL_CONTEXT_SECTION <- file.path(
  REL_BASE,
  "M5_2_3_6_published_K10_SE_context", "tables",
  "GSE272362_SE5_SE7_by_published_K10_context_section.tsv"
)

PROJECT_CANDIDATES <- unique(c(
  "./SE_metastasis",
  ".",
  "/Users/kai/BaiduSyncdisk/SE_metastasis"
))

project_ok <- vapply(
  PROJECT_CANDIDATES,
  function(x) {
    file.exists(file.path(x, REL_SE_SPOTS)) &&
      file.exists(file.path(x, REL_K10_SPOTS)) &&
      file.exists(file.path(x, REL_CONTEXT_SECTION))
  },
  logical(1)
)

if (!any(project_ok)) {
  stop(
    paste0(
      "Cannot locate frozen GSE272362 M5.2 outputs.\nExpected:\n  ",
      REL_SE_SPOTS, "\n  ", REL_K10_SPOTS, "\n  ", REL_CONTEXT_SECTION
    ),
    call. = FALSE
  )
}

PROJECT_DIR <- PROJECT_CANDIDATES[which(project_ok)[1]]
SE_SPOT_FILE <- file.path(PROJECT_DIR, REL_SE_SPOTS)
K10_SPOT_FILE <- file.path(PROJECT_DIR, REL_K10_SPOTS)
CONTEXT_SECTION_FILE <- file.path(PROJECT_DIR, REL_CONTEXT_SECTION)

OUT_DIR <- file.path(PROJECT_DIR, "Figures", "Figure 3", "Figure 3A")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Settings
# -----------------------------------------------------------------------------
FONT_FAMILY <- "Arial"
REP_IMAGE <- "IU_PDA_HM10"
MIN_CONTEXT_SPOTS <- 20L
VIS_Q <- 0.30

OUT_WIDTH_MM <- 154
OUT_HEIGHT_MM <- 44

FOCUS_CC <- c("CC6", "CC8", "CC7")

CONTEXT_COLORS <- c(
  Other = "#D9D9D9",
  CC6 = "#2166AC",
  CC8 = "#FDB863",
  CC7 = "#B2182B"
)

SE5_LOW <- "#FFF4DC"
SE5_HIGH <- "#E3A52B"
SE7_LOW <- "#F3ECF7"
SE7_HIGH <- "#7A4EAB"
LOW_SIGNAL_GREY <- "#E1E1E1"

# -----------------------------------------------------------------------------
# 2. Read frozen inputs
# -----------------------------------------------------------------------------
se_spots <- fread(SE_SPOT_FILE, showProgress = FALSE)
k10_spots <- fread(K10_SPOT_FILE, showProgress = FALSE)
context_section <- fread(CONTEXT_SECTION_FILE, showProgress = FALSE)

required_se_cols <- c(
  "Barcode", "ImageName", "PatientID", "X", "Y",
  "SectionScaledPosition", "SEonly_SE5", "SEonly_SE7"
)
required_k10_cols <- c(
  "Barcode", "ImageName", "PatientID", "PublishedK10CC"
)
required_context_cols <- c(
  "ImageName", "PatientID", "PublishedK10CC", "SE", "nSpots", "WeightedSE"
)

missing_se <- setdiff(required_se_cols, names(se_spots))
missing_k10 <- setdiff(required_k10_cols, names(k10_spots))
missing_context <- setdiff(required_context_cols, names(context_section))

if (length(missing_se)) {
  stop("SE spot table missing: ", paste(missing_se, collapse = ", "), call. = FALSE)
}
if (length(missing_k10)) {
  stop("K10 spot table missing: ", paste(missing_k10, collapse = ", "), call. = FALSE)
}
if (length(missing_context)) {
  stop("Context table missing: ", paste(missing_context, collapse = ", "), call. = FALSE)
}

# -----------------------------------------------------------------------------
# 3. Quantitative audit of HM10 relative to eligible sections
# -----------------------------------------------------------------------------
focus_sec <- context_section[
  SE %in% c("SE5", "SE7") &
    PublishedK10CC %in% FOCUS_CC &
    nSpots >= MIN_CONTEXT_SPOTS
]

focus_wide <- dcast(
  focus_sec,
  ImageName + PatientID ~ SE + PublishedK10CC,
  value.var = "WeightedSE"
)

needed_wide <- c(
  "SE5_CC6", "SE5_CC8", "SE5_CC7",
  "SE7_CC6", "SE7_CC8", "SE7_CC7"
)
for (nm in needed_wide) {
  if (!nm %in% names(focus_wide)) {
    focus_wide[, (nm) := NA_real_]
  }
}

cand <- focus_wide[
  complete.cases(focus_wide[, ..needed_wide])
]

if (!REP_IMAGE %in% cand$ImageName) {
  stop(
    paste0(REP_IMAGE, " is not eligible under the frozen >=20-spot rule."),
    call. = FALSE
  )
}

cand[, SE5_CC8_minus_CC6 := SE5_CC8 - SE5_CC6]
cand[, SE5_CC7_minus_CC8 := SE5_CC7 - SE5_CC8]
cand[, SE7_CC8_minus_CC6 := SE7_CC8 - SE7_CC6]
cand[, SE7_CC7_minus_CC8 := SE7_CC7 - SE7_CC8]

contrast_cols <- c(
  "SE5_CC8_minus_CC6", "SE5_CC7_minus_CC8",
  "SE7_CC8_minus_CC6", "SE7_CC7_minus_CC8"
)

med_profile <- vapply(
  contrast_cols,
  function(nm) median(cand[[nm]], na.rm = TRUE),
  numeric(1)
)

scale_profile <- vapply(
  contrast_cols,
  function(nm) {
    s <- IQR(cand[[nm]], na.rm = TRUE)
    if (!is.finite(s) || s <= 0) s <- sd(cand[[nm]], na.rm = TRUE)
    if (!is.finite(s) || s <= 0) s <- 1
    s
  },
  numeric(1)
)

for (nm in contrast_cols) {
  z_nm <- paste0("Z_", nm)
  cand[, (z_nm) := (get(nm) - med_profile[nm]) / scale_profile[nm]]
}

z_cols <- paste0("Z_", contrast_cols)
cand[, MaxAbsRobustZ := apply(.SD, 1, function(z) max(abs(z), na.rm = TRUE)), .SDcols = z_cols]

selected_audit <- cand[ImageName == REP_IMAGE]
if (nrow(selected_audit) != 1L) {
  stop("Representative section could not be uniquely identified.", call. = FALSE)
}

if (selected_audit$MaxAbsRobustZ > 3.5) {
  warning(
    paste0(
      REP_IMAGE,
      " is relatively distant from the cohort-median contrast profile (max robust |z| > 3.5)."
    )
  )
}

fwrite(
  cand,
  file.path(OUT_DIR, "Fig3A_candidate_section_quantitative_audit_v3.tsv"),
  sep = "\t"
)
fwrite(
  selected_audit,
  file.path(OUT_DIR, "Fig3A_HM10_quantitative_audit_v3.tsv"),
  sep = "\t"
)

# -----------------------------------------------------------------------------
# 4. Merge spot-level K10 context and extract HM10
# -----------------------------------------------------------------------------
k10_min <- unique(
  k10_spots[, .(Barcode, ImageName, PatientID, PublishedK10CC)]
)

map_dt <- merge(
  se_spots,
  k10_min,
  by = c("Barcode", "ImageName", "PatientID"),
  all.x = TRUE
)
map_dt <- map_dt[ImageName == REP_IMAGE]

if (!nrow(map_dt)) {
  stop(paste0("No spot-level records found for ", REP_IMAGE, "."), call. = FALSE)
}
if (uniqueN(map_dt$PatientID) != 1L) {
  stop("Representative section maps to more than one PatientID.", call. = FALSE)
}
REP_PATIENT <- unique(map_dt$PatientID)

map_dt[, ContextDisplay := fifelse(PublishedK10CC %in% FOCUS_CC, PublishedK10CC, "Other")]
map_dt[, ContextDisplay := factor(ContextDisplay, levels = c("Other", "CC6", "CC8", "CC7"))]

# -----------------------------------------------------------------------------
# 5. Context-count QA
# -----------------------------------------------------------------------------
qa_counts <- map_dt[
  PublishedK10CC %in% FOCUS_CC,
  .N,
  by = PublishedK10CC
]
qa_wide <- dcast(qa_counts, . ~ PublishedK10CC, value.var = "N", fill = 0)

for (cc in FOCUS_CC) {
  if (!cc %in% names(qa_wide)) qa_wide[, (cc) := 0L]
}

if (
  qa_wide$CC6 < MIN_CONTEXT_SPOTS ||
  qa_wide$CC8 < MIN_CONTEXT_SPOTS ||
  qa_wide$CC7 < MIN_CONTEXT_SPOTS
) {
  stop(
    paste0(
      "HM10 failed the frozen >=20-spot rule after merge. ",
      "CC6=", qa_wide$CC6, "; CC8=", qa_wide$CC8, "; CC7=", qa_wide$CC7
    ),
    call. = FALSE
  )
}

# -----------------------------------------------------------------------------
# 6. Visualization-only thresholds
# -----------------------------------------------------------------------------
pos_se5 <- map_dt[is.finite(SEonly_SE5) & SEonly_SE5 > 0, SEonly_SE5]
pos_se7 <- map_dt[is.finite(SEonly_SE7) & SEonly_SE7 > 0, SEonly_SE7]

if (!length(pos_se5) || !length(pos_se7)) {
  stop("SE5 or SE7 has no positive values in HM10.", call. = FALSE)
}

SE5_THRESHOLD <- as.numeric(quantile(pos_se5, VIS_Q, na.rm = TRUE, names = FALSE))
SE7_THRESHOLD <- as.numeric(quantile(pos_se7, VIS_Q, na.rm = TRUE, names = FALSE))
SE5_UPPER <- as.numeric(quantile(pos_se5, 0.99, na.rm = TRUE, names = FALSE))
SE7_UPPER <- as.numeric(quantile(pos_se7, 0.99, na.rm = TRUE, names = FALSE))

if (SE5_UPPER <= SE5_THRESHOLD) SE5_UPPER <- max(pos_se5, na.rm = TRUE)
if (SE7_UPPER <= SE7_THRESHOLD) SE7_UPPER <- max(pos_se7, na.rm = TRUE)

map_dt[, SE5_display := fifelse(SEonly_SE5 > SE5_THRESHOLD, SEonly_SE5, NA_real_)]
map_dt[, SE7_display := fifelse(SEonly_SE7 > SE7_THRESHOLD, SEonly_SE7, NA_real_)]

threshold_audit <- data.table(
  SE = c("SE5", "SE7"),
  VisualizationQuantile = VIS_Q,
  DisplayThreshold = c(SE5_THRESHOLD, SE7_THRESHOLD),
  UpperColorLimit_Q99 = c(SE5_UPPER, SE7_UPPER),
  FractionSpotsColored = c(
    mean(is.finite(map_dt$SE5_display)),
    mean(is.finite(map_dt$SE7_display))
  )
)

fwrite(
  threshold_audit,
  file.path(OUT_DIR, "Fig3A_visualization_thresholds_v3.tsv"),
  sep = "\t"
)

fwrite(
  map_dt[, .(
    Barcode, ImageName, PatientID, X, Y, PublishedK10CC, ContextDisplay,
    SectionScaledPosition, SEonly_SE5, SEonly_SE7, SE5_display, SE7_display
  )],
  file.path(OUT_DIR, "Fig3A_HM10_spatial_plotdata_v3.tsv.gz"),
  sep = "\t"
)

# -----------------------------------------------------------------------------
# 7. Shared coordinate limits
# -----------------------------------------------------------------------------
x_range <- range(map_dt$X, finite = TRUE)
y_range <- range(map_dt$Y, finite = TRUE)
x_pad <- 0.018 * diff(x_range)
y_pad <- 0.018 * diff(y_range)

x_lim <- c(x_range[1] - x_pad, x_range[2] + x_pad)
y_lim <- c(y_range[1] - y_pad, y_range[2] + y_pad)

axis_lim <- max(
  abs(
    quantile(
      map_dt$SectionScaledPosition,
      probs = c(0.01, 0.99),
      na.rm = TRUE,
      names = FALSE
    )
  ),
  na.rm = TRUE
)

# -----------------------------------------------------------------------------
# 8. Shared theme
# -----------------------------------------------------------------------------
base_spatial_theme <- theme_void(base_family = FONT_FAMILY, base_size = 6) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(
      family = FONT_FAMILY, size = 6.2, face = "bold", hjust = 0.5,
      margin = margin(b = 1.4)
    ),
    legend.title = element_text(family = FONT_FAMILY, size = 5.0),
    legend.text = element_text(family = FONT_FAMILY, size = 4.8),
    plot.margin = margin(t = 0.5, r = 0.8, b = 0.5, l = 0.8)
  )

# -----------------------------------------------------------------------------
# 9. Spatial context
# -----------------------------------------------------------------------------
p_context <- ggplot(map_dt, aes(x = X, y = Y)) +
  geom_point(aes(color = ContextDisplay), size = 0.43, alpha = 0.95) +
  scale_color_manual(values = CONTEXT_COLORS, drop = FALSE, name = NULL) +
  coord_fixed(xlim = x_lim, ylim = y_lim) +
  labs(title = "Spatial context") +
  guides(
    color = guide_legend(
      nrow = 1,
      byrow = TRUE,
      override.aes = list(size = 2.0, alpha = 1)
    )
  ) +
  base_spatial_theme +
  theme(legend.position = "bottom")

# -----------------------------------------------------------------------------
# 10. Host-lesion position
# -----------------------------------------------------------------------------
p_axis <- ggplot(
  map_dt,
  aes(x = X, y = Y, color = SectionScaledPosition)
) +
  geom_point(size = 0.44, alpha = 0.95) +
  scale_color_gradient2(
    low = "#4575B4",
    mid = "#F7F7F7",
    high = "#D73027",
    midpoint = 0,
    limits = c(-axis_lim, axis_lim),
    oob = scales::squish,
    name = "Host -> lesion"
  ) +
  coord_fixed(xlim = x_lim, ylim = y_lim) +
  labs(title = "Host-lesion position") +
  guides(
    color = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(13, "mm"),
      barheight = grid::unit(1.6, "mm")
    )
  ) +
  base_spatial_theme +
  theme(legend.position = "bottom")

# -----------------------------------------------------------------------------
# 11. SE5 map
# -----------------------------------------------------------------------------
p_se5 <- ggplot(map_dt, aes(x = X, y = Y)) +
  geom_point(color = LOW_SIGNAL_GREY, size = 0.48, alpha = 0.78) +
  geom_point(
    data = map_dt[is.finite(SE5_display)],
    aes(color = SE5_display),
    size = 0.52,
    alpha = 0.98
  ) +
  scale_color_gradient(
    low = SE5_LOW,
    high = SE5_HIGH,
    limits = c(SE5_THRESHOLD, SE5_UPPER),
    oob = scales::squish,
    name = "SE-only\ncomposition"
  ) +
  coord_fixed(xlim = x_lim, ylim = y_lim) +
  labs(title = "SE5") +
  guides(
    color = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(13, "mm"),
      barheight = grid::unit(1.6, "mm")
    )
  ) +
  base_spatial_theme +
  theme(legend.position = "bottom")

# -----------------------------------------------------------------------------
# 12. SE7 map
# -----------------------------------------------------------------------------
p_se7 <- ggplot(map_dt, aes(x = X, y = Y)) +
  geom_point(color = LOW_SIGNAL_GREY, size = 0.48, alpha = 0.78) +
  geom_point(
    data = map_dt[is.finite(SE7_display)],
    aes(color = SE7_display),
    size = 0.52,
    alpha = 0.98
  ) +
  scale_color_gradient(
    low = SE7_LOW,
    high = SE7_HIGH,
    limits = c(SE7_THRESHOLD, SE7_UPPER),
    oob = scales::squish,
    name = "SE-only\ncomposition"
  ) +
  coord_fixed(xlim = x_lim, ylim = y_lim) +
  labs(title = "SE7") +
  guides(
    color = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(13, "mm"),
      barheight = grid::unit(1.6, "mm")
    )
  ) +
  base_spatial_theme +
  theme(legend.position = "bottom")

# -----------------------------------------------------------------------------
# 13. Combine
# -----------------------------------------------------------------------------
combined <- p_context + p_axis + p_se5 + p_se7 +
  plot_layout(
    nrow = 1,
    widths = c(0.80, 0.80, 1.15, 1.15)
  ) +
  plot_annotation(
    tag_levels = list(c("A", "", "", "")),
    theme = theme(
      plot.tag = element_text(
        family = FONT_FAMILY,
        size = 8.5,
        face = "plain"
      ),
      plot.tag.position = c(0.002, 0.995)
    )
  )

# -----------------------------------------------------------------------------
# 14. Export
# -----------------------------------------------------------------------------
PDF_FILE <- file.path(
  OUT_DIR,
  "Fig3A_HM10_spatial_context_SE5_SE7_v3.pdf"
)
PNG_FILE <- file.path(
  OUT_DIR,
  "Fig3A_HM10_spatial_context_SE5_SE7_v3.png"
)

ggsave(
  PDF_FILE,
  combined,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  PNG_FILE,
  combined,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  dpi = 600,
  bg = "white"
)

message("\nFigure 3A v3 completed.")
message("Representative section: ", REP_IMAGE)
message("Patient:                ", REP_PATIENT)
message("SE5 display threshold:  ", signif(SE5_THRESHOLD, 4))
message("SE7 display threshold:  ", signif(SE7_THRESHOLD, 4))
message("PDF:                    ", PDF_FILE)
message("PNG:                    ", PNG_FILE)
