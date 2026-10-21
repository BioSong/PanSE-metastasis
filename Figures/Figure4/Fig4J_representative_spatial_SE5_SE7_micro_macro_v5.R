#!/usr/bin/env Rscript
# =============================================================================
# Fig4J_representative_spatial_SE5_SE7_micro_macro_v6.R
# Figure 4J — one paired CRC liver-metastasis section, 2 x 2 spatial layout
#
#                       Spatial context       Micro / Macro regions
#                       SE5                   SE7
#
# The two top maps show different groupings of the same frozen Layer3 labels:
#   Spatial context: Other | Tumor | Stroma
#   Lesion scale:    Other | Micro | Macro
# Bottom maps show official M6.4 SE-only fraction, NOT abundance-inferred cell
# counts, patient-level CLR, or the M6.8B biological MP context scores.
#
# M-ST-09 / patient 4 was selected from 5/12 locally auditable paired sections.
# Frozen M6.5 WholeLesion delta-CLR verifies SE5 increases and SE7 decreases.
# No new statistical tests, smoothing, deconvolution, or feature selection.
# The sample remains FIXED; changing the values/colors is not permitted.
#
# Files and output: uses existing project directory and NEW versioned names.
# No other scripts or results are modified/overwritten.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(scales)
})

# -----------------------------------------------------------------------------
# 0. Fixed paths, composition colors and export sizes
# -----------------------------------------------------------------------------
BASE <- "./SE_metastasis"
SAMPLE_ID <- "M-ST-09"
EXPECTED_PATIENT <- "4"

META_DIR <- file.path(BASE, "data", "standardized", "02_MicroMacro",
                      "GSE294385_CRC_MicroMacro_Visium", "metadata")
RES_DIR <- file.path(BASE, "results", "02_MicroMacro", "GSE294385")
M64_OBJ <- file.path(RES_DIR, "M6_4_SE_recovery_landscape", "objects")
M65_TBL <- file.path(RES_DIR, "M6_5_micro_macro_paired_remodeling", "tables")
OUT_DIR <- file.path(BASE, "Figures", "Figure 4", "Figure 4J")

F_HIER <- file.path(META_DIR, "M6_2_sample_hierarchy.tsv")
F_SPOT <- file.path(META_DIR, "M6_1_spot_metadata_after_qc.tsv.gz")
F_XY   <- file.path(META_DIR, "M6_3_spatial_coordinates.tsv.gz")
F_SE   <- file.path(M64_OBJ, paste0(SAMPLE_ID, "_SE_deconvolution.rds"))
F_DLT  <- file.path(M65_TBL, "M6_5_section_pair_deltas.tsv")

# Size for Figure 4 assembly; an enlarged inspection copy is also generated.
WIDTH_MM <- 74
HEIGHT_MM <- 64
PREVIEW_WIDTH_MM <- 148
PREVIEW_HEIGHT_MM <- 128

# Spot symbols use dimensions in millimeters, so remain deliberately small.
SPOT_SIZE <- 0.32
MICRO_LOCATOR_SIZE <- 0.48
OTHER_ALPHA <- 0.48
COLOR_CAP_QUANTILE <- 0.99 # single fixed scale per SE across entire section

# Consistent with Figure 3 and Figure 4 palette.
SE5_ACCENT <- "#DA9D24"
SE7_ACCENT <- "#9269BF"
SE5_PALETTE <- c("#FFF8EA", "#F3D796", "#DB9C23")
SE7_PALETTE <- c("#FAF6FC", "#C9ACE2", "#865AB4")

# These colors annotate pathology, not SE identity.
CONTEXT_COLORS <- c(Other = "#DADADA", Tumor = "#BA6269", Stroma = "#5592B5")
REGION_COLORS  <- c(Other = "#DADADA", Micro = "#3D79B2", Macro = "#C76665")

MICRO_LABELS <- c("Liver micrometastasis tumor",
                  "Liver micrometastasis stroma")
MACRO_LABELS <- c("Liver macrometastasis tumor",
                  "Liver macrometastasis stroma")

for (ff in c(F_HIER, F_SPOT, F_XY, F_SE, F_DLT)) {
  if (!file.exists(ff)) stop("Required file not found: ", ff)
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

check_cols <- function(dt, cols, label) {
  missing <- setdiff(cols, names(dt))
  if (length(missing)) {
    stop(label, " is missing columns: ", paste(missing, collapse = ", "))
  }
}

# -----------------------------------------------------------------------------
# 1. Verify selected section and frozen WholeLesion M6.5 directions
# -----------------------------------------------------------------------------
hier <- fread(F_HIER, showProgress = FALSE)
check_cols(hier, c("SampleID", "PatientID", "Organ", "SectionMicroMacroClass"),
           "M6.2 hierarchy")
hier[, `:=`(SampleID = as.character(SampleID),
             PatientID = as.character(PatientID))]
h <- hier[SampleID == SAMPLE_ID]
if (nrow(h) != 1L || h$PatientID != EXPECTED_PATIENT ||
    h$Organ != "Liver" || h$SectionMicroMacroClass != "Micro+Macro") {
  stop("M-ST-09 must correspond to P4, liver, Micro+Macro in M6.2")
}

sec <- fread(F_DLT, showProgress = FALSE)
check_cols(sec,
           c("SampleID", "PatientID", "AnalysisLevel", "SE",
             "DeltaCLR_MacroMinusMicro"), "M6.5 section deltas")
sec[, `:=`(SampleID = as.character(SampleID),
            PatientID = as.character(PatientID))]
formal <- sec[
  SampleID == SAMPLE_ID & PatientID == EXPECTED_PATIENT &
    AnalysisLevel == "WholeLesion" & SE %in% c("SE5", "SE7"),
  .(SE, DeltaCLR = as.numeric(DeltaCLR_MacroMinusMicro))
]
if (nrow(formal) != 2L || anyDuplicated(formal$SE) ||
    any(!is.finite(formal$DeltaCLR)) ||
    formal[SE == "SE5", DeltaCLR] <= 0 ||
    formal[SE == "SE7", DeltaCLR] >= 0) {
  stop("M6.5 WholeLesion SE5(+)/SE7(-) directional QA failed")
}

# -----------------------------------------------------------------------------
# 2. Read official M6.4 spot-level SE-only proportions
# -----------------------------------------------------------------------------
obj <- readRDS(F_SE)
required_obj <- c("SampleID", "PatientID", "Organ",
                  "SectionMicroMacroClass", "SEonly", "official",
                  "inferred_ncells")
if (!is.list(obj) || !all(required_obj %in% names(obj))) {
  stop("Unexpected M6.4 object structure: ", paste(names(obj), collapse = ", "))
}
if (as.character(obj$SampleID) != SAMPLE_ID ||
    as.character(obj$PatientID) != EXPECTED_PATIENT ||
    as.character(obj$SectionMicroMacroClass) != "Micro+Macro") {
  stop("M6.4 object identity does not match M6.2 hierarchy")
}
se <- obj$SEonly
if (!is.matrix(se) || !is.numeric(se) ||
    !all(paste0("SE", 1:9) %in% colnames(se)) ||
    is.null(rownames(se)) || anyDuplicated(rownames(se))) {
  stop("SEonly is not a valid numeric spots-by-SE matrix")
}
rs_error <- max(abs(rowSums(se[, paste0("SE", 1:9), drop = FALSE]) - 1))
if (!is.finite(rs_error) || rs_error > 1e-6) {
  stop("M6.4 SEonly sum-to-one QA failed: ", rs_error)
}
spot_se <- data.table(CompositeBarcode = rownames(se),
                      SE5 = as.numeric(se[, "SE5"]),
                      SE7 = as.numeric(se[, "SE7"]))

# -----------------------------------------------------------------------------
# 3. Join spatial coordinate and actual pathology labels by CompositeBarcode
# -----------------------------------------------------------------------------
ann <- fread(F_SPOT, showProgress = FALSE)
xy <- fread(F_XY, showProgress = FALSE)
check_cols(ann, c("CompositeBarcode", "SampleID", "Layer3"), "M6.1 metadata")
check_cols(xy, c("CompositeBarcode", "SampleID",
                 "pxl_col_in_fullres", "pxl_row_in_fullres"), "M6.3 spatial")
ann[, SampleID := as.character(SampleID)]
xy[, SampleID := as.character(SampleID)]
ann <- ann[SampleID == SAMPLE_ID,
           .(CompositeBarcode = as.character(CompositeBarcode),
             Layer3 = as.character(Layer3))]
xy <- xy[SampleID == SAMPLE_ID,
         .(CompositeBarcode = as.character(CompositeBarcode),
           x = as.numeric(pxl_col_in_fullres),
           y = as.numeric(pxl_row_in_fullres))]
if (anyDuplicated(ann$CompositeBarcode) || anyDuplicated(xy$CompositeBarcode)) {
  stop("Duplicate spot barcodes in M6.1/M6.3 metadata")
}
d <- merge(spot_se, ann, by = "CompositeBarcode", all.x = TRUE, sort = FALSE)
d <- merge(d, xy, by = "CompositeBarcode", all.x = TRUE, sort = FALSE)
if (nrow(d) != nrow(spot_se) || anyNA(d$Layer3) ||
    any(!is.finite(d$x)) || any(!is.finite(d$y)) ||
    any(!is.finite(d$SE5)) || any(!is.finite(d$SE7))) {
  stop("Spot-to-pathology/spatial join is incomplete or ambiguous")
}

# Two orthogonal pathology views from exactly the same Layer3 annotation.
d[, Context := fcase(
  Layer3 %in% c(MICRO_LABELS[1], MACRO_LABELS[1]), "Tumor",
  Layer3 %in% c(MICRO_LABELS[2], MACRO_LABELS[2]), "Stroma",
  default = "Other"
)]
d[, Region := fcase(
  Layer3 %in% MICRO_LABELS, "Micro",
  Layer3 %in% MACRO_LABELS, "Macro",
  default = "Other"
)]
d[, Context := factor(Context, levels = names(CONTEXT_COLORS))]
d[, Region := factor(Region, levels = names(REGION_COLORS))]
if (!all(c("Micro", "Macro") %in% as.character(unique(d$Region)))) {
  stop("Both Micro and Macro pathology regions are required")
}

# Exactly the same full-section spatial extent and point locations in all maps.
full_x <- range(d$x)
full_y <- range(d$y)
full_x <- mean(full_x) + (full_x - mean(full_x)) * 1.025
full_y <- mean(full_y) + (full_y - mean(full_y)) * 1.025

lesion <- d[Region %in% c("Micro", "Macro")]
cap5 <- max(0.15, as.numeric(quantile(lesion$SE5, COLOR_CAP_QUANTILE)))
cap7 <- max(0.15, as.numeric(quantile(lesion$SE7, COLOR_CAP_QUANTILE)))
cap5 <- min(1, cap5)
cap7 <- min(1, cap7)

# -----------------------------------------------------------------------------
# 4. Common plot theme
# -----------------------------------------------------------------------------
base_spatial <- function() {
  theme_void(base_family = "Arial", base_size = 7) +
    theme(
      plot.title = element_text(size = 6.8, face = "plain",
                                colour = "#222222", hjust = 0.5,
                                margin = margin(b = 0.7, unit = "mm")),
      plot.margin = margin(0.5, 0.6, 0.4, 0.6, unit = "mm"),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = element_blank(),
      legend.text = element_text(size = 5.2, colour = "#333333"),
      legend.key = element_blank(),
      legend.margin = margin(0, 0, 0, 0, unit = "mm"),
      legend.box.margin = margin(0, 0, 0, 0, unit = "mm"),
      legend.box.spacing = unit(0, "mm"),
      legend.spacing.x = unit(0.65, "mm"),
      legend.spacing.y = unit(0, "mm")
    )
}

add_coordinates <- function(p) {
  p + coord_fixed(xlim = full_x, ylim = rev(full_y),
                  expand = FALSE, clip = "on") +
    base_spatial()
}

# -----------------------------------------------------------------------------
# 5. Upper-left: pathology compartment (tumor / stroma / other)
# -----------------------------------------------------------------------------
context_order <- d[order(Context)]
p_context <- ggplot(context_order, aes(x = x, y = y)) +
  geom_point(aes(colour = Context), size = SPOT_SIZE, stroke = 0) +
  scale_colour_manual(
    values = CONTEXT_COLORS,
    breaks = names(CONTEXT_COLORS),
    drop = FALSE,
    guide = guide_legend(nrow = 1, byrow = TRUE,
                         keywidth = unit(1.5, "mm"),
                         keyheight = unit(1.8, "mm"),
                         override.aes = list(size = 1.4, alpha = 1))
  ) +
  labs(title = "Spatial context")
p_context <- add_coordinates(p_context)

# -----------------------------------------------------------------------------
# 6. Upper-right: Micro vs Macro regions from pathology (not inferred)
# -----------------------------------------------------------------------------
region_order <- d[order(Region)]
p_regions <- ggplot(region_order, aes(x = x, y = y)) +
  geom_point(aes(colour = Region), size = SPOT_SIZE, stroke = 0) +
  # Micro is rare and is painted last with a fine border to aid localization.
  geom_point(data = d[Region == "Micro"],
             aes(x = x, y = y), inherit.aes = FALSE,
             shape = 21, fill = REGION_COLORS[["Micro"]],
             colour = "#31536C", stroke = 0.10,
             size = MICRO_LOCATOR_SIZE) +
  scale_colour_manual(
    values = REGION_COLORS,
    breaks = names(REGION_COLORS),
    drop = FALSE,
    guide = guide_legend(nrow = 1, byrow = TRUE,
                         keywidth = unit(1.5, "mm"),
                         keyheight = unit(1.8, "mm"),
                         override.aes = list(size = 1.4, alpha = 1))
  ) +
  labs(title = "Micro / Macro")
p_regions <- add_coordinates(p_regions)

# -----------------------------------------------------------------------------
# 7. Lower row: quantitative SE5 / SE7, same full-section coordinates
# -----------------------------------------------------------------------------
# Map helper: spot-level SE fraction with fixed full-section coordinates.
make_se_map <- function(se_name, palette, cap) {
  bg <- d[Region == "Other"]
  spots <- d[Region %in% c("Micro", "Macro")]
  p <- ggplot() +
    geom_point(data = bg, aes(x = x, y = y),
               colour = "#DEDEDE", alpha = OTHER_ALPHA,
               size = SPOT_SIZE, stroke = 0) +
    geom_point(data = spots,
               aes(x = x, y = y, colour = .data[[se_name]]),
               size = SPOT_SIZE, stroke = 0) +
    scale_colour_gradientn(
      colours = palette,
      limits = c(0, cap), oob = scales::squish,
      breaks = unique(c(0, round(cap / 2, 2), round(cap, 2))),
      name = NULL,
      guide = guide_colourbar(
        direction = "horizontal", title = NULL,
        barwidth = unit(19, "mm"), barheight = unit(1.7, "mm"),
        ticks = FALSE, frame.colour = NA, label.position = "bottom"
      )
    ) + labs(title = se_name)
  add_coordinates(p)
}
p5 <- make_se_map("SE5", SE5_PALETTE, cap5)
p7 <- make_se_map("SE7", SE7_PALETTE, cap7)

# Assemble 2 × 2 — each plot owns a small legend underneath.
fig <- (p_context | p_regions) / (p5 | p7) +
  plot_layout(heights = c(1, 1))

# -----------------------------------------------------------------------------
# 8. Export: figures, region-level QA and EXACT plotted per-spot data
# -----------------------------------------------------------------------------
filename <- "Fig4J_representative_spatial_SE5_SE7_micro_macro_v6"
pdf_file <- file.path(OUT_DIR, paste0(filename, ".pdf"))
png_file <- file.path(OUT_DIR, paste0(filename, ".png"))

ggsave(pdf_file, fig, width = WIDTH_MM, height = HEIGHT_MM,
       units = "mm", device = cairo_pdf, bg = "white")
ggsave(png_file, fig, width = WIDTH_MM, height = HEIGHT_MM,
       units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUT_DIR, paste0(filename, "_preview.pdf")), fig,
       width = PREVIEW_WIDTH_MM, height = PREVIEW_HEIGHT_MM,
       units = "mm", device = cairo_pdf, bg = "white")

fwrite(d[, .(CompositeBarcode, Layer3, Context, Region, x, y, SE5, SE7)],
       file.path(OUT_DIR, "Fig4J_spot_plotdata_v6.tsv"), sep = "\t")

region_summary <- d[Region %in% c("Micro", "Macro"), .(
  nSpots = .N,
  MeanSE5 = mean(SE5),
  MeanSE7 = mean(SE7),
  MedianSE5 = median(SE5),
  MedianSE7 = median(SE7)
), by = Region]

qa <- data.table(
  SampleID = SAMPLE_ID,
  PatientID = EXPECTED_PATIENT,
  SE5_FrozenDeltaCLR = formal[SE == "SE5", DeltaCLR],
  SE7_FrozenDeltaCLR = formal[SE == "SE7", DeltaCLR],
  nMicro = d[Region == "Micro", .N],
  nMacro = d[Region == "Macro", .N],
  nOther = d[Region == "Other", .N],
  SE5_scale_max = cap5,
  SE7_scale_max = cap7,
  SEonly_row_sum_error = rs_error,
  SpatialExtent = "Full-section, identical across all four spatial panels",
  Interpretation = "Spot-level proportions; no area-normalized abundance inference"
)
fwrite(qa, file.path(OUT_DIR, "Fig4J_selected_section_QA_v6.tsv"), sep = "\t")
fwrite(region_summary,
       file.path(OUT_DIR, "Fig4J_region_mean_spot_fraction_v6.tsv"), sep = "\t")

cat("[Figure 4J v6] ", SAMPLE_ID, " / Patient ", EXPECTED_PATIENT, "\n", sep = "")
print(region_summary)
cat("[QA] M6.5 WholeLesion ΔCLR: SE5=",
    signif(formal[SE == "SE5", DeltaCLR], 4),
    ", SE7=", signif(formal[SE == "SE7", DeltaCLR], 4), "\n", sep = "")
cat("[QA] Spot-level SE-only row-sum max error: ",
    signif(rs_error, 4), "\n", sep = "")
cat("[OUTPUT] ", pdf_file, "\n", sep = "")
