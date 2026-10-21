#!/usr/bin/env Rscript
# =============================================================================
# Fig5E_Pt4_LiM_PerM_spatial_SE5_spots_v4.R
# Figure 5E | patient Pt-4 | Pt-4B (LiM) / Pt-4D (PerM)
#
# The originally planned 2-by-2 Visium SPOT-DOT version for comparison.
# Row 1: frozen M7.3A spatial region labels drawn as individual circular spots.
# Row 2: raw M7.1 DeconvoluteSE SE5 abundance at the identical spot positions.
# IMPORTANT: there is NO interpolation, raster smoothing or re-estimation.
# Pt-4B = LiM; Pt-4D = PerM, same patient, independently sampled sites.
# Shared SE5 color scale across the bottom row; display tails are saturated.
# To compare the dot style with v3, the underlying data and sample identity are
# unchanged.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

# -----------------------------------------------------------------------------
# 0. Frozen paths and appearance
# -----------------------------------------------------------------------------
BASE <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
RESULTS <- file.path(BASE, "results", "03_MultiOrgan", "PDAC_Nature2025")
OUT_DIR <- file.path(BASE, "Figures", "Figure 5", "Figure 5E")
SAMPLES <- c("Pt-4B", "Pt-4D")
SITE_LABEL <- c("Pt-4B" = "LiM", "Pt-4D" = "PerM")
PREFIX <- "Fig5E_Pt4_LiM_PerM_spatial_SE5_spots_v4"

REGION_FILE <- file.path(RESULTS, "M7_3A_tumour_boundary",
                         "M7_3A_all_samples_spot_regions.rds")
SE_FILE <- file.path(RESULTS, "M7_1_SE_recovery",
                     "M7_1_all_human_spot_SE_abundance.tsv.gz")
# Only needed when frozen outputs are stored under different directories.
REGION_FILE_OVERRIDE <- NULL
SE_FILE_OVERRIDE <- NULL

PANEL_WIDTH_MM <- 124
PANEL_HEIGHT_MM <- 118
PREVIEW_FACTOR <- 1.60
DPI <- 600
FONT_FAMILY <- "Arial"

# Dot size is in mm. Modify for more/less apparent spot separation.
REGION_DOT_SIZE <- 0.68
SE5_DOT_SIZE <- 0.68
# No per-spot black outlines (they would overwhelm the figure at 600 dpi).
REGION_DOT_ALPHA <- 0.96
SE5_DOT_ALPHA <- 1.00

# Shared across both sections; raw values are NEVER changed.
SE5_COLOR_QUANTILE_LOW <- 0.05
SE5_COLOR_QUANTILE_HIGH <- 0.95

REGIONS <- c("Tumour Core", "Tumour Inter", "Tumour Edge", "Juxta",
             "Distal 3-4", "Distal 5-6", "Distal >=7")
REGION_COLORS <- c(
  "Tumour Core" = "#BD7075", "Tumour Inter" = "#D6AB91",
  "Tumour Edge" = "#E8BA65", "Juxta" = "#66A995",
  "Distal 3-4" = "#86AEC1", "Distal 5-6" = "#AAAFCC",
  "Distal >=7" = "#D3D7DB"
)
REGION_KEYS <- c("Tumour Core" = "Core", "Tumour Inter" = "Inter",
                 "Tumour Edge" = "Edge", "Juxta" = "Juxta",
                 "Distal 3-4" = "D3–4", "Distal 5-6" = "D5–6",
                 "Distal >=7" = "D≥7")
SE5_COLORS <- c("#FFF7E6", "#EFD5A5", "#DDA152", "#A85B1E")

# -----------------------------------------------------------------------------
# 1. Resolve source files, read and identify spots
# -----------------------------------------------------------------------------
find_exact <- function(path, filename_pattern, label) {
  if (file.exists(path)) return(path)
  hits <- list.files(RESULTS, pattern = filename_pattern,
                     recursive = TRUE, full.names = TRUE)
  hits <- hits[file.exists(hits)]
  if (length(hits) != 1L) {
    stop("Cannot uniquely locate ", label, ". Found ", length(hits),
         " candidates. Expected: ", path,
         "\nCandidates: ", paste(hits, collapse = " | "), call. = FALSE)
  }
  hits[1L]
}
REGION_FILE <- if (is.null(REGION_FILE_OVERRIDE)) {
  find_exact(REGION_FILE, "^M7_3A_all_samples_spot_regions[.]rds$", "M7.3A RDS")
} else REGION_FILE_OVERRIDE
SE_FILE <- if (is.null(SE_FILE_OVERRIDE)) {
  find_exact(SE_FILE,
             "^M7_1_all_human_spot_SE_abundance[.]tsv[.]gz$", "M7.1 TSV")
} else SE_FILE_OVERRIDE
stopifnot(file.exists(REGION_FILE), file.exists(SE_FILE))
message("[INPUT] ", REGION_FILE)
message("[INPUT] ", SE_FILE)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

required <- function(d, columns, label) {
  missing <- setdiff(columns, names(d))
  if (length(missing)) stop(label, " missing: ", paste(missing, collapse = ", "),
                            "\nPresent: ", paste(names(d), collapse = ", "),
                            call. = FALSE)
}
get_column <- function(d, columns, label) {
  z <- columns[columns %in% names(d)]
  if (!length(z)) stop("No ", label, " column in M7.3A: ",
                       paste(names(d), collapse = ", "), call. = FALSE)
  z[1L]
}
is_tissue <- function(x) {
  if (is.logical(x)) return(!is.na(x) & x)
  if (is.numeric(x)) return(!is.na(x) & x == 1)
  tolower(trimws(as.character(x))) %in% c("1", "true", "t", "yes")
}
read_regions <- function(f) {
  obj <- readRDS(f)
  if (is.data.frame(obj)) return(as.data.table(obj))
  if (is.list(obj)) {
    options <- Filter(is.data.frame, obj)
    good <- Filter(function(x) any(c("SpatialRegion", "Region",
                                     "RegionLabel", "TumourBoundaryRegion",
                                     "RegionFinal", "SpatialRegion7") %in% names(x)), options)
    if (length(good) == 1L) return(as.data.table(good[[1L]]))
  }
  stop("Unexpected M7.3A RDS structure. Class: ", paste(class(obj), collapse = "/"),
       "; names: ", paste(names(obj), collapse = ", "), call. = FALSE)
}

se <- fread(SE_FILE, showProgress = FALSE)
reg <- read_regions(REGION_FILE)
required(se, c("SampleLabel", "PlotX", "PlotY", "SE5"), "M7.1")
region_sample <- get_column(reg, c("SampleLabel", "SampleID"), "sample")
region_label <- get_column(reg, c("SpatialRegion", "Region", "RegionLabel",
                                  "TumourBoundaryRegion", "RegionFinal",
                                  "SpatialRegion7"), "region")
se <- se[as.character(SampleLabel) %in% SAMPLES]
reg <- reg[as.character(get(region_sample)) %in% SAMPLES]
if (!setequal(unique(as.character(se$SampleLabel)), SAMPLES) ||
    !setequal(unique(as.character(reg[[region_sample]])), SAMPLES)) {
  stop("Both Pt-4B / Pt-4D must be in the two input tables.", call. = FALSE)
}

if (all(c("CompositeSpotID") %in% names(se)) &&
    all(c("CompositeSpotID") %in% names(reg))) {
  keys <- "CompositeSpotID"
} else if (all(c("GSM", "Barcode") %in% names(se)) &&
           all(c("GSM", "Barcode") %in% names(reg))) {
  keys <- c("GSM", "Barcode")
} else if (all(c("SampleLabel", "Barcode") %in% names(se)) &&
           all(c("Barcode", region_sample) %in% names(reg))) {
  if (region_sample != "SampleLabel") {
    setnames(reg, region_sample, "SampleLabel")
  }
  keys <- c("SampleLabel", "Barcode")
} else {
  stop("No unambiguous matching barcode field across M7.1/M7.3A.",
       call. = FALSE)
}
if (anyDuplicated(se, by = keys) || anyDuplicated(reg, by = keys)) {
  stop("Barcode keys are non-unique in source files.", call. = FALSE)
}
reg_keep <- reg[, c(keys, region_label), with = FALSE]
setnames(reg_keep, region_label, "FrozenRegion")
d <- merge(se, reg_keep, by = keys, all.x = TRUE, sort = FALSE)
if (nrow(d) != nrow(se) || anyNA(d$FrozenRegion)) {
  stop("Unmatched / duplicated source spots in M7.1–M7.3A join.", call. = FALSE)
}
if ("InTissue" %in% names(d)) d <- d[is_tissue(InTissue)]
d[, `:=`(x = as.numeric(PlotX), y = as.numeric(PlotY),
         SE5_value = as.numeric(SE5),
         region = trimws(as.character(FrozenRegion)))]
if (any(!is.finite(d$x) | !is.finite(d$y) | !is.finite(d$SE5_value)) ||
    any(d$SE5_value < 0 | d$SE5_value > 1)) {
  stop("Missing / invalid frozen coordinates or SE5 abundance.", call. = FALSE)
}
if (!all(d$region %in% REGIONS)) {
  stop("Unknown M7.3A region: ", paste(setdiff(unique(d$region), REGIONS),
                                       collapse = ", "), call. = FALSE)
}
if (anyDuplicated(d, by = c("SampleLabel", "x", "y"))) {
  stop("Duplicate XY coordinates within one section.", call. = FALSE)
}

qa <- d[, .(nSpots = .N,
            nTumour = sum(region %in% c("Tumour Core", "Tumour Inter", "Tumour Edge")),
            meanSE5 = mean(SE5_value), medianSE5 = median(SE5_value)), by = SampleLabel]
expected <- data.table(SampleLabel = SAMPLES,
                       nExpected = c(2773L, 3493L),
                       tumourExpected = c(1737L, 2407L))
qa <- merge(qa, expected, by = "SampleLabel", all.x = TRUE, sort = FALSE)
if (any(qa$nSpots != qa$nExpected) || any(qa$nTumour != qa$tumourExpected)) {
  stop("Representative section QA differs from frozen M7.3A screenshots.\n",
       paste(capture.output(print(qa)), collapse = "\n"), call. = FALSE)
}
print(qa)
fwrite(qa, file.path(OUT_DIR, paste0(PREFIX, "_QA.tsv")), sep = "\t")

limits <- as.numeric(quantile(d$SE5_value,
                              probs = c(SE5_COLOR_QUANTILE_LOW,
                                        SE5_COLOR_QUANTILE_HIGH), na.rm = TRUE))
if (!all(is.finite(limits)) || limits[2L] <= limits[1L]) {
  stop("Invalid pooled SE5 display limits.", call. = FALSE)
}
message("[COLOR] Shared original SE5 abundance P10–P90: ",
        sprintf("%.4f to %.4f", limits[1L], limits[2L]))

# -----------------------------------------------------------------------------
# 2. Original dot-map design at the observed spot centres
# -----------------------------------------------------------------------------
# PlotX and PlotY are the established, already oriented M7.1 plot coordinates.
# Do not flip or rescale each panel independently. Each sample has one common
# spatial extent for its upper and lower maps.

xylims <- lapply(SAMPLES, function(id) {
  z <- d[SampleLabel == id]
  x0 <- range(z$x)
  y0 <- range(z$y)
  xpad <- diff(x0) * 0.030
  ypad <- diff(y0) * 0.030
  list(x = x0 + c(-xpad, xpad), y = y0 + c(-ypad, ypad))
})
names(xylims) <- SAMPLES

map_theme <- function() {
  theme_void(base_family = FONT_FAMILY, base_size = 6.5) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      panel.grid = element_blank(),
      plot.title = element_text(size = 7.2, face = "plain", hjust = 0.5,
                                color = "#252525", margin = margin(b = 1.2, unit = "mm")),
      plot.margin = margin(0.8, 0.5, 0.8, 0.5, unit = "mm"),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = element_text(family = FONT_FAMILY, size = 6.2, color = "#222222"),
      legend.text = element_text(family = FONT_FAMILY, size = 6.0, color = "#222222"),
      legend.margin = margin(0, 0, 0, 0),
      legend.spacing = unit(0.6, "mm")
    )
}

make_spot_map <- function(id, mode = c("region", "SE5")) {
  mode <- match.arg(mode)
  dd <- copy(d[SampleLabel == id])
  # Data are 2773 or 3493 single-spot observations, never aggregated.
  base <- ggplot(dd, aes(x = x, y = y))
  if (mode == "region") {
    dd[, region_factor := factor(region, levels = REGIONS)]
    base <- ggplot(dd, aes(x = x, y = y)) +
      geom_point(aes(color = region_factor), size = REGION_DOT_SIZE,
                 alpha = REGION_DOT_ALPHA, shape = 16, stroke = 0) +
      scale_color_manual(
        values = REGION_COLORS,
        limits = REGIONS,
        breaks = REGIONS,
        labels = unname(REGION_KEYS[REGIONS]),
        name = NULL,
        drop = FALSE,
        guide = guide_legend(nrow = 1, byrow = TRUE,
                             override.aes = list(size = 1.8, alpha = 1))
      ) +
      labs(title = paste0(SITE_LABEL[[id]], " · ", id))
  } else {
    base <- base +
      geom_point(aes(color = SE5_value), size = SE5_DOT_SIZE,
                 alpha = SE5_DOT_ALPHA, shape = 16, stroke = 0) +
      scale_color_gradientn(
        colors = SE5_COLORS,
        limits = limits,
        oob = scales::squish,
        breaks = pretty(limits, n = 3),
        labels = scales::label_number(accuracy = 0.01),
        name = "SE5 abundance",
        guide = guide_colorbar(direction = "horizontal",
                               barwidth = unit(34, "mm"),
                               barheight = unit(2.8, "mm"),
                               title.position = "left")
      )
  }
  base +
    coord_fixed(ratio = 1,
                xlim = xylims[[id]]$x,
                ylim = xylims[[id]]$y,
                expand = FALSE, clip = "off") +
    map_theme()
}

region_left <- make_spot_map(SAMPLES[1], "region")
region_right <- make_spot_map(SAMPLES[2], "region")
se5_left <- make_spot_map(SAMPLES[1], "SE5")
se5_right <- make_spot_map(SAMPLES[2], "SE5")

# Legends are collected independently within each row, not across different
# types of color scales. Region and SE5 spot locations are pixel-aligned.
regions_top <- (region_left + region_right +
                plot_layout(widths = c(1, 1), guides = "collect")) &
  theme(legend.position = "bottom")
abundance_bottom <- (se5_left + se5_right +
                     plot_layout(widths = c(1, 1), guides = "collect")) &
  theme(legend.position = "bottom")

combined <- regions_top / abundance_bottom +
  plot_layout(heights = c(1, 1.0))

# -----------------------------------------------------------------------------
# 3. Save separate, versioned PNG + vector PDF outputs
# -----------------------------------------------------------------------------
for (mode in c("panel", "preview")) {
  factor <- if (mode == "panel") 1 else PREVIEW_FACTOR
  suffix <- if (mode == "panel") "" else "_preview"
  width <- PANEL_WIDTH_MM * factor
  height <- PANEL_HEIGHT_MM * factor
  pdf_file <- file.path(OUT_DIR, paste0(PREFIX, suffix, ".pdf"))
  png_file <- file.path(OUT_DIR, paste0(PREFIX, suffix, ".png"))
  ggsave(pdf_file, combined, device = grDevices::cairo_pdf,
         width = width, height = height, units = "mm", bg = "white")
  ggsave(png_file, combined, width = width, height = height, units = "mm",
         dpi = if (mode == "panel") DPI else 300,
         bg = "white")
  message("[OUTPUT] ", pdf_file)
  message("[OUTPUT] ", png_file)
}
message("[DONE] Individual Visium spot-dot version; original SE5, no smoothing.")
