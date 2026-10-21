#!/usr/bin/env Rscript
# Figure 6D | Spatial organization of SE5 and SE7 in melanoma Visium
# Replot only frozen C5.1A spot fields and C5.1B spatial statistics.
# Main panel: VISIUM_3 and VISIUM_11 spatial maps + six-section Moran's I.
# No new deconvolution, statistical test or sample filtering is performed.

suppressPackageStartupMessages(library(ggplot2))

# ------------------------------------------------------------
# 1. Confirmed project directory and frozen result tables
# ------------------------------------------------------------
PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
# If the result files have moved, set overrides to absolute paths.
SPOT_FILE_OVERRIDE  <- NULL
MORAN_FILE_OVERRIDE <- NULL
CROSS_FILE_OVERRIDE <- NULL

root <- normalizePath(PROJECT_ROOT, winslash = "/", mustWork = TRUE)
base_dir <- file.path(root, "results", "07_clinical_consequence",
                      "C5_1_SPECIAL_spatial_SE_mapping")
spot_file <- if (is.null(SPOT_FILE_OVERRIDE)) {
  file.path(base_dir, "C5_1A_SPECIAL_Visium_SE_spot_abundances_main5.tsv.gz")
} else SPOT_FILE_OVERRIDE
moran_file <- if (is.null(MORAN_FILE_OVERRIDE)) {
  file.path(base_dir, "C5_1B_spatial_structure",
            "C5_1B_SPECIAL_SE5_SE7_Moran_main5.tsv")
} else MORAN_FILE_OVERRIDE
cross_file <- if (is.null(CROSS_FILE_OVERRIDE)) {
  file.path(base_dir, "C5_1B_spatial_structure",
            "C5_1B_SPECIAL_SE5_SE7_cross_spatial_main5.tsv")
} else CROSS_FILE_OVERRIDE

inputs <- c(spot_file, moran_file, cross_file)
if (!all(file.exists(inputs))) {
  stop("Missing frozen input file(s):\n", paste(inputs[!file.exists(inputs)], collapse = "\n"))
}

output_dir <- file.path(root, "Figures", "Figure 6", "Figure 6D")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

read_tsv_base <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con), add = TRUE)
  utils::read.delim(con, sep = "\t", check.names = FALSE,
                    stringsAsFactors = FALSE, quote = "", comment.char = "")
}
spot <- read_tsv_base(spot_file)
moran <- read_tsv_base(moran_file)
cross <- read_tsv_base(cross_file)

required_spot <- c("barcode", "section_id", "visium_label", "qc_set",
                   "SE5", "SE7", "pxl_row_in_fullres", "pxl_col_in_fullres")
required_moran <- c("section_id", "visium_label", "target_SE", "qc_set",
                    "Moran_I", "P_two_sided", "n_spots")
required_cross <- c("visium_label", "neighbor_CLR_cross_r", "P_two_sided")
for (pair in list(list(spot, required_spot, "C5.1A"),
                  list(moran, required_moran, "C5.1B Moran"),
                  list(cross, required_cross, "C5.1B cross-spatial"))) {
  missing_cols <- setdiff(pair[[2]], names(pair[[1]]))
  if (length(missing_cols)) stop(pair[[3]], " missing columns: ",
                                 paste(missing_cols, collapse = ", "))
}

# The full input is used for common color limits and QC. Only two
# prespecified representative sections are drawn as individual maps.
selected_sections <- c("VISIUM_3", "VISIUM_11")
section_order <- c("VISIUM_1", "VISIUM_3", "VISIUM_9",
                   "VISIUM_10", "VISIUM_11", "VISIUM_12")
if (!setequal(unique(spot$visium_label), section_order)) {
  stop("Spot table does not contain the six expected frozen Visium sections.")
}
if (!identical(sort(unique(moran$visium_label)), sort(section_order))) {
  stop("Moran table does not match the expected six sections.")
}
if (anyDuplicated(paste(spot$section_id, spot$barcode, sep = "__"))) {
  stop("Duplicate section/barcode records detected in spot table.")
}
if (anyDuplicated(paste(moran$visium_label, moran$target_SE, sep = "__"))) {
  stop("Duplicate SE-by-section rows in Moran table.")
}
if (nrow(moran) != 12L || !setequal(unique(moran$target_SE), c("SE5", "SE7"))) {
  stop("Expected exactly 6 sections x SE5/SE7 in Moran table.")
}
if (!all(spot$qc_set == "main5") || !all(moran$qc_set == "main5")) {
  stop("Input QC must be main5, matching the frozen analysis.")
}
for (x in c("SE5", "SE7", "pxl_row_in_fullres", "pxl_col_in_fullres")) {
  spot[[x]] <- suppressWarnings(as.numeric(spot[[x]]))
}
if (any(!is.finite(as.matrix(spot[, c("SE5", "SE7", "pxl_row_in_fullres", "pxl_col_in_fullres")])))) {
  stop("Non-finite SE abundance or spatial coordinates.")
}
if (any(spot$SE5 < 0 | spot$SE7 < 0)) stop("SE abundance must be non-negative.")

# Verify n_spots from Moran inputs against the actual spot table.
spot_count <- table(spot$visium_label)
for (j in seq_len(nrow(moran))) {
  k <- as.character(moran$visium_label[j])
  if (as.integer(spot_count[k]) != as.integer(moran$n_spots[j])) {
    stop("C5.1A/C5.1B spot count mismatch in ", k)
  }
}

# ------------------------------------------------------------
# 2. Build plotting tables (keep raw abundance and raw P)
# ------------------------------------------------------------
# Color ceilings are set at the 99th percentile across ALL SIX sections,
# separately for SE5 and SE7. This is a DISPLAY cap only, not a new readout.
color_cap <- c(
  SE5 = as.numeric(stats::quantile(spot$SE5, probs = 0.99, na.rm = TRUE)),
  SE7 = as.numeric(stats::quantile(spot$SE7, probs = 0.99, na.rm = TRUE))
)
if (any(!is.finite(color_cap) | color_cap <= 0)) stop("Invalid color scaling ceilings.")

subset_spot <- spot[spot$visium_label %in% selected_sections, , drop = FALSE]
map_se <- function(se) {
  data.frame(
    visium_label = subset_spot$visium_label,
    section_id = subset_spot$section_id,
    barcode = subset_spot$barcode,
    SE = se,
    raw_abundance = subset_spot[[se]],
    color_abundance = pmin(subset_spot[[se]], color_cap[[se]]),
    pxl_col_in_fullres = subset_spot$pxl_col_in_fullres,
    pxl_row_in_fullres = subset_spot$pxl_row_in_fullres,
    stringsAsFactors = FALSE
  )
}
map_data <- rbind(map_se("SE5"), map_se("SE7"))
map_data$visium_label <- factor(map_data$visium_label, levels = selected_sections)
map_data$SE <- factor(map_data$SE, levels = c("SE5", "SE7"))

moran_plot <- moran[moran$target_SE %in% c("SE5", "SE7"), , drop = FALSE]
moran_plot$Moran_I <- as.numeric(moran_plot$Moran_I)
moran_plot$P_two_sided <- as.numeric(moran_plot$P_two_sided)
moran_plot$significant_raw_p <- moran_plot$P_two_sided < 0.05
moran_plot$SE <- factor(moran_plot$target_SE, levels = c("SE5", "SE7"))
moran_plot$visium_label <- factor(moran_plot$visium_label, levels = rev(section_order))
# Vertically offset the two points at each section for legibility.
moran_plot$y <- match(as.character(moran_plot$visium_label), rev(section_order)) +
  ifelse(moran_plot$SE == "SE5", 0.14, -0.14)

cross_plot <- cross[, c("visium_label", "neighbor_CLR_cross_r", "P_two_sided")]
if (anyDuplicated(cross_plot$visium_label)) stop("Duplicate cross-spatial section.")
if (!setequal(cross_plot$visium_label, section_order)) stop("Cross-spatial sections differ.")
cross_plot$association <- ifelse(cross_plot$P_two_sided >= 0.05,
                                "No clear local relation",
                                ifelse(cross_plot$neighbor_CLR_cross_r < 0,
                                       "Segregation", "Co-enrichment"))

# Representative choice explicitly exposes distinct spatial relationships.
reps <- cross_plot[cross_plot$visium_label %in% selected_sections, , drop = FALSE]
if (nrow(reps) != 2L ||
    reps$association[match("VISIUM_3", reps$visium_label)] != "Segregation" ||
    reps$association[match("VISIUM_11", reps$visium_label)] != "Co-enrichment") {
  stop("Representative section spatial relationship differs from frozen C5.1B.")
}

# ------------------------------------------------------------
# 3. Write plotdata and QA BEFORE rendering
# ------------------------------------------------------------
stem <- "Fig6D_SE5_SE7_spatial_fields_v1"
utils::write.table(map_data, file.path(output_dir, "Fig6D_plotdata_v1.tsv"),
                   sep = "\t", row.names = FALSE, quote = FALSE)
utils::write.table(moran_plot, file.path(output_dir, "Fig6D_Moran_plotdata_v1.tsv"),
                   sep = "\t", row.names = FALSE, quote = FALSE)
utils::write.table(cross_plot, file.path(output_dir, "Fig6D_spatial_relation_QA_v1.tsv"),
                   sep = "\t", row.names = FALSE, quote = FALSE)

qa <- data.frame(
  check = c("spot_rows_all_sections", "spot_rows_representatives", "unique_spot_keys",
            "Moran_rows", "SE5_significant_sections", "SE7_significant_sections",
            "SE7_VISIUM10_raw_P", "VISIUM3_relation", "VISIUM11_relation",
            "SE5_display_ceiling_p99", "SE7_display_ceiling_p99"),
  observed = c(
    nrow(spot), nrow(subset_spot),
    !anyDuplicated(paste(spot$section_id, spot$barcode)), nrow(moran_plot),
    sum(moran_plot$SE == "SE5" & moran_plot$significant_raw_p),
    sum(moran_plot$SE == "SE7" & moran_plot$significant_raw_p),
    moran_plot$P_two_sided[moran_plot$visium_label == "VISIUM_10" & moran_plot$SE == "SE7"],
    reps$association[match("VISIUM_3", reps$visium_label)],
    reps$association[match("VISIUM_11", reps$visium_label)],
    sprintf("%.5f", color_cap[["SE5"]]),
    sprintf("%.5f", color_cap[["SE7"]])
  ),
  stringsAsFactors = FALSE
)
qa$pass <- c(
  nrow(spot) == 13192L,
  nrow(subset_spot) == 979L + 2765L,
  !anyDuplicated(paste(spot$section_id, spot$barcode)),
  nrow(moran_plot) == 12L,
  sum(moran_plot$SE == "SE5" & moran_plot$significant_raw_p) == 6L,
  sum(moran_plot$SE == "SE7" & moran_plot$significant_raw_p) == 5L,
  moran_plot$P_two_sided[moran_plot$visium_label == "VISIUM_10" & moran_plot$SE == "SE7"] > 0.05,
  reps$association[match("VISIUM_3", reps$visium_label)] == "Segregation",
  reps$association[match("VISIUM_11", reps$visium_label)] == "Co-enrichment",
  is.finite(color_cap[["SE5"]]) && color_cap[["SE5"]] > 0,
  is.finite(color_cap[["SE7"]]) && color_cap[["SE7"]] > 0
)
utils::write.table(qa, file.path(output_dir, "Fig6D_summary_QA_v1.tsv"),
                   sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(c(
  "Figure 6D | C5.1A and C5.1B frozen data, plotting only",
  paste0("Spot source: ", spot_file),
  paste0("Moran source: ", moran_file),
  paste0("Cross-spatial source: ", cross_file),
  "Representative panels: VISIUM_3 (segregation), VISIUM_11 (co-enrichment).",
  "Spatial x/y use full-resolution pixel coordinates; y-axis inverted.",
  "Map colors are capped at the SE-specific 99th percentile across all six sections.",
  "All raw abundances are preserved in Fig6D_plotdata_v1.tsv.",
  "Six-section spatial evidence uses C5.1B Moran's I with raw two-sided P<0.05.",
  "No BH-FDR threshold, spot-level independence assumption, or new inference.",
  "No H&E histology is shown (not required for these XY spot-field maps).",
  paste0("QA passed: ", sum(qa$pass), "/", nrow(qa))
), file.path(output_dir, "Fig6D_QA_v1.txt"))
if (!all(qa$pass)) stop("Figure 6D QA failed: ",
                        paste(qa$check[!qa$pass], collapse = ", "))

# ------------------------------------------------------------
# 4. Publication panels, two representative spatial fields
#    + all-section Moran-I summary (independent scales per SE)
# ------------------------------------------------------------
HAS_CAIRO <- isTRUE(capabilities("cairo"))
IS_MAC <- identical(unname(Sys.info()["sysname"]), "Darwin")
HAS_QUARTZ <- IS_MAC && isTRUE(capabilities("aqua"))
PLOT_FONT <- if (HAS_CAIRO || HAS_QUARTZ) "Arial" else "sans"
COLOR_SE5 <- "#C17837"
COLOR_SE7 <- "#3C73A6"

make_spatial_map <- function(section, se, show_legend = FALSE) {
  dat <- map_data[map_data$visium_label == section & map_data$SE == se, , drop = FALSE]
  cap <- unname(color_cap[[se]])
  upper_label <- sprintf("%.2f+", cap)
  ggplot(dat, aes(x = pxl_col_in_fullres, y = pxl_row_in_fullres,
                  color = color_abundance)) +
    geom_point(size = 0.49, shape = 16, stroke = 0) +
    scale_y_reverse(expand = expansion(mult = c(0.018, 0.018))) +
    scale_x_continuous(expand = expansion(mult = c(0.018, 0.018))) +
    scale_color_gradient(
      low = "#EEEEEC", high = if (se == "SE5") COLOR_SE5 else COLOR_SE7,
      limits = c(0, cap), breaks = c(0, cap), labels = c("0", upper_label),
      name = "SE abundance"
    ) +
    coord_fixed() +
    labs(title = paste0(section, "   ", se), x = NULL, y = NULL) +
    guides(color = guide_colorbar(
      barwidth = grid::unit(18, "mm"), barheight = grid::unit(1.7, "mm"),
      title.position = "left", title.hjust = 0, ticks = FALSE
    )) +
    theme_void(base_family = PLOT_FONT) +
    theme(
      plot.title = element_text(size = 8.4, face = "bold", hjust = 0.5,
                                margin = margin(b = 1.8)),
      legend.position = if (show_legend) "bottom" else "none",
      legend.direction = "horizontal",
      legend.title = element_text(size = 5.8),
      legend.text = element_text(size = 5.8),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      plot.margin = margin(1, 1, 1, 1, unit = "mm")
    )
}

# Complete six-section Moran panel. Every data point is a frozen section-level I.
# Filled = raw two-sided P<0.05, hollow = P>=0.05.
moran_plot$significance <- ifelse(moran_plot$significant_raw_p, "P < 0.05", "P >= 0.05")
moran_plot$significance <- factor(moran_plot$significance,
                                  levels = c("P < 0.05", "P >= 0.05"))

p_moran <- ggplot(moran_plot,
                  aes(x = Moran_I, y = y, color = SE, shape = significance)) +
  geom_vline(xintercept = 0, color = "#B5B5B5", linewidth = 0.35) +
  geom_point(size = 2.2, stroke = 0.85) +
  scale_color_manual(values = c(SE5 = COLOR_SE5, SE7 = COLOR_SE7), drop = FALSE) +
  scale_shape_manual(values = c("P < 0.05" = 16, "P >= 0.05" = 1), drop = FALSE) +
  scale_y_continuous(
    breaks = seq_along(section_order), labels = rev(section_order),
    limits = c(0.55, 6.45), expand = c(0, 0)
  ) +
  scale_x_continuous(limits = c(-0.005, 0.83), breaks = c(0, 0.4, 0.8),
                     expand = c(0, 0)) +
  labs(title = "Spatial coherence", subtitle = "All 6 Visium sections",
       x = "Moran's I", y = NULL, color = NULL, shape = NULL) +
  theme_minimal(base_family = PLOT_FONT, base_size = 8) +
  theme(
    plot.title = element_text(size = 8.4, face = "bold", hjust = 0.5,
                              margin = margin(b = 1)),
    plot.subtitle = element_text(size = 6.7, color = "#555555", hjust = 0.5),
    axis.title.x = element_text(size = 7.5),
    axis.text.y = element_text(size = 7, color = "#282828"),
    axis.text.x = element_text(size = 6.7, color = "#282828"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(color = "#E6E6E6", linewidth = 0.25),
    panel.grid.major.x = element_line(color = "#EDEDED", linewidth = 0.25),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 6.5),
    legend.key.height = grid::unit(2.2, "mm"),
    legend.key.width = grid::unit(4.1, "mm"),
    legend.spacing.y = grid::unit(0, "mm"),
    plot.margin = margin(2, 2, 3, 2, unit = "mm")
  ) +
  guides(color = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 16)),
         shape = guide_legend(order = 2, nrow = 1))

panels <- list(
  make_spatial_map("VISIUM_3",  "SE5", FALSE),
  make_spatial_map("VISIUM_3",  "SE7", FALSE),
  make_spatial_map("VISIUM_11", "SE5", TRUE),
  make_spatial_map("VISIUM_11", "SE7", TRUE)
)

# Assemble with base 'grid' so patchwork/cowplot are not required.
# Four spatial maps at left, six-section statistics at right.
compose_6D <- function() {
  grid::grid.newpage()
  layout <- grid::grid.layout(
    nrow = 2, ncol = 3,
    widths = grid::unit(c(1, 1, 1.05), "null"),
    heights = grid::unit(c(1, 1), "null")
  )
  grid::pushViewport(grid::viewport(layout = layout))
  on.exit(grid::popViewport(), add = TRUE)
  grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(panels[[1]], newpage = FALSE)
  grid::popViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(panels[[2]], newpage = FALSE)
  grid::popViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(panels[[3]], newpage = FALSE)
  grid::popViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
  print(panels[[4]], newpage = FALSE)
  grid::popViewport()
  grid::pushViewport(grid::viewport(layout.pos.row = 1:2, layout.pos.col = 3))
  print(p_moran, newpage = FALSE)
  grid::popViewport()
}

# ------------------------------------------------------------
# 5. Output. Cairo/Quartz fixes the macOS Arial/PDF problem.
# ------------------------------------------------------------
FIG_W_MM <- 158
FIG_H_MM <- 91
out_pdf <- file.path(output_dir, paste0(stem, ".pdf"))
out_png <- file.path(output_dir, paste0(stem, ".png"))
out_svg <- file.path(output_dir, paste0(stem, ".svg"))

if (HAS_CAIRO) {
  grDevices::cairo_pdf(out_pdf, width = FIG_W_MM / 25.4,
                       height = FIG_H_MM / 25.4,
                       family = PLOT_FONT, bg = "white")
} else if (HAS_QUARTZ) {
  grDevices::quartz(type = "pdf", file = out_pdf,
                   width = FIG_W_MM / 25.4,
                   height = FIG_H_MM / 25.4, family = PLOT_FONT)
} else {
  grDevices::pdf(out_pdf, width = FIG_W_MM / 25.4,
                 height = FIG_H_MM / 25.4,
                 family = "Helvetica", useDingbats = FALSE)
}
tryCatch(compose_6D(), finally = grDevices::dev.off())

if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(out_png, width = FIG_W_MM, height = FIG_H_MM,
                units = "mm", res = 600, background = "white")
} else if (HAS_CAIRO) {
  grDevices::png(out_png, width = FIG_W_MM / 25.4,
                 height = FIG_H_MM / 25.4, units = "in", res = 600,
                 type = "cairo", bg = "white")
} else if (HAS_QUARTZ) {
  grDevices::png(out_png, width = FIG_W_MM / 25.4,
                 height = FIG_H_MM / 25.4, units = "in", res = 600,
                 type = "quartz", bg = "white")
} else {
  grDevices::png(out_png, width = FIG_W_MM / 25.4,
                 height = FIG_H_MM / 25.4, units = "in", res = 600, bg = "white")
}
tryCatch(compose_6D(), finally = grDevices::dev.off())

if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(out_svg, width = FIG_W_MM / 25.4,
                   height = FIG_H_MM / 25.4, bg = "white")
  tryCatch(compose_6D(), finally = grDevices::dev.off())
}
message("Figure 6D completed:")
message("  ", out_pdf)
message("  ", out_png)
message("  ", file.path(output_dir, "Fig6D_plotdata_v1.tsv"))
message("  ", file.path(output_dir, "Fig6D_Moran_plotdata_v1.tsv"))
message("  ", file.path(output_dir, "Fig6D_summary_QA_v1.tsv"))
