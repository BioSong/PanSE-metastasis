#!/usr/bin/env Rscript
# Figure 6E | SE constituent-state spatial reconstruction
# v4: enforce matched top/bottom visual widths by adding left/right spacers
#     around the two spatial maps, reducing the empty upper-left corner.
#     Frozen input, inferential statistics and NA handling are unchanged.
# Source: frozen C5.2A2 conditional-state reconstruction v2.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(patchwork)
  library(scales)
  library(grid)
})

# -------------------- Paths --------------------
PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
INPUT_DIR <- file.path(
  PROJECT_ROOT, "results", "07_clinical_consequence",
  "C5_2_SPECIAL_state_reconstruction",
  "C5_2A2_conditional_state_reanalysis_v2"
)
OUTPUT_DIR <- file.path(PROJECT_ROOT, "Figures", "Figure 6", "Figure 6E")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

spot_file <- file.path(INPUT_DIR, "C5_2A2_SPECIAL_conditional_state_spot_scores.tsv.gz")
section_file <- file.path(INPUT_DIR, "C5_2A2_SPECIAL_conditional_state_association_by_section.tsv")
summary_file <- file.path(INPUT_DIR, "C5_2A2_SPECIAL_conditional_state_association_summary.tsv")
for (f in c(spot_file, section_file, summary_file)) {
  if (!file.exists(f)) stop("Input not found: ", f)
}

# -------------------- Read frozen results --------------------
spots <- readr::read_tsv(spot_file, show_col_types = FALSE)
section_stats <- readr::read_tsv(section_file, show_col_types = FALSE)
summary_stats <- readr::read_tsv(summary_file, show_col_types = FALSE)

need_spot <- c(
  "visium_label", "barcode", "array_col", "array_row",
  "SE5_Fibroblast_cond", "SE7_Macrophage_cond",
  "Fibroblast_evaluable", "Macrophage_evaluable"
)
need_section <- c("state_id", "visium_label", "role", "rho_target_conditional")
need_summary <- c(
  "state_id", "role", "n_sections", "n_positive_target_conditional",
  "median_target_conditional", "min_target_conditional", "max_target_conditional"
)
check_columns <- function(df, required, label) {
  missing <- setdiff(required, names(df))
  if (length(missing) > 0L) {
    stop(label, ": missing column(s): ", paste(missing, collapse = ", "))
  }
}
check_columns(spots, need_spot, "Spot table")
check_columns(section_stats, need_section, "Section table")
check_columns(summary_stats, need_summary, "Summary table")

# -------------------- Spatial maps --------------------
# NA state fractions occur when the parent lineage is not evaluable.
# These MUST NOT be converted into zero. Unevaluable spots are drawn grey.
map_specs <- data.frame(
  section = c("VISIUM_3", "VISIUM_11"),
  state = c("SE5_Fibroblast", "SE7_Macrophage"),
  value_col = c("SE5_Fibroblast_cond", "SE7_Macrophage_cond"),
  evaluable_col = c("Fibroblast_evaluable", "Macrophage_evaluable"),
  caption = c("VISIUM_3  |  SE5-Fibroblast", "VISIUM_11  |  SE7-Macrophage"),
  stringsAsFactors = FALSE
)

create_map_data <- function(spec_row) {
  this_section <- spec_row$section
  this_state <- spec_row$state
  value_name <- spec_row$value_col
  flag_name <- spec_row$evaluable_col

  idx <- which(spots$visium_label == this_section)
  if (length(idx) == 0L) stop("No spots for ", this_section)

  out <- data.frame(
    visium_label = as.character(spots$visium_label[idx]),
    barcode = as.character(spots$barcode[idx]),
    array_col = as.numeric(spots$array_col[idx]),
    array_row = as.numeric(spots$array_row[idx]),
    state_id = this_state,
    evaluable_flag = as.logical(spots[[flag_name]][idx]),
    conditional_fraction = as.numeric(spots[[value_name]][idx]),
    stringsAsFactors = FALSE
  )
  out$evaluable <- !is.na(out$evaluable_flag) & out$evaluable_flag &
    is.finite(out$conditional_fraction)
  out$conditional_display <- ifelse(out$evaluable, out$conditional_fraction, NA_real_)
  if (sum(out$evaluable) < 100L) {
    stop("Insufficient evaluable spots in ", this_section, " for ", this_state)
  }
  if (any(out$conditional_display[out$evaluable] < -1e-8 | 
          out$conditional_display[out$evaluable] > 1 + 1e-8)) {
    stop("Conditional fractions outside [0,1] in ", this_section)
  }
  out
}

map_data <- dplyr::bind_rows(
  lapply(seq_len(nrow(map_specs)), function(i) create_map_data(map_specs[i, , drop = FALSE]))
)

make_spatial_plot <- function(map_subset, heading, high_colour) {
  if (nrow(map_subset) == 0L || sum(map_subset$evaluable) == 0L) {
    stop("Cannot render empty spatial map: ", heading)
  }

  ggplot(map_subset, aes(x = array_col, y = -array_row)) +
    # All Visium spots form the tissue silhouette.
    # Unevaluable parent lineages are grey, not assigned a score of zero.
    geom_point(colour = "#E1E1E1", shape = 16, size = 0.68) +
    geom_point(
      data = map_subset[map_subset$evaluable, , drop = FALSE],
      aes(colour = conditional_display),
      shape = 16, size = 0.82
    ) +
    scale_colour_gradient(
      low = if (high_colour == "#C87A32") "#F4E5D9" else "#DFEAF3",
      high = high_colour,
      limits = c(0, 1), breaks = c(0, 0.5, 1),
      labels = c("0", "0.5", "1"),
      oob = scales::squish,
      name = NULL
    ) +
    coord_equal(expand = FALSE) +
    labs(title = heading, x = NULL, y = NULL) +
    theme_void(base_family = "Arial") +
    theme(
      plot.title = element_text(family = "Arial", size = 8.4, face = "bold",
                                hjust = 0.5, margin = margin(b = 1.2, unit = "mm")),
      plot.margin = margin(0.8, 0.5, 0.1, 0.5, unit = "mm"),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.title = element_blank(),
      legend.text = element_text(size = 6.5),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.spacing.y = unit(0, "mm")
    ) +
    guides(colour = guide_colourbar(
      barwidth = unit(25, "mm"), barheight = unit(2.3, "mm"),
      ticks = FALSE, frame.colour = NA, label.position = "bottom"
    ))
}

s1 <- map_data[map_data$visium_label == "VISIUM_3", , drop = FALSE]
s2 <- map_data[map_data$visium_label == "VISIUM_11", , drop = FALSE]
p_map1 <- make_spatial_plot(s1, "VISIUM_3  |  SE5-Fibroblast", "#C87A32")
p_map2 <- make_spatial_plot(s2, "VISIUM_11  |  SE7-Macrophage", "#3676AC")

# -------------------- Across-section summary --------------------
state_order <- c(
  "SE5_Fibroblast", "SE7_Macrophage", "SE7_CD8T",
  "SE5_Macrophage", "SE7_CD4T"
)
state_lab <- c(
  "SE5_Fibroblast" = "SE5-Fibroblast",
  "SE7_Macrophage" = "SE7-Macrophage",
  "SE7_CD8T" = "SE7-CD8T",
  "SE5_Macrophage" = "SE5-Macrophage†",
  "SE7_CD4T" = "SE7-CD4T"
)
state_color <- c(
  "SE5_Fibroblast" = "#C87A32",
  "SE7_Macrophage" = "#3676AC",
  "SE7_CD8T" = "#3676AC",
  "SE5_Macrophage" = "#C87A32",
  "SE7_CD4T" = "#3676AC"
)

med <- summary_stats[summary_stats$state_id %in% state_order, , drop = FALSE]
sec <- section_stats[section_stats$state_id %in% state_order, , drop = FALSE]
if (nrow(med) != 5L || nrow(sec) != 30L) {
  stop("Expected 5 summary states and 30 section-state rows; got ",
       nrow(med), " and ", nrow(sec))
}
if (any(med$n_sections != 6L)) stop("Each state must have six sections")
if (any(!is.finite(sec$rho_target_conditional))) stop("Non-finite section rho")

med$y <- match(med$state_id, rev(state_order))
med$marker_type <- ifelse(med$role == "Exploratory", "Exploratory", "Formal")
med$positive_count <- paste0(med$n_positive_target_conditional, "/", med$n_sections)
med$state_label <- unname(state_lab[med$state_id])

sec$y <- match(sec$state_id, rev(state_order))
# Fixed section-specific vertical offsets (no random jitter)
section_levels <- sort(unique(sec$visium_label))
if (length(section_levels) != 6L) stop("Expected exactly six Visium sections")
section_offsets <- setNames(seq(-0.12, 0.12, length.out = 6L), section_levels)
sec$y_offset <- sec$y + unname(section_offsets[sec$visium_label])

axis_labels <- unname(state_lab[rev(state_order)])

# In the summary, retain all six per-section effects for every predefined
# state. Black filled diamonds = formal median; open diamond = exploratory.
# A compact right-most column gives the direction-consistency count (positive/6).
p_summary <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "#8D8D8D", linewidth = 0.35) +
  geom_vline(xintercept = 0.695,
             colour = "#E5E5E5", linewidth = 0.30) +
  geom_segment(
    data = med,
    aes(x = min_target_conditional, xend = max_target_conditional,
        y = y, yend = y),
    linewidth = 0.85, colour = "#BBBBBB"
  ) +
  geom_point(
    data = sec,
    aes(x = rho_target_conditional, y = y_offset, colour = state_id),
    size = 1.65, alpha = 0.85, shape = 16
  ) +
  geom_point(
    data = med[med$marker_type == "Formal", , drop = FALSE],
    aes(x = median_target_conditional, y = y),
    shape = 18, size = 3.05, colour = "#202020"
  ) +
  geom_point(
    data = med[med$marker_type == "Exploratory", , drop = FALSE],
    aes(x = median_target_conditional, y = y),
    shape = 5, size = 3.05, stroke = 0.75, colour = "#202020"
  ) +
  geom_text(
    data = med,
    aes(x = 0.785, y = y, label = positive_count),
    family = "Arial", size = 2.55, colour = "#383838"
  ) +
  scale_colour_manual(values = state_color, guide = "none") +
  scale_y_continuous(
    breaks = seq_along(axis_labels), labels = axis_labels,
    limits = c(0.54, 5.46), expand = c(0, 0)
  ) +
  scale_x_continuous(
    breaks = c(-0.1, 0, 0.2, 0.4, 0.6),
    limits = c(-0.16, 0.85),
    expand = c(0, 0)
  ) +
  labs(
    title = "Section-level reconstruction",
    subtitle = "Six sections  |  dots = sections  |  diamonds = medians",
    caption = "Grey map spots = parent lineage not evaluable    † Exploratory state    Right column = positive sections / 6",
    x = "Spearman rho with target SE field", y = NULL
  ) +
  theme_classic(base_family = "Arial") +
  theme(
    plot.title = element_text(size = 8.5, face = "bold",
                              margin = margin(b = 0.4, unit = "mm")),
    plot.subtitle = element_text(size = 6.8, colour = "#555555",
                                 margin = margin(b = 0.5, unit = "mm")),
    plot.caption = element_text(size = 6.3, colour = "#5B5B5B", hjust = 0,
                                margin = margin(t = 1.0, unit = "mm")),
    axis.title.x = element_text(size = 7.4,
                                margin = margin(t = 0.8, unit = "mm")),
    axis.text.x = element_text(size = 7.0, colour = "#333333"),
    axis.text.y = element_text(size = 7.5, colour = "#333333"),
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(colour = "#ECECEC", linewidth = 0.30),
    plot.margin = margin(0.5, 2.5, 0.5, 1.8, unit = "mm")
  )

# Top row: add left/right spacers so the visual span matches the lower summary row.
# This prevents a large blank upper-left corner when the bottom row includes
# y-axis labels on the left and the positive-count column on the right.
top_row <- patchwork::plot_spacer() | p_map1 | p_map2 | patchwork::plot_spacer()
top_row <- top_row + patchwork::plot_layout(widths = c(0.36, 1, 1, 0.24))

p_final <- top_row / p_summary +
  patchwork::plot_layout(heights = c(1.02, 0.98)) &
  theme(plot.background = element_rect(fill = "white", colour = NA))

# -------------------- QA and plotdata --------------------
map_qa <- map_data %>%
  group_by(visium_label, state_id) %>%
  summarise(
    n_spots = n(),
    n_evaluable_spots = sum(evaluable),
    n_non_evaluable_spots = sum(!evaluable),
    fraction_evaluable = mean(evaluable),
    min_conditional = min(conditional_display, na.rm = TRUE),
    max_conditional = max(conditional_display, na.rm = TRUE),
    .groups = "drop"
  )

med_qa <- med %>%
  select(state_id, role, n_sections, n_positive_target_conditional,
         median_target_conditional, min_target_conditional, max_target_conditional)

# Strict agreement with reported medians (no new statistics)
for (s in state_order) {
  v <- sec$rho_target_conditional[sec$state_id == s]
  reported <- med$median_target_conditional[med$state_id == s]
  if (length(v) != 6L || length(reported) != 1L ||
      abs(stats::median(v) - reported) > 1e-5) {
    stop("Section median differs from frozen summary for: ", s)
  }
}

file_stem <- "Fig6E_state_spatial_reconstruction_v4"
pdf_file <- file.path(OUTPUT_DIR, paste0(file_stem, ".pdf"))
png_file <- file.path(OUTPUT_DIR, paste0(file_stem, ".png"))
svg_file <- file.path(OUTPUT_DIR, paste0(file_stem, ".svg"))

readr::write_tsv(map_data, file.path(OUTPUT_DIR, "Fig6E_map_plotdata_v4.tsv"), na = "NA")
readr::write_tsv(sec, file.path(OUTPUT_DIR, "Fig6E_section_plotdata_v4.tsv"))
readr::write_tsv(med, file.path(OUTPUT_DIR, "Fig6E_summary_plotdata_v4.tsv"))
readr::write_tsv(map_qa, file.path(OUTPUT_DIR, "Fig6E_map_QA_v4.tsv"))
readr::write_tsv(med_qa, file.path(OUTPUT_DIR, "Fig6E_summary_QA_v4.tsv"))

# -------------------- Graphic devices --------------------
WIDTH_MM <- 142
HEIGHT_MM <- 84
WIDTH_IN <- WIDTH_MM / 25.4
HEIGHT_IN <- HEIGHT_MM / 25.4

# cairo_pdf avoids 'invalid font type' on most Mac configurations.
if (capabilities("cairo")) {
  ggplot2::ggsave(
    filename = pdf_file, plot = p_final,
    device = grDevices::cairo_pdf,
    width = WIDTH_IN, height = HEIGHT_IN, units = "in", limitsize = FALSE
  )
} else if (capabilities("aqua")) {
  grDevices::quartz(type = "pdf", file = pdf_file,
                   width = WIDTH_IN, height = HEIGHT_IN, family = "Arial")
  print(p_final)
  grDevices::dev.off()
} else {
  ggplot2::ggsave(filename = pdf_file, plot = p_final,
                  width = WIDTH_IN, height = HEIGHT_IN, units = "in")
}

if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(filename = png_file, width = WIDTH_MM, height = HEIGHT_MM,
                units = "mm", res = 600)
  print(p_final)
  grDevices::dev.off()
} else if (capabilities("aqua")) {
  grDevices::quartz(type = "png", file = png_file,
                   width = WIDTH_IN, height = HEIGHT_IN, dpi = 600)
  print(p_final)
  grDevices::dev.off()
} else {
  ggplot2::ggsave(filename = png_file, plot = p_final,
                  width = WIDTH_IN, height = HEIGHT_IN,
                  units = "in", dpi = 600)
}

# SVG is required, not merely optional.
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(file = svg_file, width = WIDTH_IN, height = HEIGHT_IN,
                   system_fonts = list(sans = "Arial"))
  print(p_final)
  grDevices::dev.off()
} else if (capabilities("cairo")) {
  grDevices::svg(filename = svg_file, width = WIDTH_IN,
                 height = HEIGHT_IN, family = "sans")
  print(p_final)
  grDevices::dev.off()
} else {
  stop("SVG device unavailable: install.packages('svglite') then rerun.")
}

output_files <- c(pdf_file, png_file, svg_file)
if (any(!file.exists(output_files))) stop("Missing graphic outputs: ",
                                         paste(output_files[!file.exists(output_files)], collapse = ", "))
if (any(file.info(output_files)$size < 1000L)) stop("Graphics outputs appear empty")

qa_lines <- c(
  "Figure 6E v4 | spatial constituent-state reconstruction",
  paste0("Spot file: ", spot_file),
  paste0("By-section file: ", section_file),
  paste0("Summary file: ", summary_file),
  "",
  "Representative spot fields retain non-evaluable positions as NA, shown in grey.",
  "All-colorized spots are parent-lineage evaluable.",
  "No new association tests or inferential statistics have been computed.",
  "",
  capture.output(print(map_qa, n = Inf)),
  "",
  capture.output(print(med_qa, n = Inf)),
  "",
  "Median diamonds: filled = formal; hollow = exploratory (SE5-Macrophage).",
  "Layout: spatial maps side by side (top), section statistics full-width (bottom).",
  "Right-hand summary labels: number of positive sections / 6.",
  "State scores are conditional fractions, NOT literal cell fractions.",
  "Supplementary spatial maps of remaining sections are separate from this panel.",
  "",
  paste0("PDF: ", pdf_file),
  paste0("PNG: ", png_file),
  paste0("SVG: ", svg_file)
)
writeLines(qa_lines, file.path(OUTPUT_DIR, "Fig6E_QA_v4.txt"), useBytes = TRUE)

message("Figure 6E v4 complete: ", OUTPUT_DIR)
message("PDF / PNG / SVG created successfully")
