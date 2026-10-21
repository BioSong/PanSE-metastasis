#!/usr/bin/env Rscript
# =============================================================
# Figure 6F | Spatial reconstruction of prespecified SE7 programs
# v1 (2026-10-17)
# Frozen C5.2B analysis; plotting only. No new hypothesis tests.
# Panel: paired section-level SE5 / SE7 program correlations,
#        with frozen median SE7-SE5 specificity and raw P values.
# =============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(scales)
  library(grid)
})

# -------------------- Paths --------------------
PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
INPUT_DIR <- file.path(
  PROJECT_ROOT, "results", "07_clinical_consequence",
  "C5_2_SPECIAL_state_reconstruction", "C5_2B_spatial_functional_reconstruction"
)
OUTPUT_DIR <- file.path(PROJECT_ROOT, "Figures", "Figure 6", "Figure 6F")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

section_file <- file.path(INPUT_DIR, "C5_2B_SPECIAL_SE_functional_association_by_section.tsv")
summary_file <- file.path(INPUT_DIR, "C5_2B_SPECIAL_SE_functional_association_summary.tsv")
specificity_file <- file.path(INPUT_DIR, "C5_2B_SPECIAL_SE7_vs_SE5_functional_specificity.tsv")

for (path in c(section_file, summary_file, specificity_file)) {
  if (!file.exists(path)) stop("Required frozen input not found: ", path)
}

# -------------------- Read frozen results --------------------
section_raw <- readr::read_tsv(section_file, show_col_types = FALSE)
summary_raw <- readr::read_tsv(summary_file, show_col_types = FALSE)
specificity_raw <- readr::read_tsv(specificity_file, show_col_types = FALSE)

check_columns <- function(dat, required, table_label) {
  missing <- setdiff(required, names(dat))
  if (length(missing) > 0L) {
    stop(table_label, " missing column(s): ", paste(missing, collapse = ", "))
  }
}
check_columns(section_raw, c("program", "visium_label", "target_SE", "n_spots", "Spearman_rho"), "Section table")
check_columns(summary_raw, c("program", "target_SE", "n_sections", "n_positive_sections", "median_rho", "P_raw_two_sided"), "Summary table")
check_columns(specificity_raw, c("program", "n_sections", "n_positive_delta", "median_delta_rho", "P_raw_two_sided"), "Specificity table")

# The first two programs are strict cross-cohort IFN signals from C3/C4.
# The third is the prespecified macrophage-effector support module.
# Allograft rejection remains a supporting result for supplementary material;
# its SE7-vs-SE5 specificity is not reproducible across all six sections.
program_order <- c(
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "SE7_MACROPHAGE_EFFECTOR"
)
program_label <- c(
  "HALLMARK_INTERFERON_ALPHA_RESPONSE" = "IFN-alpha response",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE" = "IFN-gamma response",
  "SE7_MACROPHAGE_EFFECTOR" = "Macrophage-effector"
)
program_y <- setNames(c(3, 2, 1), program_order)
section_order <- c("VISIUM_1", "VISIUM_3", "VISIUM_9", "VISIUM_10", "VISIUM_11", "VISIUM_12")
section_offset <- setNames(seq(-0.30, 0.30, length.out = 6L), section_order)

# -------------------- Data integrity/QC --------------------
section_use <- section_raw %>%
  filter(program %in% program_order, target_SE %in% c("SE5", "SE7")) %>%
  mutate(
    program = as.character(program),
    visium_label = as.character(visium_label),
    target_SE = as.character(target_SE),
    Spearman_rho = as.numeric(Spearman_rho)
  )

if (nrow(section_use) != 36L) stop("Expected 3 programs x 6 sections x 2 SEs (36 records). Found ", nrow(section_use))
if (!setequal(unique(section_use$visium_label), section_order)) stop("Unexpected Visium section IDs")
if (any(!is.finite(section_use$Spearman_rho))) stop("Non-finite correlation in frozen section table")
if (any(section_use$Spearman_rho < -1 | section_use$Spearman_rho > 1)) stop("Spearman correlations outside [-1,1]")
if (any(duplicated(section_use[c("program", "visium_label", "target_SE")]))) stop("Duplicate program-section-SE keys")

# Each pair is the SE5 and SE7 correlation with the SAME program
# within the SAME Visium section. Lines are visual comparisons only.
plotdata <- section_use %>%
  select(program, visium_label, target_SE, n_spots, Spearman_rho) %>%
  pivot_wider(names_from = target_SE, values_from = Spearman_rho) %>%
  arrange(match(program, program_order), match(visium_label, section_order)) %>%
  mutate(
    delta_rho = SE7 - SE5,
    y_center = unname(program_y[program]),
    section_offset = unname(section_offset[visium_label]),
    y_plot = y_center + section_offset,
    program_label = unname(program_label[program])
  )

if (nrow(plotdata) != 18L || any(!is.finite(plotdata$SE5)) || any(!is.finite(plotdata$SE7))) {
  stop("Failed to create 18 complete paired section/program observations")
}

sum_use <- summary_raw %>%
  filter(program %in% program_order, target_SE %in% c("SE5", "SE7"))
sp_use <- specificity_raw %>%
  filter(program %in% program_order)

if (nrow(sum_use) != 6L || nrow(sp_use) != 3L) stop("Missing frozen summary/specificity record")
if (any(duplicated(sum_use[c("program", "target_SE")])) || any(duplicated(sp_use["program"]))) {
  stop("Duplicate frozen summary keys")
}

qa_calc <- plotdata %>%
  group_by(program) %>%
  summarise(
    n_sections = n(),
    n_positive_SE7 = sum(SE7 > 0),
    n_positive_SE5 = sum(SE5 > 0),
    n_positive_delta = sum(delta_rho > 0),
    median_SE7_recomputed = median(SE7),
    median_SE5_recomputed = median(SE5),
    median_delta_recomputed = median(delta_rho),
    .groups = "drop"
  )

sum_wide <- sum_use %>%
  select(program, target_SE, n_sections, n_positive_sections, median_rho, P_raw_two_sided) %>%
  pivot_wider(
    names_from = target_SE,
    values_from = c(n_sections, n_positive_sections, median_rho, P_raw_two_sided),
    names_glue = "{.value}_{target_SE}"
  )

qa <- qa_calc %>%
  left_join(sum_wide, by = "program") %>%
  left_join(
    sp_use %>% select(program, frozen_n_sections = n_sections,
                       frozen_n_positive_delta = n_positive_delta,
                       frozen_median_delta = median_delta_rho,
                       frozen_P_delta = P_raw_two_sided),
    by = "program"
  ) %>%
  arrange(match(program, program_order)) %>%
  mutate(
    check_SE7 = abs(median_SE7_recomputed - median_rho_SE7) < 1e-6,
    check_SE5 = abs(median_SE5_recomputed - median_rho_SE5) < 1e-6,
    check_delta = abs(median_delta_recomputed - frozen_median_delta) < 1e-6,
    check_counts = n_sections == 6L &
      n_sections_SE5 == 6L & n_sections_SE7 == 6L &
      frozen_n_sections == 6L &
      n_positive_SE7 == n_positive_sections_SE7 &
      n_positive_delta == frozen_n_positive_delta
  )

if (!all(qa$check_SE7 & qa$check_SE5 & qa$check_delta & qa$check_counts)) {
  stop("Section-level values do not reproduce frozen C5.2B summaries. See results and verify input versions.")
}

# We do not recompute P values; all inferential values below are read
# from the frozen signed-rank tests in C5.2B.
annotation <- sp_use %>%
  mutate(
    y = unname(program_y[program]),
    median_delta_label = sprintf("%+.3f", median_delta_rho),
    p_label = sprintf("%.5f", P_raw_two_sided)
  ) %>%
  arrange(desc(y))

# -------------------- Plot --------------------
se5_color <- "#CC813C"  # aligned with previous orange SE5 figures
se7_color <- "#3B76AF"  # aligned with previous blue SE7 figures

p <- ggplot() +
  # Light horizontal structure, with a division between the plot and stats
  geom_hline(yintercept = c(1.5, 2.5), colour = "#E7E9EB", linewidth = 0.36) +
  geom_vline(xintercept = 0, colour = "#8F959A", linetype = "dashed", linewidth = 0.42) +
  geom_vline(xintercept = c(-0.5, 0.5), colour = "#E7E9EB", linewidth = 0.3) +
  # Six genuine within-section pairs for each prespecified program
  geom_segment(
    data = plotdata,
    aes(x = SE5, xend = SE7, y = y_plot, yend = y_plot),
    colour = "#B6BCC2", linewidth = 0.50, lineend = "round"
  ) +
  geom_point(data = plotdata, aes(x = SE5, y = y_plot, colour = "SE5"),
             size = 1.7, alpha = 0.96) +
  geom_point(data = plotdata, aes(x = SE7, y = y_plot, colour = "SE7"),
             size = 1.7, alpha = 0.96) +
  scale_colour_manual(values = c(SE5 = se5_color, SE7 = se7_color),
                      limits = c("SE5", "SE7"), name = NULL) +
  scale_x_continuous(
    limits = c(-0.53, 0.72),
    breaks = c(-0.5, 0, 0.5),
    labels = c("-0.5", "0", "+0.5"),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    limits = c(0.44, 3.76),
    breaks = c(1, 2, 3),
    labels = c("Macrophage\neffector", "IFN-gamma\nresponse", "IFN-alpha\nresponse"),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(x = "Within-section Spearman rho", y = NULL) +
  coord_cartesian(clip = "off") +
  theme_classic(base_family = "Arial", base_size = 7) +
  theme(
    axis.line.y = element_blank(),
    axis.line.x = element_line(colour = "#5B5D5F", linewidth = 0.45),
    axis.ticks.y = element_blank(),
    axis.ticks.x = element_line(colour = "#5B5D5F", linewidth = 0.35),
    axis.text.x = element_text(size = 7, colour = "#323232"),
    axis.text.y = element_text(size = 7, colour = "#272727", hjust = 1, lineheight = 0.9),
    axis.title.x = element_text(size = 7, colour = "#252525", margin = margin(t = 3, unit = "pt")),
    legend.position = "top",
    legend.justification = "left",
    legend.direction = "horizontal",
    legend.text = element_text(size = 7),
    legend.key.width = unit(4, "mm"),
    legend.key.height = unit(2.6, "mm"),
    legend.spacing.x = unit(1, "mm"),
    legend.margin = margin(0, 0, 0, 0, "pt"),
    plot.margin = margin(2.5, 2, 2.5, 2, unit = "mm")
  ) +
  guides(colour = guide_legend(override.aes = list(size = 2.3), nrow = 1))

# -------------------- Export plotdata and QA FIRST --------------------
base_name <- "Fig6F_SE7_spatial_functional_reconstruction_v2"
pdf_file <- file.path(OUTPUT_DIR, paste0(base_name, ".pdf"))
png_file <- file.path(OUTPUT_DIR, paste0(base_name, ".png"))
svg_file <- file.path(OUTPUT_DIR, paste0(base_name, ".svg"))

readr::write_tsv(plotdata, file.path(OUTPUT_DIR, "Fig6F_paired_plotdata_v2.tsv"))
readr::write_tsv(annotation, file.path(OUTPUT_DIR, "Fig6F_specificity_plotdata_v2.tsv"))
readr::write_tsv(sum_use, file.path(OUTPUT_DIR, "Fig6F_frozen_SE_summary_plotdata_v2.tsv"))
readr::write_tsv(qa, file.path(OUTPUT_DIR, "Fig6F_summary_QA_v2.tsv"))

qa_text <- c(
  "Figure 6F | frozen C5.2B spatial functional reconstruction",
  "Figure version: v2",
  paste0("Section input: ", section_file),
  paste0("Frozen SE summary: ", summary_file),
  paste0("Frozen specificity: ", specificity_file),
  "",
  "Within each program: 6 Visium sections, 2 SE effects per section.",
  "Paired lines connect SE5/SE7 effects within the same section.",
  "Median Delta rho is the median across six paired (SE7-SE5) effects,",
  "not the difference between separately calculated medians.",
  "P values are frozen two-sided signed-rank results (raw), NOT new tests.",
  "Right-side Median Δρ / P labels removed for compact panel layout; values remain in plotdata and QA files.",
  "Allograft rejection is supplementary; specificity is weaker (4/6 positive).",
  "Visium sections are NOT matched to scRNA-seq patients or clinical outcomes.",
  "",
  "Core QA:",
  capture.output(print(qa, n = Inf)),
  "",
  paste0("PDF: ", pdf_file),
  paste0("PNG: ", png_file),
  paste0("SVG: ", svg_file)
)
writeLines(qa_text, file.path(OUTPUT_DIR, "Fig6F_QA_v2.txt"), useBytes = TRUE)

# -------------------- Graphic devices (Mac-safe Arial) --------------------
WIDTH_MM <- 70
HEIGHT_MM <- 62
WIDTH_IN <- WIDTH_MM / 25.4
HEIGHT_IN <- HEIGHT_MM / 25.4

if (capabilities("cairo")) {
  ggplot2::ggsave(
    filename = pdf_file, plot = p, device = grDevices::cairo_pdf,
    width = WIDTH_IN, height = HEIGHT_IN, units = "in", limitsize = FALSE
  )
} else if (capabilities("aqua")) {
  grDevices::quartz(type = "pdf", file = pdf_file, width = WIDTH_IN,
                   height = HEIGHT_IN, family = "Arial")
  print(p)
  grDevices::dev.off()
} else {
  stop("No supported PDF device for Arial. Use a Cairo-enabled R installation.")
}

if (requireNamespace("ragg", quietly = TRUE)) {
  ragg::agg_png(filename = png_file, width = WIDTH_MM, height = HEIGHT_MM,
                units = "mm", res = 600)
  print(p)
  grDevices::dev.off()
} else if (capabilities("aqua")) {
  grDevices::quartz(type = "png", file = png_file, width = WIDTH_IN,
                   height = HEIGHT_IN, dpi = 600)
  print(p)
  grDevices::dev.off()
} else {
  ggplot2::ggsave(filename = png_file, plot = p, width = WIDTH_IN,
                  height = HEIGHT_IN, units = "in", dpi = 600, limitsize = FALSE)
}

# SVG is a required output, consistent with Figure 6E.
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(file = svg_file, width = WIDTH_IN, height = HEIGHT_IN,
                   system_fonts = list(sans = "Arial"))
  print(p)
  grDevices::dev.off()
} else if (capabilities("cairo")) {
  grDevices::svg(filename = svg_file, width = WIDTH_IN,
                 height = HEIGHT_IN, family = "sans")
  print(p)
  grDevices::dev.off()
} else {
  stop("SVG device unavailable; install.packages('svglite') and rerun.")
}

required_outputs <- c(pdf_file, png_file, svg_file)
if (any(!file.exists(required_outputs))) {
  stop("One or more required outputs missing: ",
       paste(required_outputs[!file.exists(required_outputs)], collapse = ", "))
}
if (any(file.info(required_outputs)$size < 1000L)) {
  stop("One or more graphic outputs appear empty (under 1 kB)")
}
message("Figure 6F v1 complete: ", OUTPUT_DIR)
message("PDF, PNG, SVG, plotdata and QA written successfully.")
