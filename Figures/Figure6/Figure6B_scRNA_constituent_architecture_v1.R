#!/usr/bin/env Rscript
# Figure 6B | constituent architecture (two scRNA cohorts)
# Revision v4: font-device fix for macOS (Arial via Cairo/Quartz);
#              frozen results, plotted values and layout unchanged.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(scales)
})

# Project location verified against the user's Finder screenshot.
# Change PROJECT_ROOT only if the SE_metastasis folder is moved.
PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"

# Optional full-path overrides, usually not needed.
C3_FILE_OVERRIDE <- NULL
C4_FILE_OVERRIDE <- NULL

project_root <- normalizePath(PROJECT_ROOT, winslash = "/", mustWork = TRUE)
if (!dir.exists(file.path(project_root, "Figures"))) {
  stop("Project root does not contain the Figures directory: ", project_root)
}

result_root <- file.path(project_root, "results", "07_clinical_consequence")
if (!dir.exists(result_root)) {
  stop("Result directory not found: ", result_root,
       "\nExpected the results/07_clinical_consequence folder beneath SE_metastasis.")
}

resolve_input <- function(default_path, override = NULL) {
  path <- if (is.null(override)) default_path else override
  if (!file.exists(path)) {
    stop("Input file does not exist: ", path,
         "\nConfirm the filename, or set the corresponding *_FILE_OVERRIDE above.")
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

c3_file <- resolve_input(
  file.path(result_root,
            "C3_3_bulk_to_scRNA_interpretation",
            "C3_3A_SE5_SE7_cellular_anatomy",
            "C3_3A_GSE294273_SE5_SE7_constituent_summary.tsv"),
  C3_FILE_OVERRIDE
)

c4_file <- resolve_input(
  file.path(result_root,
            "C4_1_SPECIAL_Pozniak",
            "C4_2_RecoverSE",
            "C4_2_SPECIAL_BT_SE5_SE7_constituent_summary.tsv"),
  C4_FILE_OVERRIDE
)

fig_dir <- file.path(project_root, "Figures", "Figure 6", "Figure 6B")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

message("C3: ", c3_file)
message("C4: ", c4_file)

c3 <- readr::read_tsv(c3_file, show_col_types = FALSE)
c4 <- readr::read_tsv(c4_file, show_col_types = FALSE)

required_c3 <- c("target_SE", "parent_lineage", "n_target_cells",
                 "fraction_of_target_SE_composition")
required_c4 <- c("FinalSE", "parent_lineage", "n_target_cells")
if (!all(required_c3 %in% names(c3))) stop("C3 column names do not match frozen output.")
if (!all(required_c4 %in% names(c4))) stop("C4 column names do not match frozen output.")

c3_data <- c3 %>%
  filter(target_SE %in% c("SE5", "SE7")) %>%
  transmute(cohort = "GSE294273", SE = target_SE,
            lineage = parent_lineage, n_cells = as.integer(n_target_cells),
            original_fraction = as.numeric(fraction_of_target_SE_composition))
c4_data <- c4 %>%
  filter(FinalSE %in% c("SE5", "SE7")) %>%
  transmute(cohort = "SPECIAL BT", SE = FinalSE,
            lineage = parent_lineage, n_cells = as.integer(n_target_cells),
            original_fraction = NA_real_)

# Sanity checks on native and reconstructed compositions.
fractions_check <- c3_data %>%
  group_by(SE) %>%
  summarise(sum_fraction = sum(original_fraction),
            max_difference = max(abs(original_fraction - n_cells / sum(n_cells))),
            .groups = "drop")
if (any(abs(fractions_check$sum_fraction - 1) > 1e-5) ||
    any(fractions_check$max_difference > 1e-5)) {
  stop("Frozen C3 reported fractions disagree with cell counts.")
}

raw_data <- bind_rows(c3_data, c4_data)
if (any(is.na(raw_data$n_cells)) || any(raw_data$n_cells < 0)) {
  stop("Missing/invalid recovered-cell counts.")
}

plot_data <- raw_data %>%
  mutate(lineage_group = case_when(
    SE == "SE5" & lineage %in% c("Fibroblast", "Macrophage") ~ lineage,
    SE == "SE5" ~ "Other",
    SE == "SE7" & lineage %in% c("Fibroblast", "Macrophage", "CD4T", "CD8T") ~ lineage,
    TRUE ~ "Other"
  )) %>%
  group_by(cohort, SE, lineage_group) %>%
  summarise(n_cells = sum(n_cells), .groups = "drop") %>%
  group_by(cohort, SE) %>%
  mutate(total_cells = sum(n_cells), fraction = n_cells / total_cells) %>%
  ungroup() %>%
  mutate(
    cohort = factor(cohort, levels = c("GSE294273", "SPECIAL BT")),
    SE = factor(SE, levels = c("SE5", "SE7")),
    lineage_group = factor(lineage_group,
      levels = c("Fibroblast", "Macrophage", "CD4T", "CD8T", "Other")),
    text_label = ifelse(fraction >= 0.16,
                        sprintf("%.0f%%", fraction * 100), ""),
    label_color = ifelse(as.character(lineage_group) == "CD8T", "white", "black")
  )

qa_totals <- plot_data %>%
  group_by(cohort, SE) %>%
  summarise(recovered_cells = sum(n_cells),
            summed_fraction = sum(fraction),
            n_displayed_groups = n(), .groups = "drop")

# The totals are frozen source values, not newly inferred results.
expected <- data.frame(
  cohort = c("GSE294273", "GSE294273", "SPECIAL BT", "SPECIAL BT"),
  SE = c("SE5", "SE7", "SE5", "SE7"),
  expected_cells = c(58L, 3614L, 152L, 1065L)
)
qa_check <- qa_totals %>%
  mutate(cohort = as.character(cohort), SE = as.character(SE)) %>%
  left_join(expected, by = c("cohort", "SE")) %>%
  mutate(check_pass = !is.na(expected_cells) &
           recovered_cells == expected_cells &
           abs(summed_fraction - 1) < 1e-8)
if (nrow(qa_check) != 4L || !all(qa_check$check_pass)) {
  stop("Figure 6B QA failed. Inspect the chosen source files and expected totals.")
}

# Plot area is intentionally panel-sized (not full 180 mm figure width).
lineage_colors <- c(
  Fibroblast = "#DCA345", Macrophage = "#4C9A83",
  CD4T = "#78B6D9", CD8T = "#3C6597", Other = "#C9CED4"
)
# Avoid R base pdf() font-registration errors on macOS.
# Cairo/Quartz can use system Arial. Only if neither device is available
# do we use base PDF with its registered "sans"/Helvetica alias.
HAS_CAIRO <- isTRUE(capabilities("cairo"))
IS_MAC <- identical(unname(Sys.info()["sysname"]), "Darwin")
HAS_QUARTZ <- IS_MAC && isTRUE(capabilities("aqua"))
PLOT_FONT <- if (HAS_CAIRO || HAS_QUARTZ) "Arial" else "sans"

annotation <- qa_totals %>%
  mutate(x_pos = 1, y_pos = 1.025,
         label = paste0("n=", format(recovered_cells, big.mark = ",", trim = TRUE)))

p <- ggplot(plot_data, aes(x = 1, y = fraction, fill = lineage_group)) +
  geom_col(width = 0.56, color = "white", linewidth = 0.3,
           position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = text_label, color = label_color),
            position = position_stack(vjust = 0.5, reverse = TRUE),
            size = 2.55, family = PLOT_FONT, fontface = "plain") +
  scale_color_identity() +
  geom_text(data = annotation,
            aes(x = x_pos, y = y_pos, label = label),
            inherit.aes = FALSE, family = PLOT_FONT, size = 2.6,
            color = "#444444", hjust = 0, vjust = 0.5) +
  facet_grid(cohort ~ SE, switch = "y") +
  scale_fill_manual(values = lineage_colors, drop = FALSE) +
  scale_y_continuous(breaks = c(0, .5, 1),
                     labels = scales::label_percent(accuracy = 1),
                     limits = c(0, 1.19), expand = expansion(mult = c(0, 0))) +
  scale_x_continuous(breaks = NULL) +
  coord_flip(clip = "off") +
  labs(x = NULL, y = "Fraction of recovered SE cells", fill = NULL) +
  theme_classic(base_family = PLOT_FONT, base_size = 8) +
  theme(
    strip.background = element_rect(fill = "#F3F4F5", color = NA),
    strip.text.x = element_text(face = "bold", size = 8),
    strip.text.y.left = element_text(angle = 0, face = "bold", size = 7),
    strip.placement = "outside",
    panel.spacing = grid::unit(2.5, "mm"),
    panel.grid.major.x = element_line(color = "#E6E6E6", linewidth = 0.25),
    axis.text.x = element_text(size = 7),
    axis.title.x = element_text(size = 7.5),
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    legend.key.size = grid::unit(3.7, "mm"),
    plot.margin = margin(3, 4, 2, 4, unit = "mm")
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

stem <- "Fig6B_scRNA_constituent_architecture_v4"
out_pdf <- file.path(fig_dir, paste0(stem, ".pdf"))
out_png <- file.path(fig_dir, paste0(stem, ".png"))
out_svg <- file.path(fig_dir, paste0(stem, ".svg"))

# Write data and QA before graphics, so these persist if a local device fails.
readr::write_tsv(plot_data, file.path(fig_dir, "Fig6B_plotdata_v4.tsv"))
readr::write_tsv(qa_check, file.path(fig_dir, "Fig6B_summary_QA_v4.tsv"))
writeLines(c(
  "Figure 6B v4 QA",
  paste0("Project root: ", project_root),
  paste0("C3 source: ", c3_file),
  paste0("C4 source: ", c4_file),
  paste0("Graphic font: ", PLOT_FONT),
  paste0("Cairo available: ", HAS_CAIRO),
  paste0("Quartz available: ", HAS_QUARTZ),
  "C3 reported fractions agree with cell counts: PASS",
  "C3 SE5=58, SE7=3614; C4 SE5=152, SE7=1065: PASS",
  "Plot is composition within recovered SE5/SE7 cells, NOT cell-type abundance.",
  "Minor SE7 lineages are grouped as Other."
), file.path(fig_dir, "Fig6B_QA_v4.txt"))

FIG_W_IN <- 108 / 25.4
FIG_H_IN <- 75 / 25.4

# ggplot2's default PDF device does not automatically recognize Arial.
# Open an explicit graphics device that supports installed system fonts.
write_pdf <- function() {
  if (HAS_CAIRO) {
    grDevices::cairo_pdf(
      filename = out_pdf, width = FIG_W_IN, height = FIG_H_IN,
      family = PLOT_FONT, bg = "white", onefile = TRUE
    )
  } else if (HAS_QUARTZ) {
    grDevices::quartz(
      type = "pdf", file = out_pdf, width = FIG_W_IN,
      height = FIG_H_IN, family = PLOT_FONT
    )
  } else {
    grDevices::pdf(
      file = out_pdf, width = FIG_W_IN, height = FIG_H_IN,
      family = "Helvetica", useDingbats = FALSE, bg = "white"
    )
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  print(p)
}

write_png <- function() {
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(
      filename = out_png, width = 108, height = 75,
      units = "mm", res = 600, background = "white"
    )
  } else if (HAS_CAIRO) {
    grDevices::png(
      filename = out_png, width = FIG_W_IN, height = FIG_H_IN,
      units = "in", res = 600, bg = "white", type = "cairo"
    )
  } else if (HAS_QUARTZ) {
    grDevices::png(
      filename = out_png, width = FIG_W_IN, height = FIG_H_IN,
      units = "in", res = 600, bg = "white", type = "quartz"
    )
  } else {
    grDevices::png(
      filename = out_png, width = FIG_W_IN, height = FIG_H_IN,
      units = "in", res = 600, bg = "white"
    )
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  print(p)
}

write_pdf()
write_png()
if (requireNamespace("svglite", quietly = TRUE)) {
  svglite::svglite(out_svg, width = FIG_W_IN, height = FIG_H_IN,
                   bg = "white")
  print(p)
  grDevices::dev.off()
}

message("Figure 6B v4 saved at: ", fig_dir)
message("PDF device: ", if (HAS_CAIRO) "Cairo" else if (HAS_QUARTZ) "Quartz" else "base PDF/Helvetica")
message("Plot data, QA, PDF and PNG were written.")
