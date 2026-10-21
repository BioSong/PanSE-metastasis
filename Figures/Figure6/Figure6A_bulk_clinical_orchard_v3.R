#!/usr/bin/env Rscript
# ============================================================================
# Figure 7A | ICI response-associated spatial ecotypes
# Pan-cancer Spatial Ecotype (SE) metastasis project
# Script version: v3 (compact-panel layout) | Analysis data: frozen C2.3D
#
# Scientific content
#   - Ten independent clinical contexts, nine datasets, six cancer types
#   - 675 evaluable patients (178 responders, 497 nonresponders)
#   - Context-specific Cliff's delta for prespecified SE7 and SE5
#   - REML/Hartung-Knapp context-level pooled effects (frozen results)
#   - Six-cancer-balanced pooled effects (frozen sensitivity)
#
# Notes
#   - No re-analysis or re-fitting of meta-analysis is performed.
#   - Context dots have NO invented confidence intervals.
#   - Pooled 95% CIs come directly from C2_3D_meta_summary.tsv.
#   - Do not interpret as prospective prediction/causality.
#   - Plot input files are left untouched.
# ============================================================================

options(stringsAsFactors = FALSE)

# ---- 1 | Paths and figure settings -----------------------------------------
# Standard project convention (PanSE绘图 / PanSE绘图-V2):
#   SE_metastasis/Figures/Figure 7/Figure 7A/
# Use each panel's own PDF/PNG/plotdata/QA files in the same directory.
# If auto-location fails, set PROJECT_ROOT_OVERRIDE and/or INPUT_DIR_OVERRIDE.
PROJECT_ROOT_OVERRIDE <- NA_character_
INPUT_DIR_OVERRIDE <- NA_character_

required_inputs <- c(
  "C2_3D_context_effects_with_meta_variance.tsv",
  "C2_3D_meta_summary.tsv"
)

# Locate the running source script; also work with Rscript --file=... .
get_current_script <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(sub("^--file=", "", file_arg[[1L]]))
  }
  frames <- sys.frames()
  for (i in rev(seq_along(frames))) {
    f <- frames[[i]]$ofile
    if (!is.null(f) && length(f) == 1L && nzchar(f)) return(f)
  }
  NA_character_
}

ancestor_dirs <- function(d) {
  if (is.na(d) || !nzchar(d)) return(character())
  d <- normalizePath(d, mustWork = FALSE)
  out <- character()
  repeat {
    out <- c(out, d)
    nd <- dirname(d)
    if (identical(d, nd)) break
    d <- nd
  }
  out
}

script_path <- get_current_script()
script_dir <- if (!is.na(script_path)) dirname(normalizePath(script_path, mustWork = FALSE)) else NA_character_
if (!is.na(PROJECT_ROOT_OVERRIDE) && nzchar(PROJECT_ROOT_OVERRIDE)) {
  PROJECT_ROOT <- normalizePath(PROJECT_ROOT_OVERRIDE, mustWork = TRUE)
} else {
  search_roots <- unique(c(ancestor_dirs(getwd()), ancestor_dirs(script_dir)))
  candidates <- search_roots[basename(search_roots) == "SE_metastasis"]
  # Also accept running from a parent folder containing SE_metastasis.
  if (length(candidates) == 0L) {
    subdir_candidates <- file.path(search_roots, "SE_metastasis")
    candidates <- subdir_candidates[dir.exists(subdir_candidates)]
  }
  if (length(candidates) == 0L) {
    stop("Project root SE_metastasis not found. Set PROJECT_ROOT_OVERRIDE in section 1.")
  }
  PROJECT_ROOT <- normalizePath(candidates[[1L]], mustWork = TRUE)
}
if (basename(PROJECT_ROOT) != "SE_metastasis") {
  warning("Resolved project basename differs from SE_metastasis: ", PROJECT_ROOT)
}

input_ok <- function(d) {
  length(d) == 1L && !is.na(d) && dir.exists(d) &&
    all(file.exists(file.path(d, required_inputs)))
}
if (!is.na(INPUT_DIR_OVERRIDE) && nzchar(INPUT_DIR_OVERRIDE)) {
  INPUT_DIR <- normalizePath(INPUT_DIR_OVERRIDE, mustWork = TRUE)
  if (!input_ok(INPUT_DIR)) stop("INPUT_DIR_OVERRIDE does not contain both C2.3D frozen TSV files.")
} else {
  candidate_input_dirs <- c(
    file.path(PROJECT_ROOT, "results", "07_clinical_consequence", "C2_3D_meta_analysis"),
    file.path(PROJECT_ROOT, "results", "07_clinical_consequence", "Bulk", "C2_3D_meta_analysis"),
    file.path(PROJECT_ROOT, "results", "07_clinical_consequence"),
    file.path(PROJECT_ROOT, "07_clinical_consequence", "C2_3D_meta_analysis"),
    file.path(PROJECT_ROOT, "data", "07_clinical_consequence", "C2_3D_meta_analysis"),
    file.path(dirname(PROJECT_ROOT), "07_clinical_consequence", "C2_3D_meta_analysis")
  )
  found <- vapply(candidate_input_dirs, input_ok, logical(1))
  if (any(found)) {
    INPUT_DIR <- candidate_input_dirs[which(found)[[1L]]]
  } else {
    # A single targeted fallback within results only. No broad raw-data scan.
    rdir <- file.path(PROJECT_ROOT, "results")
    matched <- if (dir.exists(rdir)) {
      list.files(rdir, pattern = "^C2_3D_meta_summary\\.tsv$",
                 recursive = TRUE, full.names = TRUE)
    } else character()
    matched_dirs <- unique(dirname(matched))
    matched_dirs <- matched_dirs[vapply(matched_dirs, input_ok, logical(1))]
    if (length(matched_dirs) == 1L) {
      INPUT_DIR <- matched_dirs[[1L]]
    } else if (length(matched_dirs) > 1L) {
      stop("Multiple C2.3D directories found; set INPUT_DIR_OVERRIDE to the definitive one:\n",
           paste(matched_dirs, collapse = "\n"))
    } else {
      stop("C2.3D frozen input files not found. Set INPUT_DIR_OVERRIDE to the directory holding:\n  ",
           paste(required_inputs, collapse = "\n  "))
    }
  }
}
INPUT_DIR <- normalizePath(INPUT_DIR, mustWork = TRUE)
OUTPUT_DIR <- file.path(PROJECT_ROOT, "Figures", "Figure 7", "Figure 7A")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(OUTPUT_DIR))

BASE_NAME <- "Fig7A_ICI_clinical_orchard_v3"
FILE_STEM <- "Fig7A"
FIG_WIDTH_MM <- 108
FIG_HEIGHT_MM <- 77
FIG_DPI <- 600
FONT_FAMILY <- "Arial"  # Matches the established manuscript figure theme.

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Please install ggplot2: install.packages('ggplot2')")
}
# Deliberately avoid cowplot/patchwork, metafor, readr, etc. in plotting script.

# ---- 2 | Read and verify frozen source data --------------------------------
context_file <- file.path(INPUT_DIR, required_inputs[1])
meta_file <- file.path(INPUT_DIR, required_inputs[2])
context <- utils::read.delim(context_file, check.names = FALSE)
meta <- utils::read.delim(meta_file, check.names = FALSE)

needed_context <- c("context_id", "cancer", "SE", "n_responder", "n_nonresponder",
                    "cliffs_delta", "frozen_CI95_low", "frozen_CI95_high",
                    "bootstrap_variance")
needed_meta <- c("analysis", "SE", "k", "pooled_delta", "CI95_low",
                 "CI95_high", "P", "I2_pct")
stopifnot(all(needed_context %in% colnames(context)))
stopifnot(all(needed_meta %in% colnames(meta)))

context <- context[context$SE %in% c("SE7", "SE5"), , drop = FALSE]
meta <- meta[meta$SE %in% c("SE7", "SE5"), , drop = FALSE]

primary_name <- "Context-level random effects"
balanced_name <- "Cancer-balanced random effects"
meta <- meta[meta$analysis %in% c(primary_name, balanced_name), , drop = FALSE]

if (nrow(context) != 20L || nrow(meta) != 4L) {
  stop("Unexpected row counts: expected 20 context rows and 4 frozen meta rows.")
}
if (anyDuplicated(context[, c("context_id", "SE")]) ||
    anyDuplicated(meta[, c("analysis", "SE")])) {
  stop("Non-unique context_id/SE or meta-analysis/SE combinations.")
}
if (!all(table(context$SE) == 10L) ||
    !all(table(meta$SE) == 2L)) {
  stop("Both SE7 and SE5 must have exactly 10 contexts and 2 meta rows.")
}
if (length(unique(context$context_id)) != 10L ||
    length(unique(context$cancer)) != 6L) {
  stop("Expected exactly 10 clinical contexts from six cancer types.")
}
if (any(!is.finite(context$cliffs_delta)) ||
    any(!is.finite(context$bootstrap_variance)) ||
    any(context$bootstrap_variance <= 0) ||
    any(!is.finite(meta$pooled_delta)) ||
    any(!is.finite(meta$CI95_low)) ||
    any(!is.finite(meta$CI95_high))) {
  stop("Nonfinite effect / CI, or nonpositive bootstrap variance.")
}
if (any(!is.finite(context$frozen_CI95_low)) ||
    any(!is.finite(context$frozen_CI95_high)) ||
    any(context$frozen_CI95_low > context$cliffs_delta) ||
    any(context$frozen_CI95_high < context$cliffs_delta)) {
  stop("Context-level frozen effect estimates must lie within their 95% confidence intervals.")
}
if (any(meta$CI95_low > meta$pooled_delta | meta$CI95_high < meta$pooled_delta)) {
  stop("A pooled estimate is outside its frozen 95% confidence interval.")
}

# Check that unique patients are NOT double counted across SEs.
count_by_se <- aggregate(cbind(n_responder, n_nonresponder) ~ SE,
                         data = context, FUN = sum)
if (!all(count_by_se$n_responder == 178L) ||
    !all(count_by_se$n_nonresponder == 497L)) {
  stop("Patient count mismatch: expected 178 responders and 497 nonresponders PER SE.")
}

# Validate against the key frozen results independently documented in Part 7.
expected_primary <- c(SE7 = 0.358644836692457, SE5 = -0.147824714048085)
primary <- meta[meta$analysis == primary_name, , drop = FALSE]
for (se in names(expected_primary)) {
  observed <- primary$pooled_delta[primary$SE == se]
  if (length(observed) != 1L || abs(observed - expected_primary[[se]]) > 1e-8) {
    stop("Primary pooled Cliff's delta does not match the Part 7 frozen result for ", se)
  }
}

# ---- 3 | Use frozen estimates; compact-panel coordinates ------------------
# Display-only offsets avoid overlap; original numerical effects are unchanged.
# All layout positions are strictly graphical, not new analytical variables.
context_order <- c(
  "GSE78220_antiPD1", "PRJEB23709_antiPD1", "PRJEB23709_combo",
  "GSE91061_antiPD1", "GSE241876_mTNBC", "GSE176307_UC",
  "IMvigor210_UC", "PRJEB25780_GC", "GSE135222_NSCLC",
  "ORIENT2_ESCC"
)
if (!setequal(context$context_id, context_order)) {
  stop("A context identifier has changed. Check the frozen C2.3D data before plotting.")
}

# Two blocks with 3 substantive rows each, plus group headings.
context$display_y <- ifelse(context$SE == "SE7", 6.12, 3.30) +
  seq(-0.18, 0.18, length.out = 10L)[match(context$context_id, context_order)]
context$display_precision <- 1 / context$bootstrap_variance
meta$display_y <- ifelse(
  meta$SE == "SE7",
  ifelse(meta$analysis == primary_name, 5.40, 4.70),
  ifelse(meta$analysis == primary_name, 2.58, 1.88)
)
meta$display_type <- ifelse(meta$analysis == primary_name, "Primary", "Sensitivity")
meta$display_title <- ifelse(meta$analysis == primary_name,
                             "Random effects", "Cancer-balanced")
meta$stat_label <- sprintf(
  "%s  δ=%+.3f\n95%% CI [%.3f, %.3f]  P=%.4f",
  meta$display_title, meta$pooled_delta, meta$CI95_low, meta$CI95_high,
  meta$P
)

# Six stable cancer colors. Abbreviate only the displayed legend to save width.
cancer_cols <- c(
  "Melanoma" = "#4E79A7",
  "Urothelial carcinoma" = "#59A14F",
  "TNBC" = "#E15759",
  "Gastric cancer" = "#F28E2B",
  "NSCLC" = "#B07AA1",
  "ESCC" = "#76B7B2"
)
if (!setequal(names(cancer_cols), unique(context$cancer))) {
  stop("Cancer identities have changed; review cancer_cols before plotting.")
}
context$cancer <- factor(context$cancer, levels = names(cancer_cols))

# Export exactly the frozen source statistics + figure-only layout variables.
context_plotdata_file <- file.path(OUTPUT_DIR, "Fig7A_context_plotdata_v3.tsv")
meta_plotdata_file <- file.path(OUTPUT_DIR, "Fig7A_meta_plotdata_v3.tsv")
utils::write.table(context, context_plotdata_file, sep = "\t", quote = FALSE, row.names = FALSE)
utils::write.table(meta, meta_plotdata_file, sep = "\t", quote = FALSE, row.names = FALSE)

context_long <- data.frame(
  panel = "7A", element = "Context", SE = as.character(context$SE),
  id = context$context_id, cancer = as.character(context$cancer),
  n_responder = context$n_responder, n_nonresponder = context$n_nonresponder,
  estimate = context$cliffs_delta,
  CI95_low = context$frozen_CI95_low, CI95_high = context$frozen_CI95_high,
  P = NA_real_, I2_pct = NA_real_,
  display_y = context$display_y, display_precision = context$display_precision,
  stringsAsFactors = FALSE
)
meta_long <- data.frame(
  panel = "7A", element = meta$display_type, SE = as.character(meta$SE),
  id = meta$analysis, cancer = "", n_responder = NA_integer_,
  n_nonresponder = NA_integer_, estimate = meta$pooled_delta,
  CI95_low = meta$CI95_low, CI95_high = meta$CI95_high,
  P = meta$P, I2_pct = meta$I2_pct,
  display_y = meta$display_y, display_precision = NA_real_,
  stringsAsFactors = FALSE
)
plotdata <- rbind(context_long, meta_long)
utils::write.table(plotdata, file.path(OUTPUT_DIR, "Fig7A_plotdata_v3.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

# ---- 4 | Compact orchard, moved summary texts into unused LEFT margin ------
# Layout fits a ~108 mm manuscript panel, rather than taking the full 180 mm.
# Left column = row names and 95% CI/P annotations.
# Right column = context points and pooled diamonds/CI intervals.
# No new meta-analysis, inference, or context-level tests.
library(ggplot2)

left_edge <- -1.62
right_edge <- 0.91

headers <- data.frame(
  x = left_edge,
  y = c(6.79, 3.97),
  label = c("SE7  Response-associated", "SE5  Resistance-associated")
)
context_labels <- data.frame(
  x = left_edge,
  y = c(6.12, 3.30),
  label = c("Clinical contexts", "Clinical contexts")
)
# Color legend intentionally placed on two lines, for a 108-mm panel.
short_labels <- c("Melanoma", "Urothelial", "TNBC", "Gastric", "NSCLC", "ESCC")

plot <- ggplot() +
  # Reference grid belongs to EFFECT area only.
  annotate("segment", x = -0.5, xend = -0.5, y = 1.54, yend = 6.40,
           linewidth = 0.22, colour = "#E7E8E9") +
  annotate("segment", x = 0.5, xend = 0.5, y = 1.54, yend = 6.40,
           linewidth = 0.22, colour = "#E7E8E9") +
  annotate("segment", x = 0, xend = 0, y = 1.54, yend = 6.40,
           linewidth = 0.33, linetype = "22", colour = "#96999C") +
  annotate("segment", x = left_edge, xend = right_edge, y = 4.22, yend = 4.22,
           linewidth = 0.24, colour = "#E1E1E1") +
  # Real clinical-context Cliff's delta (only points; individual CIs are
  # retained in exported plotdata, and can be placed in Supplementary forest).
  geom_point(data = context,
             aes(x = cliffs_delta, y = display_y,
                 fill = cancer, size = display_precision),
             shape = 21, colour = "#3D3D3D", stroke = 0.20, alpha = 0.96) +
  # Meta-analysis intervals are the frozen source numbers.
  geom_segment(data = meta,
               aes(x = CI95_low, xend = CI95_high,
                   y = display_y, yend = display_y),
               linewidth = 0.85, colour = "#3D3D3D", lineend = "round") +
  geom_point(data = meta[meta$display_type == "Primary", , drop = FALSE],
             aes(x = pooled_delta, y = display_y),
             shape = 23, size = 2.10, stroke = 0.52,
             fill = "#222222", colour = "#222222") +
  geom_point(data = meta[meta$display_type == "Sensitivity", , drop = FALSE],
             aes(x = pooled_delta, y = display_y),
             shape = 23, size = 2.05, stroke = 0.60,
             fill = "white", colour = "#555555") +
  # Both annotations are in formerly wasted LEFT space: no right stats strip.
  geom_text(data = meta,
            aes(x = left_edge, y = display_y, label = stat_label),
            family = FONT_FAMILY, size = 2.12, lineheight = 1.08,
            colour = "#323232", hjust = 0, vjust = 0.5) +
  geom_text(data = headers,
            aes(x = x, y = y, label = label),
            family = FONT_FAMILY, size = 2.65,
            fontface = "bold", colour = "#222222", hjust = 0) +
  geom_text(data = context_labels,
            aes(x = x, y = y, label = label),
            family = FONT_FAMILY, size = 2.21,
            colour = "#555555", hjust = 0) +
  annotate("text", x = right_edge, y = 6.79,
           label = "10 contexts  |  6 cancers  |  n = 675",
           family = FONT_FAMILY, colour = "#626262",
           size = 1.93, hjust = 1) +
  scale_fill_manual(values = cancer_cols, name = NULL, drop = FALSE,
                    labels = short_labels,
                    guide = guide_legend(nrow = 2, byrow = TRUE,
                      override.aes = list(size = 2.15, shape = 21,
                                          colour = "#3D3D3D"))) +
  scale_size_continuous(range = c(1.28, 2.35), guide = "none") +
  scale_x_continuous(limits = c(-1.66, 0.94),
                     breaks = c(-0.5, 0, 0.5),
                     labels = c("−0.5", "0", "+0.5"),
                     expand = expansion(mult = 0)) +
  scale_y_continuous(limits = c(1.48, 7.08), expand = expansion(mult = 0)) +
  labs(x = "Cliff's δ  (positive = higher in responders)", y = NULL) +
  coord_cartesian(clip = "off") +
  theme_classic(base_family = FONT_FAMILY, base_size = 7.0) +
  theme(
    panel.border = element_blank(),
    axis.line.x = element_line(linewidth = 0.28, colour = "#777777"),
    axis.line.y = element_blank(),
    axis.ticks.x = element_line(linewidth = 0.28, colour = "#777777"),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 6.0, colour = "#444444",
                               margin = margin(t = 1, unit = "pt")),
    axis.title.x = element_text(size = 6.6, colour = "#222222",
                                margin = margin(t = 2, unit = "pt")),
    legend.position = "bottom",
    legend.text = element_text(size = 5.7),
    legend.key.width = grid::unit(3.8, "mm"),
    legend.key.height = grid::unit(2.9, "mm"),
    legend.spacing.x = grid::unit(1.0, "mm"),
    legend.box.margin = margin(t = -1, unit = "mm"),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(1.5, 1.8, 1.0, 1.8, unit = "mm")
  )

# ---- 5 | Export figure and validation record -------------------------------
output_base <- file.path(OUTPUT_DIR, BASE_NAME)
fig_width_in <- FIG_WIDTH_MM / 25.4
fig_height_in <- FIG_HEIGHT_MM / 25.4

# Use Cairo vector PDF when available; fall back to base PDF otherwise.
if (capabilities("cairo")) {
  ggsave(filename = paste0(output_base, ".pdf"), plot = plot,
         width = fig_width_in, height = fig_height_in,
         units = "in", device = grDevices::cairo_pdf, bg = "white")
} else {
  warning("R Cairo unavailable; writing base vector PDF instead.")
  ggsave(filename = paste0(output_base, ".pdf"), plot = plot,
         width = fig_width_in, height = fig_height_in,
         units = "in", device = "pdf", bg = "white")
}

if (requireNamespace("ragg", quietly = TRUE)) {
  ggsave(filename = paste0(output_base, ".png"), plot = plot,
         width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM,
         units = "mm", dpi = FIG_DPI, device = ragg::agg_png, bg = "white")
} else {
  ggsave(filename = paste0(output_base, ".png"), plot = plot,
         width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM,
         units = "mm", dpi = FIG_DPI, device = "png", bg = "white")
}

if (requireNamespace("svglite", quietly = TRUE)) {
  ggsave(filename = paste0(output_base, ".svg"), plot = plot,
         width = fig_width_in, height = fig_height_in,
         units = "in", device = svglite::svglite, bg = "white")
} else {
  message("Optional package svglite not installed; SVG skipped (PDF and PNG saved).")
}

primary <- meta[meta$analysis == primary_name, , drop = FALSE]
balanced <- meta[meta$analysis == balanced_name, , drop = FALSE]
qa_lines <- c(
  "Figure 7A | Frozen C2.3D plot-only QA",
  paste0("Input directory: ", INPUT_DIR),
  paste0("Context rows: ", nrow(context)),
  paste0("Unique contexts: ", length(unique(context$context_id))),
  paste0("Cancer types: ", length(unique(context$cancer))),
  "Evaluable patients: 675 (178 R, 497 NR; counted once per SE)",
  "Positive Cliff's delta = larger ecotype abundance among responders.",
  "Context point size = inverse bootstrap sampling variance.",
  "Black diamond = 10-context REML/HK pooled estimate; whisker = frozen 95% CI.",
  "White diamond = 6-cancer-balanced REML/HK sensitivity; whisker = frozen 95% CI.",
  "No prediction interval or per-context P value was added.",
  "",
  "Pooled effect audit:",
  paste(capture.output(print(meta[, c("SE", "analysis", "k", "pooled_delta",
                                     "CI95_low", "CI95_high", "P", "I2_pct")],
                             row.names = FALSE)), collapse = "\n"),
  "",
  "Output PDFs and PNGs are derived from exactly the above frozen tables."
)
writeLines(qa_lines, con = file.path(OUTPUT_DIR, "Fig7A_QA_v3.txt"))

# Tabular QA: every numerical/scientific claim on the figure has an audit row.
qa <- data.frame(
  item = c("Contexts", "Cancer types", "Responders", "Nonresponders",
           "Patients total", "SE7 positive contexts", "SE5 negative contexts",
           "SE7 pooled context delta", "SE5 pooled context delta",
           "SE7 pooled cancer-balanced delta", "SE5 pooled cancer-balanced delta"),
  observed = c(length(unique(context$context_id)), length(unique(context$cancer)),
    sum(context$n_responder[context$SE == "SE7"]),
    sum(context$n_nonresponder[context$SE == "SE7"]),
    sum(context$n_responder[context$SE == "SE7"]) +
      sum(context$n_nonresponder[context$SE == "SE7"]),
    sum(context$cliffs_delta[context$SE == "SE7"] > 0),
    sum(context$cliffs_delta[context$SE == "SE5"] < 0),
    primary$pooled_delta[primary$SE == "SE7"],
    primary$pooled_delta[primary$SE == "SE5"],
    balanced$pooled_delta[balanced$SE == "SE7"],
    balanced$pooled_delta[balanced$SE == "SE5"]),
  expected = c(10, 6, 178, 497, 675, 9, 7,
               0.358644836692457, -0.147824714048085,
               0.412614739096231, -0.156787091609279),
  stringsAsFactors = FALSE
)
qa$pass <- abs(qa$observed - qa$expected) < 1e-8
if (!all(qa$pass)) stop("Figure7A QA checks failed; inspect frozen C2.3D inputs.")
utils::write.table(qa, file.path(OUTPUT_DIR, "Fig7A_summary_QA_v3.tsv"),
                   sep = "\t", quote = FALSE, row.names = FALSE)


cat("\nFigure 7A completed.\n")
cat("  Input:  ", INPUT_DIR, "\n", sep = "")
cat("  Output: ", OUTPUT_DIR, "\n", sep = "")
cat("  Files:  ", BASE_NAME, ".pdf/.png", if (requireNamespace("svglite", quietly = TRUE)) "/.svg" else "", "\n", sep = "")
cat("  Data:   Fig7A_plotdata_v3.tsv, Fig7A_context_plotdata_v3.tsv, Fig7A_meta_plotdata_v3.tsv\n")
cat("  QA:     Fig7A_summary_QA_v3.tsv, Fig7A_QA_v3.txt\n")
