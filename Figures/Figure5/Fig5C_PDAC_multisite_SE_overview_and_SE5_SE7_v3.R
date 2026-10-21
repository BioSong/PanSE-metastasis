#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# ============================================================
# Figure 5C
# v4 only corrects output directory; plot content and frozen result file names unchanged.
# PDAC multi-site metastasis:
#   left  = 9-SE x 3-site overview heatmap (median DeltaCLR)
#   right = patient-level DeltaCLR bars for SE5 and SE7
#
# Inputs (preferred standard paths)
#   1) results/03_MultiOrgan/PDAC_Nature2025/M7_2_cross_site_SE_remodeling/
#        M7_2_primary_to_met_deltas.tsv
#   2) results/03_MultiOrgan/PDAC_Nature2025/M7_2_cross_site_SE_remodeling/
#        M7_2_site_summary.tsv
#
# Optional user overrides
#   DELTA_FILE_OVERRIDE <- "/full/path/to/M7_2_primary_to_met_deltas.tsv"
#   SITE_SUMMARY_OVERRIDE <- "/full/path/to/M7_2_site_summary.tsv"
#
# Output
#   Figures/Figure 5/Figure 5C/
#        Fig5C_PDAC_multisite_SE_overview_and_SE5_SE7_v3.pdf
#        Fig5C_PDAC_multisite_SE_overview_and_SE5_SE7_v3.png
# ============================================================

PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
DELTA_FILE_OVERRIDE <- NULL
SITE_SUMMARY_OVERRIDE <- NULL

OUTDIR <- file.path(
  PROJECT_ROOT,
  "Figures/Figure 5/Figure 5C"
)

SITE_ORDER <- c("LiM", "LuM", "PerM")
SE_ORDER <- paste0("SE", 1:9)
SE_COLORS <- c(SE5 = "#E0A12B", SE7 = "#8F68C6")
HEAT_LOW  <- "#4C78A8"
HEAT_MID  <- "#F4F4F4"
HEAT_HIGH <- "#D86565"

# ---------- helpers ----------
trim_char <- function(x) trimws(as.character(x))

find_exact_file <- function(root, target_name) {
  hits <- list.files(root, pattern = paste0("^", gsub("\\.", "\\\\.", target_name), "$"),
                     recursive = TRUE, full.names = TRUE)
  hits <- hits[file.info(hits)$isdir %in% FALSE]
  if (length(hits) != 1) {
    stop(sprintf("Expected exactly one %s under:\n%s\nFound: %d",
                 target_name, root, length(hits)), call. = FALSE)
  }
  hits
}

pick_input <- function(override, root, target_name) {
  if (!is.null(override) && nzchar(override)) {
    if (!file.exists(override)) stop(sprintf("Override file not found: %s", override), call. = FALSE)
    return(normalizePath(override))
  }
  normalizePath(find_exact_file(root, target_name))
}

p_to_star <- function(p) {
  out <- rep("", length(p))
  out[!is.na(p) & p < 0.05]  <- "*"
  out[!is.na(p) & p < 0.01]  <- "**"
  out[!is.na(p) & p < 0.001] <- "***"
  out
}

safe_wilcox_p <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  if (all(x == 0)) return(NA_real_)
  suppressWarnings(wilcox.test(x, mu = 0, exact = FALSE)$p.value)
}

# ---------- locate inputs ----------
search_root <- file.path(PROJECT_ROOT, "results/03_MultiOrgan/PDAC_Nature2025")
delta_file <- pick_input(DELTA_FILE_OVERRIDE, search_root, "M7_2_primary_to_met_deltas.tsv")
summary_file <- tryCatch(
  pick_input(SITE_SUMMARY_OVERRIDE, search_root, "M7_2_site_summary.tsv"),
  error = function(e) NA_character_
)

cat("[INPUT] delta file:   ", delta_file, "\n", sep = "")
cat("[INPUT] summary file: ", ifelse(is.na(summary_file), "<not found; derive from delta table>", summary_file), "\n", sep = "")

# ---------- read primary-to-met delta table ----------
dt <- fread(delta_file)
setDT(dt)

req_cols <- c("AnalysisSet", "PatientID", "MetSite", paste0("DeltaCLR_SE", 1:9))
miss <- setdiff(req_cols, names(dt))
if (length(miss) > 0) {
  stop(sprintf("Delta table missing required columns: %s", paste(miss, collapse = ", ")), call. = FALSE)
}

for (cc in c("AnalysisSet", "PatientID", "MetSite")) dt[[cc]] <- trim_char(dt[[cc]])

# strict preference for main analysis set; no automatic substitution to sensitivity cohort
aset_levels <- unique(dt$AnalysisSet)
main_tag <- "Main_AllSpots"
if (!main_tag %in% aset_levels) {
  # fallback only for exact-space issues like hidden blanks or case mismatches
  idx <- which(tolower(gsub("\\s+", "", aset_levels)) == tolower(gsub("\\s+", "", main_tag)))
  if (length(idx) == 1) {
    main_tag <- aset_levels[idx]
  } else {
    stop(sprintf("Main_AllSpots not found in AnalysisSet. Available: %s",
                 paste(aset_levels, collapse = ", ")), call. = FALSE)
  }
}

main_dt <- dt[AnalysisSet == main_tag]
if (nrow(main_dt) == 0) stop("No rows retained for Main_AllSpots", call. = FALSE)

main_dt[, MetSite := factor(trim_char(MetSite), levels = SITE_ORDER)]
main_dt <- main_dt[!is.na(MetSite)]

site_n <- main_dt[, .(N = uniqueN(PatientID)), by = MetSite][order(MetSite)]
cat("[QA] patient counts by site:\n")
print(site_n)

# ---------- build 9-SE x 3-site summary for heatmap ----------
heat_dt <- NULL
if (!is.na(summary_file) && file.exists(summary_file)) {
  ss <- fread(summary_file)
  setDT(ss)
  for (cc in intersect(c("AnalysisSet", "MetSite", "Quantity"), names(ss))) ss[[cc]] <- trim_char(ss[[cc]])
  ss_main <- ss[AnalysisSet == main_tag]
  use_rows <- grepl("^BackgroundMedian_DeltaCLR_SE[1-9]$", ss_main$Quantity)
  ss_main <- ss_main[use_rows]
  if (nrow(ss_main) > 0) {
    ss_main[, SE := sub("^BackgroundMedian_DeltaCLR_", "", Quantity)]
    heat_dt <- ss_main[, .(
      MetSite = factor(MetSite, levels = SITE_ORDER),
      SE = factor(SE, levels = SE_ORDER),
      Median = as.numeric(Median),
      P = as.numeric(P),
      Positive = suppressWarnings(as.integer(Positive)),
      Negative = suppressWarnings(as.integer(Negative)),
      Zero = suppressWarnings(as.integer(Zero))
    )]
  }
}

if (is.null(heat_dt) || nrow(heat_dt) == 0) {
  cat("[INFO] deriving heatmap summary directly from delta table\n")
  long_all <- melt(
    main_dt,
    id.vars = c("PatientID", "MetSite"),
    measure.vars = paste0("DeltaCLR_SE", 1:9),
    variable.name = "Quantity",
    value.name = "DeltaCLR"
  )
  long_all[, SE := factor(sub("^DeltaCLR_", "", Quantity), levels = SE_ORDER)]
  heat_dt <- long_all[, .(
    Median = median(DeltaCLR, na.rm = TRUE),
    P = safe_wilcox_p(DeltaCLR),
    Positive = sum(DeltaCLR > 0, na.rm = TRUE),
    Negative = sum(DeltaCLR < 0, na.rm = TRUE),
    Zero = sum(DeltaCLR == 0, na.rm = TRUE)
  ), by = .(MetSite, SE)]
  heat_dt[, MetSite := factor(MetSite, levels = SITE_ORDER)]
}

heat_dt <- merge(heat_dt, site_n, by = "MetSite", all.x = TRUE)
setorder(heat_dt, SE, MetSite)
heat_dt[, star := p_to_star(P)]
heat_dt[, xlab := paste0(as.character(MetSite), "\n", "n=", N)]

lim <- max(abs(heat_dt$Median), na.rm = TRUE)
lim <- max(0.12, ceiling(lim * 20) / 20)

# ---------- patient-level SE5 / SE7 bars ----------
sel_cols <- c("PatientID", "MetSite", "DeltaCLR_SE5", "DeltaCLR_SE7")
bar_dt <- melt(
  main_dt[, ..sel_cols],
  id.vars = c("PatientID", "MetSite"),
  measure.vars = c("DeltaCLR_SE5", "DeltaCLR_SE7"),
  variable.name = "SEcol",
  value.name = "DeltaCLR"
)
bar_dt[, SE := factor(sub("^DeltaCLR_", "", SEcol), levels = c("SE5", "SE7"))]
bar_dt[, MetSite := factor(MetSite, levels = SITE_ORDER)]
bar_dt <- bar_dt[!is.na(MetSite)]

# Order patients within each site and SE by DeltaCLR
bar_dt[, PatientOrd := factor(PatientID,
                              levels = unique(PatientID[order(DeltaCLR)])),
       by = .(MetSite, SE)]

met_labels <- setNames(paste0(site_n$MetSite, "\n", "n=", site_n$N), site_n$MetSite)

max_abs_bar <- max(abs(bar_dt$DeltaCLR), na.rm = TRUE)
max_abs_bar <- max(0.35, ceiling(max_abs_bar * 10) / 10)

# ---------- plotting ----------
p_heat <- ggplot(heat_dt, aes(x = xlab, y = SE, fill = Median)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", Median)), size = 3.5, color = "black") +
  geom_text(aes(label = star), nudge_x = 0.33, nudge_y = 0.33,
            size = 4.2, color = "black") +
  scale_fill_gradient2(
    low = HEAT_LOW, mid = HEAT_MID, high = HEAT_HIGH,
    midpoint = 0, limits = c(-lim, lim), name = expression(paste("Median ", Delta, "CLR"))
  ) +
  scale_y_discrete(limits = rev(SE_ORDER)) +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 12, face = "bold"),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 11),
    plot.margin = margin(5.5, 10, 5.5, 5.5)
  ) +
  guides(fill = guide_colorbar(barwidth = 8, barheight = 0.7, title.position = "top"))

p_bar <- ggplot(bar_dt, aes(x = DeltaCLR, y = PatientOrd, fill = SE)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey65", linewidth = 0.7) +
  geom_col(width = 0.72, color = NA) +
  facet_grid(SE ~ MetSite, scales = "free_y", space = "free_y", switch = "y",
             labeller = labeller(MetSite = met_labels)) +
  scale_fill_manual(values = SE_COLORS) +
  scale_x_continuous(limits = c(-max_abs_bar, max_abs_bar), breaks = c(-0.4, -0.2, 0, 0.2, 0.4)) +
  labs(x = expression(paste(Delta, "CLR (metastasis - primary)")), y = NULL) +
  theme_bw(base_size = 13) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text.x = element_text(size = 13, face = "bold"),
    strip.text.y.left = element_text(size = 13, face = "bold", angle = 0),
    strip.placement = "outside",
    axis.text.y = element_text(size = 11),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_blank(),
    legend.position = "none",
    plot.margin = margin(5.5, 5.5, 5.5, 10)
  )

# patchwork layout
final_plot <- p_heat + p_bar + plot_layout(widths = c(1.05, 1.7))

# ---------- save ----------
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
pdf_file <- file.path(OUTDIR, "Fig5C_PDAC_multisite_SE_overview_and_SE5_SE7_v3.pdf")
png_file <- file.path(OUTDIR, "Fig5C_PDAC_multisite_SE_overview_and_SE5_SE7_v3.png")

cat("[OUTPUT] ", pdf_file, "\n", sep = "")
cat("[OUTPUT] ", png_file, "\n", sep = "")

ggsave(pdf_file, final_plot, width = 13.5, height = 6.6, units = "in", device = cairo_pdf)
ggsave(png_file, final_plot, width = 13.5, height = 6.6, units = "in", dpi = 300)

# Also print to current device when sourced interactively
print(final_plot)

