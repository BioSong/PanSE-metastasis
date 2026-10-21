#!/usr/bin/env Rscript

# =============================================================================
# M1_7_finalize_and_plot_Figure1ABC_v4.R
#
# PURPOSE
#   1) Finalize Figure 1C using patient-equal aggregation
#   2) Redraw Figure 1 panels with revised designs:
#        Figure 1A  annotated concentric cohort wheel
#        Figure 1B  downsampled UMAP (kept)
#        Figure 1C  horizontal 100% stacked bar plot (replacing heatmap)
#
# IMPORTANT
#   - Output file locations and names are intentionally kept the same as before
#     so rerunning this script will overwrite the old draft figures.
#   - This script does not rerun upstream biological analysis.
# =============================================================================

# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"
in_dir <- file.path(project_dir, "results", "01_panCancer_LM", "Figure1_data")
out_dir <- file.path(in_dir, "final")
report_dir <- file.path(project_dir, "reports")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)

report_file <- file.path(report_dir, "M1_7_finalize_and_plot_Figure1ABC_report.txt")

cancer_order <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET",
  "HCC", "ICC", "Normal"
)

metastatic_origin_cancers <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

status_order <- c("PT", "HM", "PN", "NT")
se_levels <- paste0("SE", 1:9)
lineage_levels <- c(
  "B", "Plasma",
  "CD4T", "CD8T", "NK",
  "DC", "Macrophage",
  "Fibroblast", "Endothelial",
  "NonSE/Other"
)

# Palettes
cancer_cols <- c(
  CRC = "#2E86AB",
  PDAC = "#F18F01",
  GC = "#A23B72",
  UVM = "#6A4C93",
  LUAD = "#3D9970",
  TNBC = "#C44E52",
  PNET = "#8C6D31",
  SINET = "#4C78A8",
  HCC = "#4F772D",
  ICC = "#8E6C88",
  Normal = "#7A7A7A"
)

status_cols <- c(
  PT = "#5B7DB1",
  HM = "#D95F5F",
  PN = "#74A57F",
  NT = "#B7B7B7"
)

lineage_cols <- c(
  B = "#4C78A8",
  Plasma = "#9ECAE1",
  CD4T = "#F58518",
  CD8T = "#54A24B",
  NK = "#E45756",
  DC = "#B279A2",
  Macrophage = "#8C564B",
  Fibroblast = "#ECA82C",
  Endothelial = "#72B7B2",
  "NonSE/Other" = "#D0D0D0"
)

se_cols <- c(
  SE1 = "#4E79A7",
  SE2 = "#F28E2B",
  SE3 = "#E15759",
  SE4 = "#76B7B2",
  SE5 = "#59A14F",
  SE6 = "#EDC948",
  SE7 = "#B07AA1",
  SE8 = "#FF9DA7",
  SE9 = "#9C755F"
)

# Ring layout for Figure 1A
ring_y <- list(
  tumor   = c(0.35, 1.05),
  status  = c(1.15, 1.85),
  sample  = c(1.95, 2.55),
  patient = c(2.65, 3.25),
  cell    = c(3.35, 3.95),
  label_line = c(4.05, 4.30),
  label_text = 4.55,
  ymax = 4.85
)

# -----------------------------------------------------------------------------
# 1. PACKAGES
# -----------------------------------------------------------------------------

required_pkgs <- c("data.table", "ggplot2", "scales")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_pkgs) > 0) {
  stop("Missing package(s): ", paste(missing_pkgs, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

patchwork_available <- requireNamespace("patchwork", quietly = TRUE)
if (patchwork_available) {
  suppressPackageStartupMessages(library(patchwork))
}

msg <- function(...) cat(paste0(...), "\n")

save_plot <- function(plot, pdf_file, png_file, width, height, dpi = 320, bg = "white") {
  ggsave(pdf_file, plot = plot, width = width, height = height, bg = bg, useDingbats = FALSE)
  ggsave(png_file, plot = plot, width = width, height = height, dpi = dpi, bg = bg)
}

collapse_unique <- function(x) {
  x <- unique(as.character(x[!is.na(x)]))
  x <- x[nzchar(x)]
  if (length(x) == 0) return(NA_character_)
  paste(sort(x), collapse = ";")
}

text_angle_upright <- function(mid_deg) {
  ang <- 90 - mid_deg
  ang[ang < -90] <- ang[ang < -90] + 180
  ang
}

text_hjust_upright <- function(mid_deg) {
  ang <- 90 - mid_deg
  ifelse(ang < -90, 1, 0)
}

kfmt <- function(x) {
  ifelse(x >= 1000,
         paste0(format(round(x / 1000, 1), trim = TRUE, scientific = FALSE), "k"),
         as.character(x))
}

# -----------------------------------------------------------------------------
# 2. INPUTS
# -----------------------------------------------------------------------------

sample_tbl_file <- file.path(in_dir, "Fig1A_cohort_wheel_sample_table.tsv")
cancer_tbl_file <- file.path(in_dir, "Fig1A_cohort_wheel_cancer_summary.tsv")
pair_tbl_file <- file.path(in_dir, "Fig1A_cohort_wheel_pair_connectors.tsv")
umap_tbl_file <- file.path(in_dir, "Fig1B_UMAP_downsample_30000.tsv.gz")
lineage_count_file <- file.path(in_dir, "Fig1B_full_lineage_counts.tsv")
sample_se_file <- file.path(in_dir, "Fig1C_sample_SE_composition.tsv")

for (p in c(sample_tbl_file, cancer_tbl_file, pair_tbl_file, umap_tbl_file, lineage_count_file, sample_se_file)) {
  if (!file.exists(p)) stop("Required input not found: ", p)
}

msg("Reading Figure 1 plotting inputs ...")
sample_tbl <- fread(sample_tbl_file)
cancer_tbl <- fread(cancer_tbl_file)
pair_tbl <- fread(pair_tbl_file)
umap_tbl <- fread(umap_tbl_file)
lineage_count_tbl <- fread(lineage_count_file)
sample_se <- fread(sample_se_file)

# -----------------------------------------------------------------------------
# 3. FIGURE 1C FINALIZATION: patient-equal aggregation
# -----------------------------------------------------------------------------

msg("Finalizing Figure 1C with patient-equal aggregation ...")

patient_se <- sample_se[
  ,
  .(
    PatientFraction = mean(Fraction_amongRecoveredSE, na.rm = TRUE),
    PatientRecoveryPct = mean(RecoveryPctAmongEligible, na.rm = TRUE),
    nSamplesPatientStatus = uniqueN(SampleID),
    SampleIDs = collapse_unique(SampleID)
  ),
  by = .(CancerType, PatientID, TissueSite, DiseaseStatus, SE)
]

main_patient_se <- rbindlist(list(
  patient_se[
    CancerType %in% metastatic_origin_cancers &
      DiseaseStatus %in% c("PT", "HM")
  ][, DisplayGroup := paste(CancerType, DiseaseStatus, sep = "_")],
  patient_se[
    CancerType %in% c("HCC", "ICC") &
      DiseaseStatus %in% c("PT", "PN")
  ][, DisplayGroup := paste(CancerType, DiseaseStatus, sep = "_")],
  patient_se[
    CancerType == "Normal" &
      TissueSite == "Liver" &
      DiseaseStatus == "NT"
  ][, DisplayGroup := "HealthyLiver_NT"]
), use.names = TRUE, fill = TRUE)

main_group_order <- c(
  as.vector(rbind(
    paste0(metastatic_origin_cancers, "_PT"),
    paste0(metastatic_origin_cancers, "_HM")
  )),
  "HCC_PT", "HCC_PN",
  "ICC_PT", "ICC_PN",
  "HealthyLiver_NT"
)

group_se_long <- main_patient_se[
  ,
  .(
    MeanFraction = mean(PatientFraction, na.rm = TRUE),
    MedianFraction = median(PatientFraction, na.rm = TRUE),
    SDFraction = sd(PatientFraction, na.rm = TRUE),
    nPatients = uniqueN(PatientID),
    MeanRecoveryPct = mean(PatientRecoveryPct, na.rm = TRUE)
  ),
  by = .(DisplayGroup, CancerType, DiseaseStatus, SE)
]

display_counts <- unique(
  main_patient_se[
    ,
    .(
      DisplayGroup, CancerType, DiseaseStatus,
      PatientID, nSamplesPatientStatus
    )
  ]
)[
  ,
  .(
    nSamples = sum(nSamplesPatientStatus),
    nPatients_check = uniqueN(PatientID)
  ),
  by = .(DisplayGroup, CancerType, DiseaseStatus)
]

group_se_long <- merge(
  group_se_long,
  display_counts,
  by = c("DisplayGroup", "CancerType", "DiseaseStatus"),
  all.x = TRUE,
  sort = FALSE
)

if (any(group_se_long$nPatients != group_se_long$nPatients_check, na.rm = TRUE)) {
  stop("Patient-count mismatch after adding display-group sample counts.")
}
group_se_long[, nPatients_check := NULL]

group_se_long[, DisplayOrder := match(DisplayGroup, main_group_order)]
group_se_long[, SEOrder := match(SE, se_levels)]
setorder(group_se_long, DisplayOrder, SEOrder)

display_label_map <- unique(group_se_long[, .(DisplayGroup, CancerType, DiseaseStatus, nSamples, nPatients)])
display_label_map[
  ,
  DisplayLabel := fifelse(
    DisplayGroup == "HealthyLiver_NT",
    sprintf("HealthyLiver_NT (p=%d, s=%d)", nPatients, nSamples),
    sprintf("%s_%s (p=%d, s=%d)", CancerType, DiseaseStatus, nPatients, nSamples)
  )
]

group_se_long <- merge(
  group_se_long,
  display_label_map[, .(DisplayGroup, DisplayLabel)],
  by = "DisplayGroup",
  all.x = TRUE,
  sort = FALSE
)

group_se_wide <- dcast(
  group_se_long,
  DisplayGroup + DisplayLabel + CancerType + DiseaseStatus + nSamples + nPatients + MeanRecoveryPct ~ SE,
  value.var = "MeanFraction"
)
group_se_wide[, DisplayOrder := match(DisplayGroup, main_group_order)]
setorder(group_se_wide, DisplayOrder)

final_fig1c_long_file <- file.path(out_dir, "Fig1C_group_SE_landscape_patientEqual_long.tsv")
final_fig1c_wide_file <- file.path(out_dir, "Fig1C_group_SE_landscape_patientEqual_matrix.tsv")
final_patient_file <- file.path(out_dir, "Fig1C_patient_level_SE_composition.tsv")

fwrite(patient_se, final_patient_file, sep = "\t", quote = FALSE, na = "NA")
fwrite(group_se_long, final_fig1c_long_file, sep = "\t", quote = FALSE, na = "NA")
fwrite(group_se_wide, final_fig1c_wide_file, sep = "\t", quote = FALSE, na = "NA")

# -----------------------------------------------------------------------------
# 4. FIGURE 1A: Annotated concentric cohort wheel
# -----------------------------------------------------------------------------

msg("Plotting revised Figure 1A cohort wheel ...")

# Use angular geometry already prepared in M1_6.
sample_tbl[, x_start := ThetaStartDeg]
sample_tbl[, x_end := ThetaEndDeg]
sample_tbl[, x_mid := ThetaMidDeg]

sample_tbl[, CancerType := factor(CancerType, levels = cancer_order)]
sample_tbl[, DiseaseStatus := factor(DiseaseStatus, levels = status_order)]

# Cancer sectors
# CancerType is already supplied by `by = CancerType`; do not repeat it
# inside .(), otherwise data.table creates duplicated column names.
cancer_plot <- sample_tbl[
  ,
  .(
    x_start = min(x_start),
    x_end = max(x_end),
    x_mid = mean(c(min(x_start), max(x_end)))
  ),
  by = CancerType
]

cancer_plot <- merge(
  cancer_plot,
  cancer_tbl[, .(CancerType, nPatients, nSamples, nCells, CohortClass)],
  by = "CancerType",
  all.x = TRUE,
  sort = FALSE
)

cancer_plot[, angle := text_angle_upright(x_mid)]
cancer_plot[, hjust := text_hjust_upright(x_mid)]
cancer_plot[, cancer_label := as.character(CancerType)]
cancer_plot[, sample_label := paste0("s=", nSamples)]
cancer_plot[, patient_label := paste0("p=", nPatients)]
cancer_plot[, cell_label := paste0("c=", kfmt(nCells))]

# Disease-status sectors
status_plot <- sample_tbl[
  ,
  .(
    x_start = min(x_start),
    x_end = max(x_end),
    x_mid = mean(c(min(x_start), max(x_end))),
    nSamples = uniqueN(SampleID)
  ),
  by = .(CancerType, DiseaseStatus)
]
status_plot <- status_plot[!is.na(DiseaseStatus)]
status_plot[, angle := text_angle_upright(x_mid)]
status_plot[, hjust := text_hjust_upright(x_mid)]
status_plot[, status_label := paste0(as.character(DiseaseStatus), "\n", "s=", nSamples)]

# Radial label lines for cancer names
label_lines <- copy(cancer_plot)[
  ,
  .(
    x = x_mid,
    xend = x_mid,
    y = ring_y$label_line[1],
    yend = ring_y$label_line[2],
    cancer_label,
    angle,
    hjust
  )
]
label_text <- copy(cancer_plot)[
  ,
  .(
    x = x_mid,
    y = ring_y$label_text,
    label = cancer_label,
    angle,
    hjust
  )
]

# Neutral fills for information rings
ring_fill_samples <- "#F2F2F2"
ring_fill_patients <- "#E7E7E7"
ring_fill_cells <- "#DCDCDC"

fig1a <- ggplot() +
  # Ring 1: tumor type
  geom_rect(
    data = cancer_plot,
    aes(xmin = x_start, xmax = x_end, ymin = ring_y$tumor[1], ymax = ring_y$tumor[2], fill = CancerType),
    color = "white", linewidth = 0.5
  ) +
  # Ring 2: disease status
  geom_rect(
    data = status_plot,
    aes(xmin = x_start, xmax = x_end, ymin = ring_y$status[1], ymax = ring_y$status[2], fill = DiseaseStatus),
    color = "white", linewidth = 0.45
  ) +
  # Ring 3: sample counts
  geom_rect(
    data = cancer_plot,
    aes(xmin = x_start, xmax = x_end, ymin = ring_y$sample[1], ymax = ring_y$sample[2]),
    fill = ring_fill_samples, color = "white", linewidth = 0.5
  ) +
  # Ring 4: patient counts
  geom_rect(
    data = cancer_plot,
    aes(xmin = x_start, xmax = x_end, ymin = ring_y$patient[1], ymax = ring_y$patient[2]),
    fill = ring_fill_patients, color = "white", linewidth = 0.5
  ) +
  # Ring 5: cell counts
  geom_rect(
    data = cancer_plot,
    aes(xmin = x_start, xmax = x_end, ymin = ring_y$cell[1], ymax = ring_y$cell[2]),
    fill = ring_fill_cells, color = "white", linewidth = 0.5
  ) +
  # Center white disc
  annotate("rect", xmin = 0, xmax = 360, ymin = 0, ymax = ring_y$tumor[1] - 0.05, fill = "white", color = NA) +
  # Labels inside rings
  geom_text(
    data = status_plot,
    aes(x = x_mid, y = mean(ring_y$status), label = status_label, angle = angle, hjust = hjust),
    size = 2.5, lineheight = 0.9, color = "black"
  ) +
  geom_text(
    data = cancer_plot,
    aes(x = x_mid, y = mean(ring_y$sample), label = sample_label, angle = angle, hjust = hjust),
    size = 2.7, color = "black"
  ) +
  geom_text(
    data = cancer_plot,
    aes(x = x_mid, y = mean(ring_y$patient), label = patient_label, angle = angle, hjust = hjust),
    size = 2.7, color = "black"
  ) +
  geom_text(
    data = cancer_plot,
    aes(x = x_mid, y = mean(ring_y$cell), label = cell_label, angle = angle, hjust = hjust),
    size = 2.7, color = "black"
  ) +
  # External cancer labels
  geom_segment(
    data = label_lines,
    aes(x = x, xend = xend, y = y, yend = yend),
    linewidth = 0.35, color = "#6B6B6B"
  ) +
  geom_text(
    data = label_text,
    aes(x = x, y = y, label = label, angle = angle, hjust = hjust),
    size = 2.9, fontface = "bold"
  ) +
  # Ring meaning labels
  annotate("text", x = 15, y = mean(ring_y$cell), label = "Cells", size = 3.0, fontface = "bold") +
  annotate("text", x = 15, y = mean(ring_y$patient), label = "Patients", size = 3.0, fontface = "bold") +
  annotate("text", x = 15, y = mean(ring_y$sample), label = "Samples", size = 3.0, fontface = "bold") +
  annotate("text", x = 15, y = mean(ring_y$status), label = "Status", size = 3.0, fontface = "bold") +
  annotate("text", x = 15, y = mean(ring_y$tumor), label = "Tumor type", size = 3.0, fontface = "bold") +
  # Center summary
  annotate(
    "label",
    x = 0, y = 0.02,
    label = paste0(
      "Pan-cancer liver metastasis atlas\n",
      "75 patients | 100 samples\n",
      "460,337 cells\n",
      "12 paired PT–HM patients"
    ),
    size = 3.3, label.size = 0.2, fill = "white", lineheight = 1.02
  ) +
  # Short legend cue for status colors
  annotate("label",
           x = 178, y = ring_y$label_text + 0.05,
           label = "Status colors: PT (blue), HM (red), PN (green), NT (grey)",
           size = 2.8, label.size = 0.15, fill = "white") +
  coord_polar(theta = "x", start = -pi/2, clip = "off") +
  xlim(0, 360) +
  ylim(0, ring_y$ymax) +
  scale_fill_manual(values = c(cancer_cols, status_cols), guide = "none") +
  theme_void(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 10.5, hjust = 0.5),
    plot.margin = margin(12, 12, 12, 12)
  ) +
  labs(
    title = "Figure 1A. Pan-cancer cohort architecture",
    subtitle = "Concentric rings summarize tumor type, disease status, and cohort size metrics."
  )

fig1a_pdf <- file.path(out_dir, "Figure1A_cohort_wheel_draft.pdf")
fig1a_png <- file.path(out_dir, "Figure1A_cohort_wheel_draft.png")
save_plot(fig1a, fig1a_pdf, fig1a_png, width = 10.8, height = 10.0, dpi = 360)

# -----------------------------------------------------------------------------
# 5. FIGURE 1B: Downsampled UMAP (kept)
# -----------------------------------------------------------------------------

msg("Plotting Figure 1B UMAP ...")

umap_tbl[, PlotCellType := factor(PlotCellType, levels = lineage_levels)]
lineage_count_tbl[, PlotCellType := factor(PlotCellType, levels = lineage_levels)]
lineage_count_tbl <- lineage_count_tbl[order(match(PlotCellType, lineage_levels))]

se_eligible_n <- lineage_count_tbl[PlotCellType != "NonSE/Other", sum(nCells)]
total_n <- lineage_count_tbl[, sum(nCells)]
umap_note <- sprintf(
  "30,000 cells shown; %s / %s cells are Spatial EcoTyper-eligible (%.1f%%).",
  format(se_eligible_n, big.mark = ","),
  format(total_n, big.mark = ","),
  100 * se_eligible_n / total_n
)

umap_nonse <- umap_tbl[PlotCellType == "NonSE/Other"]
umap_se <- umap_tbl[PlotCellType != "NonSE/Other"]

fig1b <- ggplot() +
  geom_point(
    data = umap_nonse,
    aes(x = UMAP_1, y = UMAP_2),
    color = lineage_cols["NonSE/Other"],
    size = 0.18, alpha = 0.28
  ) +
  geom_point(
    data = umap_se,
    aes(x = UMAP_1, y = UMAP_2, color = PlotCellType),
    size = 0.25, alpha = 0.82
  ) +
  scale_color_manual(values = lineage_cols[names(lineage_cols) != "NonSE/Other"], drop = FALSE) +
  guides(color = guide_legend(override.aes = list(size = 2.8, alpha = 1))) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_blank(),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10.5),
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 9)
  ) +
  labs(
    title = "Figure 1B. Downsampled single-cell landscape of Spatial EcoTyper-relevant lineages",
    subtitle = umap_note,
    x = "UMAP 1",
    y = "UMAP 2"
  )

fig1b_pdf <- file.path(out_dir, "Figure1B_UMAP_draft.pdf")
fig1b_png <- file.path(out_dir, "Figure1B_UMAP_draft.png")
save_plot(fig1b, fig1b_pdf, fig1b_png, width = 9.6, height = 7.2, dpi = 360)

# -----------------------------------------------------------------------------
# 6. FIGURE 1C: Horizontal 100% stacked bar plot
# -----------------------------------------------------------------------------

msg("Plotting revised Figure 1C stacked composition plot ...")

plot_c <- copy(group_se_long)
plot_c[, SE := factor(SE, levels = se_levels)]

panel_map <- data.table(
  DisplayGroup = main_group_order,
  Panel = c(
    rep("Metastatic-origin cohorts", 16),
    rep("Liver / reference cohorts", 5)
  )
)

plot_c <- merge(plot_c, panel_map, by = "DisplayGroup", all.x = TRUE, sort = FALSE)
display_label_map <- unique(plot_c[, .(DisplayGroup, DisplayLabel, Panel)])
display_label_map[, DisplayOrder := match(DisplayGroup, main_group_order)]

# Reverse within whole figure so top starts with CRC_PT
display_levels <- rev(display_label_map[order(DisplayOrder), DisplayLabel])
plot_c[, DisplayLabel := factor(DisplayLabel, levels = display_levels)]
plot_c[, MeanFraction := pmax(0, MeanFraction)]

fig1c <- ggplot(plot_c, aes(x = MeanFraction, y = DisplayLabel, fill = SE)) +
  geom_col(width = 0.78, color = "white", linewidth = 0.22) +
  facet_grid(Panel ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = se_cols, name = "Spatial ecotype") +
  scale_x_continuous(
    labels = percent_format(accuracy = 1),
    breaks = c(0, 0.25, 0.50, 0.75, 1.00),
    expand = c(0, 0)
  ) +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "#F2F2F2", color = "#D9D9D9"),
    strip.text = element_text(face = "bold", size = 10),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "#E6E6E6", linewidth = 0.35),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    axis.title.y = element_blank(),
    axis.title.x = element_text(size = 11),
    axis.text.y = element_text(size = 9),
    axis.text.x = element_text(size = 9),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10.5)
  ) +
  labs(
    title = "Figure 1C. Pan-cancer spatial ecotype landscape",
    subtitle = "Patient-equal aggregation. Each bar shows the SE1–SE9 composition among final recovered SE cells.",
    x = "Composition among recovered SE cells"
  )

fig1c_pdf <- file.path(out_dir, "Figure1C_SE_landscape_patientEqual_draft.pdf")
fig1c_png <- file.path(out_dir, "Figure1C_SE_landscape_patientEqual_draft.png")
save_plot(fig1c, fig1c_pdf, fig1c_png, width = 10.4, height = 8.8, dpi = 360)

# -----------------------------------------------------------------------------
# 7. OPTIONAL COMBINED MULTIPANEL FIGURE
# -----------------------------------------------------------------------------

combined_created <- FALSE
combined_pdf <- file.path(out_dir, "Figure1ABC_draft_combined.pdf")
combined_png <- file.path(out_dir, "Figure1ABC_draft_combined.png")

if (patchwork_available) {
  msg("patchwork detected; creating combined Figure1ABC ...")
  combined_plot <- (fig1a | fig1b) / fig1c +
    plot_layout(heights = c(1, 1.05), widths = c(1.08, 1)) +
    plot_annotation(
      title = "Figure 1. Pan-cancer cohort, single-cell landscape, and spatial ecotype overview",
      theme = theme(plot.title = element_text(face = "bold", size = 15, hjust = 0.5))
    )
  save_plot(combined_plot, combined_pdf, combined_png, width = 16.6, height = 13.4, dpi = 360)
  combined_created <- TRUE
}

# -----------------------------------------------------------------------------
# 8. REPORT
# -----------------------------------------------------------------------------

report_lines <- c(
  "M1.7 FINALIZE AND PLOT FIGURE 1ABC REPORT",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "FIGURE 1C FINALIZATION",
  "Aggregation updated from sample-equal to patient-equal.",
  "Workflow: cell -> sample -> patient(within status) -> group mean across patients.",
  paste0("Patient-level rows: ", nrow(patient_se)),
  paste0("Final display groups: ", length(unique(group_se_long$DisplayGroup))),
  "",
  "FIGURE 1A",
  "Redesigned as an annotated concentric wheel.",
  "Ring 1 = tumor type; Ring 2 = disease status;",
  "Ring 3 = sample counts; Ring 4 = patient counts; Ring 5 = cell counts.",
  "",
  "FIGURE 1B",
  paste0("UMAP plotted cells: ", nrow(umap_tbl)),
  paste0("SE-eligible full cells: ", format(se_eligible_n, big.mark = ",")),
  paste0("Total full cells: ", format(total_n, big.mark = ",")),
  "",
  "FIGURE 1C",
  "Redesigned from heatmap to horizontal 100% stacked composition bars.",
  paste0("Main matrix rows: ", nrow(group_se_wide)),
  paste0("SE columns: ", paste(se_levels, collapse = ", ")),
  "",
  "OUTPUT FILES",
  paste0("Final Fig1C patient-level: ", final_patient_file),
  paste0("Final Fig1C long: ", final_fig1c_long_file),
  paste0("Final Fig1C matrix: ", final_fig1c_wide_file),
  paste0("Figure1A PDF: ", fig1a_pdf),
  paste0("Figure1A PNG: ", fig1a_png),
  paste0("Figure1B PDF: ", fig1b_pdf),
  paste0("Figure1B PNG: ", fig1b_png),
  paste0("Figure1C PDF: ", fig1c_pdf),
  paste0("Figure1C PNG: ", fig1c_png),
  paste0("Combined figure created: ", combined_created),
  if (combined_created) paste0("Combined PDF: ", combined_pdf) else "Combined PDF: not created",
  if (combined_created) paste0("Combined PNG: ", combined_png) else "Combined PNG: not created"
)

writeLines(report_lines, report_file, useBytes = TRUE)

msg("")
msg("Done.")
msg("Report: ", report_file)
msg("Output dir: ", out_dir)
