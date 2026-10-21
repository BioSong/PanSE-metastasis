#!/usr/bin/env Rscript

# Figure 1C — Pan-cancer SE prevalence landscape
# Version: v1
#
# Scientific purpose:
#   Show how broadly each predefined Spatial Ecotype (SE1–SE9) is represented
#   across cancer origins and PT/HM states, using patient-level prevalence.
#
# IMPORTANT:
#   Figure 1A already introduces the predefined SE1–SE9 framework.
#   Therefore Figure 1C does NOT repeat a mini SE schematic; it gives the
#   prevalence landscape maximum space and readability.
#
# Frozen prevalence definition used in M2.2:
#   prevalence = proportion of patient-status units with SE fraction >= 1%
#
# Expected project root:
#   ./SE_metastasis
#
# Outputs (per current Figure directory convention):
#   ./SE_metastasis/Figures/Figure 1/Figure 1C/Fig1C_SE_prevalence_landscape_v2.pdf
#   ./SE_metastasis/Figures/Figure 1/Figure 1C/Fig1C_SE_prevalence_landscape_v2.png
#   ./SE_metastasis/Figures/Figure 1/Figure 1C/Fig1C_SE_prevalence_plotdata_v1.tsv
#
# Design:
#   - 8 metastatic-origin cancers are the main body.
#   - PT/HM are adjacent rows within each cancer.
#   - Dot size = patient prevalence (%).
#   - Dot color = SE identity (fixed across the manuscript).
#   - Light grey cell background improves matrix tracking without becoming a heatmap.
#   - HCC/ICC/healthy-liver references are optionally appended as a visually
#     separated context block if present in the frozen prevalence table.
#   - Arial, 6–8 pt at final output size.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

# ------------------------------------------------------------
# 0. Global settings
# ------------------------------------------------------------
PROJECT_DIR <- "./SE_metastasis"
OUT_DIR <- file.path(PROJECT_DIR, "Figures", "Figure 1", "Figure 1C")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAMILY <- "Arial"
OUT_WIDTH_MM <- 92
OUT_HEIGHT_MM <- 72

MAIN_CANCERS <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET")
SE_LEVELS <- paste0("SE", 1:9)

# Fixed manuscript-wide SE palette.
# Keep unchanged in later panels unless the manuscript-wide palette is explicitly refrozen.
SE_COLORS <- c(
  SE1 = "#5AAE61",
  SE2 = "#4FA3E3",
  SE3 = "#D65DB1",
  SE4 = "#EF5350",
  SE5 = "#F2B134",
  SE6 = "#3F8FD2",
  SE7 = "#7851A9",
  SE8 = "#C76BC4",
  SE9 = "#F28E5B"
)

PT_COLOR <- "#4D4D4D"
HM_COLOR <- "#111111"
CONTEXT_TEXT <- "#777777"
GRID_COLOR <- "#EAEAEA"

# ------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------
find_files <- function(root, pattern) {
  if (!dir.exists(root)) return(character())
  list.files(root, pattern = pattern, recursive = TRUE,
             full.names = TRUE, ignore.case = TRUE)
}

pick_column <- function(dt, candidates, required = TRUE, what = "column") {
  hit <- candidates[candidates %in% names(dt)]
  if (length(hit) > 0L) return(hit[[1L]])
  if (required) {
    stop(sprintf(
      "Cannot find %s. Tried: %s\nAvailable columns: %s",
      what, paste(candidates, collapse = ", "), paste(names(dt), collapse = ", ")
    ), call. = FALSE)
  }
  NA_character_
}

normalize_status <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y[y %in% c("PRIMARY", "PRIMARY_TUMOR", "PRIMARY TUMOR", "PT")] <- "PT"
  y[y %in% c("HM", "LIVER_METASTASIS", "LIVER METASTASIS", "LIVER MET", "LM")] <- "HM"
  y[y %in% c("PN", "ADJACENT", "ADJACENT_LIVER", "ADJACENT LIVER", "NON-TUMOR", "NONTUMOR")] <- "PN"
  y[y %in% c("NN", "NORMAL", "HEALTHY", "HEALTHY_LIVER", "HEALTHY LIVER")] <- "NN"
  y
}

normalize_cancer <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y[y %in% c("COLORECTAL", "COLORECTAL CANCER", "COLORECTAL_CANCER")] <- "CRC"
  y[y %in% c("PANCREATIC", "PANCREATIC CANCER", "PANCREATIC_CANCER")] <- "PDAC"
  y[y %in% c("GASTRIC", "GASTRIC CANCER", "STOMACH")] <- "GC"
  y[y %in% c("LUNG ADENOCARCINOMA")] <- "LUAD"
  y[y %in% c("TRIPLE NEGATIVE BREAST CANCER", "TRIPLE-NEGATIVE BREAST CANCER")] <- "TNBC"
  y[y %in% c("PANCREATIC NEUROENDOCRINE TUMOR", "PANCREATIC NEUROENDOCRINE TUMOUR")] <- "PNET"
  y[y %in% c("SMALL INTESTINAL NEUROENDOCRINE TUMOR", "SMALL INTESTINAL NEUROENDOCRINE TUMOUR")] <- "SINET"
  y[y %in% c("HEPATOCELLULAR CARCINOMA")] <- "HCC"
  y[y %in% c("INTRAHEPATIC CHOLANGIOCARCINOMA")] <- "ICC"
  y[y %in% c("NORMAL", "HEALTHY", "HEALTHY LIVER")] <- "NORMAL"
  y
}

read_any_table <- function(f) {
  message("Reading: ", f)
  if (grepl("\\.csv(\\.gz)?$", f, ignore.case = TRUE)) {
    fread(f, na.strings = c("NA", "", "NaN"))
  } else {
    fread(f, sep = "\t", na.strings = c("NA", "", "NaN"))
  }
}

# ------------------------------------------------------------
# 2. Locate frozen prevalence table
# ------------------------------------------------------------
search_roots <- c(
  file.path(PROJECT_DIR, "results"),
  file.path(PROJECT_DIR, "结果整理"),
  file.path(PROJECT_DIR, "reports")
)

cand <- unique(unlist(lapply(search_roots, function(rr) {
  c(
    find_files(rr, "M2[_\\.-]?2.*prevalence.*\\.(tsv|csv)(\\.gz)?$"),
    find_files(rr, "SE.*prevalence.*\\.(tsv|csv)(\\.gz)?$"),
    find_files(rr, "prevalence.*SE.*\\.(tsv|csv)(\\.gz)?$")
  )
})))

# Prefer files explicitly mentioning patient + prevalence and avoid report/plot data where possible.
if (length(cand) == 0L) {
  stop(
    paste0(
      "Cannot locate the frozen M2.2 SE prevalence table under ./SE_metastasis.\n",
      "Expected a TSV/CSV filename containing 'prevalence'.\n",
      "Please keep the original M2.2 result table in results/ and rerun."
    ), call. = FALSE
  )
}

score_file <- function(f) {
  b <- basename(f)
  s <- 0
  s <- s + 5 * grepl("M2[_\\.-]?2", b, ignore.case = TRUE)
  s <- s + 4 * grepl("prevalence", b, ignore.case = TRUE)
  s <- s + 2 * grepl("patient", b, ignore.case = TRUE)
  s <- s - 3 * grepl("draft|plot|figure|png|pdf", b, ignore.case = TRUE)
  s
}

PREV_FILE <- cand[order(vapply(cand, score_file, numeric(1)), decreasing = TRUE)][1]
message("Selected prevalence table: ", PREV_FILE)
raw <- read_any_table(PREV_FILE)

# ------------------------------------------------------------
# 3. Standardize columns
# ------------------------------------------------------------
cancer_col <- pick_column(
  raw,
  c("CancerType", "Cancer", "cancer_type", "cancer", "Origin", "PrimaryOrigin"),
  what = "cancer column"
)
status_col <- pick_column(
  raw,
  c("Status", "DiseaseStatus", "disease_status", "Group", "TissueStatus", "State"),
  what = "status column"
)
se_col <- pick_column(
  raw,
  c("SE", "SpatialEcotype", "Spatial_Ecotype", "Ecotype", "SE_ID", "SEID"),
  what = "SE column"
)
prev_col <- pick_column(
  raw,
  c(
    "Prevalence", "PatientPrevalence", "patient_prevalence", "PrevalencePct",
    "prevalence_pct", "PatientPrevalencePct", "FractionPatients", "PatientFraction"
  ),
  what = "prevalence column"
)

n_pat_col <- pick_column(
  raw,
  c("nPatients", "NPatients", "n_patients", "PatientN", "N_patient", "TotalPatients"),
  required = FALSE
)
n_pos_col <- pick_column(
  raw,
  c("nPositive", "NPositive", "n_positive", "PatientsPositive", "PositivePatients", "n_detected"),
  required = FALSE
)

x <- raw[, .(
  CancerType = normalize_cancer(get(cancer_col)),
  Status = normalize_status(get(status_col)),
  SE = toupper(trimws(as.character(get(se_col)))),
  Prevalence_raw = as.numeric(get(prev_col)),
  nPatients = if (!is.na(n_pat_col)) as.numeric(get(n_pat_col)) else NA_real_,
  nPositive = if (!is.na(n_pos_col)) as.numeric(get(n_pos_col)) else NA_real_
)]

# Convert proportion (0–1) to percent when needed.
if (max(x$Prevalence_raw, na.rm = TRUE) <= 1.0001) {
  x[, Prevalence := 100 * Prevalence_raw]
} else {
  x[, Prevalence := Prevalence_raw]
}

x <- x[SE %in% SE_LEVELS & is.finite(Prevalence)]

if (nrow(x) == 0L) stop("No SE1–SE9 prevalence rows remain after standardization.", call. = FALSE)

# If duplicate rows exist, collapse only identical biological groupings by mean.
# This is a display safeguard; it does not recompute patient-level prevalence.
x <- x[, .(
  Prevalence = mean(Prevalence, na.rm = TRUE),
  nPatients = if (all(is.na(nPatients))) NA_real_ else max(nPatients, na.rm = TRUE),
  nPositive = if (all(is.na(nPositive))) NA_real_ else max(nPositive, na.rm = TRUE)
), by = .(CancerType, Status, SE)]

# ------------------------------------------------------------
# 4. Build plotting rows
# ------------------------------------------------------------
main <- x[CancerType %in% MAIN_CANCERS & Status %in% c("PT", "HM")]

missing_main <- setdiff(MAIN_CANCERS, unique(main$CancerType))
if (length(missing_main) > 0L) {
  warning("Main cancers missing from prevalence table: ", paste(missing_main, collapse = ", "))
}

# Ordered row labels: PT then HM per cancer.
main[, RowLabel := paste0(CancerType, " · ", Status)]
main_order <- as.vector(rbind(paste0(MAIN_CANCERS, " · PT"), paste0(MAIN_CANCERS, " · HM")))
main[, RowLabel := factor(RowLabel, levels = rev(main_order))]

# Optional context rows.
context <- copy(x[
  (CancerType %in% c("HCC", "ICC") & Status %in% c("PT", "PN")) |
    (CancerType == "NORMAL" & Status %in% c("NN", "PN"))
])

if (nrow(context) > 0L) {
  context[, DisplayCancer := fifelse(CancerType == "NORMAL", "Healthy liver", CancerType)]
  context[, DisplayStatus := fifelse(Status == "PT", "PT",
                              fifelse(Status == "PN", "adjacent", "healthy"))]
  context[, RowLabel := paste0(DisplayCancer, " · ", DisplayStatus)]

  # Keep a biologically interpretable order when present.
  context_order <- c(
    "HCC · PT", "HCC · adjacent",
    "ICC · PT", "ICC · adjacent",
    "Healthy liver · healthy"
  )
  context_order <- context_order[context_order %in% unique(context$RowLabel)]
  context[, RowLabel := factor(RowLabel, levels = rev(context_order))]
}

# ------------------------------------------------------------
# 5. Background grid and annotations
# ------------------------------------------------------------
make_grid <- function(dt) {
  labs <- levels(droplevels(dt$RowLabel))
  CJ(RowLabel = factor(labs, levels = labs), SE = factor(SE_LEVELS, levels = SE_LEVELS))
}

main[, SE := factor(SE, levels = SE_LEVELS)]
grid_main <- make_grid(main)

# Left-side group stripe color is status-coded but deliberately subtle.
main[, StatusColor := fifelse(Status == "PT", "PT", "HM")]

# ------------------------------------------------------------
# 6. Main prevalence matrix
# ------------------------------------------------------------
p_main <- ggplot() +
  geom_tile(
    data = grid_main,
    aes(x = SE, y = RowLabel),
    fill = "white", color = GRID_COLOR, linewidth = 0.22
  ) +
  geom_point(
    data = main,
    aes(x = SE, y = RowLabel, size = Prevalence, fill = SE),
    shape = 21, stroke = 0.18, color = "white", alpha = 0.96
  ) +
  scale_fill_manual(values = SE_COLORS, guide = "none", drop = FALSE) +
  scale_size_continuous(
    name = "Patient prevalence",
    limits = c(0, 100),
    range = c(0.35, 3.05),
    breaks = c(25, 50, 75, 100),
    labels = function(z) paste0(z, "%")
  ) +
  scale_x_discrete(drop = FALSE, position = "top") +
  labs(
    title = "Pan-cancer SE prevalence",
    subtitle = "Patient-level prevalence (SE fraction ≥1%)",
    x = NULL, y = NULL
  ) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_family = FONT_FAMILY, base_size = 6) +
  theme(
    panel.grid = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(size = 8, face = "bold", hjust = 0, margin = margin(b = 1.5)),
    plot.subtitle = element_text(size = 6.5, color = "#555555", hjust = 0, margin = margin(b = 4)),
    axis.text.x = element_text(size = 6.3, face = "bold", color = "#222222", margin = margin(b = 2)),
    axis.text.y = element_text(size = 6.2, color = "#222222", hjust = 1),
    legend.position = "right",
    legend.title = element_text(size = 6.2, face = "bold"),
    legend.text = element_text(size = 5.8),
    legend.key.height = grid::unit(3.0, "mm"),
    legend.key.width = grid::unit(3.5, "mm"),
    plot.margin = margin(3, 7, 3, 8)
  )

# PT/HM status is encoded directly in the row labels (e.g. CRC · PT, CRC · HM).

# ------------------------------------------------------------
# 7. Optional context block
# ------------------------------------------------------------
if (nrow(context) > 0L) {
  context[, SE := factor(SE, levels = SE_LEVELS)]
  grid_context <- make_grid(context)

  p_context <- ggplot() +
    geom_tile(
      data = grid_context,
      aes(x = SE, y = RowLabel),
      fill = "white", color = "#EFEFEF", linewidth = 0.20
    ) +
    geom_point(
      data = context,
      aes(x = SE, y = RowLabel, size = Prevalence, fill = SE),
      shape = 21, stroke = 0.15, color = "white", alpha = 0.55
    ) +
    scale_fill_manual(values = SE_COLORS, guide = "none", drop = FALSE) +
    scale_size_continuous(limits = c(0, 100), range = c(0.30, 2.65), guide = "none") +
    scale_x_discrete(drop = FALSE) +
    labs(
      title = "Liver-context references",
      x = NULL, y = NULL
    ) +
    theme_minimal(base_family = FONT_FAMILY, base_size = 6) +
    theme(
      panel.grid = element_blank(),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      plot.title = element_text(size = 6.5, face = "bold", color = CONTEXT_TEXT,
                                margin = margin(b = 2)),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y = element_text(size = 5.8, color = CONTEXT_TEXT),
      plot.margin = margin(0, 7, 2, 8)
    )

  p <- p_main / p_context +
    plot_layout(heights = c(4.4, max(0.9, length(unique(context$RowLabel)) * 0.34)))
} else {
  p <- p_main
}

# Add panel letter at final composite level.
p <- p + plot_annotation(
  tag_levels = list("C"),
  theme = theme(
    plot.tag = element_text(family = FONT_FAMILY, size = 9.5, face = "bold"),
    plot.tag.position = c(0.004, 0.995),
    plot.margin = margin(2, 2, 2, 2)
  )
)

# ------------------------------------------------------------
# 8. Export
# ------------------------------------------------------------
pdf_file <- file.path(OUT_DIR, "Fig1C_SE_prevalence_landscape_v2.pdf")
png_file <- file.path(OUT_DIR, "Fig1C_SE_prevalence_landscape_v2.png")
data_file <- file.path(OUT_DIR, "Fig1C_SE_prevalence_plotdata_v1.tsv")

plotdata <- rbindlist(list(
  main[, .(Block = "main", CancerType, Status, SE = as.character(SE), Prevalence, nPatients, nPositive)],
  if (nrow(context) > 0L) context[, .(Block = "context", CancerType, Status, SE = as.character(SE), Prevalence, nPatients, nPositive)] else NULL
), use.names = TRUE, fill = TRUE)
fwrite(plotdata, data_file, sep = "\t")

ggsave(pdf_file, p, width = OUT_WIDTH_MM, height = OUT_HEIGHT_MM, units = "mm", device = cairo_pdf)
ggsave(png_file, p, width = OUT_WIDTH_MM, height = OUT_HEIGHT_MM, units = "mm", dpi = 600, bg = "white")

message("Figure 1C written to:")
message("  ", pdf_file)
message("  ", png_file)
message("Plot data written to:")
message("  ", data_file)
