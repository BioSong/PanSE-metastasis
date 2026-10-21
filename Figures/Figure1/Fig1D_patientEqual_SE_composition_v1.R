#!/usr/bin/env Rscript

# Figure 1D — Patient-equal PT/HM SE composition
# Version: v2
#
# Key fixes vs v1:
#   1) Single ggplot only: removes patchwork clipping / duplicated legend problems.
#   2) Main panel only contains the 8 metastatic-origin cancers.
#   3) Explicitly completes every patient × SE1–SE9 combination with zero.
#   4) Re-closes each patient composition before patient-equal averaging.
#   5) Uses position = "fill" in geom_col(), so every displayed bar is exactly 100%.
#   6) Adds hard QA on patient-level and cancer/status-level composition sums.
#
# Output directory:
#   ./SE_metastasis/Figures/Figure 1/Figure 1D/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

PROJECT_DIR <- "./SE_metastasis"
OUT_DIR <- file.path(PROJECT_DIR, "Figures", "Figure 1", "Figure 1D")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAMILY <- "Arial"
OUT_WIDTH_MM <- 92
OUT_HEIGHT_MM <- 68

MAIN_CANCERS <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET")
SE_LEVELS <- paste0("SE", 1:9)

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

normalize_status <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y[y %in% c("PRIMARY", "PRIMARY_TUMOR", "PRIMARY TUMOR", "PT")] <- "PT"
  y[y %in% c(
    "HM", "LIVER_METASTASIS", "LIVER METASTASIS",
    "LIVER MET", "LIVER_MET", "LM"
  )] <- "HM"
  y
}

normalize_cancer <- function(x) {
  y <- toupper(trimws(as.character(x)))

  y[y %in% c(
    "COLORECTAL", "COLORECTAL CANCER", "COLORECTAL_CANCER"
  )] <- "CRC"

  y[y %in% c(
    "PANCREATIC", "PANCREATIC CANCER", "PANCREATIC_CANCER",
    "PANCREATIC DUCTAL ADENOCARCINOMA"
  )] <- "PDAC"

  y[y %in% c("GASTRIC", "GASTRIC CANCER", "STOMACH")] <- "GC"
  y[y %in% c("LUNG ADENOCARCINOMA")] <- "LUAD"

  y[y %in% c(
    "TRIPLE NEGATIVE BREAST CANCER",
    "TRIPLE-NEGATIVE BREAST CANCER"
  )] <- "TNBC"

  y[y %in% c(
    "PANCREATIC NEUROENDOCRINE TUMOR",
    "PANCREATIC NEUROENDOCRINE TUMOUR"
  )] <- "PNET"

  y[y %in% c(
    "SMALL INTESTINAL NEUROENDOCRINE TUMOR",
    "SMALL INTESTINAL NEUROENDOCRINE TUMOUR"
  )] <- "SINET"

  y
}

read_table <- function(f, nrows = -1L) {
  if (grepl("\\.csv(\\.gz)?$", f, ignore.case = TRUE)) {
    fread(f, nrows = nrows, na.strings = c("NA", "", "NaN"))
  } else {
    fread(f, sep = "\t", nrows = nrows, na.strings = c("NA", "", "NaN"))
  }
}

pick_col <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit)) hit[[1]] else NA_character_
}

safe_numeric <- function(x) suppressWarnings(as.numeric(x))

SEARCH_ROOTS <- c(
  file.path(PROJECT_DIR, "results"),
  file.path(PROJECT_DIR, "结果整理"),
  file.path(PROJECT_DIR, "reports")
)
SEARCH_ROOTS <- SEARCH_ROOTS[dir.exists(SEARCH_ROOTS)]

all_files <- unique(unlist(lapply(
  SEARCH_ROOTS,
  function(rr) {
    list.files(
      rr,
      pattern = "\\.(tsv|csv)(\\.gz)?$",
      recursive = TRUE,
      full.names = TRUE,
      ignore.case = TRUE
    )
  }
)))

if (!length(all_files)) {
  stop(
    "No TSV/CSV result tables found under results/, 结果整理/, or reports/.",
    call. = FALSE
  )
}

fi <- file.info(all_files)
scan_files <- all_files[!is.na(fi$size) & fi$size <= 150 * 1024^2]

candidates <- list()

for (f in scan_files) {
  h <- tryCatch(read_table(f, nrows = 5L), error = function(e) NULL)
  if (is.null(h) || ncol(h) < 3L) next

  nms <- names(h)

  cancer_col <- pick_col(nms, c(
    "CancerType", "Cancer", "cancer_type", "cancer",
    "Origin", "PrimaryOrigin"
  ))

  status_col <- pick_col(nms, c(
    "Status", "DiseaseStatus", "disease_status",
    "Group", "TissueStatus", "State"
  ))

  patient_col <- pick_col(nms, c(
    "PatientID", "Patient", "patient_id", "patient",
    "Patient_ID", "patientID"
  ))

  se_col <- pick_col(nms, c(
    "SE", "SpatialEcotype", "Spatial_Ecotype",
    "Ecotype", "SE_ID", "SEID"
  ))

  frac_col <- pick_col(nms, c(
    "Fraction", "SEFraction", "SE_fraction", "se_fraction",
    "PatientFraction", "patient_fraction",
    "MeanFraction", "mean_fraction",
    "MeanSEFraction", "PatientEqualMeanFraction",
    "patient_equal_mean_fraction",
    "MeanFrac", "mean_frac",
    "RelativeAbundance", "relative_abundance",
    "Composition", "Proportion"
  ))

  wide_se <- sum(SE_LEVELS %in% nms)

  score <- 0
  if (!is.na(cancer_col)) score <- score + 5
  if (!is.na(status_col)) score <- score + 5
  if (!is.na(patient_col)) score <- score + 8
  if (!is.na(se_col)) score <- score + 4
  if (!is.na(frac_col)) score <- score + 5
  if (wide_se >= 7) score <- score + 8

  b <- basename(f)
  score <- score + 5 * grepl("patient", b, ignore.case = TRUE)
  score <- score + 5 * grepl("composition|fraction|master|quant", b, ignore.case = TRUE)
  score <- score + 3 * grepl("M2[_\\.-]?[12]", b, ignore.case = TRUE)

  score <- score - 8 * grepl(
    "prevalence|shannon|diversity|delta|rewir|effect|rho|distance",
    b,
    ignore.case = TRUE
  )
  score <- score - 10 * grepl("clr", b, ignore.case = TRUE)

  if (score >= 10) {
    candidates[[length(candidates) + 1L]] <- data.table(
      file = f,
      score = score,
      patient_col = patient_col,
      wide_se = wide_se
    )
  }
}

if (!length(candidates)) {
  stop(
    paste0(
      "Could not identify a frozen M2 patient-level SE composition table.\n",
      "Need CancerType + Status + PatientID and either:\n",
      "  SE + Fraction, or SE1...SE9 columns.\n",
      "Do not rerun RecoverSE; locate the frozen M2.1/M2.2 composition table."
    ),
    call. = FALSE
  )
}

cand <- rbindlist(candidates)
setorder(cand, -score, file)

message("Top candidate input tables:")
print(cand[1:min(.N, 8), .(score, file)])

INPUT_FILE <- cand$file[[1]]
message("\nSelected input: ", INPUT_FILE)

raw <- read_table(INPUT_FILE)

nms <- names(raw)

cancer_col <- pick_col(nms, c(
  "CancerType", "Cancer", "cancer_type", "cancer",
  "Origin", "PrimaryOrigin"
))

status_col <- pick_col(nms, c(
  "Status", "DiseaseStatus", "disease_status",
  "Group", "TissueStatus", "State"
))

patient_col <- pick_col(nms, c(
  "PatientID", "Patient", "patient_id", "patient",
  "Patient_ID", "patientID"
))

se_col <- pick_col(nms, c(
  "SE", "SpatialEcotype", "Spatial_Ecotype",
  "Ecotype", "SE_ID", "SEID"
))

frac_col <- pick_col(nms, c(
  "Fraction", "SEFraction", "SE_fraction", "se_fraction",
  "PatientFraction", "patient_fraction",
  "MeanFraction", "mean_fraction",
  "MeanSEFraction", "PatientEqualMeanFraction",
  "patient_equal_mean_fraction",
  "MeanFrac", "mean_frac",
  "RelativeAbundance", "relative_abundance",
  "Composition", "Proportion"
))

wide_se_cols <- intersect(SE_LEVELS, nms)

if (is.na(cancer_col) || is.na(status_col)) {
  stop("Selected table lacks CancerType or Status.", call. = FALSE)
}

if (length(wide_se_cols) >= 7L) {
  if (is.na(patient_col)) {
    stop(
      "Wide SE table was found but has no PatientID. ",
      "For Figure 1D v2, a patient-level composition table is required.",
      call. = FALSE
    )
  }

  for (s in SE_LEVELS) {
    if (!s %in% names(raw)) raw[, (s) := 0]
  }

  tmp <- raw[, c(cancer_col, status_col, patient_col, SE_LEVELS), with = FALSE]
  setnames(tmp, c(cancer_col, status_col, patient_col),
           c("CancerType", "Status", "PatientID"))

  long <- melt(
    tmp,
    id.vars = c("CancerType", "Status", "PatientID"),
    measure.vars = SE_LEVELS,
    variable.name = "SE",
    value.name = "Fraction"
  )
} else {
  if (is.na(patient_col) || is.na(se_col) || is.na(frac_col)) {
    stop(
      "Selected table is not a usable patient-level SE composition table.",
      call. = FALSE
    )
  }

  long <- raw[, c(cancer_col, status_col, patient_col, se_col, frac_col), with = FALSE]
  setnames(
    long,
    c(cancer_col, status_col, patient_col, se_col, frac_col),
    c("CancerType", "Status", "PatientID", "SE", "Fraction")
  )
}

long[, CancerType := normalize_cancer(CancerType)]
long[, Status := normalize_status(Status)]
long[, PatientID := as.character(PatientID)]
long[, SE := toupper(trimws(as.character(SE)))]
long[, Fraction := safe_numeric(Fraction)]

long <- long[
  CancerType %in% MAIN_CANCERS &
    Status %in% c("PT", "HM") &
    SE %in% SE_LEVELS &
    is.finite(Fraction) &
    !is.na(PatientID) &
    nzchar(PatientID)
]

if (!nrow(long)) {
  stop("No usable metastatic-origin PT/HM patient-level SE rows remain.", call. = FALSE)
}

if (quantile(long$Fraction, 0.99, na.rm = TRUE) > 1.01) {
  message("Detected percentage-scale SE values; dividing by 100.")
  long[, Fraction := Fraction / 100]
}

long <- long[, .(
  Fraction = mean(Fraction, na.rm = TRUE)
), by = .(CancerType, Status, PatientID, SE)]

patient_units <- unique(long[, .(CancerType, Status, PatientID)])

full_grid <- patient_units[
  ,
  .(SE = SE_LEVELS),
  by = .(CancerType, Status, PatientID)
]

patient_comp <- merge(
  full_grid,
  long,
  by = c("CancerType", "Status", "PatientID", "SE"),
  all.x = TRUE
)

patient_comp[is.na(Fraction), Fraction := 0]

patient_comp[, PatientTotal := sum(Fraction),
             by = .(CancerType, Status, PatientID)]

bad_patients <- unique(
  patient_comp[!is.finite(PatientTotal) | PatientTotal <= 0,
               .(CancerType, Status, PatientID)]
)

if (nrow(bad_patients)) {
  print(bad_patients)
  stop("At least one patient has total SE composition <= 0.", call. = FALSE)
}

patient_comp[, Fraction := Fraction / PatientTotal]
patient_comp[, PatientTotal := NULL]

qa_patient <- patient_comp[, .(
  Sum = sum(Fraction)
), by = .(CancerType, Status, PatientID)]

max_patient_error <- max(abs(qa_patient$Sum - 1))
message(sprintf("Max patient composition closure error: %.3g", max_patient_error))

if (max_patient_error > 1e-8) {
  stop("Patient-level SE compositions do not close to 1 after normalization.",
       call. = FALSE)
}

plot_dt <- patient_comp[, .(
  MeanFraction = mean(Fraction),
  nPatients = uniqueN(PatientID)
), by = .(CancerType, Status, SE)]

plot_dt[, GroupTotal := sum(MeanFraction),
        by = .(CancerType, Status)]

plot_dt[, MeanFraction := MeanFraction / GroupTotal]
plot_dt[, GroupTotal := NULL]

qa_group <- plot_dt[, .(
  Sum = sum(MeanFraction),
  nPatients = max(nPatients)
), by = .(CancerType, Status)]

message("\nCancer/status composition sums after patient-equal averaging:")
print(qa_group[order(match(CancerType, MAIN_CANCERS), Status)])

max_group_error <- max(abs(qa_group$Sum - 1))
message(sprintf("Max cancer/status closure error: %.3g", max_group_error))

if (max_group_error > 1e-8) {
  stop("Cancer/status means do not close to 1.", call. = FALSE)
}

plot_dt[, RowLabel := paste0(CancerType, " · ", Status)]

row_order <- as.vector(rbind(
  paste0(MAIN_CANCERS, " · PT"),
  paste0(MAIN_CANCERS, " · HM")
))

plot_dt[, RowLabel := factor(RowLabel, levels = rev(row_order))]
plot_dt[, SE := factor(SE, levels = SE_LEVELS)]

fwrite(
  plot_dt[, .(
    CancerType, Status, nPatients,
    RowLabel = as.character(RowLabel),
    SE = as.character(SE),
    MeanFraction
  )],
  file.path(
    OUT_DIR,
    "Fig1D_patientEqual_SE_composition_plotdata_v2.tsv"
  ),
  sep = "\t"
)

fwrite(
  qa_group,
  file.path(
    OUT_DIR,
    "Fig1D_patientEqual_SE_composition_QA_v2.tsv"
  ),
  sep = "\t"
)

p <- ggplot(
  plot_dt,
  aes(x = MeanFraction, y = RowLabel, fill = SE)
) +
  geom_col(
    position = "fill",
    width = 0.72,
    color = "white",
    linewidth = 0.15
  ) +
  scale_fill_manual(
    values = SE_COLORS,
    breaks = SE_LEVELS,
    drop = FALSE
  ) +
  scale_x_continuous(
    breaks = c(0, 0.25, 0.50, 0.75, 1),
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "Patient-equal SE composition",
    subtitle = "Primary tumors and liver metastases across eight cancer origins",
    x = "Relative SE composition",
    y = NULL,
    fill = NULL,
    tag = "D"
  ) +
  theme_classic(
    base_family = FONT_FAMILY,
    base_size = 6.5
  ) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),

    plot.tag = element_text(
      family = FONT_FAMILY,
      size = 9.5,
      face = "plain",
      hjust = 0,
      vjust = 1
    ),
    plot.tag.position = c(0.002, 0.997),

    plot.title = element_text(
      family = FONT_FAMILY,
      size = 8,
      face = "bold",
      hjust = 0,
      margin = margin(b = 1.2)
    ),
    plot.subtitle = element_text(
      family = FONT_FAMILY,
      size = 6.5,
      color = "#555555",
      hjust = 0,
      margin = margin(b = 4)
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 6.3,
      color = "#222222",
      margin = margin(r = 2)
    ),
    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 6.0,
      color = "#222222"
    ),
    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = 6.5,
      margin = margin(t = 3)
    ),

    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.x = element_line(linewidth = 0.35),
    axis.ticks.x = element_line(linewidth = 0.25),

    panel.grid.major.y = element_line(
      color = "#EFEFEF",
      linewidth = 0.25
    ),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),

    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 5.8
    ),
    legend.key.width = grid::unit(3.5, "mm"),
    legend.key.height = grid::unit(2.5, "mm"),
    legend.spacing.x = grid::unit(0.35, "mm"),
    legend.margin = margin(t = 2, b = 0),

    plot.margin = margin(
      t = 5,
      r = 3,
      b = 1,
      l = 8
    )
  ) +
  guides(
    fill = guide_legend(
      nrow = 1,
      byrow = TRUE
    )
  )

pdf_file <- file.path(
  OUT_DIR,
  "Fig1D_patientEqual_SE_composition_v2.pdf"
)

png_file <- file.path(
  OUT_DIR,
  "Fig1D_patientEqual_SE_composition_v2.png"
)

ggsave(
  pdf_file,
  p,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  png_file,
  p,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  dpi = 600,
  bg = "white"
)

message("\nFigure 1D v2 completed.")
message("Input: ", INPUT_FILE)
message("PDF:   ", pdf_file)
message("PNG:   ", png_file)
message(
  "Data:  ",
  file.path(
    OUT_DIR,
    "Fig1D_patientEqual_SE_composition_plotdata_v2.tsv"
  )
)
message(
  "QA:    ",
  file.path(
    OUT_DIR,
    "Fig1D_patientEqual_SE_composition_QA_v2.tsv"
  )
)
