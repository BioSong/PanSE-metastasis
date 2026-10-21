#!/usr/bin/env Rscript

# =============================================================================
# M1_8_plot_Figure1A_semicircle.R
#
# Figure 1A — Pan-cancer cohort architecture
#
# Design:
#   Semi-circular multi-ring cohort plot following the supplied reference:
#
#       outer labels = organ / tumor type
#       outer ring   = number of HM samples (log2)
#       ring 2       = number of HM cells   (log2)
#       ring 3       = number of PT samples (log2)
#       inner ring   = number of PT cells   (log2)
#
#   A blue central disc summarizes the complete scPLM atlas.
#
# IMPORTANT:
#   - The complete atlas contains PT/HM/PN/NT samples.
#   - The four quantitative rings intentionally focus on PT and HM.
#   - PN/NT samples remain included in the central total cohort summary.
#
# INPUT:
#   ./SE_metastasis/results/01_panCancer_LM/Figure1_data/
#       Fig1A_cohort_wheel_sample_table.tsv
#
# OUTPUT (same names as previous Fig.1A drafts; old files are overwritten):
#   ./SE_metastasis/results/01_panCancer_LM/Figure1_data/final/
#       Figure1A_cohort_wheel_draft.pdf
#       Figure1A_cohort_wheel_draft.png
#
# Additional:
#       Fig1A_semicircle_cohort_summary.tsv
#
# Required packages:
#   data.table
#   circlize
# =============================================================================

project_dir <- "./SE_metastasis"

in_file <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "Figure1_data",
  "Fig1A_cohort_wheel_sample_table.tsv"
)

out_dir <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "Figure1_data", "final"
)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_pdf <- file.path(out_dir, "Figure1A_cohort_wheel_draft.pdf")
out_png <- file.path(out_dir, "Figure1A_cohort_wheel_draft.png")
out_data <- file.path(out_dir, "Fig1A_semicircle_cohort_summary.tsv")

cohort_order <- c(
  "UVM",
  "LUAD",
  "TNBC",
  "GC",
  "PDAC",
  "PNET",
  "HCC",
  "ICC",
  "SINET",
  "CRC",
  "Normal"
)

organ_label <- c(
  UVM    = "Eye (UVM)",
  LUAD   = "Lung (LUAD)",
  TNBC   = "Breast (TNBC)",
  GC     = "Stomach (GC)",
  PDAC   = "Pancreas (PDAC)",
  PNET   = "Pancreas (PNET)",
  HCC    = "Liver (HCC)",
  ICC    = "Liver (ICC)",
  SINET  = "Small intestine (SINET)",
  CRC    = "Colon / rectum (CRC)",
  Normal = "Healthy tissues (Normal)"
)

col_PT_cells   <- "#536FA8"
col_PT_samples <- "#6F86B7"
col_HM_cells   <- "#D86652"
col_HM_samples <- "#E47A66"

track_bg <- "#FFFFFF"
track_border <- "#B8B8B8"
center_col <- "#2796BE"

small_gap_deg <- 2.2
half_circle_gap_deg <- 180

pdf_width  <- 10.5
pdf_height <- 8.4
png_width  <- 3200
png_height <- 2500
png_res    <- 320

required_pkgs <- c("data.table", "circlize")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing required package(s): ",
    paste(missing_pkgs, collapse = ", "),
    "\nInstall once with: install.packages(c(",
    paste(sprintf('"%s"', missing_pkgs), collapse = ", "),
    "))"
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(circlize)
})

if (!file.exists(in_file)) {
  stop("Input not found: ", in_file)
}

message("Reading cohort table ...")
x <- fread(in_file, na.strings = c("NA", ""))

required_cols <- c(
  "CancerType", "PatientID", "SampleID",
  "DiseaseStatus", "nCells"
)

miss <- setdiff(required_cols, names(x))
if (length(miss) > 0) {
  stop("Missing columns: ", paste(miss, collapse = ", "))
}

extra_cohorts <- setdiff(unique(x$CancerType), cohort_order)
if (length(extra_cohorts) > 0) {
  warning(
    "Unexpected CancerType values found and appended: ",
    paste(extra_cohorts, collapse = ", ")
  )
  cohort_order <- c(cohort_order, extra_cohorts)
}

cohort_order <- cohort_order[cohort_order %in% unique(x$CancerType)]

total_samples <- uniqueN(x$SampleID)
total_patients <- uniqueN(x$PatientID)
total_cells <- sum(x$nCells)
total_cohorts <- uniqueN(x$CancerType)

study_col <- if ("Study_accession" %in% names(x)) {
  "Study_accession"
} else if ("Dataset" %in% names(x)) {
  "Dataset"
} else {
  NA_character_
}

if (!is.na(study_col)) {
  study_values <- unlist(strsplit(
    paste(unique(x[[study_col]]), collapse = ";"),
    ";",
    fixed = TRUE
  ))
  study_values <- unique(trimws(study_values[nzchar(trimws(study_values))]))
  total_studies <- length(study_values)
} else {
  total_studies <- NA_integer_
}

status_summary <- x[
  DiseaseStatus %in% c("PT", "HM"),
  .(
    nSamples = uniqueN(SampleID),
    nCells = sum(nCells)
  ),
  by = .(CancerType, DiseaseStatus)
]

plot_df <- CJ(
  CancerType = cohort_order,
  DiseaseStatus = c("PT", "HM"),
  unique = TRUE
)

plot_df <- merge(
  plot_df,
  status_summary,
  by = c("CancerType", "DiseaseStatus"),
  all.x = TRUE,
  sort = FALSE
)

plot_df[is.na(nSamples), nSamples := 0L]
plot_df[is.na(nCells), nCells := 0]

wide <- dcast(
  plot_df,
  CancerType ~ DiseaseStatus,
  value.var = c("nSamples", "nCells"),
  fill = 0
)

for (nm in c("nSamples_PT", "nSamples_HM", "nCells_PT", "nCells_HM")) {
  if (!nm %in% names(wide)) wide[, (nm) := 0]
}

all_status_summary <- x[
  ,
  .(
    TotalPatients = uniqueN(PatientID),
    TotalSamples = uniqueN(SampleID),
    TotalCells = sum(nCells),
    PT = sum(DiseaseStatus == "PT"),
    HM = sum(DiseaseStatus == "HM"),
    PN = sum(DiseaseStatus == "PN"),
    NT = sum(DiseaseStatus == "NT")
  ),
  by = CancerType
]

wide <- merge(
  wide,
  all_status_summary,
  by = "CancerType",
  all.x = TRUE,
  sort = FALSE
)

wide[, PlotOrder := match(CancerType, cohort_order)]
setorder(wide, PlotOrder)

wide[
  ,
  `:=`(
    PT_cells_log2   = log2(nCells_PT + 1),
    PT_samples_log2 = log2(nSamples_PT + 1),
    HM_cells_log2   = log2(nCells_HM + 1),
    HM_samples_log2 = log2(nSamples_HM + 1),
    OrganLabel = organ_label[CancerType]
  )
]

fwrite(
  wide,
  out_data,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

draw_semicircle <- function() {

  circos.clear()

  n_sector <- nrow(wide)

  gap_after <- c(
    rep(small_gap_deg, max(0, n_sector - 1)),
    half_circle_gap_deg
  )

  circos.par(
    start.degree = 90,
    clock.wise = TRUE,
    gap.after = gap_after,
    track.margin = c(0.008, 0.008),
    cell.padding = c(0, 0, 0, 0),
    points.overflow.warning = FALSE,
    canvas.xlim = c(-1.35, 1.35),
    canvas.ylim = c(-1.15, 1.15)
  )

  circos.initialize(
    factors = wide$CancerType,
    xlim = cbind(
      rep(0, n_sector),
      rep(1, n_sector)
    )
  )

  metric_table <- list(
    list(
      metric = "HM_samples_log2",
      col = col_HM_samples,
      label = "Number of HM samples (log2)"
    ),
    list(
      metric = "HM_cells_log2",
      col = col_HM_cells,
      label = "Number of HM cells (log2)"
    ),
    list(
      metric = "PT_samples_log2",
      col = col_PT_samples,
      label = "Number of PT samples (log2)"
    ),
    list(
      metric = "PT_cells_log2",
      col = col_PT_cells,
      label = "Number of PT cells (log2)"
    )
  )

  for (ii in seq_along(metric_table)) {

    metric <- metric_table[[ii]]$metric
    bar_col <- metric_table[[ii]]$col

    ymax <- max(wide[[metric]], na.rm = TRUE)
    if (!is.finite(ymax) || ymax <= 0) ymax <- 1

    circos.trackPlotRegion(
      ylim = c(0, ymax),
      track.height = 0.115,
      bg.border = NA,
      panel.fun = function(x, y) {

        sector <- CELL_META$sector.index
        rowi <- match(sector, wide$CancerType)
        val <- wide[[metric]][rowi]

        circos.rect(
          xleft = CELL_META$xlim[1],
          ybottom = 0,
          xright = CELL_META$xlim[2],
          ytop = ymax,
          col = track_bg,
          border = track_border,
          lwd = 1.0
        )

        if (is.finite(val) && val > 0) {
          circos.rect(
            xleft = CELL_META$xlim[1] + 0.31,
            ybottom = 0,
            xright = CELL_META$xlim[2] - 0.31,
            ytop = val,
            col = bar_col,
            border = NA
          )
        }

        if (ii == 1) {
          lab <- wide$OrganLabel[rowi]

          circos.text(
            CELL_META$xcenter,
            ymax * 1.30,
            lab,
            facing = "clockwise",
            niceFacing = TRUE,
            adj = c(0, 0.5),
            cex = 0.70,
            font = 2
          )

          circos.lines(
            c(CELL_META$xcenter, CELL_META$xcenter),
            c(ymax * 1.01, ymax * 1.16),
            col = "#777777",
            lwd = 0.8
          )
        }
      }
    )
  }

  draw.sector(
    center = c(0, 0),
    start.degree = 0,
    end.degree = 360,
    rou1 = 0.325,
    rou2 = 0,
    col = center_col,
    border = NA
  )

  study_line <- if (is.na(total_studies)) {
    NULL
  } else {
    paste0(total_studies, " studies")
  }

  center_lines <- c(
    study_line,
    paste0(format(total_samples, big.mark = ","), " samples"),
    paste0(total_cohorts, " cohorts"),
    paste0(format(total_patients, big.mark = ","), " patients"),
    paste0(format(total_cells, big.mark = ","), " cells")
  )

  text(
    x = -0.025,
    y = 0.015,
    labels = paste(center_lines, collapse = "\n"),
    col = "white",
    cex = 0.87,
    font = 2,
    family = "sans",
    adj = c(0.5, 0.5)
  )

  guide_x_text <- -1.24
  guide_x_line1 <- -0.55
  guide_x_line2 <- -0.40

  guide_y <- c(
    -0.20,
    -0.40,
    -0.60,
    -0.80
  )

  guide_labels <- c(
    "Number of HM samples\n(log2)",
    "Number of HM cells\n(log2)",
    "Number of PT samples\n(log2)",
    "Number of PT cells\n(log2)"
  )

  guide_cols <- c(
    col_HM_samples,
    col_HM_cells,
    col_PT_samples,
    col_PT_cells
  )

  for (i in seq_along(guide_y)) {
    text(
      guide_x_text,
      guide_y[i],
      guide_labels[i],
      adj = c(0, 0.5),
      cex = 0.70,
      family = "sans"
    )

    segments(
      guide_x_line1,
      guide_y[i],
      guide_x_line2,
      guide_y[i],
      col = guide_cols[i],
      lwd = 3
    )
  }

  text(
    -1.24,
    -1.02,
    "Central totals include PT, HM, PN and NT;\nrings display PT/HM only.",
    adj = c(0, 0.5),
    cex = 0.57,
    col = "#555555",
    family = "sans"
  )

  text(
    -1.28,
    1.06,
    "A",
    cex = 1.55,
    font = 2,
    family = "sans"
  )

  circos.clear()
}

message("Writing PDF ...")
pdf(
  out_pdf,
  width = pdf_width,
  height = pdf_height,
  useDingbats = FALSE,
  family = "sans"
)
par(mar = c(0.4, 0.4, 0.4, 0.4), xpd = NA)
draw_semicircle()
dev.off()

message("Writing PNG ...")
png(
  out_png,
  width = png_width,
  height = png_height,
  res = png_res,
  bg = "white"
)
par(mar = c(0.4, 0.4, 0.4, 0.4), xpd = NA)
draw_semicircle()
dev.off()

message("")
message("Done.")
message("Figure 1A PDF: ", out_pdf)
message("Figure 1A PNG: ", out_png)
message("Plot data:      ", out_data)
