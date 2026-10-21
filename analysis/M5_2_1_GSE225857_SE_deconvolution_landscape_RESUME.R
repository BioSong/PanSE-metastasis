#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.1 RESUME — GSE225857
#
# Use this ONLY when the six SpatialEcoTyper deconvolutions already finished and
# the previous run stopped at the data.table sorting error.
#
# It does NOT rerun DeconvoluteSE.
# It resumes from the already-written spot-level deconvolution table and audit.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

BASE <- "./SE_metastasis"

STD_DIR <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE225857"
)

MANIFEST_FILE <- file.path(
  STD_DIR, "manifest", "GSE225857_spatial_manifest.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_1_SE_deconvolution_landscape"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
SPATIAL_PLOT_DIR <- file.path(PLOT_DIR, "spatial_maps")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SPATIAL_PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

SPOT_FILE <- file.path(
  TABLE_DIR,
  "GSE225857_spot_SE_deconvolution.tsv.gz"
)

AUDIT_FILE <- file.path(
  TABLE_DIR,
  "GSE225857_SE_deconvolution_audit.tsv"
)

if (!file.exists(SPOT_FILE)) {
  stop(
    "Resume file not found: ", SPOT_FILE,
    "\nThe previous run may have stopped before spot-level outputs were written."
  )
}

if (!file.exists(MANIFEST_FILE)) stop("Missing manifest: ", MANIFEST_FILE)

SE_LEVELS <- paste0("SE", 1:9)
MODEL_OUTPUT_LEVELS <- c("NonSE", SE_LEVELS)
FOCUS_SE <- c("SE5", "SE7")
sample_order <- c("C1_PT", "C2_PT", "C3_PT", "C4_PT", "L1_LM", "L2_LM")

safe_median <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
}

safe_mean <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(mean(x, na.rm = TRUE))
}

safe_quantile <- function(x, p) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, probs = p, na.rm = TRUE, names = FALSE))
}

manifest <- fread(MANIFEST_FILE)
manifest <- manifest[Complete == TRUE]
manifest[, SampleOrder := match(SampleID, sample_order)]
setorder(manifest, SampleOrder)

spot_all <- fread(SPOT_FILE)
spot_all[, SampleID := as.character(SampleID)]

if (file.exists(AUDIT_FILE)) {
  deconv_audit <- fread(AUDIT_FILE)
} else {
  deconv_audit <- data.table()
}

# ------------------------------------------------------------------------------
# 1. Rebuild slide-level weighted/unweighted summaries from saved spot table
# ------------------------------------------------------------------------------

weighted_one <- function(dt, cols) {
  w <- dt$InferredNCells
  if (any(!is.finite(w)) || sum(w) <= 0) {
    stop("Invalid InferredNCells for sample: ", unique(dt$SampleID))
  }
  ans <- vapply(
    cols,
    function(z) sum(dt[[z]] * w, na.rm = TRUE) / sum(w),
    numeric(1)
  )
  ans <- ans / sum(ans)
  ans
}

unweighted_one <- function(dt, cols) {
  ans <- vapply(
    cols,
    function(z) mean(dt[[z]], na.rm = TRUE),
    numeric(1)
  )
  ans <- ans / sum(ans)
  ans
}

official_rows <- list()
seonly_rows <- list()

for (s in sample_order) {

  x <- spot_all[SampleID == s]
  if (nrow(x) == 0) stop("No saved spots for ", s)

  off_w <- weighted_one(x, MODEL_OUTPUT_LEVELS)
  off_u <- unweighted_one(x, MODEL_OUTPUT_LEVELS)

  seonly_cols <- paste0("SEonly_", SE_LEVELS)
  se_w <- weighted_one(x, seonly_cols)
  se_u <- unweighted_one(x, seonly_cols)
  names(se_w) <- SE_LEVELS
  names(se_u) <- SE_LEVELS

  official_rows[[paste0(s, "_w")]] <- data.table(
    SampleID = s,
    Metric = "Official_weighted",
    as.list(off_w)
  )

  official_rows[[paste0(s, "_u")]] <- data.table(
    SampleID = s,
    Metric = "Official_unweighted",
    as.list(off_u)
  )

  seonly_rows[[paste0(s, "_w")]] <- data.table(
    SampleID = s,
    Metric = "SEonly_weighted",
    as.list(se_w)
  )

  seonly_rows[[paste0(s, "_u")]] <- data.table(
    SampleID = s,
    Metric = "SEonly_unweighted",
    as.list(se_u)
  )
}

official_wide <- rbindlist(official_rows, fill = TRUE)
seonly_wide <- rbindlist(seonly_rows, fill = TRUE)

sample_meta <- manifest[, .(
  SampleID,
  Dataset,
  PatientID,
  CancerType,
  DiseaseStatus,
  TissueSite,
  SampleOrder
)]

official_wide <- merge(
  official_wide, sample_meta,
  by = "SampleID", all.x = TRUE, sort = FALSE
)

seonly_wide <- merge(
  seonly_wide, sample_meta,
  by = "SampleID", all.x = TRUE, sort = FALSE
)

official_wide[, MetricOrder := match(
  Metric, c("Official_weighted", "Official_unweighted")
)]
setorder(official_wide, MetricOrder, SampleOrder)
official_wide[, MetricOrder := NULL]

seonly_wide[, MetricOrder := match(
  Metric, c("SEonly_weighted", "SEonly_unweighted")
)]
setorder(seonly_wide, MetricOrder, SampleOrder)
seonly_wide[, MetricOrder := NULL]

fwrite(
  official_wide,
  file.path(TABLE_DIR, "GSE225857_sample_SE_abundance_official.tsv"),
  sep = "\t"
)

fwrite(
  seonly_wide,
  file.path(TABLE_DIR, "GSE225857_sample_SEonly_composition.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 2. Long tables + descriptive PT-LM summary
# ------------------------------------------------------------------------------

official_long <- melt(
  official_wide,
  id.vars = c(
    "SampleID", "Metric", "Dataset", "PatientID",
    "CancerType", "DiseaseStatus", "TissueSite", "SampleOrder"
  ),
  measure.vars = MODEL_OUTPUT_LEVELS,
  variable.name = "SE",
  value.name = "Abundance"
)

seonly_long <- melt(
  seonly_wide,
  id.vars = c(
    "SampleID", "Metric", "Dataset", "PatientID",
    "CancerType", "DiseaseStatus", "TissueSite", "SampleOrder"
  ),
  measure.vars = SE_LEVELS,
  variable.name = "SE",
  value.name = "Abundance"
)

fwrite(
  official_long,
  file.path(TABLE_DIR, "GSE225857_sample_SE_abundance_official_long.tsv"),
  sep = "\t"
)

fwrite(
  seonly_long,
  file.path(TABLE_DIR, "GSE225857_sample_SEonly_composition_long.tsv"),
  sep = "\t"
)

make_pt_lm_descriptive <- function(dt, metric_filter) {

  x <- dt[Metric == metric_filter & SE %in% SE_LEVELS]

  summary <- x[, .(
    nSlides = .N,
    Median = safe_median(Abundance),
    Mean = safe_mean(Abundance),
    Min = min(Abundance, na.rm = TRUE),
    Max = max(Abundance, na.rm = TRUE)
  ), by = .(SE, DiseaseStatus)]

  wide <- dcast(
    summary,
    SE ~ DiseaseStatus,
    value.var = c("nSlides", "Median", "Mean", "Min", "Max")
  )

  if (all(c("Median_PT", "Median_LM") %in% names(wide))) {
    wide[, DeltaMedian_LM_minus_PT := Median_LM - Median_PT]
  }

  wide[, Metric := metric_filter]
  wide
}

pt_lm_desc <- rbindlist(
  list(
    make_pt_lm_descriptive(official_long, "Official_weighted"),
    make_pt_lm_descriptive(seonly_long, "SEonly_weighted")
  ),
  fill = TRUE
)

fwrite(
  pt_lm_desc,
  file.path(TABLE_DIR, "GSE225857_PT_LM_SE_descriptive_summary.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 3. Plots
# ------------------------------------------------------------------------------

landscape_dt <- seonly_long[Metric == "SEonly_weighted"]
landscape_dt[, SampleID := factor(SampleID, levels = sample_order)]
landscape_dt[, SE := factor(SE, levels = SE_LEVELS)]

p_heat <- ggplot(
  landscape_dt,
  aes(x = SE, y = SampleID, fill = Abundance)
) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", Abundance)), size = 3) +
  scale_fill_viridis_c(
    option = "C",
    name = "Weighted\nSE-only\ncomposition"
  ) +
  labs(
    x = NULL, y = NULL,
    title = "GSE225857 All-9-SE spatial landscape",
    subtitle = "Cell-number-weighted slide-level SE composition; NonSE excluded and SE1-SE9 renormalized."
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())

ggsave(
  file.path(PLOT_DIR, "GSE225857_All9SE_sample_landscape_heatmap.png"),
  p_heat, width = 9.0, height = 5.4, dpi = 320
)

official_plot_dt <- official_long[Metric == "Official_weighted"]
official_plot_dt[, SampleID := factor(SampleID, levels = sample_order)]
official_plot_dt[, SE := factor(SE, levels = MODEL_OUTPUT_LEVELS)]

p_official <- ggplot(
  official_plot_dt,
  aes(x = SampleID, y = Abundance, fill = SE)
) +
  geom_col(width = 0.8) +
  labs(
    x = NULL,
    y = "Cell-number-weighted fraction",
    title = "GSE225857 Spatial EcoTyper deconvolution",
    subtitle = "Official output representation: NonSE + SE1-SE9 sum to 1."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

ggsave(
  file.path(PLOT_DIR, "GSE225857_Official_SE_NonSE_stacked_bar.png"),
  p_official, width = 9.5, height = 5.2, dpi = 320
)

focus_dt <- seonly_long[
  Metric == "SEonly_weighted" & SE %in% FOCUS_SE
]
focus_dt[, SampleID := factor(SampleID, levels = sample_order)]
focus_dt[, DiseaseStatus := factor(DiseaseStatus, levels = c("PT", "LM"))]
focus_dt[, SE := factor(SE, levels = FOCUS_SE)]

p_focus <- ggplot(
  focus_dt,
  aes(x = DiseaseStatus, y = Abundance)
) +
  geom_point(
    aes(shape = SampleID),
    size = 3,
    position = position_jitter(width = 0.06, height = 0)
  ) +
  facet_wrap(~SE, scales = "free_y", nrow = 1) +
  labs(
    x = NULL,
    y = "Cell-number-weighted SE-only composition",
    title = "GSE225857 spatial SE5 / SE7 — slide-level descriptive comparison",
    subtitle = "4 unpaired PT slides vs 2 unpaired liver-metastasis slides; no spot-level inferential test."
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())

ggsave(
  file.path(PLOT_DIR, "GSE225857_SE5_SE7_slide_level_descriptive.png"),
  p_focus, width = 8.2, height = 4.8, dpi = 320
)

# Spatial maps from saved spot table
spatial_long <- melt(
  spot_all,
  id.vars = c(
    "Dataset", "SampleID", "PatientID",
    "CancerType", "DiseaseStatus",
    "TissueSite", "Barcode", "X", "Y"
  ),
  measure.vars = SE_LEVELS,
  variable.name = "SE",
  value.name = "Abundance"
)

spatial_long[, SampleID := factor(SampleID, levels = sample_order)]
spatial_long[, SE := factor(SE, levels = SE_LEVELS)]

for (se in SE_LEVELS) {

  x <- spatial_long[SE == se]
  lo <- safe_quantile(x$Abundance, 0.01)
  hi <- safe_quantile(x$Abundance, 0.99)

  p <- ggplot(
    x,
    aes(x = X, y = Y, color = Abundance)
  ) +
    geom_point(size = 0.45, alpha = 0.95) +
    facet_wrap(~SampleID, scales = "free", ncol = 3) +
    scale_color_viridis_c(
      option = "C",
      limits = c(lo, hi),
      oob = scales::squish,
      name = paste0(se, "\nfraction")
    ) +
    labs(
      x = NULL, y = NULL,
      title = paste0("GSE225857 spatial ", se),
      subtitle = "Unsmoothed DeconvoluteSE fraction; common 1st-99th percentile color scale."
    ) +
    theme_void(base_size = 10) +
    theme(
      strip.text = element_text(size = 10),
      legend.position = "right"
    )

  ggsave(
    file.path(
      SPATIAL_PLOT_DIR,
      paste0("GSE225857_", se, "_across_6slides.png")
    ),
    p, width = 10.5, height = 7.0, dpi = 320
  )
}

dominant_dt <- spot_all[, .(
  SampleID, DiseaseStatus, X, Y, DominantSE
)]
dominant_dt[, SampleID := factor(SampleID, levels = sample_order)]
dominant_dt[, DominantSE := factor(DominantSE, levels = SE_LEVELS)]

p_dom <- ggplot(
  dominant_dt,
  aes(x = X, y = Y, color = DominantSE)
) +
  geom_point(size = 0.45, alpha = 0.95) +
  facet_wrap(~SampleID, scales = "free", ncol = 3) +
  labs(
    x = NULL, y = NULL,
    color = "Dominant SE",
    title = "GSE225857 dominant spatial ecotype",
    subtitle = "Dominant label is defined only among SE1-SE9."
  ) +
  theme_void(base_size = 10)

ggsave(
  file.path(
    SPATIAL_PLOT_DIR,
    "GSE225857_DominantSE_across_6slides.png"
  ),
  p_dom, width = 10.5, height = 7.0, dpi = 320
)

focus_spatial <- spatial_long[SE %in% FOCUS_SE]

p_focus_spatial <- ggplot(
  focus_spatial,
  aes(x = X, y = Y, color = Abundance)
) +
  geom_point(size = 0.35, alpha = 0.95) +
  facet_grid(SE ~ SampleID, scales = "free") +
  scale_color_viridis_c(option = "C", name = "Fraction") +
  labs(
    x = NULL, y = NULL,
    title = "GSE225857 spatial SE5 and SE7",
    subtitle = "Unsmoothed official DeconvoluteSE fractions."
  ) +
  theme_void(base_size = 9)

ggsave(
  file.path(
    SPATIAL_PLOT_DIR,
    "GSE225857_SE5_SE7_all6slides_coordinate_map.png"
  ),
  p_focus_spatial, width = 14.0, height = 5.8, dpi = 320
)

# ------------------------------------------------------------------------------
# 4. Resume report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "GSE225857_M5_2_1_RESUME_report.txt"
)

sink(report_file)

cat("GSE225857 M5.2.1 — RESUMED AFTER SORTING ERROR\n")
cat("================================================\n\n")

cat("The six SpatialEcoTyper deconvolutions were NOT rerun.\n")
cat("This script resumed from:\n")
cat(SPOT_FILE, "\n\n")

if (nrow(deconv_audit) > 0) {
  cat("DECONVOLUTION AUDIT FROM PREVIOUS RUN\n")
  print(deconv_audit)
  cat("\n")
}

cat("CELL-NUMBER-WEIGHTED SE-ONLY SAMPLE COMPOSITION\n")
print(
  seonly_wide[
    Metric == "SEonly_weighted",
    c("SampleID", "DiseaseStatus", SE_LEVELS),
    with = FALSE
  ]
)
cat("\n")

cat("SE5 / SE7 DESCRIPTIVE PT-vs-LM SUMMARY\n")
print(pt_lm_desc[SE %in% FOCUS_SE])
cat("\n")

cat("Resume completed successfully.\n")

sink()

message("M5.2.1 resume completed.")
message("Report: ", report_file)
