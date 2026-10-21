#!/usr/bin/env Rscript

# Figure 1E — Cancer-specific PT→HM SE rewiring
# Version: v1
#
# Main display:
#   8 cancer origins × SE1–SE9 signed ΔCLR heatmap
#   ΔCLR = HM − PT
#   red = positive, blue = negative
#
# Scientific role:
#   Show that metastatic SE identity rewiring is heterogeneous across
#   cancer origins rather than following one universal SE transition.
#
# IMPORTANT:
#   This script DOES NOT recompute the M2.4 statistics from raw data.
#   It only reads the frozen cancer-level M2.4 ΔCLR result table.
#
# Output directory:
#   ./SE_metastasis/Figures/Figure 1/Figure 1E/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

# ------------------------------------------------------------
# 0. Settings
# ------------------------------------------------------------
PROJECT_DIR <- "./SE_metastasis"
OUT_DIR <- file.path(PROJECT_DIR, "Figures", "Figure 1", "Figure 1E")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAMILY <- "Arial"
OUT_WIDTH_MM <- 82
OUT_HEIGHT_MM <- 61

CANCER_LEVELS <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET")
SE_LEVELS <- paste0("SE", 1:9)

NEG_COLOR <- "#3B6FB6"
MID_COLOR <- "#FFFFFF"
POS_COLOR <- "#C94440"

# ------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------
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

normalize_cancer <- function(x) {
  y <- toupper(trimws(as.character(x)))

  y[y %in% c("COLORECTAL", "COLORECTAL CANCER", "COLORECTAL_CANCER")] <- "CRC"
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

normalize_se <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y <- gsub("^SPATIAL[_ ]?ECOTYPE[_ ]?", "SE", y)
  y <- gsub("^ECOTYPE[_ ]?", "SE", y)
  y <- gsub("^SE[_ -]?", "SE", y)
  y
}

# ------------------------------------------------------------
# 2. Find the frozen M2.4 cancer-level ΔCLR result by CONTENT
# ------------------------------------------------------------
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
scan_files <- all_files[!is.na(fi$size) & fi$size <= 100 * 1024^2]

candidates <- list()

for (f in scan_files) {
  h <- tryCatch(read_table(f, nrows = 5L), error = function(e) NULL)
  if (is.null(h) || ncol(h) < 3L) next

  nms <- names(h)

  cancer_col <- pick_col(nms, c(
    "CancerType", "Cancer", "cancer_type", "cancer",
    "Origin", "PrimaryOrigin"
  ))

  se_col <- pick_col(nms, c(
    "SE", "SpatialEcotype", "Spatial_Ecotype",
    "Ecotype", "SE_ID", "SEID"
  ))

  delta_col <- pick_col(nms, c(
    "DeltaCLR", "deltaCLR", "delta_clr", "Delta_CLR",
    "dCLR", "delta_clr_mean", "MeanDeltaCLR",
    "median_deltaCLR", "MedianDeltaCLR",
    "HM_minus_PT_CLR", "HMminusPT_CLR",
    "Delta", "delta"
  ))

  score <- 0
  if (!is.na(cancer_col)) score <- score + 6
  if (!is.na(se_col)) score <- score + 6
  if (!is.na(delta_col)) score <- score + 10

  b <- basename(f)
  score <- score + 6 * grepl("M2[_\\.-]?4", b, ignore.case = TRUE)
  score <- score + 5 * grepl("rewir|delta", b, ignore.case = TRUE)
  score <- score + 4 * grepl("clr", b, ignore.case = TRUE)
  score <- score + 3 * grepl("cancer", b, ignore.case = TRUE)

  # Down-rank later M4 tables, paired-only patient tables, etc.
  score <- score - 5 * grepl("M4", b, ignore.case = TRUE)
  score <- score - 5 * grepl("patient.*paired|paired.*patient", b, ignore.case = TRUE)
  score <- score - 4 * grepl("prevalence|shannon|diversity", b, ignore.case = TRUE)

  if (score >= 18) {
    candidates[[length(candidates) + 1L]] <- data.table(
      file = f,
      score = score,
      cancer_col = cancer_col,
      se_col = se_col,
      delta_col = delta_col
    )
  }
}

if (!length(candidates)) {
  stop(
    paste0(
      "Cannot locate the frozen M2.4 cancer-level ΔCLR result table.\n",
      "Expected content: CancerType + SE + ΔCLR (HM − PT).\n",
      "This Figure script intentionally does NOT recompute ΔCLR from upstream data.\n",
      "Please restore/locate the original M2.4 result table first."
    ),
    call. = FALSE
  )
}

cand <- rbindlist(candidates)
setorder(cand, -score, file)

message("Top candidate M2.4 tables:")
print(cand[1:min(.N, 8), .(score, file)])

INPUT_FILE <- cand$file[[1]]
message("\nSelected input: ", INPUT_FILE)

raw <- read_table(INPUT_FILE)

# ------------------------------------------------------------
# 3. Standardize columns
# ------------------------------------------------------------
nms <- names(raw)

cancer_col <- pick_col(nms, c(
  "CancerType", "Cancer", "cancer_type", "cancer",
  "Origin", "PrimaryOrigin"
))

se_col <- pick_col(nms, c(
  "SE", "SpatialEcotype", "Spatial_Ecotype",
  "Ecotype", "SE_ID", "SEID"
))

delta_col <- pick_col(nms, c(
  "DeltaCLR", "deltaCLR", "delta_clr", "Delta_CLR",
  "dCLR", "delta_clr_mean", "MeanDeltaCLR",
  "median_deltaCLR", "MedianDeltaCLR",
  "HM_minus_PT_CLR", "HMminusPT_CLR",
  "Delta", "delta"
))

if (any(is.na(c(cancer_col, se_col, delta_col)))) {
  stop("Selected M2.4 table lacks CancerType, SE, or ΔCLR column.", call. = FALSE)
}

dt <- raw[, .(
  CancerType = get(cancer_col),
  SE = get(se_col),
  DeltaCLR = suppressWarnings(as.numeric(get(delta_col)))
)]

dt[, CancerType := normalize_cancer(CancerType)]
dt[, SE := normalize_se(SE)]

dt <- dt[
  CancerType %in% CANCER_LEVELS &
    SE %in% SE_LEVELS &
    is.finite(DeltaCLR)
]

if (!nrow(dt)) {
  stop("No usable Full-8 CancerType × SE ΔCLR rows remain.", call. = FALSE)
}

# Collapse accidental duplicate rows only if they are numerically identical.
dup_check <- dt[, .(
  n = .N,
  min_delta = min(DeltaCLR),
  max_delta = max(DeltaCLR)
), by = .(CancerType, SE)]

bad_dup <- dup_check[n > 1 & abs(max_delta - min_delta) > 1e-10]

if (nrow(bad_dup)) {
  print(bad_dup)
  stop(
    paste0(
      "Multiple non-identical ΔCLR values exist for the same CancerType × SE.\n",
      "The script will not choose among them automatically."
    ),
    call. = FALSE
  )
}

dt <- dt[, .(DeltaCLR = unique(DeltaCLR)[1]), by = .(CancerType, SE)]

# ------------------------------------------------------------
# 4. Hard QA: expect a complete 8 × 9 grid
# ------------------------------------------------------------
expected <- CJ(
  CancerType = CANCER_LEVELS,
  SE = SE_LEVELS,
  unique = TRUE
)

qa <- merge(
  expected,
  dt,
  by = c("CancerType", "SE"),
  all.x = TRUE
)

missing_cells <- qa[is.na(DeltaCLR)]

if (nrow(missing_cells)) {
  print(missing_cells)
  stop(
    paste0(
      "The frozen M2.4 table is incomplete for the main Figure 1E grid.\n",
      "Expected 8 cancers × 9 SEs = 72 values."
    ),
    call. = FALSE
  )
}

dt <- qa

message(sprintf("QA passed: %d / 72 CancerType × SE cells available.", nrow(dt)))

# ------------------------------------------------------------
# 5. Plot preparation
# ------------------------------------------------------------
dt[, CancerType := factor(CancerType, levels = rev(CANCER_LEVELS))]
dt[, SE := factor(SE, levels = SE_LEVELS)]

max_abs <- max(abs(dt$DeltaCLR), na.rm = TRUE)

if (!is.finite(max_abs) || max_abs <= 0) {
  stop("ΔCLR range is invalid or all values are zero.", call. = FALSE)
}

# Make legend endpoints human-readable without changing actual color limits.
pretty_limit <- pretty(c(-max_abs, max_abs), n = 5)
pretty_limit <- max(abs(pretty_limit))
if (!is.finite(pretty_limit) || pretty_limit <= 0) pretty_limit <- max_abs

message(sprintf(
  "Observed ΔCLR range: %.3f to %.3f; symmetric color limit: ±%.3f",
  min(dt$DeltaCLR), max(dt$DeltaCLR), pretty_limit
))

# Save exact plotting data.
fwrite(
  dt[, .(
    CancerType = as.character(CancerType),
    SE = as.character(SE),
    DeltaCLR
  )],
  file.path(
    OUT_DIR,
    "Fig1E_cancer_specific_deltaCLR_plotdata_v1.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 6. Heatmap
# ------------------------------------------------------------
p <- ggplot(dt, aes(x = SE, y = CancerType, fill = DeltaCLR)) +
  geom_tile(
    color = "white",
    linewidth = 0.45,
    width = 0.96,
    height = 0.94
  ) +
  scale_fill_gradient2(
    low = NEG_COLOR,
    mid = MID_COLOR,
    high = POS_COLOR,
    midpoint = 0,
    limits = c(-pretty_limit, pretty_limit),
    oob = squish,
    name = expression(Delta * "CLR"),
    guide = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = grid::unit(24, "mm"),
      barheight = grid::unit(2.8, "mm"),
      ticks.colour = "#444444",
      frame.colour = "#666666"
    )
  ) +
  labs(
    title = "Cancer-specific SE rewiring",
    subtitle = expression("Patient-equal " * Delta * "CLR (HM \u2212 PT)"),
    x = NULL,
    y = NULL,
    tag = "E"
  ) +
  coord_fixed(ratio = 0.82, clip = "off") +
  theme_minimal(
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
      margin = margin(b = 1)
    ),

    plot.subtitle = element_text(
      family = FONT_FAMILY,
      size = 6.5,
      color = "#555555",
      hjust = 0,
      margin = margin(b = 4)
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 6.4,
      face = "bold",
      color = "#222222",
      angle = 0,
      vjust = 0.5
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 6.4,
      color = "#222222",
      margin = margin(r = 3)
    ),

    axis.ticks = element_blank(),
    panel.grid = element_blank(),

    legend.position = "bottom",
    legend.title = element_text(
      family = FONT_FAMILY,
      size = 6.2
    ),
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 5.8
    ),
    legend.margin = margin(t = 2, b = 0),

    plot.margin = margin(
      t = 5,
      r = 3,
      b = 1,
      l = 6
    )
  )

# ------------------------------------------------------------
# 7. Export
# ------------------------------------------------------------
pdf_file <- file.path(
  OUT_DIR,
  "Fig1E_cancer_specific_deltaCLR_heatmap_v1.pdf"
)

png_file <- file.path(
  OUT_DIR,
  "Fig1E_cancer_specific_deltaCLR_heatmap_v1.png"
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

message("\nFigure 1E v1 completed.")
message("Input: ", INPUT_FILE)
message("PDF:   ", pdf_file)
message("PNG:   ", png_file)
message(
  "Data:  ",
  file.path(
    OUT_DIR,
    "Fig1E_cancer_specific_deltaCLR_plotdata_v1.tsv"
  )
)
