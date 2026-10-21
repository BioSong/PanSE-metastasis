#!/usr/bin/env Rscript

# Figure 2C — Patient-balanced cross-cancer separation
# Version: v2
#
# Scientific role:
#   Show the distribution of the patient-balanced change in mean
#   cross-cancer Aitchison distance across 10,000 repeated downsampling
#   iterations.
#
# Quantity:
#   mean cross-cancer distance difference = HM - PT
#
# Important:
#   The iteration frequency is a robustness measure, not a formal P value.
#
# Frozen input:
#   results/01_panCancer_LM/M3_host_organ_convergence/
#     M3_3_patient_balanced/
#       M3_3_balanced_iteration_summary.tsv.gz
#
# Output directory:
#   ./SE_metastasis/Figures/Figure 2/Figure 2C/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

# ------------------------------------------------------------
# 0. Locate project
# ------------------------------------------------------------
REL_INPUT <- file.path(
  "results",
  "01_panCancer_LM",
  "M3_host_organ_convergence",
  "M3_3_patient_balanced",
  "M3_3_balanced_iteration_summary.tsv.gz"
)

PROJECT_CANDIDATES <- unique(c(
  "./SE_metastasis",
  ".",
  "/Users/kai/BaiduSyncdisk/SE_metastasis"
))

project_ok <- vapply(
  PROJECT_CANDIDATES,
  function(x) file.exists(file.path(x, REL_INPUT)),
  logical(1)
)

if (!any(project_ok)) {
  stop(
    paste0(
      "Cannot locate the frozen M3.3 iteration summary.\n",
      "Expected relative path:\n  ", REL_INPUT, "\n",
      "Checked project roots:\n  ",
      paste(PROJECT_CANDIDATES, collapse = "\n  ")
    ),
    call. = FALSE
  )
}

PROJECT_DIR <- PROJECT_CANDIDATES[which(project_ok)[1]]
INPUT_FILE <- file.path(PROJECT_DIR, REL_INPUT)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "Figures",
  "Figure 2",
  "Figure 2C"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Figure settings
# ------------------------------------------------------------
FONT_FAMILY <- "Arial"

# Compact panel intended to sit next to Fig. 2B.
OUT_WIDTH_MM <- 68
OUT_HEIGHT_MM <- 58

FILL_COLOR <- "#7FA6C9"
LINE_COLOR <- "#3F6688"
ZERO_COLOR <- "#777777"
TEXT_COLOR <- "#222222"

# ------------------------------------------------------------
# 2. Read frozen resampling output
# ------------------------------------------------------------
dt <- fread(
  INPUT_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

if (!nrow(dt)) {
  stop("The M3.3 iteration summary is empty.", call. = FALSE)
}

# ------------------------------------------------------------
# 3. Identify / reconstruct HM-PT mean-distance difference
# ------------------------------------------------------------
nms <- names(dt)

numeric_cols <- nms[
  vapply(
    dt,
    function(x) is.numeric(x) || is.integer(x),
    logical(1)
  )
]

if (!length(numeric_cols)) {
  stop(
    paste0(
      "No numeric columns found in:\n  ", INPUT_FILE, "\n",
      "Columns: ", paste(nms, collapse = ", ")
    ),
    call. = FALSE
  )
}

score_pt_mean <- function(x) {
  z <- tolower(x)
  s <- 0
  if (grepl("pt", z)) s <- s + 6
  if (grepl("mean", z)) s <- s + 4
  if (grepl("distance|dist", z)) s <- s + 4
  if (grepl("cross", z) && grepl("cancer", z)) s <- s + 2
  if (grepl("delta|diff|minus|hm", z)) s <- s - 8
  if (grepl("median|pair|count|number|iter|seed", z)) s <- s - 4
  s
}

score_hm_mean <- function(x) {
  z <- tolower(x)
  s <- 0
  if (grepl("hm", z)) s <- s + 6
  if (grepl("mean", z)) s <- s + 4
  if (grepl("distance|dist", z)) s <- s + 4
  if (grepl("cross", z) && grepl("cancer", z)) s <- s + 2
  if (grepl("delta|diff|minus|pt", z)) s <- s - 8
  if (grepl("median|pair|count|number|iter|seed", z)) s <- s - 4
  s
}

score_delta <- function(x) {
  z <- tolower(x)
  s <- 0
  if (grepl("delta|diff|difference|minus", z)) s <- s + 8
  if (grepl("mean", z)) s <- s + 3
  if (grepl("distance|dist", z)) s <- s + 4
  if (grepl("cross", z) && grepl("cancer", z)) s <- s + 2
  if (grepl("hm", z) && grepl("pt", z)) s <- s + 2
  if (grepl("median|pair|count|number|iter|seed", z)) s <- s - 5
  s
}

pt_scores <- vapply(numeric_cols, score_pt_mean, numeric(1))
hm_scores <- vapply(numeric_cols, score_hm_mean, numeric(1))
delta_scores <- vapply(numeric_cols, score_delta, numeric(1))

pt_col <- numeric_cols[which.max(pt_scores)]
hm_col <- numeric_cols[which.max(hm_scores)]
delta_col <- numeric_cols[which.max(delta_scores)]

if (max(pt_scores) >= 8 && max(hm_scores) >= 8 && pt_col != hm_col) {
  message("Using PT mean-distance column: ", pt_col)
  message("Using HM mean-distance column: ", hm_col)

  plot_dt <- data.table(
    PT_Mean = suppressWarnings(as.numeric(dt[[pt_col]])),
    HM_Mean = suppressWarnings(as.numeric(dt[[hm_col]]))
  )
  plot_dt[, Delta := HM_Mean - PT_Mean]

} else if (max(delta_scores) >= 10) {
  message("Using explicit HM-PT difference column: ", delta_col)
  plot_dt <- data.table(
    Delta = suppressWarnings(as.numeric(dt[[delta_col]]))
  )
} else {
  stop(
    paste0(
      "Could not identify PT/HM mean-distance columns or an explicit HM-PT difference column.\n",
      "Numeric columns were:\n  ", paste(numeric_cols, collapse = ", "), "\n\n",
      "Please inspect names(dt) in the frozen M3.3 table."
    ),
    call. = FALSE
  )
}

plot_dt <- plot_dt[is.finite(Delta)]

qa_med <- median(plot_dt$Delta)
qa_q025 <- as.numeric(quantile(plot_dt$Delta, 0.025, names = FALSE))
qa_q975 <- as.numeric(quantile(plot_dt$Delta, 0.975, names = FALSE))

if (
  abs(qa_med - 1.1747) > 0.03 ||
  abs(qa_q025 - 0.5354) > 0.05 ||
  abs(qa_q975 - 1.6273) > 0.05
) {
  stop(
    paste0(
      "The extracted HM-PT distribution does not match the frozen M3.3 result.\n",
      sprintf("Observed: median=%.4f; 2.5%%=%.4f; 97.5%%=%.4f\n", qa_med, qa_q025, qa_q975),
      "Expected approximately: median=1.1747; 2.5%=0.5354; 97.5%=1.6273.\n",
      "This QA prevents plotting the wrong summary column."
    ),
    call. = FALSE
  )
}

# ------------------------------------------------------------
# 4. QA and summary statistics
# ------------------------------------------------------------
n_iter <- nrow(plot_dt)

if (n_iter < 1000L) {
  warning(
    "Only ", n_iter,
    " valid iterations were found; expected approximately 10,000."
  )
}

med <- median(plot_dt$Delta)
q025 <- as.numeric(quantile(plot_dt$Delta, 0.025, names = FALSE))
q975 <- as.numeric(quantile(plot_dt$Delta, 0.975, names = FALSE))
prop_pos <- mean(plot_dt$Delta > 0)

summary_dt <- data.table(
  nIterations = n_iter,
  Median = med,
  Q025 = q025,
  Q975 = q975,
  FractionPositive = prop_pos
)

fwrite(
  plot_dt,
  file.path(
    OUT_DIR,
    "Fig2C_patientBalanced_deltaMean_plotdata_v2.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_dt,
  file.path(
    OUT_DIR,
    "Fig2C_patientBalanced_deltaMean_summary_v2.tsv"
  ),
  sep = "\t"
)

message(
  sprintf(
    "n=%d; median=%.4f; 2.5%%=%.4f; 97.5%%=%.4f; fraction >0=%.5f",
    n_iter, med, q025, q975, prop_pos
  )
)

# ------------------------------------------------------------
# 5. Annotation positions
# ------------------------------------------------------------
dens <- density(plot_dt$Delta, n = 1024)
y_max <- max(dens$y)

x_rng <- range(plot_dt$Delta, finite = TRUE)
x_span <- diff(x_rng)

# Keep enough room for the zero reference even if all resamples are positive.
x_left <- min(-0.15, x_rng[1] - 0.06 * x_span)
x_right <- x_rng[2] + 0.05 * x_span

annot_text <- sprintf(
  "Median = %.2f\n2.5–97.5%% = %.2f to %.2f\n%.2f%% of iterations > 0",
  med,
  q025,
  q975,
  100 * prop_pos
)

# ------------------------------------------------------------
# 6. Plot
# ------------------------------------------------------------
p <- ggplot(plot_dt, aes(x = Delta)) +

  geom_density(
    aes(y = after_stat(density)),
    fill = FILL_COLOR,
    color = LINE_COLOR,
    alpha = 0.42,
    linewidth = 0.55,
    adjust = 1.0
  ) +

  # Zero = no change in mean cross-cancer distance.
  geom_vline(
    xintercept = 0,
    linewidth = 0.42,
    linetype = "22",
    color = ZERO_COLOR
  ) +

  # Median
  geom_vline(
    xintercept = med,
    linewidth = 0.75,
    color = LINE_COLOR
  ) +

  # 95% resampling interval shown as a horizontal bar near the baseline.
  annotate(
    "segment",
    x = q025,
    xend = q975,
    y = y_max * 0.055,
    yend = y_max * 0.055,
    linewidth = 1.15,
    lineend = "round",
    color = LINE_COLOR
  ) +

  annotate(
    "point",
    x = med,
    y = y_max * 0.055,
    size = 2.2,
    shape = 21,
    stroke = 0.5,
    fill = "white",
    color = LINE_COLOR
  ) +

  annotate(
    "text",
    x = x_right - 0.02 * (x_right - x_left),
    y = y_max * 0.95,
    label = annot_text,
    hjust = 1,
    vjust = 1,
    family = FONT_FAMILY,
    size = 5.8 / 2.845,
    lineheight = 1.05,
    color = TEXT_COLOR
  ) +

  scale_x_continuous(
    limits = c(x_left, x_right),
    expand = expansion(mult = c(0, 0))
  ) +

  scale_y_continuous(
    limits = c(0, y_max * 1.08),
    expand = expansion(mult = c(0, 0))
  ) +

  labs(
    title = "Patient-balanced cross-cancer separation",
    subtitle = sprintf("%s repeated downsampling iterations", comma(n_iter)),
    x = "Mean cross-cancer distance difference (HM − PT)",
    y = "Density",
    tag = "C"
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
      size = 9.2,
      face = "plain",
      hjust = 0,
      vjust = 1
    ),
    plot.tag.position = c(0.002, 0.998),

    plot.title = element_text(
      family = FONT_FAMILY,
      size = 8.0,
      face = "bold",
      hjust = 0,
      margin = margin(b = 0.8)
    ),

    plot.subtitle = element_text(
      family = FONT_FAMILY,
      size = 6.3,
      color = "#555555",
      hjust = 0,
      margin = margin(b = 3.0)
    ),

    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = 6.4,
      margin = margin(t = 3)
    ),

    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = 6.2,
      margin = margin(r = 3)
    ),

    axis.text = element_text(
      family = FONT_FAMILY,
      size = 5.9,
      color = "#222222"
    ),

    axis.line = element_line(
      linewidth = 0.33,
      color = "#222222"
    ),

    axis.ticks = element_line(
      linewidth = 0.23,
      color = "#222222"
    ),

    plot.margin = margin(
      t = 4,
      r = 3,
      b = 1,
      l = 2.5
    )
  )

# ------------------------------------------------------------
# 7. Export
# ------------------------------------------------------------
PDF_FILE <- file.path(
  OUT_DIR,
  "Fig2C_patientBalanced_crossCancer_separation_v2.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig2C_patientBalanced_crossCancer_separation_v2.png"
)

ggsave(
  PDF_FILE,
  p,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  PNG_FILE,
  p,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  dpi = 600,
  bg = "white"
)

message("\nFigure 2C v2 completed.")
message("Input:   ", INPUT_FILE)
message("PDF:     ", PDF_FILE)
message("PNG:     ", PNG_FILE)
message(
  "Summary: ",
  file.path(
    OUT_DIR,
    "Fig2C_patientBalanced_deltaMean_summary_v2.tsv"
  )
)
