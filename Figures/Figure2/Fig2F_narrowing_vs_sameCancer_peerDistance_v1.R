#!/usr/bin/env Rscript

# Figure 2F — Within-patient narrowing versus same-cancer peer-distance change
# Version: v1
#
# Main display:
#   x = change in normalized Shannon diversity (HM - PT)
#   y = change in same-cancer peer distance (HM - PT)
#
# Biological interpretation:
#   Negative x = within-patient ecological narrowing.
#   Positive y = the HM becomes more distant from other patients
#                of the same cancer type.
#
# Frozen M3.5 results:
#   evaluable paired patients = 10
#   6/10 have DeltaPeerDistance > 0
#   5/10 have DeltaShannonNormalized < 0 AND DeltaPeerDistance > 0
#   Spearman rho = -0.442; P = 0.200
#
# Input:
#   results/01_panCancer_LM/M3_host_organ_convergence/
#     M3_5_paired_multilevel_SE_structure/
#       M3_5_paired_patient_multilevel_SE_summary.tsv
#
# Output:
#   ./SE_metastasis/Figures/Figure 2/Figure 2F/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

# ------------------------------------------------------------
# 0. Locate project
# ------------------------------------------------------------
REL_DIR <- file.path(
  "results",
  "01_panCancer_LM",
  "M3_host_organ_convergence"
)

PROJECT_CANDIDATES <- unique(c(
  "./SE_metastasis",
  ".",
  "/Users/kai/BaiduSyncdisk/SE_metastasis"
))

project_ok <- vapply(
  PROJECT_CANDIDATES,
  function(x) dir.exists(file.path(x, REL_DIR)),
  logical(1)
)

if (!any(project_ok)) {
  stop(
    paste0(
      "Cannot locate M3_host_organ_convergence under the project directory.\n",
      "Checked:\n  ",
      paste(PROJECT_CANDIDATES, collapse = "\n  ")
    ),
    call. = FALSE
  )
}

PROJECT_DIR <- PROJECT_CANDIDATES[which(project_ok)[1]]
M3_DIR <- file.path(PROJECT_DIR, REL_DIR)

# M3.5 directory names varied slightly across working versions.
M35_CANDIDATE_FILES <- c(
  file.path(
    M3_DIR,
    "M3_5_paired_multilevel_SE_structure",
    "M3_5_paired_patient_multilevel_SE_summary.tsv"
  ),
  file.path(
    M3_DIR,
    "M3_5_paired_multilevel_structure",
    "M3_5_paired_patient_multilevel_SE_summary.tsv"
  ),
  file.path(
    M3_DIR,
    "M3_5_paired_patient_multilevel_SE_summary.tsv"
  )
)

existing <- M35_CANDIDATE_FILES[file.exists(M35_CANDIDATE_FILES)]

if (!length(existing)) {
  hits <- list.files(
    M3_DIR,
    pattern = "^M3_5_paired_patient_multilevel_SE_summary\\.tsv$",
    recursive = TRUE,
    full.names = TRUE
  )
  existing <- hits
}

if (!length(existing)) {
  stop(
    paste0(
      "Cannot locate M3_5_paired_patient_multilevel_SE_summary.tsv under:\n  ",
      M3_DIR
    ),
    call. = FALSE
  )
}

INPUT_FILE <- existing[1]

OUT_DIR <- file.path(
  PROJECT_DIR,
  "Figures",
  "Figure 2",
  "Figure 2F"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Figure settings
# ------------------------------------------------------------
FONT_FAMILY <- "Arial"

OUT_WIDTH_MM <- 67
OUT_HEIGHT_MM <- 60

CANCER_COLORS <- c(
  CRC   = "#1F5AA6",
  PDAC  = "#F2B134",
  GC    = "#F07C21",
  UVM   = "#7A4EAB",
  LUAD  = "#3C91D6",
  TNBC  = "#E83E8C",
  PNET  = "#8B5FBF",
  SINET = "#607D8B"
)

# Frozen M3.5 QA values.
REF_RHO <- -0.442
REF_P <- 0.200
REF_N <- 10L
REF_PEER_POS <- 6L
REF_NARROW_AND_PEER_POS <- 5L

# ------------------------------------------------------------
# 2. Read input
# ------------------------------------------------------------
dt <- fread(
  INPUT_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

nms <- names(dt)

pick_col <- function(candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit)) hit[1] else NA_character_
}

patient_col <- pick_col(c(
  "PatientID",
  "Patient",
  "patient_id",
  "patient"
))

cancer_col <- pick_col(c(
  "CancerType",
  "Cancer",
  "cancer_type",
  "Origin"
))

shannon_col <- pick_col(c(
  "DeltaShannonNormalized",
  "Delta_Shannon_Normalized",
  "DeltaShannon",
  "delta_shannon_normalized"
))

peer_col <- pick_col(c(
  "DeltaPeerDistance",
  "Delta_Peer_Distance",
  "MedianDeltaPeerDistance",
  "HM_minus_PT_PeerDistance",
  "delta_peer_distance"
))

if (is.na(shannon_col)) {
  cand <- grep(
    "delta.*shannon|shannon.*delta",
    nms,
    ignore.case = TRUE,
    value = TRUE
  )
  if (length(cand)) shannon_col <- cand[1]
}

if (is.na(peer_col)) {
  cand <- grep(
    "delta.*peer.*dist|peer.*dist.*delta|hm.*pt.*peer.*dist",
    nms,
    ignore.case = TRUE,
    value = TRUE
  )
  if (length(cand)) peer_col <- cand[1]
}

if (any(is.na(c(patient_col, cancer_col, shannon_col, peer_col)))) {
  stop(
    paste0(
      "Required M3.5 columns were not detected.\n",
      "Detected columns:\n  ",
      paste(nms, collapse = ", "), "\n\n",
      "Need PatientID, CancerType, DeltaShannonNormalized, DeltaPeerDistance."
    ),
    call. = FALSE
  )
}

plot_dt <- data.table(
  PatientID = as.character(dt[[patient_col]]),
  CancerType = toupper(trimws(as.character(dt[[cancer_col]]))),
  DeltaShannon = suppressWarnings(as.numeric(dt[[shannon_col]])),
  DeltaPeer = suppressWarnings(as.numeric(dt[[peer_col]]))
)

# Only patients with evaluable same-cancer peer reference enter this panel.
plot_dt <- plot_dt[
  is.finite(DeltaShannon) &
  is.finite(DeltaPeer)
]

# ------------------------------------------------------------
# 3. Hard QA
# ------------------------------------------------------------
if (nrow(plot_dt) != REF_N) {
  stop(
    sprintf(
      "Expected %d evaluable paired patients in M3.5, found %d.",
      REF_N,
      nrow(plot_dt)
    ),
    call. = FALSE
  )
}

rho_obs <- suppressWarnings(
  cor(
    plot_dt$DeltaShannon,
    plot_dt$DeltaPeer,
    method = "spearman"
  )
)

p_obs <- suppressWarnings(
  cor.test(
    plot_dt$DeltaShannon,
    plot_dt$DeltaPeer,
    method = "spearman",
    exact = FALSE
  )$p.value
)

n_peer_pos <- sum(plot_dt$DeltaPeer > 0)
n_both <- sum(
  plot_dt$DeltaShannon < 0 &
  plot_dt$DeltaPeer > 0
)

if (abs(rho_obs - REF_RHO) > 0.01) {
  stop(
    sprintf(
      "M3.5 rho QA failed: observed %.3f, expected approximately %.3f.",
      rho_obs,
      REF_RHO
    ),
    call. = FALSE
  )
}

if (abs(p_obs - REF_P) > 0.03) {
  stop(
    sprintf(
      "M3.5 P-value QA failed: observed %.3f, expected approximately %.3f.",
      p_obs,
      REF_P
    ),
    call. = FALSE
  )
}

if (n_peer_pos != REF_PEER_POS) {
  stop(
    sprintf(
      "M3.5 peer-distance direction QA failed: observed %d/10 > 0, expected %d/10.",
      n_peer_pos,
      REF_PEER_POS
    ),
    call. = FALSE
  )
}

if (n_both != REF_NARROW_AND_PEER_POS) {
  stop(
    sprintf(
      paste0(
        "M3.5 joint-direction QA failed: observed %d/10 with ",
        "DeltaShannon < 0 and DeltaPeerDistance > 0; expected %d/10."
      ),
      n_both,
      REF_NARROW_AND_PEER_POS
    ),
    call. = FALSE
  )
}

message(
  sprintf(
    paste0(
      "QA passed: n=%d; rho=%.3f; P=%.3f; ",
      "peer distance increased=%d/10; narrowing + increased peer distance=%d/10."
    ),
    nrow(plot_dt),
    rho_obs,
    p_obs,
    n_peer_pos,
    n_both
  )
)

# ------------------------------------------------------------
# 4. Plot preparation
# ------------------------------------------------------------
plot_dt[
  ,
  CancerType := factor(
    CancerType,
    levels = names(CANCER_COLORS)
  )
]

# Keep the plotting region visually balanced.
x_rng <- range(plot_dt$DeltaShannon, finite = TRUE)
y_rng <- range(plot_dt$DeltaPeer, finite = TRUE)

x_pad <- max(0.015, 0.12 * diff(x_rng))
y_pad <- max(0.15, 0.12 * diff(y_rng))

x_limits <- c(
  min(x_rng[1] - x_pad, -0.02),
  max(x_rng[2] + x_pad, 0.02)
)

y_limits <- c(
  min(y_rng[1] - y_pad, -0.20),
  max(y_rng[2] + y_pad, 0.20)
)

# Place the statistic in the least occupied upper corner.
stat_label <- sprintf(
  "Spearman \u03c1 = %.2f; P = %.3f",
  rho_obs,
  p_obs
)

fwrite(
  plot_dt,
  file.path(
    OUT_DIR,
    "Fig2F_narrowing_peerDistance_plotdata_v1.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 5. Plot
# ------------------------------------------------------------
p <- ggplot(
  plot_dt,
  aes(
    x = DeltaShannon,
    y = DeltaPeer
  )
) +

  geom_hline(
    yintercept = 0,
    linewidth = 0.35,
    linetype = "22",
    color = "#9A9A9A"
  ) +

  geom_vline(
    xintercept = 0,
    linewidth = 0.35,
    linetype = "22",
    color = "#9A9A9A"
  ) +

  geom_point(
    aes(
      fill = CancerType
    ),
    shape = 21,
    size = 3.1,
    stroke = 0.55,
    color = "white"
  ) +

  ggrepel::geom_text_repel(
    aes(
      label = PatientID,
      color = CancerType
    ),
    family = FONT_FAMILY,
    size = 5.4 / 2.845,
    box.padding = 0.25,
    point.padding = 0.20,
    min.segment.length = 0,
    segment.color = "#B5B5B5",
    segment.linewidth = 0.20,
    max.overlaps = Inf,
    seed = 20261004,
    show.legend = FALSE
  ) +

  annotate(
    "text",
    x = x_limits[1] + 0.03 * diff(x_limits),
    y = y_limits[2] - 0.03 * diff(y_limits),
    label = stat_label,
    hjust = 0,
    vjust = 1,
    family = FONT_FAMILY,
    size = 5.7 / 2.845,
    color = "#222222"
  ) +

  scale_fill_manual(
    values = CANCER_COLORS,
    drop = TRUE,
    guide = "none"
  ) +

  scale_color_manual(
    values = CANCER_COLORS,
    drop = TRUE,
    guide = "none"
  ) +

  scale_x_continuous(
    limits = x_limits,
    expand = expansion(mult = c(0, 0))
  ) +

  scale_y_continuous(
    limits = y_limits,
    expand = expansion(mult = c(0, 0))
  ) +

  labs(
    x = "\u0394 normalized Shannon diversity (HM \u2212 PT)",
    y = "\u0394 same-cancer peer distance (HM \u2212 PT)",
    tag = "F"
  ) +

  theme_classic(
    base_family = FONT_FAMILY,
    base_size = 6.4
  ) +

  theme(
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),

    panel.background = element_rect(
      fill = "white",
      color = NA
    ),

    plot.tag = element_text(
      family = FONT_FAMILY,
      size = 9.0,
      face = "plain",
      hjust = 0,
      vjust = 1
    ),

    plot.tag.position = c(
      0.003,
      0.997
    ),

    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = 6.1,
      margin = margin(t = 3)
    ),

    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = 6.1,
      margin = margin(r = 3)
    ),

    axis.text = element_text(
      family = FONT_FAMILY,
      size = 5.7,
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

    # Similar visual balance to Fig. 2A after its aspect-ratio correction.
    aspect.ratio = 0.92,

    plot.margin = margin(
      t = 3,
      r = 4,
      b = 1,
      l = 2
    )
  )

# ------------------------------------------------------------
# 6. Export
# ------------------------------------------------------------
PDF_FILE <- file.path(
  OUT_DIR,
  "Fig2F_narrowing_vs_sameCancer_peerDistance_v1.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig2F_narrowing_vs_sameCancer_peerDistance_v1.png"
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

message("\nFigure 2F v1 completed.")
message("Input: ", INPUT_FILE)
message("PDF:   ", PDF_FILE)
message("PNG:   ", PNG_FILE)
