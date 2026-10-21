#!/usr/bin/env Rscript

# Figure 2D — Cancer-of-origin structure and cancer-specific dispersion
# Version: v5
#
# Main display:
#   Left  — full patient-balanced resampling distributions of CancerType R²
#           in PT and HM (10,000 iterations).
#   Right — cancer-specific change in within-cancer dispersion (HM - PT),
#           with a cancer-equal overall summary.
#
# Biological role:
#   Separate two components of the increased cross-cancer separation:
#   (i) cancer-of-origin information remains substantial in HM;
#   (ii) within-cancer patient heterogeneity changes in a strongly
#        cancer-context-dependent manner.
#
# Frozen design:
#   Full-8 for CancerType R².
#   CRC/PDAC/GC/UVM/LUAD/TNBC for within-cancer dispersion.
#   nBalanced = min(nPT, nHM) within each cancer.
#   10,000 iterations, seed = 20260813.
#
# Input:
#   results/01_panCancer_LM/M3_host_organ_convergence/
#     M3_1_input/M3_1_patient_full8_CLR.tsv
#
# Output:
#   ./SE_metastasis/Figures/Figure 2/Figure 2D/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

# ------------------------------------------------------------
# 0. Locate project
# ------------------------------------------------------------
REL_CLR <- file.path(
  "results",
  "01_panCancer_LM",
  "M3_host_organ_convergence",
  "M3_1_input",
  "M3_1_patient_full8_CLR.tsv"
)

PROJECT_CANDIDATES <- unique(c(
  "./SE_metastasis",
  ".",
  "/Users/kai/BaiduSyncdisk/SE_metastasis"
))

project_ok <- vapply(
  PROJECT_CANDIDATES,
  function(x) file.exists(file.path(x, REL_CLR)),
  logical(1)
)

if (!any(project_ok)) {
  stop(
    paste0(
      "Cannot locate frozen M3.1 patient CLR input.\n",
      "Expected relative path:\n  ", REL_CLR
    ),
    call. = FALSE
  )
}

PROJECT_DIR <- PROJECT_CANDIDATES[which(project_ok)[1]]
CLR_FILE <- file.path(PROJECT_DIR, REL_CLR)

OUT_DIR <- file.path(
  PROJECT_DIR,
  "Figures",
  "Figure 2",
  "Figure 2D"
)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------
FONT_FAMILY <- "Arial"

OUT_WIDTH_MM <- 104
OUT_HEIGHT_MM <- 56

N_ITER <- 10000L
SEED <- 20260813L

CANCER_ORDER <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

DISP_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC"
)

# Keep consistent with Figure 1 / Figure 2A.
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

PT_FILL <- "#B8C9D8"
HM_FILL <- "#4F7FA6"

# Frozen M3.4 summaries for hard QA.
REF <- list(
  r2_pt = 0.5329,
  r2_hm = 0.5938,
  r2_delta = 0.0555,
  r2_delta_lo = -0.1003,
  r2_delta_hi = 0.1676,
  r2_prop = 0.8097,

  disp_pt = 1.9481,
  disp_hm = 2.4283,
  disp_delta = 0.4809,
  disp_delta_lo = 0.0675,
  disp_delta_hi = 0.8444,
  disp_prop = 0.9905
)

# ------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------
pick_col <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit)) hit[[1]] else NA_character_
}

normalize_status <- function(x) {
  y <- toupper(trimws(as.character(x)))

  y[y %in% c(
    "PT", "PRIMARY", "PRIMARY_TUMOR",
    "PRIMARY TUMOR", "PRIMARYTUMOR"
  )] <- "PT"

  y[y %in% c(
    "HM", "LM", "LIVER_METASTASIS",
    "LIVER METASTASIS", "LIVER_MET", "LIVER MET"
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

  y[y %in% c(
    "GASTRIC", "GASTRIC CANCER", "STOMACH"
  )] <- "GC"

  y[y %in% c(
    "LUNG ADENOCARCINOMA"
  )] <- "LUAD"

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

calc_cancer_r2 <- function(sub_dt, se_cols) {
  mat <- as.matrix(sub_dt[, ..se_cols])

  grand <- colMeans(mat)

  centered <- mat - matrix(
    grand,
    nrow = nrow(mat),
    ncol = ncol(mat),
    byrow = TRUE
  )

  sst <- sum(rowSums(centered^2))

  ssb <- 0

  for (cc in unique(sub_dt$CancerType)) {
    idx <- which(sub_dt$CancerType == cc)
    cg <- colMeans(mat[idx, , drop = FALSE])

    ssb <- ssb +
      length(idx) *
      sum((cg - grand)^2)
  }

  if (!is.finite(sst) || sst <= 0) {
    return(NA_real_)
  }

  ssb / sst
}

calc_one_cancer_dispersion <- function(sub_dt, cancer, se_cols) {
  z <- sub_dt[CancerType == cancer]

  if (nrow(z) < 2L) {
    return(NA_real_)
  }

  mat <- as.matrix(z[, ..se_cols])
  cent <- colMeans(mat)

  mean(
    sqrt(
      rowSums(
        (
          mat -
            matrix(
              cent,
              nrow = nrow(mat),
              ncol = ncol(mat),
              byrow = TRUE
            )
        )^2
      )
    )
  )
}

# ------------------------------------------------------------
# 3. Read frozen patient-level CLR table
# ------------------------------------------------------------
dt <- fread(
  CLR_FILE,
  sep = "\t",
  na.strings = c("NA", "", "NaN"),
  showProgress = FALSE
)

nms <- names(dt)

cancer_col <- pick_col(
  nms,
  c("CancerType", "Cancer", "cancer_type", "Origin")
)

status_col <- pick_col(
  nms,
  c("Status", "DiseaseStatus", "disease_status", "Group", "State")
)

patient_col <- pick_col(
  nms,
  c("PatientID", "Patient", "patient_id", "patient")
)

if (any(is.na(c(cancer_col, status_col, patient_col)))) {
  stop(
    paste0(
      "Required CancerType / Status / PatientID columns were not detected.\n",
      "Detected columns:\n  ",
      paste(nms, collapse = ", ")
    ),
    call. = FALSE
  )
}

se_cols <- paste0("SE", 1:9)

if (!all(se_cols %in% nms)) {
  stop(
    "Expected CLR columns SE1-SE9 were not all present in the frozen M3.1 table.",
    call. = FALSE
  )
}

x <- data.table(
  PatientID = as.character(dt[[patient_col]]),
  CancerType = normalize_cancer(dt[[cancer_col]]),
  Status = normalize_status(dt[[status_col]])
)

for (s in se_cols) {
  x[[s]] <- as.numeric(dt[[s]])
}

x <- x[
  CancerType %in% CANCER_ORDER &
    Status %in% c("PT", "HM")
]

dup <- x[
  ,
  .N,
  by = .(PatientID, CancerType, Status)
][N > 1L]

if (nrow(dup)) {
  print(dup)
  stop(
    "Duplicate PatientID × CancerType × Status rows detected.",
    call. = FALSE
  )
}

# ------------------------------------------------------------
# 4. Frozen balancing design
# ------------------------------------------------------------
count_dt <- x[
  ,
  .N,
  by = .(CancerType, Status)
]

balance_dt <- dcast(
  count_dt,
  CancerType ~ Status,
  value.var = "N",
  fill = 0
)

balance_dt[
  ,
  nBalanced := pmin(PT, HM)
]

balance_dt <- balance_dt[
  match(CANCER_ORDER, CancerType)
]

if (
  nrow(balance_dt) != length(CANCER_ORDER) ||
  any(balance_dt$nBalanced < 1L)
) {
  stop(
    "Full-8 balancing design is incomplete.",
    call. = FALSE
  )
}

draw_balanced_status <- function(status_value) {
  pieces <- vector("list", length(CANCER_ORDER))

  for (i in seq_along(CANCER_ORDER)) {
    cc <- CANCER_ORDER[i]

    z <- x[
      CancerType == cc &
      Status == status_value
    ]

    nb <- balance_dt[
      CancerType == cc,
      nBalanced
    ]

    if (nrow(z) == nb) {
      pieces[[i]] <- z
    } else {
      pieces[[i]] <- z[
        sample.int(
          nrow(z),
          size = nb,
          replace = FALSE
        )
      ]
    }
  }

  rbindlist(
    pieces,
    use.names = TRUE
  )
}

# ------------------------------------------------------------
# 5. Reproduce 10,000 balanced iterations
# ------------------------------------------------------------
set.seed(SEED)

iter_list <- vector(
  "list",
  N_ITER
)

for (i in seq_len(N_ITER)) {

  pt_i <- draw_balanced_status("PT")
  hm_i <- draw_balanced_status("HM")

  row_i <- data.table(
    Iteration = i,
    PT_R2 = calc_cancer_r2(
      pt_i,
      se_cols
    ),
    HM_R2 = calc_cancer_r2(
      hm_i,
      se_cols
    )
  )

  for (cc in DISP_CANCERS) {
    pt_name <- paste0("PT_Disp_", cc)
    hm_name <- paste0("HM_Disp_", cc)

    row_i[[pt_name]] <- calc_one_cancer_dispersion(
      pt_i,
      cc,
      se_cols
    )

    row_i[[hm_name]] <- calc_one_cancer_dispersion(
      hm_i,
      cc,
      se_cols
    )
  }

  iter_list[[i]] <- row_i

  if (i %% 1000L == 0L) {
    message(
      "Completed iteration ",
      i,
      " / ",
      N_ITER
    )
  }
}

iter_dt <- rbindlist(
  iter_list,
  use.names = TRUE
)

# ------------------------------------------------------------
# 6. Derived summaries
# ------------------------------------------------------------
iter_dt[
  ,
  Delta_R2 := HM_R2 - PT_R2
]

for (cc in DISP_CANCERS) {
  delta_name <- paste0("Delta_Disp_", cc)
  hm_name <- paste0("HM_Disp_", cc)
  pt_name <- paste0("PT_Disp_", cc)

  iter_dt[[delta_name]] <- iter_dt[[hm_name]] - iter_dt[[pt_name]]
}

pt_disp_cols <- paste0(
  "PT_Disp_",
  DISP_CANCERS
)

hm_disp_cols <- paste0(
  "HM_Disp_",
  DISP_CANCERS
)

iter_dt[
  ,
  PT_Dispersion_Overall :=
    rowMeans(
      .SD,
      na.rm = TRUE
    ),
  .SDcols = pt_disp_cols
]

iter_dt[
  ,
  HM_Dispersion_Overall :=
    rowMeans(
      .SD,
      na.rm = TRUE
    ),
  .SDcols = hm_disp_cols
]

iter_dt[
  ,
  Delta_Dispersion_Overall :=
    HM_Dispersion_Overall -
    PT_Dispersion_Overall
]

# ------------------------------------------------------------
# 7. Hard QA against frozen M3.4
# ------------------------------------------------------------
qa <- list(
  r2_pt = median(iter_dt$PT_R2),
  r2_hm = median(iter_dt$HM_R2),
  r2_delta = median(iter_dt$Delta_R2),
  r2_delta_lo = quantile(
    iter_dt$Delta_R2,
    0.025,
    names = FALSE
  ),
  r2_delta_hi = quantile(
    iter_dt$Delta_R2,
    0.975,
    names = FALSE
  ),
  r2_prop = mean(
    iter_dt$Delta_R2 > 0
  ),

  disp_pt = median(
    iter_dt$PT_Dispersion_Overall
  ),
  disp_hm = median(
    iter_dt$HM_Dispersion_Overall
  ),
  disp_delta = median(
    iter_dt$Delta_Dispersion_Overall
  ),
  disp_delta_lo = quantile(
    iter_dt$Delta_Dispersion_Overall,
    0.025,
    names = FALSE
  ),
  disp_delta_hi = quantile(
    iter_dt$Delta_Dispersion_Overall,
    0.975,
    names = FALSE
  ),
  disp_prop = mean(
    iter_dt$Delta_Dispersion_Overall > 0
  )
)

qa_check <- c(
  abs(qa$r2_pt - REF$r2_pt) < 0.02,
  abs(qa$r2_hm - REF$r2_hm) < 0.02,
  abs(qa$r2_delta - REF$r2_delta) < 0.02,
  abs(qa$r2_delta_lo - REF$r2_delta_lo) < 0.03,
  abs(qa$r2_delta_hi - REF$r2_delta_hi) < 0.03,

  abs(qa$disp_pt - REF$disp_pt) < 0.05,
  abs(qa$disp_hm - REF$disp_hm) < 0.05,
  abs(qa$disp_delta - REF$disp_delta) < 0.05,
  abs(qa$disp_delta_lo - REF$disp_delta_lo) < 0.06,
  abs(qa$disp_delta_hi - REF$disp_delta_hi) < 0.06
)

if (!all(qa_check)) {
  stop(
    paste0(
      "Reproduced iterations do not match frozen M3.4 summaries.\n",
      sprintf(
        paste0(
          "Observed R2: PT %.4f; HM %.4f; delta %.4f; range %.4f to %.4f\n",
          "Observed dispersion: PT %.4f; HM %.4f; delta %.4f; range %.4f to %.4f\n"
        ),
        qa$r2_pt,
        qa$r2_hm,
        qa$r2_delta,
        qa$r2_delta_lo,
        qa$r2_delta_hi,
        qa$disp_pt,
        qa$disp_hm,
        qa$disp_delta,
        qa$disp_delta_lo,
        qa$disp_delta_hi
      )
    ),
    call. = FALSE
  )
}

message(
  sprintf(
    paste0(
      "QA passed.\n",
      "R2: PT %.4f; HM %.4f; delta %.4f; HM>PT %.2f%%\n",
      "Dispersion: PT %.4f; HM %.4f; delta %.4f; HM>PT %.2f%%"
    ),
    qa$r2_pt,
    qa$r2_hm,
    qa$r2_delta,
    100 * qa$r2_prop,
    qa$disp_pt,
    qa$disp_hm,
    qa$disp_delta,
    100 * qa$disp_prop
  )
)

# ------------------------------------------------------------
# 8. Prepare R2 distribution data
# ------------------------------------------------------------
r2_long <- rbind(
  iter_dt[
    ,
    .(
      Iteration,
      Status = "PT",
      R2 = PT_R2
    )
  ],
  iter_dt[
    ,
    .(
      Iteration,
      Status = "HM",
      R2 = HM_R2
    )
  ]
)

r2_long[
  ,
  Status := factor(
    Status,
    levels = c(
      "PT",
      "HM"
    )
  )
]

r2_summary <- r2_long[
  ,
  .(
    Median = median(R2),
    Lower = quantile(
      R2,
      0.025,
      names = FALSE
    ),
    Upper = quantile(
      R2,
      0.975,
      names = FALSE
    )
  ),
  by = Status
]

# ------------------------------------------------------------
# 9. Prepare cancer-specific forest data
# ------------------------------------------------------------
disp_forest <- rbindlist(
  lapply(
    DISP_CANCERS,
    function(cc) {
      delta_name <- paste0("Delta_Disp_", cc)
      z <- iter_dt[[delta_name]]

      data.table(
        CancerType = cc,
        Median = median(
          z,
          na.rm = TRUE
        ),
        Lower = quantile(
          z,
          0.025,
          na.rm = TRUE,
          names = FALSE
        ),
        Upper = quantile(
          z,
          0.975,
          na.rm = TRUE,
          names = FALSE
        ),
        ProportionPositive = mean(
          z > 0,
          na.rm = TRUE
        ),
        Overall = FALSE
      )
    }
  )
)

disp_forest <- rbind(
  disp_forest,
  data.table(
    CancerType = "Cancer-equal overall",
    Median = qa$disp_delta,
    Lower = qa$disp_delta_lo,
    Upper = qa$disp_delta_hi,
    ProportionPositive = qa$disp_prop,
    Overall = TRUE
  ),
  fill = TRUE
)

disp_levels <- c(
  "CRC",
  "PDAC",
  "GC",
  "UVM",
  "LUAD",
  "TNBC",
  "Cancer-equal overall"
)

disp_forest[
  ,
  CancerType := factor(
    CancerType,
    levels = rev(
      disp_levels
    )
  )
]

disp_forest[
  ,
  PointColor := ifelse(
    Overall,
    "#333333",
    CANCER_COLORS[
      as.character(
        CancerType
      )
    ]
  )
]

# Save exact values used for plotting.
fwrite(
  iter_dt,
  file.path(
    OUT_DIR,
    "Fig2D_balanced_iteration_data_v5.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  r2_summary,
  file.path(
    OUT_DIR,
    "Fig2D_R2_distribution_summary_v5.tsv"
  ),
  sep = "\t"
)

fwrite(
  disp_forest,
  file.path(
    OUT_DIR,
    "Fig2D_cancerSpecific_dispersion_forest_v5.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# ------------------------------------------------------------
# 10. Left panel — simplified R2 distributions
# ------------------------------------------------------------
p_left <- ggplot(
  r2_long,
  aes(
    x = Status,
    y = R2,
    fill = Status
  )
) +

  geom_boxplot(
    width = 0.42,
    outlier.shape = NA,
    linewidth = 0.34,
    color = "#333333",
    alpha = 0.95
  ) +

  geom_segment(
    data = r2_summary,
    aes(
      x = as.numeric(Status),
      xend = as.numeric(Status),
      y = Lower,
      yend = Upper
    ),
    inherit.aes = FALSE,
    linewidth = 0.72,
    color = "#333333",
    lineend = "round"
  ) +

  geom_point(
    data = r2_summary,
    aes(
      x = Status,
      y = Median
    ),
    inherit.aes = FALSE,
    shape = 21,
    size = 2.8,
    stroke = 0.55,
    fill = "white",
    color = "#222222"
  ) +

  annotate(
    "text",
    x = 1.5,
    y = max(r2_long$R2) + 0.015,
    label = sprintf(
      "%.2f%% iterations HM > PT",
      100 * qa$r2_prop
    ),
    family = FONT_FAMILY,
    size = 5.7 / 2.845,
    hjust = 0.5,
    vjust = 0,
    color = "#333333"
  ) +

  scale_fill_manual(
    values = c(
      PT = PT_FILL,
      HM = HM_FILL
    ),
    guide = "none"
  ) +

  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.04,
        0.14
      )
    )
  ) +

  labs(
    title = "CancerType variance explained",
    x = NULL,
    y = expression(CancerType~R^2)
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

    plot.title = element_text(
      family = FONT_FAMILY,
      size = 6.8,
      face = "bold",
      hjust = 0,
      margin = margin(
        b = 2
      )
    ),

    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = 6.1,
      margin = margin(
        r = 2.5
      )
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 6.1,
      face = "bold"
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 5.7
    ),

    axis.line = element_line(
      linewidth = 0.32,
      color = "#222222"
    ),

    axis.ticks = element_line(
      linewidth = 0.22,
      color = "#222222"
    ),

    plot.margin = margin(
      t = 2,
      r = 2,
      b = 1,
      l = 1
    )
  )
# ------------------------------------------------------------
# 11. Right panel — cancer-specific dispersion forest
# ------------------------------------------------------------
x_min <- min(
  disp_forest$Lower,
  0,
  na.rm = TRUE
)

x_max <- max(
  disp_forest$Upper,
  0,
  na.rm = TRUE
)

x_pad <- 0.06 * (
  x_max -
  x_min
)

p_right <- ggplot(
  disp_forest,
  aes(
    y = CancerType
  )
) +

  geom_vline(
    xintercept = 0,
    linetype = "22",
    linewidth = 0.42,
    color = "#7A7A7A"
  ) +

  geom_segment(
    aes(
      x = Lower,
      xend = Upper,
      yend = CancerType,
      color = PointColor
    ),
    linewidth = 0.90,
    lineend = "round",
    show.legend = FALSE
  ) +

  geom_point(
    data = disp_forest[
      Overall == FALSE
    ],
    aes(
      x = Median,
      fill = PointColor
    ),
    shape = 21,
    size = 2.5,
    stroke = 0.45,
    color = "white",
    show.legend = FALSE
  ) +

  geom_point(
    data = disp_forest[
      Overall == TRUE
    ],
    aes(
      x = Median
    ),
    shape = 23,
    size = 3.0,
    stroke = 0.55,
    fill = "#333333",
    color = "#333333",
    show.legend = FALSE
  ) +

  scale_color_identity() +
  scale_fill_identity() +

  scale_x_continuous(
    limits = c(
      x_min - x_pad,
      x_max + x_pad
    ),
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +

  labs(
    title = "Cancer-specific change in within-cancer dispersion",
    subtitle = "Point, median; line, 2.5–97.5% resampling range",
    x = "Within-cancer dispersion difference (HM − PT)",
    y = NULL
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

    plot.title = element_text(
      family = FONT_FAMILY,
      size = 6.8,
      face = "bold",
      hjust = 0,
      margin = margin(
        b = 0.6
      )
    ),

    plot.subtitle = element_text(
      family = FONT_FAMILY,
      size = 5.5,
      color = "#666666",
      hjust = 0,
      margin = margin(
        b = 2
      )
    ),

    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = 6.0,
      margin = margin(
        t = 2.5
      )
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 5.7
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 5.9,
      color = "#222222"
    ),

    axis.line = element_line(
      linewidth = 0.32,
      color = "#222222"
    ),

    axis.ticks.y = element_blank(),

    axis.ticks.x = element_line(
      linewidth = 0.22,
      color = "#222222"
    ),

    plot.margin = margin(
      t = 2,
      r = 1,
      b = 1,
      l = 1
    )
  )

# ------------------------------------------------------------
# 12. Combine
# ------------------------------------------------------------
body <- p_left + p_right +
  plot_layout(
    widths = c(
      0.72,
      1.28
    )
  )

combined <- body +
  plot_annotation(
    title = "Cancer-of-origin structure and within-cancer heterogeneity",
    subtitle = "Patient-balanced estimates across 10,000 iterations",
    tag_levels = NULL,
    theme = theme(
      plot.background = element_rect(
        fill = "white",
        color = NA
      ),

      plot.title = element_text(
        family = FONT_FAMILY,
        size = 8.0,
        face = "bold",
        hjust = 0,
        margin = margin(
          b = 0.6
        )
      ),

      plot.subtitle = element_text(
        family = FONT_FAMILY,
        size = 6.3,
        color = "#555555",
        hjust = 0,
        margin = margin(
          b = 2
        )
      ),

      plot.margin = margin(
        t = 3,
        r = 2,
        b = 1,
        l = 5
      )
    )
  )

# Add panel tag without overlapping the title.
tag_plot <- ggplot() +
  annotate(
    "text",
    x = 0,
    y = 1,
    label = "D",
    family = FONT_FAMILY,
    size = 9.2 / 2.845,
    hjust = 0,
    vjust = 1
  ) +
  xlim(
    0,
    1
  ) +
  ylim(
    0,
    1
  ) +
  theme_void()

combined <- combined +
  inset_element(
    tag_plot,
    left = 0.002,
    bottom = 0.905,
    right = 0.04,
    top = 0.995,
    align_to = "full"
  )

# ------------------------------------------------------------
# 13. Export
# ------------------------------------------------------------
PDF_FILE <- file.path(
  OUT_DIR,
  "Fig2D_originStructure_cancerSpecificDispersion_v5.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig2D_originStructure_cancerSpecificDispersion_v5.png"
)

ggsave(
  PDF_FILE,
  combined,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  PNG_FILE,
  combined,
  width = OUT_WIDTH_MM,
  height = OUT_HEIGHT_MM,
  units = "mm",
  dpi = 600,
  bg = "white"
)

message("\nFigure 2D v5 completed.")
message("Input: ", CLR_FILE)
message("PDF:   ", PDF_FILE)
message("PNG:   ", PNG_FILE)
