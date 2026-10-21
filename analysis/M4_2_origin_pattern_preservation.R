#!/usr/bin/env Rscript

# =============================================================================
# M4_2_origin_pattern_preservation.R
#
# PROJECT
#   Pan-cancer spatial ecotype rewiring during metastatic progression
#
# M4.2 BIOLOGICAL QUESTION
#   For each SE, is the cross-cancer ordering observed in primary tumors
#   preserved after liver metastasis, or is it reorganized?
#
# PRIMARY ANALYSIS
#   For each SE:
#     x = patient-equal CancerType centroid CLR in PT
#     y = patient-equal CancerType centroid CLR in HM
#
#   Spearman correlation across cancer origins is used as the primary
#   descriptive measure of rank/order preservation.
#
# IMPORTANT BOUNDARIES
#   - No arbitrary retained/reorganized cutoff is applied.
#   - No new composite score/index is created.
#   - No PT-vs-HM differential testing is rerun.
#   - No constituent cell-state analysis is performed here.
#   - Full-8 is the primary descriptive analysis.
#   - Core-6 is the predefined sensitivity analysis excluding PNET/SINET.
#
# OUTPUT ROOT
#   ./SE_metastasis/results/01_panCancer_LM/M4_origin_SE_organization/
#     M4_2_origin_pattern_preservation/
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

M4_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M4_origin_SE_organization"
)

M41_DIR <- file.path(M4_ROOT, "M4_1_origin_structure")

OUT_DIR <- file.path(M4_ROOT, "M4_2_origin_pattern_preservation")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(OUT_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

CENTROID_FILE <- file.path(
  M41_DIR,
  "M4_1_cancer_status_SE_centroids_long.tsv"
)

REPORT_FILE <- file.path(
  REPORT_DIR,
  "M4_2_origin_pattern_preservation_report.txt"
)

FULL8_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

CORE6_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC"
)

FINAL_SES <- paste0("SE", 1:9)


# -----------------------------------------------------------------------------
# 1. PACKAGES
# -----------------------------------------------------------------------------

required_pkgs <- c("data.table", "ggplot2", "ggrepel")

missing_pkgs <- required_pkgs[
  !vapply(
    required_pkgs,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing required package(s): ",
    paste(missing_pkgs, collapse = ", ")
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})


# -----------------------------------------------------------------------------
# 2. HELPERS
# -----------------------------------------------------------------------------

msg <- function(...) cat(paste0(...), "\n")

write_tsv <- function(x, path) {
  fwrite(
    x,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
}

assert_true <- function(condition, message_text) {
  if (!isTRUE(condition)) stop(message_text)
}

exact_spearman_permutation <- function(x, y) {
  # Exact enumeration is practical here:
  # 8! = 40,320 and 6! = 720.
  n <- length(x)

  if (n < 3L) {
    return(list(rho = NA_real_, p_exact = NA_real_))
  }

  rho_obs <- suppressWarnings(
    cor(x, y, method = "spearman")
  )

  # Generate permutations recursively without extra packages.
  permute_vec <- function(v) {
    if (length(v) == 1L) return(matrix(v, nrow = 1L))
    out <- lapply(seq_along(v), function(i) {
      rest <- v[-i]
      sub <- permute_vec(rest)
      cbind(v[i], sub)
    })
    do.call(rbind, out)
  }

  perms <- permute_vec(y)

  rho_null <- apply(
    perms,
    1,
    function(yy) suppressWarnings(
      cor(x, yy, method = "spearman")
    )
  )

  p_exact <- mean(
    abs(rho_null) >= abs(rho_obs) - 1e-12
  )

  list(
    rho = unname(rho_obs),
    p_exact = unname(p_exact)
  )
}


# -----------------------------------------------------------------------------
# 3. READ M4.1 CENTROIDS
# -----------------------------------------------------------------------------

msg("Reading M4.1 cancer/status SE centroids ...")

if (!file.exists(CENTROID_FILE)) {
  stop(
    "M4.1 centroid file not found:\n",
    CENTROID_FILE
  )
}

cent <- fread(CENTROID_FILE)

required_cols <- c(
  "Cohort", "CancerType", "DiseaseStatus",
  "SE", "PatientEqualCLR", "nPatients"
)

missing_cols <- setdiff(required_cols, names(cent))

if (length(missing_cols) > 0) {
  stop(
    "Centroid file missing required columns:\n",
    paste(missing_cols, collapse = "\n")
  )
}

assert_true(
  all(cent$DiseaseStatus %in% c("PT", "HM")),
  "Unexpected disease status detected."
)

assert_true(
  all(cent$SE %in% FINAL_SES),
  "Unexpected SE detected."
)

if (anyDuplicated(
  cent[, .(Cohort, CancerType, DiseaseStatus, SE)]
)) {
  stop(
    "Duplicated Cohort/CancerType/DiseaseStatus/SE centroid rows detected."
  )
}


# -----------------------------------------------------------------------------
# 4. BUILD PT-HM CANCER-CENTROID PAIRS
# -----------------------------------------------------------------------------

msg("Pairing PT and HM cancer centroids within each SE ...")

pt <- cent[
  DiseaseStatus == "PT",
  .(
    Cohort,
    CancerType,
    SE,
    PT_CLR = PatientEqualCLR,
    PT_nPatients = nPatients
  )
]

hm <- cent[
  DiseaseStatus == "HM",
  .(
    Cohort,
    CancerType,
    SE,
    HM_CLR = PatientEqualCLR,
    HM_nPatients = nPatients
  )
]

paired <- merge(
  pt,
  hm,
  by = c("Cohort", "CancerType", "SE"),
  all = FALSE
)

paired[, DeltaCLR := HM_CLR - PT_CLR]

expected_n <- data.table(
  Cohort = c("Full-8", "Core-6"),
  ExpectedCancerN = c(8L, 6L)
)

paired_count_check <- paired[
  ,
  .(nCancerTypes = uniqueN(CancerType)),
  by = .(Cohort, SE)
]

paired_count_check <- merge(
  paired_count_check,
  expected_n,
  by = "Cohort",
  all.x = TRUE
)

if (any(
  paired_count_check$nCancerTypes !=
    paired_count_check$ExpectedCancerN
)) {
  stop(
    "Not all expected cancer origins have both PT and HM centroids."
  )
}

write_tsv(
  paired,
  file.path(
    OUT_DIR,
    "M4_2_PT_HM_cancer_centroid_pairs.tsv"
  )
)


# -----------------------------------------------------------------------------
# 5. SPEARMAN ORDER-PRESERVATION ANALYSIS
# -----------------------------------------------------------------------------

msg("Calculating per-SE PT-HM cross-cancer rank preservation ...")

results <- paired[
  ,
  {
    tmp <- exact_spearman_permutation(
      PT_CLR,
      HM_CLR
    )

    list(
      SpearmanRho = tmp$rho,
      ExactPermutationP = tmp$p_exact,
      nCancerTypes = uniqueN(CancerType),
      PT_CentroidSD = sd(PT_CLR),
      HM_CentroidSD = sd(HM_CLR),
      MedianAbsCancerDeltaCLR = median(abs(DeltaCLR)),
      MeanAbsCancerDeltaCLR = mean(abs(DeltaCLR))
    )
  },
  by = .(Cohort, SE)
]

results[, SEOrder := match(SE, FINAL_SES)]
results[, CohortOrder := match(Cohort, c("Full-8", "Core-6"))]

setorder(
  results,
  CohortOrder,
  SEOrder
)

write_tsv(
  results,
  file.path(
    OUT_DIR,
    "M4_2_perSE_origin_pattern_preservation.tsv"
  )
)


# -----------------------------------------------------------------------------
# 6. FULL-8 PRIMARY VISUALIZATION
#
# Each panel:
#   x = PT cancer centroid
#   y = HM cancer centroid
#
# The identity line is descriptive only. Spearman rho summarizes whether
# cancer origins keep their relative ordering.
# -----------------------------------------------------------------------------

msg("Drawing Full-8 PT-vs-HM centroid scatter ...")

plot_data <- paired[Cohort == "Full-8"]
plot_data[, SE := factor(SE, levels = FINAL_SES)]

rho_labels <- results[
  Cohort == "Full-8",
  .(
    SE,
    Label = paste0(
      "\u03c1 = ", sprintf("%.2f", SpearmanRho),
      "\nexact P = ", format.pval(
        ExactPermutationP,
        digits = 2,
        eps = 0.001
      )
    )
  )
]

ranges <- plot_data[
  ,
  .(
    xmin = min(c(PT_CLR, HM_CLR)),
    xmax = max(c(PT_CLR, HM_CLR)),
    ymin = min(c(PT_CLR, HM_CLR)),
    ymax = max(c(PT_CLR, HM_CLR))
  ),
  by = SE
]

anno <- merge(
  rho_labels,
  ranges,
  by = "SE",
  all.x = TRUE
)

anno[, `:=`(
  x = xmin + 0.03 * (xmax - xmin),
  y = ymax - 0.03 * (ymax - ymin)
)]

p1 <- ggplot(
  plot_data,
  aes(
    x = PT_CLR,
    y = HM_CLR,
    label = CancerType
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2,
    linewidth = 0.35
  ) +
  geom_point(
    size = 2.0
  ) +
  ggrepel::geom_text_repel(
    size = 2.7,
    max.overlaps = Inf,
    box.padding = 0.25,
    point.padding = 0.15,
    min.segment.length = 0
  ) +
  geom_text(
    data = anno,
    aes(
      x = x,
      y = y,
      label = Label
    ),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1,
    size = 2.7
  ) +
  facet_wrap(
    ~ SE,
    ncol = 3,
    scales = "free"
  ) +
  labs(
    x = "PT cancer-level patient-equal CLR centroid",
    y = "HM cancer-level patient-equal CLR centroid",
    title = "Preservation of cancer-of-origin ordering across SE coordinates",
    subtitle = paste0(
      "Full-8 primary analysis; each point is one cancer origin. ",
      "Spearman correlation summarizes cross-cancer rank preservation."
    )
  ) +
  theme_classic(base_size = 10.5) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title.position = "plot"
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_2_Full8_PT_HM_origin_ordering_scatter_draft.png"
  ),
  plot = p1,
  width = 9.2,
  height = 8.3,
  dpi = 320
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_2_Full8_PT_HM_origin_ordering_scatter_draft.pdf"
  ),
  plot = p1,
  width = 9.2,
  height = 8.3,
  device = cairo_pdf
)


# -----------------------------------------------------------------------------
# 7. FULL-8 VS CORE-6 RHO SENSITIVITY PLOT
# -----------------------------------------------------------------------------

msg("Drawing Full-8/Core-6 rho comparison ...")

rho_plot <- copy(results)
rho_plot[, SE := factor(SE, levels = rev(FINAL_SES))]
rho_plot[, Cohort := factor(
  Cohort,
  levels = c("Full-8", "Core-6")
)]

p2 <- ggplot(
  rho_plot,
  aes(
    x = SpearmanRho,
    y = SE,
    shape = Cohort
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2,
    linewidth = 0.35
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = SpearmanRho,
      yend = SE
    ),
    linewidth = 0.35,
    alpha = 0.35,
    position = position_dodge(width = 0.45)
  ) +
  geom_point(
    size = 2.5,
    stroke = 0.7,
    position = position_dodge(width = 0.45)
  ) +
  scale_x_continuous(
    limits = c(-1, 1),
    breaks = seq(-1, 1, 0.5)
  ) +
  labs(
    x = "Spearman correlation of PT vs HM cancer-origin centroids",
    y = NULL,
    title = "Cross-cancer SE ordering from primary tumors to liver metastases",
    subtitle = "Full-8 primary analysis and Core-6 sensitivity"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    plot.title.position = "plot"
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_2_perSE_order_preservation_rho_draft.png"
  ),
  plot = p2,
  width = 7.2,
  height = 5.6,
  dpi = 320
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_2_perSE_order_preservation_rho_draft.pdf"
  ),
  plot = p2,
  width = 7.2,
  height = 5.6,
  device = cairo_pdf
)


# -----------------------------------------------------------------------------
# 8. REPORT
# -----------------------------------------------------------------------------

msg("Writing M4.2 report ...")

full8_res <- results[Cohort == "Full-8"]
core6_res <- results[Cohort == "Core-6"]

report_lines <- c(
  "M4.2 — PRESERVATION OF CANCER-OF-ORIGIN SE ORGANIZATION",
  "Project: Pan-cancer spatial ecotype rewiring during metastatic progression",
  "",
  "BIOLOGICAL QUESTION",
  paste(
    "For each SE, do cancer origins preserve their relative cross-cancer",
    "ordering from PT to HM, or does that ordering become reorganized?"
  ),
  "",
  "PRIMARY ANALYSIS",
  paste(
    "For every SE, patient-equal cancer-level CLR centroids were paired",
    "between PT and HM. Spearman correlation across cancer origins was",
    "used as the primary measure of ordering preservation."
  ),
  "",
  "INTERPRETATION BOUNDARY",
  paste(
    "No arbitrary rho cutoff is used. No SE is automatically labeled",
    "retained or reorganized by the script. Exact permutation P-values",
    "are supporting small-n summaries, not the sole basis for interpretation."
  ),
  "",
  "FULL-8 RESULTS",
  paste(capture.output(
    print(
      full8_res[
        ,
        .(
          SE,
          SpearmanRho,
          ExactPermutationP,
          nCancerTypes,
          MedianAbsCancerDeltaCLR
        )
      ]
    )
  ), collapse = "\n"),
  "",
  "CORE-6 SENSITIVITY",
  paste(capture.output(
    print(
      core6_res[
        ,
        .(
          SE,
          SpearmanRho,
          ExactPermutationP,
          nCancerTypes,
          MedianAbsCancerDeltaCLR
        )
      ]
    )
  ), collapse = "\n"),
  "",
  "NEXT INTERPRETIVE STEP",
  paste(
    "M4.2 should be interpreted jointly with M4.1.",
    "High per-SE CancerType organization plus high PT-HM rho supports",
    "preservation of origin ordering; high organization with low/negative rho",
    "supports reorganization. Magnitude/direction of cancer-specific change",
    "belongs to M4.3 and is not inferred automatically here."
  ),
  "",
  "KEY OUTPUTS",
  file.path(
    OUT_DIR,
    "M4_2_perSE_origin_pattern_preservation.tsv"
  ),
  file.path(
    OUT_DIR,
    "M4_2_PT_HM_cancer_centroid_pairs.tsv"
  ),
  file.path(
    PLOT_DIR,
    "M4_2_Full8_PT_HM_origin_ordering_scatter_draft.png"
  ),
  file.path(
    PLOT_DIR,
    "M4_2_perSE_order_preservation_rho_draft.png"
  )
)

writeLines(
  report_lines,
  REPORT_FILE,
  useBytes = TRUE
)

msg("M4.2 completed.")
msg("Report: ", REPORT_FILE)
msg(
  "Results: ",
  file.path(
    OUT_DIR,
    "M4_2_perSE_origin_pattern_preservation.tsv"
  )
)
msg(
  "Primary plot: ",
  file.path(
    PLOT_DIR,
    "M4_2_Full8_PT_HM_origin_ordering_scatter_draft.png"
  )
)
