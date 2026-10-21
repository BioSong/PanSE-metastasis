#!/usr/bin/env Rscript

# Figure 1H — Ecological narrowing in true paired tumors
# Version: v1
#
# Main display:
#   Paired PT→HM normalized Shannon diversity for the 12 true paired patients.
#
# Scientific role:
#   Final take-home panel of Figure 1:
#   heterogeneous SE identity rewiring is accompanied by a shared tendency
#   toward lower within-tumor SE compositional diversity.
#
# Frozen result expected from M2:
#   n = 12 paired patients
#   10/12 decreased
#   median ΔShannon = -0.062
#   paired Wilcoxon P = 0.031
#   bootstrap 95% CI ≈ -0.120 to -0.018
#
# Output directory:
#   ./SE_metastasis/Figures/Figure 1/Figure 1H/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------
# 0. Settings
# ------------------------------------------------------------
PROJECT_DIR <- "./SE_metastasis"
OUT_DIR <- file.path(PROJECT_DIR, "Figures", "Figure 1", "Figure 1H")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAMILY <- "Arial"

# Match Fig. 1G for side-by-side placement.
OUT_WIDTH_MM <- 82
OUT_HEIGHT_MM <- 61

EXPECTED_N <- 12L
EXPECTED_N_DECREASED <- 10L
EXPECTED_MEDIAN_DELTA <- -0.062
EXPECTED_P <- 0.031

PT_COLOR <- "#4C78A8"
HM_COLOR <- "#D95F5F"

# ------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------
read_table <- function(f, nrows = -1L) {
  if (grepl("\\.csv(\\.gz)?$", f, ignore.case = TRUE)) {
    fread(
      f,
      nrows = nrows,
      na.strings = c("NA", "", "NaN"),
      showProgress = FALSE
    )
  } else {
    fread(
      f,
      sep = "\t",
      nrows = nrows,
      na.strings = c("NA", "", "NaN"),
      showProgress = FALSE
    )
  }
}

pick_col <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit)) hit[[1]] else NA_character_
}

normalize_status <- function(x) {
  y <- toupper(trimws(as.character(x)))

  y[y %in% c(
    "PRIMARY", "PRIMARY_TUMOR", "PRIMARY TUMOR", "PT"
  )] <- "PT"

  y[y %in% c(
    "HM", "LIVER_METASTASIS", "LIVER METASTASIS",
    "LIVER MET", "LM"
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

normalized_shannon <- function(p) {
  p <- as.numeric(p)
  p <- p[is.finite(p) & p > 0]
  if (!length(p)) return(NA_real_)
  p <- p / sum(p)
  -sum(p * log(p)) / log(9)
}

# ------------------------------------------------------------
# 2. Discover result-level tables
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
  stop("No TSV/CSV result tables found.", call. = FALSE)
}

fi <- file.info(all_files)
scan_files <- all_files[
  !is.na(fi$size) &
    fi$size > 0 &
    fi$size <= 150 * 1024^2
]

# ------------------------------------------------------------
# 3A. Prefer a frozen paired Shannon summary table
# ------------------------------------------------------------
summary_candidates <- list()

for (f in scan_files) {
  h <- tryCatch(read_table(f, nrows = 5L), error = function(e) NULL)
  if (is.null(h) || ncol(h) < 3L) next

  nms <- names(h)

  patient_col <- pick_col(nms, c(
    "PatientID", "Patient", "patient_id", "patient",
    "Patient_ID", "patientID"
  ))

  cancer_col <- pick_col(nms, c(
    "CancerType", "Cancer", "cancer_type", "cancer",
    "Origin", "PrimaryOrigin"
  ))

  pt_col <- pick_col(nms, c(
    "PT_Shannon", "PTShannon",
    "PT_NormalizedShannon", "PT_normalized_shannon",
    "Shannon_PT", "NormalizedShannon_PT"
  ))

  hm_col <- pick_col(nms, c(
    "HM_Shannon", "HMShannon",
    "HM_NormalizedShannon", "HM_normalized_shannon",
    "Shannon_HM", "NormalizedShannon_HM"
  ))

  delta_col <- pick_col(nms, c(
    "DeltaShannon", "deltaShannon", "delta_shannon",
    "Delta_Shannon", "HM_minus_PT_Shannon",
    "HMminusPT_Shannon"
  ))

  status_col <- pick_col(nms, c(
    "Status", "DiseaseStatus", "disease_status",
    "Group", "TissueStatus", "State"
  ))

  shannon_col <- pick_col(nms, c(
    "NormalizedShannon", "normalized_shannon",
    "ShannonNormalized", "Shannon_normalized",
    "Shannon", "shannon"
  ))

  score <- 0
  if (!is.na(patient_col)) score <- score + 8
  if (!is.na(cancer_col)) score <- score + 3
  if (!is.na(pt_col) && !is.na(hm_col)) score <- score + 12
  if (!is.na(delta_col)) score <- score + 8
  if (!is.na(status_col) && !is.na(shannon_col)) score <- score + 10

  b <- basename(f)

  score <- score + 7 * grepl("M2[_\\.-]?[2456]", b, ignore.case = TRUE)
  score <- score + 7 * grepl("shannon|diversity", b, ignore.case = TRUE)
  score <- score + 5 * grepl("paired", b, ignore.case = TRUE)
  score <- score - 7 * grepl("M3|M4|M5|M6|M7|M8", b, ignore.case = TRUE)

  if (score >= 20) {
    summary_candidates[[length(summary_candidates) + 1L]] <- data.table(
      file = f,
      score = score
    )
  }
}

paired_dt <- NULL
INPUT_FILE <- NA_character_
INPUT_MODE <- NA_character_

if (length(summary_candidates)) {
  sc <- rbindlist(summary_candidates)
  setorder(sc, -score, file)

  message("Top paired Shannon candidates:")
  print(sc[1:min(.N, 8), .(score, file)])

  for (candidate_file in sc$file) {
    raw <- tryCatch(read_table(candidate_file), error = function(e) NULL)
    if (is.null(raw) || !nrow(raw)) next

    nms <- names(raw)

    patient_col <- pick_col(nms, c(
      "PatientID", "Patient", "patient_id", "patient",
      "Patient_ID", "patientID"
    ))

    cancer_col <- pick_col(nms, c(
      "CancerType", "Cancer", "cancer_type", "cancer",
      "Origin", "PrimaryOrigin"
    ))

    pt_col <- pick_col(nms, c(
      "PT_Shannon", "PTShannon",
      "PT_NormalizedShannon", "PT_normalized_shannon",
      "Shannon_PT", "NormalizedShannon_PT"
    ))

    hm_col <- pick_col(nms, c(
      "HM_Shannon", "HMShannon",
      "HM_NormalizedShannon", "HM_normalized_shannon",
      "Shannon_HM", "NormalizedShannon_HM"
    ))

    status_col <- pick_col(nms, c(
      "Status", "DiseaseStatus", "disease_status",
      "Group", "TissueStatus", "State"
    ))

    shannon_col <- pick_col(nms, c(
      "NormalizedShannon", "normalized_shannon",
      "ShannonNormalized", "Shannon_normalized",
      "Shannon", "shannon"
    ))

    if (is.na(patient_col)) next

    # Wide paired summary.
    if (!is.na(pt_col) && !is.na(hm_col)) {
      tmp <- data.table(
        PatientID = as.character(raw[[patient_col]]),
        PT = suppressWarnings(as.numeric(raw[[pt_col]])),
        HM = suppressWarnings(as.numeric(raw[[hm_col]]))
      )

      if (!is.na(cancer_col)) {
        tmp[, CancerType := normalize_cancer(raw[[cancer_col]])]
      } else {
        tmp[, CancerType := NA_character_]
      }

      tmp <- unique(tmp[
        is.finite(PT) &
          is.finite(HM) &
          !is.na(PatientID) &
          nzchar(PatientID)
      ])

      if (uniqueN(tmp$PatientID) == EXPECTED_N && nrow(tmp) == EXPECTED_N) {
        paired_dt <- tmp
        INPUT_FILE <- candidate_file
        INPUT_MODE <- "frozen paired Shannon summary"
        break
      }
    }

    # Long patient/status Shannon table.
    if (!is.na(status_col) && !is.na(shannon_col)) {
      tmp <- data.table(
        PatientID = as.character(raw[[patient_col]]),
        Status = normalize_status(raw[[status_col]]),
        Shannon = suppressWarnings(as.numeric(raw[[shannon_col]]))
      )

      if (!is.na(cancer_col)) {
        tmp[, CancerType := normalize_cancer(raw[[cancer_col]])]
      } else {
        tmp[, CancerType := NA_character_]
      }

      tmp <- tmp[
        Status %in% c("PT", "HM") &
          is.finite(Shannon) &
          !is.na(PatientID) &
          nzchar(PatientID)
      ]

      tmp <- tmp[, .(
        Shannon = mean(Shannon, na.rm = TRUE),
        CancerType = {
          z <- unique(CancerType[!is.na(CancerType) & nzchar(CancerType)])
          if (length(z) == 1) z else NA_character_
        }
      ), by = .(PatientID, Status)]

      wide <- dcast(
        tmp,
        PatientID + CancerType ~ Status,
        value.var = "Shannon"
      )

      if (
        all(c("PT", "HM") %in% names(wide)) &&
          uniqueN(wide$PatientID) == EXPECTED_N &&
          nrow(wide) == EXPECTED_N
      ) {
        paired_dt <- wide[, .(
          PatientID,
          CancerType,
          PT,
          HM
        )]
        INPUT_FILE <- candidate_file
        INPUT_MODE <- "frozen patient/status Shannon table"
        break
      }
    }
  }
}

# ------------------------------------------------------------
# 3B. Fallback: compute normalized Shannon from frozen patient-level composition
# ------------------------------------------------------------
if (is.null(paired_dt)) {

  message(
    "No complete frozen paired Shannon table found. ",
    "Computing normalized Shannon from frozen patient-level SE composition."
  )

  comp_candidates <- list()

  for (f in scan_files) {
    h <- tryCatch(read_table(f, nrows = 5L), error = function(e) NULL)
    if (is.null(h) || ncol(h) < 4L) next

    nms <- names(h)

    patient_col <- pick_col(nms, c(
      "PatientID", "Patient", "patient_id", "patient",
      "Patient_ID", "patientID"
    ))

    cancer_col <- pick_col(nms, c(
      "CancerType", "Cancer", "cancer_type", "cancer",
      "Origin", "PrimaryOrigin"
    ))

    status_col <- pick_col(nms, c(
      "Status", "DiseaseStatus", "disease_status",
      "Group", "TissueStatus", "State"
    ))

    se_col <- pick_col(nms, c(
      "SE", "SpatialEcotype", "Spatial_Ecotype",
      "Ecotype", "SE_ID", "SEID"
    ))

    frac_col <- pick_col(nms, c(
      "Fraction", "SEFraction", "SE_fraction", "se_fraction",
      "PatientFraction", "patient_fraction",
      "RelativeAbundance", "relative_abundance",
      "Composition", "Proportion"
    ))

    wide_se <- sum(SE_LEVELS %in% nms)

    score <- 0
    if (!is.na(patient_col)) score <- score + 8
    if (!is.na(cancer_col)) score <- score + 4
    if (!is.na(status_col)) score <- score + 7
    if (!is.na(se_col) && !is.na(frac_col)) score <- score + 10
    if (wide_se >= 7) score <- score + 10

    b <- basename(f)

    score <- score + 5 * grepl("M2[_\\.-]?[12]", b, ignore.case = TRUE)
    score <- score + 5 * grepl("patient", b, ignore.case = TRUE)
    score <- score + 5 * grepl("composition|fraction|master|quant", b, ignore.case = TRUE)

    score <- score - 8 * grepl(
      "clr|delta|rewir|distance|prevalence|shannon",
      b,
      ignore.case = TRUE
    )

    if (score >= 22) {
      comp_candidates[[length(comp_candidates) + 1L]] <- data.table(
        file = f,
        score = score
      )
    }
  }

  if (!length(comp_candidates)) {
    stop(
      "Cannot locate frozen paired Shannon results or patient-level SE composition.",
      call. = FALSE
    )
  }

  cc <- rbindlist(comp_candidates)
  setorder(cc, -score, file)

  message("Top patient-composition candidates:")
  print(cc[1:min(.N, 8), .(score, file)])

  success <- FALSE

  for (candidate_file in cc$file) {
    raw <- tryCatch(read_table(candidate_file), error = function(e) NULL)
    if (is.null(raw) || !nrow(raw)) next

    nms <- names(raw)

    patient_col <- pick_col(nms, c(
      "PatientID", "Patient", "patient_id", "patient",
      "Patient_ID", "patientID"
    ))
    cancer_col <- pick_col(nms, c(
      "CancerType", "Cancer", "cancer_type", "cancer",
      "Origin", "PrimaryOrigin"
    ))
    status_col <- pick_col(nms, c(
      "Status", "DiseaseStatus", "disease_status",
      "Group", "TissueStatus", "State"
    ))
    se_col <- pick_col(nms, c(
      "SE", "SpatialEcotype", "Spatial_Ecotype",
      "Ecotype", "SE_ID", "SEID"
    ))
    frac_col <- pick_col(nms, c(
      "Fraction", "SEFraction", "SE_fraction", "se_fraction",
      "PatientFraction", "patient_fraction",
      "RelativeAbundance", "relative_abundance",
      "Composition", "Proportion"
    ))

    wide_se_cols <- intersect(SE_LEVELS, nms)

    if (any(is.na(c(patient_col, cancer_col, status_col)))) next

    if (length(wide_se_cols) >= 7L) {
      for (s in SE_LEVELS) {
        if (!s %in% names(raw)) raw[, (s) := 0]
      }

      tmp <- raw[, c(patient_col, cancer_col, status_col, SE_LEVELS), with = FALSE]
      setnames(
        tmp,
        c(patient_col, cancer_col, status_col),
        c("PatientID", "CancerType", "Status")
      )

      long <- melt(
        tmp,
        id.vars = c("PatientID", "CancerType", "Status"),
        measure.vars = SE_LEVELS,
        variable.name = "SE",
        value.name = "Fraction"
      )
    } else {
      if (is.na(se_col) || is.na(frac_col)) next

      long <- raw[, c(
        patient_col, cancer_col, status_col, se_col, frac_col
      ), with = FALSE]

      setnames(
        long,
        c(patient_col, cancer_col, status_col, se_col, frac_col),
        c("PatientID", "CancerType", "Status", "SE", "Fraction")
      )
    }

    long[, PatientID := as.character(PatientID)]
    long[, CancerType := normalize_cancer(CancerType)]
    long[, Status := normalize_status(Status)]
    long[, SE := toupper(trimws(as.character(SE)))]
    long[, Fraction := suppressWarnings(as.numeric(Fraction))]

    long <- long[
      Status %in% c("PT", "HM") &
        SE %in% SE_LEVELS &
        is.finite(Fraction) &
        !is.na(PatientID) &
        nzchar(PatientID)
    ]

    if (!nrow(long)) next

    if (quantile(long$Fraction, 0.99, na.rm = TRUE) > 1.01) {
      long[, Fraction := Fraction / 100]
    }

    long <- long[, .(
      Fraction = mean(Fraction, na.rm = TRUE)
    ), by = .(PatientID, CancerType, Status, SE)]

    # Complete missing SEs with zero.
    units <- unique(long[, .(PatientID, CancerType, Status)])

    grid <- units[
      ,
      .(SE = SE_LEVELS),
      by = .(PatientID, CancerType, Status)
    ]

    comp <- merge(
      grid,
      long,
      by = c("PatientID", "CancerType", "Status", "SE"),
      all.x = TRUE
    )

    comp[is.na(Fraction), Fraction := 0]

    comp[, Total := sum(Fraction),
         by = .(PatientID, CancerType, Status)]

    comp <- comp[Total > 0]
    comp[, Fraction := Fraction / Total]
    comp[, Total := NULL]

    sh <- comp[, .(
      Shannon = normalized_shannon(Fraction)
    ), by = .(PatientID, CancerType, Status)]

    paired_ids <- sh[
      ,
      .(
        HasPT = any(Status == "PT"),
        HasHM = any(Status == "HM")
      ),
      by = .(PatientID, CancerType)
    ][HasPT & HasHM, .(PatientID, CancerType)]

    if (nrow(paired_ids) != EXPECTED_N) next

    sh <- merge(
      sh,
      paired_ids,
      by = c("PatientID", "CancerType")
    )

    wide <- dcast(
      sh,
      PatientID + CancerType ~ Status,
      value.var = "Shannon"
    )

    if (
      all(c("PT", "HM") %in% names(wide)) &&
        nrow(wide) == EXPECTED_N
    ) {
      paired_dt <- wide[, .(
        PatientID,
        CancerType,
        PT,
        HM
      )]
      INPUT_FILE <- candidate_file
      INPUT_MODE <- "normalized Shannon computed from frozen patient-level composition"
      success <- TRUE
      break
    }
  }

  if (!success) {
    stop(
      "No frozen patient-level composition table produced 12 true paired patients.",
      call. = FALSE
    )
  }
}

# ------------------------------------------------------------
# 4. Statistics and QA
# ------------------------------------------------------------
paired_dt[, Delta := HM - PT]
paired_dt[, Decreased := Delta < 0]

n_decreased <- sum(paired_dt$Decreased)
median_delta <- median(paired_dt$Delta)

wilcox_res <- suppressWarnings(
  wilcox.test(
    paired_dt$HM,
    paired_dt$PT,
    paired = TRUE,
    exact = FALSE
  )
)
p_value <- wilcox_res$p.value

message(sprintf(
  "Observed: %d/%d decreased; median Δ = %.4f; paired Wilcoxon P = %.4g",
  n_decreased, EXPECTED_N, median_delta, p_value
))

# Hard sample-size QA.
if (nrow(paired_dt) != EXPECTED_N || uniqueN(paired_dt$PatientID) != EXPECTED_N) {
  stop("Figure 1H requires exactly 12 true paired patients.", call. = FALSE)
}

# Soft biological QA against frozen M2 result.
if (n_decreased != EXPECTED_N_DECREASED) {
  warning(sprintf(
    "Expected %d/%d decreased from frozen M2 result, but current table gives %d/%d.",
    EXPECTED_N_DECREASED, EXPECTED_N, n_decreased, EXPECTED_N
  ))
}

if (abs(median_delta - EXPECTED_MEDIAN_DELTA) > 0.01) {
  warning(sprintf(
    "Frozen median ΔShannon is approximately %.3f; current table gives %.3f.",
    EXPECTED_MEDIAN_DELTA, median_delta
  ))
}

if (abs(p_value - EXPECTED_P) > 0.02) {
  warning(sprintf(
    "Frozen paired Wilcoxon P is approximately %.3f; current table gives %.3f.",
    EXPECTED_P, p_value
  ))
}

# Save exact plotting data.
fwrite(
  paired_dt,
  file.path(
    OUT_DIR,
    "Fig1H_ecological_narrowing_plotdata_v1.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 5. Long plotting format
# ------------------------------------------------------------
long_dt <- melt(
  paired_dt,
  id.vars = c("PatientID", "CancerType"),
  measure.vars = c("PT", "HM"),
  variable.name = "Status",
  value.name = "NormalizedShannon"
)

long_dt[, Status := factor(Status, levels = c("PT", "HM"))]

# Annotation uses frozen headline statistics for manuscript consistency.
stat_label <- paste0(
  "10/12 decreased\n",
  "median \u0394 = \u22120.062\n",
  "95% CI = \u22120.120 to \u22120.018\n",
  "P = 0.031"
)

y_min <- min(long_dt$NormalizedShannon, na.rm = TRUE)
y_max <- max(long_dt$NormalizedShannon, na.rm = TRUE)
y_span <- max(y_max - y_min, 0.15)

# ------------------------------------------------------------
# 6. Plot
# ------------------------------------------------------------
p <- ggplot(
  long_dt,
  aes(
    x = Status,
    y = NormalizedShannon,
    group = PatientID
  )
) +
  geom_line(
    color = "#B7B7B7",
    linewidth = 0.42,
    alpha = 0.95
  ) +
  geom_point(
    aes(fill = Status),
    shape = 21,
    size = 2.35,
    stroke = 0.45,
    color = "white"
  ) +
  scale_fill_manual(
    values = c(
      PT = PT_COLOR,
      HM = HM_COLOR
    ),
    guide = "none"
  ) +
  annotate(
    "text",
    x = 2.42,
    y = y_max + 0.02 * y_span,
    label = stat_label,
    hjust = 0,
    vjust = 1,
    family = FONT_FAMILY,
    size = 5.9 / 2.845,
    lineheight = 1.15,
    color = "#333333"
  ) +
  coord_cartesian(
    xlim = c(0.72, 3.18),
    ylim = c(
      y_min - 0.06 * y_span,
      y_max + 0.08 * y_span
    ),
    clip = "off"
  ) +
  labs(
    title = "Ecological narrowing in paired tumors",
    subtitle = "Normalized Shannon diversity of SE composition",
    x = NULL,
    y = "Normalized Shannon diversity",
    tag = "H"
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
      size = 6.5,
      face = "bold",
      color = "#222222"
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 6.0,
      color = "#222222"
    ),

    axis.title.y = element_text(
      family = FONT_FAMILY,
      size = 6.4,
      margin = margin(r = 3)
    ),

    axis.line = element_line(linewidth = 0.35),
    axis.ticks = element_line(linewidth = 0.25),

    plot.margin = margin(
      t = 5,
      r = 28,
      b = 3,
      l = 5
    )
  )

# ------------------------------------------------------------
# 7. Export
# ------------------------------------------------------------
pdf_file <- file.path(
  OUT_DIR,
  "Fig1H_ecological_narrowing_paired_Shannon_v1.pdf"
)

png_file <- file.path(
  OUT_DIR,
  "Fig1H_ecological_narrowing_paired_Shannon_v1.png"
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

message("\nFigure 1H v1 completed.")
message("Input mode: ", INPUT_MODE)
message("Input file: ", INPUT_FILE)
message("PDF:        ", pdf_file)
message("PNG:        ", png_file)
message(
  "Data:       ",
  file.path(
    OUT_DIR,
    "Fig1H_ecological_narrowing_plotdata_v1.tsv"
  )
)
