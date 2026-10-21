#!/usr/bin/env Rscript

# =============================================================================
# M4_1_localize_origin_structure_by_SE.R
#
# PROJECT
#   Pan-cancer spatial ecotype rewiring during metastatic progression
#
# M4 RESEARCH OBJECT
#   The fate of cancer-of-origin SE organization during PT -> HM remodeling.
#
# PURPOSE OF M4.1
#   Localize the whole-composition CancerType structure established in M3
#   to individual SE coordinates:
#
#     Which SE dimensions carry cancer-of-origin organization in PT and HM?
#
# IMPORTANT BOUNDARIES
#   This script deliberately does NOT:
#     - rerun Spatial EcoTyper;
#     - recompute M0-M3;
#     - test PT vs HM differential abundance for each cancer;
#     - repeat M3 cross-cancer distance/dispersion analyses;
#     - calculate PT-HM rank preservation (M4.2);
#     - classify SEs as "retained" or "reorganized";
#     - screen the 38 constituent cell states;
#     - create any new composite score/index.
#
# PRIMARY QUANTITY
#   For each SE coordinate and separately in PT and HM:
#
#       CLR(SE_k) ~ CancerType
#
#   R^2 is retained as a descriptive measure of how much patient-level
#   variation in that SE coordinate is organized by cancer origin.
#
#   No arbitrary R^2 cutoff is used and no SE category is assigned here.
#
# COHORTS
#   Full-8: CRC, PDAC, GC, UVM, LUAD, TNBC, PNET, SINET
#   Core-6: CRC, PDAC, GC, UVM, LUAD, TNBC
#
# INPUT
#   Frozen M3.1 patient-level CLR tables only.
#
# OUTPUT ROOT
#   ./SE_metastasis/results/01_panCancer_LM/M4_origin_SE_organization/
#     M4_1_origin_structure/
#
# MAIN OUTPUTS
#   M4_1_perSE_CancerType_R2.tsv
#   M4_1_cancer_status_SE_centroids_long.tsv
#   M4_1_cancer_status_patient_counts.tsv
#   M4_1_input_manifest.tsv
#   plots/M4_1_perSE_CancerType_R2_draft.png
#   plots/M4_1_perSE_CancerType_R2_draft.pdf
#   reports/M4_1_origin_structure_report.txt
# =============================================================================


# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

M3_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M3_host_organ_convergence"
)
M31_DIR <- file.path(M3_ROOT, "M3_1_input")

M4_ROOT <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M4_origin_SE_organization"
)
OUT_DIR <- file.path(M4_ROOT, "M4_1_origin_structure")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(M4_ROOT, OUT_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

REPORT_FILE <- file.path(
  REPORT_DIR,
  "M4_1_origin_structure_report.txt"
)

FULL8_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

CORE6_CANCERS <- c(
  "CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC"
)

FINAL_SES <- paste0("SE", 1:9)
STATUS_LEVELS <- c("PT", "HM")


# -----------------------------------------------------------------------------
# 1. PACKAGES
# -----------------------------------------------------------------------------

required_pkgs <- c("data.table", "ggplot2")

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
})


# -----------------------------------------------------------------------------
# 2. HELPERS
# -----------------------------------------------------------------------------

msg <- function(...) {
  cat(paste0(...), "\n")
}

write_tsv <- function(x, path) {
  data.table::fwrite(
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

stop_missing_cols <- function(x, required, label) {
  miss <- setdiff(required, names(x))
  if (length(miss) > 0) {
    stop(
      label,
      " is missing required columns:\n",
      paste(miss, collapse = "\n")
    )
  }
}

resolve_input <- function(preferred_path, search_root, filename) {
  if (file.exists(preferred_path)) {
    return(normalizePath(preferred_path, winslash = "/", mustWork = TRUE))
  }

  if (!dir.exists(search_root)) {
    stop(
      "Preferred input not found and search root does not exist:\n",
      preferred_path,
      "\nSearch root: ", search_root
    )
  }

  hits <- list.files(
    search_root,
    recursive = TRUE,
    full.names = TRUE
  )
  hits <- hits[basename(hits) == filename]

  if (length(hits) == 0) {
    stop(
      "Required input not found:\n",
      preferred_path,
      "\nNo fallback match for: ", filename
    )
  }

  if (length(hits) > 1) {
    stop(
      "Multiple fallback matches found for ", filename,
      ". Refusing to guess:\n",
      paste(hits, collapse = "\n")
    )
  }

  normalizePath(hits, winslash = "/", mustWork = TRUE)
}

file_manifest_row <- function(label, path, role) {
  fi <- file.info(path)
  data.table(
    InputLabel = label,
    Path = path,
    Role = role,
    FileSizeBytes = as.numeric(fi$size),
    ModifiedTime = format(fi$mtime, "%Y-%m-%d %H:%M:%S %z"),
    MD5 = unname(tools::md5sum(path))
  )
}

format_top_r2 <- function(x, n = 4L) {
  if (nrow(x) == 0) return("None")
  z <- x[order(-R2)][seq_len(min(n, .N))]
  paste0(
    z$SE,
    "=", sprintf("%.3f", z$R2),
    collapse = ", "
  )
}


# -----------------------------------------------------------------------------
# 3. RESOLVE FROZEN M3 INPUTS
# -----------------------------------------------------------------------------

msg("Resolving frozen M3.1 inputs ...")

full8_file <- resolve_input(
  file.path(M31_DIR, "M3_1_patient_full8_CLR.tsv"),
  M3_ROOT,
  "M3_1_patient_full8_CLR.tsv"
)

core6_file <- resolve_input(
  file.path(M31_DIR, "M3_1_patient_core6_CLR.tsv"),
  M3_ROOT,
  "M3_1_patient_core6_CLR.tsv"
)

input_manifest <- rbindlist(list(
  file_manifest_row(
    "M3_Full8_patient_CLR",
    full8_file,
    "Frozen Full-8 patient-status SE1-SE9 CLR coordinates from M3.1"
  ),
  file_manifest_row(
    "M3_Core6_patient_CLR",
    core6_file,
    "Frozen Core-6 sensitivity patient-status SE1-SE9 CLR coordinates from M3.1"
  )
))

write_tsv(
  input_manifest,
  file.path(OUT_DIR, "M4_1_input_manifest.tsv")
)


# -----------------------------------------------------------------------------
# 4. READ AND AUDIT INPUTS
# -----------------------------------------------------------------------------

msg("Reading patient-level CLR tables ...")

full8 <- fread(full8_file, na.strings = c("NA", ""))
core6 <- fread(core6_file, na.strings = c("NA", ""))

required_cols <- c(
  "CancerType", "PatientID", "DiseaseStatus",
  FINAL_SES
)

stop_missing_cols(full8, required_cols, "M3 Full-8 patient CLR table")
stop_missing_cols(core6, required_cols, "M3 Core-6 patient CLR table")

audit_cohort <- function(dt, expected_cancers, cohort_label) {

  assert_true(
    all(dt$CancerType %in% expected_cancers),
    paste0(cohort_label, ": unexpected CancerType detected.")
  )

  assert_true(
    setequal(unique(dt$CancerType), expected_cancers),
    paste0(
      cohort_label,
      ": cancer set does not match frozen contract.\nExpected: ",
      paste(expected_cancers, collapse = ", "),
      "\nFound: ",
      paste(sort(unique(dt$CancerType)), collapse = ", ")
    )
  )

  assert_true(
    all(dt$DiseaseStatus %in% STATUS_LEVELS),
    paste0(cohort_label, ": status outside PT/HM detected.")
  )

  assert_true(
    setequal(unique(dt$DiseaseStatus), STATUS_LEVELS),
    paste0(cohort_label, ": both PT and HM must be present.")
  )

  if (anyDuplicated(dt[, .(CancerType, PatientID, DiseaseStatus)])) {
    stop(
      cohort_label,
      ": duplicated CancerType/PatientID/DiseaseStatus patient-status units."
    )
  }

  for (se in FINAL_SES) {
    if (!is.numeric(dt[[se]])) {
      stop(cohort_label, ": ", se, " is not numeric.")
    }
    if (any(!is.finite(dt[[se]]))) {
      stop(cohort_label, ": non-finite values detected in ", se, ".")
    }
  }

  clr_sum <- rowSums(as.matrix(dt[, ..FINAL_SES]))

  if (max(abs(clr_sum), na.rm = TRUE) > 1e-7) {
    stop(
      cohort_label,
      ": CLR closure check failed. Max |sum(SE1:SE9)| = ",
      signif(max(abs(clr_sum), na.rm = TRUE), 6)
    )
  }

  invisible(TRUE)
}

audit_cohort(full8, FULL8_CANCERS, "Full-8")
audit_cohort(core6, CORE6_CANCERS, "Core-6")

# Ensure Core-6 is exactly the corresponding subset of Full-8.
full8_core <- full8[CancerType %in% CORE6_CANCERS]

key_cols <- c("CancerType", "PatientID", "DiseaseStatus", FINAL_SES)

x <- copy(full8_core[, ..key_cols])
y <- copy(core6[, ..key_cols])

setorderv(x, c("CancerType", "PatientID", "DiseaseStatus"))
setorderv(y, c("CancerType", "PatientID", "DiseaseStatus"))

assert_true(
  identical(
    x[, .(CancerType, PatientID, DiseaseStatus)],
    y[, .(CancerType, PatientID, DiseaseStatus)]
  ),
  "Core-6 patient keys are not identical to the Core-6 subset of Full-8."
)

max_core6_difference <- max(
  abs(
    as.matrix(x[, ..FINAL_SES]) -
      as.matrix(y[, ..FINAL_SES])
  )
)

assert_true(
  max_core6_difference <= 1e-12,
  paste0(
    "Core-6 CLR values differ from the Full-8 subset. Max difference = ",
    signif(max_core6_difference, 6)
  )
)


# -----------------------------------------------------------------------------
# 5. FREEZE PATIENT COUNTS
# -----------------------------------------------------------------------------

msg("Summarizing cancer/status patient counts ...")

count_one <- function(dt, cohort_label) {
  out <- dt[
    ,
    .(
      nPatients = uniqueN(PatientID)
    ),
    by = .(CancerType, DiseaseStatus)
  ]
  out[, Cohort := cohort_label]
  out[, CancerOrder := match(
    CancerType,
    if (cohort_label == "Full-8") FULL8_CANCERS else CORE6_CANCERS
  )]
  out[, StatusOrder := match(DiseaseStatus, STATUS_LEVELS)]
  setorder(out, CancerOrder, StatusOrder)
  out[]
}

patient_counts <- rbindlist(
  list(
    count_one(full8, "Full-8"),
    count_one(core6, "Core-6")
  ),
  use.names = TRUE
)

write_tsv(
  patient_counts,
  file.path(OUT_DIR, "M4_1_cancer_status_patient_counts.tsv")
)


# -----------------------------------------------------------------------------
# 6. PATIENT-EQUAL CANCER x STATUS x SE CENTROIDS
#
# These are exported now because M4.2 will ask whether the cross-cancer
# ordering of each SE is preserved from PT to HM.
# No preservation correlation is calculated in M4.1.
# -----------------------------------------------------------------------------

msg("Calculating patient-equal cancer/status SE centroids ...")

to_long <- function(dt, cohort_label) {

  id_vars <- intersect(
    c(
      "CancerType", "PatientID", "DiseaseStatus",
      "PatientStatusID", "Study_accession", "Dataset",
      "RecoveryPctAmongEligible_mean",
      "AnyLowRecoverySample"
    ),
    names(dt)
  )

  out <- melt(
    copy(dt),
    id.vars = id_vars,
    measure.vars = FINAL_SES,
    variable.name = "SE",
    value.name = "CLR"
  )

  out[, Cohort := cohort_label]
  out[, SE := factor(SE, levels = FINAL_SES)]
  out[]
}

full8_long <- to_long(full8, "Full-8")
core6_long <- to_long(core6, "Core-6")

all_long <- rbindlist(
  list(full8_long, core6_long),
  use.names = TRUE,
  fill = TRUE
)

centroids <- all_long[
  ,
  .(
    PatientEqualCLR = mean(CLR),
    MedianPatientCLR = median(CLR),
    nPatients = uniqueN(PatientID)
  ),
  by = .(
    Cohort,
    CancerType,
    DiseaseStatus,
    SE
  )
]

centroids[, SEOrder := match(as.character(SE), FINAL_SES)]
centroids[, StatusOrder := match(DiseaseStatus, STATUS_LEVELS)]
centroids[, CancerOrder := fcase(
  Cohort == "Full-8", match(CancerType, FULL8_CANCERS),
  Cohort == "Core-6", match(CancerType, CORE6_CANCERS)
)]

setorder(
  centroids,
  Cohort,
  StatusOrder,
  SEOrder,
  CancerOrder
)

write_tsv(
  centroids,
  file.path(
    OUT_DIR,
    "M4_1_cancer_status_SE_centroids_long.tsv"
  )
)


# -----------------------------------------------------------------------------
# 7. PER-SE CANCERTYPE VARIANCE EXPLAINED
#
# For each status separately:
#   CLR(SE_k) ~ CancerType
#
# R^2 is descriptive. It localizes the global CancerType structure from M3
# to individual SE coordinates. It is NOT used here to define categories.
# -----------------------------------------------------------------------------

msg("Estimating per-SE CancerType R^2 ...")

calc_per_se_r2 <- function(long_dt, cohort_label, status_label) {

  z <- long_dt[
    Cohort == cohort_label &
      DiseaseStatus == status_label
  ]

  ans <- z[
    ,
    {
      dat <- .SD[, .(CLR, CancerType, PatientID)]
      dat[, CancerType := factor(CancerType)]

      if (uniqueN(dat$CancerType) < 2L) {
        list(
          R2 = NA_real_,
          nPatients = uniqueN(dat$PatientID),
          nCancerTypes = uniqueN(dat$CancerType),
          ResidualDF = NA_integer_
        )
      } else {
        fit <- lm(CLR ~ CancerType, data = dat)
        sm <- summary(fit)

        list(
          R2 = unname(sm$r.squared),
          nPatients = uniqueN(dat$PatientID),
          nCancerTypes = uniqueN(dat$CancerType),
          ResidualDF = unname(df.residual(fit))
        )
      }
    },
    by = .(SE)
  ]

  ans[, `:=`(
    Cohort = cohort_label,
    DiseaseStatus = status_label
  )]

  ans[, RankWithinStatus := frank(
    -R2,
    ties.method = "min",
    na.last = "keep"
  )]

  ans[]
}

r2_table <- rbindlist(
  list(
    calc_per_se_r2(all_long, "Full-8", "PT"),
    calc_per_se_r2(all_long, "Full-8", "HM"),
    calc_per_se_r2(all_long, "Core-6", "PT"),
    calc_per_se_r2(all_long, "Core-6", "HM")
  ),
  use.names = TRUE
)

r2_table[, SE := factor(as.character(SE), levels = FINAL_SES)]
r2_table[, SEOrder := match(as.character(SE), FINAL_SES)]
r2_table[, CohortOrder := match(Cohort, c("Full-8", "Core-6"))]
r2_table[, StatusOrder := match(DiseaseStatus, STATUS_LEVELS)]

setorder(
  r2_table,
  CohortOrder,
  StatusOrder,
  SEOrder
)

write_tsv(
  r2_table,
  file.path(OUT_DIR, "M4_1_perSE_CancerType_R2.tsv")
)


# -----------------------------------------------------------------------------
# 8. DRAFT PLOT
#
# Purpose:
#   Show where cancer-of-origin organization resides across SE1-SE9.
#
# This is not a PT-vs-HM differential plot; no statistical comparison of
# R^2 values between statuses is performed here.
# -----------------------------------------------------------------------------

msg("Plotting per-SE CancerType R^2 ...")

plot_dt <- copy(r2_table)
plot_dt[, SE := factor(as.character(SE), levels = rev(FINAL_SES))]
plot_dt[, DiseaseStatus := factor(
  DiseaseStatus,
  levels = STATUS_LEVELS
)]
plot_dt[, Cohort := factor(
  Cohort,
  levels = c("Full-8", "Core-6")
)]

p <- ggplot(
  plot_dt,
  aes(
    x = R2,
    y = SE,
    shape = DiseaseStatus
  )
) +
  geom_segment(
    aes(
      x = 0,
      xend = R2,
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
  facet_grid(
    rows = vars(Cohort),
    cols = vars(DiseaseStatus)
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = expression(
      R^2 ~ "of patient-level CLR explained by CancerType"
    ),
    y = NULL,
    title = "Cancer-of-origin organization across individual SE coordinates",
    subtitle = paste0(
      "Descriptive per-SE models: CLR(SE) ~ CancerType; ",
      "Full-8 primary analysis and Core-6 sensitivity"
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "none",
    plot.title.position = "plot",
    panel.spacing = grid::unit(1.0, "lines")
  )

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_1_perSE_CancerType_R2_draft.png"
  ),
  plot = p,
  width = 8.0,
  height = 6.2,
  dpi = 320
)

ggsave(
  filename = file.path(
    PLOT_DIR,
    "M4_1_perSE_CancerType_R2_draft.pdf"
  ),
  plot = p,
  width = 8.0,
  height = 6.2,
  device = cairo_pdf
)


# -----------------------------------------------------------------------------
# 9. REPORT
# -----------------------------------------------------------------------------

msg("Writing M4.1 report ...")

full8_pt_top <- r2_table[
  Cohort == "Full-8" & DiseaseStatus == "PT"
]
full8_hm_top <- r2_table[
  Cohort == "Full-8" & DiseaseStatus == "HM"
]
core6_pt_top <- r2_table[
  Cohort == "Core-6" & DiseaseStatus == "PT"
]
core6_hm_top <- r2_table[
  Cohort == "Core-6" & DiseaseStatus == "HM"
]

report_lines <- c(
  "M4.1 — LOCALIZE CANCER-OF-ORIGIN STRUCTURE TO INDIVIDUAL SE COORDINATES",
  "Project: Pan-cancer spatial ecotype rewiring during metastatic progression",
  "",
  "RESEARCH QUESTION",
  paste(
    "Which individual SE dimensions carry the CancerType organization",
    "that remained evident in the whole 9-SE composition space in M3?"
  ),
  "",
  "ANALYSIS BOUNDARY",
  paste(
    "M4.1 is descriptive localization of origin structure.",
    "It does not test PT-HM differential abundance, does not classify SEs",
    "as retained/reorganized, and does not inspect constituent cell states."
  ),
  "",
  "INPUTS",
  paste(capture.output(print(input_manifest)), collapse = "\n"),
  "",
  "COHORT COUNTS",
  paste(capture.output(print(patient_counts)), collapse = "\n"),
  "",
  "PRIMARY QUANTITY",
  "For each SE and each status separately: CLR(SE) ~ CancerType",
  "Reported quantity: ordinary R^2 (no arbitrary cutoff; no new score/index).",
  "",
  "FULL-8 — LARGEST R2 VALUES (DESCRIPTIVE ONLY)",
  paste0("PT: ", format_top_r2(full8_pt_top)),
  paste0("HM: ", format_top_r2(full8_hm_top)),
  "",
  "CORE-6 SENSITIVITY — LARGEST R2 VALUES (DESCRIPTIVE ONLY)",
  paste0("PT: ", format_top_r2(core6_pt_top)),
  paste0("HM: ", format_top_r2(core6_hm_top)),
  "",
  "IMPORTANT INTERPRETATION NOTE",
  paste(
    "The ranking above is only a descriptive summary of M4.1.",
    "Do not label any SE as origin-retained or reorganized from R2 alone."
  ),
  paste(
    "M4.2 must next compare the PT and HM cross-cancer ordering of each SE",
    "using the exported patient-equal cancer centroids."
  ),
  "",
  "KEY OUTPUTS",
  file.path(OUT_DIR, "M4_1_perSE_CancerType_R2.tsv"),
  file.path(OUT_DIR, "M4_1_cancer_status_SE_centroids_long.tsv"),
  file.path(OUT_DIR, "M4_1_cancer_status_patient_counts.tsv"),
  file.path(OUT_DIR, "M4_1_input_manifest.tsv"),
  file.path(PLOT_DIR, "M4_1_perSE_CancerType_R2_draft.png"),
  file.path(PLOT_DIR, "M4_1_perSE_CancerType_R2_draft.pdf"),
  "",
  "NEXT STEP",
  paste(
    "M4.2: for each SE, compare cancer-level PT versus HM centroid ordering",
    "to determine whether cancer-of-origin organization is preserved or reorganized."
  )
)

writeLines(
  report_lines,
  REPORT_FILE,
  useBytes = TRUE
)

msg("M4.1 completed.")
msg("Report: ", REPORT_FILE)
msg("R2 table: ", file.path(OUT_DIR, "M4_1_perSE_CancerType_R2.tsv"))
msg("Centroids: ", file.path(OUT_DIR, "M4_1_cancer_status_SE_centroids_long.tsv"))
msg("Plot: ", file.path(PLOT_DIR, "M4_1_perSE_CancerType_R2_draft.png"))
