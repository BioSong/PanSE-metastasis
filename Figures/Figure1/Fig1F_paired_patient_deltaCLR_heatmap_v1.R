#!/usr/bin/env Rscript

# Figure 1F — Paired-patient SE rewiring
# Version: v2
#
# Main display:
#   12 true paired PT–HM patients × SE1–SE9
#   signed paired ΔCLR = HM − PT
#
# Key fixes vs v1:
#   1) Direct paired-ΔCLR tables with duplicated PatientID×SE rows are handled
#      conservatively:
#        - identical duplicates are collapsed;
#        - non-identical duplicates trigger fallback to frozen patient-level CLR.
#   2) Zero-byte TSV/CSV files are excluded from scanning.
#   3) The plotting geometry is matched to Figure 1E for side-by-side placement.
#   4) Figure 1F omits its own colorbar; Figure 1E supplies the shared ΔCLR legend.
#   5) Figure 1E and 1F use the same ±4 ΔCLR scale and the same panel size.
#
# Output directory:
#   ./SE_metastasis/Figures/Figure 1/Figure 1F/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

# ------------------------------------------------------------
# 0. Settings
# ------------------------------------------------------------
PROJECT_DIR <- "./SE_metastasis"
OUT_DIR <- file.path(PROJECT_DIR, "Figures", "Figure 1", "Figure 1F")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAMILY <- "Arial"

# Match Fig. 1E dimensions for side-by-side assembly.
OUT_WIDTH_MM <- 82
OUT_HEIGHT_MM <- 61

EXPECTED_N_PAIRED <- 12L
CANCER_ORDER <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET")
SE_LEVELS <- paste0("SE", 1:9)

COLOR_LIMIT <- 4
NEG_COLOR <- "#3B6FB6"
MID_COLOR <- "#FFFFFF"
POS_COLOR <- "#C94440"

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

normalize_se <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y <- gsub("^SPATIAL[_ ]?ECOTYPE[_ ]?", "SE", y)
  y <- gsub("^ECOTYPE[_ ]?", "SE", y)
  y <- gsub("^SE[_ -]?", "SE", y)
  y
}

# ------------------------------------------------------------
# 2. Search result-level tables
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

# Exclude zero-byte files and very large raw-like tables.
scan_files <- all_files[
  !is.na(fi$size) &
    fi$size > 0 &
    fi$size <= 150 * 1024^2
]

# ------------------------------------------------------------
# 3. Try direct paired ΔCLR result table
# ------------------------------------------------------------
delta_candidates <- list()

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

  se_col <- pick_col(nms, c(
    "SE", "SpatialEcotype", "Spatial_Ecotype",
    "Ecotype", "SE_ID", "SEID"
  ))

  delta_col <- pick_col(nms, c(
    "DeltaCLR", "deltaCLR", "delta_clr", "Delta_CLR",
    "dCLR", "PairedDeltaCLR", "paired_delta_clr",
    "HM_minus_PT_CLR", "HMminusPT_CLR",
    "Delta", "delta"
  ))

  score <- 0
  if (!is.na(patient_col)) score <- score + 8
  if (!is.na(cancer_col)) score <- score + 4
  if (!is.na(se_col)) score <- score + 6
  if (!is.na(delta_col)) score <- score + 10

  b <- basename(f)

  score <- score + 7 * grepl("M2[_\\.-]?5", b, ignore.case = TRUE)
  score <- score + 6 * grepl("paired", b, ignore.case = TRUE)
  score <- score + 5 * grepl("delta", b, ignore.case = TRUE)
  score <- score + 4 * grepl("clr", b, ignore.case = TRUE)
  score <- score + 3 * grepl("trajectory|rewir", b, ignore.case = TRUE)

  score <- score - 7 * grepl("M4", b, ignore.case = TRUE)
  score <- score - 6 * grepl(
    "shannon|diversity|prevalence|distance",
    b,
    ignore.case = TRUE
  )

  if (score >= 22) {
    delta_candidates[[length(delta_candidates) + 1L]] <- data.table(
      file = f,
      score = score
    )
  }
}

paired_dt <- NULL
INPUT_FILE <- NA_character_
INPUT_MODE <- NA_character_

if (length(delta_candidates)) {
  dc <- rbindlist(delta_candidates)
  setorder(dc, -score, file)

  message("Top direct paired ΔCLR candidates:")
  print(dc[1:min(.N, 8), .(score, file)])

  for (candidate_file in dc$file) {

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

    se_col <- pick_col(nms, c(
      "SE", "SpatialEcotype", "Spatial_Ecotype",
      "Ecotype", "SE_ID", "SEID"
    ))

    delta_col <- pick_col(nms, c(
      "DeltaCLR", "deltaCLR", "delta_clr", "Delta_CLR",
      "dCLR", "PairedDeltaCLR", "paired_delta_clr",
      "HM_minus_PT_CLR", "HMminusPT_CLR",
      "Delta", "delta"
    ))

    if (any(is.na(c(patient_col, se_col, delta_col)))) next

    tmp <- data.table(
      PatientID = as.character(raw[[patient_col]]),
      SE = normalize_se(raw[[se_col]]),
      DeltaCLR = suppressWarnings(as.numeric(raw[[delta_col]]))
    )

    if (!is.na(cancer_col)) {
      tmp[, CancerType := normalize_cancer(raw[[cancer_col]])]
    } else {
      tmp[, CancerType := NA_character_]
    }

    tmp <- tmp[
      SE %in% SE_LEVELS &
        is.finite(DeltaCLR) &
        !is.na(PatientID) &
        nzchar(PatientID)
    ]

    if (!nrow(tmp)) next

    dup_summary <- tmp[, .(
      N = .N,
      MinDelta = min(DeltaCLR),
      MaxDelta = max(DeltaCLR)
    ), by = .(PatientID, SE)]

    # Identical duplicated rows can safely be collapsed.
    nonidentical_dup <- dup_summary[
      N > 1 & abs(MaxDelta - MinDelta) > 1e-10
    ]

    if (nrow(nonidentical_dup)) {
      message(
        "\nSkipping direct ΔCLR candidate because it contains ",
        "non-identical duplicated PatientID × SE rows:\n  ",
        candidate_file
      )
      next
    }

    tmp <- tmp[, .(
      DeltaCLR = DeltaCLR[1],
      CancerType = {
        z <- unique(CancerType[!is.na(CancerType) & nzchar(CancerType)])
        if (length(z) == 1) z else NA_character_
      }
    ), by = .(PatientID, SE)]

    # Only accept a direct table if it gives exactly the expected 12-patient grid.
    direct_n_patients <- uniqueN(tmp$PatientID)
    direct_n_rows <- nrow(tmp)

    if (
      direct_n_patients == EXPECTED_N_PAIRED &&
        direct_n_rows == EXPECTED_N_PAIRED * length(SE_LEVELS)
    ) {
      paired_dt <- tmp
      INPUT_FILE <- candidate_file
      INPUT_MODE <- "frozen paired ΔCLR table"
      message("\nUsing direct paired ΔCLR table: ", INPUT_FILE)
      break
    } else {
      message(
        "\nSkipping direct ΔCLR candidate because its dimensions are ",
        direct_n_patients, " patients × ",
        round(direct_n_rows / max(direct_n_patients, 1), 2),
        " rows/patient rather than 12 × 9:\n  ",
        candidate_file
      )
    }
  }
}

# ------------------------------------------------------------
# 4. Fallback: frozen patient-level CLR table
# ------------------------------------------------------------
if (is.null(paired_dt)) {

  message(
    "\nNo unambiguous direct paired-ΔCLR table was found. ",
    "Falling back to frozen patient-level CLR."
  )

  clr_candidates <- list()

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

    clr_col <- pick_col(nms, c(
      "CLR", "clr", "CLRvalue", "CLR_value",
      "SE_CLR", "se_clr",
      "PatientCLR", "patient_clr"
    ))

    score <- 0
    if (!is.na(patient_col)) score <- score + 8
    if (!is.na(cancer_col)) score <- score + 4
    if (!is.na(status_col)) score <- score + 7
    if (!is.na(se_col)) score <- score + 6
    if (!is.na(clr_col)) score <- score + 10

    b <- basename(f)

    score <- score + 5 * grepl("M2[_\\.-]?[1235]", b, ignore.case = TRUE)
    score <- score + 5 * grepl("patient", b, ignore.case = TRUE)
    score <- score + 5 * grepl("clr", b, ignore.case = TRUE)

    score <- score - 7 * grepl(
      "delta|rewir|distance|shannon|prevalence",
      b,
      ignore.case = TRUE
    )
    score <- score - 6 * grepl("M3|M4|M5|M6|M7|M8", b, ignore.case = TRUE)

    if (score >= 25) {
      clr_candidates[[length(clr_candidates) + 1L]] <- data.table(
        file = f,
        score = score
      )
    }
  }

  if (!length(clr_candidates)) {
    stop(
      paste0(
        "Cannot locate an unambiguous paired ΔCLR table or frozen patient-level CLR table.\n",
        "Figure 1F intentionally does not rerun upstream SE analysis."
      ),
      call. = FALSE
    )
  }

  cc <- rbindlist(clr_candidates)
  setorder(cc, -score, file)

  message("Top patient-level CLR candidates:")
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
    clr_col <- pick_col(nms, c(
      "CLR", "clr", "CLRvalue", "CLR_value",
      "SE_CLR", "se_clr",
      "PatientCLR", "patient_clr"
    ))

    if (any(is.na(c(
      patient_col, cancer_col, status_col, se_col, clr_col
    )))) next

    tmp <- data.table(
      PatientID = as.character(raw[[patient_col]]),
      CancerType = normalize_cancer(raw[[cancer_col]]),
      Status = normalize_status(raw[[status_col]]),
      SE = normalize_se(raw[[se_col]]),
      CLR = suppressWarnings(as.numeric(raw[[clr_col]]))
    )

    tmp <- tmp[
      CancerType %in% CANCER_ORDER &
        Status %in% c("PT", "HM") &
        SE %in% SE_LEVELS &
        is.finite(CLR) &
        !is.na(PatientID) &
        nzchar(PatientID)
    ]

    if (!nrow(tmp)) next

    # Technical duplicates within patient/status/SE are collapsed.
    tmp <- tmp[, .(
      CLR = mean(CLR, na.rm = TRUE)
    ), by = .(PatientID, CancerType, Status, SE)]

    paired_ids <- tmp[
      ,
      .(
        HasPT = any(Status == "PT"),
        HasHM = any(Status == "HM")
      ),
      by = .(PatientID, CancerType)
    ][HasPT & HasHM, .(PatientID, CancerType)]

    if (nrow(paired_ids) != EXPECTED_N_PAIRED) {
      next
    }

    tmp <- merge(
      tmp,
      paired_ids,
      by = c("PatientID", "CancerType")
    )

    wide <- dcast(
      tmp,
      PatientID + CancerType + SE ~ Status,
      value.var = "CLR"
    )

    if (!all(c("PT", "HM") %in% names(wide))) next

    candidate_paired <- wide[
      is.finite(PT) & is.finite(HM),
      .(
        PatientID,
        CancerType,
        SE,
        DeltaCLR = HM - PT
      )
    ]

    if (
      uniqueN(candidate_paired$PatientID) == EXPECTED_N_PAIRED &&
        nrow(candidate_paired) == EXPECTED_N_PAIRED * length(SE_LEVELS)
    ) {
      paired_dt <- candidate_paired
      INPUT_FILE <- candidate_file
      INPUT_MODE <- "frozen patient-level CLR; paired HM − PT calculated for plotting"
      success <- TRUE
      message("\nUsing frozen patient-level CLR table: ", INPUT_FILE)
      break
    }
  }

  if (!success) {
    stop(
      paste0(
        "Patient-level CLR candidates were found, but none produced exactly ",
        EXPECTED_N_PAIRED, " true paired patients × 9 SEs.\n",
        "Please inspect the frozen M2 patient-level CLR table."
      ),
      call. = FALSE
    )
  }
}

# ------------------------------------------------------------
# 5. Final standardization + hard QA
# ------------------------------------------------------------
paired_dt[, PatientID := as.character(PatientID)]
paired_dt[, CancerType := normalize_cancer(CancerType)]
paired_dt[, SE := normalize_se(SE)]
paired_dt[, DeltaCLR := suppressWarnings(as.numeric(DeltaCLR))]

paired_dt <- paired_dt[
  CancerType %in% CANCER_ORDER &
    SE %in% SE_LEVELS &
    is.finite(DeltaCLR)
]

dup <- paired_dt[, .N, by = .(PatientID, SE)][N > 1]

if (nrow(dup)) {
  print(dup)
  stop(
    "Duplicate PatientID × SE rows remain after input disambiguation.",
    call. = FALSE
  )
}

n_patients <- uniqueN(paired_dt$PatientID)

if (n_patients != EXPECTED_N_PAIRED) {
  stop(
    sprintf(
      "Expected %d paired patients, found %d.",
      EXPECTED_N_PAIRED, n_patients
    ),
    call. = FALSE
  )
}

expected_grid <- CJ(
  PatientID = unique(paired_dt$PatientID),
  SE = SE_LEVELS,
  unique = TRUE
)

qa <- merge(
  expected_grid,
  paired_dt[, .(PatientID, SE, DeltaCLR)],
  by = c("PatientID", "SE"),
  all.x = TRUE
)

missing_cells <- qa[is.na(DeltaCLR)]

if (nrow(missing_cells)) {
  print(missing_cells)
  stop(
    sprintf(
      "Paired matrix is incomplete: %d missing PatientID × SE cells.",
      nrow(missing_cells)
    ),
    call. = FALSE
  )
}

message(sprintf(
  "QA passed: %d paired patients × 9 SEs = %d ΔCLR values.",
  n_patients, nrow(qa)
))

# ------------------------------------------------------------
# 6. Patient ordering
# ------------------------------------------------------------
patient_meta <- unique(
  paired_dt[, .(PatientID, CancerType)]
)

patient_meta[, CancerRank := match(CancerType, CANCER_ORDER)]
setorder(patient_meta, CancerRank, PatientID)

# Patient IDs already usually encode cancer; keep labels compact for
# side-by-side layout with Fig. 1E.
patient_meta[, DisplayPatient := PatientID]

display_map <- setNames(
  patient_meta$DisplayPatient,
  patient_meta$PatientID
)

paired_dt[, DisplayPatient := display_map[PatientID]]

display_order <- patient_meta$DisplayPatient

paired_dt[, DisplayPatient := factor(
  DisplayPatient,
  levels = rev(display_order)
)]

paired_dt[, SE := factor(SE, levels = SE_LEVELS)]

# Subtle separators between cancer-origin blocks.
patient_meta[, ForwardIndex := .I]

group_end <- patient_meta[
  ,
  .(end = max(ForwardIndex)),
  by = CancerType
][order(end)]

sep_forward <- group_end$end[-nrow(group_end)] + 0.5
sep_y <- EXPECTED_N_PAIRED - sep_forward + 1

n_saturated <- paired_dt[
  abs(DeltaCLR) > COLOR_LIMIT,
  .N
]

message(sprintf(
  "Shared Fig.1E/1F color scale = ±%g ΔCLR; saturated cells = %d/%d.",
  COLOR_LIMIT, n_saturated, nrow(paired_dt)
))

# ------------------------------------------------------------
# 7. Save exact plotting data
# ------------------------------------------------------------
fwrite(
  paired_dt[, .(
    PatientID,
    CancerType,
    DisplayPatient = as.character(DisplayPatient),
    SE = as.character(SE),
    DeltaCLR,
    SaturatedAtSharedScale = abs(DeltaCLR) > COLOR_LIMIT
  )],
  file.path(
    OUT_DIR,
    "Fig1F_paired_patient_deltaCLR_plotdata_v2.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 8. Plot
# ------------------------------------------------------------
p <- ggplot(
  paired_dt,
  aes(
    x = SE,
    y = DisplayPatient,
    fill = DeltaCLR
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.40,
    width = 0.96,
    height = 0.94
  ) +
  {
    if (length(sep_y)) {
      geom_hline(
        yintercept = sep_y,
        linewidth = 0.30,
        color = "#9A9A9A"
      )
    }
  } +
  scale_fill_gradient2(
    low = NEG_COLOR,
    mid = MID_COLOR,
    high = POS_COLOR,
    midpoint = 0,
    limits = c(-COLOR_LIMIT, COLOR_LIMIT),
    oob = squish,
    guide = "none"
  ) +
  labs(
    title = "Paired-patient SE rewiring",
    subtitle = expression("Within-patient " * Delta * "CLR (HM \u2212 PT)"),
    x = NULL,
    y = NULL,
    tag = "F"
  ) +
  # Do NOT use coord_fixed here:
  # Fig. 1F has 12 rows whereas Fig. 1E has 8 rows.
  # Keeping identical external width/height allows clean side-by-side assembly.
  coord_cartesian(clip = "off") +
  theme_minimal(
    base_family = FONT_FAMILY,
    base_size = 6.5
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
      color = "#222222"
    ),

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 5.8,
      color = "#222222",
      margin = margin(r = 2.5)
    ),

    axis.ticks = element_blank(),
    panel.grid = element_blank(),

    # Intentionally no legend:
    # Fig. 1E colorbar is the shared ΔCLR legend for E+F.
    legend.position = "none",

    plot.margin = margin(
      t = 5,
      r = 3,
      b = 10,
      l = 6
    )
  )

# ------------------------------------------------------------
# 9. Export
# ------------------------------------------------------------
pdf_file <- file.path(
  OUT_DIR,
  "Fig1F_paired_patient_deltaCLR_heatmap_v2.pdf"
)

png_file <- file.path(
  OUT_DIR,
  "Fig1F_paired_patient_deltaCLR_heatmap_v2.png"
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

message("\nFigure 1F v2 completed.")
message("Input mode: ", INPUT_MODE)
message("Input file: ", INPUT_FILE)
message("PDF:        ", pdf_file)
message("PNG:        ", png_file)
message(
  "Data:       ",
  file.path(
    OUT_DIR,
    "Fig1F_paired_patient_deltaCLR_plotdata_v2.tsv"
  )
)
