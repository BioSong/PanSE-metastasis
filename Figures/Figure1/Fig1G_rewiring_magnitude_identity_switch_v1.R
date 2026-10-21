#!/usr/bin/env Rscript

# Figure 1G — Patient-level rewiring magnitude and dominant-SE switching
# Version: v1
#
# Display:
#   Horizontal lollipop plot for the 12 true paired PT–HM patients.
#   x = Aitchison rewiring magnitude
#   y = patient
#   filled point = dominant SE changed from PT to HM
#   open point   = dominant SE retained
#   right-side label = PT dominant SE → HM dominant SE
#
# Scientific role:
#   Complement Fig. 1F by summarizing how far each patient moves in SE
#   compositional space and whether its dominant SE identity switches.
#
# Output directory:
#   ./SE_metastasis/Figures/Figure 1/Figure 1G/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------
# 0. Settings
# ------------------------------------------------------------
PROJECT_DIR <- "./SE_metastasis"
OUT_DIR <- file.path(PROJECT_DIR, "Figures", "Figure 1", "Figure 1G")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAMILY <- "Arial"
OUT_WIDTH_MM <- 82
OUT_HEIGHT_MM <- 61

EXPECTED_N_PAIRED <- 12L
CANCER_ORDER <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET")
SE_LEVELS <- paste0("SE", 1:9)

# ------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------
read_table <- function(f, nrows = -1L) {
  if (grepl("\\.csv(\\.gz)?$", f, ignore.case = TRUE)) {
    fread(f, nrows = nrows, na.strings = c("NA", "", "NaN"), showProgress = FALSE)
  } else {
    fread(f, sep = "\t", nrows = nrows,
          na.strings = c("NA", "", "NaN"), showProgress = FALSE)
  }
}

pick_col <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit)) hit[[1]] else NA_character_
}

normalize_status <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y[y %in% c("PRIMARY", "PRIMARY_TUMOR", "PRIMARY TUMOR", "PT")] <- "PT"
  y[y %in% c("HM", "LIVER_METASTASIS", "LIVER METASTASIS",
             "LIVER MET", "LM")] <- "HM"
  y
}

normalize_cancer <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y[y %in% c("COLORECTAL", "COLORECTAL CANCER", "COLORECTAL_CANCER")] <- "CRC"
  y[y %in% c("PANCREATIC", "PANCREATIC CANCER", "PANCREATIC_CANCER",
             "PANCREATIC DUCTAL ADENOCARCINOMA")] <- "PDAC"
  y[y %in% c("GASTRIC", "GASTRIC CANCER", "STOMACH")] <- "GC"
  y[y %in% c("LUNG ADENOCARCINOMA")] <- "LUAD"
  y[y %in% c("TRIPLE NEGATIVE BREAST CANCER",
             "TRIPLE-NEGATIVE BREAST CANCER")] <- "TNBC"
  y[y %in% c("PANCREATIC NEUROENDOCRINE TUMOR",
             "PANCREATIC NEUROENDOCRINE TUMOUR")] <- "PNET"
  y[y %in% c("SMALL INTESTINAL NEUROENDOCRINE TUMOR",
             "SMALL INTESTINAL NEUROENDOCRINE TUMOUR")] <- "SINET"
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
# 2. Search project result tables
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
    list.files(rr,
               pattern = "\\.(tsv|csv)(\\.gz)?$",
               recursive = TRUE,
               full.names = TRUE,
               ignore.case = TRUE)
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
# 3A. Prefer a frozen M2.5 patient summary table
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
  mag_col <- pick_col(nms, c(
    "AitchisonDistance", "Aitchison_distance", "aitchison_distance",
    "RewiringMagnitude", "rewiring_magnitude", "rewiringMagnitude",
    "Aitchison", "Distance", "distance"
  ))
  pt_dom_col <- pick_col(nms, c(
    "PT_DominantSE", "PTDominantSE", "DominantSE_PT",
    "PT_dominant_SE", "dominant_se_pt"
  ))
  hm_dom_col <- pick_col(nms, c(
    "HM_DominantSE", "HMDominantSE", "DominantSE_HM",
    "HM_dominant_SE", "dominant_se_hm"
  ))

  score <- 0
  if (!is.na(patient_col)) score <- score + 7
  if (!is.na(cancer_col)) score <- score + 3
  if (!is.na(mag_col)) score <- score + 10
  if (!is.na(pt_dom_col)) score <- score + 6
  if (!is.na(hm_dom_col)) score <- score + 6

  b <- basename(f)
  score <- score + 8 * grepl("M2[_\\.-]?5", b, ignore.case = TRUE)
  score <- score + 6 * grepl("rewir|aitchison|magnitude", b, ignore.case = TRUE)
  score <- score + 5 * grepl("dominant", b, ignore.case = TRUE)
  score <- score + 4 * grepl("paired", b, ignore.case = TRUE)
  score <- score - 6 * grepl("M3|M4|M5|M6|M7|M8", b, ignore.case = TRUE)

  if (score >= 24) {
    summary_candidates[[length(summary_candidates) + 1L]] <- data.table(
      file = f, score = score
    )
  }
}

plot_dt <- NULL
INPUT_FILE <- NA_character_
INPUT_MODE <- NA_character_

if (length(summary_candidates)) {
  sc <- rbindlist(summary_candidates)
  setorder(sc, -score, file)

  message("Top M2.5 summary candidates:")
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
    mag_col <- pick_col(nms, c(
      "AitchisonDistance", "Aitchison_distance", "aitchison_distance",
      "RewiringMagnitude", "rewiring_magnitude", "rewiringMagnitude",
      "Aitchison", "Distance", "distance"
    ))
    pt_dom_col <- pick_col(nms, c(
      "PT_DominantSE", "PTDominantSE", "DominantSE_PT",
      "PT_dominant_SE", "dominant_se_pt"
    ))
    hm_dom_col <- pick_col(nms, c(
      "HM_DominantSE", "HMDominantSE", "DominantSE_HM",
      "HM_dominant_SE", "dominant_se_hm"
    ))

    if (any(is.na(c(patient_col, mag_col, pt_dom_col, hm_dom_col)))) next

    tmp <- data.table(
      PatientID = as.character(raw[[patient_col]]),
      RewiringMagnitude = suppressWarnings(as.numeric(raw[[mag_col]])),
      PT_DominantSE = normalize_se(raw[[pt_dom_col]]),
      HM_DominantSE = normalize_se(raw[[hm_dom_col]])
    )

    if (!is.na(cancer_col)) {
      tmp[, CancerType := normalize_cancer(raw[[cancer_col]])]
    } else {
      tmp[, CancerType := NA_character_]
    }

    tmp <- unique(tmp[
      is.finite(RewiringMagnitude) &
        PT_DominantSE %in% SE_LEVELS &
        HM_DominantSE %in% SE_LEVELS &
        !is.na(PatientID) &
        nzchar(PatientID)
    ])

    if (uniqueN(tmp$PatientID) == EXPECTED_N_PAIRED && nrow(tmp) == EXPECTED_N_PAIRED) {
      plot_dt <- tmp
      INPUT_FILE <- candidate_file
      INPUT_MODE <- "frozen M2.5 patient summary"
      break
    }
  }
}

# ------------------------------------------------------------
# 3B. Fallback: derive plotting quantities from frozen patient-level CLR
# ------------------------------------------------------------
if (is.null(plot_dt)) {

  message("No complete M2.5 summary table found; using frozen patient-level CLR.")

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
      "SE_CLR", "se_clr", "PatientCLR", "patient_clr"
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
    score <- score - 7 * grepl("delta|rewir|distance|shannon|prevalence",
                               b, ignore.case = TRUE)
    score <- score - 6 * grepl("M3|M4|M5|M6|M7|M8", b, ignore.case = TRUE)

    if (score >= 25) {
      clr_candidates[[length(clr_candidates) + 1L]] <- data.table(
        file = f, score = score
      )
    }
  }

  if (!length(clr_candidates)) {
    stop(
      "Cannot locate a frozen M2.5 summary or patient-level CLR table.",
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
      "SE_CLR", "se_clr", "PatientCLR", "patient_clr"
    ))

    if (any(is.na(c(patient_col, cancer_col, status_col, se_col, clr_col)))) next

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

    if (nrow(paired_ids) != EXPECTED_N_PAIRED) next

    tmp <- merge(tmp, paired_ids, by = c("PatientID", "CancerType"))

    # Need complete 9-SE vectors for both states.
    complete_check <- tmp[
      ,
      .(nSE = uniqueN(SE)),
      by = .(PatientID, CancerType, Status)
    ]

    if (any(complete_check$nSE != length(SE_LEVELS))) next

    # Aitchison distance = Euclidean distance in CLR space.
    mag_dt <- tmp[
      order(SE),
      {
        pt <- CLR[Status == "PT"]
        hm <- CLR[Status == "HM"]

        se_pt <- SE[Status == "PT"]
        se_hm <- SE[Status == "HM"]

        # Align explicitly by SE.
        pt_vec <- setNames(pt, se_pt)[SE_LEVELS]
        hm_vec <- setNames(hm, se_hm)[SE_LEVELS]

        list(
          RewiringMagnitude = sqrt(sum((hm_vec - pt_vec)^2)),
          PT_DominantSE = names(pt_vec)[which.max(pt_vec)],
          HM_DominantSE = names(hm_vec)[which.max(hm_vec)]
        )
      },
      by = .(PatientID, CancerType)
    ]

    if (nrow(mag_dt) == EXPECTED_N_PAIRED) {
      plot_dt <- mag_dt
      INPUT_FILE <- candidate_file
      INPUT_MODE <- "derived from frozen patient-level CLR"
      success <- TRUE
      break
    }
  }

  if (!success) {
    stop(
      "No patient-level CLR table produced a complete 12-patient paired set.",
      call. = FALSE
    )
  }
}

# ------------------------------------------------------------
# 4. Final QA and plotting variables
# ------------------------------------------------------------
plot_dt[, CancerType := normalize_cancer(CancerType)]
plot_dt[, PT_DominantSE := normalize_se(PT_DominantSE)]
plot_dt[, HM_DominantSE := normalize_se(HM_DominantSE)]

if (uniqueN(plot_dt$PatientID) != EXPECTED_N_PAIRED || nrow(plot_dt) != EXPECTED_N_PAIRED) {
  stop("Figure 1G requires exactly 12 unique paired patients.", call. = FALSE)
}

plot_dt[, DominantSwitch := PT_DominantSE != HM_DominantSE]
plot_dt[, Transition := paste0(PT_DominantSE, " \u2192 ", HM_DominantSE)]

n_switch <- sum(plot_dt$DominantSwitch)
message(sprintf("Dominant SE changed in %d/%d paired patients.", n_switch, EXPECTED_N_PAIRED))

# Sort by rewiring magnitude, largest at top.
setorder(plot_dt, RewiringMagnitude)
plot_dt[, PatientLabel := factor(PatientID, levels = PatientID)]

# Right-side room for transition labels.
x_max <- max(plot_dt$RewiringMagnitude, na.rm = TRUE)
label_x <- x_max * 1.08
plot_xmax <- x_max * 1.43

# Save exact plotting data.
fwrite(
  plot_dt[, .(
    PatientID,
    CancerType,
    RewiringMagnitude,
    PT_DominantSE,
    HM_DominantSE,
    DominantSwitch,
    Transition
  )],
  file.path(
    OUT_DIR,
    "Fig1G_rewiring_magnitude_identity_switch_plotdata_v1.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 5. Plot
# ------------------------------------------------------------
p <- ggplot(
  plot_dt,
  aes(y = PatientLabel)
) +
  geom_segment(
    aes(
      x = 0,
      xend = RewiringMagnitude,
      yend = PatientLabel
    ),
    linewidth = 0.55,
    color = "#B8B8B8"
  ) +
  geom_point(
    aes(
      x = RewiringMagnitude,
      fill = DominantSwitch
    ),
    shape = 21,
    size = 2.4,
    stroke = 0.55,
    color = "#333333"
  ) +
  geom_text(
    aes(
      x = label_x,
      label = Transition
    ),
    hjust = 0,
    family = FONT_FAMILY,
    size = 5.8 / 2.845,
    color = "#333333"
  ) +
  scale_fill_manual(
    values = c(
      `FALSE` = "white",
      `TRUE` = "#3A3A3A"
    ),
    breaks = c(FALSE, TRUE),
    labels = c("Dominant SE retained", "Dominant SE changed"),
    name = NULL
  ) +
  scale_x_continuous(
    limits = c(0, plot_xmax),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "Patient-level rewiring magnitude",
    subtitle = sprintf(
      "Dominant SE changed in %d/%d paired patients",
      n_switch, EXPECTED_N_PAIRED
    ),
    x = "Aitchison distance, PT to HM",
    y = NULL,
    tag = "G"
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

    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 6.0,
      color = "#222222",
      margin = margin(r = 2.5)
    ),
    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 6.0,
      color = "#222222"
    ),
    axis.title.x = element_text(
      family = FONT_FAMILY,
      size = 6.4,
      margin = margin(t = 3)
    ),

    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.x = element_line(linewidth = 0.35),
    axis.ticks.x = element_line(linewidth = 0.25),

    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 5.8
    ),
    legend.key.width = grid::unit(3.2, "mm"),
    legend.key.height = grid::unit(2.5, "mm"),
    legend.spacing.x = grid::unit(1.0, "mm"),
    legend.margin = margin(t = 2, b = 0),

    plot.margin = margin(
      t = 5,
      r = 4,
      b = 1,
      l = 6
    )
  ) +
  guides(
    fill = guide_legend(
      override.aes = list(
        shape = 21,
        size = 2.5,
        color = "#333333"
      ),
      nrow = 1
    )
  )

# ------------------------------------------------------------
# 6. Export
# ------------------------------------------------------------
pdf_file <- file.path(
  OUT_DIR,
  "Fig1G_rewiring_magnitude_identity_switch_v1.pdf"
)

png_file <- file.path(
  OUT_DIR,
  "Fig1G_rewiring_magnitude_identity_switch_v1.png"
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

message("\nFigure 1G v1 completed.")
message("Input mode: ", INPUT_MODE)
message("Input file: ", INPUT_FILE)
message("PDF:        ", pdf_file)
message("PNG:        ", png_file)
message(
  "Data:       ",
  file.path(
    OUT_DIR,
    "Fig1G_rewiring_magnitude_identity_switch_plotdata_v1.tsv"
  )
)
