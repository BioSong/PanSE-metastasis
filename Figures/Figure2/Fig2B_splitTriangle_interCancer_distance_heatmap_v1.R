#!/usr/bin/env Rscript

# Figure 2B — PT/HM split-triangle inter-cancer Aitchison-distance heatmap
# Version: v3
#
# Scientific role:
#   Show cross-cancer separation in SE compositional space using one compact
#   split-triangle matrix:
#     - lower triangle = PT
#     - upper triangle = HM
#
# Priority:
#   1) Prefer frozen cancer-by-cancer distance matrices if available.
#   2) Otherwise derive the plotting matrix from the frozen patient-level
#      Full-8 CLR input table (M3_1_patient_full8_CLR.tsv), using patient-equal
#      cancer/status centroids and Euclidean distance in CLR space
#      (= Aitchison distance).
#
# Output directory:
#   ./SE_metastasis/Figures/Figure 2/Figure 2B/

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

# ------------------------------------------------------------
# 0. Locate project
# ------------------------------------------------------------
REL_FALLBACK_INPUT <- file.path(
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

project_exists <- vapply(
  PROJECT_CANDIDATES,
  function(x) dir.exists(x),
  logical(1)
)

if (!any(project_exists)) {
  stop("Cannot locate a candidate SE_metastasis project directory.", call. = FALSE)
}

PROJECT_DIR <- PROJECT_CANDIDATES[which(project_exists)[1]]

OUT_DIR <- file.path(PROJECT_DIR, "Figures", "Figure 2", "Figure 2B")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

FONT_FAMILY <- "Arial"
OUT_WIDTH_MM <- 74
OUT_HEIGHT_MM <- 72

CANCER_ORDER <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET"
)

DIST_MIN <- 0
DIST_MID <- 4
DIST_MAX <- 8

# ------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------
pick_col <- function(nms, candidates) {
  hit <- candidates[candidates %in% nms]
  if (length(hit)) hit[[1]] else NA_character_
}

normalize_status <- function(x) {
  y <- toupper(trimws(as.character(x)))
  y[y %in% c("PT", "PRIMARY", "PRIMARY_TUMOR", "PRIMARY TUMOR", "PRIMARYTUMOR")] <- "PT"
  y[y %in% c("HM", "LM", "LIVER_METASTASIS", "LIVER METASTASIS", "LIVER_MET", "LIVER MET")] <- "HM"
  y
}

normalize_cancer <- function(x) {
  y <- toupper(trimws(as.character(x)))

  y[y %in% c("COLORECTAL", "COLORECTAL CANCER", "COLORECTAL_CANCER")] <- "CRC"
  y[y %in% c("PANCREATIC", "PANCREATIC CANCER", "PANCREATIC_CANCER",
             "PANCREATIC DUCTAL ADENOCARCINOMA")] <- "PDAC"
  y[y %in% c("GASTRIC", "GASTRIC CANCER", "STOMACH")] <- "GC"
  y[y %in% c("LUNG ADENOCARCINOMA")] <- "LUAD"
  y[y %in% c("TRIPLE NEGATIVE BREAST CANCER", "TRIPLE-NEGATIVE BREAST CANCER")] <- "TNBC"
  y[y %in% c("PANCREATIC NEUROENDOCRINE TUMOR", "PANCREATIC NEUROENDOCRINE TUMOUR")] <- "PNET"
  y[y %in% c("SMALL INTESTINAL NEUROENDOCRINE TUMOR",
             "SMALL INTESTINAL NEUROENDOCRINE TUMOUR")] <- "SINET"
  y
}

read_candidate_matrix <- function(f, cancer_order) {
  ext <- tolower(tools::file_ext(f))
  dt <- tryCatch(
    fread(f, sep = ifelse(ext == "csv", ",", "\t"),
          na.strings = c("NA", "", "NaN"), showProgress = FALSE),
    error = function(e) NULL
  )
  if (is.null(dt) || nrow(dt) < 6L || ncol(dt) < 6L) return(NULL)

  # Case 1: first column contains row labels.
  if (!is.numeric(dt[[1]]) || any(!is.finite(suppressWarnings(as.numeric(dt[[1]]))))) {
    row_lab <- normalize_cancer(dt[[1]])
    num_dt <- dt[, -1, with = FALSE]
    keep_cols <- normalize_cancer(names(num_dt))
    if (!all(cancer_order %in% row_lab) || !all(cancer_order %in% keep_cols)) return(NULL)

    row_idx <- match(cancer_order, row_lab)
    col_idx <- match(cancer_order, keep_cols)
    mat <- as.matrix(num_dt[row_idx, ..col_idx])
    storage.mode(mat) <- "numeric"
    rownames(mat) <- cancer_order
    colnames(mat) <- cancer_order
  } else {
    # Case 2: matrix with headers and rownames already absent; reject if no labels.
    return(NULL)
  }

  if (any(!is.finite(mat))) return(NULL)
  if (!all(dim(mat) == c(length(cancer_order), length(cancer_order)))) return(NULL)

  # Allow small floating tolerance.
  if (max(abs(mat - t(mat)), na.rm = TRUE) > 1e-6) return(NULL)
  return(mat)
}

score_candidate <- function(path, status) {
  s <- 0
  p <- tolower(path)
  if (grepl("m3_host_organ_convergence", p, fixed = TRUE)) s <- s + 10
  if (grepl("distance", p)) s <- s + 6
  if (grepl("aitchison", p)) s <- s + 6
  if (grepl("inter", p) && grepl("cancer", p)) s <- s + 4
  if (grepl("matrix", p)) s <- s + 4
  if (grepl("full8", p)) s <- s + 3
  if (status == "PT" && grepl("pt", p)) s <- s + 7
  if (status == "HM" && (grepl("hm", p) || grepl("lm", p))) s <- s + 7
  if (grepl("core6", p)) s <- s - 10
  if (grepl("balanced|robust|resam|supp|audit|study", p)) s <- s - 5
  s
}

find_frozen_matrix <- function(project_dir, status, cancer_order) {
  base_dir <- file.path(project_dir, "results", "01_panCancer_LM", "M3_host_organ_convergence")
  if (!dir.exists(base_dir)) return(NULL)

  files <- list.files(
    base_dir,
    pattern = "\\.(tsv|csv)$",
    recursive = TRUE,
    full.names = TRUE
  )
  if (!length(files)) return(NULL)

  sc <- vapply(files, score_candidate, numeric(1), status = status)
  ord <- order(sc, decreasing = TRUE)

  for (f in files[ord]) {
    mat <- read_candidate_matrix(f, cancer_order)
    if (!is.null(mat)) {
      message("Using frozen ", status, " matrix: ", f)
      return(list(matrix = mat, source = f))
    }
  }
  NULL
}

compute_from_fallback_clr <- function(project_dir, rel_input, cancer_order) {
  input_file <- file.path(project_dir, rel_input)
  if (!file.exists(input_file)) {
    stop(
      paste0(
        "Could not find frozen PT/HM distance matrices, and fallback CLR input is also missing:\n  ",
        input_file
      ),
      call. = FALSE
    )
  }

  dt <- fread(input_file, sep = "\t", na.strings = c("NA", "", "NaN"),
              showProgress = FALSE)

  nms <- names(dt)

  cancer_col <- pick_col(nms, c("CancerType", "Cancer", "cancer_type", "Origin"))
  status_col <- pick_col(nms, c("Status", "DiseaseStatus", "Group", "State"))
  patient_col <- pick_col(nms, c("PatientID", "Patient", "patient_id", "patient"))

  if (any(is.na(c(cancer_col, status_col)))) {
    stop(
      paste0(
        "Fallback CLR table was found, but CancerType/Status columns were not detected.\n",
        "File: ", input_file, "\n",
        "Columns: ", paste(nms, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  # Prefer clean SE1-SE9 columns. Otherwise use any numeric columns with SE pattern.
  se_cols <- grep("^SE[1-9]$", nms, value = TRUE)
  if (length(se_cols) != 9L) {
    se_cols <- grep("SE[1-9]", nms, value = TRUE)
    # keep numeric-like columns only
    se_cols <- se_cols[vapply(dt[, ..se_cols], function(x) is.numeric(x) || all(is.finite(suppressWarnings(as.numeric(x))) | is.na(x)), logical(1))]
    # keep the first occurrence for each SE1..SE9
    picked <- character()
    for (k in paste0("SE", 1:9)) {
      hits <- se_cols[grepl(k, se_cols)]
      if (length(hits)) picked <- c(picked, hits[1])
    }
    se_cols <- picked
  }

  if (length(se_cols) != 9L) {
    stop(
      paste0(
        "Could not identify nine SE CLR columns in fallback input:\n  ",
        input_file, "\nDetected columns:\n  ",
        paste(nms, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  clr_dt <- data.table(
    CancerType = normalize_cancer(dt[[cancer_col]]),
    Status = normalize_status(dt[[status_col]])
  )
  if (!is.na(patient_col)) clr_dt[, PatientID := as.character(dt[[patient_col]])]

  for (j in seq_along(se_cols)) {
    clr_dt[[paste0("SE", j)]] <- suppressWarnings(as.numeric(dt[[se_cols[j]]]))
  }

  clr_dt <- clr_dt[
    CancerType %in% cancer_order &
      Status %in% c("PT", "HM")
  ]

  # One row per patient is expected in the frozen input. We aggregate anyway
  # to be safe and keep patient-equal weighting at the row level.
  centroid_dt <- clr_dt[
    ,
    lapply(.SD, mean, na.rm = TRUE),
    by = .(CancerType, Status),
    .SDcols = paste0("SE", 1:9)
  ]

  if (nrow(centroid_dt) != 16L) {
    stop(
      sprintf(
        "Expected 16 CancerType × Status centroids from fallback CLR table, but found %d.",
        nrow(centroid_dt)
      ),
      call. = FALSE
    )
  }

  build_mat <- function(st) {
    sub <- centroid_dt[Status == st]
    setorder(sub, match(CancerType, cancer_order))
    mat <- as.matrix(sub[, paste0("SE", 1:9), with = FALSE])
    rownames(mat) <- sub$CancerType
    out <- as.matrix(dist(mat, method = "euclidean"))
    out
  }

  list(
    PT = list(matrix = build_mat("PT"), source = input_file),
    HM = list(matrix = build_mat("HM"), source = input_file)
  )
}

# ------------------------------------------------------------
# 2. Get PT/HM matrices
# ------------------------------------------------------------
# Use the exact frozen M3.2 matrices. Do not use filename scoring here,
# because "M3_2_HM_minus_PT_distance_matrix.tsv" also contains "PT" in
# its filename and can otherwise be selected incorrectly.

M3_2_DIR <- file.path(
  PROJECT_DIR,
  "results",
  "01_panCancer_LM",
  "M3_host_organ_convergence",
  "M3_2_cross_cancer_structure"
)

PT_MATRIX_FILE <- file.path(
  M3_2_DIR,
  "M3_2_PT_cross_cancer_Aitchison_matrix.tsv"
)

HM_MATRIX_FILE <- file.path(
  M3_2_DIR,
  "M3_2_HM_cross_cancer_Aitchison_matrix.tsv"
)

pt_obj <- NULL
hm_obj <- NULL

if (file.exists(PT_MATRIX_FILE)) {
  pt_mat0 <- read_candidate_matrix(PT_MATRIX_FILE, CANCER_ORDER)
  if (!is.null(pt_mat0)) {
    pt_obj <- list(matrix = pt_mat0, source = PT_MATRIX_FILE)
    message("Using frozen PT matrix: ", PT_MATRIX_FILE)
  }
}

if (file.exists(HM_MATRIX_FILE)) {
  hm_mat0 <- read_candidate_matrix(HM_MATRIX_FILE, CANCER_ORDER)
  if (!is.null(hm_mat0)) {
    hm_obj <- list(matrix = hm_mat0, source = HM_MATRIX_FILE)
    message("Using frozen HM matrix: ", HM_MATRIX_FILE)
  }
}

# Only fall back if an exact frozen matrix is genuinely unavailable/unreadable.
if (is.null(pt_obj) || is.null(hm_obj)) {
  message(
    "One or both exact M3.2 distance matrices were unavailable/unreadable. ",
    "Falling back to frozen Full-8 patient CLR input."
  )

  fb <- compute_from_fallback_clr(
    PROJECT_DIR,
    REL_FALLBACK_INPUT,
    CANCER_ORDER
  )

  if (is.null(pt_obj)) pt_obj <- fb$PT
  if (is.null(hm_obj)) hm_obj <- fb$HM
}

pt_mat <- pt_obj$matrix
hm_mat <- hm_obj$matrix

# Hard QA
for (nm in c("PT", "HM")) {
  mat <- if (nm == "PT") pt_mat else hm_mat

  if (!all(rownames(mat) == CANCER_ORDER) ||
      !all(colnames(mat) == CANCER_ORDER)) {
    stop(
      nm,
      " matrix row/column order is inconsistent with the Full-8 order.",
      call. = FALSE
    )
  }

  if (max(abs(mat - t(mat)), na.rm = TRUE) > 1e-6) {
    stop(nm, " matrix is not symmetric.", call. = FALSE)
  }

  if (max(abs(diag(mat)), na.rm = TRUE) > 1e-6) {
    stop(nm, " matrix diagonal is not zero.", call. = FALSE)
  }
}

# Save exact matrices used.
fwrite(
  data.table(CancerType = rownames(pt_mat), as.data.table(pt_mat)),
  file.path(OUT_DIR, "Fig2B_PT_distance_matrix_used_v3.tsv"),
  sep = "\t"
)

fwrite(
  data.table(CancerType = rownames(hm_mat), as.data.table(hm_mat)),
  file.path(OUT_DIR, "Fig2B_HM_distance_matrix_used_v3.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------
# 3. Build split-triangle plotting data
# ------------------------------------------------------------
idx_dt <- CJ(
  Row = seq_along(CANCER_ORDER),
  Col = seq_along(CANCER_ORDER),
  unique = TRUE
)

plot_dt <- copy(idx_dt)

plot_dt[, RowLabel := CANCER_ORDER[Row]]
plot_dt[, ColLabel := CANCER_ORDER[Col]]

# Vectorized assignment.
# Row > Col = visually lower triangle = PT
# Row < Col = visually upper triangle = HM
plot_dt[
  ,
  Layer := fifelse(
    Row > Col,
    "PT",
    fifelse(Row < Col, "HM", "diag")
  )
]

plot_dt[, Distance := NA_real_]

lower_idx <- which(plot_dt$Row > plot_dt$Col)
upper_idx <- which(plot_dt$Row < plot_dt$Col)

plot_dt$Distance[lower_idx] <- pt_mat[
  cbind(
    plot_dt$Row[lower_idx],
    plot_dt$Col[lower_idx]
  )
]

plot_dt$Distance[upper_idx] <- hm_mat[
  cbind(
    plot_dt$Row[upper_idx],
    plot_dt$Col[upper_idx]
  )
]

plot_dt[
  ,
  RowLabel := factor(RowLabel, levels = rev(CANCER_ORDER))
]

plot_dt[
  ,
  ColLabel := factor(ColLabel, levels = CANCER_ORDER)
]

diag_dt <- plot_dt[Layer == "diag"]
fill_dt <- plot_dt[Layer %in% c("PT", "HM")]

# Audit table for the exact values displayed in the matrix.
fwrite(
  plot_dt[
    ,
    .(
      Row,
      Col,
      RowLabel = as.character(RowLabel),
      ColLabel = as.character(ColLabel),
      Layer,
      Distance
    )
  ],
  file.path(
    OUT_DIR,
    "Fig2B_splitTriangle_plotdata_v3.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------
# 4. Plot
# ------------------------------------------------------------
p <- ggplot() +

  # Base cells
  geom_tile(
    data = plot_dt,
    aes(x = ColLabel, y = RowLabel),
    fill = "#F5F5F5",
    color = "white",
    linewidth = 0.55,
    width = 0.98,
    height = 0.98
  ) +

  # Colored triangles
  geom_tile(
    data = fill_dt,
    aes(x = ColLabel, y = RowLabel, fill = Distance),
    color = "white",
    linewidth = 0.55,
    width = 0.98,
    height = 0.98
  ) +

  # Diagonal cells
  geom_tile(
    data = diag_dt,
    aes(x = ColLabel, y = RowLabel),
    fill = "#FFFFFF",
    color = "white",
    linewidth = 0.55,
    width = 0.98,
    height = 0.98
  ) +

  # Diagonal cancer labels
  geom_text(
    data = diag_dt,
    aes(x = ColLabel, y = RowLabel, label = RowLabel),
    family = FONT_FAMILY,
    size = 6.1 / 2.845,
    fontface = "bold",
    color = "#4A4A4A"
  ) +

  scale_fill_gradient2(
    low = "#F7FBFF",
    mid = "#FEE8C8",
    high = "#B30000",
    midpoint = DIST_MID,
    limits = c(DIST_MIN, DIST_MAX),
    oob = squish,
    name = "Aitchison distance"
  ) +

  labs(
    title = "Cross-cancer SE compositional separation",
    subtitle = "Lower triangle = PT; upper triangle = HM",
    x = NULL,
    y = NULL,
    tag = "B"
  ) +

  coord_fixed(clip = "off") +

  theme_minimal(base_family = FONT_FAMILY, base_size = 6.5) +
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
      margin = margin(b = 3.2)
    ),

    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = 5.8,
      angle = 45,
      hjust = 1,
      vjust = 1,
      color = "#222222"
    ),
    axis.text.y = element_text(
      family = FONT_FAMILY,
      size = 5.8,
      color = "#222222"
    ),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),

    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(
      family = FONT_FAMILY,
      size = 6.0
    ),
    legend.text = element_text(
      family = FONT_FAMILY,
      size = 5.8
    ),
    legend.key.width = unit(12, "mm"),
    legend.key.height = unit(2.6, "mm"),
    legend.margin = margin(t = 2, b = 0),

    plot.margin = margin(t = 4, r = 2, b = 0.5, l = 2)
  ) +
  guides(
    fill = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(36, "mm"),
      barheight = unit(2.8, "mm"),
      ticks = TRUE,
      frame.colour = "#BFBFBF"
    )
  )

# ------------------------------------------------------------
# 5. Export
# ------------------------------------------------------------
PDF_FILE <- file.path(OUT_DIR, "Fig2B_splitTriangle_interCancer_distance_heatmap_v3.pdf")
PNG_FILE <- file.path(OUT_DIR, "Fig2B_splitTriangle_interCancer_distance_heatmap_v3.png")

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

message("\nFigure 2B v3 completed.")
message("Project: ", normalizePath(PROJECT_DIR, winslash = "/", mustWork = FALSE))
message("PT source: ", pt_obj$source)
message("HM source: ", hm_obj$source)
message("PDF: ", PDF_FILE)
message("PNG: ", PNG_FILE)
