# ==============================================================================
# M7_3A_PDAC_tumour_mask_reliability_diagnostic_v2.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.3A tumour-bed annotation reliability
#
# PURPOSE
#   Diagnose WHY the v1 computational tumour-bed mask may be unreliable before
#   any batch deployment or SE5/SE7 spatial analysis.
#
#   This script does NOT replace/freeze the tumour-bed definition.
#   It creates a transparent visual and marker-subset audit for the same matched
#   four-site Pt-4 pilot:
#       Pt-4A Primary
#       Pt-4B LiM
#       Pt-4C LuM
#       Pt-4D PerM
#
# DIAGNOSTIC QUESTIONS
#   1) Does the existing v1 tumour mask visually correspond to H&E morphology?
#   2) Is the existing mask mainly tracking general epithelial tumour identity,
#      or is it sensitive to basal/classical malignant-state expression?
#   3) Would a more state-neutral epithelial-identity marker set produce a
#      materially different tumour mask?
#
# OUTPUTS
#   Existing M7_3A result directory is retained:
#     ./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025/
#       M7_3A_tumour_boundary_pilot/
#
#   New diagnostic outputs:
#     diagnostic/
#       M7_3A_<sample>_current_mask_overlay.png
#       M7_3A_<sample>_identity_mask_overlay.png
#       M7_3A_<sample>_marker_score_panels.png
#       M7_3A_current_and_identity_mask_overlays.pdf
#
#     M7_3A_marker_subset_mask_agreement.tsv
#     M7_3A_marker_subset_score_summary.tsv
#     M7_3A_mask_reliability_report.txt
#
# VERSION: v2.0
# DATE: 2026-09-09
#
# VERSIONING RULE
#   Only the R SCRIPT filename carries _v2.
#   Result directory and biological-analysis filenames do NOT receive _v2.
#
# IMPORTANT
#   - The v1 mask is read exactly from M7_3A_pilot_spot_annotations.tsv.gz.
#   - No SE abundance is used anywhere.
#   - "IdentityMask" is only a diagnostic alternative; it is NOT automatically
#     accepted as the final tumour-bed annotation.
# ==============================================================================

VERSION <- "M7_3A_PDAC_tumour_mask_reliability_diagnostic_v2.0"
cat("Running", VERSION, "\n")

.args <- commandArgs(trailingOnly = FALSE)
.file_arg <- grep("^--file=", .args, value = TRUE)
if (length(.file_arg) == 1L) {
  .this_file <- sub("^--file=", "", .file_arg)
  tryCatch(
    parse(file = .this_file),
    error = function(e) stop("Self-parse failed: ", conditionMessage(e))
  )
}

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. Paths / settings
# ------------------------------------------------------------------------------

PILOT_PATIENT <- "Pt-4"
PILOT_SAMPLES <- c("Pt-4A", "Pt-4B", "Pt-4C", "Pt-4D")

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"
raw_dir <- file.path(source_root, "GSE274557_RAW")

std_dir <- "./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025"
manifest_file <- file.path(std_dir, "M7_0b_sample_design_annotation.tsv")

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"
out_dir <- file.path(results_root, "M7_3A_tumour_boundary_pilot")
diagnostic_dir <- file.path(out_dir, "diagnostic")
extract_root <- file.path(out_dir, "spatial_extracted")

v1_annotation_file <- file.path(
  out_dir,
  "M7_3A_pilot_spot_annotations.tsv.gz"
)

dir.create(diagnostic_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(extract_root, recursive = TRUE, showWarnings = FALSE)

# Marker subsets.
#
# 1) Epithelial identity:
#    deliberately focuses on broad epithelial/PDAC tumour identity and avoids
#    basal-vs-classical state markers as far as practical.
IDENTITY_MARKERS <- c(
  "EPCAM", "KRT7", "KRT19", "MUC1", "MSLN", "CEACAM6"
)

# 2) Basal-state markers reported/anchored by Pei et al. Nature 2025.
BASAL_MARKERS <- c(
  "S100A2", "FSCN1", "FAM83A", "KRT6A", "C16orf74", "KRT17", "KRT16"
)

# 3) Classical-state markers.
CLASSICAL_MARKERS <- c(
  "GATA6", "TFF1", "TFF2", "CLDN18"
)

FULL_MARKERS <- unique(c(
  BASAL_MARKERS,
  CLASSICAL_MARKERS,
  IDENTITY_MARKERS
))

# Diagnostic alternative mask parameters.
# These mirror v1's geometry rules so that differences mainly reflect marker
# definition rather than different spatial post-processing.
IDENTITY_MIN_DETECTED_MARKERS <- 2L
MIN_TUMOUR_COMPONENT_SPOTS <- 12L
FILL_IF_TUMOUR_NEIGHBOURS_GE <- 4L
N_HOLE_FILL_ITER <- 2L

# ------------------------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------------------------

required_pkgs <- c(
  "data.table",
  "Matrix",
  "Seurat",
  "ggplot2",
  "jsonlite",
  "png"
)

missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkgs) > 0L) {
  stop("Missing required package(s): ", paste(missing_pkgs, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------------------------

safe_write_tsv <- function(x, path) {
  dt <- copy(as.data.table(x))
  chr_cols <- names(dt)[vapply(dt, is.character, logical(1))]
  for (cc in chr_cols) {
    set(
      dt,
      j = cc,
      value = gsub("[\t\r\n]+", " ", dt[[cc]], perl = TRUE)
    )
  }
  fwrite(dt, path, sep = "\t", quote = FALSE, na = "NA")
}

norm_key <- function(x) {
  toupper(gsub("[^A-Z0-9]", "", as.character(x)))
}

locate_sample_file <- function(candidates, gsm, sample_label, suffix) {
  target <- paste0(gsm, "_", sample_label, suffix)

  hit <- candidates[basename(candidates) == target]
  if (length(hit) == 1L) return(hit)

  hit <- candidates[
    norm_key(basename(candidates)) == norm_key(target)
  ]

  if (length(hit) != 1L) {
    stop(
      "Could not uniquely locate ",
      target,
      "; found ",
      length(hit),
      " candidate(s)."
    )
  }

  hit
}

build_visium_neighbors <- function(array_row, array_col) {
  n <- length(array_row)

  keys <- paste(array_row, array_col, sep = "_")
  lookup <- seq_len(n)
  names(lookup) <- keys

  offsets <- rbind(
    c( 0, -2),
    c( 0,  2),
    c(-1, -1),
    c(-1,  1),
    c( 1, -1),
    c( 1,  1)
  )

  lapply(
    seq_len(n),
    function(i) {
      kk <- paste(
        array_row[i] + offsets[, 1],
        array_col[i] + offsets[, 2],
        sep = "_"
      )
      z <- unname(lookup[kk])
      as.integer(z[!is.na(z)])
    }
  )
}

neighbor_mean <- function(x, neighbours) {
  vapply(
    seq_along(x),
    function(i) {
      mean(
        c(x[i], x[neighbours[[i]]]),
        na.rm = TRUE
      )
    },
    numeric(1)
  )
}

count_true_neighbours <- function(mask, neighbours) {
  vapply(
    neighbours,
    function(nb) {
      if (length(nb) == 0L) return(0L)
      sum(mask[nb], na.rm = TRUE)
    },
    integer(1)
  )
}

connected_component_ids <- function(mask, neighbours) {
  n <- length(mask)

  cid <- rep(NA_integer_, n)
  visited <- rep(FALSE, n)
  component_counter <- 0L

  for (start in which(mask)) {
    if (visited[start]) next

    component_counter <- component_counter + 1L

    queue <- integer(n)
    head_idx <- 1L
    tail_idx <- 1L
    queue[1] <- start

    visited[start] <- TRUE
    cid[start] <- component_counter

    while (head_idx <= tail_idx) {
      v <- queue[head_idx]
      head_idx <- head_idx + 1L

      nb <- neighbours[[v]]
      nb <- nb[mask[nb] & !visited[nb]]

      if (length(nb) > 0L) {
        for (u in nb) {
          visited[u] <- TRUE
          cid[u] <- component_counter

          tail_idx <- tail_idx + 1L
          queue[tail_idx] <- u
        }
      }
    }
  }

  cid
}

remove_small_components <- function(mask, neighbours, min_spots) {
  cid <- connected_component_ids(mask, neighbours)

  tab <- table(cid, useNA = "no")

  keep_ids <- as.integer(
    names(
      tab[
        tab >= min_spots
      ]
    )
  )

  if (length(keep_ids) == 0L) {
    return(rep(FALSE, length(mask)))
  }

  mask & !is.na(cid) & cid %in% keep_ids
}

z_average_marker_score <- function(norm_data, genes) {
  present <- intersect(genes, rownames(norm_data))

  if (length(present) < 2L) {
    stop(
      "Too few markers present for score: ",
      paste(genes, collapse = ", ")
    )
  }

  x <- as.matrix(
    norm_data[
      present,
      ,
      drop = FALSE
    ]
  )

  z <- t(
    apply(
      x,
      1,
      function(v) {
        s <- stats::sd(v)

        if (!is.finite(s) || s == 0) {
          return(rep(0, length(v)))
        }

        zz <- (v - mean(v)) / s

        pmax(
          -3,
          pmin(
            3,
            zz
          )
        )
      }
    )
  )

  score <- colMeans(z, na.rm = TRUE)

  list(
    score = score,
    genes_present = present
  )
}

make_identity_candidate_mask <- function(
  identity_score_smooth,
  n_detected_identity,
  neighbours
) {
  set.seed(20260909)

  km <- stats::kmeans(
    identity_score_smooth,
    centers = 2,
    nstart = 50,
    iter.max = 100
  )

  centres <- as.numeric(km$centers)
  high_cluster <- which.max(centres)
  low_cluster <- which.min(centres)
  midpoint <- mean(c(centres[low_cluster], centres[high_cluster]))

  seed <- (
    km$cluster == high_cluster
  ) & (
    n_detected_identity >= IDENTITY_MIN_DETECTED_MARKERS
  )

  tumour <- remove_small_components(
    seed,
    neighbours,
    MIN_TUMOUR_COMPONENT_SPOTS
  )

  for (iter in seq_len(N_HOLE_FILL_ITER)) {
    n_tumour_nb <- count_true_neighbours(tumour, neighbours)

    add <- (
      !tumour
    ) & (
      n_tumour_nb >= FILL_IF_TUMOUR_NEIGHBOURS_GE
    ) & (
      identity_score_smooth >= midpoint
    )

    if (!any(add)) break

    tumour[add] <- TRUE
  }

  tumour <- remove_small_components(
    tumour,
    neighbours,
    MIN_TUMOUR_COMPONENT_SPOTS
  )

  list(
    mask = tumour,
    seed = seed,
    low_center = centres[low_cluster],
    high_center = centres[high_cluster],
    midpoint = midpoint
  )
}

jaccard <- function(a, b) {
  den <- sum(a | b)
  if (den == 0L) return(NA_real_)
  sum(a & b) / den
}

dice <- function(a, b) {
  den <- sum(a) + sum(b)
  if (den == 0L) return(NA_real_)
  2 * sum(a & b) / den
}

read_hires_image <- function(extracted_files) {
  image_file <- extracted_files[
    basename(extracted_files) == "tissue_hires_image.png"
  ]

  scale_file <- extracted_files[
    basename(extracted_files) == "scalefactors_json.json"
  ]

  if (length(image_file) != 1L || length(scale_file) != 1L) {
    return(NULL)
  }

  img <- png::readPNG(image_file)
  sf <- jsonlite::fromJSON(scale_file)

  list(
    image = img,
    hires_scale = as.numeric(sf$tissue_hires_scalef)
  )
}

make_binary_overlay_plot <- function(
  ann,
  hires,
  mask_col,
  title,
  subtitle
) {
  dd <- copy(ann)

  dd[
    ,
    MaskStatus := ifelse(
      get(mask_col),
      "Tumour bed",
      "Non-tumour"
    )
  ]

  dd[
    ,
    `:=`(
      PlotX = PixelCol * hires$hires_scale,
      PlotY = -PixelRow * hires$hires_scale
    )
  ]

  img <- hires$image
  img_h <- dim(img)[1]
  img_w <- dim(img)[2]

  ggplot() +
    annotation_raster(
      img,
      xmin = 0,
      xmax = img_w,
      ymin = -img_h,
      ymax = 0
    ) +
    geom_point(
      data = dd,
      aes(
        x = PlotX,
        y = PlotY,
        shape = MaskStatus
      ),
      size = 0.95,
      alpha = 0.42
    ) +
    coord_fixed(
      xlim = c(0, img_w),
      ylim = c(-img_h, 0),
      expand = FALSE
    ) +
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = NULL,
      shape = NULL
    ) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      legend.position = "right"
    )
}

make_score_panel_plot <- function(
  ann,
  sample_label,
  site
) {
  long <- rbindlist(
    list(
      ann[
        ,
        .(
          PlotX = PixelCol,
          PlotY = -PixelRow,
          ScoreType = "Full marker score",
          Score = FullScoreSmooth
        )
      ],
      ann[
        ,
        .(
          PlotX = PixelCol,
          PlotY = -PixelRow,
          ScoreType = "Epithelial identity",
          Score = IdentityScoreSmooth
        )
      ],
      ann[
        ,
        .(
          PlotX = PixelCol,
          PlotY = -PixelRow,
          ScoreType = "Basal state",
          Score = BasalScoreSmooth
        )
      ],
      ann[
        ,
        .(
          PlotX = PixelCol,
          PlotY = -PixelRow,
          ScoreType = "Classical state",
          Score = ClassicalScoreSmooth
        )
      ]
    )
  )

  long[
    ,
    ScoreType := factor(
      ScoreType,
      levels = c(
        "Full marker score",
        "Epithelial identity",
        "Basal state",
        "Classical state"
      )
    )
  ]

  ggplot(
    long,
    aes(
      x = PlotX,
      y = PlotY,
      color = Score
    )
  ) +
    geom_point(
      size = 0.9
    ) +
    coord_equal() +
    facet_wrap(
      ~ScoreType,
      ncol = 2
    ) +
    labs(
      title = paste0(
        sample_label,
        " | ",
        site,
        " | marker-subset spatial scores"
      ),
      x = NULL,
      y = NULL,
      color = "z-score"
    ) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5),
      strip.text = element_text(face = "bold"),
      legend.position = "right"
    )
}

# ------------------------------------------------------------------------------
# 3. Input audit
# ------------------------------------------------------------------------------

if (!file.exists(manifest_file)) {
  stop("Manifest not found: ", manifest_file)
}

if (!file.exists(v1_annotation_file)) {
  stop(
    "v1 pilot annotation not found: ",
    v1_annotation_file,
    "\nRun M7_3A v1 first."
  )
}

manifest <- fread(
  manifest_file,
  na.strings = c("NA", "")
)

pm <- manifest[
  SampleLabel %in% PILOT_SAMPLES
]

if (nrow(pm) != 4L) {
  stop("Expected 4 Pt-4 pilot samples in manifest.")
}

pm[
  ,
  SampleOrder := match(
    SampleLabel,
    PILOT_SAMPLES
  )
]

setorder(pm, SampleOrder)

v1_ann <- fread(v1_annotation_file)

required_v1_cols <- c(
  "Barcode",
  "SampleLabel",
  "PatientID",
  "Site",
  "ArrayRow",
  "ArrayCol",
  "PixelRow",
  "PixelCol",
  "TumourBed",
  "TumourMarkerScoreSmooth"
)

missing_v1 <- setdiff(
  required_v1_cols,
  names(v1_ann)
)

if (length(missing_v1) > 0L) {
  stop(
    "v1 annotation missing required column(s): ",
    paste(missing_v1, collapse = ", ")
  )
}

h5_candidates <- list.files(
  raw_dir,
  pattern = "_filtered_feature_bc_matrix\\.h5$",
  full.names = TRUE,
  recursive = FALSE
)

spatial_candidates <- list.files(
  raw_dir,
  pattern = "_spatial\\.tar\\.gz$",
  full.names = TRUE,
  recursive = FALSE
)

# ------------------------------------------------------------------------------
# 4. Diagnostic run
# ------------------------------------------------------------------------------

agreement_list <- list()
score_summary_list <- list()
all_current_overlay <- list()
all_identity_overlay <- list()

for (i in seq_len(nrow(pm))) {

  info <- pm[i]

  sample_label <- as.character(info$SampleLabel)
  gsm <- as.character(info$GSM)
  site <- as.character(info$Site)

  cat(
    "\n[",
    i,
    "/4] ",
    sample_label,
    " | ",
    site,
    "\n",
    sep = ""
  )

  ann <- copy(
    v1_ann[
      SampleLabel == sample_label
    ]
  )

  if (nrow(ann) == 0L) {
    stop("No v1 annotations found for ", sample_label)
  }

  h5_file <- locate_sample_file(
    h5_candidates,
    gsm,
    sample_label,
    "_filtered_feature_bc_matrix.h5"
  )

  spatial_archive <- locate_sample_file(
    spatial_candidates,
    gsm,
    sample_label,
    "_spatial.tar.gz"
  )

  sample_extract_dir <- file.path(
    extract_root,
    sample_label
  )

  dir.create(
    sample_extract_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  if (length(
    list.files(
      sample_extract_dir,
      recursive = TRUE
    )
  ) == 0L) {
    utils::untar(
      spatial_archive,
      exdir = sample_extract_dir
    )
  }

  extracted_files <- list.files(
    sample_extract_dir,
    recursive = TRUE,
    full.names = TRUE,
    include.dirs = FALSE
  )

  hires <- read_hires_image(extracted_files)

  if (is.null(hires)) {
    stop("H&E hires image unavailable for ", sample_label)
  }

  counts <- Seurat::Read10X_h5(
    filename = h5_file,
    use.names = TRUE,
    unique.features = TRUE
  )

  if (is.list(counts) && !inherits(counts, "Matrix")) {
    if ("Gene Expression" %in% names(counts)) {
      counts <- counts[["Gene Expression"]]
    } else if (length(counts) == 1L) {
      counts <- counts[[1]]
    } else {
      stop("Multiple assays returned for ", sample_label)
    }
  }

  if (!inherits(counts, "Matrix")) {
    counts <- Matrix::Matrix(counts, sparse = TRUE)
  }

  common_barcodes <- intersect(
    ann$Barcode,
    colnames(counts)
  )

  if (length(common_barcodes) != nrow(ann)) {
    stop(
      "v1 annotation / H5 barcode mismatch for ",
      sample_label,
      ": ",
      length(common_barcodes),
      "/",
      nrow(ann)
    )
  }

  counts <- counts[
    ,
    ann$Barcode,
    drop = FALSE
  ]

  if (!identical(
    colnames(counts),
    ann$Barcode
  )) {
    stop("Barcode order mismatch for ", sample_label)
  }

  norm_data <- Seurat::NormalizeData(
    object = counts,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )

  full <- z_average_marker_score(
    norm_data,
    FULL_MARKERS
  )

  identity <- z_average_marker_score(
    norm_data,
    IDENTITY_MARKERS
  )

  basal <- z_average_marker_score(
    norm_data,
    BASAL_MARKERS
  )

  classical <- z_average_marker_score(
    norm_data,
    CLASSICAL_MARKERS
  )

  neighbours <- build_visium_neighbors(
    ann$ArrayRow,
    ann$ArrayCol
  )

  ann[
    ,
    FullScoreRaw := as.numeric(
      full$score[
        Barcode
      ]
    )
  ]

  ann[
    ,
    IdentityScoreRaw := as.numeric(
      identity$score[
        Barcode
      ]
    )
  ]

  ann[
    ,
    BasalScoreRaw := as.numeric(
      basal$score[
        Barcode
      ]
    )
  ]

  ann[
    ,
    ClassicalScoreRaw := as.numeric(
      classical$score[
        Barcode
      ]
    )
  ]

  ann[
    ,
    `:=`(
      FullScoreSmooth = neighbor_mean(
        FullScoreRaw,
        neighbours
      ),
      IdentityScoreSmooth = neighbor_mean(
        IdentityScoreRaw,
        neighbours
      ),
      BasalScoreSmooth = neighbor_mean(
        BasalScoreRaw,
        neighbours
      ),
      ClassicalScoreSmooth = neighbor_mean(
        ClassicalScoreRaw,
        neighbours
      )
    )
  ]

  n_detected_identity <- Matrix::colSums(
    counts[
      identity$genes_present,
      ,
      drop = FALSE
    ] > 0
  )

  identity_mask_result <- make_identity_candidate_mask(
    identity_score_smooth = ann$IdentityScoreSmooth,
    n_detected_identity = as.integer(
      n_detected_identity[
        ann$Barcode
      ]
    ),
    neighbours = neighbours
  )

  ann[
    ,
    IdentityMask := as.logical(
      identity_mask_result$mask
    )
  ]

  ann[
    ,
    CurrentMask := as.logical(
      TumourBed
    )
  ]

  current_components <- uniqueN(
    na.omit(
      connected_component_ids(
        ann$CurrentMask,
        neighbours
      )
    )
  )

  identity_components <- uniqueN(
    na.omit(
      connected_component_ids(
        ann$IdentityMask,
        neighbours
      )
    )
  )

  agreement_list[[sample_label]] <- data.table(
    GSM = gsm,
    SampleLabel = sample_label,
    PatientID = PILOT_PATIENT,
    Site = site,
    nSpots = nrow(ann),

    CurrentTumourFraction = mean(
      ann$CurrentMask
    ),

    IdentityTumourFraction = mean(
      ann$IdentityMask
    ),

    CurrentComponents = current_components,
    IdentityComponents = identity_components,

    Jaccard_Current_vs_Identity = jaccard(
      ann$CurrentMask,
      ann$IdentityMask
    ),

    Dice_Current_vs_Identity = dice(
      ann$CurrentMask,
      ann$IdentityMask
    ),

    DiscordantSpotFraction = mean(
      ann$CurrentMask != ann$IdentityMask
    ),

    Cor_Full_vs_Identity = suppressWarnings(
      cor(
        ann$FullScoreSmooth,
        ann$IdentityScoreSmooth,
        method = "spearman",
        use = "complete.obs"
      )
    ),

    Cor_Identity_vs_Basal = suppressWarnings(
      cor(
        ann$IdentityScoreSmooth,
        ann$BasalScoreSmooth,
        method = "spearman",
        use = "complete.obs"
      )
    ),

    Cor_Identity_vs_Classical = suppressWarnings(
      cor(
        ann$IdentityScoreSmooth,
        ann$ClassicalScoreSmooth,
        method = "spearman",
        use = "complete.obs"
      )
    ),

    Cor_Basal_vs_Classical = suppressWarnings(
      cor(
        ann$BasalScoreSmooth,
        ann$ClassicalScoreSmooth,
        method = "spearman",
        use = "complete.obs"
      )
    ),

    IdentityKmeansLowCenter = identity_mask_result$low_center,
    IdentityKmeansHighCenter = identity_mask_result$high_center,
    IdentityKmeansMidpoint = identity_mask_result$midpoint
  )

  # Score summaries stratified by current v1 mask.
  score_summary_list[[sample_label]] <- rbindlist(
    lapply(
      c(
        "FullScoreSmooth",
        "IdentityScoreSmooth",
        "BasalScoreSmooth",
        "ClassicalScoreSmooth"
      ),
      function(score_col) {
        ann[
          ,
          .(
            N = .N,
            Median = median(
              get(score_col),
              na.rm = TRUE
            ),
            Mean = mean(
              get(score_col),
              na.rm = TRUE
            )
          ),
          by = .(
            SampleLabel,
            Site,
            CurrentMask
          )
        ][
          ,
          ScoreType := score_col
        ]
      }
    ),
    fill = TRUE
  )

  # Plot 1: exact current v1 mask on H&E.
  p_current <- make_binary_overlay_plot(
    ann = ann,
    hires = hires,
    mask_col = "CurrentMask",
    title = paste0(
      sample_label,
      " | ",
      site,
      " | current v1 tumour mask"
    ),
    subtitle = paste0(
      "Tumour fraction = ",
      round(
        100 * mean(
          ann$CurrentMask
        ),
        1
      ),
      "% | inspect against H&E morphology"
    )
  )

  ggsave(
    filename = file.path(
      diagnostic_dir,
      paste0(
        "M7_3A_",
        sample_label,
        "_current_mask_overlay.png"
      )
    ),
    plot = p_current,
    width = 9,
    height = 7,
    dpi = 240,
    bg = "white"
  )

  # Plot 2: state-neutral epithelial identity candidate on H&E.
  p_identity <- make_binary_overlay_plot(
    ann = ann,
    hires = hires,
    mask_col = "IdentityMask",
    title = paste0(
      sample_label,
      " | ",
      site,
      " | epithelial-identity candidate mask"
    ),
    subtitle = paste0(
      "Diagnostic alternative only | tumour fraction = ",
      round(
        100 * mean(
          ann$IdentityMask
        ),
        1
      ),
      "%"
    )
  )

  ggsave(
    filename = file.path(
      diagnostic_dir,
      paste0(
        "M7_3A_",
        sample_label,
        "_identity_mask_overlay.png"
      )
    ),
    plot = p_identity,
    width = 9,
    height = 7,
    dpi = 240,
    bg = "white"
  )

  # Plot 3: continuous scores without binary threshold.
  p_scores <- make_score_panel_plot(
    ann,
    sample_label,
    site
  )

  ggsave(
    filename = file.path(
      diagnostic_dir,
      paste0(
        "M7_3A_",
        sample_label,
        "_marker_score_panels.png"
      )
    ),
    plot = p_scores,
    width = 10,
    height = 9,
    dpi = 220,
    bg = "white"
  )

  all_current_overlay[[sample_label]] <- p_current
  all_identity_overlay[[sample_label]] <- p_identity

  cat(
    "  current tumour fraction=",
    round(
      mean(
        ann$CurrentMask
      ),
      3
    ),
    " | identity candidate=",
    round(
      mean(
        ann$IdentityMask
      ),
      3
    ),
    " | Jaccard=",
    round(
      jaccard(
        ann$CurrentMask,
        ann$IdentityMask
      ),
      3
    ),
    "\n",
    sep = ""
  )

  rm(counts, norm_data)
  gc(verbose = FALSE)
}

# ------------------------------------------------------------------------------
# 5. Save tables / combined PDF
# ------------------------------------------------------------------------------

agreement <- rbindlist(
  agreement_list,
  fill = TRUE,
  use.names = TRUE
)

score_summary <- rbindlist(
  score_summary_list,
  fill = TRUE,
  use.names = TRUE
)

agreement[
  ,
  SampleOrder := match(
    SampleLabel,
    PILOT_SAMPLES
  )
]

setorder(
  agreement,
  SampleOrder
)

agreement[
  ,
  SampleOrder := NULL
]

safe_write_tsv(
  agreement,
  file.path(
    out_dir,
    "M7_3A_marker_subset_mask_agreement.tsv"
  )
)

safe_write_tsv(
  score_summary,
  file.path(
    out_dir,
    "M7_3A_marker_subset_score_summary.tsv"
  )
)

grDevices::pdf(
  file.path(
    diagnostic_dir,
    "M7_3A_current_and_identity_mask_overlays.pdf"
  ),
  width = 9,
  height = 7,
  onefile = TRUE
)

for (s in PILOT_SAMPLES) {
  print(all_current_overlay[[s]])
  print(all_identity_overlay[[s]])
}

grDevices::dev.off()

# ------------------------------------------------------------------------------
# 6. Diagnostic report
# ------------------------------------------------------------------------------

report_lines <- c(
  paste0(
    "SCRIPT VERSION: ",
    VERSION
  ),
  "",
  "M7.3A tumour-bed annotation reliability diagnostic",
  "===================================================",
  "",
  "[PURPOSE]",
  "The v1 spatial layer algorithm is retained. This analysis only audits the",
  "reliability of the upstream tumour-bed mask before batch deployment.",
  "",
  "[WHAT IS COMPARED]",
  "CurrentMask:",
  "  exact tumour-bed assignment from M7_3A v1.",
  "",
  "IdentityMask:",
  "  a DIAGNOSTIC alternative using only broad epithelial/PDAC identity markers:",
  paste0(
    "  ",
    paste(
      IDENTITY_MARKERS,
      collapse = ", "
    )
  ),
  "",
  "Basal and Classical scores are shown as continuous spatial maps only.",
  "They are NOT used to define the diagnostic IdentityMask.",
  "",
  "[WHY THIS MATTERS]",
  "If the current mask closely follows basal/classical state variation rather than",
  "general epithelial tumour identity and H&E morphology, it could create artificial",
  "internal tumour boundaries and bias later SE edge/juxta analyses.",
  "",
  "[MASK AGREEMENT / SCORE CORRELATIONS]",
  paste(
    capture.output(
      print(
        agreement
      )
    ),
    collapse = "\n"
  ),
  "",
  "[HOW TO INTERPRET THE NUMBERS]",
  "Jaccard/Dice close to 1: current and identity masks are similar.",
  "Low Jaccard/Dice: tumour-bed assignment is sensitive to marker definition.",
  "High DiscordantSpotFraction: many spots change tumour/non-tumour status.",
  "Identity-vs-basal/classical correlations describe whether state scores track",
  "the broader epithelial identity score; they do not validate a mask by themselves.",
  "",
  "[MANDATORY VISUAL REVIEW]",
  "For each of Pt-4A/B/C/D compare:",
  "1. current_mask_overlay.png against H&E;",
  "2. identity_mask_overlay.png against H&E;",
  "3. marker_score_panels.png to determine whether internal boundaries correspond",
  "   to general epithelial identity or to basal/classical state variation.",
  "",
  "[DECISION RULE]",
  "Do NOT freeze either mask based on Jaccard/Dice alone.",
  "The final tumour-bed rule must satisfy BOTH:",
  "A. H&E morphology is credible across Primary/LiM/LuM/PerM;",
  "B. tumour/non-tumour assignment is not primarily driven by basal/classical state.",
  "",
  "[NEXT]",
  "After visual review, choose one of three paths:",
  "1. current mask acceptable -> retain v1 mask and batch;",
  "2. identity mask clearly more credible -> formalize and re-pilot;",
  "3. neither credible -> abandon expression-threshold masking and move to a",
  "   pathology-guided/manual or external histology-annotation route."
)

writeLines(
  report_lines,
  file.path(
    out_dir,
    "M7_3A_mask_reliability_report.txt"
  )
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    out_dir,
    "M7_3A_mask_reliability_sessionInfo.txt"
  )
)

cat("\nCompleted:", VERSION, "\n")
cat(
  "Diagnostic directory:",
  diagnostic_dir,
  "\n"
)
