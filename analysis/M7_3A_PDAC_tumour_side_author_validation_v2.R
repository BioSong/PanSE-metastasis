# ==============================================================================
# M7_3A_PDAC_tumour_side_author_validation_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.3A tumour-side validation against Extended Data Fig. 7
#
# PURPOSE
#   Apply the UNCHANGED tumour-bed reconstruction used in the Pt-4 pilot to the
#   four samples explicitly shown in Pei et al. Nature 2025 Extended Data Fig. 7:
#
#     Pt-7A, Pt-8A, Pt-8D, Pt-13A
#
#   Only the tumour-side classes are evaluated here:
#     Non-tumour
#     Tumour_edge          = tumour layers 1-2 from adjacent non-tumour
#     Tumour_intermediate  = tumour layers 3-4
#     Tumour_core          = tumour layers >4
#
#   Juxta / Peri are deliberately NOT reconstructed in this script.
#
# SCIENTIFIC LOGIC
#   This is a validation step, not a re-optimization step.
#   Therefore the tumour-mask algorithm and marker set are kept identical to
#   M7_3A_PDAC_tumour_boundary_reconstruction_pilot_v1.R.
#
#   If the reconstructed spatial patterns agree reasonably with the published
#   Extended Data Fig. 7 maps, the tumour-side algorithm can be frozen.
#   If not, the tumour-bed definition must be revised before M7.3 proceeds.
#
# IMPORTANT
#   The published figure is used as a visual reference. This script does not
#   claim to recover the authors' original barcode-level pathology labels.
#
# VERSION: v2.0
# DATE: 2026-09-09
#
# VERSIONING RULE
#   Only the SCRIPT filename carries _v1/_v2...
#   Output folders/files do NOT carry code-revision suffixes unless the analysis
#   itself is substantively redefined.
# ==============================================================================

VERSION <- "M7_3A_PDAC_tumour_side_author_validation_v2.0"
cat("Running", VERSION, "\n")

.args_all <- commandArgs(trailingOnly = FALSE)
.file_arg <- grep("^--file=", .args_all, value = TRUE)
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

VALIDATION_SAMPLES <- c(
  "Pt-7A",
  "Pt-8A",
  "Pt-8D",
  "Pt-13A"
)

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"
raw_dir <- file.path(source_root, "GSE274557_RAW")

std_dir <- "./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025"
manifest_file <- file.path(
  std_dir,
  "M7_0b_sample_design_annotation.tsv"
)

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"

out_dir <- file.path(
  results_root,
  "M7_3A_tumour_side_author_validation"
)

extract_root <- file.path(
  out_dir,
  "spatial_extracted"
)

plot_dir <- file.path(
  out_dir,
  "plots"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  extract_root,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# EXACTLY the same marker set as M7.3A Pt-4 pilot v1.
PDAC_TUMOUR_MARKERS <- unique(
  c(
    "S100A2",
    "FSCN1",
    "FAM83A",
    "KRT6A",
    "C16orf74",
    "KRT17",
    "KRT16",
    "GATA6",
    "TFF1",
    "TFF2",
    "CLDN18",
    "MUC1",
    "KRT19",
    "KRT7",
    "MSLN",
    "CEACAM6",
    "EPCAM"
  )
)

MIN_DETECTED_MARKERS <- 2L
MIN_TUMOUR_COMPONENT_SPOTS <- 12L
FILL_IF_TUMOUR_NEIGHBOURS_GE <- 4L
N_HOLE_FILL_ITER <- 2L

TUMOUR_EDGE_MAX_LAYER <- 2L
TUMOUR_INTERMEDIATE_MAX_LAYER <- 4L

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
  !vapply(
    required_pkgs,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_pkgs) > 0L) {
  stop(
    "Missing required package(s): ",
    paste(
      missing_pkgs,
      collapse = ", "
    )
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------------------------

safe_write_tsv <- function(
  x,
  path
) {

  dt <- copy(
    as.data.table(
      x
    )
  )

  chr_cols <- names(
    dt
  )[
    vapply(
      dt,
      is.character,
      logical(1)
    )
  ]

  for (cc in chr_cols) {
    set(
      dt,
      j = cc,
      value = gsub(
        "[\t\r\n]+",
        " ",
        dt[[cc]],
        perl = TRUE
      )
    )
  }

  fwrite(
    dt,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
}

norm_key <- function(
  x
) {

  toupper(
    gsub(
      "[^A-Z0-9]",
      "",
      as.character(
        x
      )
    )
  )
}

locate_sample_file <- function(
  candidates,
  gsm,
  sample_label,
  suffix
) {

  target <- paste0(
    gsm,
    "_",
    sample_label,
    suffix
  )

  hit <- candidates[
    basename(
      candidates
    ) == target
  ]

  if (length(
    hit
  ) == 1L) {
    return(
      hit
    )
  }

  hit <- candidates[
    norm_key(
      basename(
        candidates
      )
    ) == norm_key(
      target
    )
  ]

  if (length(
    hit
  ) != 1L) {
    stop(
      "Could not uniquely locate file for ",
      sample_label,
      " with suffix ",
      suffix,
      ". Found ",
      length(
        hit
      ),
      " candidate(s)."
    )
  }

  hit
}

read_positions <- function(
  path
) {

  b <- basename(
    path
  )

  if (identical(
    b,
    "tissue_positions_list.csv"
  )) {

    x <- fread(
      path,
      header = FALSE
    )

    if (ncol(
      x
    ) < 6L) {
      stop(
        "Legacy tissue_positions_list.csv has fewer than 6 columns."
      )
    }

    x <- x[
      ,
      1:6
    ]

    setnames(
      x,
      c(
        "Barcode",
        "InTissue",
        "ArrayRow",
        "ArrayCol",
        "PixelRow",
        "PixelCol"
      )
    )

  } else if (identical(
    b,
    "tissue_positions.csv"
  )) {

    x <- fread(
      path,
      header = TRUE
    )

    req <- c(
      "barcode",
      "in_tissue",
      "array_row",
      "array_col",
      "pxl_row_in_fullres",
      "pxl_col_in_fullres"
    )

    if (!all(
      req %in% names(
        x
      )
    )) {
      stop(
        "New-format tissue_positions.csv missing required columns."
      )
    }

    x <- x[
      ,
      ..req
    ]

    setnames(
      x,
      req,
      c(
        "Barcode",
        "InTissue",
        "ArrayRow",
        "ArrayCol",
        "PixelRow",
        "PixelCol"
      )
    )

  } else {
    stop(
      "Unsupported position file: ",
      b
    )
  }

  x
}

# Exact 6-neighbour adjacency for 10x Visium hex-grid array coordinates.
build_visium_neighbors <- function(
  array_row,
  array_col
) {

  n <- length(
    array_row
  )

  keys <- paste(
    array_row,
    array_col,
    sep = "_"
  )

  lookup <- seq_len(
    n
  )

  names(
    lookup
  ) <- keys

  offsets <- rbind(
    c(
      0,
      -2
    ),
    c(
      0,
      2
    ),
    c(
      -1,
      -1
    ),
    c(
      -1,
      1
    ),
    c(
      1,
      -1
    ),
    c(
      1,
      1
    )
  )

  lapply(
    seq_len(
      n
    ),
    function(
      i
    ) {

      candidate_keys <- paste(
        array_row[i] + offsets[
          ,
          1
        ],
        array_col[i] + offsets[
          ,
          2
        ],
        sep = "_"
      )

      z <- unname(
        lookup[
          candidate_keys
        ]
      )

      as.integer(
        z[
          !is.na(
            z
          )
        ]
      )
    }
  )
}

neighbour_mean <- function(
  x,
  neighbours
) {

  vapply(
    seq_along(
      x
    ),
    function(
      i
    ) {

      mean(
        c(
          x[i],
          x[neighbours[[i]]]
        ),
        na.rm = TRUE
      )
    },
    numeric(
      1
    )
  )
}

count_true_neighbours <- function(
  mask,
  neighbours
) {

  vapply(
    neighbours,
    function(
      z
    ) {

      if (length(
        z
      ) == 0L) {
        return(
          0L
        )
      }

      sum(
        mask[
          z
        ],
        na.rm = TRUE
      )
    },
    integer(
      1
    )
  )
}

connected_component_ids <- function(
  mask,
  neighbours
) {

  n <- length(
    mask
  )

  cid <- rep(
    NA_integer_,
    n
  )

  visited <- rep(
    FALSE,
    n
  )

  k <- 0L

  for (start in which(
    mask
  )) {

    if (visited[
      start
    ]) {
      next
    }

    k <- k + 1L

    queue <- integer(
      n
    )

    head_idx <- 1L
    tail_idx <- 1L

    queue[
      1
    ] <- start

    visited[
      start
    ] <- TRUE

    cid[
      start
    ] <- k

    while (head_idx <= tail_idx) {

      v <- queue[
        head_idx
      ]

      head_idx <- head_idx + 1L

      nb <- neighbours[[v]]

      nb <- nb[
        mask[
          nb
        ] &
          !visited[
            nb
          ]
      ]

      if (length(
        nb
      ) > 0L) {

        for (u in nb) {

          visited[
            u
          ] <- TRUE

          cid[
            u
          ] <- k

          tail_idx <- tail_idx + 1L

          queue[
            tail_idx
          ] <- u
        }
      }
    }
  }

  cid
}

remove_small_components <- function(
  mask,
  neighbours,
  min_spots
) {

  cid <- connected_component_ids(
    mask,
    neighbours
  )

  tb <- table(
    cid,
    useNA = "no"
  )

  keep_ids <- as.integer(
    names(
      tb[
        tb >= min_spots
      ]
    )
  )

  if (length(
    keep_ids
  ) == 0L) {
    return(
      rep(
        FALSE,
        length(
          mask
        )
      )
    )
  }

  mask &
    !is.na(
      cid
    ) &
    cid %in% keep_ids
}

graph_distance_from_sources <- function(
  sources,
  neighbours
) {

  n <- length(
    neighbours
  )

  d <- rep(
    Inf,
    n
  )

  sources <- unique(
    sources
  )

  if (length(
    sources
  ) == 0L) {
    return(
      d
    )
  }

  queue <- integer(
    n
  )

  queue[
    seq_along(
      sources
    )
  ] <- sources

  head_idx <- 1L
  tail_idx <- length(
    sources
  )

  d[
    sources
  ] <- 0

  while (head_idx <= tail_idx) {

    v <- queue[
      head_idx
    ]

    head_idx <- head_idx + 1L

    for (u in neighbours[[v]]) {

      if (d[
        v
      ] + 1 < d[
        u
      ]) {

        d[
          u
        ] <- d[
          v
        ] + 1

        tail_idx <- tail_idx + 1L

        queue[
          tail_idx
        ] <- u
      }
    }
  }

  d
}

marker_z_score <- function(
  normdata,
  markers
) {

  present <- intersect(
    markers,
    rownames(
      normdata
    )
  )

  if (length(
    present
  ) < 8L) {
    stop(
      "Too few tumour markers present: ",
      length(
        present
      )
    )
  }

  x <- as.matrix(
    normdata[
      present,
      ,
      drop = FALSE
    ]
  )

  z <- t(
    apply(
      x,
      1,
      function(
        v
      ) {

        s <- stats::sd(
          v
        )

        if (!is.finite(
          s
        ) ||
            s == 0) {
          return(
            rep(
              0,
              length(
                v
              )
            )
          )
        }

        pmax(
          -3,
          pmin(
            3,
            (
              v - mean(
                v
              )
            ) / s
          )
        )
      }
    )
  )

  list(
    score = colMeans(
      z,
      na.rm = TRUE
    ),
    markers_present = present
  )
}

read_hires_image <- function(
  extracted_files
) {

  image_file <- extracted_files[
    basename(
      extracted_files
    ) == "tissue_hires_image.png"
  ]

  scale_file <- extracted_files[
    basename(
      extracted_files
    ) == "scalefactors_json.json"
  ]

  if (length(
    image_file
  ) != 1L ||
      length(
        scale_file
      ) != 1L) {
    return(
      NULL
    )
  }

  list(
    image = png::readPNG(
      image_file
    ),
    hires_scale = as.numeric(
      jsonlite::fromJSON(
        scale_file
      )$tissue_hires_scalef
    )
  )
}

# ------------------------------------------------------------------------------
# 3. Manifest / source files
# ------------------------------------------------------------------------------

if (!file.exists(
  manifest_file
)) {
  stop(
    "Manifest not found: ",
    manifest_file
  )
}

manifest <- fread(
  manifest_file,
  na.strings = c(
    "NA",
    ""
  )
)

vm <- manifest[
  SampleLabel %in% VALIDATION_SAMPLES
]

if (nrow(
  vm
) != length(
  VALIDATION_SAMPLES
)) {
  stop(
    "Expected ",
    length(
      VALIDATION_SAMPLES
    ),
    " validation samples; found ",
    nrow(
      vm
    ),
    "."
  )
}

missing_samples <- setdiff(
  VALIDATION_SAMPLES,
  vm$SampleLabel
)

if (length(
  missing_samples
) > 0L) {
  stop(
    "Missing validation samples in manifest: ",
    paste(
      missing_samples,
      collapse = ", "
    )
  )
}

vm[
  ,
  SampleOrder := match(
    SampleLabel,
    VALIDATION_SAMPLES
  )
]

setorder(
  vm,
  SampleOrder
)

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
# 4. Reconstruct the four author-displayed samples
# ------------------------------------------------------------------------------

spot_list <- list()
qc_list <- list()
plot_author_style <- list()

for (i in seq_len(
  nrow(
    vm
  )
)) {

  info <- vm[
    i
  ]

  sample_label <- as.character(
    info$SampleLabel
  )

  gsm <- as.character(
    info$GSM
  )

  patient_id <- as.character(
    info$PatientID
  )

  site <- as.character(
    info$Site
  )

  cat(
    "\n[",
    i,
    "/",
    nrow(
      vm
    ),
    "] ",
    sample_label,
    " | ",
    site,
    "\n",
    sep = ""
  )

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

  position_file <- extracted_files[
    basename(
      extracted_files
    ) %in% c(
      "tissue_positions_list.csv",
      "tissue_positions.csv"
    )
  ]

  if (length(
    position_file
  ) != 1L) {
    stop(
      "Expected exactly one tissue positions file for ",
      sample_label,
      "."
    )
  }

  coords_all <- read_positions(
    position_file
  )

  counts <- Seurat::Read10X_h5(
    filename = h5_file,
    use.names = TRUE,
    unique.features = TRUE
  )

  if (is.list(
    counts
  ) &&
      !inherits(
        counts,
        "Matrix"
      )) {

    if ("Gene Expression" %in% names(
      counts
    )) {

      counts <- counts[["Gene Expression"]]

    } else if (length(
      counts
    ) == 1L) {

      counts <- counts[[1]]

    } else {
      stop(
        "Read10X_h5 returned multiple assays for ",
        sample_label,
        "."
      )
    }
  }

  if (!inherits(
    counts,
    "Matrix"
  )) {

    counts <- Matrix::Matrix(
      counts,
      sparse = TRUE
    )
  }

  missing_coords <- setdiff(
    colnames(
      counts
    ),
    coords_all$Barcode
  )

  if (length(
    missing_coords
  ) > 0L) {
    stop(
      length(
        missing_coords
      ),
      " expression barcodes are absent from coordinates for ",
      sample_label,
      "."
    )
  }

  coords <- coords_all[
    match(
      colnames(
        counts
      ),
      Barcode
    )
  ]

  if (!identical(
    coords$Barcode,
    colnames(
      counts
    )
  )) {
    stop(
      "Barcode-coordinate order mismatch for ",
      sample_label,
      "."
    )
  }

  keep <- coords$InTissue == 1

  counts <- counts[
    ,
    keep,
    drop = FALSE
  ]

  coords <- coords[
    keep
  ]

  normdata <- Seurat::NormalizeData(
    object = counts,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )

  marker_result <- marker_z_score(
    normdata,
    PDAC_TUMOUR_MARKERS
  )

  score_raw <- marker_result$score

  markers_present <- marker_result$markers_present

  n_detected_markers <- Matrix::colSums(
    counts[
      markers_present,
      ,
      drop = FALSE
    ] > 0
  )

  neighbours <- build_visium_neighbors(
    coords$ArrayRow,
    coords$ArrayCol
  )

  neighbour_degree <- lengths(
    neighbours
  )

  score_smooth <- neighbour_mean(
    score_raw,
    neighbours
  )

  set.seed(
    20260909
  )

  km <- stats::kmeans(
    score_smooth,
    centers = 2,
    nstart = 50,
    iter.max = 100
  )

  centres <- as.numeric(
    km$centers
  )

  high_cluster <- which.max(
    centres
  )

  low_cluster <- which.min(
    centres
  )

  threshold <- mean(
    c(
      centres[
        low_cluster
      ],
      centres[
        high_cluster
      ]
    )
  )

  tumour_seed <- (
    km$cluster == high_cluster
  ) & (
    n_detected_markers >= MIN_DETECTED_MARKERS
  )

  tumour_mask <- remove_small_components(
    tumour_seed,
    neighbours,
    MIN_TUMOUR_COMPONENT_SPOTS
  )

  for (iter in seq_len(
    N_HOLE_FILL_ITER
  )) {

    n_tumour_neighbours <- count_true_neighbours(
      tumour_mask,
      neighbours
    )

    add <- (
      !tumour_mask
    ) & (
      n_tumour_neighbours >= FILL_IF_TUMOUR_NEIGHBOURS_GE
    ) & (
      score_smooth >= threshold
    )

    if (!any(
      add
    )) {
      break
    }

    tumour_mask[
      add
    ] <- TRUE
  }

  tumour_mask <- remove_small_components(
    tumour_mask,
    neighbours,
    MIN_TUMOUR_COMPONENT_SPOTS
  )

  n_tumour_neighbours <- count_true_neighbours(
    tumour_mask,
    neighbours
  )

  tumour_boundary <- tumour_mask & (
    n_tumour_neighbours < neighbour_degree
  )

  d_boundary <- graph_distance_from_sources(
    which(
      tumour_boundary
    ),
    neighbours
  )

  tumour_layer <- rep(
    NA_integer_,
    nrow(
      coords
    )
  )

  tumour_layer[
    tumour_mask
  ] <- as.integer(
    d_boundary[
      tumour_mask
    ] + 1L
  )

  region <- rep(
    "Non-tumour",
    nrow(
      coords
    )
  )

  region[
    tumour_mask &
      tumour_layer <= TUMOUR_EDGE_MAX_LAYER
  ] <- "Tumour Edge"

  region[
    tumour_mask &
      tumour_layer > TUMOUR_EDGE_MAX_LAYER &
      tumour_layer <= TUMOUR_INTERMEDIATE_MAX_LAYER
  ] <- "Tumour Inter"

  region[
    tumour_mask &
      tumour_layer > TUMOUR_INTERMEDIATE_MAX_LAYER
  ] <- "Tumour Core"

  ann <- copy(
    coords
  )

  ann[
    ,
    `:=`(
      GSM = gsm,
      SampleLabel = sample_label,
      PatientID = patient_id,
      Site = site,
      CompositeSpotID = paste0(
        sample_label,
        "~",
        Barcode
      ),
      TumourMarkerScoreRaw = as.numeric(
        score_raw[
          Barcode
        ]
      ),
      TumourMarkerScoreSmooth = as.numeric(
        score_smooth
      ),
      nDetectedTumourMarkers = as.integer(
        n_detected_markers[
          Barcode
        ]
      ),
      TumourSeed = as.logical(
        tumour_seed
      ),
      TumourBed = as.logical(
        tumour_mask
      ),
      TumourBoundary = as.logical(
        tumour_boundary
      ),
      TumourLayer = tumour_layer,
      Region = region
    )
  ]

  # QC.
  comp_ids <- connected_component_ids(
    tumour_mask,
    neighbours
  )

  qc <- data.table(
    GSM = gsm,
    SampleLabel = sample_label,
    PatientID = patient_id,
    Site = site,
    nSpots = nrow(
      ann
    ),
    nMarkersPresent = length(
      markers_present
    ),
    nTumourBed = sum(
      tumour_mask
    ),
    TumourBedFraction = mean(
      tumour_mask
    ),
    nTumourComponents = uniqueN(
      na.omit(
        comp_ids
      )
    ),
    nNonTumour = sum(
      region == "Non-tumour"
    ),
    nTumourEdge = sum(
      region == "Tumour Edge"
    ),
    nTumourInter = sum(
      region == "Tumour Inter"
    ),
    nTumourCore = sum(
      region == "Tumour Core"
    ),
    KmeansLowCenter = centres[
      low_cluster
    ],
    KmeansHighCenter = centres[
      high_cluster
    ],
    KmeansMidThreshold = threshold
  )

  # --------------------------------------------------------------------------
  # Author-style map: same four conceptual labels as Extended Data Fig. 7.
  # --------------------------------------------------------------------------

  ann[
    ,
    PlotX := PixelCol
  ]

  ann[
    ,
    PlotY := -PixelRow
  ]

  ann[
    ,
    Region := factor(
      Region,
      levels = c(
        "Non-tumour",
        "Tumour Edge",
        "Tumour Inter",
        "Tumour Core"
      )
    )
  ]

  p_author <- ggplot(
    ann,
    aes(
      x = PlotX,
      y = PlotY,
      color = Region
    )
  ) +
    geom_point(
      size = 1.25,
      alpha = 0.95
    ) +
    scale_color_manual(
      values = c(
        "Non-tumour" = "#3B6FB6",
        "Tumour Edge" = "#D7E329",
        "Tumour Inter" = "#E28A25",
        "Tumour Core" = "#B62322"
      ),
      drop = FALSE
    ) +
    coord_equal() +
    labs(
      title = paste0(
        sample_label,
        " | ",
        site
      ),
      subtitle = paste0(
        "Computational reconstruction for direct visual comparison with Extended Data Fig. 7"
      ),
      x = NULL,
      y = NULL,
      color = "Tumour location"
    ) +
    theme_void() +
    theme(
      plot.title = element_text(
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        hjust = 0.5
      ),
      legend.position = "right"
    )

  ggsave(
    filename = file.path(
      plot_dir,
      paste0(
        "M7_3A_",
        sample_label,
        "_author_style_tumour_location.png"
      )
    ),
    plot = p_author,
    width = 8,
    height = 6.5,
    dpi = 240,
    bg = "white"
  )

  # --------------------------------------------------------------------------
  # H&E overlay: useful to judge gross tumour-bed plausibility.
  # --------------------------------------------------------------------------

  hires <- read_hires_image(
    extracted_files
  )

  if (!is.null(
    hires
  )) {

    ann_he <- copy(
      ann
    )

    ann_he[
      ,
      `:=`(
        PlotX = PixelCol * hires$hires_scale,
        PlotY = -PixelRow * hires$hires_scale
      )
    ]

    img <- hires$image

    img_h <- dim(
      img
    )[1]

    img_w <- dim(
      img
    )[2]

    p_he <- ggplot() +
      annotation_raster(
        img,
        xmin = 0,
        xmax = img_w,
        ymin = -img_h,
        ymax = 0
      ) +
      geom_point(
        data = ann_he,
        aes(
          x = PlotX,
          y = PlotY,
          color = Region
        ),
        size = 1.0,
        alpha = 0.82
      ) +
      scale_color_manual(
        values = c(
          "Non-tumour" = "#3B6FB6",
          "Tumour Edge" = "#D7E329",
          "Tumour Inter" = "#E28A25",
          "Tumour Core" = "#B62322"
        ),
        drop = FALSE
      ) +
      coord_fixed(
        xlim = c(
          0,
          img_w
        ),
        ylim = c(
          -img_h,
          0
        ),
        expand = FALSE
      ) +
      labs(
        title = paste0(
          sample_label,
          " | ",
          site,
          " | H&E overlay"
        ),
        x = NULL,
        y = NULL,
        color = "Tumour location"
      ) +
      theme_void() +
      theme(
        plot.title = element_text(
          hjust = 0.5
        ),
        legend.position = "right"
      )

    ggsave(
      filename = file.path(
        plot_dir,
        paste0(
          "M7_3A_",
          sample_label,
          "_HE_tumour_location_overlay.png"
        )
      ),
      plot = p_he,
      width = 8,
      height = 6.5,
      dpi = 240,
      bg = "white"
    )
  }

  spot_list[[sample_label]] <- ann

  qc_list[[sample_label]] <- qc

  plot_author_style[[sample_label]] <- p_author

  cat(
    "  tumour bed=",
    sum(
      tumour_mask
    ),
    "/",
    nrow(
      ann
    ),
    " | edge=",
    sum(
      region == "Tumour Edge"
    ),
    " | inter=",
    sum(
      region == "Tumour Inter"
    ),
    " | core=",
    sum(
      region == "Tumour Core"
    ),
    "\n",
    sep = ""
  )

  rm(
    counts,
    normdata
  )

  gc(
    verbose = FALSE
  )
}

# ------------------------------------------------------------------------------
# 5. Combined outputs
# ------------------------------------------------------------------------------

spot_annotations <- rbindlist(
  spot_list,
  fill = TRUE,
  use.names = TRUE
)

sample_qc <- rbindlist(
  qc_list,
  fill = TRUE,
  use.names = TRUE
)

sample_qc[
  ,
  SampleOrder := match(
    SampleLabel,
    VALIDATION_SAMPLES
  )
]

setorder(
  sample_qc,
  SampleOrder
)

sample_qc[
  ,
  SampleOrder := NULL
]

safe_write_tsv(
  spot_annotations,
  file.path(
    out_dir,
    "M7_3A_author_validation_spot_annotations.tsv.gz"
  )
)

safe_write_tsv(
  sample_qc,
  file.path(
    out_dir,
    "M7_3A_author_validation_sample_QC.tsv"
  )
)

# 4-page PDF for direct visual comparison.
grDevices::pdf(
  file.path(
    plot_dir,
    "M7_3A_author_validation_all_samples.pdf"
  ),
  width = 8,
  height = 6.5,
  onefile = TRUE
)

for (sample_label in VALIDATION_SAMPLES) {

  print(
    plot_author_style[[sample_label]]
  )
}

grDevices::dev.off()

# ------------------------------------------------------------------------------
# 6. Manual-review template
# ------------------------------------------------------------------------------

review_template <- data.table(
  SampleLabel = VALIDATION_SAMPLES,
  GrossTumourBedMatch = NA_character_,
  InternalNonTumourPatternMatch = NA_character_,
  EdgePatternMatch = NA_character_,
  CorePatternMatch = NA_character_,
  OverallAssessment = NA_character_,
  Notes = NA_character_
)

safe_write_tsv(
  review_template,
  file.path(
    out_dir,
    "M7_3A_author_validation_review_template.tsv"
  )
)

# ------------------------------------------------------------------------------
# 7. Report
# ------------------------------------------------------------------------------

region_counts <- spot_annotations[
  ,
  .N,
  by = .(
    SampleLabel,
    PatientID,
    Site,
    Region
  )
]

report_lines <- c(
  paste0(
    "SCRIPT VERSION: ",
    VERSION
  ),
  "",
  "M7.3A tumour-side validation against Extended Data Fig. 7",
  "==========================================================",
  "",
  "[VALIDATION SAMPLES]",
  paste(
    VALIDATION_SAMPLES,
    collapse = ", "
  ),
  "",
  "[WHY THESE SAMPLES]",
  "These four samples are explicitly displayed in Pei et al. Nature 2025",
  "Extended Data Fig. 7 with author-defined Non-tumour / Tumour Edge /",
  "Tumour Inter / Tumour Core spatial maps.",
  "",
  "[IMPORTANT]",
  "The tumour-mask algorithm is intentionally unchanged from the Pt-4 pilot.",
  "This is a validation step, not a parameter-tuning step.",
  "",
  "[REGION DEFINITIONS]",
  "Non-tumour: computationally reconstructed non-tumour spot",
  "Tumour Edge: tumour layers 1-2 from adjacent non-tumour",
  "Tumour Inter: tumour layers 3-4",
  "Tumour Core: tumour layers >4",
  "",
  "[SAMPLE QC]",
  paste(
    capture.output(
      print(
        sample_qc
      )
    ),
    collapse = "\n"
  ),
  "",
  "[REGION COUNTS]",
  paste(
    capture.output(
      print(
        region_counts
      )
    ),
    collapse = "\n"
  ),
  "",
  "[VISUAL REVIEW ORDER]",
  "1. Compare gross tumour/non-tumour geography.",
  "2. Compare internal non-tumour islands / channels.",
  "3. Check whether edge rings arise around the same tumour margins.",
  "4. Compare the location and extent of intermediate/core regions.",
  "5. Ignore exact colour intensity and small spot-level differences.",
  "",
  "[DECISION RULE]",
  "If the four reconstructed maps reproduce the major published tumour-location",
  "patterns, freeze tumour-side reconstruction for M7.3.",
  "If there is systematic disagreement in tumour geography, revise the tumour",
  "mask before defining Juxta/Peri or analysing SE5/SE7.",
  "",
  "[NEXT AFTER PASSING]",
  "Rebuild Pt-4 and the full cohort with frozen tumour-side labels, then develop",
  "a separate stromal/TME eligibility rule for Juxta/Peri."
)

writeLines(
  report_lines,
  file.path(
    out_dir,
    "M7_3A_author_validation_report.txt"
  )
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    out_dir,
    "M7_3A_author_validation_sessionInfo.txt"
  )
)

cat(
  "\nCompleted: ",
  VERSION,
  "\n",
  sep = ""
)

cat(
  "Output directory: ",
  out_dir,
  "\n",
  sep = ""
)
