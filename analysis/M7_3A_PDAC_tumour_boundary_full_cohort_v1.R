# ==============================================================================
# M7_3A_PDAC_tumour_boundary_full_cohort_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.3A formal tumour-boundary reconstruction
#
# PURPOSE
#   Reconstruct the tumour-boundary spatial axis for the full formal M7 cohort:
#
#     Tumour Core
#     Tumour Inter
#     Tumour Edge
#     Juxta
#     Distal 3-4
#     Distal 5-6
#     Distal >=7
#
#   The tumour-side algorithm is frozen from the Pt-4 pilot and subsequently
#   validated against the author-displayed maps in Extended Data Fig. 7.
#
#   Juxta is operationally defined as non-tumour spots within 1-2 Visium spot
#   layers outside the reconstructed tumour bed, matching the published spatial
#   distance definition.
#
#   More distal non-tumour regions are kept as distance bands only. We do NOT
#   force a Peri label because the public data do not provide the barcode-level
#   rule separating perilesional from distant normal tissue.
#
# FORMAL COHORT
#   AnalysisCohort == "Core49_candidate"
#   Exclude Pt-1B (frozen low-complexity QC outlier from M7.1b)
#   Expected formal sections: 48
#
#   Six additional primary multiregion sections are NOT included here because
#   M7.3 is designed to follow the frozen M7.2 cohort.
#
# IMPORTANT
#   - No SE5/SE7 abundance is used to define any spatial region.
#   - No TME score or host-parenchyma score is used to define any region.
#   - Internal tumour/non-tumour interfaces are retained, consistent with the
#     published Extended Data Fig. 7 tumour-location maps.
#
# VERSION: v1.0
# DATE: 2026-09-09
#
# VERSIONING RULE
#   Only script filenames carry _v1/_v2...
#   Output filenames stay unversioned unless the analysis itself changes.
# ==============================================================================

VERSION <- "M7_3A_PDAC_tumour_boundary_full_cohort_v1.0"
cat("Running ", VERSION, "\n", sep = "")

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. Paths and frozen settings
# ------------------------------------------------------------------------------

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
  "M7_3A_tumour_boundary"
)

extract_root <- file.path(
  out_dir,
  "spatial_extracted"
)

plot_dir <- file.path(
  out_dir,
  "plots"
)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(extract_root, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

EXCLUDED_SAMPLE <- "Pt-1B"
EXPECTED_FORMAL_SECTIONS <- 48L

# Exact frozen marker set from the validated M7.3A pilot.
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
TUMOUR_INTER_MAX_LAYER <- 4L
JUXTA_MAX_OUTSIDE_LAYER <- 2L

REGION_LEVELS <- c(
  "Tumour Core",
  "Tumour Inter",
  "Tumour Edge",
  "Juxta",
  "Distal 3-4",
  "Distal 5-6",
  "Distal >=7"
)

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
    paste(missing_pkgs, collapse = ", ")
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

safe_write_tsv <- function(x, path) {
  dt <- copy(as.data.table(x))

  chr_cols <- names(dt)[
    vapply(dt, is.character, logical(1))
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

patient_number <- function(x) {
  suppressWarnings(
    as.integer(
      gsub("[^0-9]", "", x)
    )
  )
}

norm_key <- function(x) {
  toupper(
    gsub(
      "[^A-Z0-9]",
      "",
      as.character(x)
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
    basename(candidates) == target
  ]

  if (length(hit) == 1L) {
    return(hit)
  }

  hit <- candidates[
    norm_key(basename(candidates)) == norm_key(target)
  ]

  if (length(hit) != 1L) {
    stop(
      "Could not uniquely locate file for ",
      sample_label,
      " with suffix ",
      suffix,
      ". Found ",
      length(hit),
      " candidate(s)."
    )
  }

  hit
}

read_positions <- function(path) {
  b <- basename(path)

  if (identical(b, "tissue_positions_list.csv")) {
    x <- fread(path, header = FALSE)

    if (ncol(x) < 6L) {
      stop(
        "Legacy tissue_positions_list.csv has fewer than 6 columns."
      )
    }

    x <- x[, 1:6]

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

  } else if (identical(b, "tissue_positions.csv")) {
    x <- fread(path, header = TRUE)

    req <- c(
      "barcode",
      "in_tissue",
      "array_row",
      "array_col",
      "pxl_row_in_fullres",
      "pxl_col_in_fullres"
    )

    if (!all(req %in% names(x))) {
      stop(
        "New-format tissue_positions.csv missing required columns."
      )
    }

    x <- x[, ..req]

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

# Exact six-neighbour graph for 10x Visium array coordinates.
build_visium_neighbors <- function(
  array_row,
  array_col
) {
  n <- length(array_row)

  keys <- paste(
    array_row,
    array_col,
    sep = "_"
  )

  lookup <- seq_len(n)
  names(lookup) <- keys

  offsets <- rbind(
    c(0, -2),
    c(0, 2),
    c(-1, -1),
    c(-1, 1),
    c(1, -1),
    c(1, 1)
  )

  lapply(
    seq_len(n),
    function(i) {
      candidate_keys <- paste(
        array_row[i] + offsets[, 1],
        array_col[i] + offsets[, 2],
        sep = "_"
      )

      z <- unname(
        lookup[candidate_keys]
      )

      as.integer(
        z[!is.na(z)]
      )
    }
  )
}

neighbour_mean <- function(
  x,
  neighbours
) {
  vapply(
    seq_along(x),
    function(i) {
      mean(
        c(
          x[i],
          x[neighbours[[i]]]
        ),
        na.rm = TRUE
      )
    },
    numeric(1)
  )
}

count_true_neighbours <- function(
  mask,
  neighbours
) {
  vapply(
    neighbours,
    function(z) {
      if (length(z) == 0L) {
        return(0L)
      }

      sum(
        mask[z],
        na.rm = TRUE
      )
    },
    integer(1)
  )
}

connected_component_ids <- function(
  mask,
  neighbours
) {
  n <- length(mask)

  cid <- rep(
    NA_integer_,
    n
  )

  visited <- rep(
    FALSE,
    n
  )

  k <- 0L

  for (start in which(mask)) {
    if (visited[start]) {
      next
    }

    k <- k + 1L

    queue <- integer(n)
    head_idx <- 1L
    tail_idx <- 1L

    queue[1] <- start
    visited[start] <- TRUE
    cid[start] <- k

    while (head_idx <= tail_idx) {
      v <- queue[head_idx]
      head_idx <- head_idx + 1L

      nb <- neighbours[[v]]

      nb <- nb[
        mask[nb] &
          !visited[nb]
      ]

      if (length(nb) > 0L) {
        for (u in nb) {
          visited[u] <- TRUE
          cid[u] <- k

          tail_idx <- tail_idx + 1L
          queue[tail_idx] <- u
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

  if (length(keep_ids) == 0L) {
    return(
      rep(
        FALSE,
        length(mask)
      )
    )
  }

  mask &
    !is.na(cid) &
    cid %in% keep_ids
}

graph_distance_from_sources <- function(
  sources,
  neighbours
) {
  n <- length(neighbours)

  d <- rep(
    Inf,
    n
  )

  sources <- unique(sources)

  if (length(sources) == 0L) {
    return(d)
  }

  queue <- integer(n)

  queue[
    seq_along(sources)
  ] <- sources

  head_idx <- 1L
  tail_idx <- length(sources)

  d[sources] <- 0

  while (head_idx <= tail_idx) {
    v <- queue[head_idx]
    head_idx <- head_idx + 1L

    for (u in neighbours[[v]]) {
      if (d[v] + 1 < d[u]) {
        d[u] <- d[v] + 1

        tail_idx <- tail_idx + 1L
        queue[tail_idx] <- u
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
    rownames(normdata)
  )

  if (length(present) < 8L) {
    stop(
      "Too few tumour markers present: ",
      length(present)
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
      function(v) {
        s <- stats::sd(v)

        if (!is.finite(s) || s == 0) {
          return(
            rep(
              0,
              length(v)
            )
          )
        }

        zz <- (
          v - mean(v)
        ) / s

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

  score <- colMeans(
    z,
    na.rm = TRUE
  )

  names(score) <- colnames(normdata)

  list(
    score = score,
    markers_present = present
  )
}

read_hires_image <- function(
  extracted_files
) {
  image_file <- extracted_files[
    basename(extracted_files) == "tissue_hires_image.png"
  ]

  scale_file <- extracted_files[
    basename(extracted_files) == "scalefactors_json.json"
  ]

  if (length(image_file) != 1L ||
      length(scale_file) != 1L) {
    return(NULL)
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
# 3. Formal cohort
# ------------------------------------------------------------------------------

if (!file.exists(manifest_file)) {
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

required_manifest_cols <- c(
  "GSM",
  "SampleLabel",
  "PatientID",
  "Site",
  "AnalysisCohort"
)

missing_manifest_cols <- setdiff(
  required_manifest_cols,
  names(manifest)
)

if (length(missing_manifest_cols) > 0L) {
  stop(
    "Manifest missing required columns: ",
    paste(missing_manifest_cols, collapse = ", ")
  )
}

formal_manifest <- manifest[
  AnalysisCohort == "Core49_candidate" &
    SampleLabel != EXCLUDED_SAMPLE
]

if (nrow(formal_manifest) != EXPECTED_FORMAL_SECTIONS) {
  stop(
    "Expected ",
    EXPECTED_FORMAL_SECTIONS,
    " formal sections after excluding ",
    EXCLUDED_SAMPLE,
    "; found ",
    nrow(formal_manifest),
    "."
  )
}

if (uniqueN(formal_manifest$SampleLabel) != EXPECTED_FORMAL_SECTIONS) {
  stop(
    "Formal manifest contains duplicated SampleLabel values."
  )
}

formal_manifest[
  ,
  PatientNumber := patient_number(
    PatientID
  )
]

formal_manifest[
  ,
  SiteOrder := match(
    Site,
    c(
      "Primary",
      "LiM",
      "LuM",
      "PerM"
    )
  )
]

setorder(
  formal_manifest,
  PatientNumber,
  SiteOrder,
  SampleLabel
)

formal_manifest[
  ,
  c(
    "PatientNumber",
    "SiteOrder"
  ) := NULL
]

cat(
  "Formal M7.3A cohort: ",
  nrow(formal_manifest),
  " sections\n",
  sep = ""
)

cat(
  "Site counts:\n"
)

print(
  formal_manifest[
    ,
    .N,
    by = Site
  ][
    order(
      match(
        Site,
        c(
          "Primary",
          "LiM",
          "LuM",
          "PerM"
        )
      )
    )
  ]
)

# ------------------------------------------------------------------------------
# 4. Source-file indexes
# ------------------------------------------------------------------------------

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

if (length(h5_candidates) < EXPECTED_FORMAL_SECTIONS) {
  stop(
    "Too few H5 files found under: ",
    raw_dir
  )
}

if (length(spatial_candidates) < EXPECTED_FORMAL_SECTIONS) {
  stop(
    "Too few spatial archives found under: ",
    raw_dir
  )
}

# ------------------------------------------------------------------------------
# 5. Batch reconstruction
# ------------------------------------------------------------------------------

spot_annotation_list <- list()
qc_list <- list()
plot_list <- list()

for (i in seq_len(nrow(formal_manifest))) {
  info <- formal_manifest[i]

  gsm <- as.character(
    info$GSM
  )

  sample_label <- as.character(
    info$SampleLabel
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
    nrow(formal_manifest),
    "] ",
    sample_label,
    " | ",
    patient_id,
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
    basename(extracted_files) %in% c(
      "tissue_positions_list.csv",
      "tissue_positions.csv"
    )
  ]

  if (length(position_file) != 1L) {
    stop(
      "Expected exactly one tissue positions file for ",
      sample_label,
      "; found ",
      length(position_file),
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

  if (is.list(counts) &&
      !inherits(counts, "Matrix")) {
    if ("Gene Expression" %in% names(counts)) {
      counts <- counts[["Gene Expression"]]
    } else if (length(counts) == 1L) {
      counts <- counts[[1]]
    } else {
      stop(
        "Read10X_h5 returned multiple assays for ",
        sample_label,
        "."
      )
    }
  }

  if (!inherits(counts, "Matrix")) {
    counts <- Matrix::Matrix(
      counts,
      sparse = TRUE
    )
  }

  missing_coords <- setdiff(
    colnames(counts),
    coords_all$Barcode
  )

  if (length(missing_coords) > 0L) {
    stop(
      length(missing_coords),
      " expression barcodes are absent from coordinates for ",
      sample_label,
      "."
    )
  }

  coords <- coords_all[
    match(
      colnames(counts),
      Barcode
    )
  ]

  if (!identical(
    coords$Barcode,
    colnames(counts)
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

  set.seed(20260909)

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
      centres[low_cluster],
      centres[high_cluster]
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

  for (iter in seq_len(N_HOLE_FILL_ITER)) {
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

    if (!any(add)) {
      break
    }

    tumour_mask[add] <- TRUE
  }

  tumour_mask <- remove_small_components(
    tumour_mask,
    neighbours,
    MIN_TUMOUR_COMPONENT_SPOTS
  )

  if (sum(tumour_mask) == 0L) {
    stop(
      "No tumour spots remained after reconstruction for ",
      sample_label,
      "."
    )
  }

  n_tumour_neighbours <- count_true_neighbours(
    tumour_mask,
    neighbours
  )

  tumour_boundary <- tumour_mask & (
    n_tumour_neighbours < neighbour_degree
  )

  if (sum(tumour_boundary) == 0L) {
    stop(
      "No tumour boundary spots found for ",
      sample_label,
      "."
    )
  }

  distance_from_boundary <- graph_distance_from_sources(
    which(tumour_boundary),
    neighbours
  )

  tumour_layer <- rep(
    NA_integer_,
    nrow(coords)
  )

  outside_layer <- rep(
    NA_integer_,
    nrow(coords)
  )

  tumour_layer[tumour_mask] <- as.integer(
    distance_from_boundary[tumour_mask] + 1L
  )

  outside_layer[!tumour_mask] <- as.integer(
    distance_from_boundary[!tumour_mask]
  )

  region <- rep(
    NA_character_,
    nrow(coords)
  )

  region[
    tumour_mask &
      tumour_layer > TUMOUR_INTER_MAX_LAYER
  ] <- "Tumour Core"

  region[
    tumour_mask &
      tumour_layer > TUMOUR_EDGE_MAX_LAYER &
      tumour_layer <= TUMOUR_INTER_MAX_LAYER
  ] <- "Tumour Inter"

  region[
    tumour_mask &
      tumour_layer <= TUMOUR_EDGE_MAX_LAYER
  ] <- "Tumour Edge"

  region[
    !tumour_mask &
      outside_layer >= 1L &
      outside_layer <= JUXTA_MAX_OUTSIDE_LAYER
  ] <- "Juxta"

  region[
    !tumour_mask &
      outside_layer >= 3L &
      outside_layer <= 4L
  ] <- "Distal 3-4"

  region[
    !tumour_mask &
      outside_layer >= 5L &
      outside_layer <= 6L
  ] <- "Distal 5-6"

  region[
    !tumour_mask &
      (
        outside_layer >= 7L |
          !is.finite(outside_layer)
      )
  ] <- "Distal >=7"

  if (any(is.na(region))) {
    stop(
      "Unassigned spatial region(s) remain for ",
      sample_label,
      "."
    )
  }

  ann <- copy(coords)

  ann[
    ,
    `:=`(
      GSM = gsm,
      SampleLabel = sample_label,
      PatientID = patient_id,
      Site = site,
      AnalysisCohort = "Core49_candidate",
      CompositeSpotID = paste0(
        sample_label,
        "~",
        Barcode
      ),
      TumourMarkerScoreRaw = as.numeric(
        score_raw[Barcode]
      ),
      TumourMarkerScoreSmooth = as.numeric(
        score_smooth
      ),
      nDetectedTumourMarkers = as.integer(
        n_detected_markers[Barcode]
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
      OutsideLayer = outside_layer,
      SpatialRegion = factor(
        region,
        levels = REGION_LEVELS
      )
    )
  ]

  comp_ids <- connected_component_ids(
    tumour_mask,
    neighbours
  )

  qc <- data.table(
    GSM = gsm,
    SampleLabel = sample_label,
    PatientID = patient_id,
    Site = site,
    AnalysisCohort = "Core49_candidate",
    nSpots = nrow(ann),
    nMarkersRequested = length(
      PDAC_TUMOUR_MARKERS
    ),
    nMarkersPresent = length(
      markers_present
    ),
    MarkerGenesPresent = paste(
      markers_present,
      collapse = ";"
    ),
    KmeansLowCenter = centres[
      low_cluster
    ],
    KmeansHighCenter = centres[
      high_cluster
    ],
    KmeansMidThreshold = threshold,
    nTumourSeeds = sum(
      tumour_seed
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
    nTumourCore = sum(
      region == "Tumour Core"
    ),
    nTumourInter = sum(
      region == "Tumour Inter"
    ),
    nTumourEdge = sum(
      region == "Tumour Edge"
    ),
    nJuxta = sum(
      region == "Juxta"
    ),
    nDistal_3_4 = sum(
      region == "Distal 3-4"
    ),
    nDistal_5_6 = sum(
      region == "Distal 5-6"
    ),
    nDistal_ge7 = sum(
      region == "Distal >=7"
    ),
    FlagTumourFractionExtreme = (
      mean(tumour_mask) < 0.10 |
        mean(tumour_mask) > 0.90
    ),
    FlagNoTumourCore = (
      sum(region == "Tumour Core") == 0L
    ),
    FlagNoJuxta = (
      sum(region == "Juxta") == 0L
    )
  )

  # --------------------------------------------------------------------------
  # H&E overlay
  # --------------------------------------------------------------------------

  hires <- read_hires_image(
    extracted_files
  )

  if (!is.null(hires)) {
    ann_plot <- copy(ann)

    ann_plot[
      ,
      `:=`(
        PlotX = PixelCol * hires$hires_scale,
        PlotY = -PixelRow * hires$hires_scale
      )
    ]

    img <- hires$image
    img_h <- dim(img)[1]
    img_w <- dim(img)[2]

    p <- ggplot() +
      annotation_raster(
        img,
        xmin = 0,
        xmax = img_w,
        ymin = -img_h,
        ymax = 0
      ) +
      geom_point(
        data = ann_plot,
        aes(
          x = PlotX,
          y = PlotY,
          color = SpatialRegion
        ),
        size = 0.95,
        alpha = 0.82
      ) +
      scale_color_manual(
        values = c(
          "Tumour Core" = "#B62322",
          "Tumour Inter" = "#E28A25",
          "Tumour Edge" = "#D7E329",
          "Juxta" = "#4CAF50",
          "Distal 3-4" = "#3F8FC7",
          "Distal 5-6" = "#6F63B6",
          "Distal >=7" = "#8C8C8C"
        ),
        drop = FALSE
      ) +
      coord_fixed(
        xlim = c(0, img_w),
        ylim = c(-img_h, 0),
        expand = FALSE
      ) +
      labs(
        title = paste0(
          sample_label,
          " | ",
          patient_id,
          " | ",
          site
        ),
        subtitle = paste0(
          "Tumour bed ",
          sum(tumour_mask),
          "/",
          nrow(ann),
          " spots (",
          round(
            100 * mean(tumour_mask),
            1
          ),
          "%)"
        ),
        x = NULL,
        y = NULL,
        color = "Spatial region"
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

  } else {
    ann_plot <- copy(ann)

    ann_plot[
      ,
      `:=`(
        PlotX = PixelCol,
        PlotY = -PixelRow
      )
    ]

    p <- ggplot(
      ann_plot,
      aes(
        x = PlotX,
        y = PlotY,
        color = SpatialRegion
      )
    ) +
      geom_point(
        size = 0.95,
        alpha = 0.90
      ) +
      scale_color_manual(
        values = c(
          "Tumour Core" = "#B62322",
          "Tumour Inter" = "#E28A25",
          "Tumour Edge" = "#D7E329",
          "Juxta" = "#4CAF50",
          "Distal 3-4" = "#3F8FC7",
          "Distal 5-6" = "#6F63B6",
          "Distal >=7" = "#8C8C8C"
        ),
        drop = FALSE
      ) +
      coord_equal() +
      labs(
        title = paste0(
          sample_label,
          " | ",
          patient_id,
          " | ",
          site
        ),
        subtitle = "H&E hires image unavailable",
        x = NULL,
        y = NULL,
        color = "Spatial region"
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
  }

  ggsave(
    filename = file.path(
      plot_dir,
      paste0(
        "M7_3A_",
        sample_label,
        "_spatial_regions.png"
      )
    ),
    plot = p,
    width = 9,
    height = 7,
    dpi = 220,
    bg = "white"
  )

  spot_annotation_list[[sample_label]] <- ann
  qc_list[[sample_label]] <- qc
  plot_list[[sample_label]] <- p

  cat(
    "  tumour=",
    sum(tumour_mask),
    " | core=",
    sum(region == "Tumour Core"),
    " | inter=",
    sum(region == "Tumour Inter"),
    " | edge=",
    sum(region == "Tumour Edge"),
    " | juxta=",
    sum(region == "Juxta"),
    " | distal=",
    sum(grepl("^Distal", region)),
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
# 6. Combined outputs
# ------------------------------------------------------------------------------

spot_annotations <- rbindlist(
  spot_annotation_list,
  fill = TRUE,
  use.names = TRUE
)

sample_qc <- rbindlist(
  qc_list,
  fill = TRUE,
  use.names = TRUE
)

if (uniqueN(spot_annotations$SampleLabel) != EXPECTED_FORMAL_SECTIONS) {
  stop(
    "Combined output does not contain all ",
    EXPECTED_FORMAL_SECTIONS,
    " expected sections."
  )
}

if (uniqueN(spot_annotations$CompositeSpotID) != nrow(spot_annotations)) {
  stop(
    "CompositeSpotID is not globally unique."
  )
}

sample_qc[
  ,
  PatientNumber := patient_number(
    PatientID
  )
]

sample_qc[
  ,
  SiteOrder := match(
    Site,
    c(
      "Primary",
      "LiM",
      "LuM",
      "PerM"
    )
  )
]

setorder(
  sample_qc,
  PatientNumber,
  SiteOrder,
  SampleLabel
)

sample_qc[
  ,
  c(
    "PatientNumber",
    "SiteOrder"
  ) := NULL
]

region_counts <- spot_annotations[
  ,
  .N,
  by = .(
    PatientID,
    SampleLabel,
    Site,
    SpatialRegion
  )
]

region_counts[
  ,
  PatientNumber := patient_number(
    PatientID
  )
]

region_counts[
  ,
  SiteOrder := match(
    Site,
    c(
      "Primary",
      "LiM",
      "LuM",
      "PerM"
    )
  )
]

region_counts[
  ,
  RegionOrder := match(
    as.character(
      SpatialRegion
    ),
    REGION_LEVELS
  )
]

setorder(
  region_counts,
  PatientNumber,
  SiteOrder,
  SampleLabel,
  RegionOrder
)

region_counts[
  ,
  c(
    "PatientNumber",
    "SiteOrder",
    "RegionOrder"
  ) := NULL
]

safe_write_tsv(
  spot_annotations,
  file.path(
    out_dir,
    "M7_3A_all_samples_spot_regions.tsv.gz"
  )
)

saveRDS(
  spot_annotations,
  file.path(
    out_dir,
    "M7_3A_all_samples_spot_regions.rds"
  )
)

safe_write_tsv(
  sample_qc,
  file.path(
    out_dir,
    "M7_3A_all_samples_sample_QC.tsv"
  )
)

safe_write_tsv(
  region_counts,
  file.path(
    out_dir,
    "M7_3A_all_samples_region_counts.tsv"
  )
)

# 48-page PDF for rapid visual review.
grDevices::pdf(
  file.path(
    plot_dir,
    "M7_3A_all_samples_spatial_regions.pdf"
  ),
  width = 9,
  height = 7,
  onefile = TRUE
)

for (sample_label in formal_manifest$SampleLabel) {
  print(
    plot_list[[sample_label]]
  )
}

grDevices::dev.off()

# ------------------------------------------------------------------------------
# 7. Cohort-level QC summaries
# ------------------------------------------------------------------------------

site_qc_summary <- sample_qc[
  ,
  .(
    nSections = .N,
    MedianSpots = median(
      nSpots
    ),
    MedianTumourBedFraction = median(
      TumourBedFraction
    ),
    MinTumourBedFraction = min(
      TumourBedFraction
    ),
    MaxTumourBedFraction = max(
      TumourBedFraction
    ),
    MedianTumourComponents = median(
      nTumourComponents
    ),
    nExtremeTumourFraction = sum(
      FlagTumourFractionExtreme
    ),
    nNoCore = sum(
      FlagNoTumourCore
    ),
    nNoJuxta = sum(
      FlagNoJuxta
    )
  ),
  by = Site
]

site_qc_summary[
  ,
  SiteOrder := match(
    Site,
    c(
      "Primary",
      "LiM",
      "LuM",
      "PerM"
    )
  )
]

setorder(
  site_qc_summary,
  SiteOrder
)

site_qc_summary[
  ,
  SiteOrder := NULL
]

safe_write_tsv(
  site_qc_summary,
  file.path(
    out_dir,
    "M7_3A_site_QC_summary.tsv"
  )
)

# ------------------------------------------------------------------------------
# 8. Formal report
# ------------------------------------------------------------------------------

report_lines <- c(
  paste0(
    "SCRIPT VERSION: ",
    VERSION
  ),
  "",
  "M7.3A formal tumour-boundary reconstruction",
  "============================================",
  "",
  "[FORMAL COHORT]",
  "Base cohort: Core49_candidate",
  paste0(
    "Frozen QC exclusion: ",
    EXCLUDED_SAMPLE
  ),
  paste0(
    "Expected / processed sections: ",
    EXPECTED_FORMAL_SECTIONS
  ),
  "Six additional primary multiregion sections are excluded from M7.3A formal analysis.",
  "",
  "[SPATIAL REGION FRAMEWORK]",
  "Tumour Core: tumour layer >4",
  "Tumour Inter: tumour layers 3-4",
  "Tumour Edge: tumour layers 1-2 from adjacent non-tumour",
  "Juxta: non-tumour layers 1-2 outside tumour bed",
  "Distal 3-4: non-tumour layers 3-4",
  "Distal 5-6: non-tumour layers 5-6",
  "Distal >=7: non-tumour layers >=7",
  "",
  "[METHOD STATUS]",
  "Tumour-side reconstruction was frozen after visual validation against the",
  "author-displayed tumour-location maps in Extended Data Fig. 7.",
  "",
  "Internal tumour/non-tumour interfaces are retained because the published",
  "maps also show tumour edge around internal non-tumour areas.",
  "",
  "Juxta uses the published two-spot-layer distance definition.",
  "No Peri label is assigned because a reproducible public barcode-level rule",
  "separating perilesional from distant normal tissue is unavailable.",
  "",
  "No SE abundance, TME score, metaprogram, lineage state, or host-parenchyma",
  "score contributes to spatial-region assignment.",
  "",
  "[SITE COUNTS]",
  paste(
    capture.output(
      print(
        formal_manifest[
          ,
          .N,
          by = Site
        ][
          order(
            match(
              Site,
              c(
                "Primary",
                "LiM",
                "LuM",
                "PerM"
              )
            )
          )
        ]
      )
    ),
    collapse = "\n"
  ),
  "",
  "[SITE-LEVEL QC]",
  paste(
    capture.output(
      print(
        site_qc_summary
      )
    ),
    collapse = "\n"
  ),
  "",
  "[FLAGGED SECTIONS]",
  paste(
    capture.output(
      print(
        sample_qc[
          FlagTumourFractionExtreme |
            FlagNoTumourCore |
            FlagNoJuxta
        ]
      )
    ),
    collapse = "\n"
  ),
  "",
  "[OUTPUT]",
  "M7_3A_all_samples_spot_regions.tsv.gz",
  "M7_3A_all_samples_spot_regions.rds",
  "M7_3A_all_samples_sample_QC.tsv",
  "M7_3A_all_samples_region_counts.tsv",
  "M7_3A_site_QC_summary.tsv",
  "plots/M7_3A_all_samples_spatial_regions.pdf",
  "plots/M7_3A_<SampleLabel>_spatial_regions.png",
  "",
  "[NEXT]",
  "After QC review, M7.3B will merge these spatial regions with the frozen M7.1",
  "SE abundance output and test SE5 / SE7 across the tumour-boundary spatial axis."
)

writeLines(
  report_lines,
  file.path(
    out_dir,
    "M7_3A_report.txt"
  )
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    out_dir,
    "M7_3A_sessionInfo.txt"
  )
)

cat("\nCompleted: ", VERSION, "\n", sep = "")
cat("Output directory: ", out_dir, "\n", sep = "")
