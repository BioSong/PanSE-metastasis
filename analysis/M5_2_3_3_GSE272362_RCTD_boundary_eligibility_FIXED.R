#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.3.3 — GSE272362 independent RCTD-defined HM host–lesion boundary audit
#
# Script:
#   M5_2_3_3_GSE272362_RCTD_boundary_eligibility.R
#
# PURPOSE
#   Independently identify hepatic-metastasis (HM) sections that contain a
#   spatially analyzable host-liver <-> metastatic-lesion boundary.
#
# IMPORTANT
#   - Boundary definition uses ONLY author-provided RCTD signals:
#       Hepatocytes
#       Tumor Epithelial cells
#   - Spatial EcoTyper SE1-SE9 are NOT used anywhere in boundary definition.
#   - cc_ischia_12 is NOT used for boundary definition.
#   - This step does NOT calculate SE5/SE7 gradients yet.
#
# CORE SPOT LABELS
#   Host_core:
#       Hepatocytes >= MIN_DOMINANT_WEIGHT
#       AND Hepatocytes >= DOMINANCE_RATIO * TumorEpithelial
#
#   Tumor_core:
#       TumorEpithelial >= MIN_DOMINANT_WEIGHT
#       AND TumorEpithelial >= DOMINANCE_RATIO * Hepatocytes
#
#   Other:
#       all remaining spots
#
# BOUNDARY ELIGIBILITY
#   A section is considered boundary-eligible when it contains:
#       >= MIN_CORE_SPOTS Host_core spots
#       >= MIN_CORE_SPOTS Tumor_core spots
#       >= MIN_CONTACT_EDGES direct Host_core <-> Tumor_core spatial contacts
#
#   These are transparent technical criteria, not biological effect thresholds.
#
# VISIUM ADJACENCY
#   Preferred:
#       direct hex-grid neighbors using array row/column coordinates.
#
#   Fallback:
#       6-nearest-neighbor graph from image coordinates if RANN is installed.
#
# OUTPUT
#   - section-level eligibility table
#   - spot-level RCTD boundary labels
#   - direct-contact boundary-anchor spots
#   - HM maps for Host_core / Tumor_core / boundary anchors
#
# NEXT STEP
#   M5.2.3.4 will calculate signed host-to-lesion distance and examine
#   SE5/SE7 spatial organization ONLY in the eligible HM sections.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(ggplot2)
})

set.seed(20260831)

# ------------------------------------------------------------------------------
# 0. Paths and frozen parameters
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

INPUT_FILE <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362", "PDAC_Updated.rds"
)

MANIFEST_FILE <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362", "manifest",
  "GSE272362_spatial_manifest.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_3_RCTD_boundary_eligibility"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (!file.exists(INPUT_FILE)) stop("Missing object: ", INPUT_FILE)
if (!file.exists(MANIFEST_FILE)) stop("Missing manifest: ", MANIFEST_FILE)

# Transparent, configurable technical thresholds.
MIN_DOMINANT_WEIGHT <- 0.10
DOMINANCE_RATIO <- 2.0

MIN_CORE_SPOTS <- 100L
MIN_CONTACT_EDGES <- 20L

HOST_FEATURE <- "Hepatocytes"
TUMOR_FEATURE <- "Tumor Epithelial cells"

# ------------------------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------------------------

safe_mean <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(mean(x, na.rm = TRUE))
}

safe_median <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
}

get_rctd_matrix <- function(obj) {

  if (!"rctd_fullfinal" %in% Assays(obj)) {
    stop("Assay 'rctd_fullfinal' not found.")
  }

  layers <- Layers(obj[["rctd_fullfinal"]])

  preferred_layer <- if ("data" %in% layers) {
    "data"
  } else if ("counts" %in% layers) {
    "counts"
  } else {
    layers[1]
  }

  message("Using rctd_fullfinal layer: ", preferred_layer)

  mat <- SeuratObject::LayerData(
    object = obj,
    assay = "rctd_fullfinal",
    layer = preferred_layer
  )

  missing_features <- setdiff(
    c(HOST_FEATURE, TUMOR_FEATURE),
    rownames(mat)
  )

  if (length(missing_features) > 0) {
    stop(
      "Missing RCTD features: ",
      paste(missing_features, collapse = ", ")
    )
  }

  mat
}

# Extract both array coordinates (preferred for Visium adjacency) and
# image coordinates (for plotting).
get_spatial_coordinates <- function(obj, image_name) {

  img <- obj[[image_name]]

  coord0 <- tryCatch(
    {
      slot(img, "coordinates")
    },
    error = function(e) NULL
  )

  if (is.null(coord0) || !is.data.frame(coord0)) {
    coord0 <- tryCatch(
      GetTissueCoordinates(img),
      error = function(e) NULL
    )
  }

  if (is.null(coord0)) {
    stop("Could not extract coordinates for ", image_name)
  }

  dt <- as.data.table(
    coord0,
    keep.rownames = "Barcode"
  )

  nm_lower <- setNames(
    names(dt),
    tolower(names(dt))
  )

  # Array-grid candidates.
  row_col <- intersect(
    c("row", "array_row", "arrayrow"),
    names(nm_lower)
  )

  col_col <- intersect(
    c("col", "array_col", "arraycol"),
    names(nm_lower)
  )

  # Image-coordinate candidates.
  x_col <- intersect(
    c("imagecol", "x", "pxl_col_in_fullres"),
    names(nm_lower)
  )

  y_col <- intersect(
    c("imagerow", "y", "pxl_row_in_fullres"),
    names(nm_lower)
  )

  out <- data.table(
    Barcode = dt$Barcode
  )

  if (length(row_col) > 0 && length(col_col) > 0) {
    out[, ArrayRow := as.integer(
      dt[[nm_lower[row_col[1]]]]
    )]
    out[, ArrayCol := as.integer(
      dt[[nm_lower[col_col[1]]]]
    )]
  } else {
    out[, `:=`(
      ArrayRow = NA_integer_,
      ArrayCol = NA_integer_
    )]
  }

  if (length(x_col) > 0 && length(y_col) > 0) {
    out[, X := as.numeric(
      dt[[nm_lower[x_col[1]]]]
    )]
    out[, Y := as.numeric(
      dt[[nm_lower[y_col[1]]]]
    )]
  } else {

    numeric_cols <- names(dt)[
      vapply(dt, is.numeric, logical(1))
    ]

    numeric_cols <- setdiff(
      numeric_cols,
      c(
        nm_lower[row_col],
        nm_lower[col_col]
      )
    )

    if (length(numeric_cols) >= 2) {
      out[, X := as.numeric(dt[[numeric_cols[1]]])]
      out[, Y := as.numeric(dt[[numeric_cols[2]]])]
    } else {
      out[, `:=`(
        X = NA_real_,
        Y = NA_real_
      )]
    }
  }

  out
}

# Visium hex-grid neighbor offsets for Seurat/Space Ranger array row/col:
# horizontal neighbors differ by 2 columns; diagonal neighbors by row +/-1,
# col +/-1.
HEX_OFFSETS <- data.table(
  dRow = c(0L, 0L, -1L, -1L, 1L, 1L),
  dCol = c(-2L, 2L, -1L, 1L, -1L, 1L)
)

build_hex_edges <- function(dt) {

  if (
    all(is.na(dt$ArrayRow)) ||
    all(is.na(dt$ArrayCol))
  ) {
    return(NULL)
  }

  z <- copy(dt)
  z[, SpotIndex := .I]
  z[, HexKey := paste(ArrayRow, ArrayCol, sep = "_")]

  key_to_index <- setNames(
    z$SpotIndex,
    z$HexKey
  )

  edge_list <- vector(
    "list",
    nrow(HEX_OFFSETS)
  )

  for (k in seq_len(nrow(HEX_OFFSETS))) {

    target_key <- paste(
      z$ArrayRow + HEX_OFFSETS$dRow[k],
      z$ArrayCol + HEX_OFFSETS$dCol[k],
      sep = "_"
    )

    j <- unname(
      key_to_index[target_key]
    )

    keep <- !is.na(j)

    if (!any(keep)) next

    edge_list[[k]] <- data.table(
      i = z$SpotIndex[keep],
      j = as.integer(j[keep])
    )
  }

  edges <- rbindlist(
    edge_list,
    use.names = TRUE,
    fill = TRUE
  )

  if (!nrow(edges)) return(NULL)

  # Undirected unique edges.
  edges[
    ,
    `:=`(
      a = pmin(i, j),
      b = pmax(i, j)
    )
  ]

  unique(
    edges[
      a != b,
      .(i = a, j = b)
    ]
  )
}

build_knn_edges <- function(dt, k = 6L) {

  if (
    any(!is.finite(dt$X)) ||
    any(!is.finite(dt$Y))
  ) {
    return(NULL)
  }

  if (!requireNamespace("RANN", quietly = TRUE)) {
    return(NULL)
  }

  xy <- as.matrix(
    dt[, .(X, Y)]
  )

  nn <- RANN::nn2(
    data = xy,
    query = xy,
    k = min(k + 1L, nrow(xy))
  )$nn.idx

  if (ncol(nn) <= 1) return(NULL)

  nn <- nn[, -1, drop = FALSE]

  edges <- data.table(
    i = rep(
      seq_len(nrow(xy)),
      times = ncol(nn)
    ),
    j = as.integer(c(nn))
  )

  edges[
    ,
    `:=`(
      a = pmin(i, j),
      b = pmax(i, j)
    )
  ]

  unique(
    edges[
      a != b,
      .(i = a, j = b)
    ]
  )
}

classify_spots <- function(dt) {

  dt <- copy(dt)

  dt[
    ,
    SpotClass := "Other"
  ]

  dt[
    HepatocyteWeight >= MIN_DOMINANT_WEIGHT &
      HepatocyteWeight >=
        DOMINANCE_RATIO * TumorEpithelialWeight,
    SpotClass := "Host_core"
  ]

  dt[
    TumorEpithelialWeight >= MIN_DOMINANT_WEIGHT &
      TumorEpithelialWeight >=
        DOMINANCE_RATIO * HepatocyteWeight,
    SpotClass := "Tumor_core"
  ]

  dt
}

annotate_contacts <- function(dt, edges) {

  dt <- copy(dt)

  dt[
    ,
    `:=`(
      IsBoundaryAnchor = FALSE,
      BoundaryAnchorType = NA_character_
    )
  ]

  if (is.null(edges) || !nrow(edges)) {

    return(
      list(
        dt = dt,
        nContactEdges = 0L,
        nHostBoundaryAnchors = 0L,
        nTumorBoundaryAnchors = 0L
      )
    )
  }

  ci <- dt$SpotClass[edges$i]
  cj <- dt$SpotClass[edges$j]

  contact <- (
    ci == "Host_core" &
      cj == "Tumor_core"
  ) | (
    ci == "Tumor_core" &
      cj == "Host_core"
  )

  contact_edges <- edges[contact]

  if (!nrow(contact_edges)) {

    return(
      list(
        dt = dt,
        nContactEdges = 0L,
        nHostBoundaryAnchors = 0L,
        nTumorBoundaryAnchors = 0L
      )
    )
  }

  anchor_idx <- unique(
    c(
      contact_edges$i,
      contact_edges$j
    )
  )

  dt[
    anchor_idx,
    IsBoundaryAnchor := TRUE
  ]

  dt[
    IsBoundaryAnchor &
      SpotClass == "Host_core",
    BoundaryAnchorType := "Host_boundary_anchor"
  ]

  dt[
    IsBoundaryAnchor &
      SpotClass == "Tumor_core",
    BoundaryAnchorType := "Tumor_boundary_anchor"
  ]

  list(
    dt = dt,
    nContactEdges = nrow(contact_edges),
    nHostBoundaryAnchors = sum(
      dt$BoundaryAnchorType ==
        "Host_boundary_anchor",
      na.rm = TRUE
    ),
    nTumorBoundaryAnchors = sum(
      dt$BoundaryAnchorType ==
        "Tumor_boundary_anchor",
      na.rm = TRUE
    )
  )
}

# ------------------------------------------------------------------------------
# 2. Load cohort/object
# ------------------------------------------------------------------------------

manifest <- fread(MANIFEST_FILE)

hm_manifest <- manifest[
  DiseaseStatus == "HM"
]

if (nrow(hm_manifest) == 0) {
  stop("No HM sections found in manifest.")
}

message("Reading PDAC_Updated.rds ...")
t0 <- Sys.time()

obj <- readRDS(INPUT_FILE)

message(
  "Loaded in ",
  sprintf(
    "%.2f",
    as.numeric(
      difftime(
        Sys.time(),
        t0,
        units = "mins"
      )
    )
  ),
  " min."
)

rctd <- get_rctd_matrix(obj)

# ------------------------------------------------------------------------------
# 3. Section-wise independent boundary audit
# ------------------------------------------------------------------------------

spot_list <- list()
summary_list <- list()
coord_audit_list <- list()

for (i in seq_len(nrow(hm_manifest))) {

  im <- hm_manifest$ImageName[i]
  patient <- hm_manifest$PatientID[i]

  message(
    "[",
    i,
    "/",
    nrow(hm_manifest),
    "] ",
    im,
    " | ",
    patient
  )

  cells <- intersect(
    Cells(obj[[im]]),
    colnames(rctd)
  )

  if (!length(cells)) {
    warning(im, ": no RCTD spots found.")
    next
  }

  coords <- get_spatial_coordinates(
    obj,
    im
  )

  coords <- coords[
    Barcode %in% cells
  ]

  if (!nrow(coords)) {
    warning(im, ": no coordinates found.")
    next
  }

  dt <- copy(coords)

  dt[
    ,
    HepatocyteWeight :=
      as.numeric(
        rctd[
          HOST_FEATURE,
          Barcode
        ]
      )
  ]

  dt[
    ,
    TumorEpithelialWeight :=
      as.numeric(
        rctd[
          TUMOR_FEATURE,
          Barcode
        ]
      )
  ]

  dt[, ImageName := im]
  dt[, PatientID := patient]

  dt <- classify_spots(dt)

  # Prefer true Visium hex adjacency.
  edges <- build_hex_edges(dt)
  adjacency_method <- "Visium_hex_grid"

  if (is.null(edges)) {
    edges <- build_knn_edges(dt, k = 6L)
    adjacency_method <- if (is.null(edges)) {
      "Unavailable"
    } else {
      "Coordinate_6NN_fallback"
    }
  }

  contact <- annotate_contacts(
    dt,
    edges
  )

  dt <- contact$dt

  n_host <- sum(dt$SpotClass == "Host_core")
  n_tumor <- sum(dt$SpotClass == "Tumor_core")
  n_other <- sum(dt$SpotClass == "Other")

  eligible <- (
    n_host >= MIN_CORE_SPOTS &&
      n_tumor >= MIN_CORE_SPOTS &&
      contact$nContactEdges >= MIN_CONTACT_EDGES
  )

  reason <- if (eligible) {

    "Eligible"

  } else {

    fail <- character()

    if (n_host < MIN_CORE_SPOTS) {
      fail <- c(
        fail,
        paste0(
          "Host_core<",
          MIN_CORE_SPOTS
        )
      )
    }

    if (n_tumor < MIN_CORE_SPOTS) {
      fail <- c(
        fail,
        paste0(
          "Tumor_core<",
          MIN_CORE_SPOTS
        )
      )
    }

    if (
      contact$nContactEdges <
        MIN_CONTACT_EDGES
    ) {
      fail <- c(
        fail,
        paste0(
          "Contact_edges<",
          MIN_CONTACT_EDGES
        )
      )
    }

    paste(
      fail,
      collapse = "; "
    )
  }

  dt[
    ,
    BoundaryEligibleSection := eligible
  ]

  spot_list[[im]] <- dt

  summary_list[[im]] <- data.table(
    ImageName = im,
    PatientID = patient,
    nSpots = nrow(dt),

    MeanHepatocyteWeight = safe_mean(
      dt$HepatocyteWeight
    ),

    MeanTumorEpithelialWeight = safe_mean(
      dt$TumorEpithelialWeight
    ),

    nHostCore = n_host,
    FractionHostCore = n_host / nrow(dt),

    nTumorCore = n_tumor,
    FractionTumorCore = n_tumor / nrow(dt),

    nOther = n_other,
    FractionOther = n_other / nrow(dt),

    nHostTumorContactEdges =
      contact$nContactEdges,

    nHostBoundaryAnchors =
      contact$nHostBoundaryAnchors,

    nTumorBoundaryAnchors =
      contact$nTumorBoundaryAnchors,

    AdjacencyMethod = adjacency_method,

    BoundaryEligible = eligible,
    EligibilityReason = reason
  )

  coord_audit_list[[im]] <- data.table(
    ImageName = im,
    HasArrayCoordinates = any(
      is.finite(dt$ArrayRow) &
        is.finite(dt$ArrayCol)
    ),
    HasImageCoordinates = all(
      is.finite(dt$X) &
        is.finite(dt$Y)
    ),
    AdjacencyMethod = adjacency_method
  )
}

spot_all <- rbindlist(
  spot_list,
  use.names = TRUE,
  fill = TRUE
)

section_summary <- rbindlist(
  summary_list,
  use.names = TRUE,
  fill = TRUE
)

coord_audit <- rbindlist(
  coord_audit_list,
  use.names = TRUE,
  fill = TRUE
)

# Release huge object before plotting.
rm(obj, rctd)
gc()

# ------------------------------------------------------------------------------
# 4. Save tables
# ------------------------------------------------------------------------------

fwrite(
  spot_all,
  file.path(
    TABLE_DIR,
    "GSE272362_HM_RCTD_boundary_spot_labels.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  section_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_HM_boundary_eligibility_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  section_summary[
    BoundaryEligible == TRUE
  ],
  file.path(
    TABLE_DIR,
    "GSE272362_HM_boundary_eligible_sections.tsv"
  ),
  sep = "\t"
)

fwrite(
  coord_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_HM_boundary_coordinate_audit.tsv"
  ),
  sep = "\t"
)

boundary_anchors <- spot_all[
  IsBoundaryAnchor == TRUE
]

fwrite(
  boundary_anchors,
  file.path(
    TABLE_DIR,
    "GSE272362_HM_direct_boundary_anchor_spots.tsv.gz"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 5. Figures
# ------------------------------------------------------------------------------

# 5a. Discrete host/tumor classification maps.
plot_dt <- copy(spot_all)

plot_dt[
  ,
  SpotClass := factor(
    SpotClass,
    levels = c(
      "Other",
      "Host_core",
      "Tumor_core"
    )
  )
]

p_class <- ggplot(
  plot_dt,
  aes(
    x = X,
    y = Y,
    color = SpotClass
  )
) +
  geom_point(
    size = 0.35,
    alpha = 0.9
  ) +
  facet_wrap(
    ~ImageName,
    scales = "free",
    ncol = 4
  ) +
  # coord_fixed() is incompatible with facet_wrap(scales = "free").
  # Keep free per-section axes and use a square panel for display only.
  scale_color_manual(
    values = c(
      Other = "grey80",
      Host_core = "#2C7FB8",
      Tumor_core = "#D95F0E"
    ),
    name = "RCTD-defined\nspot class"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE272362 hepatic metastases: independent RCTD host/lesion classification",
    subtitle = paste0(
      "Host_core = Hepatocytes ≥ ",
      MIN_DOMINANT_WEIGHT,
      " and ≥ ",
      DOMINANCE_RATIO,
      "× Tumor Epithelial; reciprocal rule for Tumor_core."
    )
  ) +
  theme_void(base_size = 8) +
  theme(
    aspect.ratio = 1,
    strip.text = element_text(size = 7),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_HM_RCTD_host_tumor_core_maps.png"
  ),
  p_class,
  width = 12.5,
  height = 9.5,
  dpi = 320
)

# 5b. Direct contact boundary anchors.
anchor_plot_dt <- copy(spot_all)

anchor_plot_dt[
  ,
  AnchorClass := fifelse(
    BoundaryAnchorType ==
      "Host_boundary_anchor",
    "Host_boundary_anchor",
    fifelse(
      BoundaryAnchorType ==
        "Tumor_boundary_anchor",
      "Tumor_boundary_anchor",
      "Background"
    )
  )
]

anchor_plot_dt[
  ,
  AnchorClass := factor(
    AnchorClass,
    levels = c(
      "Background",
      "Host_boundary_anchor",
      "Tumor_boundary_anchor"
    )
  )
]

p_anchor <- ggplot(
  anchor_plot_dt,
  aes(
    x = X,
    y = Y,
    color = AnchorClass
  )
) +
  geom_point(
    size = 0.35,
    alpha = 0.9
  ) +
  facet_wrap(
    ~ImageName,
    scales = "free",
    ncol = 4
  ) +
  # coord_fixed() is incompatible with facet_wrap(scales = "free").
  # Keep free per-section axes and use a square panel for display only.
  scale_color_manual(
    values = c(
      Background = "grey88",
      Host_boundary_anchor = "#2C7FB8",
      Tumor_boundary_anchor = "#D95F0E"
    ),
    name = "Direct-contact\nanchor"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE272362 hepatic metastases: direct host–tumor boundary anchors",
    subtitle = "Boundary anchors are RCTD-defined Host_core and Tumor_core spots connected by direct Visium adjacency."
  ) +
  theme_void(base_size = 8) +
  theme(
    aspect.ratio = 1,
    strip.text = element_text(size = 7),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_HM_RCTD_direct_boundary_anchor_maps.png"
  ),
  p_anchor,
  width = 12.5,
  height = 9.5,
  dpi = 320
)

# 5c. Eligibility summary.
summary_long <- melt(
  section_summary,
  id.vars = c(
    "ImageName",
    "PatientID",
    "BoundaryEligible"
  ),
  measure.vars = c(
    "FractionHostCore",
    "FractionTumorCore"
  ),
  variable.name = "Metric",
  value.name = "Fraction"
)

summary_long[
  ,
  Metric := fifelse(
    Metric == "FractionHostCore",
    "Host_core",
    "Tumor_core"
  )
]

summary_long[
  ,
  ImageName := factor(
    ImageName,
    levels = section_summary$ImageName
  )
]

p_fraction <- ggplot(
  summary_long,
  aes(
    x = ImageName,
    y = Fraction,
    shape = BoundaryEligible
  )
) +
  geom_point(size = 3) +
  facet_wrap(
    ~Metric,
    nrow = 2,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = "Fraction of section spots",
    title = "GSE272362 HM host/lesion representation by section",
    subtitle = "Boundary eligibility additionally requires direct Host_core–Tumor_core spatial contacts."
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1
    ),
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_HM_boundary_core_fraction_summary.png"
  ),
  p_fraction,
  width = 9.5,
  height = 6.5,
  dpi = 320
)

# Contact edge plot.
contact_dt <- copy(section_summary)

contact_dt[
  ,
  ImageName := factor(
    ImageName,
    levels = section_summary$ImageName
  )
]

p_contact <- ggplot(
  contact_dt,
  aes(
    x = ImageName,
    y = nHostTumorContactEdges,
    shape = BoundaryEligible
  )
) +
  geom_hline(
    yintercept = MIN_CONTACT_EDGES,
    linetype = 2
  ) +
  geom_point(size = 3) +
  labs(
    x = NULL,
    y = "Direct Host_core–Tumor_core contact edges",
    title = "GSE272362 HM direct host–lesion spatial contact",
    subtitle = paste0(
      "Dashed line = technical eligibility threshold of ",
      MIN_CONTACT_EDGES,
      " direct contacts."
    )
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1
    ),
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_HM_boundary_contact_edge_summary.png"
  ),
  p_contact,
  width = 9.5,
  height = 5.2,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 6. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "GSE272362_M5_2_3_3_RCTD_boundary_eligibility_report.txt"
)

sink(report_file)

cat("GSE272362 M5.2.3.3 — RCTD-DEFINED HM HOST–LESION BOUNDARY AUDIT\n")
cat("=================================================================\n\n")

cat("INDEPENDENCE RULE\n")
cat(
  "Boundary eligibility is defined only from RCTD Hepatocytes and Tumor Epithelial cells.\n",
  "Spatial EcoTyper SEs and author compositional clusters are not used.\n\n",
  sep = ""
)

cat("SPOT CLASSIFICATION\n")
cat("MIN_DOMINANT_WEIGHT = ", MIN_DOMINANT_WEIGHT, "\n", sep = "")
cat("DOMINANCE_RATIO = ", DOMINANCE_RATIO, "\n\n", sep = "")

cat("SECTION ELIGIBILITY\n")
cat("MIN_CORE_SPOTS = ", MIN_CORE_SPOTS, "\n", sep = "")
cat("MIN_CONTACT_EDGES = ", MIN_CONTACT_EDGES, "\n\n", sep = "")

cat("SECTION SUMMARY\n")
print(section_summary)
cat("\n")

cat("ELIGIBLE SECTIONS\n")
print(
  section_summary[
    BoundaryEligible == TRUE
  ]
)
cat("\n")

cat("COORDINATE / ADJACENCY AUDIT\n")
print(coord_audit)
cat("\n")

cat("INTERPRETATION BOUNDARY\n")
cat(
  "Eligibility means that a Visium section contains both independently defined\n",
  "host-liver-rich and metastatic-lesion-rich regions with direct spatial contact.\n",
  "It does NOT imply any SE5 or SE7 result.\n\n",
  sep = ""
)

cat("NEXT STEP\n")
cat(
  "For eligible sections only, calculate signed distance from the direct\n",
  "Host_core–Tumor_core boundary and then project SE5/SE7 abundance onto that\n",
  "host-to-lesion spatial axis.\n",
  sep = ""
)

sink()

message("M5.2.3.3 complete.")
message("Report: ", report_file)
message(
  "Eligibility summary: ",
  file.path(
    TABLE_DIR,
    "GSE272362_HM_boundary_eligibility_summary.tsv"
  )
)
message(
  "Eligible sections: ",
  file.path(
    TABLE_DIR,
    "GSE272362_HM_boundary_eligible_sections.tsv"
  )
)
