#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.2c — GSE225857 signed T/PT boundary-distance gradient
#
# Script:
#   M5_2_2c_GSE225857_signed_boundary_gradient.R
#
# QUESTION
#   How do SE5 and SE7 change along the author-defined
#   paratumor -> boundary -> tumor spatial axis?
#
# Signed distance:
#   PT side:  ... -2.5 -1.5 -0.5 | +0.5 +1.5 +2.5 ... :T side
#
# Boundary distance is rebuilt directly from AuthorRegion (T/PT) and Visium
# hex-grid geometry. The pooled Interface category from M5.2.2a is NOT used.
#
# Primary abundance:
#   SET9_SE1 ... SET9_SE9  (SE-only composition)
#
# Sensitivity:
#   SET_SE1 ... SET_SE9    (official SpatialEcoTyper fractions)
#
# Biological replicate = slide/patient, not spot.
# No spot-level inferential P values are calculated.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(ggplot2)
})

set.seed(20260829)

BASE <- "./SE_metastasis"

IN_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_2a_author_regions_interface",
  "objects"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_2c_signed_boundary_gradient"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

SE_LEVELS <- paste0("SE", 1:9)
FOCUS_SE <- c("SE5", "SE7")

sample_order <- c(
  "C1_PT", "C2_PT", "C3_PT", "C4_PT",
  "L1_LM", "L2_LM"
)

MAX_PLOT_DISTANCE_STEPS <- 8L
MIN_SHELL_SPOTS <- 20L

HEX_OFFSETS <- data.table(
  dRow = c(0L, 0L, -1L, -1L, 1L, 1L),
  dCol = c(-2L, 2L, -1L, 1L, -1L, 1L)
)

safe_mean <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(mean(x, na.rm = TRUE))
}

safe_median <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
}

weighted_mean_safe <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

extract_required_metadata <- function(obj) {

  md <- as.data.table(
    obj[[]],
    keep.rownames = "Barcode"
  )

  required <- c(
    "Barcode", "SampleID", "PatientID",
    "DiseaseStatus", "TissueSite",
    "AuthorRegion", "ArrayRow", "ArrayCol",
    "SET_InferredNCells"
  )

  primary_cols <- paste0("SET9_", SE_LEVELS)
  official_cols <- paste0("SET_", SE_LEVELS)

  missing_cols <- setdiff(
    c(required, primary_cols, official_cols),
    names(md)
  )

  if (length(missing_cols) > 0) {
    stop(
      "Missing required metadata: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  md <- md[AuthorRegion %in% c("T", "PT")]
  md[, ArrayRow := as.integer(ArrayRow)]
  md[, ArrayCol := as.integer(ArrayCol)]

  md
}

build_hex_graph <- function(dt) {

  n <- nrow(dt)
  dt <- copy(dt)

  dt[, SpotIndex := .I]
  dt[, HexKey := paste(ArrayRow, ArrayCol, sep = "_")]

  key_to_index <- setNames(
    dt$SpotIndex,
    dt$HexKey
  )

  neighbor_index <- matrix(
    NA_integer_,
    nrow = n,
    ncol = nrow(HEX_OFFSETS)
  )

  for (k in seq_len(nrow(HEX_OFFSETS))) {

    neighbor_key <- paste(
      dt$ArrayRow + HEX_OFFSETS$dRow[k],
      dt$ArrayCol + HEX_OFFSETS$dCol[k],
      sep = "_"
    )

    neighbor_index[, k] <- unname(
      key_to_index[neighbor_key]
    )
  }

  opposite_count <- integer(n)
  direct_neighbor_count <- integer(n)

  for (k in seq_len(ncol(neighbor_index))) {

    j <- neighbor_index[, k]
    exists <- !is.na(j)

    direct_neighbor_count <- direct_neighbor_count +
      as.integer(exists)

    opposite <- rep(FALSE, n)

    opposite[exists] <- (
      dt$AuthorRegion[j[exists]] !=
        dt$AuthorRegion[exists]
    )

    opposite_count <- opposite_count +
      as.integer(opposite)
  }

  dt[, nDirectNeighbors := direct_neighbor_count]
  dt[, nOppositeRegionNeighbors := opposite_count]
  dt[, IsBoundarySideSpot := nOppositeRegionNeighbors > 0]

  list(
    dt = dt,
    neighbor_index = neighbor_index
  )
}

bfs_distance_to_boundary <- function(
    dt,
    neighbor_index,
    region_label
) {

  n <- nrow(dt)
  dist <- rep(NA_integer_, n)

  region_idx <- which(
    dt$AuthorRegion == region_label
  )

  sources <- region_idx[
    dt$IsBoundarySideSpot[region_idx]
  ]

  if (length(sources) == 0) {
    return(dist)
  }

  dist[sources] <- 0L

  queue <- integer(n)
  head <- 1L
  tail <- length(sources)

  queue[seq_len(tail)] <- sources

  while (head <= tail) {

    current <- queue[head]
    head <- head + 1L

    nbrs <- neighbor_index[current, ]
    nbrs <- nbrs[!is.na(nbrs)]

    if (length(nbrs) == 0) next

    nbrs <- nbrs[
      dt$AuthorRegion[nbrs] == region_label
    ]

    if (length(nbrs) == 0) next

    unseen <- unique(
      nbrs[is.na(dist[nbrs])]
    )

    if (length(unseen) == 0) next

    dist[unseen] <- dist[current] + 1L

    new_tail <- tail + length(unseen)

    queue[(tail + 1L):new_tail] <- unseen
    tail <- new_tail
  }

  dist
}

compute_signed_boundary_distance <- function(md) {

  graph <- build_hex_graph(md)

  dt <- graph$dt
  neighbor_index <- graph$neighbor_index

  dist_T <- bfs_distance_to_boundary(
    dt,
    neighbor_index,
    region_label = "T"
  )

  dist_PT <- bfs_distance_to_boundary(
    dt,
    neighbor_index,
    region_label = "PT"
  )

  dt[, DistanceSteps := fifelse(
    AuthorRegion == "T",
    dist_T,
    dist_PT
  )]

  dt[, SignedBoundaryDistance := fifelse(
    AuthorRegion == "T",
    +(DistanceSteps + 0.5),
    -(DistanceSteps + 0.5)
  )]

  dt[, BoundarySide := fifelse(
    AuthorRegion == "T",
    "Tumor_side",
    "Paratumor_side"
  )]

  dt[, DistanceAvailable := !is.na(DistanceSteps)]

  dt[
    ,
    c("SpotIndex", "HexKey") := NULL
  ]

  dt
}

make_long_abundance <- function(
    distance_dt,
    representation = c("SEonly", "Official")
) {

  representation <- match.arg(representation)

  cols <- if (representation == "SEonly") {
    paste0("SET9_", SE_LEVELS)
  } else {
    paste0("SET_", SE_LEVELS)
  }

  x <- melt(
    distance_dt,
    id.vars = c(
      "Barcode", "SampleID", "PatientID",
      "DiseaseStatus", "TissueSite",
      "AuthorRegion", "BoundarySide",
      "ArrayRow", "ArrayCol",
      "nDirectNeighbors",
      "nOppositeRegionNeighbors",
      "IsBoundarySideSpot",
      "DistanceSteps",
      "SignedBoundaryDistance",
      "DistanceAvailable",
      "SET_InferredNCells"
    ),
    measure.vars = cols,
    variable.name = "SE_column",
    value.name = "Abundance"
  )

  x[, SE := sub(
    if (representation == "SEonly") "^SET9_" else "^SET_",
    "",
    SE_column
  )]

  x[, Representation := representation]
  x[, SE_column := NULL]

  x
}

summarize_shells <- function(long_dt) {

  long_dt[
    DistanceAvailable == TRUE,
    .(
      nSpots = .N,
      SumInferredNCells = sum(
        SET_InferredNCells,
        na.rm = TRUE
      ),
      WeightedMean = weighted_mean_safe(
        Abundance,
        SET_InferredNCells
      ),
      UnweightedMean = safe_mean(Abundance),
      MedianSpotAbundance = safe_median(Abundance)
    ),
    by = .(
      SampleID,
      PatientID,
      DiseaseStatus,
      TissueSite,
      Representation,
      SE,
      AuthorRegion,
      BoundarySide,
      DistanceSteps,
      SignedBoundaryDistance
    )
  ]
}

summarize_gradient_rho <- function(shell_dt) {

  x <- shell_dt[
    nSpots >= MIN_SHELL_SPOTS &
      DistanceSteps <= MAX_PLOT_DISTANCE_STEPS
  ]

  x[
    ,
    {
      ok <- is.finite(DistanceSteps) &
        is.finite(WeightedMean)

      rho <- if (sum(ok) >= 3) {
        suppressWarnings(
          cor(
            DistanceSteps[ok],
            WeightedMean[ok],
            method = "spearman"
          )
        )
      } else {
        NA_real_
      }

      list(
        nShells = sum(ok),
        SpearmanRho_distance_vs_abundance = rho
      )
    },
    by = .(
      SampleID,
      PatientID,
      DiseaseStatus,
      Representation,
      SE,
      BoundarySide
    )
  ]
}

object_files <- file.path(
  IN_DIR,
  paste0(
    sample_order,
    "_spatial_SEdeconvoluted_authorRegion_interface.rds"
  )
)

missing_files <- object_files[
  !file.exists(object_files)
]

if (length(missing_files) > 0) {
  stop(
    "Missing M5.2.2a annotated objects:\n",
    paste(missing_files, collapse = "\n")
  )
}

distance_list <- list()
audit_list <- list()

for (i in seq_along(sample_order)) {

  s <- sample_order[i]

  message(
    "[", i, "/", length(sample_order),
    "] signed boundary distance: ", s
  )

  obj <- readRDS(object_files[i])

  md <- extract_required_metadata(obj)
  dist_dt <- compute_signed_boundary_distance(md)

  distance_list[[s]] <- dist_dt

  audit_list[[s]] <- dist_dt[
    ,
    .(
      nSpots = .N,
      nBoundarySideSpots = sum(
        IsBoundarySideSpot,
        na.rm = TRUE
      ),
      nDistanceAvailable = sum(
        DistanceAvailable,
        na.rm = TRUE
      ),
      FractionDistanceAvailable = mean(
        DistanceAvailable,
        na.rm = TRUE
      ),
      MaxDistanceSteps = if (
        all(is.na(DistanceSteps))
      ) NA_integer_ else max(
        DistanceSteps,
        na.rm = TRUE
      )
    ),
    by = .(
      SampleID,
      PatientID,
      DiseaseStatus,
      TissueSite,
      AuthorRegion,
      BoundarySide
    )
  ]

  rm(obj)
  gc()
}

distance_all <- rbindlist(
  distance_list,
  use.names = TRUE,
  fill = TRUE
)

distance_audit <- rbindlist(
  audit_list,
  use.names = TRUE,
  fill = TRUE
)

distance_all[
  ,
  SampleOrder := match(
    SampleID,
    sample_order
  )
]

distance_audit[
  ,
  SampleOrder := match(
    SampleID,
    sample_order
  )
]

setorder(
  distance_all,
  SampleOrder,
  SignedBoundaryDistance
)

long_seonly <- make_long_abundance(
  distance_all,
  representation = "SEonly"
)

long_official <- make_long_abundance(
  distance_all,
  representation = "Official"
)

long_all <- rbindlist(
  list(long_seonly, long_official),
  use.names = TRUE,
  fill = TRUE
)

shell_summary <- summarize_shells(
  long_all
)

shell_summary[
  ,
  SampleOrder := match(
    SampleID,
    sample_order
  )
]

setorder(
  shell_summary,
  Representation,
  SampleOrder,
  SE,
  SignedBoundaryDistance
)

gradient_rho <- summarize_gradient_rho(
  shell_summary
)

gradient_rho[
  ,
  SampleOrder := match(
    SampleID,
    sample_order
  )
]

setorder(
  gradient_rho,
  Representation,
  SampleOrder,
  SE,
  BoundarySide
)

gradient_rho_status <- gradient_rho[
  ,
  .(
    nSlides = sum(
      is.finite(
        SpearmanRho_distance_vs_abundance
      )
    ),
    MedianRho = safe_median(
      SpearmanRho_distance_vs_abundance
    ),
    MeanRho = safe_mean(
      SpearmanRho_distance_vs_abundance
    )
  ),
  by = .(
    Representation,
    SE,
    DiseaseStatus,
    BoundarySide
  )
]

status_shell_summary <- shell_summary[
  nSpots >= MIN_SHELL_SPOTS,
  .(
    nSlides = .N,
    MedianSlideWeightedMean = safe_median(
      WeightedMean
    ),
    MeanSlideWeightedMean = safe_mean(
      WeightedMean
    ),
    MinSlideWeightedMean = min(
      WeightedMean,
      na.rm = TRUE
    ),
    MaxSlideWeightedMean = max(
      WeightedMean,
      na.rm = TRUE
    )
  ),
  by = .(
    Representation,
    SE,
    DiseaseStatus,
    AuthorRegion,
    BoundarySide,
    DistanceSteps,
    SignedBoundaryDistance
  )
]

fwrite(
  distance_audit,
  file.path(
    TABLE_DIR,
    "GSE225857_signed_boundary_distance_audit.tsv"
  ),
  sep = "\t"
)

distance_geometry <- distance_all[
  ,
  .(
    Barcode,
    SampleID,
    PatientID,
    DiseaseStatus,
    TissueSite,
    AuthorRegion,
    BoundarySide,
    ArrayRow,
    ArrayCol,
    nDirectNeighbors,
    nOppositeRegionNeighbors,
    IsBoundarySideSpot,
    DistanceSteps,
    SignedBoundaryDistance,
    DistanceAvailable
  )
]

fwrite(
  distance_geometry,
  file.path(
    TABLE_DIR,
    "GSE225857_spot_signed_boundary_distance.tsv.gz"
  ),
  sep = "\t"
)

fwrite(
  shell_summary,
  file.path(
    TABLE_DIR,
    "GSE225857_SE_signed_distance_shell_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  status_shell_summary,
  file.path(
    TABLE_DIR,
    "GSE225857_SE_signed_distance_status_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  gradient_rho,
  file.path(
    TABLE_DIR,
    "GSE225857_SE_side_gradient_rho.tsv"
  ),
  sep = "\t"
)

fwrite(
  gradient_rho_status,
  file.path(
    TABLE_DIR,
    "GSE225857_SE_side_gradient_rho_status_summary.tsv"
  ),
  sep = "\t"
)

plot_shell <- shell_summary[
  Representation == "SEonly" &
    nSpots >= MIN_SHELL_SPOTS &
    DistanceSteps <= MAX_PLOT_DISTANCE_STEPS
]

plot_shell[
  ,
  SampleID := factor(
    SampleID,
    levels = sample_order
  )
]

plot_shell[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = c("PT", "LM")
  )
]

focus_plot <- plot_shell[
  SE %in% FOCUS_SE
]

focus_plot[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_focus_slides <- ggplot(
  focus_plot,
  aes(
    x = SignedBoundaryDistance,
    y = WeightedMean,
    group = SampleID
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2
  ) +
  geom_line(
    aes(linetype = DiseaseStatus),
    linewidth = 0.8,
    alpha = 0.85
  ) +
  geom_point(
    aes(shape = SampleID),
    size = 2.2
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    x = "Signed hex-grid distance from T/PT boundary\nParatumor <- 0 -> Tumor",
    y = "Cell-number-weighted SE-only composition",
    title = "GSE225857 SE5 / SE7 across the paratumor-to-tumor boundary",
    subtitle = paste0(
      "Each line is one slide; -0.5 = PT boundary side, +0.5 = T boundary side. ",
      "Shells with <",
      MIN_SHELL_SPOTS,
      " spots are not plotted."
    )
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_SE5_SE7_signed_boundary_curves_by_slide.png"
  ),
  p_focus_slides,
  width = 10.0,
  height = 5.2,
  dpi = 320
)

status_focus <- status_shell_summary[
  Representation == "SEonly" &
    SE %in% FOCUS_SE &
    DistanceSteps <= MAX_PLOT_DISTANCE_STEPS
]

status_focus[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = c("PT", "LM")
  )
]

status_focus[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_focus_status <- ggplot(
  status_focus,
  aes(
    x = SignedBoundaryDistance,
    y = MedianSlideWeightedMean,
    linetype = DiseaseStatus,
    group = DiseaseStatus
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2
  ) +
  geom_line(linewidth = 1) +
  geom_point(
    aes(shape = DiseaseStatus),
    size = 2.5
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    x = "Signed hex-grid distance from T/PT boundary\nParatumor <- 0 -> Tumor",
    y = "Median slide-level weighted SE-only composition",
    title = "GSE225857 SE5 / SE7 boundary gradients: primary CRC vs liver metastasis",
    subtitle = "Status-level curves summarize slide-level shell means; descriptive only."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_SE5_SE7_signed_boundary_status_median.png"
  ),
  p_focus_status,
  width = 9.5,
  height = 5.0,
  dpi = 320
)

lm_focus <- focus_plot[
  DiseaseStatus == "LM"
]

p_lm <- ggplot(
  lm_focus,
  aes(
    x = SignedBoundaryDistance,
    y = WeightedMean,
    group = SampleID
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2
  ) +
  geom_line(
    aes(linetype = SampleID),
    linewidth = 0.95
  ) +
  geom_point(
    aes(shape = SampleID),
    size = 2.4
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    x = "Signed hex-grid distance from liver-paratumor / metastatic-tumor boundary",
    y = "Cell-number-weighted SE-only composition",
    title = "GSE225857 liver metastases: SE5 / SE7 host-to-lesion boundary gradients",
    subtitle = "L1 and L2 shown separately; descriptive only."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_LM_SE5_SE7_signed_boundary_curves.png"
  ),
  p_lm,
  width = 9.5,
  height = 5.0,
  dpi = 320
)

all9_status <- status_shell_summary[
  Representation == "SEonly" &
    DistanceSteps <= MAX_PLOT_DISTANCE_STEPS
]

all9_status[
  ,
  SE := factor(
    SE,
    levels = rev(SE_LEVELS)
  )
]

all9_status[
  ,
  DiseaseStatus := factor(
    DiseaseStatus,
    levels = c("PT", "LM")
  )
]

p_all9 <- ggplot(
  all9_status,
  aes(
    x = SignedBoundaryDistance,
    y = SE,
    fill = MedianSlideWeightedMean
  )
) +
  geom_tile() +
  geom_vline(
    xintercept = 0,
    linewidth = 0.5
  ) +
  facet_wrap(
    ~DiseaseStatus,
    ncol = 1
  ) +
  scale_fill_viridis_c(
    option = "C",
    name = "Median\nSE-only\ncomposition"
  ) +
  labs(
    x = "Signed hex-grid distance from T/PT boundary\nParatumor <- 0 -> Tumor",
    y = NULL,
    title = "GSE225857 All-9-SE boundary landscape",
    subtitle = "Median of slide-level, cell-number-weighted shell means."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_All9SE_signed_boundary_landscape_by_status.png"
  ),
  p_all9,
  width = 10.0,
  height = 7.8,
  dpi = 320
)

rho_focus <- gradient_rho[
  Representation == "SEonly" &
    SE %in% FOCUS_SE
]

rho_focus[
  ,
  SampleID := factor(
    SampleID,
    levels = sample_order
  )
]

rho_focus[
  ,
  BoundarySide := factor(
    BoundarySide,
    levels = c(
      "Paratumor_side",
      "Tumor_side"
    )
  )
]

rho_focus[
  ,
  SE := factor(
    SE,
    levels = FOCUS_SE
  )
]

p_rho <- ggplot(
  rho_focus,
  aes(
    x = BoundarySide,
    y = SpearmanRho_distance_vs_abundance
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(
    aes(shape = SampleID),
    size = 3,
    position = position_jitter(
      width = 0.06,
      height = 0
    )
  ) +
  facet_wrap(
    ~SE,
    nrow = 1
  ) +
  labs(
    x = NULL,
    y = "Spearman rho: distance from boundary vs SE abundance",
    title = "GSE225857 SE5 / SE7 side-specific boundary gradients",
    subtitle = "rho < 0 indicates relatively boundary-high abundance on that side."
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE225857_SE5_SE7_side_gradient_rho.png"
  ),
  p_rho,
  width = 9.2,
  height = 4.8,
  dpi = 320
)

report_file <- file.path(
  REPORT_DIR,
  "GSE225857_M5_2_2c_signed_boundary_gradient_report.txt"
)

sink(report_file)

cat("GSE225857 M5.2.2c — SIGNED T/PT BOUNDARY-DISTANCE GRADIENT\n")
cat("================================================================\n\n")

cat("SPATIAL AXIS\n")
cat("Negative signed distance = author-defined paratumor side.\n")
cat("Positive signed distance = author-defined tumor side.\n")
cat("Boundary-side spots are -0.5 (PT side) and +0.5 (T side).\n")
cat("Distance is measured in direct Visium hex-grid steps.\n\n")

cat("METHOD NOTE\n")
cat(
  "The pooled Interface category from M5.2.2a is NOT used. Boundary distance\n",
  "is rebuilt directly from author T/PT labels and Visium geometry.\n\n",
  sep = ""
)

cat("DESIGN BOUNDARIES\n")
cat("- Biological replicate = slide/patient, not spot.\n")
cat("- Primary abundance = SE-only composition (SET9_SE1-SE9).\n")
cat("- Official SpatialEcoTyper fractions are retained as sensitivity output.\n")
cat("- No spot-level inferential P values are calculated.\n")
cat("- Status summaries are descriptive: 4 primary CRC vs 2 LM slides.\n")
cat("- Full distance values are retained in tables.\n")
cat("- Plots use <=", MAX_PLOT_DISTANCE_STEPS, " hex steps from boundary.\n")
cat("- Shells with <", MIN_SHELL_SPOTS, " spots are excluded from plots/rho.\n\n")

cat("DISTANCE AUDIT\n")
print(distance_audit)
cat("\n")

cat("SE5 / SE7 SIDE-SPECIFIC GRADIENT RHO — SLIDE LEVEL\n")
print(
  gradient_rho[
    Representation == "SEonly" &
      SE %in% FOCUS_SE,
    .(
      SampleID,
      DiseaseStatus,
      SE,
      BoundarySide,
      nShells,
      SpearmanRho_distance_vs_abundance
    )
  ]
)
cat("\n")

cat("SE5 / SE7 SIDE-SPECIFIC GRADIENT RHO — STATUS SUMMARY\n")
print(
  gradient_rho_status[
    Representation == "SEonly" &
      SE %in% FOCUS_SE
  ]
)
cat("\n")

cat("INTERPRETIVE GUIDE\n")
cat(
  "rho < 0: abundance is relatively high near the boundary and decreases\n",
  "when moving farther into that side.\n",
  "rho > 0: abundance increases away from the boundary toward region interior.\n\n",
  sep = ""
)

cat("KEY M5 QUESTIONS\n")
cat(
  "SE5: Does liver paratumor -> boundary -> metastatic tumor show a coherent\n",
  "      host-to-lesion gradient?\n",
  "SE7: Does SE7 show a local boundary-associated pattern in LM despite the\n",
  "      near-zero whole T-minus-PT contrast in M5.2.2b?\n\n",
  sep = ""
)

cat("KEY OUTPUTS\n")
cat("GSE225857_spot_signed_boundary_distance.tsv.gz\n")
cat("GSE225857_SE_signed_distance_shell_summary.tsv\n")
cat("GSE225857_SE_side_gradient_rho.tsv\n")
cat("GSE225857_LM_SE5_SE7_signed_boundary_curves.png\n")
cat("GSE225857_All9SE_signed_boundary_landscape_by_status.png\n")

sink()

message("M5.2.2c complete.")
message("Report: ", report_file)
message(
  "LM focus plot: ",
  file.path(
    PLOT_DIR,
    "GSE225857_LM_SE5_SE7_signed_boundary_curves.png"
  )
)
