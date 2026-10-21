#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.2a — GSE225857 author spatial-region reconstruction + interface definition
# REVISION: SeuratObject v5 LayerData compatibility; unused RunUMAP removed
#
# Script:
#   M5_2_2a_GSE225857_author_regions_interface.R
#
# PURPOSE
#   Build an SE-independent spatial coordinate system before testing SE5/SE7:
#
#     Author_T_core  ->  Interface  ->  Author_PT_core
#
#   The T/PT labels are reproduced from the original GSE225857 author code.
#   IMPORTANT: T/PT are kept as the AUTHORS' literal labels in this step.
#   We do NOT yet rename PT as "peritumor", "adjacent", etc. until marker/H&E
#   validation confirms its biological meaning in each slide.
#
# AUTHOR PIPELINE REPRODUCED
#   - nFeature_Spatial > 200
#   - SCTransform
#   - PCA
#   - FindNeighbors(dims = 1:30)
#   - FindClusters(sample-specific resolution)
#   - Author cluster -> T/PT mapping
#
# DESIGN NOTE
#   Clustering is reconstructed from the pre-filter spatial objects using the
#   author's pipeline, rather than from SE scores. Therefore the region system
#   is independent of Spatial EcoTyper and avoids circular SE-defined regions.
#
#   Because Seurat/SCTransform versions can alter cluster numbering slightly,
#   author T/PT labels MUST be considered provisional until the output cluster,
#   marker and H&E audit is reviewed.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(ggplot2)
  library(Matrix)
})

set.seed(20260829)
options(future.globals.maxSize = 4 * 1024^3)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

STD_DIR <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE225857"
)

MANIFEST_FILE <- file.path(
  STD_DIR, "manifest", "GSE225857_spatial_manifest.tsv"
)

RAW_OBJ_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_0_object_QC", "objects"
)

SE_OBJ_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_1_SE_deconvolution_landscape", "objects"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE225857",
  "M5_2_2a_author_regions_interface"
)

OBJ_DIR <- file.path(OUT_DIR, "objects")
TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
CLUSTER_PLOT_DIR <- file.path(PLOT_DIR, "01_clusters")
REGION_PLOT_DIR <- file.path(PLOT_DIR, "02_author_regions")
INTERFACE_PLOT_DIR <- file.path(PLOT_DIR, "03_interface")
MARKER_PLOT_DIR <- file.path(PLOT_DIR, "04_marker_validation")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(
  OBJ_DIR, TABLE_DIR, PLOT_DIR,
  CLUSTER_PLOT_DIR, REGION_PLOT_DIR,
  INTERFACE_PLOT_DIR, MARKER_PLOT_DIR,
  REPORT_DIR
)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (!file.exists(MANIFEST_FILE)) stop("Missing manifest: ", MANIFEST_FILE)

# ------------------------------------------------------------------------------
# 1. Frozen author settings
# ------------------------------------------------------------------------------

author_settings <- data.table(
  SampleID = c(
    "C1_PT", "C2_PT", "C3_PT",
    "C4_PT", "L1_LM", "L2_LM"
  ),
  AuthorObject = c(
    "p0928s1", "p0928s2", "p0928s3",
    "p1129s3", "p1125s3b2", "p1125s4b2"
  ),
  Resolution = c(0.5, 0.3, 0.3, 0.3, 0.2, 0.3),
  RuleListedClusters = c(
    "0,7",
    "0,3,5,6",
    "3,4",
    "4",
    "0,2,5",
    "1,4"
  ),
  RuleListedLabel = c(
    "PT", "T", "PT", "T", "T", "PT"
  ),
  RuleElseLabel = c(
    "T", "PT", "T", "PT", "PT", "T"
  )
)

sample_order <- author_settings$SampleID

fwrite(
  author_settings,
  file.path(TABLE_DIR, "GSE225857_author_region_rules.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------------------------

safe_mean <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  as.numeric(mean(x, na.rm = TRUE))
}

parse_cluster_list <- function(x) {
  strsplit(x, ",", fixed = TRUE)[[1]]
}

apply_author_rule <- function(cluster_vec, listed, listed_label, else_label) {
  cl <- as.character(cluster_vec)
  ifelse(cl %in% listed, listed_label, else_label)
}

HEX_OFFSETS <- data.table(
  dRow = c(0L, 0L, -1L, -1L, 1L, 1L),
  dCol = c(-2L, 2L, -1L, 1L, -1L, 1L)
)

read_coords <- function(spatial_dir_relative) {

  f <- file.path(
    STD_DIR,
    spatial_dir_relative,
    "tissue_positions_list.csv"
  )

  if (!file.exists(f)) stop("Missing spatial coordinate file: ", f)

  x <- fread(
    f,
    header = FALSE,
    sep = ",",
    showProgress = FALSE
  )

  if (ncol(x) < 6) stop("Coordinate file has <6 columns: ", f)

  x <- x[, 1:6]
  setnames(
    x,
    c(
      "Barcode", "InTissue",
      "ArrayRow", "ArrayCol",
      "ImageRow", "ImageCol"
    )
  )

  if (
    nrow(x) > 0 &&
    tolower(as.character(x$Barcode[1])) %in% c("barcode", "barcodes")
  ) {
    x <- x[-1]
  }

  x[, ArrayRow := as.integer(ArrayRow)]
  x[, ArrayCol := as.integer(ArrayCol)]
  x[, ImageRow := as.numeric(ImageRow)]
  x[, ImageCol := as.numeric(ImageCol)]

  x
}

define_interface <- function(coord_region) {

  x <- copy(coord_region)
  x[, Key := paste(ArrayRow, ArrayCol, sep = "_")]

  region_lookup <- setNames(
    as.character(x$AuthorRegion),
    x$Key
  )

  opposite_neighbor_count <- integer(nrow(x))
  neighbor_count <- integer(nrow(x))

  for (k in seq_len(nrow(HEX_OFFSETS))) {

    nkey <- paste(
      x$ArrayRow + HEX_OFFSETS$dRow[k],
      x$ArrayCol + HEX_OFFSETS$dCol[k],
      sep = "_"
    )

    nregion <- unname(region_lookup[nkey])

    exists_neighbor <- !is.na(nregion)
    neighbor_count <- neighbor_count + as.integer(exists_neighbor)

    opposite_neighbor_count <- opposite_neighbor_count +
      as.integer(
        exists_neighbor &
          !is.na(x$AuthorRegion) &
          nregion != as.character(x$AuthorRegion)
      )
  }

  x[, nDirectNeighbors := neighbor_count]
  x[, nOppositeRegionNeighbors := opposite_neighbor_count]
  x[, IsInterface := nOppositeRegionNeighbors > 0]

  x[, SpatialBand := fifelse(
    IsInterface,
    "Interface",
    fifelse(
      AuthorRegion == "T",
      "Author_T_core",
      fifelse(
        AuthorRegion == "PT",
        "Author_PT_core",
        NA_character_
      )
    )
  )]

  x[, Key := NULL]
  x
}

# ------------------------------------------------------------------------------
# 3. Manifest
# ------------------------------------------------------------------------------

manifest <- fread(MANIFEST_FILE)
manifest <- manifest[Complete == TRUE]

manifest <- merge(
  manifest,
  author_settings,
  by = "SampleID",
  all.x = TRUE,
  sort = FALSE
)

manifest[, SampleOrder := match(SampleID, sample_order)]
setorder(manifest, SampleOrder)

if (any(is.na(manifest$Resolution))) {
  stop("Author settings are missing for one or more samples.")
}

# ------------------------------------------------------------------------------
# 4. Per-slide reconstruction
# ------------------------------------------------------------------------------

cluster_audit_list <- list()
region_count_list <- list()
marker_summary_list <- list()
spot_region_list <- list()
plot_status_list <- list()

markers_requested <- c(
  "EPCAM", "ALB", "COL1A1",
  "PTPRC", "CD3D", "CD14"
)

for (i in seq_len(nrow(manifest))) {

  s <- manifest$SampleID[i]

  message(
    "\n[", i, "/", nrow(manifest), "] ",
    s,
    " | author object=", manifest$AuthorObject[i],
    " | resolution=", manifest$Resolution[i]
  )

  raw_file <- file.path(
    RAW_OBJ_DIR,
    paste0(s, "_spatial_raw_inTissue.rds")
  )

  se_file <- file.path(
    SE_OBJ_DIR,
    paste0(s, "_spatial_SEdeconvoluted.rds")
  )

  if (!file.exists(raw_file)) stop("Missing raw object: ", raw_file)
  if (!file.exists(se_file)) stop("Missing SE object: ", se_file)

  obj <- readRDS(raw_file)

  DefaultAssay(obj) <- "Spatial"

  obj <- subset(
    obj,
    subset = nFeature_Spatial > 200
  )

  obj <- SCTransform(
    obj,
    assay = "Spatial",
    verbose = FALSE
  )

  obj <- RunPCA(
    obj,
    assay = "SCT",
    npcs = 50,
    verbose = FALSE
  )

  obj <- FindNeighbors(
    obj,
    reduction = "pca",
    dims = 1:30,
    verbose = FALSE
  )

  obj <- FindClusters(
    obj,
    resolution = manifest$Resolution[i],
    random.seed = 20260829,
    verbose = FALSE
  )

  clusters <- as.character(Idents(obj))
  names(clusters) <- colnames(obj)

  listed <- parse_cluster_list(
    manifest$RuleListedClusters[i]
  )

  author_region <- apply_author_rule(
    cluster_vec = clusters,
    listed = listed,
    listed_label = manifest$RuleListedLabel[i],
    else_label = manifest$RuleElseLabel[i]
  )

  names(author_region) <- names(clusters)

  obj$AuthorCluster <- clusters
  obj$AuthorRegion <- author_region

  cluster_tab <- as.data.table(
    table(
      Cluster = clusters,
      AuthorRegion = author_region
    )
  )

  cluster_tab <- cluster_tab[N > 0]
  cluster_tab[, SampleID := s]
  cluster_tab[, AuthorObject := manifest$AuthorObject[i]]
  cluster_tab[, Resolution := manifest$Resolution[i]]

  cluster_audit_list[[s]] <- cluster_tab

  coord <- read_coords(
    manifest$SpatialDir[i]
  )

  coord <- coord[
    Barcode %in% colnames(obj)
  ]

  reg <- data.table(
    Barcode = names(author_region),
    AuthorCluster = clusters,
    AuthorRegion = author_region
  )

  coord_reg <- merge(
    coord,
    reg,
    by = "Barcode",
    all.x = TRUE,
    sort = FALSE
  )

  coord_reg <- define_interface(coord_reg)

  coord_reg[, SampleID := s]
  coord_reg[, PatientID := manifest$PatientID[i]]
  coord_reg[, DiseaseStatus := manifest$DiseaseStatus[i]]
  coord_reg[, TissueSite := manifest$TissueSite[i]]

  spot_region_list[[s]] <- coord_reg

  region_count_list[[s]] <- coord_reg[
    ,
    .(
      nSpots = .N,
      Fraction = .N / nrow(coord_reg)
    ),
    by = .(
      SampleID,
      DiseaseStatus,
      AuthorRegion,
      SpatialBand
    )
  ]

  available_markers <- intersect(
    markers_requested,
    rownames(obj)
  )

  if (length(available_markers) > 0) {

    expr <- SeuratObject::LayerData(
      object = obj,
      assay = "SCT",
      layer = "data"
    )

    marker_dt <- as.data.table(
      as.matrix(expr[available_markers, , drop = FALSE]),
      keep.rownames = "Gene"
    )

    marker_long <- melt(
      marker_dt,
      id.vars = "Gene",
      variable.name = "Barcode",
      value.name = "Expression"
    )

    marker_long <- merge(
      marker_long,
      coord_reg[, .(
        Barcode,
        AuthorRegion,
        SpatialBand
      )],
      by = "Barcode",
      all.x = TRUE,
      sort = FALSE
    )

    marker_summary <- marker_long[
      ,
      .(
        MeanExpression = safe_mean(Expression),
        MedianExpression = as.numeric(
          median(Expression, na.rm = TRUE)
        )
      ),
      by = .(
        Gene,
        AuthorRegion,
        SpatialBand
      )
    ]

    marker_summary[, SampleID := s]
    marker_summary_list[[s]] <- marker_summary
  }

  se_obj <- readRDS(se_file)

  transfer <- coord_reg[
    Barcode %in% colnames(se_obj),
    .(
      Barcode,
      AuthorCluster,
      AuthorRegion,
      SpatialBand,
      IsInterface,
      nDirectNeighbors,
      nOppositeRegionNeighbors,
      ArrayRow,
      ArrayCol,
      ImageRow,
      ImageCol
    )
  ]

  transfer_df <- as.data.frame(transfer)
  rownames(transfer_df) <- transfer_df$Barcode
  transfer_df$Barcode <- NULL

  se_obj <- AddMetaData(
    se_obj,
    metadata = transfer_df
  )

  saveRDS(
    se_obj,
    file.path(
      OBJ_DIR,
      paste0(
        s,
        "_spatial_SEdeconvoluted_authorRegion_interface.rds"
      )
    ),
    compress = FALSE
  )

  cluster_ok <- tryCatch({

    p <- SpatialDimPlot(
      obj,
      group.by = "AuthorCluster",
      images = "slice",
      pt.size.factor = 1.6,
      label = TRUE,
      label.size = 3
    ) +
      ggtitle(
        paste0(
          s,
          " — reconstructed spatial clusters"
        )
      )

    ggsave(
      file.path(
        CLUSTER_PLOT_DIR,
        paste0(s, "_reconstructed_clusters.png")
      ),
      p,
      width = 6.2,
      height = 5.4,
      dpi = 300
    )

    TRUE

  }, error = function(e) {
    warning(s, ": cluster plot failed: ", conditionMessage(e))
    FALSE
  })

  region_ok <- tryCatch({

    p <- SpatialDimPlot(
      obj,
      group.by = "AuthorRegion",
      images = "slice",
      pt.size.factor = 1.7
    ) +
      ggtitle(
        paste0(
          s,
          " — author T/PT region reconstruction"
        )
      )

    ggsave(
      file.path(
        REGION_PLOT_DIR,
        paste0(s, "_author_T_PT_regions.png")
      ),
      p,
      width = 6.2,
      height = 5.4,
      dpi = 300
    )

    TRUE

  }, error = function(e) {
    warning(s, ": region plot failed: ", conditionMessage(e))
    FALSE
  })

  interface_ok <- tryCatch({

    p <- SpatialDimPlot(
      se_obj,
      group.by = "SpatialBand",
      images = "slice",
      pt.size.factor = 1.7
    ) +
      ggtitle(
        paste0(
          s,
          " — independent spatial bands"
        )
      )

    ggsave(
      file.path(
        INTERFACE_PLOT_DIR,
        paste0(s, "_Tcore_interface_PTcore.png")
      ),
      p,
      width = 6.2,
      height = 5.4,
      dpi = 300
    )

    TRUE

  }, error = function(e) {
    warning(s, ": interface plot failed: ", conditionMessage(e))
    FALSE
  })

  marker_ok <- FALSE

  if (length(available_markers) > 0) {

    marker_ok <- tryCatch({

      p <- SpatialFeaturePlot(
        obj,
        features = available_markers,
        images = "slice",
        pt.size.factor = 1.4,
        ncol = 3
      )

      ggsave(
        file.path(
          MARKER_PLOT_DIR,
          paste0(s, "_marker_validation.png")
        ),
        p,
        width = 11.0,
        height = 7.0,
        dpi = 300
      )

      TRUE

    }, error = function(e) {
      warning(s, ": marker plot failed: ", conditionMessage(e))
      FALSE
    })
  }

  plot_status_list[[s]] <- data.table(
    SampleID = s,
    ClusterPlot = cluster_ok,
    RegionPlot = region_ok,
    InterfacePlot = interface_ok,
    MarkerPlot = marker_ok
  )

  saveRDS(
    obj,
    file.path(
      OBJ_DIR,
      paste0(s, "_authorLike_spatial_clustering.rds")
    ),
    compress = FALSE
  )

  rm(obj, se_obj)
  gc()
}

# ------------------------------------------------------------------------------
# 5. Combine outputs
# ------------------------------------------------------------------------------

cluster_audit <- rbindlist(
  cluster_audit_list,
  use.names = TRUE,
  fill = TRUE
)

region_counts <- rbindlist(
  region_count_list,
  use.names = TRUE,
  fill = TRUE
)

spot_regions <- rbindlist(
  spot_region_list,
  use.names = TRUE,
  fill = TRUE
)

marker_summary <- if (length(marker_summary_list) > 0) {
  rbindlist(
    marker_summary_list,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

plot_status <- rbindlist(
  plot_status_list,
  use.names = TRUE,
  fill = TRUE
)

for (dt in list(
  cluster_audit,
  region_counts,
  spot_regions,
  marker_summary,
  plot_status
)) {
  if ("SampleID" %in% names(dt)) {
    dt[, SampleOrder := match(SampleID, sample_order)]
    setorder(dt, SampleOrder)
  }
}

fwrite(
  cluster_audit,
  file.path(
    TABLE_DIR,
    "GSE225857_reconstructed_cluster_author_region_audit.tsv"
  ),
  sep = "\t"
)

fwrite(
  region_counts,
  file.path(
    TABLE_DIR,
    "GSE225857_author_region_interface_counts.tsv"
  ),
  sep = "\t"
)

fwrite(
  spot_regions,
  file.path(
    TABLE_DIR,
    "GSE225857_spot_author_region_interface.tsv.gz"
  ),
  sep = "\t"
)

if (nrow(marker_summary) > 0) {
  fwrite(
    marker_summary,
    file.path(
      TABLE_DIR,
      "GSE225857_author_region_marker_validation_summary.tsv"
    ),
    sep = "\t"
  )
}

fwrite(
  plot_status,
  file.path(
    TABLE_DIR,
    "GSE225857_author_region_plot_status.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 6. Dataset-level interface summary
# ------------------------------------------------------------------------------

band_summary <- region_counts[
  ,
  .(
    nSpots = sum(nSpots)
  ),
  by = .(
    SampleID,
    DiseaseStatus,
    SpatialBand
  )
]

band_summary[
  ,
  Fraction := nSpots / sum(nSpots),
  by = SampleID
]

band_summary[, SampleOrder := match(SampleID, sample_order)]
setorder(band_summary, SampleOrder)

fwrite(
  band_summary,
  file.path(
    TABLE_DIR,
    "GSE225857_spatial_band_summary.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 7. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "GSE225857_M5_2_2a_author_regions_interface_report.txt"
)

sink(report_file)

cat("GSE225857 M5.2.2a — AUTHOR REGION RECONSTRUCTION + INTERFACE\n")
cat("============================================================\n\n")

cat("PURPOSE\n")
cat(
  "Create an SE-independent spatial coordinate system before testing SE5/SE7.\n",
  "The literal author labels T/PT are preserved without imposing a biological\n",
  "interpretation at this step.\n\n",
  sep = ""
)

cat("AUTHOR SETTINGS\n")
print(author_settings)
cat("\n")

cat("RECONSTRUCTED CLUSTER / AUTHOR REGION AUDIT\n")
print(cluster_audit)
cat("\n")

cat("SPATIAL BAND COUNTS\n")
print(band_summary)
cat("\n")

if (nrow(marker_summary) > 0) {
  cat("MARKER VALIDATION SUMMARY\n")
  print(marker_summary)
  cat("\n")
}

cat("METHOD BOUNDARIES\n")
cat("- Regions were reconstructed without using SE1-SE9 values.\n")
cat("- Interface spots are those with >=1 direct hex-grid neighbor carrying the\n")
cat("  opposite author T/PT label.\n")
cat("- Non-interface T spots are Author_T_core.\n")
cat("- Non-interface PT spots are Author_PT_core.\n")
cat("- Cluster numbering can vary across Seurat/SCTransform versions, so the\n")
cat("  author T/PT reconstruction remains provisional until cluster maps, H&E\n")
cat("  overlays and marker patterns are visually reviewed.\n")
cat("- No SE5/SE7 regional enrichment test is performed in this script.\n\n")

cat("NEXT DECISION\n")
cat(
  "After validating the T/PT region reconstruction, freeze the biological\n",
  "interpretation of Author_T and Author_PT and then proceed to M5.2.2b:\n",
  "SE5/SE7 enrichment across Author_T_core -> Interface -> Author_PT_core.\n",
  sep = ""
)

sink()

message("M5.2.2a complete.")
message("Report: ", report_file)
message("Cluster audit: ",
        file.path(TABLE_DIR, "GSE225857_reconstructed_cluster_author_region_audit.tsv"))
message("Band summary: ",
        file.path(TABLE_DIR, "GSE225857_spatial_band_summary.tsv"))
message("Plots: ", PLOT_DIR)
