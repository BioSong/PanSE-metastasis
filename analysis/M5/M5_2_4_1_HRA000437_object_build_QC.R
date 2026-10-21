#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.4.1 — HRA000437 standardized spatial object construction + minimal QC
#
# Script:
#   M5_2_4_1_HRA000437_object_build_QC.R
#
# INPUT
#   ./SE_metastasis/data/source/01_panCancer_LM/spatial/HRA000437/
#     HCC-1N.tar.gz ... HCC-4T.tar.gz
#
# STANDARDIZED OUTPUT
#   ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/HRA000437/
#     HCC-1N.rds
#     HCC-1L.rds
#     HCC-1T.rds
#     ...
#     HCC-4T.rds
#
# DESIGN
#   N = Adjacent liver
#   L = Leading Edge
#   T = Primary Tumor
#
# ROLE IN M5.2
#   HRA000437 is a focused contextual test of the GSE272362 spatial result.
#   This step ONLY constructs standardized Seurat spatial objects and performs
#   minimal QC. Spatial EcoTyper / SE analyses begin in the next step.
#
# IMPORTANT
#   - One RDS per sample; no additional SampleID subfolders.
#   - Raw archives remain untouched in source/.
#   - Temporary extraction folders are deleted after each sample.
#   - No aggressive QC filtering is applied here.
#   - Objects are built from the filtered 10x feature-barcode matrix and spatial
#     image/coordinate files. QC distributions are reported for later review.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(ggplot2)
})

cat("\n============================================================\n")
cat("Running M5.2.4.1 — HRA000437 object construction + minimal QC\n")
cat("============================================================\n\n")

# ==============================================================================
# 0. Paths / settings
# ==============================================================================

BASE <- "./SE_metastasis"

SOURCE_DIR <- file.path(
  BASE,
  "data", "source", "01_panCancer_LM",
  "spatial", "HRA000437"
)

STANDARDIZED_DIR <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "HRA000437"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "HRA000437",
  "M5_2_4_1_object_build_QC"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(STANDARDIZED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

OVERWRITE_RDS <- TRUE

# No hard filtering at this stage.
# These are only reference lines in the QC plot, matching the earlier minimal
# spatial QC convention used in M5.2.
QC_REFERENCE_NCOUNT  <- 500
QC_REFERENCE_NFEATURE <- 200

EXPECTED_SAMPLES <- as.vector(
  outer(
    paste0("HCC-", 1:4),
    c("N", "L", "T"),
    paste0
  )
)

# reorder patient-wise N -> L -> T
EXPECTED_SAMPLES <- unlist(
  lapply(
    paste0("HCC-", 1:4),
    function(p) paste0(p, c("N", "L", "T"))
  )
)

# ==============================================================================
# 1. Helpers
# ==============================================================================

parse_sample <- function(sample_id) {

  patient_id <- sub(
    "^(HCC-[0-9]+)[NLT]$",
    "\\1",
    sample_id
  )

  region_code <- sub(
    "^HCC-[0-9]+([NLT])$",
    "\\1",
    sample_id
  )

  region <- switch(
    region_code,
    N = "Adjacent",
    L = "LeadingEdge",
    T = "PrimaryTumor",
    NA_character_
  )

  region_order <- match(
    region_code,
    c("N", "L", "T")
  )

  list(
    PatientID = patient_id,
    RegionCode = region_code,
    Region = region,
    RegionOrder = region_order
  )
}

pick_file <- function(files, pattern, required = TRUE, label = pattern) {

  hits <- files[
    grepl(
      pattern,
      basename(files),
      ignore.case = TRUE
    )
  ]

  if (!length(hits)) {

    if (required) {
      stop(
        "Could not locate required component: ",
        label
      )
    }

    return(NA_character_)
  }

  # Prefer the shortest path if duplicate copies exist.
  hits <- hits[
    order(
      nchar(hits),
      hits
    )
  ]

  if (length(hits) > 1) {
    warning(
      "Multiple matches for ",
      label,
      "; using: ",
      hits[1]
    )
  }

  hits[1]
}

copy_required <- function(src, dst) {

  if (is.na(src) || !file.exists(src)) {
    stop("Missing source file for staging: ", src)
  }

  ok <- file.copy(
    src,
    dst,
    overwrite = TRUE
  )

  if (!ok) {
    stop(
      "Failed to copy:\n  ",
      src,
      "\n-> ",
      dst
    )
  }

  invisible(dst)
}

safe_quantile <- function(x, p) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(
    quantile(
      x,
      probs = p,
      na.rm = TRUE,
      names = FALSE
    )
  )
}

# ==============================================================================
# 2. Discover archives
# ==============================================================================

archives <- list.files(
  SOURCE_DIR,
  pattern = "\\.tar\\.gz$",
  full.names = TRUE
)

if (!length(archives)) {
  stop(
    "No .tar.gz archives found in: ",
    SOURCE_DIR
  )
}

archive_dt <- data.table(
  ArchivePath = archives,
  ArchiveFile = basename(archives)
)

archive_dt[
  ,
  SampleID := sub(
    "\\.tar\\.gz$",
    "",
    ArchiveFile
  )
]

missing_expected <- setdiff(
  EXPECTED_SAMPLES,
  archive_dt$SampleID
)

if (length(missing_expected)) {
  stop(
    "Missing expected archives: ",
    paste(
      missing_expected,
      collapse = ", "
    )
  )
}

archive_dt <- archive_dt[
  SampleID %in% EXPECTED_SAMPLES
]

archive_dt[
  ,
  SampleOrder := match(
    SampleID,
    EXPECTED_SAMPLES
  )
]

setorder(
  archive_dt,
  SampleOrder
)

# ==============================================================================
# 3. Per-sample extraction -> staging -> Seurat object -> RDS
# ==============================================================================

qc_list <- vector(
  "list",
  nrow(archive_dt)
)

build_audit_list <- vector(
  "list",
  nrow(archive_dt)
)

for (i in seq_len(nrow(archive_dt))) {

  sample_id <- archive_dt$SampleID[i]
  archive   <- archive_dt$ArchivePath[i]

  info <- parse_sample(sample_id)

  out_rds <- file.path(
    STANDARDIZED_DIR,
    paste0(
      sample_id,
      ".rds"
    )
  )

  cat(
    "\n[",
    i,
    "/",
    nrow(archive_dt),
    "] ",
    sample_id,
    " | ",
    info$Region,
    "\n",
    sep = ""
  )

  if (
    file.exists(out_rds) &&
      !OVERWRITE_RDS
  ) {

    message(
      "RDS exists; skipping: ",
      out_rds
    )

    next
  }

  # ---------------------------------------------------------------------------
  # 3.1 Extract archive to a temporary folder
  # ---------------------------------------------------------------------------

  tmp_root <- tempfile(
    pattern = paste0(
      "HRA000437_",
      sample_id,
      "_"
    )
  )

  dir.create(
    tmp_root,
    recursive = TRUE
  )

  on.exit(
    unlink(
      tmp_root,
      recursive = TRUE,
      force = TRUE
    ),
    add = TRUE
  )

  message("  extracting archive ...")

  untar(
    archive,
    exdir = tmp_root
  )

  extracted_files <- list.files(
    tmp_root,
    recursive = TRUE,
    full.names = TRUE,
    all.files = FALSE
  )

  if (!length(extracted_files)) {
    stop(
      "Archive extracted no files: ",
      archive
    )
  }

  # ---------------------------------------------------------------------------
  # 3.2 Locate core 10x Visium components
  # ---------------------------------------------------------------------------

  h5 <- pick_file(
    extracted_files,
    "^filtered_feature_bc_matrix\\.h5$",
    required = TRUE,
    label = "filtered_feature_bc_matrix.h5"
  )

  scalefactors <- pick_file(
    extracted_files,
    "^scalefactors_json\\.json$",
    required = TRUE,
    label = "scalefactors_json.json"
  )

  positions <- pick_file(
    extracted_files,
    "^tissue_positions(_list)?\\.csv$",
    required = TRUE,
    label = "tissue_positions(.csv/_list.csv)"
  )

  hires <- pick_file(
    extracted_files,
    "^tissue_hires_image\\.(png|jpg|jpeg)$",
    required = TRUE,
    label = "tissue_hires_image"
  )

  lowres <- pick_file(
    extracted_files,
    "^tissue_lowres_image\\.(png|jpg|jpeg)$",
    required = FALSE,
    label = "tissue_lowres_image"
  )

  # ---------------------------------------------------------------------------
  # 3.3 Create a standardized temporary Space Ranger-like layout
  # ---------------------------------------------------------------------------

  stage_dir <- file.path(
    tmp_root,
    "_seurat_stage"
  )

  spatial_dir <- file.path(
    stage_dir,
    "spatial"
  )

  dir.create(
    spatial_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  copy_required(
    h5,
    file.path(
      stage_dir,
      "filtered_feature_bc_matrix.h5"
    )
  )

  copy_required(
    scalefactors,
    file.path(
      spatial_dir,
      "scalefactors_json.json"
    )
  )

  # Keep the source coordinate filename because modern Seurat supports both:
  # tissue_positions.csv and tissue_positions_list.csv.
  positions_name <- basename(positions)

  copy_required(
    positions,
    file.path(
      spatial_dir,
      positions_name
    )
  )

  hires_ext <- tools::file_ext(
    hires
  )

  # Space Ranger / Seurat normally expects PNG. Audit showed standard Visium
  # files; stop explicitly if an unexpected format appears rather than silently
  # misreading it.
  if (tolower(hires_ext) != "png") {
    stop(
      sample_id,
      ": hires image is not PNG: ",
      hires
    )
  }

  copy_required(
    hires,
    file.path(
      spatial_dir,
      "tissue_hires_image.png"
    )
  )

  if (!is.na(lowres)) {

    lowres_ext <- tools::file_ext(
      lowres
    )

    if (tolower(lowres_ext) == "png") {
      copy_required(
        lowres,
        file.path(
          spatial_dir,
          "tissue_lowres_image.png"
        )
      )
    }
  }

  # ---------------------------------------------------------------------------
  # 3.4 Construct Seurat spatial object
  # ---------------------------------------------------------------------------

  message("  building Seurat spatial object ...")

  obj <- Load10X_Spatial(
    data.dir = stage_dir,
    filename = "filtered_feature_bc_matrix.h5",
    assay = "Spatial",
    slice = sample_id,
    filter.matrix = TRUE,
    to.upper = FALSE
  )

  DefaultAssay(obj) <- "Spatial"

  # ---------------------------------------------------------------------------
  # 3.5 Standardized metadata
  # ---------------------------------------------------------------------------

  obj$Dataset <- "HRA000437"
  obj$SampleID <- sample_id
  obj$PatientID <- info$PatientID
  obj$RegionCode <- info$RegionCode
  obj$Region <- info$Region
  obj$RegionOrder <- info$RegionOrder
  obj$CancerType <- "HCC"

  # Standard aliases independent of Seurat version.
  obj$Spatial_nCount <- obj$nCount_Spatial
  obj$Spatial_nFeature <- obj$nFeature_Spatial

  # Mitochondrial percentage is descriptive only; no filtering here.
  obj[["percent.mt"]] <- PercentageFeatureSet(
    obj,
    pattern = "^MT-"
  )

  # ---------------------------------------------------------------------------
  # 3.6 Minimal QC summary
  # ---------------------------------------------------------------------------

  md <- as.data.table(
    obj@meta.data,
    keep.rownames = "Barcode"
  )

  qc <- data.table(
    SampleID = sample_id,
    PatientID = info$PatientID,
    RegionCode = info$RegionCode,
    Region = info$Region,
    RegionOrder = info$RegionOrder,

    nSpots = nrow(md),

    Median_nCount = as.numeric(
      median(
        md$Spatial_nCount,
        na.rm = TRUE
      )
    ),

    Q05_nCount = safe_quantile(
      md$Spatial_nCount,
      0.05
    ),

    Q95_nCount = safe_quantile(
      md$Spatial_nCount,
      0.95
    ),

    Median_nFeature = as.numeric(
      median(
        md$Spatial_nFeature,
        na.rm = TRUE
      )
    ),

    Q05_nFeature = safe_quantile(
      md$Spatial_nFeature,
      0.05
    ),

    Q95_nFeature = safe_quantile(
      md$Spatial_nFeature,
      0.95
    ),

    Median_percent_mt = as.numeric(
      median(
        md$percent.mt,
        na.rm = TRUE
      )
    ),

    Fraction_nCount_ge_500 = mean(
      md$Spatial_nCount >= QC_REFERENCE_NCOUNT,
      na.rm = TRUE
    ),

    Fraction_nFeature_ge_200 = mean(
      md$Spatial_nFeature >= QC_REFERENCE_NFEATURE,
      na.rm = TRUE
    ),

    Fraction_both_reference = mean(
      md$Spatial_nCount >= QC_REFERENCE_NCOUNT &
        md$Spatial_nFeature >= QC_REFERENCE_NFEATURE,
      na.rm = TRUE
    ),

    nImages = length(
      Images(obj)
    )
  )

  qc_list[[i]] <- qc

  build_audit_list[[i]] <- data.table(
    SampleID = sample_id,
    Archive = archive,
    H5Source = h5,
    PositionSource = positions,
    ScaleFactorSource = scalefactors,
    HiresImageSource = hires,
    LowresImageSource = lowres,
    OutputRDS = out_rds
  )

  # ---------------------------------------------------------------------------
  # 3.7 Save flat standardized RDS
  # ---------------------------------------------------------------------------

  message(
    "  saving: ",
    out_rds
  )

  saveRDS(
    obj,
    out_rds,
    compress = "gzip"
  )

  # ---------------------------------------------------------------------------
  # 3.8 Release memory and delete extraction directory
  # ---------------------------------------------------------------------------

  rm(
    obj,
    md
  )

  gc()

  unlink(
    tmp_root,
    recursive = TRUE,
    force = TRUE
  )

  message("  done.")
}

# ==============================================================================
# 4. Combined QC tables
# ==============================================================================

qc_summary <- rbindlist(
  qc_list,
  use.names = TRUE,
  fill = TRUE
)

build_audit <- rbindlist(
  build_audit_list,
  use.names = TRUE,
  fill = TRUE
)

setorder(
  qc_summary,
  PatientID,
  RegionOrder
)

fwrite(
  qc_summary,
  file.path(
    TABLE_DIR,
    "HRA000437_spatial_object_QC_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  build_audit,
  file.path(
    TABLE_DIR,
    "HRA000437_object_build_file_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. QC figures
# ==============================================================================

qc_long <- melt(
  qc_summary,
  id.vars = c(
    "SampleID",
    "PatientID",
    "RegionCode",
    "Region",
    "RegionOrder"
  ),
  measure.vars = c(
    "Median_nCount",
    "Median_nFeature",
    "Median_percent_mt"
  ),
  variable.name = "Metric",
  value.name = "Value"
)

qc_long[
  ,
  SampleID := factor(
    SampleID,
    levels = EXPECTED_SAMPLES
  )
]

p_qc <- ggplot(
  qc_long,
  aes(
    x = SampleID,
    y = Value
  )
) +
  geom_point(size = 2.8) +
  facet_wrap(
    ~Metric,
    ncol = 1,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "HRA000437 spatial-object minimal QC",
    subtitle = "No hard QC filtering is applied at object-construction stage."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  file.path(
    PLOT_DIR,
    "HRA000437_spatial_object_QC_summary.png"
  ),
  p_qc,
  width = 9.0,
  height = 8.0,
  dpi = 320
)

# Retention/reference plot.
ret_dt <- qc_summary[
  ,
  .(
    SampleID,
    PatientID,
    Region,
    RegionOrder,
    RetainedPercent = 100 *
      Fraction_both_reference
  )
]

ret_dt[
  ,
  SampleID := factor(
    SampleID,
    levels = EXPECTED_SAMPLES
  )
]

p_ret <- ggplot(
  ret_dt,
  aes(
    x = SampleID,
    y = RetainedPercent
  )
) +
  geom_col() +
  geom_hline(
    yintercept = 95,
    linetype = 2
  ) +
  labs(
    x = NULL,
    y = "Spots meeting reference QC (%)",
    title = "HRA000437 minimal spatial QC reference retention",
    subtitle = paste0(
      "Reference only: nCount >= ",
      QC_REFERENCE_NCOUNT,
      " and nFeature >= ",
      QC_REFERENCE_NFEATURE,
      "; objects are not filtered by these thresholds."
    )
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  file.path(
    PLOT_DIR,
    "HRA000437_reference_QC_retention.png"
  ),
  p_ret,
  width = 9.0,
  height = 5.2,
  dpi = 320
)

# ==============================================================================
# 6. Final completeness check
# ==============================================================================

expected_rds <- file.path(
  STANDARDIZED_DIR,
  paste0(
    EXPECTED_SAMPLES,
    ".rds"
  )
)

rds_check <- data.table(
  SampleID = EXPECTED_SAMPLES,
  RDSPath = expected_rds,
  Exists = file.exists(expected_rds),
  SizeMB = round(
    file.info(expected_rds)$size /
      1024^2,
    2
  )
)

fwrite(
  rds_check,
  file.path(
    TABLE_DIR,
    "HRA000437_standardized_RDS_check.tsv"
  ),
  sep = "\t"
)

if (!all(rds_check$Exists)) {
  warning(
    "Some standardized RDS files are missing. Check build audit."
  )
}

# ==============================================================================
# 7. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "HRA000437_M5_2_4_1_object_build_QC_report.txt"
)

sink(report_file)

cat("HRA000437 M5.2.4.1 — OBJECT BUILD + MINIMAL QC\n")
cat("================================================\n\n")

cat("ANALYSIS DESIGN\n")
cat(
  "4 paired HCC patients; each patient has:\n",
  "  N = Adjacent liver\n",
  "  L = Leading Edge\n",
  "  T = Primary Tumor\n\n",
  sep = ""
)

cat("STANDARDIZED OBJECT LAYOUT\n")
cat(
  "One flat RDS per sample under:\n",
  STANDARDIZED_DIR,
  "\n\n",
  sep = ""
)

cat("FILTERING POLICY\n")
cat(
  "No aggressive QC filtering was applied.\n",
  "The nCount>=500 and nFeature>=200 criteria are reported only as reference\n",
  "retention metrics and are NOT used to subset the standardized objects.\n\n",
  sep = ""
)

cat("QC SUMMARY\n")
print(qc_summary)
cat("\n")

cat("STANDARDIZED RDS CHECK\n")
print(rds_check)
cat("\n")

cat("NEXT STEP\n")
cat(
  "After QC review, proceed to Spatial EcoTyper deconvolution for all 12 samples.\n",
  "The downstream HRA analysis is prespecified and focused on whether SE5 and SE7\n",
  "recapitulate the GSE272362 liver -> transition -> invasive-border patterns\n",
  "across paired Adjacent -> Leading Edge -> Primary Tumor regions. All 9 SEs are\n",
  "retained as descriptive background.\n",
  sep = ""
)

sink()

message("")
message("M5.2.4.1 complete.")
message("Standardized objects:")
message("  ", STANDARDIZED_DIR)
message("")
message("Priority outputs:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "HRA000437_spatial_object_QC_summary.tsv"
  )
)
message(
  "  ",
  file.path(
    PLOT_DIR,
    "HRA000437_reference_QC_retention.png"
  )
)
message(
  "  ",
  file.path(
    TABLE_DIR,
    "HRA000437_standardized_RDS_check.tsv"
  )
)
