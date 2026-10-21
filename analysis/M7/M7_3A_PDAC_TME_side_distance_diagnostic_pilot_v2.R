# ==============================================================================
# M7_3A_PDAC_TME_side_distance_diagnostic_pilot_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.3A TME-side diagnostic after tumour-side validation
#
# PURPOSE
#   Use the frozen Pt-4 tumour-side annotation and inspect the non-tumour side
#   before defining final Juxta / Peri labels.
#
#   Pei et al. Nature 2025 explicitly define:
#     Juxtalesional = stroma immediately adjacent to tumour-bed margins,
#                     within two spot layers.
#     Perilesional  = topographically distal from the tumour bed.
#
#   Their public Figure 4 code also contains a separate "Distant normal"
#   category. The exact barcode-level rule separating Peri from Distant normal
#   is not public.
#
#   Therefore this script DOES NOT invent a final Peri cutoff.
#   It produces:
#     1) non-tumour distance bands from the frozen tumour bed:
#          1-2 layers, 3-4, 5-6, >=7
#     2) broad TME/stromal expression score
#     3) site-specific host-parenchyma proxy score
#
#   These are DIAGNOSTIC layers only. They are used to decide a defensible
#   Peri / Distant rule after visual review on H&E.
#
# PILOT
#   Pt-4A Primary
#   Pt-4B LiM
#   Pt-4C LuM
#   Pt-4D PerM
#
# VERSION: v2.0
# DATE: 2026-09-09
#
# VERSIONING RULE
#   Only script filenames carry _v1/_v2...
#   Output filenames remain unversioned unless the analysis itself changes.
# ==============================================================================

VERSION <- "M7_3A_PDAC_TME_side_distance_diagnostic_pilot_v2.0"
cat("Running", VERSION, "\n")

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"
raw_dir <- file.path(source_root, "GSE274557_RAW")

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"

pt4_pilot_dir <- file.path(
  results_root,
  "M7_3A_tumour_boundary_pilot"
)

annotation_file <- file.path(
  pt4_pilot_dir,
  "M7_3A_pilot_spot_annotations.tsv.gz"
)

out_dir <- file.path(
  results_root,
  "M7_3A_TME_side_diagnostic"
)

extract_dir <- file.path(out_dir, "spatial_extracted")
plot_dir <- file.path(out_dir, "plots")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

PILOT_SAMPLES <- c("Pt-4A", "Pt-4B", "Pt-4C", "Pt-4D")

# ------------------------------------------------------------------------------
# 1. Diagnostic gene modules
# ------------------------------------------------------------------------------

# Broad tumour-microenvironment modules.
# These scores are for visualization only and do NOT define regions.
FIBROBLAST_ECM <- c(
  "COL1A1", "COL1A2", "COL3A1", "DCN", "LUM",
  "COL5A1", "COL5A2", "COL6A1", "COL6A2", "SPARC",
  "ACTA2", "TAGLN"
)

IMMUNE_TME <- c(
  "PTPRC", "LST1", "TYROBP", "FCER1G",
  "C1QA", "C1QB", "C1QC",
  "CD3D", "CD3E", "MS4A1", "CD79A", "IGKC"
)

ENDOTHELIAL_PERICYTE <- c(
  "PECAM1", "VWF", "EMCN", "KDR",
  "RGS5", "CSPG4", "MCAM"
)

# Site-specific host-parenchyma proxy modules.
# These are also diagnostic only.
HOST_MODULES <- list(
  Primary = c(
    "PRSS1", "PRSS2", "REG1A", "REG1B",
    "AMY2A", "AMY2B", "CPA1", "CPB1",
    "CTRB1", "CTRB2"
  ),
  LiM = c(
    "ALB", "APOA1", "APOA2", "TTR",
    "CYP2E1", "CYP3A4", "CPS1", "HP",
    "FGA", "FGB"
  ),
  LuM = c(
    "SFTPA1", "SFTPA2", "SFTPB", "SFTPC",
    "AGER", "AQP5", "SCGB1A1", "SCGB3A1"
  ),
  PerM = c(
    "ADIPOQ", "PLIN1", "FABP4", "LPL", "LEP"
  )
)

# ------------------------------------------------------------------------------
# 2. Packages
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
# 3. Helpers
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
      " / ",
      suffix,
      ". Found ",
      length(hit),
      " candidate(s)."
    )
  }

  hit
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

  list(
    image = png::readPNG(image_file),
    hires_scale = as.numeric(
      jsonlite::fromJSON(scale_file)$tissue_hires_scalef
    )
  )
}

# Within-section z-average module score.
# A value >0 means above the section-wide average for that module.
module_z_score <- function(normdata, genes) {
  present <- intersect(genes, rownames(normdata))

  if (length(present) == 0L) {
    return(
      list(
        score = rep(NA_real_, ncol(normdata)),
        present = character()
      )
    )
  }

  x <- as.matrix(normdata[present, , drop = FALSE])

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
        pmax(-3, pmin(3, zz))
      }
    )
  )

  list(
    score = colMeans(z, na.rm = TRUE),
    present = present
  )
}

# ------------------------------------------------------------------------------
# 4. Load frozen Pt-4 tumour-side annotation
# ------------------------------------------------------------------------------

if (!file.exists(annotation_file)) {
  stop(
    "Frozen Pt-4 annotation not found: ",
    annotation_file
  )
}

ann_all <- fread(
  annotation_file,
  na.strings = c("NA", "")
)

required_cols <- c(
  "GSM",
  "SampleLabel",
  "PatientID",
  "Site",
  "Barcode",
  "InTissue",
  "PixelRow",
  "PixelCol",
  "TumourBed",
  "TumourLayer",
  "OutsideLayer"
)

missing_cols <- setdiff(required_cols, names(ann_all))

if (length(missing_cols) > 0L) {
  stop(
    "Frozen annotation missing required columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

ann_all <- ann_all[SampleLabel %in% PILOT_SAMPLES]

if (uniqueN(ann_all$SampleLabel) != 4L) {
  stop("Expected four Pt-4 pilot samples in frozen annotation.")
}

# Preserve frozen tumour-side labels, but remove old Juxta/Peri interpretation.
ann_all[
  ,
  TumourSideRegion := fifelse(
    TumourBed & TumourLayer <= 2L,
    "Tumour Edge",
    fifelse(
      TumourBed & TumourLayer <= 4L,
      "Tumour Inter",
      fifelse(
        TumourBed,
        "Tumour Core",
        "Non-tumour"
      )
    )
  )
]

# Diagnostic non-tumour distance bands.
ann_all[
  ,
  NonTumourDistanceBand := fifelse(
    TumourBed,
    "Tumour",
    fifelse(
      OutsideLayer <= 2L,
      "Outside 1-2 (Juxta distance)",
      fifelse(
        OutsideLayer <= 4L,
        "Outside 3-4",
        fifelse(
          OutsideLayer <= 6L,
          "Outside 5-6",
          "Outside >=7"
        )
      )
    )
  )
]

ann_all[
  ,
  NonTumourDistanceBand := factor(
    NonTumourDistanceBand,
    levels = c(
      "Tumour",
      "Outside 1-2 (Juxta distance)",
      "Outside 3-4",
      "Outside 5-6",
      "Outside >=7"
    )
  )
]

# ------------------------------------------------------------------------------
# 5. Source-file indexes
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

# ------------------------------------------------------------------------------
# 6. Per-sample diagnostic scores and plots
# ------------------------------------------------------------------------------

score_list <- list()
qc_list <- list()
all_plots <- list()

for (sample_label in PILOT_SAMPLES) {

  dd <- copy(
    ann_all[SampleLabel == sample_label]
  )

  if (nrow(dd) == 0L) {
    stop("No annotation rows for ", sample_label)
  }

  gsm <- unique(dd$GSM)
  site <- unique(dd$Site)

  if (length(gsm) != 1L || length(site) != 1L) {
    stop("Non-unique GSM/Site for ", sample_label)
  }

  cat(
    "\nProcessing ",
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
    extract_dir,
    sample_label
  )

  dir.create(
    sample_extract_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  if (length(list.files(sample_extract_dir, recursive = TRUE)) == 0L) {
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
      stop("Read10X_h5 returned multiple assays for ", sample_label)
    }
  }

  if (!inherits(counts, "Matrix")) {
    counts <- Matrix::Matrix(counts, sparse = TRUE)
  }

  missing_barcodes <- setdiff(dd$Barcode, colnames(counts))

  if (length(missing_barcodes) > 0L) {
    stop(
      length(missing_barcodes),
      " frozen annotation barcodes absent from H5 for ",
      sample_label
    )
  }

  # Match expression columns to frozen annotation order.
  counts <- counts[, dd$Barcode, drop = FALSE]

  if (!identical(colnames(counts), dd$Barcode)) {
    stop("Barcode order mismatch after H5 alignment for ", sample_label)
  }

  normdata <- Seurat::NormalizeData(
    object = counts,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )

  fib <- module_z_score(normdata, FIBROBLAST_ECM)
  imm <- module_z_score(normdata, IMMUNE_TME)
  endo <- module_z_score(normdata, ENDOTHELIAL_PERICYTE)

  host_genes <- HOST_MODULES[[site]]

  if (is.null(host_genes)) {
    stop("No host proxy module configured for site: ", site)
  }

  host <- module_z_score(normdata, host_genes)

  # A spot can represent different TME compartments; use the largest of the
  # fibroblast / immune / endothelial module scores as a broad diagnostic TME
  # signal. This value is NOT used for classification in this pilot.
  score_matrix <- cbind(
    Fibroblast = fib$score,
    Immune = imm$score,
    Endothelial = endo$score
  )

  broad_tme <- apply(
    score_matrix,
    1,
    function(x) {
      if (all(!is.finite(x))) {
        return(NA_real_)
      }
      max(x[is.finite(x)])
    }
  )

  dd[
    ,
    `:=`(
      FibroblastECMScore = fib$score,
      ImmuneTMEScore = imm$score,
      EndothelialPericyteScore = endo$score,
      BroadTMEScore = broad_tme,
      HostParenchymaProxyScore = host$score
    )
  ]

  score_list[[sample_label]] <- dd

  qc_list[[sample_label]] <- data.table(
    SampleLabel = sample_label,
    Site = site,
    nSpots = nrow(dd),
    nTumour = sum(dd$TumourBed, na.rm = TRUE),
    nOutside_1_2 = sum(
      dd$NonTumourDistanceBand == "Outside 1-2 (Juxta distance)",
      na.rm = TRUE
    ),
    nOutside_3_4 = sum(
      dd$NonTumourDistanceBand == "Outside 3-4",
      na.rm = TRUE
    ),
    nOutside_5_6 = sum(
      dd$NonTumourDistanceBand == "Outside 5-6",
      na.rm = TRUE
    ),
    nOutside_ge7 = sum(
      dd$NonTumourDistanceBand == "Outside >=7",
      na.rm = TRUE
    ),
    nFibroblastMarkersPresent = length(fib$present),
    nImmuneMarkersPresent = length(imm$present),
    nEndothelialMarkersPresent = length(endo$present),
    nHostMarkersPresent = length(host$present),
    HostMarkersPresent = paste(host$present, collapse = ";")
  )

  # --------------------------------------------------------------------------
  # H&E coordinates
  # --------------------------------------------------------------------------

  hires <- read_hires_image(extracted_files)

  if (is.null(hires)) {
    stop("H&E hires image unavailable for ", sample_label)
  }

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

  # A. Pure spatial distance bands.
  p_distance <- ggplot() +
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
        color = NonTumourDistanceBand
      ),
      size = 1.05,
      alpha = 0.82
    ) +
    scale_color_manual(
      values = c(
        "Tumour" = "#C23B32",
        "Outside 1-2 (Juxta distance)" = "#D7B52C",
        "Outside 3-4" = "#4CAF50",
        "Outside 5-6" = "#3F8FC7",
        "Outside >=7" = "#8C8C8C"
      ),
      drop = FALSE
    ) +
    coord_fixed(
      xlim = c(0, img_w),
      ylim = c(-img_h, 0),
      expand = FALSE
    ) +
    labs(
      title = paste0(sample_label, " | ", site),
      subtitle = "Frozen tumour bed + non-tumour distance bands",
      x = NULL,
      y = NULL,
      color = "Distance from tumour bed"
    ) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      legend.position = "right"
    )

  ggsave(
    file.path(
      plot_dir,
      paste0(
        "M7_3A_",
        sample_label,
        "_TME_distance_bands.png"
      )
    ),
    p_distance,
    width = 9,
    height = 7,
    dpi = 220,
    bg = "white"
  )

  # B. Broad TME signal only on non-tumour spots.
  dd_non <- dd[TumourBed == FALSE]

  p_tme <- ggplot() +
    annotation_raster(
      img,
      xmin = 0,
      xmax = img_w,
      ymin = -img_h,
      ymax = 0
    ) +
    geom_point(
      data = dd_non,
      aes(
        x = PlotX,
        y = PlotY,
        color = BroadTMEScore
      ),
      size = 1.1,
      alpha = 0.86
    ) +
    scale_color_gradient2(
      midpoint = 0,
      low = "#3B6FB6",
      mid = "#F2F2F2",
      high = "#B62322"
    ) +
    coord_fixed(
      xlim = c(0, img_w),
      ylim = c(-img_h, 0),
      expand = FALSE
    ) +
    labs(
      title = paste0(sample_label, " | ", site),
      subtitle = "Broad TME signal in non-tumour spots (diagnostic only)",
      x = NULL,
      y = NULL,
      color = "TME score"
    ) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      legend.position = "right"
    )

  ggsave(
    file.path(
      plot_dir,
      paste0(
        "M7_3A_",
        sample_label,
        "_TME_score.png"
      )
    ),
    p_tme,
    width = 9,
    height = 7,
    dpi = 220,
    bg = "white"
  )

  # C. Site-specific host-parenchyma proxy on non-tumour spots.
  p_host <- ggplot() +
    annotation_raster(
      img,
      xmin = 0,
      xmax = img_w,
      ymin = -img_h,
      ymax = 0
    ) +
    geom_point(
      data = dd_non,
      aes(
        x = PlotX,
        y = PlotY,
        color = HostParenchymaProxyScore
      ),
      size = 1.1,
      alpha = 0.86
    ) +
    scale_color_gradient2(
      midpoint = 0,
      low = "#3B6FB6",
      mid = "#F2F2F2",
      high = "#B62322"
    ) +
    coord_fixed(
      xlim = c(0, img_w),
      ylim = c(-img_h, 0),
      expand = FALSE
    ) +
    labs(
      title = paste0(sample_label, " | ", site),
      subtitle = "Site-specific host-parenchyma proxy in non-tumour spots",
      x = NULL,
      y = NULL,
      color = "Host score"
    ) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      legend.position = "right"
    )

  ggsave(
    file.path(
      plot_dir,
      paste0(
        "M7_3A_",
        sample_label,
        "_host_parenchyma_score.png"
      )
    ),
    p_host,
    width = 9,
    height = 7,
    dpi = 220,
    bg = "white"
  )

  all_plots[[paste0(sample_label, "_distance")]] <- p_distance
  all_plots[[paste0(sample_label, "_tme")]] <- p_tme
  all_plots[[paste0(sample_label, "_host")]] <- p_host

  rm(counts, normdata)
  gc(verbose = FALSE)
}

# ------------------------------------------------------------------------------
# 7. Combined outputs
# ------------------------------------------------------------------------------

diagnostic_spots <- rbindlist(
  score_list,
  fill = TRUE,
  use.names = TRUE
)

diagnostic_qc <- rbindlist(
  qc_list,
  fill = TRUE,
  use.names = TRUE
)

diagnostic_qc[
  ,
  SampleOrder := match(
    SampleLabel,
    PILOT_SAMPLES
  )
]

setorder(diagnostic_qc, SampleOrder)
diagnostic_qc[, SampleOrder := NULL]

safe_write_tsv(
  diagnostic_spots,
  file.path(
    out_dir,
    "M7_3A_TME_side_diagnostic_spots.tsv.gz"
  )
)

safe_write_tsv(
  diagnostic_qc,
  file.path(
    out_dir,
    "M7_3A_TME_side_diagnostic_QC.tsv"
  )
)

# One review table summarizes score behavior by spatial distance band.
distance_score_summary <- diagnostic_spots[
  TumourBed == FALSE,
  .(
    N = .N,
    MedianBroadTMEScore = median(
      BroadTMEScore,
      na.rm = TRUE
    ),
    MedianHostParenchymaProxyScore = median(
      HostParenchymaProxyScore,
      na.rm = TRUE
    )
  ),
  by = .(
    SampleLabel,
    Site,
    NonTumourDistanceBand
  )
]

safe_write_tsv(
  distance_score_summary,
  file.path(
    out_dir,
    "M7_3A_TME_side_distance_score_summary.tsv"
  )
)

# 12-page diagnostic PDF: distance / TME / host for each Pt-4 section.
grDevices::pdf(
  file.path(
    plot_dir,
    "M7_3A_TME_side_diagnostic_all_samples.pdf"
  ),
  width = 9,
  height = 7,
  onefile = TRUE
)

for (sample_label in PILOT_SAMPLES) {
  print(all_plots[[paste0(sample_label, "_distance")]])
  print(all_plots[[paste0(sample_label, "_tme")]])
  print(all_plots[[paste0(sample_label, "_host")]])
}

grDevices::dev.off()

# ------------------------------------------------------------------------------
# 8. Report
# ------------------------------------------------------------------------------

report_lines <- c(
  paste0("SCRIPT VERSION: ", VERSION),
  "",
  "M7.3A TME-side distance diagnostic pilot",
  "=========================================",
  "",
  "[WHY THIS STEP]",
  "Tumour-side Edge / Inter / Core reconstruction has passed author-map",
  "validation. The remaining problem is how to define Juxta / Peri on the",
  "non-tumour side without inventing an unsupported cutoff.",
  "",
  "[SOURCE-GROUNDED DEFINITION]",
  "Pei et al. define juxtalesional spots as stroma immediately adjacent to",
  "tumour-bed margins, within two layers of spots. Perilesional spots are",
  "described as topographically distal from the tumour bed.",
  "",
  "The public Figure 4 code separately contains a 'Distant normal' category,",
  "but the complete barcode-level rule distinguishing Peri from Distant normal",
  "is not public.",
  "",
  "[WHAT IS FROZEN]",
  "Tumour bed and tumour-side Tumour Edge / Tumour Inter / Tumour Core labels",
  "from the Pt-4 pilot are used without modification.",
  "",
  "[WHAT IS DIAGNOSTIC ONLY]",
  "Outside 1-2 layers = exact spatial distance corresponding to the published",
  "Juxta distance definition, but final Juxta still requires biological/pathology",
  "plausibility as stroma/TME.",
  "",
  "Outside 3-4 / 5-6 / >=7 are distance bands only. They are NOT final Peri or",
  "Distant labels.",
  "",
  "Broad TME score and host-parenchyma proxy score are visualization aids only;",
  "neither score is used to assign a region in this script.",
  "",
  "[QC]",
  paste(
    capture.output(
      print(
        diagnostic_qc
      )
    ),
    collapse = "\n"
  ),
  "",
  "[DISTANCE-SCORE SUMMARY]",
  paste(
    capture.output(
      print(
        distance_score_summary
      )
    ),
    collapse = "\n"
  ),
  "",
  "[VISUAL REVIEW]",
  "For each sample inspect three maps in order:",
  "1. H&E + non-tumour distance bands.",
  "2. Broad TME score in non-tumour spots.",
  "3. Site-specific host-parenchyma proxy in non-tumour spots.",
  "",
  "[DECISION AFTER REVIEW]",
  "Freeze Juxta as the tumour-adjacent stromal/TME compartment if the 1-2 layer",
  "band is morphologically and transcriptionally plausible.",
  "Define Peri / Distant only after examining how farther non-tumour distance",
  "bands transition from TME-like to host-parenchymal tissue across Pt-4 sites."
)

writeLines(
  report_lines,
  file.path(
    out_dir,
    "M7_3A_TME_side_diagnostic_report.txt"
  )
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    out_dir,
    "M7_3A_TME_side_diagnostic_sessionInfo.txt"
  )
)

cat("\nCompleted: ", VERSION, "\n", sep = "")
cat("Output directory: ", out_dir, "\n", sep = "")
