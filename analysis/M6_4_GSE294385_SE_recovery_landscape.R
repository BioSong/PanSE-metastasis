#!/usr/bin/env Rscript

# ==============================================================================
# M6.4 — GSE294385 Spatial EcoTyper recovery + All-9-SE landscape
#
# INPUT (frozen standardized data)
#   ./SE_metastasis/data/standardized/02_MicroMacro/
#     GSE294385_CRC_MicroMacro_Visium/
#
# OUTPUT (results; analysis starts here)
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_4_SE_recovery_landscape/
#
# BIOLOGICAL / ANALYTICAL DESIGN
#   - Recover the existing Spatial EcoTyper reference in all 37 Visium samples.
#   - Each Visium section is processed independently:
#         QC raw counts
#           -> log2(CPM + 1)
#           -> SpatialEcoTyper::DeconvoluteSE(scale = TRUE)
#           -> official NonSE + SE1-SE9 fractions
#           -> SE-only SE1-SE9 composition
#   - All 9 SEs remain the background landscape.
#   - SE5 and SE7 are NOT formally tested in M6.4.
#   - No new SE screening is performed.
#   - No spatial smoothing is applied.
#   - No spot-level inferential statistics are performed.
#
# PRIMARY SUMMARIZATION
#   - Cell-number-weighted abundance using SpatialEcoTyper::InferNCells()
#   - Unweighted abundance retained as descriptive sensitivity
#
# M6.4 OUTPUTS
#   objects/
#     <SampleID>_SE_deconvolution.rds       # 37 compact per-sample result objects
#   tables/
#     M6_4_SE_recovery_audit.tsv
#     M6_4_sample_SE_summary.tsv
#     M6_4_Layer3_region_SE_summary.tsv
#   plots/
#     M6_4_All9SE_all37_sample_landscape.png/pdf
#     M6_4_Official_SE_NonSE_all37_samples.png/pdf
#     M6_4_model_gene_overlap_QC.png/pdf
#   reports/
#     M6_4_SE_recovery_landscape_report.txt
#
# The standardized input directory is read-only in this module.
# ==============================================================================

suppressPackageStartupMessages({
  library(SpatialEcoTyper)
  library(Matrix)
  library(data.table)
  library(ggplot2)
})

set.seed(20260902)

# ------------------------------------------------------------------------------
# 0. Paths and frozen settings
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

STD_ROOT <- file.path(
  BASE, "data", "standardized", "02_MicroMacro",
  "GSE294385_CRC_MicroMacro_Visium"
)

EXPR_DIR <- file.path(STD_ROOT, "expression")

SPOT_META_FILE <- file.path(
  STD_ROOT, "metadata",
  "M6_1_spot_metadata_after_qc.tsv.gz"
)

HIERARCHY_FILE <- file.path(
  STD_ROOT, "metadata",
  "M6_2_sample_hierarchy.tsv"
)

M63_MANIFEST_FILE <- file.path(
  STD_ROOT, "metadata",
  "M6_3_sample_processing_manifest.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_4_SE_recovery_landscape"
)

OBJ_DIR    <- file.path(OUT_DIR, "objects")
TABLE_DIR  <- file.path(OUT_DIR, "tables")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(OBJ_DIR, TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

for (f in c(SPOT_META_FILE, HIERARCHY_FILE, M63_MANIFEST_FILE)) {
  if (!file.exists(f)) stop("Missing frozen upstream file: ", f)
}

SE_LEVELS <- paste0("SE", 1:9)
MODEL_OUTPUT_LEVELS <- c("NonSE", SE_LEVELS)

NCORES <- 4L
NSAMPLE_PER_RUN <- 500L

# ------------------------------------------------------------------------------
# 1. Package / model audit
# ------------------------------------------------------------------------------

set_version <- as.character(packageVersion("SpatialEcoTyper"))

if (!exists(
  "DeconvoluteSE",
  where = asNamespace("SpatialEcoTyper"),
  inherits = FALSE
)) {
  stop("SpatialEcoTyper::DeconvoluteSE is unavailable.")
}

if (!exists(
  "InferNCells",
  where = asNamespace("SpatialEcoTyper"),
  inherits = FALSE
)) {
  stop("SpatialEcoTyper::InferNCells is unavailable.")
}

if (set_version != "1.0.3") {
  warning(
    "Installed SpatialEcoTyper version is ", set_version,
    "; the established spatial recovery workflow used version 1.0.3. ",
    "Analysis will continue, but the version difference is recorded."
  )
}

default_W_file <- file.path(
  system.file("extdata", package = "SpatialEcoTyper"),
  "Bulk_SE_Recovery_W.rds"
)

if (!file.exists(default_W_file)) {
  stop(
    "SpatialEcoTyper bulk/Visium recovery model not found: ",
    default_W_file
  )
}

default_W <- readRDS(default_W_file)
model_genes <- unique(gsub("_.*", "", rownames(default_W)))

# ------------------------------------------------------------------------------
# 2. Frozen sample hierarchy / spot metadata
# ------------------------------------------------------------------------------

hier <- fread(HIERARCHY_FILE, showProgress = FALSE)
spot_meta <- fread(SPOT_META_FILE, showProgress = FALSE)
m63 <- fread(M63_MANIFEST_FILE, showProgress = FALSE)

required_hier <- c(
  "GSM", "SampleID", "PatientID", "Organ",
  "SectionMicroMacroClass", "n_spots_after_qc"
)

required_spot <- c(
  "CompositeBarcode", "SampleID", "LocalBarcode",
  "Layer1", "Layer2", "Layer3"
)

required_m63 <- c(
  "SampleID", "n_spots_expression",
  "all_qc_barcodes_in_expression",
  "all_qc_barcodes_in_spatial"
)

for (x in list(
  list(dt = hier, req = required_hier, nm = "M6_2_sample_hierarchy"),
  list(dt = spot_meta, req = required_spot, nm = "M6_1_spot_metadata_after_qc"),
  list(dt = m63, req = required_m63, nm = "M6_3_sample_processing_manifest")
)) {
  miss <- setdiff(x$req, names(x$dt))
  if (length(miss)) {
    stop(
      x$nm, " missing required columns: ",
      paste(miss, collapse = ", ")
    )
  }
}

if (nrow(hier) != 37L) {
  stop("Expected 37 rows in M6.2 hierarchy; found ", nrow(hier))
}

if (any(is.na(hier$PatientID) | trimws(as.character(hier$PatientID)) == "")) {
  stop("M6.2 hierarchy contains unresolved PatientID.")
}

if (!all(m63$all_qc_barcodes_in_expression %in% TRUE)) {
  stop("M6.3 reports incomplete expression-barcode mapping.")
}

if (!all(m63$all_qc_barcodes_in_spatial %in% TRUE)) {
  stop("M6.3 reports incomplete spatial-barcode mapping.")
}

sample_order <- hier$SampleID

# Organ / section-class ordering is descriptive only.
organ_order <- c("Colon", "Liver", "Lung")
class_order <- c("Micro+Macro", "Micro-only", "Macro-only", "Other")

# ------------------------------------------------------------------------------
# 3. Helpers
# ------------------------------------------------------------------------------

log2_cpm <- function(counts) {

  lib_size <- Matrix::colSums(counts)

  if (any(!is.finite(lib_size)) || any(lib_size <= 0)) {
    stop("At least one spot has a zero/non-finite library size.")
  }

  cpm <- counts %*% Matrix::Diagonal(
    x = as.numeric(1e6 / lib_size)
  )

  out <- log1p(cpm) / log(2)

  rownames(out) <- rownames(counts)
  colnames(out) <- colnames(counts)

  out
}

orient_sefracs <- function(sefracs, spot_names) {

  sefracs <- as.matrix(sefracs)

  if (
    nrow(sefracs) == length(spot_names) &&
    !is.null(rownames(sefracs)) &&
    all(spot_names %in% rownames(sefracs))
  ) {
    return(sefracs[spot_names, , drop = FALSE])
  }

  if (
    ncol(sefracs) == length(spot_names) &&
    !is.null(colnames(sefracs)) &&
    all(spot_names %in% colnames(sefracs))
  ) {
    sefracs <- t(sefracs)
    return(sefracs[spot_names, , drop = FALSE])
  }

  stop(
    "Could not align DeconvoluteSE output to spot names. ",
    "Output dimensions: ", paste(dim(sefracs), collapse = " x "),
    "; expected spots: ", length(spot_names)
  )
}

normalize_se_only <- function(sefracs) {

  miss <- setdiff(SE_LEVELS, colnames(sefracs))

  if (length(miss)) {
    stop(
      "DeconvoluteSE output missing: ",
      paste(miss, collapse = ", ")
    )
  }

  x <- sefracs[, SE_LEVELS, drop = FALSE]
  denom <- rowSums(x)

  out <- matrix(
    NA_real_,
    nrow = nrow(x),
    ncol = ncol(x),
    dimnames = dimnames(x)
  )

  ok <- is.finite(denom) & denom > 0
  out[ok, ] <- x[ok, , drop = FALSE] / denom[ok]

  out
}

extract_ncells <- function(x, spot_names) {

  original_names <- names(x)

  if (is.matrix(x) || is.data.frame(x)) {
    x <- as.data.frame(x)

    if (ncol(x) != 1L) {
      stop(
        "InferNCells returned a multi-column object that ",
        "could not be interpreted."
      )
    }

    original_names <- rownames(x)
    x <- x[[1]]
  }

  v <- as.numeric(x)

  if (!is.null(original_names) && length(original_names) == length(v)) {
    names(v) <- original_names
  }

  if (
    is.null(names(v)) ||
    all(is.na(names(v))) ||
    all(names(v) == "")
  ) {
    if (length(v) != length(spot_names)) {
      stop("InferNCells output length does not match spot count.")
    }
    names(v) <- spot_names
  }

  if (!all(spot_names %in% names(v))) {
    if (length(v) == length(spot_names)) {
      names(v) <- spot_names
    } else {
      stop("InferNCells output could not be aligned to spot names.")
    }
  }

  v[spot_names]
}

weighted_fraction <- function(fracs, weights) {

  w <- as.numeric(weights)

  if (length(w) != nrow(fracs)) {
    stop("Weight length does not match fraction rows.")
  }

  ok <- is.finite(w) & w >= 0

  if (!any(ok) || sum(w[ok]) <= 0) {
    return(
      setNames(
        rep(NA_real_, ncol(fracs)),
        colnames(fracs)
      )
    )
  }

  ans <- colSums(
    fracs[ok, , drop = FALSE] * w[ok],
    na.rm = TRUE
  ) / sum(w[ok])

  if (all(is.finite(ans)) && sum(ans) > 0) {
    ans <- ans / sum(ans)
  }

  ans
}

unweighted_fraction <- function(fracs) {

  ans <- colMeans(fracs, na.rm = TRUE)

  if (all(is.finite(ans)) && sum(ans) > 0) {
    ans <- ans / sum(ans)
  }

  ans
}

make_summary_row <- function(
  sample_id,
  patient_id,
  organ,
  section_class,
  region,
  n_spots,
  sum_ncells,
  official_w,
  official_u,
  seonly_w,
  seonly_u
) {

  out <- data.table(
    SampleID = sample_id,
    PatientID = patient_id,
    Organ = organ,
    SectionMicroMacroClass = section_class,
    Layer3 = region,
    nSpots = as.integer(n_spots),
    SumInferredNCells = as.numeric(sum_ncells)
  )

  for (x in MODEL_OUTPUT_LEVELS) {
    out[[paste0("OfficialW_", x)]] <- as.numeric(official_w[[x]])
    out[[paste0("OfficialU_", x)]] <- as.numeric(official_u[[x]])
  }

  for (x in SE_LEVELS) {
    out[[paste0("SEonlyW_", x)]] <- as.numeric(seonly_w[[x]])
    out[[paste0("SEonlyU_", x)]] <- as.numeric(seonly_u[[x]])
  }

  out
}

# ------------------------------------------------------------------------------
# 4. Per-sample SE recovery
# ------------------------------------------------------------------------------

audit_list <- list()
sample_summary_list <- list()
region_summary_list <- list()

for (i in seq_len(nrow(hier))) {

  sample_id <- hier$SampleID[[i]]
  patient_id <- as.character(hier$PatientID[[i]])
  organ <- as.character(hier$Organ[[i]])
  section_class <- as.character(hier$SectionMicroMacroClass[[i]])

  message(
    "\n[", i, "/", nrow(hier), "] ",
    sample_id,
    " | Patient ", patient_id,
    " | ", organ,
    " | ", section_class
  )

  count_file <- file.path(
    EXPR_DIR,
    paste0(sample_id, ".rds")
  )

  if (!file.exists(count_file)) {
    stop("Missing M6.3 count matrix: ", count_file)
  }

  counts <- readRDS(count_file)

  if (!inherits(counts, "Matrix")) {
    counts <- methods::as(counts, "dgCMatrix")
  }

  expected_spots <- spot_meta[
    SampleID == sample_id,
    CompositeBarcode
  ]

  if (ncol(counts) != length(expected_spots)) {
    stop(
      sample_id,
      ": count columns = ", ncol(counts),
      ", expected QC spots = ", length(expected_spots)
    )
  }

  if (!setequal(colnames(counts), expected_spots)) {
    stop(
      sample_id,
      ": count-matrix spot IDs do not match M6.1 metadata."
    )
  }

  # Fix canonical order for this sample.
  counts <- counts[, expected_spots, drop = FALSE]

  detected <- Matrix::rowSums(counts) > 0
  counts <- counts[detected, , drop = FALSE]

  n_model_overlap <- sum(rownames(counts) %in% model_genes)

  if (n_model_overlap < 50L) {
    stop(
      sample_id,
      ": only ", n_model_overlap,
      " detected genes overlap the SpatialEcoTyper recovery model."
    )
  }

  message(
    "  spots=", ncol(counts),
    "; detected genes=", nrow(counts),
    "; model overlap=", n_model_overlap
  )

  # ---------------------------------------------------------------------------
  # 4a. Slide-wise normalization
  # ---------------------------------------------------------------------------

  normdat <- log2_cpm(counts)

  # ---------------------------------------------------------------------------
  # 4b. Official Spatial EcoTyper recovery
  # ---------------------------------------------------------------------------

  t0 <- Sys.time()

  sefracs <- SpatialEcoTyper::DeconvoluteSE(
    dat = normdat,
    scale = TRUE,
    nsample.per.run = NSAMPLE_PER_RUN,
    sum2one = TRUE,
    ncores = NCORES
  )

  elapsed_min <- as.numeric(
    difftime(Sys.time(), t0, units = "mins")
  )

  sefracs <- orient_sefracs(
    sefracs,
    spot_names = colnames(normdat)
  )

  miss_output <- setdiff(
    MODEL_OUTPUT_LEVELS,
    colnames(sefracs)
  )

  if (length(miss_output)) {
    stop(
      sample_id,
      ": expected outputs missing: ",
      paste(miss_output, collapse = ", "),
      ". Observed: ",
      paste(colnames(sefracs), collapse = ", ")
    )
  }

  sefracs <- sefracs[, MODEL_OUTPUT_LEVELS, drop = FALSE]

  max_sum_deviation <- max(
    abs(rowSums(sefracs) - 1),
    na.rm = TRUE
  )

  if (max_sum_deviation > 1e-5) {
    warning(
      sample_id,
      ": max spot sum-to-one deviation = ",
      signif(max_sum_deviation, 4)
    )
  }

  # ---------------------------------------------------------------------------
  # 4c. SE-only 9-SE composition
  # ---------------------------------------------------------------------------

  seonly <- normalize_se_only(sefracs)

  # ---------------------------------------------------------------------------
  # 4d. Relative cell number
  # ---------------------------------------------------------------------------

  ncells_raw <- SpatialEcoTyper::InferNCells(normdat)

  ncells <- extract_ncells(
    ncells_raw,
    spot_names = rownames(sefracs)
  )

  # ---------------------------------------------------------------------------
  # 4e. Sample-level aggregation
  # ---------------------------------------------------------------------------

  off_w <- weighted_fraction(sefracs, ncells)
  off_u <- unweighted_fraction(sefracs)

  seonly_w <- off_w[SE_LEVELS]
  seonly_w <- seonly_w / sum(seonly_w)

  seonly_u <- off_u[SE_LEVELS]
  seonly_u <- seonly_u / sum(seonly_u)

  sample_summary_list[[sample_id]] <- make_summary_row(
    sample_id = sample_id,
    patient_id = patient_id,
    organ = organ,
    section_class = section_class,
    region = "ALL_SPOTS",
    n_spots = nrow(sefracs),
    sum_ncells = sum(ncells, na.rm = TRUE),
    official_w = off_w,
    official_u = off_u,
    seonly_w = seonly_w,
    seonly_u = seonly_u
  )

  # ---------------------------------------------------------------------------
  # 4f. Layer3 region summaries
  #     Descriptive only; no micro/macro testing here.
  # ---------------------------------------------------------------------------

  md <- copy(
    spot_meta[
      SampleID == sample_id,
      .(
        CompositeBarcode,
        Layer1,
        Layer2,
        Layer3
      )
    ]
  )

  md <- md[
    match(rownames(sefracs), CompositeBarcode)
  ]

  if (!all(md$CompositeBarcode == rownames(sefracs))) {
    stop(sample_id, ": failed to align Layer3 metadata to SE output.")
  }

  regions <- sort(
    unique(
      md$Layer3[
        !is.na(md$Layer3) &
        trimws(md$Layer3) != ""
      ]
    )
  )

  for (reg in regions) {

    idx <- which(md$Layer3 == reg)

    if (!length(idx)) next

    reg_off_w <- weighted_fraction(
      sefracs[idx, , drop = FALSE],
      ncells[idx]
    )

    reg_off_u <- unweighted_fraction(
      sefracs[idx, , drop = FALSE]
    )

    reg_seonly_w <- reg_off_w[SE_LEVELS]
    reg_seonly_w <- reg_seonly_w / sum(reg_seonly_w)

    reg_seonly_u <- reg_off_u[SE_LEVELS]
    reg_seonly_u <- reg_seonly_u / sum(reg_seonly_u)

    key <- paste(sample_id, reg, sep = "||")

    region_summary_list[[key]] <- make_summary_row(
      sample_id = sample_id,
      patient_id = patient_id,
      organ = organ,
      section_class = section_class,
      region = reg,
      n_spots = length(idx),
      sum_ncells = sum(ncells[idx], na.rm = TRUE),
      official_w = reg_off_w,
      official_u = reg_off_u,
      seonly_w = reg_seonly_w,
      seonly_u = reg_seonly_u
    )
  }

  # ---------------------------------------------------------------------------
  # 4g. Compact per-sample result object
  # ---------------------------------------------------------------------------

  saveRDS(
    list(
      SampleID = sample_id,
      PatientID = patient_id,
      Organ = organ,
      SectionMicroMacroClass = section_class,
      official = sefracs,
      SEonly = seonly,
      inferred_ncells = ncells
    ),
    file = file.path(
      OBJ_DIR,
      paste0(sample_id, "_SE_deconvolution.rds")
    ),
    compress = "gzip"
  )

  # ---------------------------------------------------------------------------
  # 4h. Recovery audit
  # ---------------------------------------------------------------------------

  audit_list[[sample_id]] <- data.table(
    SampleID = sample_id,
    PatientID = patient_id,
    Organ = organ,
    SectionMicroMacroClass = section_class,
    nSpots = nrow(sefracs),
    nDetectedGenes = nrow(counts),
    nModelGenes = length(model_genes),
    nModelGeneOverlap = n_model_overlap,
    ModelGeneOverlapFraction = n_model_overlap / length(model_genes),
    DeconvRuntimeMinutes = elapsed_min,
    MaxAbsSpotSumDeviation = max_sum_deviation,
    MedianNonSE = median(sefracs[, "NonSE"], na.rm = TRUE),
    MedianInferredNCells = median(ncells, na.rm = TRUE),
    MinInferredNCells = min(ncells, na.rm = TRUE),
    MaxInferredNCells = max(ncells, na.rm = TRUE)
  )

  rm(
    counts, normdat, sefracs, seonly,
    ncells_raw, ncells, md
  )
  gc()
}

# ------------------------------------------------------------------------------
# 5. Save compact result tables
# ------------------------------------------------------------------------------

audit_dt <- rbindlist(
  audit_list,
  use.names = TRUE,
  fill = TRUE
)

sample_summary <- rbindlist(
  sample_summary_list,
  use.names = TRUE,
  fill = TRUE
)

region_summary <- rbindlist(
  region_summary_list,
  use.names = TRUE,
  fill = TRUE
)

audit_dt[, SampleOrder := match(SampleID, sample_order)]
sample_summary[, SampleOrder := match(SampleID, sample_order)]

setorder(audit_dt, SampleOrder)
setorder(sample_summary, SampleOrder)

audit_dt[, SampleOrder := NULL]
sample_summary[, SampleOrder := NULL]

fwrite(
  audit_dt,
  file.path(
    TABLE_DIR,
    "M6_4_SE_recovery_audit.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  sample_summary,
  file.path(
    TABLE_DIR,
    "M6_4_sample_SE_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  region_summary,
  file.path(
    TABLE_DIR,
    "M6_4_Layer3_region_SE_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 6. Plot: All-9-SE sample landscape
# ------------------------------------------------------------------------------

seonly_cols <- paste0("SEonlyW_", SE_LEVELS)

landscape_long <- melt(
  sample_summary,
  id.vars = c(
    "SampleID", "PatientID",
    "Organ", "SectionMicroMacroClass"
  ),
  measure.vars = seonly_cols,
  variable.name = "SE",
  value.name = "Abundance"
)

landscape_long[
  ,
  SE := sub("^SEonlyW_", "", SE)
]

plot_meta <- unique(
  landscape_long[
    ,
    .(
      SampleID,
      PatientID,
      Organ,
      SectionMicroMacroClass
    )
  ]
)

plot_meta[
  ,
  OrganOrder := match(Organ, organ_order)
]

plot_meta[
  ,
  ClassOrder := match(
    SectionMicroMacroClass,
    class_order
  )
]

plot_meta[
  ,
  PatientNumeric := suppressWarnings(
    as.numeric(as.character(PatientID))
  )
]

setorder(
  plot_meta,
  OrganOrder,
  ClassOrder,
  PatientNumeric,
  SampleID
)

plot_order <- plot_meta$SampleID

landscape_long[
  ,
  SampleID := factor(
    SampleID,
    levels = rev(plot_order)
  )
]

landscape_long[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

landscape_long[
  ,
  Organ := factor(
    Organ,
    levels = organ_order
  )
]

p_landscape <- ggplot(
  landscape_long,
  aes(
    x = SE,
    y = SampleID,
    fill = Abundance
  )
) +
  geom_tile() +
  facet_grid(
    Organ ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_fill_viridis_c(
    option = "C",
    name = "Weighted\nSE-only\ncomposition"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE294385 All-9 spatial ecotype landscape",
    subtitle = paste(
      "Cell-number-weighted section-level composition;",
      "NonSE excluded and SE1-SE9 renormalized."
    )
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    strip.text.y = element_text(angle = 0),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_4_All9SE_all37_sample_landscape.png"
  ),
  p_landscape,
  width = 8.8,
  height = 10.5,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_4_All9SE_all37_sample_landscape.pdf"
  ),
  p_landscape,
  width = 8.8,
  height = 10.5
)

# ------------------------------------------------------------------------------
# 7. Plot: official NonSE + SE1-SE9 fractions
# ------------------------------------------------------------------------------

official_cols <- paste0(
  "OfficialW_",
  MODEL_OUTPUT_LEVELS
)

official_long <- melt(
  sample_summary,
  id.vars = c(
    "SampleID", "PatientID",
    "Organ", "SectionMicroMacroClass"
  ),
  measure.vars = official_cols,
  variable.name = "Component",
  value.name = "Abundance"
)

official_long[
  ,
  Component := sub(
    "^OfficialW_",
    "",
    Component
  )
]

official_long[
  ,
  SampleID := factor(
    SampleID,
    levels = plot_order
  )
]

official_long[
  ,
  Component := factor(
    Component,
    levels = MODEL_OUTPUT_LEVELS
  )
]

p_official <- ggplot(
  official_long,
  aes(
    x = SampleID,
    y = Abundance,
    fill = Component
  )
) +
  geom_col(width = 0.86) +
  labs(
    x = NULL,
    y = "Cell-number-weighted fraction",
    title = "GSE294385 Spatial EcoTyper recovery",
    subtitle = "Official representation: NonSE + SE1-SE9 sum to 1."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 75,
      hjust = 1,
      vjust = 1
    ),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_4_Official_SE_NonSE_all37_samples.png"
  ),
  p_official,
  width = 13.0,
  height = 5.6,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_4_Official_SE_NonSE_all37_samples.pdf"
  ),
  p_official,
  width = 13.0,
  height = 5.6
)

# ------------------------------------------------------------------------------
# 8. Plot: model-gene overlap QC
# ------------------------------------------------------------------------------

audit_plot <- copy(audit_dt)

audit_plot[
  ,
  SampleID := factor(
    SampleID,
    levels = plot_order
  )
]

p_overlap <- ggplot(
  audit_plot,
  aes(
    x = SampleID,
    y = ModelGeneOverlapFraction
  )
) +
  geom_point(size = 2.2) +
  labs(
    x = NULL,
    y = "Model-gene overlap fraction",
    title = "Spatial EcoTyper model-gene overlap across GSE294385"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 75,
      hjust = 1,
      vjust = 1
    )
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_4_model_gene_overlap_QC.png"
  ),
  p_overlap,
  width = 12.0,
  height = 4.8,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_4_model_gene_overlap_QC.pdf"
  ),
  p_overlap,
  width = 12.0,
  height = 4.8
)

# ------------------------------------------------------------------------------
# 9. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "M6_4_SE_recovery_landscape_report.txt"
)

official_nonse <- sample_summary$OfficialW_NonSE

sink(report_file)

cat("============================================================\n")
cat("M6.4 GSE294385 Spatial EcoTyper recovery + All-9-SE landscape\n")
cat("============================================================\n\n")

cat("[METHOD]\n")
cat("SpatialEcoTyper version: ", set_version, "\n", sep = "")
cat("Model file: ", default_W_file, "\n", sep = "")
cat("Model genes: ", length(model_genes), "\n", sep = "")
cat("Per section: QC raw counts -> log2(CPM+1) -> DeconvoluteSE(scale=TRUE).\n")
cat("Primary section/region summaries: InferNCells-weighted means.\n")
cat("No spatial smoothing; no spot-level inferential tests; no new SE screening.\n\n")

cat("[INPUT]\n")
cat("Samples: ", nrow(hier), "\n", sep = "")
cat("Patients represented: ", uniqueN(hier$PatientID), "\n", sep = "")
cat("QC spots: ", nrow(spot_meta), "\n", sep = "")
cat("Liver samples: ", sum(hier$Organ == "Liver"), "\n", sep = "")
cat("Liver Micro+Macro samples: ",
    sum(hier$Organ == "Liver" & hier$SectionMicroMacroClass == "Micro+Macro"),
    "\n\n", sep = "")

cat("[RECOVERY QC]\n")
cat("Samples successfully recovered: ", nrow(audit_dt), "/", nrow(hier), "\n", sep = "")
cat("Model-gene overlap range: ",
    min(audit_dt$nModelGeneOverlap), " - ",
    max(audit_dt$nModelGeneOverlap), "\n", sep = "")
cat("Model-gene overlap fraction range: ",
    sprintf("%.4f", min(audit_dt$ModelGeneOverlapFraction)), " - ",
    sprintf("%.4f", max(audit_dt$ModelGeneOverlapFraction)), "\n", sep = "")
cat("Maximum spot sum-to-one deviation across samples: ",
    signif(max(audit_dt$MaxAbsSpotSumDeviation), 5), "\n", sep = "")
cat("Weighted NonSE fraction range across samples: ",
    sprintf("%.4f", min(official_nonse, na.rm = TRUE)), " - ",
    sprintf("%.4f", max(official_nonse, na.rm = TRUE)), "\n", sep = "")
cat("Total DeconvoluteSE runtime (minutes): ",
    sprintf("%.2f", sum(audit_dt$DeconvRuntimeMinutes)), "\n\n", sep = "")

cat("[DESCRIPTIVE OUTPUT STRUCTURE]\n")
cat("Sample-level SE summaries: ", nrow(sample_summary), "\n", sep = "")
cat("Layer3 sample-region summaries: ", nrow(region_summary), "\n", sep = "")
cat("Unique Layer3 labels represented: ", uniqueN(region_summary$Layer3), "\n\n", sep = "")

cat("[OUTPUTS]\n")
cat("objects/<37 SampleID>_SE_deconvolution.rds\n")
cat("tables/M6_4_SE_recovery_audit.tsv\n")
cat("tables/M6_4_sample_SE_summary.tsv\n")
cat("tables/M6_4_Layer3_region_SE_summary.tsv\n")
cat("plots/M6_4_All9SE_all37_sample_landscape.png/pdf\n")
cat("plots/M6_4_Official_SE_NonSE_all37_samples.png/pdf\n")
cat("plots/M6_4_model_gene_overlap_QC.png/pdf\n\n")

cat("[INTERPRETATION BOUNDARY]\n")
cat("- M6.4 establishes recovery quality and the All-9-SE background landscape.\n")
cat("- Layer3 summaries are descriptive inputs for the next module.\n")
cat("- SE5/SE7 micro-vs-macro hypotheses are not tested in M6.4.\n")
cat("- Spots are not treated as independent biological replicates.\n\n")

cat("[NEXT]\n")
cat("If recovery QC is satisfactory, freeze M6.4 and proceed to the prespecified\n")
cat("micro/macro comparison using patient/section-level structure, with SE5 and SE7\n")
cat("as the two fixed primary SEs and All-9 retained as background.\n")

sink()

message("\nM6.4 completed.")
message("Results: ", OUT_DIR)
message("Report:  ", report_file)
