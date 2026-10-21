#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.1.1 — GSE272362 RCTD hierarchy / provenance / weight QC audit
#
# Purpose
# -------
# Follow-up to M5-Bio.1.0.
#
# The previous audit showed four RCTD-related assays in PDAC_Updated.rds:
#   rctd_full
#   rctd_multi1
#   rctd_full_all
#   rctd_fullfinal
#
# This script determines:
#   1) exact feature hierarchy in each assay;
#   2) whether values behave as continuous non-negative RCTD weights;
#   3) whether spot-wise weights are approximately closed / normalized;
#   4) whether the assays cover the same spots and all spatial images;
#   5) whether rctd_fullfinal can be treated as a refined biological layer
#      relative to rctd_full, based on internal numerical concordance;
#   6) whether the Seurat object itself contains provenance information
#      supporting the assay hierarchy.
#
# IMPORTANT
# ---------
# This remains a TECHNICAL / RESOURCE audit.
# It does NOT test SE5 or SE7 biology.
# It does NOT perform cell-state screening.
# It does NOT assume that an assay called "fullfinal" is formally the author's
# final annotation until the object-internal evidence is checked.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(Matrix)
})

cat("\n============================================================\n")
cat("M5-Bio.1.1 — GSE272362 RCTD hierarchy/provenance audit\n")
cat("============================================================\n\n")

# ==============================================================================
# 0. Paths
# ==============================================================================

BASE <- "./SE_metastasis"

INPUT_RDS <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362",
  "PDAC_Updated.rds"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring",
  "M5_Bio_1_1_GSE272362_RCTD_hierarchy_audit"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(INPUT_RDS)) {
  stop("Missing input object: ", INPUT_RDS)
}

# ==============================================================================
# 1. Helpers
# ==============================================================================

safe <- function(expr, default = NULL) {
  tryCatch(expr, error = function(e) default)
}

collapse_chr <- function(x) {
  if (is.null(x) || length(x) == 0) return("")
  paste(as.character(x), collapse = "; ")
}

get_layer_matrix <- function(obj, assay, layer = "data") {

  if (!assay %in% names(obj@assays)) {
    stop("Assay not found: ", assay)
  }

  mat <- safe(
    SeuratObject::LayerData(
      obj,
      assay = assay,
      layer = layer
    ),
    NULL
  )

  if (is.null(mat)) {
    mat <- safe(
      Seurat::GetAssayData(
        obj,
        assay = assay,
        slot = layer
      ),
      NULL
    )
  }

  if (is.null(mat)) {
    stop(
      "Could not retrieve layer '",
      layer,
      "' from assay ",
      assay
    )
  }

  mat
}

assay_internal_info <- function(assay_obj) {

  sn <- safe(slotNames(assay_obj), character())

  assay_orig <- if ("assay.orig" %in% sn) {
    safe(assay_obj@assay.orig, "")
  } else {
    ""
  }

  key_val <- safe(SeuratObject::Key(assay_obj), "")

  misc_names <- if ("misc" %in% sn) {
    safe(names(assay_obj@misc), character())
  } else {
    character()
  }

  meta_feature_cols <- if ("meta.features" %in% sn) {
    safe(colnames(assay_obj@meta.features), character())
  } else {
    character()
  }

  data.table(
    AssayOrig = as.character(assay_orig),
    Key = as.character(key_val),
    MiscNames = collapse_chr(misc_names),
    MetaFeatureColumns = collapse_chr(meta_feature_cols)
  )
}

infer_image_context <- function(image_name) {

  x <- toupper(image_name)

  if (grepl("_HM", x)) return("HM")
  if (grepl("_LNM", x)) return("LNM")
  if (grepl("_NP", x)) return("NP")
  if (grepl("_T", x)) return("PT")

  "Unknown"
}

num_summary <- function(x) {

  if (length(x) == 0 || all(is.na(x))) {
    return(
      c(
        Min = NA_real_,
        Q01 = NA_real_,
        Q25 = NA_real_,
        Median = NA_real_,
        Q75 = NA_real_,
        Q99 = NA_real_,
        Max = NA_real_
      )
    )
  }

  q <- suppressWarnings(
    quantile(
      x,
      probs = c(0, 0.01, 0.25, 0.5, 0.75, 0.99, 1),
      na.rm = TRUE,
      names = FALSE
    )
  )

  names(q) <- c(
    "Min", "Q01", "Q25", "Median", "Q75", "Q99", "Max"
  )

  q
}

safe_cor <- function(x, y, method = "spearman") {

  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) < 3) return(NA_real_)

  if (
    length(unique(x[ok])) < 2 ||
    length(unique(y[ok])) < 2
  ) {
    return(NA_real_)
  }

  suppressWarnings(
    cor(
      x[ok],
      y[ok],
      method = method
    )
  )
}

# ==============================================================================
# 2. Load object
# ==============================================================================

cat("Loading object:\n", INPUT_RDS, "\n\n", sep = "")

obj <- readRDS(INPUT_RDS)

RCTD_ASSAYS <- c(
  "rctd_full",
  "rctd_multi1",
  "rctd_full_all",
  "rctd_fullfinal"
)

missing_assays <- setdiff(
  RCTD_ASSAYS,
  names(obj@assays)
)

if (length(missing_assays) > 0) {
  stop(
    "Missing expected RCTD assay(s): ",
    paste(missing_assays, collapse = ", ")
  )
}

cat(
  "RCTD assays detected: ",
  paste(RCTD_ASSAYS, collapse = ", "),
  "\n\n",
  sep = ""
)

# ==============================================================================
# 3. Exact feature inventory + assay-internal provenance
# ==============================================================================

feature_inventory <- rbindlist(
  lapply(RCTD_ASSAYS, function(a) {

    mat <- get_layer_matrix(
      obj,
      assay = a,
      layer = "data"
    )

    data.table(
      Assay = a,
      FeatureIndex = seq_len(nrow(mat)),
      Feature = rownames(mat)
    )
  }),
  fill = TRUE
)

fwrite(
  feature_inventory,
  file.path(
    TABLE_DIR,
    "RCTD_assay_feature_inventory.tsv"
  ),
  sep = "\t"
)

assay_provenance <- rbindlist(
  lapply(RCTD_ASSAYS, function(a) {

    aa <- obj[[a]]

    x <- assay_internal_info(aa)

    x[
      ,
      `:=`(
        Assay = a,
        Class = paste(class(aa), collapse = ";"),
        nFeatures = nrow(aa),
        nSpots = ncol(aa)
      )
    ]

    setcolorder(
      x,
      c(
        "Assay",
        "Class",
        "nFeatures",
        "nSpots",
        "AssayOrig",
        "Key",
        "MiscNames",
        "MetaFeatureColumns"
      )
    )

    x
  }),
  fill = TRUE
)

fwrite(
  assay_provenance,
  file.path(
    TABLE_DIR,
    "RCTD_assay_internal_provenance.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 4. Weight behavior QC
# ==============================================================================

weight_qc <- rbindlist(
  lapply(RCTD_ASSAYS, function(a) {

    mat <- get_layer_matrix(
      obj,
      assay = a,
      layer = "data"
    )

    vals <- as.numeric(mat)

    spot_sum <- Matrix::colSums(mat)

    s_val <- num_summary(vals)
    s_sum <- num_summary(spot_sum)

    data.table(
      Assay = a,
      nFeatures = nrow(mat),
      nSpots = ncol(mat),
      nValues = length(vals),
      nNA = sum(is.na(vals)),
      nNegative = sum(vals < 0, na.rm = TRUE),
      nPositive = sum(vals > 0, na.rm = TRUE),
      ValueMin = s_val["Min"],
      ValueQ01 = s_val["Q01"],
      ValueMedian = s_val["Median"],
      ValueQ99 = s_val["Q99"],
      ValueMax = s_val["Max"],
      SpotSumMin = s_sum["Min"],
      SpotSumQ01 = s_sum["Q01"],
      SpotSumMedian = s_sum["Median"],
      SpotSumQ99 = s_sum["Q99"],
      SpotSumMax = s_sum["Max"],
      nZeroSpotSum = sum(spot_sum == 0),
      PropSpotSumNear1_1e3 = mean(
        abs(spot_sum - 1) <= 1e-3
      ),
      PropSpotSumNear1_1e2 = mean(
        abs(spot_sum - 1) <= 1e-2
      )
    )
  }),
  fill = TRUE
)

fwrite(
  weight_qc,
  file.path(
    TABLE_DIR,
    "RCTD_assay_weight_QC.tsv"
  ),
  sep = "\t"
)

# spot-level sum distributions retained for traceability
spot_sum_table <- rbindlist(
  lapply(RCTD_ASSAYS, function(a) {

    mat <- get_layer_matrix(
      obj,
      assay = a,
      layer = "data"
    )

    data.table(
      Assay = a,
      SpotID = colnames(mat),
      WeightSum = as.numeric(
        Matrix::colSums(mat)
      )
    )
  }),
  fill = TRUE
)

fwrite(
  spot_sum_table,
  file.path(
    TABLE_DIR,
    "RCTD_spot_weight_sums.tsv.gz"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. Spot identity / coverage concordance among assays
# ==============================================================================

cell_sets <- lapply(
  RCTD_ASSAYS,
  function(a) {
    colnames(
      get_layer_matrix(
        obj,
        assay = a,
        layer = "data"
      )
    )
  }
)

names(cell_sets) <- RCTD_ASSAYS

spot_identity_qc <- rbindlist(
  lapply(RCTD_ASSAYS, function(a) {

    cells <- cell_sets[[a]]

    data.table(
      Assay = a,
      nSpots = length(cells),
      nSpotsInObject = sum(cells %in% colnames(obj)),
      ExactOrderVsObject = identical(
        cells,
        colnames(obj)
      ),
      SameSetVsObject = setequal(
        cells,
        colnames(obj)
      )
    )
  }),
  fill = TRUE
)

fwrite(
  spot_identity_qc,
  file.path(
    TABLE_DIR,
    "RCTD_spot_identity_QC.tsv"
  ),
  sep = "\t"
)

pairwise_spot_qc <- rbindlist(
  lapply(
    combn(
      RCTD_ASSAYS,
      2,
      simplify = FALSE
    ),
    function(pair) {

      a <- pair[1]
      b <- pair[2]

      data.table(
        AssayA = a,
        AssayB = b,
        nA = length(cell_sets[[a]]),
        nB = length(cell_sets[[b]]),
        nIntersection = length(
          intersect(
            cell_sets[[a]],
            cell_sets[[b]]
          )
        ),
        SameSet = setequal(
          cell_sets[[a]],
          cell_sets[[b]]
        ),
        ExactOrder = identical(
          cell_sets[[a]],
          cell_sets[[b]]
        )
      )
    }
  ),
  fill = TRUE
)

fwrite(
  pairwise_spot_qc,
  file.path(
    TABLE_DIR,
    "RCTD_pairwise_spot_set_QC.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Spatial-image coverage
# ==============================================================================

image_names <- names(obj@images)

image_membership <- rbindlist(
  lapply(image_names, function(img) {

    img_cells <- safe(
      Cells(obj[[img]]),
      character()
    )

    data.table(
      Image = img,
      ImageContext = infer_image_context(img),
      SpotID = img_cells
    )
  }),
  fill = TRUE
)

fwrite(
  image_membership,
  file.path(
    TABLE_DIR,
    "spatial_image_spot_membership.tsv.gz"
  ),
  sep = "\t"
)

image_coverage <- rbindlist(
  lapply(RCTD_ASSAYS, function(a) {

    mat <- get_layer_matrix(
      obj,
      assay = a,
      layer = "data"
    )

    sums <- Matrix::colSums(mat)

    sum_dt <- data.table(
      SpotID = colnames(mat),
      WeightSum = as.numeric(sums)
    )

    x <- merge(
      image_membership,
      sum_dt,
      by = "SpotID",
      all.x = TRUE,
      sort = FALSE
    )

    x[
      ,
      .(
        nImageSpots = .N,
        nAssaySpots = sum(!is.na(WeightSum)),
        PropAssayCoverage = mean(
          !is.na(WeightSum)
        ),
        nNonzeroWeightSpots = sum(
          WeightSum > 0,
          na.rm = TRUE
        ),
        PropNonzeroWeightSpots = mean(
          WeightSum > 0,
          na.rm = TRUE
        ),
        MedianWeightSum = median(
          WeightSum,
          na.rm = TRUE
        ),
        MinWeightSum = min(
          WeightSum,
          na.rm = TRUE
        ),
        MaxWeightSum = max(
          WeightSum,
          na.rm = TRUE
        )
      ),
      by = .(
        Image,
        ImageContext
      )
    ][
      ,
      Assay := a
    ]
  }),
  fill = TRUE
)

setcolorder(
  image_coverage,
  c(
    "Assay",
    "Image",
    "ImageContext",
    "nImageSpots",
    "nAssaySpots",
    "PropAssayCoverage",
    "nNonzeroWeightSpots",
    "PropNonzeroWeightSpots",
    "MedianWeightSum",
    "MinWeightSum",
    "MaxWeightSum"
  )
)

fwrite(
  image_coverage,
  file.path(
    TABLE_DIR,
    "RCTD_spatial_image_coverage.tsv"
  ),
  sep = "\t"
)

image_context_summary <- image_coverage[
  ,
  .(
    nImages = uniqueN(Image),
    nImagesFullCoverage = sum(
      PropAssayCoverage == 1
    ),
    nImagesAllNonzero = sum(
      PropNonzeroWeightSpots == 1
    ),
    MedianImageCoverage = median(
      PropAssayCoverage
    ),
    MedianNonzeroCoverage = median(
      PropNonzeroWeightSpots
    )
  ),
  by = .(
    Assay,
    ImageContext
  )
]

fwrite(
  image_context_summary,
  file.path(
    TABLE_DIR,
    "RCTD_image_context_coverage_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 7. Metadata-group coverage
#
# These are reported without assuming which metadata field is the formal
# biological section identifier.
# ==============================================================================

meta <- obj@meta.data

candidate_group_cols <- intersect(
  c(
    "Sample_ID2",
    "SlideName",
    "patient",
    "orig.ident"
  ),
  colnames(meta)
)

group_coverage <- rbindlist(
  lapply(candidate_group_cols, function(gcol) {

    group_dt <- data.table(
      SpotID = rownames(meta),
      GroupValue = as.character(
        meta[[gcol]]
      )
    )

    rbindlist(
      lapply(RCTD_ASSAYS, function(a) {

        mat <- get_layer_matrix(
          obj,
          assay = a,
          layer = "data"
        )

        sums <- data.table(
          SpotID = colnames(mat),
          WeightSum = as.numeric(
            Matrix::colSums(mat)
          )
        )

        z <- merge(
          group_dt,
          sums,
          by = "SpotID",
          all.x = TRUE,
          sort = FALSE
        )

        z[
          ,
          .(
            nSpots = .N,
            PropAssayCoverage = mean(
              !is.na(WeightSum)
            ),
            PropNonzeroWeight = mean(
              WeightSum > 0,
              na.rm = TRUE
            ),
            MedianWeightSum = median(
              WeightSum,
              na.rm = TRUE
            )
          ),
          by = GroupValue
        ][
          ,
          `:=`(
            GroupColumn = gcol,
            Assay = a
          )
        ]
      }),
      fill = TRUE
    )
  }),
  fill = TRUE
)

if (nrow(group_coverage) > 0) {

  setcolorder(
    group_coverage,
    c(
      "Assay",
      "GroupColumn",
      "GroupValue",
      "nSpots",
      "PropAssayCoverage",
      "PropNonzeroWeight",
      "MedianWeightSum"
    )
  )

  fwrite(
    group_coverage,
    file.path(
      TABLE_DIR,
      "RCTD_metadata_group_coverage.tsv"
    ),
    sep = "\t"
  )
}

# ==============================================================================
# 8. Broad-vs-refined hierarchy concordance
#
# This is a NUMERICAL QC, not a biological relabeling exercise.
#
# We aggregate obvious refined labels from rctd_fullfinal into the closest
# broad families present in rctd_full and compare spot-wise weights.
#
# PVL is deliberately NOT forced into a broad family.
# ==============================================================================

broad <- get_layer_matrix(
  obj,
  assay = "rctd_full",
  layer = "data"
)

refined <- get_layer_matrix(
  obj,
  assay = "rctd_fullfinal",
  layer = "data"
)

common_spots <- intersect(
  colnames(broad),
  colnames(refined)
)

broad <- broad[, common_spots, drop = FALSE]
refined <- refined[, common_spots, drop = FALSE]

expected_broad <- c(
  "B cells",
  "CAF-S1",
  "CAF-S4",
  "Endothelial cells",
  "Epithelial cells",
  "Hepatocytes",
  "Myeloid",
  "NK cells",
  "T cells"
)

expected_refined <- c(
  "B cells",
  "C1Q-TAM",
  "CD4+ cells",
  "CD8-NK cells",
  "DCs",
  "Endothelial cells",
  "FCN1-TAM",
  "Hepatocytes",
  "iCAF",
  "myCAF",
  "Normal Epithelial cells",
  "Proliferative T cells",
  "PVL",
  "SPP1-TAM",
  "Tumor Epithelial cells"
)

missing_broad_features <- setdiff(
  expected_broad,
  rownames(broad)
)

missing_refined_features <- setdiff(
  expected_refined,
  rownames(refined)
)

if (
  length(missing_broad_features) > 0 ||
  length(missing_refined_features) > 0
) {

  warning(
    "Expected feature labels differ from object. ",
    "See hierarchy audit report."
  )
}

hierarchy_rows <- list()

add_hierarchy_row <- function(
  family,
  broad_features,
  refined_features
) {

  if (
    !all(broad_features %in% rownames(broad)) ||
    !all(refined_features %in% rownames(refined))
  ) {
    return(
      data.table(
        BroadFamily = family,
        BroadFeatures = collapse_chr(
          broad_features
        ),
        RefinedFeatures = collapse_chr(
          refined_features
        ),
        Available = FALSE,
        SpearmanRho = NA_real_,
        PearsonR = NA_real_,
        MedianAbsDifference = NA_real_,
        MedianBroadWeight = NA_real_,
        MedianRefinedAggregatedWeight = NA_real_
      )
    )
  }

  b <- if (length(broad_features) == 1) {
    as.numeric(
      broad[broad_features, ]
    )
  } else {
    as.numeric(
      Matrix::colSums(
        broad[broad_features, , drop = FALSE]
      )
    )
  }

  r <- if (length(refined_features) == 1) {
    as.numeric(
      refined[refined_features, ]
    )
  } else {
    as.numeric(
      Matrix::colSums(
        refined[refined_features, , drop = FALSE]
      )
    )
  }

  data.table(
    BroadFamily = family,
    BroadFeatures = collapse_chr(
      broad_features
    ),
    RefinedFeatures = collapse_chr(
      refined_features
    ),
    Available = TRUE,
    SpearmanRho = safe_cor(
      b,
      r,
      method = "spearman"
    ),
    PearsonR = safe_cor(
      b,
      r,
      method = "pearson"
    ),
    MedianAbsDifference = median(
      abs(b - r),
      na.rm = TRUE
    ),
    MedianBroadWeight = median(
      b,
      na.rm = TRUE
    ),
    MedianRefinedAggregatedWeight = median(
      r,
      na.rm = TRUE
    )
  )
}

hierarchy_concordance <- rbindlist(
  list(
    add_hierarchy_row(
      "B",
      "B cells",
      "B cells"
    ),
    add_hierarchy_row(
      "Fibroblast_CAF",
      c("CAF-S1", "CAF-S4"),
      c("iCAF", "myCAF")
    ),
    add_hierarchy_row(
      "Endothelial",
      "Endothelial cells",
      "Endothelial cells"
    ),
    add_hierarchy_row(
      "Epithelial",
      "Epithelial cells",
      c(
        "Normal Epithelial cells",
        "Tumor Epithelial cells"
      )
    ),
    add_hierarchy_row(
      "Hepatocyte",
      "Hepatocytes",
      "Hepatocytes"
    ),
    add_hierarchy_row(
      "Myeloid",
      "Myeloid",
      c(
        "C1Q-TAM",
        "FCN1-TAM",
        "SPP1-TAM",
        "DCs"
      )
    ),
    add_hierarchy_row(
      "T_NK",
      c(
        "T cells",
        "NK cells"
      ),
      c(
        "CD4+ cells",
        "CD8-NK cells",
        "Proliferative T cells"
      )
    )
  ),
  fill = TRUE
)

fwrite(
  hierarchy_concordance,
  file.path(
    TABLE_DIR,
    "rctd_full_vs_fullfinal_hierarchy_concordance.tsv"
  ),
  sep = "\t"
)

# Refined PVL is retained separately rather than forced into a broad family.
if ("PVL" %in% rownames(refined)) {

  pvl_summary <- data.table(
    Feature = "PVL",
    Min = min(
      refined["PVL", ],
      na.rm = TRUE
    ),
    Median = median(
      refined["PVL", ],
      na.rm = TRUE
    ),
    Mean = mean(
      refined["PVL", ],
      na.rm = TRUE
    ),
    Max = max(
      refined["PVL", ],
      na.rm = TRUE
    ),
    PropPositive = mean(
      refined["PVL", ] > 0,
      na.rm = TRUE
    )
  )

} else {

  pvl_summary <- data.table(
    Feature = "PVL",
    Min = NA_real_,
    Median = NA_real_,
    Mean = NA_real_,
    Max = NA_real_,
    PropPositive = NA_real_
  )
}

fwrite(
  pvl_summary,
  file.path(
    TABLE_DIR,
    "rctd_fullfinal_PVL_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 9. Seurat command audit
# ==============================================================================

command_names <- safe(
  names(obj@commands),
  character()
)

command_audit <- rbindlist(
  lapply(command_names, function(nm) {

    cmd <- obj@commands[[nm]]

    data.table(
      Command = nm,
      Class = paste(
        class(cmd),
        collapse = ";"
      ),
      AssayUsed = collapse_chr(
        safe(cmd@assay.used, character())
      ),
      CallString = collapse_chr(
        safe(cmd@call.string, character())
      )
    )
  }),
  fill = TRUE
)

if (nrow(command_audit) == 0) {
  command_audit <- data.table(
    Command = character(),
    Class = character(),
    AssayUsed = character(),
    CallString = character()
  )
}

fwrite(
  command_audit,
  file.path(
    TABLE_DIR,
    "Seurat_command_provenance_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 10. Conservative interpretation / decision table
# ==============================================================================

all_nonnegative <- all(
  weight_qc$nNegative == 0
)

all_same_spots <- all(
  spot_identity_qc$SameSetVsObject
)

fullfinal_present <- "rctd_fullfinal" %in% RCTD_ASSAYS

mean_hierarchy_rho <- hierarchy_concordance[
  Available == TRUE,
  mean(
    SpearmanRho,
    na.rm = TRUE
  )
]

decision <- data.table(
  Question = c(
    "Are all four RCTD assays present?",
    "Do RCTD assays cover the same spot set as the object?",
    "Are RCTD values non-negative?",
    "Does rctd_full provide a broad multicellular layer?",
    "Does rctd_fullfinal provide a refined named-state layer?",
    "Is broad↔refined hierarchy numerically concordant?",
    "Can object-internal evidence alone prove publication provenance?"
  ),
  Result = c(
    length(missing_assays) == 0,
    all_same_spots,
    all_nonnegative,
    all(
      c(
        "B cells",
        "CAF-S1",
        "CAF-S4",
        "Endothelial cells",
        "Epithelial cells",
        "Hepatocytes",
        "Myeloid",
        "NK cells",
        "T cells"
      ) %in% feature_inventory[
        Assay == "rctd_full",
        Feature
      ]
    ),
    all(
      c(
        "iCAF",
        "myCAF",
        "C1Q-TAM",
        "FCN1-TAM",
        "SPP1-TAM",
        "Hepatocytes",
        "Tumor Epithelial cells"
      ) %in% feature_inventory[
        Assay == "rctd_fullfinal",
        Feature
      ]
    ),
    is.finite(mean_hierarchy_rho),
    FALSE
  ),
  Interpretation = c(
    "Required technical resource check",
    "Checks that comparisons are not driven by spot-set differences",
    "Necessary for interpretation as continuous mixture weights",
    "Candidate primary biological layer for M5-Bio.1A",
    "Candidate targeted interpretation layer for M5-Bio.1B",
    paste0(
      "Mean family-level Spearman rho = ",
      ifelse(
        is.finite(mean_hierarchy_rho),
        sprintf("%.3f", mean_hierarchy_rho),
        "NA"
      ),
      "; inspect individual families"
    ),
    paste0(
      "Object names/features can support hierarchy inference, ",
      "but formal author provenance should still be checked against ",
      "the publication/code if needed for Methods wording."
    )
  )
)

fwrite(
  decision,
  file.path(
    TABLE_DIR,
    "M5Bio_RCTD_hierarchy_decision_table.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 11. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_1_1_GSE272362_RCTD_hierarchy_audit_report.txt"
)

sink(report_file)

cat("M5-Bio.1.1 — GSE272362 RCTD HIERARCHY / PROVENANCE AUDIT\n")
cat("=========================================================\n\n")

cat("INPUT\n")
cat(INPUT_RDS, "\n\n")

cat("RCTD ASSAY INTERNAL PROVENANCE\n")
print(assay_provenance)
cat("\n")

cat("RCTD FEATURE INVENTORY\n")
print(feature_inventory)
cat("\n")

cat("RCTD WEIGHT QC\n")
print(weight_qc)
cat("\n")

cat("SPOT IDENTITY QC\n")
print(spot_identity_qc)
cat("\n")

cat("PAIRWISE SPOT-SET QC\n")
print(pairwise_spot_qc)
cat("\n")

cat("IMAGE-CONTEXT COVERAGE SUMMARY\n")
print(image_context_summary)
cat("\n")

cat("BROAD VS REFINED HIERARCHY CONCORDANCE\n")
print(hierarchy_concordance)
cat("\n")

cat("REFINED PVL SUMMARY\n")
print(pvl_summary)
cat("\n")

cat("EXPECTED FEATURE-LABEL CHECK\n")
cat(
  "Missing from rctd_full: ",
  ifelse(
    length(missing_broad_features) == 0,
    "none",
    collapse_chr(missing_broad_features)
  ),
  "\n",
  sep = ""
)
cat(
  "Missing from rctd_fullfinal: ",
  ifelse(
    length(missing_refined_features) == 0,
    "none",
    collapse_chr(missing_refined_features)
  ),
  "\n\n",
  sep = ""
)

cat("SEURAT COMMAND PROVENANCE\n")
if (nrow(command_audit) > 0) {
  print(command_audit)
} else {
  cat("No Seurat command history available.\n")
}
cat("\n")

cat("DECISION TABLE\n")
print(decision)
cat("\n")

cat("INTERPRETATION BOUNDARY\n")
cat(
  "- This audit does not test SE5 or SE7 biology.\n",
  "- rctd_full is evaluated as the candidate broad multicellular layer because\n",
  "  it contains nine broad, interpretable compartments.\n",
  "- rctd_fullfinal is evaluated as a candidate refined layer because it contains\n",
  "  named iCAF/myCAF, TAM, lymphoid, epithelial and hepatocyte states.\n",
  "- The word 'final' in an assay name is not by itself sufficient publication\n",
  "  provenance. Object-internal numerical hierarchy and, if needed, author code\n",
  "  should support final Methods wording.\n",
  "- PVL is not forced into a broad rctd_full family during hierarchy QC.\n",
  "- No broad cell-state screen should follow this audit.\n",
  sep = ""
)

sink()

cat("\nAudit complete.\n\n")

cat("Priority outputs:\n")
for (f in c(
  "RCTD_assay_feature_inventory.tsv",
  "RCTD_assay_internal_provenance.tsv",
  "RCTD_assay_weight_QC.tsv",
  "RCTD_spatial_image_coverage.tsv",
  "RCTD_image_context_coverage_summary.tsv",
  "rctd_full_vs_fullfinal_hierarchy_concordance.tsv",
  "M5Bio_RCTD_hierarchy_decision_table.tsv"
)) {
  cat(
    "  ",
    file.path(TABLE_DIR, f),
    "\n",
    sep = ""
  )
}

cat(
  "  ",
  report_file,
  "\n",
  sep = ""
)

cat(
  "\nAfter this audit is reviewed, M5-Bio.1A can be frozen before formal SE5/SE7 context analysis.\n"
)
