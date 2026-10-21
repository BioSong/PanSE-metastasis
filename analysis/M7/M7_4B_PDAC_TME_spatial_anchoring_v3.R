# ==============================================================================
# M7_4B_PDAC_TME_spatial_anchoring_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.4B targeted TME spatial anchoring of SE5 / SE7
#
# BIOLOGICAL LOGIC
#   M7.3B established site-dependent spatial realization of SE5 / SE7.
#   M7.4A showed that malignant-lineage plasticity is not a sufficient
#   explanation of these SE spatial phenotypes.
#
#   Here we adapt the PDAC Nature 2025 Visium logic:
#     - do NOT hard-annotate Visium spots as cell types;
#     - calculate continuous TME signature scores on all spots;
#     - interpret broad TME compartments first;
#     - then refine the fibroblast compartment into CAF states.
#
# PRE-SPECIFIED HIERARCHY
#   Broad TME:
#     Fibroblast, Macrophage, T cell, B cell, Plasma cell
#
#   CAF-state refinement:
#     myCAF, iCAF, apCAF
#
#   SE-centered mapping:
#     SE5: Fibroblast -> myCAF / iCAF / apCAF; Macrophage as comparator
#     SE7: T cell / B cell / Plasma cell / Macrophage
#
# IMPORTANT
#   - These signatures come directly from author Supplementary Table 9.
#   - This is NOT an all-TME screen.
#   - TAM subtypes are intentionally deferred unless broad macrophage results
#     justify refinement.
#   - myCAF contains TGFB1 in Table S9. Therefore TGFB1 is NOT tested here as
#     an independent validation variable.
#
# SPATIAL QUANTITY
#   For each spot:
#     LogNormalize(counts, scale.factor=10000)
#     SignatureScore = mean(log-normalized expression of available signature genes)
#
#   This follows the authors' Visium concept of continuous signature scoring,
#   but does NOT reproduce iStar super-resolution imputation because the full
#   barcode-level iStar output is not publicly available.
#
# SPATIAL AXIS
#   Tumour Core -> Tumour Inter -> Tumour Edge -> Juxta
#   -> Distal 3-4 -> Distal 5-6 -> Distal >=7
#
# PATIENT-LEVEL AGGREGATION
#   spot -> section x region mean
#        -> same-patient same-site sections equal-weight averaged
#        -> patient is the inferential unit
#
# DIRECT CONTRASTS
#   Edge_minus_Core
#   Juxta_minus_Edge
#   Juxta_minus_Distal3_4
#
# SENSITIVITY
#   Main: all Space Ranger filtered spots with >0 total gene-expression counts
#   Sensitivity: DetectedGenes >= 200
#   Frozen M7.3A spatial-region labels are NOT recalculated.
#
# VERSION: v3.0
# DATE: 2026-09-10
#
# VERSIONING RULE
#   Script filename increments for code fixes.
#   Result filenames remain unchanged unless the underlying analysis changes.
# ==============================================================================

VERSION <- "M7_4B_PDAC_TME_spatial_anchoring_v3.0"
cat("Running ", VERSION, "\n", sep = "")

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. Paths / settings
# ------------------------------------------------------------------------------

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"

raw_dir <- file.path(
  source_root,
  "GSE274557_RAW"
)

m73a_dir <- file.path(
  results_root,
  "M7_3A_tumour_boundary"
)

m73a_region_rds <- file.path(
  m73a_dir,
  "M7_3A_all_samples_spot_regions.rds"
)

m73b_dir <- file.path(
  results_root,
  "M7_3B_SE5_SE7_spatial_axis"
)

m73b_contrast_file <- file.path(
  m73b_dir,
  "M7_3B_patient_site_spatial_contrasts.tsv"
)

signature_audit_dir <- file.path(
  results_root,
  "M7_4B_TME_signature_resource_audit"
)

table9_file <- file.path(
  signature_audit_dir,
  "M7_4B_TME_selected_Table9_full.tsv"
)

out_dir <- file.path(
  results_root,
  "M7_4B_TME_spatial_anchoring"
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
  plot_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

EXPECTED_SECTIONS <- 48L
MIN_SPOTS_PER_SECTION_REGION <- 20L
LOGNORM_SCALE_FACTOR <- 10000

REGION_LEVELS <- c(
  "Tumour Core",
  "Tumour Inter",
  "Tumour Edge",
  "Juxta",
  "Distal 3-4",
  "Distal 5-6",
  "Distal >=7"
)

SITE_LEVELS <- c(
  "Primary",
  "LiM",
  "LuM",
  "PerM"
)

BROAD_SIGNATURES <- c(
  "Fibroblast",
  "Macrophage",
  "T_cell",
  "B_cell",
  "Plasma_cell"
)

CAF_SIGNATURES <- c(
  "myCAF",
  "iCAF",
  "apCAF"
)

ALL_SIGNATURES <- c(
  BROAD_SIGNATURES,
  CAF_SIGNATURES
)

SE5_CANDIDATES <- c(
  "Fibroblast",
  "myCAF",
  "iCAF",
  "apCAF",
  "Macrophage"
)

SE7_CANDIDATES <- c(
  "T_cell",
  "B_cell",
  "Plasma_cell",
  "Macrophage"
)

ANALYSIS_SETS <- data.frame(
  AnalysisSet = c(
    "Main_AllSpots",
    "Sensitivity_Genes_ge_200"
  ),
  MinDetectedGenes = c(
    0L,
    200L
  ),
  stringsAsFactors = FALSE
)

CONTRASTS <- data.frame(
  Contrast = c(
    "Edge_minus_Core",
    "Juxta_minus_Edge",
    "Juxta_minus_Distal3_4"
  ),
  RegionA = c(
    "Tumour Edge",
    "Juxta",
    "Juxta"
  ),
  RegionB = c(
    "Tumour Core",
    "Tumour Edge",
    "Distal 3-4"
  ),
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------------------------

required_pkgs <- c(
  "data.table",
  "Matrix",
  "Seurat",
  "ggplot2"
)

missing_pkgs <- required_pkgs[
  !vapply(
    required_pkgs,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(
  missing_pkgs
) > 0L) {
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

patient_number <- function(
  x
) {
  suppressWarnings(
    as.integer(
      gsub(
        "[^0-9]",
        "",
        as.character(
          x
        )
      )
    )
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
    ) ==
      norm_key(
        target
      )
  ]

  if (length(
    hit
  ) != 1L) {
    stop(
      "Could not uniquely locate H5 for ",
      sample_label,
      " (",
      gsm,
      "). Expected suffix ",
      suffix,
      "; found ",
      length(
        hit
      ),
      " candidate(s)."
    )
  }

  hit
}

normalize_signature_label <- function(
  x
) {
  y <- as.character(
    x
  )

  y <- gsub(
    "\u00A0",
    " ",
    y,
    fixed = TRUE
  )

  y <- trimws(
    y
  )

  y[
    grepl(
      "^myofibroblastic\\s*CAFs",
      y,
      ignore.case = TRUE
    )
  ] <- "myCAF"

  y[
    grepl(
      "^inflammatory\\s*CAFs",
      y,
      ignore.case = TRUE
    )
  ] <- "iCAF"

  y[
    grepl(
      "^antigen-presenting\\s*CAFs",
      y,
      ignore.case = TRUE
    )
  ] <- "apCAF"

  y[
    y == "T cell"
  ] <- "T_cell"

  y[
    y == "B cell"
  ] <- "B_cell"

  y[
    y == "Plasma cell"
  ] <- "Plasma_cell"

  y
}

split_gene_string <- function(
  x
) {
  if (length(
    x
  ) == 0L ||
      is.na(
        x
      ) ||
      !nzchar(
        trimws(
          as.character(
            x
          )
        )
      )) {
    return(
      character()
    )
  }

  y <- unlist(
    strsplit(
      as.character(
        x
      ),
      ",",
      fixed = TRUE
    ),
    use.names = FALSE
  )

  y <- trimws(
    y
  )

  y <- y[
    nzchar(
      y
    )
  ]

  unique(
    y
  )
}

clean_gene_vector <- function(
  x
) {
  y <- as.character(
    x
  )

  y <- trimws(
    y
  )

  y <- y[
    !is.na(
      y
    ) &
      nzchar(
        y
      ) &
      y != "NA" &
      !grepl(
        "^From PMID",
        y,
        ignore.case = TRUE
      )
  ]

  unique(
    y
  )
}

safe_wilcox_onesample <- function(
  x
) {
  x <- x[
    is.finite(
      x
    )
  ]

  n <- length(
    x
  )

  if (n < 3L) {
    return(
      c(
        N = n,
        Median = if (n > 0L) median(x) else NA_real_,
        Positive = sum(x > 0),
        Negative = sum(x < 0),
        Zero = sum(x == 0),
        P = NA_real_
      )
    )
  }

  p <- tryCatch(
    {
      suppressWarnings(
        wilcox.test(
          x,
          mu = 0,
          paired = FALSE,
          exact = FALSE
        )$p.value
      )
    },
    error = function(
      e
    ) {
      NA_real_
    }
  )

  c(
    N = n,
    Median = median(
      x
    ),
    Positive = sum(
      x > 0
    ),
    Negative = sum(
      x < 0
    ),
    Zero = sum(
      x == 0
    ),
    P = p
  )
}

safe_wilcox_paired <- function(
  x,
  y
) {
  ok <- is.finite(
    x
  ) &
    is.finite(
      y
    )

  x <- x[
    ok
  ]

  y <- y[
    ok
  ]

  n <- length(
    x
  )

  if (n < 3L) {
    return(
      c(
        N = n,
        MedianDifference = if (
          n > 0L
        ) {
          median(
            x - y
          )
        } else {
          NA_real_
        },
        P = NA_real_
      )
    )
  }

  p <- tryCatch(
    {
      suppressWarnings(
        wilcox.test(
          x,
          y,
          paired = TRUE,
          exact = FALSE
        )$p.value
      )
    },
    error = function(
      e
    ) {
      NA_real_
    }
  )

  c(
    N = n,
    MedianDifference = median(
      x - y
    ),
    P = p
  )
}

safe_spearman <- function(
  x,
  y
) {
  ok <- is.finite(
    x
  ) &
    is.finite(
      y
    )

  x <- x[
    ok
  ]

  y <- y[
    ok
  ]

  n <- length(
    x
  )

  if (n < 4L ||
      uniqueN(
        x
      ) < 3L ||
      uniqueN(
        y
      ) < 3L) {
    return(
      c(
        N = n,
        Rho = NA_real_,
        P = NA_real_
      )
    )
  }

  z <- tryCatch(
    {
      suppressWarnings(
        cor.test(
          x,
          y,
          method = "spearman",
          exact = FALSE
        )
      )
    },
    error = function(
      e
    ) {
      NULL
    }
  )

  if (is.null(
    z
  )) {
    return(
      c(
        N = n,
        Rho = NA_real_,
        P = NA_real_
      )
    )
  }

  c(
    N = n,
    Rho = unname(
      z$estimate
    ),
    P = z$p.value
  )
}

read_gene_expression_h5 <- function(
  h5_file
) {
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
        "Read10X_h5 returned multiple assays without a unique ",
        "'Gene Expression' assay: ",
        h5_file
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

  if (is.null(
    rownames(
      counts
    )
  ) ||
      is.null(
        colnames(
          counts
        )
      )) {
    stop(
      "Expression matrix lacks gene / spot names: ",
      h5_file
    )
  }

  counts
}

score_signatures_one_sample <- function(
  counts,
  signature_list,
  scale_factor = 10000
) {
  total_counts <- as.numeric(
    Matrix::colSums(
      counts
    )
  )

  valid_spot <- is.finite(
    total_counts
  ) &
    total_counts > 0

  if (!any(
    valid_spot
  )) {
    stop(
      "All H5 spots have zero/non-finite total counts."
    )
  }

  available_all <- unique(
    unlist(
      lapply(
        signature_list,
        function(
          genes
        ) {
          intersect(
            genes,
            rownames(
              counts
            )
          )
        }
      ),
      use.names = FALSE
    )
  )

  if (length(
    available_all
  ) == 0L) {
    stop(
      "No signature genes overlap expression matrix."
    )
  }

  # Score only spots with non-zero total counts. Zero-count spots have no
  # transcriptomic information and receive NA scores; they are excluded from
  # both the main and depth-sensitivity spatial summaries downstream.
  sig_counts_valid <- counts[
    available_all,
    valid_spot,
    drop = FALSE
  ]

  scale_vec <- scale_factor /
    total_counts[
      valid_spot
    ]

  norm_sig_valid <- sig_counts_valid %*%
    Matrix::Diagonal(
      x = scale_vec
    )

  norm_sig_valid <- log1p(
    norm_sig_valid
  )

  out <- vector(
    "list",
    length(
      signature_list
    )
  )

  names(
    out
  ) <- names(
    signature_list
  )

  for (sig in names(
    signature_list
  )) {
    genes <- intersect(
      signature_list[[sig]],
      rownames(
        norm_sig_valid
      )
    )

    full_score <- rep(
      NA_real_,
      ncol(
        counts
      )
    )

    if (length(
      genes
    ) > 0L) {
      full_score[
        valid_spot
      ] <- as.numeric(
        Matrix::colMeans(
          norm_sig_valid[
            genes,
            ,
            drop = FALSE
          ]
        )
      )
    }

    out[[sig]] <- full_score
  }

  as.data.table(
    out
  )
}

# ------------------------------------------------------------------------------
# 3. Load Table S9 and reconstruct the pre-specified signatures
# ------------------------------------------------------------------------------

if (!file.exists(
  table9_file
)) {
  stop(
    "Selected Table S9 TSV not found: ",
    table9_file
  )
}

table9 <- fread(
  table9_file,
  header = TRUE,
  sep = "\t",
  na.strings = c(
    "NA",
    ""
  ),
  check.names = FALSE
)

if (nrow(
  table9
) < 4L ||
    ncol(
      table9
    ) < 13L) {
  stop(
    "Unexpected Table S9 structure: ",
    nrow(
      table9
    ),
    " rows x ",
    ncol(
      table9
    ),
    " columns."
  )
}

# Convert only this small supplementary table to a base data.frame.
# This deliberately avoids data.table's j/with=FALSE semantics for fixed
# row/column extraction, which caused the v1 failure.
table9_df <- as.data.frame(
  table9,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Broad TME labels/genes are rows 1-2 of the exported Table S9.
broad_labels <- normalize_signature_label(
  unname(
    unlist(
      table9_df[
        1,
        ,
        drop = FALSE
      ],
      use.names = FALSE
    )
  )
)

broad_gene_cells <- unname(
  unlist(
    table9_df[
      2,
      ,
      drop = FALSE
    ],
    use.names = FALSE
  )
)

broad_map <- list()

for (j in seq_len(
  ncol(
    table9_df
  )
)) {
  lab <- broad_labels[j]

  if (!is.na(
    lab
  ) &&
      nzchar(
        lab
      ) &&
      lab %in% BROAD_SIGNATURES) {
    broad_map[[lab]] <- split_gene_string(
      broad_gene_cells[j]
    )
  }
}

# CAF-state labels are row 3; genes start at row 4 and run down each column.
state_labels <- normalize_signature_label(
  unname(
    unlist(
      table9_df[
        3,
        ,
        drop = FALSE
      ],
      use.names = FALSE
    )
  )
)

state_map <- list()

for (j in seq_len(
  ncol(
    table9_df
  )
)) {
  lab <- state_labels[j]

  if (!is.na(
    lab
  ) &&
      nzchar(
        lab
      ) &&
      lab %in% CAF_SIGNATURES) {
    genes <- clean_gene_vector(
      table9_df[
        4:nrow(
          table9_df
        ),
        j,
        drop = TRUE
      ]
    )

    state_map[[lab]] <- genes
  }
}

signature_list <- c(
  broad_map,
  state_map
)

missing_signatures <- setdiff(
  ALL_SIGNATURES,
  names(
    signature_list
  )
)

if (length(
  missing_signatures
) > 0L) {
  stop(
    "Failed to reconstruct required Table S9 signature(s): ",
    paste(
      missing_signatures,
      collapse = ", "
    )
  )
}

signature_list <- signature_list[
  ALL_SIGNATURES
]

if (any(
  vapply(
    signature_list,
    length,
    integer(1)
  ) == 0L
)) {
  stop(
    "One or more reconstructed signatures contain zero genes."
  )
}

cat(
  "Reconstructed Table S9 signatures: ",
  paste(
    paste0(
      names(
        signature_list
      ),
      "=",
      vapply(
        signature_list,
        length,
        integer(
          1
        )
      )
    ),
    collapse = " | "
  ),
  "\n",
  sep = ""
)

signature_definition <- rbindlist(
  lapply(
    names(
      signature_list
    ),
    function(
      sig
    ) {
      data.table(
        Signature = sig,
        Hierarchy = if (
          sig %in% BROAD_SIGNATURES
        ) {
          "Broad_TME"
        } else {
          "CAF_state"
        },
        Genes = paste(
          signature_list[[sig]],
          collapse = ";"
        ),
        NGenesDefined = length(
          signature_list[[sig]]
        )
      )
    }
  ),
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 4. Load formal 48-section spatial regions + H5 manifest
# ------------------------------------------------------------------------------

required_files <- c(
  m73a_region_rds,
  m73b_contrast_file
)

missing_files <- required_files[
  !file.exists(
    required_files
  )
]

if (length(
  missing_files
) > 0L) {
  stop(
    "Missing required upstream file(s): ",
    paste(
      missing_files,
      collapse = "; "
    )
  )
}

region_spot <- as.data.table(
  readRDS(
    m73a_region_rds
  )
)

required_region_cols <- c(
  "GSM",
  "CompositeSpotID",
  "Barcode",
  "SampleLabel",
  "PatientID",
  "Site",
  "SpatialRegion"
)

missing_region_cols <- setdiff(
  required_region_cols,
  names(
    region_spot
  )
)

if (length(
  missing_region_cols
) > 0L) {
  stop(
    "M7.3A region object missing required columns: ",
    paste(
      missing_region_cols,
      collapse = ", "
    )
  )
}

if (uniqueN(
  region_spot$SampleLabel
) != EXPECTED_SECTIONS) {
  stop(
    "Expected ",
    EXPECTED_SECTIONS,
    " formal M7.3A sections; found ",
    uniqueN(
      region_spot$SampleLabel
    ),
    "."
  )
}

if (anyDuplicated(
  region_spot$CompositeSpotID
)) {
  stop(
    "M7.3A CompositeSpotID is not unique."
  )
}

formal_manifest <- unique(
  region_spot[
    ,
    .(
      GSM,
      SampleLabel,
      PatientID,
      Site
    )
  ]
)

if (nrow(
  formal_manifest
) != EXPECTED_SECTIONS) {
  stop(
    "Expected ",
    EXPECTED_SECTIONS,
    " unique formal M7.3A sections; found ",
    nrow(
      formal_manifest
    ),
    "."
  )
}

if (anyNA(
  formal_manifest$GSM
) ||
    any(
      !nzchar(
        formal_manifest$GSM
      )
    )) {
  stop(
    "One or more formal M7.3A sections lack GSM identifiers."
  )
}

if (!dir.exists(
  raw_dir
)) {
  stop(
    "Raw GSE274557 directory not found: ",
    raw_dir
  )
}

h5_candidates <- list.files(
  raw_dir,
  pattern = "_filtered_feature_bc_matrix\\.h5$",
  full.names = TRUE,
  recursive = FALSE
)

if (length(
  h5_candidates
) == 0L) {
  stop(
    "No filtered_feature_bc_matrix.h5 files found under: ",
    raw_dir
  )
}

formal_manifest[
  ,
  H5Path := vapply(
    seq_len(
      .N
    ),
    function(
      ii
    ) {
      locate_sample_file(
        candidates = h5_candidates,
        gsm = GSM[ii],
        sample_label = SampleLabel[ii],
        suffix = "_filtered_feature_bc_matrix.h5"
      )
    },
    character(
      1
    )
  )
]

if (anyDuplicated(
  formal_manifest$H5Path
)) {
  stop(
    "The same H5 file was mapped to more than one formal section."
  )
}

formal_manifest[
  ,
  `:=`(
    PatientNumber = patient_number(
      PatientID
    ),
    SiteOrder = match(
      Site,
      SITE_LEVELS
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

# ------------------------------------------------------------------------------
# 5. Score all 48 formal sections on raw Visium spots
# ------------------------------------------------------------------------------

spot_score_list <- vector(
  "list",
  nrow(
    formal_manifest
  )
)

expression_qc_list <- vector(
  "list",
  nrow(
    formal_manifest
  )
)

gene_audit_list <- vector(
  "list",
  nrow(
    formal_manifest
  ) *
    length(
      ALL_SIGNATURES
    )
)

gene_audit_idx <- 1L

for (i in seq_len(
  nrow(
    formal_manifest
  )
)) {
  sample_label <- formal_manifest$SampleLabel[i]
  patient_id <- formal_manifest$PatientID[i]
  site <- formal_manifest$Site[i]
  h5_file <- formal_manifest$H5Path[i]

  cat(
    "[",
    i,
    "/",
    nrow(
      formal_manifest
    ),
    "] ",
    sample_label,
    " | ",
    patient_id,
    " | ",
    site,
    "\n",
    sep = ""
  )

  counts <- read_gene_expression_h5(
    h5_file
  )

  if (anyDuplicated(
    colnames(
      counts
    )
  )) {
    stop(
      "Duplicate H5 barcodes in ",
      sample_label,
      "."
    )
  }

  raw_total_counts <- Matrix::colSums(
    counts
  )

  raw_detected_genes <- Matrix::colSums(
    counts > 0
  )

  zero_total_h5 <- !is.finite(
    raw_total_counts
  ) |
    raw_total_counts <= 0

  n_zero_total_h5 <- sum(
    zero_total_h5
  )

  if (n_zero_total_h5 > 0L) {
    cat(
      "  QC: ",
      n_zero_total_h5,
      "/",
      length(
        raw_total_counts
      ),
      " H5 spot(s) have zero total counts; they will be excluded from TME scoring.\n",
      sep = ""
    )
  }

  if (n_zero_total_h5 == length(
    raw_total_counts
  )) {
    stop(
      "All H5 spots have zero total counts in ",
      sample_label,
      "."
    )
  }

  signature_scores <- score_signatures_one_sample(
    counts = counts,
    signature_list = signature_list,
    scale_factor = LOGNORM_SCALE_FACTOR
  )

  if (nrow(
    signature_scores
  ) != ncol(
    counts
  )) {
    stop(
      "Signature-score row count mismatch in ",
      sample_label,
      "."
    )
  }

  for (sig in ALL_SIGNATURES) {
    defined_genes <- signature_list[[sig]]
    overlapping_genes <- intersect(
      defined_genes,
      rownames(
        counts
      )
    )

    gene_audit_list[[gene_audit_idx]] <- data.table(
      SampleLabel = sample_label,
      PatientID = patient_id,
      Site = site,
      Signature = sig,
      NGenesDefined = length(
        defined_genes
      ),
      NGenesAvailable = length(
        overlapping_genes
      ),
      AvailableGenes = paste(
        overlapping_genes,
        collapse = ";"
      ),
      MissingGenes = paste(
        setdiff(
          defined_genes,
          overlapping_genes
        ),
        collapse = ";"
      )
    )

    gene_audit_idx <- gene_audit_idx + 1L
  }

  spot_dt <- data.table(
    Barcode = colnames(
      counts
    ),
    SampleLabel = sample_label,
    PatientID = patient_id,
    Site = site,
    CompositeSpotID = paste0(
      sample_label,
      "~",
      colnames(
        counts
      )
    ),
    TotalCounts = as.numeric(
      raw_total_counts
    ),
    DetectedGenes = as.numeric(
      raw_detected_genes
    ),
    ValidExpression = is.finite(
      raw_total_counts
    ) &
      raw_total_counts > 0 &
      is.finite(
        raw_detected_genes
      ) &
      raw_detected_genes > 0
  )

  spot_dt <- cbind(
    spot_dt,
    signature_scores
  )

  formal_sample_regions <- region_spot[
    SampleLabel == sample_label,
    .(
      CompositeSpotID,
      SpatialRegion
    )
  ]

  spot_dt <- merge(
    formal_sample_regions,
    spot_dt,
    by = "CompositeSpotID",
    all.x = TRUE,
    all.y = FALSE,
    sort = FALSE
  )

  if (nrow(
    spot_dt
  ) != nrow(
    formal_sample_regions
  )) {
    stop(
      "Spot merge changed formal M7.3A row count for ",
      sample_label,
      "."
    )
  }

  if (anyNA(
    spot_dt$DetectedGenes
  )) {
    stop(
      "One or more formal M7.3A spots failed to match H5 barcodes for ",
      sample_label,
      "."
    )
  }

  formal_zero_total <- sum(
    spot_dt$ValidExpression == FALSE,
    na.rm = TRUE
  )

  expression_qc_list[[i]] <- data.table(
    SampleLabel = sample_label,
    PatientID = patient_id,
    Site = site,
    H5Spots = ncol(
      counts
    ),
    H5ZeroTotalCountSpots = n_zero_total_h5,
    H5ZeroTotalCountFraction = n_zero_total_h5 /
      ncol(
        counts
      ),
    FormalM73ASpots = nrow(
      spot_dt
    ),
    FormalZeroTotalCountSpots = formal_zero_total,
    FormalZeroTotalCountFraction = if (
      nrow(
        spot_dt
      ) > 0L
    ) {
      formal_zero_total /
        nrow(
          spot_dt
        )
    } else {
      NA_real_
    }
  )

  spot_score_list[[i]] <- spot_dt

  rm(
    counts,
    signature_scores,
    spot_dt
  )

  invisible(
    gc()
  )
}

spot_scores <- rbindlist(
  spot_score_list,
  fill = TRUE,
  use.names = TRUE
)

gene_audit <- rbindlist(
  gene_audit_list,
  fill = TRUE,
  use.names = TRUE
)

expression_qc <- rbindlist(
  expression_qc_list,
  fill = TRUE,
  use.names = TRUE
)

cat(
  "Zero-count QC: ",
  sum(
    expression_qc$H5ZeroTotalCountSpots
  ),
  " H5 spot(s) total; ",
  sum(
    expression_qc$FormalZeroTotalCountSpots
  ),
  " occur in the frozen M7.3A formal spot set.\n",
  sep = ""
)

if (uniqueN(
  spot_scores$SampleLabel
) != EXPECTED_SECTIONS) {
  stop(
    "Spot signature table does not contain all ",
    EXPECTED_SECTIONS,
    " formal sections."
  )
}

if (anyDuplicated(
  spot_scores$CompositeSpotID
)) {
  stop(
    "Spot signature CompositeSpotID is not unique."
  )
}

# Require at least half of each very small curated signature to be present
# in every section; exact missing genes are retained in the audit table.
gene_availability_summary <- gene_audit[
  ,
  .(
    NSamples = uniqueN(
      SampleLabel
    ),
    MinGenesAvailable = min(
      NGenesAvailable
    ),
    MedianGenesAvailable = median(
      NGenesAvailable
    ),
    MaxGenesAvailable = max(
      NGenesAvailable
    ),
    MinAvailableFraction = min(
      NGenesAvailable /
        NGenesDefined
    )
  ),
  by = Signature
]

if (any(
  gene_availability_summary$MinAvailableFraction < 0.5
)) {
  stop(
    "At least one pre-specified TME signature has <50% gene availability ",
    "in one or more sections. Inspect M7_4B_signature_gene_audit.tsv."
  )
}

spot_scores[
  ,
  SpatialRegion := factor(
    as.character(
      SpatialRegion
    ),
    levels = REGION_LEVELS
  )
]

saveRDS(
  spot_scores,
  file.path(
    out_dir,
    "M7_4B_spot_TME_signature_scores.rds"
  )
)

# ------------------------------------------------------------------------------
# 6. Section x region summaries
# ------------------------------------------------------------------------------

section_region_list <- list()

for (i in seq_len(
  nrow(
    ANALYSIS_SETS
  )
)) {
  analysis_set <- ANALYSIS_SETS$AnalysisSet[i]
  min_genes <- ANALYSIS_SETS$MinDetectedGenes[i]

  dd <- spot_scores[
    ValidExpression == TRUE &
      DetectedGenes >= min_genes
  ]

  # data.table evaluates this explicit loop more safely than dynamic parse/eval.
  sec_observed <- dd[
    ,
    c(
      list(
        nSpots = .N
      ),
      lapply(
        .SD,
        function(
          z
        ) {
          mean(
            z,
            na.rm = TRUE
          )
        }
      )
    ),
    by = .(
      SampleLabel,
      PatientID,
      Site,
      SpatialRegion
    ),
    .SDcols = ALL_SIGNATURES
  ]

  section_meta <- unique(
    spot_scores[
      ,
      .(
        SampleLabel,
        PatientID,
        Site
      )
    ]
  )

  sec_grid <- section_meta[
    ,
    .(
      SpatialRegion = factor(
        REGION_LEVELS,
        levels = REGION_LEVELS
      )
    ),
    by = .(
      SampleLabel,
      PatientID,
      Site
    )
  ]

  sec <- merge(
    sec_grid,
    sec_observed,
    by = c(
      "SampleLabel",
      "PatientID",
      "Site",
      "SpatialRegion"
    ),
    all.x = TRUE,
    sort = FALSE
  )

  sec[
    is.na(
      nSpots
    ),
    nSpots := 0L
  ]

  sec[
    ,
    `:=`(
      AnalysisSet = analysis_set,
      MinDetectedGenes = min_genes,
      Eligible = nSpots >= MIN_SPOTS_PER_SECTION_REGION
    )
  ]

  section_region_list[[analysis_set]] <- sec
}

section_region <- rbindlist(
  section_region_list,
  fill = TRUE,
  use.names = TRUE
)

# ------------------------------------------------------------------------------
# 7. Patient x site x region: equal-section weighting
# ------------------------------------------------------------------------------

eligible_section_region <- section_region[
  Eligible == TRUE
]

patient_site_region <- eligible_section_region[
  ,
  c(
    list(
      nSectionsUsed = .N,
      SectionLabels = paste(
        sort(
          SampleLabel
        ),
        collapse = ";"
      ),
      MeanRegionSpotsPerSection = mean(
        nSpots
      )
    ),
    lapply(
      .SD,
      function(
        z
      ) {
        mean(
          z,
          na.rm = TRUE
        )
      }
    )
  ),
  by = .(
    AnalysisSet,
    MinDetectedGenes,
    PatientID,
    Site,
    SpatialRegion
  ),
  .SDcols = ALL_SIGNATURES
]

# ------------------------------------------------------------------------------
# 8. Long-format spatial profiles + site summaries
# ------------------------------------------------------------------------------

profile_long <- melt(
  patient_site_region,
  id.vars = c(
    "AnalysisSet",
    "MinDetectedGenes",
    "PatientID",
    "Site",
    "SpatialRegion",
    "nSectionsUsed",
    "SectionLabels",
    "MeanRegionSpotsPerSection"
  ),
  measure.vars = ALL_SIGNATURES,
  variable.name = "Signature",
  value.name = "Value"
)

profile_long[
  ,
  Signature := as.character(
    Signature
  )
]

profile_long[
  ,
  Hierarchy := fifelse(
    Signature %in% BROAD_SIGNATURES,
    "Broad_TME",
    "CAF_state"
  )
]

site_profile_summary <- profile_long[
  ,
  .(
    NPatients = uniqueN(
      PatientID
    ),
    Median = median(
      Value,
      na.rm = TRUE
    ),
    Q1 = as.numeric(
      quantile(
        Value,
        probs = 0.25,
        na.rm = TRUE,
        names = FALSE
      )
    ),
    Q3 = as.numeric(
      quantile(
        Value,
        probs = 0.75,
        na.rm = TRUE,
        names = FALSE
      )
    )
  ),
  by = .(
    AnalysisSet,
    Site,
    SpatialRegion,
    Hierarchy,
    Signature
  )
]

# ------------------------------------------------------------------------------
# 9. Direct patient-site spatial contrasts
# ------------------------------------------------------------------------------

wide <- dcast(
  patient_site_region,
  AnalysisSet +
    MinDetectedGenes +
    PatientID +
    Site ~ SpatialRegion,
  value.var = ALL_SIGNATURES
)

contrast_rows <- list()
contrast_idx <- 1L

for (r in seq_len(
  nrow(
    wide
  )
)) {
  for (sig in ALL_SIGNATURES) {
    for (j in seq_len(
      nrow(
        CONTRASTS
      )
    )) {
      contrast_name <- CONTRASTS$Contrast[j]
      region_a <- CONTRASTS$RegionA[j]
      region_b <- CONTRASTS$RegionB[j]

      col_a <- paste0(
        sig,
        "_",
        region_a
      )

      col_b <- paste0(
        sig,
        "_",
        region_b
      )

      value_a <- if (
        col_a %in% names(
          wide
        )
      ) {
        wide[[col_a]][r]
      } else {
        NA_real_
      }

      value_b <- if (
        col_b %in% names(
          wide
        )
      ) {
        wide[[col_b]][r]
      } else {
        NA_real_
      }

      delta <- if (
        is.finite(
          value_a
        ) &&
          is.finite(
            value_b
          )
      ) {
        value_a - value_b
      } else {
        NA_real_
      }

      contrast_rows[[contrast_idx]] <- data.table(
        AnalysisSet = wide$AnalysisSet[r],
        MinDetectedGenes = wide$MinDetectedGenes[r],
        PatientID = wide$PatientID[r],
        Site = wide$Site[r],
        Signature = sig,
        Hierarchy = if (
          sig %in% BROAD_SIGNATURES
        ) {
          "Broad_TME"
        } else {
          "CAF_state"
        },
        Contrast = contrast_name,
        RegionA = region_a,
        RegionB = region_b,
        RegionAValue = value_a,
        RegionBValue = value_b,
        Delta = delta
      )

      contrast_idx <- contrast_idx + 1L
    }
  }
}

patient_site_contrasts <- rbindlist(
  contrast_rows,
  fill = TRUE,
  use.names = TRUE
)

# ------------------------------------------------------------------------------
# 10. Site-level contrast summaries
# ------------------------------------------------------------------------------

contrast_summary_rows <- list()
summary_idx <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  for (site_name in SITE_LEVELS) {
    for (sig in ALL_SIGNATURES) {
      for (contrast_name in CONTRASTS$Contrast) {
        vals <- patient_site_contrasts[
          AnalysisSet == analysis_set &
            Site == site_name &
            Signature == sig &
            Contrast == contrast_name,
          Delta
        ]

        z <- safe_wilcox_onesample(
          vals
        )

        contrast_summary_rows[[summary_idx]] <- data.table(
          AnalysisSet = analysis_set,
          Site = site_name,
          Signature = sig,
          Hierarchy = if (
            sig %in% BROAD_SIGNATURES
          ) {
            "Broad_TME"
          } else {
            "CAF_state"
          },
          Contrast = contrast_name,
          N = as.integer(
            z["N"]
          ),
          MedianDelta = unname(
            z["Median"]
          ),
          Positive = as.integer(
            z["Positive"]
          ),
          Negative = as.integer(
            z["Negative"]
          ),
          Zero = as.integer(
            z["Zero"]
          ),
          P = unname(
            z["P"]
          )
        )

        summary_idx <- summary_idx + 1L
      }
    }
  }
}

site_contrast_summary <- rbindlist(
  contrast_summary_rows,
  fill = TRUE
)

site_contrast_summary[
  ,
  P_BH_within_site_contrast := p.adjust(
    P,
    method = "BH"
  ),
  by = .(
    AnalysisSet,
    Site,
    Contrast,
    Hierarchy
  )
]

# ------------------------------------------------------------------------------
# 11. SE5 / SE7 spatial contrasts vs targeted TME contrasts
# ------------------------------------------------------------------------------

se_contrasts <- fread(
  m73b_contrast_file
)

required_se_contrast_cols <- c(
  "AnalysisSet",
  "PatientID",
  "Site",
  "SE",
  "Contrast",
  "Delta"
)

missing_se_contrast_cols <- setdiff(
  required_se_contrast_cols,
  names(
    se_contrasts
  )
)

if (length(
  missing_se_contrast_cols
) > 0L) {
  stop(
    "M7.3B contrast table missing columns: ",
    paste(
      missing_se_contrast_cols,
      collapse = ", "
    )
  )
}

candidate_map <- rbindlist(
  list(
    data.table(
      SE = "SE5",
      Signature = SE5_CANDIDATES
    ),
    data.table(
      SE = "SE7",
      Signature = SE7_CANDIDATES
    )
  )
)

corr_rows <- list()
corr_idx <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  for (site_name in SITE_LEVELS) {
    for (contrast_name in CONTRASTS$Contrast) {
      for (m in seq_len(
        nrow(
          candidate_map
        )
      )) {
        se_name <- candidate_map$SE[m]
        sig <- candidate_map$Signature[m]

        se_dd <- se_contrasts[
          AnalysisSet == analysis_set &
            Site == site_name &
            SE == se_name &
            Contrast == contrast_name,
          .(
            PatientID,
            SEDelta = Delta
          )
        ]

        tme_dd <- patient_site_contrasts[
          AnalysisSet == analysis_set &
            Site == site_name &
            Signature == sig &
            Contrast == contrast_name,
          .(
            PatientID,
            TMEDelta = Delta
          )
        ]

        mm <- merge(
          se_dd,
          tme_dd,
          by = "PatientID",
          all = FALSE
        )

        z <- safe_spearman(
          mm$SEDelta,
          mm$TMEDelta
        )

        corr_rows[[corr_idx]] <- data.table(
          AnalysisSet = analysis_set,
          Site = site_name,
          SE = se_name,
          Signature = sig,
          CandidateLayer = if (
            se_name == "SE5" &&
              sig %in% CAF_SIGNATURES
          ) {
            "CAF_state_refinement"
          } else {
            "Broad_TME"
          },
          Contrast = contrast_name,
          N = as.integer(
            z["N"]
          ),
          Rho = unname(
            z["Rho"]
          ),
          P = unname(
            z["P"]
          )
        )

        corr_idx <- corr_idx + 1L
      }
    }
  }
}

se_tme_correlations <- rbindlist(
  corr_rows,
  fill = TRUE
)

se_tme_correlations[
  ,
  P_BH_within_SE_site_contrast := p.adjust(
    P,
    method = "BH"
  ),
  by = .(
    AnalysisSet,
    Site,
    SE,
    Contrast
  )
]

# ------------------------------------------------------------------------------
# 12. Matched cross-site comparison of TME spatial realization
# ------------------------------------------------------------------------------

site_pairs <- list(
  c(
    "LiM",
    "LuM"
  ),
  c(
    "LiM",
    "PerM"
  ),
  c(
    "LuM",
    "PerM"
  )
)

matched_rows <- list()
matched_summary_rows <- list()
matched_idx <- 1L
matched_summary_idx <- 1L

for (analysis_set in ANALYSIS_SETS$AnalysisSet) {
  dd <- patient_site_contrasts[
    AnalysisSet == analysis_set &
      is.finite(
        Delta
      )
  ]

  for (sig in ALL_SIGNATURES) {
    for (contrast_name in CONTRASTS$Contrast) {
      for (site_pair in site_pairs) {
        site_a <- site_pair[1]
        site_b <- site_pair[2]

        aa <- dd[
          Signature == sig &
            Contrast == contrast_name &
            Site == site_a,
          .(
            PatientID,
            DeltaA = Delta
          )
        ]

        bb <- dd[
          Signature == sig &
            Contrast == contrast_name &
            Site == site_b,
          .(
            PatientID,
            DeltaB = Delta
          )
        ]

        mm <- merge(
          aa,
          bb,
          by = "PatientID",
          all = FALSE
        )

        if (nrow(
          mm
        ) > 0L) {
          mm[
            ,
            `:=`(
              AnalysisSet = analysis_set,
              Signature = sig,
              Contrast = contrast_name,
              SiteA = site_a,
              SiteB = site_b,
              Difference_A_minus_B = DeltaA - DeltaB
            )
          ]

          matched_rows[[matched_idx]] <- mm
          matched_idx <- matched_idx + 1L
        }

        z <- safe_wilcox_paired(
          mm$DeltaA,
          mm$DeltaB
        )

        matched_summary_rows[[matched_summary_idx]] <- data.table(
          AnalysisSet = analysis_set,
          Signature = sig,
          Contrast = contrast_name,
          SiteA = site_a,
          SiteB = site_b,
          N = as.integer(
            z["N"]
          ),
          MedianDeltaA = if (
            nrow(
              mm
            ) > 0L
          ) {
            median(
              mm$DeltaA,
              na.rm = TRUE
            )
          } else {
            NA_real_
          },
          MedianDeltaB = if (
            nrow(
              mm
            ) > 0L
          ) {
            median(
              mm$DeltaB,
              na.rm = TRUE
            )
          } else {
            NA_real_
          },
          MedianDifference_A_minus_B = unname(
            z["MedianDifference"]
          ),
          P = unname(
            z["P"]
          )
        )

        matched_summary_idx <- matched_summary_idx + 1L
      }
    }
  }
}

matched_cross_site <- if (length(
  matched_rows
) > 0L) {
  rbindlist(
    matched_rows,
    fill = TRUE
  )
} else {
  data.table()
}

matched_cross_site_summary <- rbindlist(
  matched_summary_rows,
  fill = TRUE
)

matched_cross_site_summary[
  ,
  P_BH_within_sitepair_contrast := p.adjust(
    P,
    method = "BH"
  ),
  by = .(
    AnalysisSet,
    SiteA,
    SiteB,
    Contrast
  )
]

# ------------------------------------------------------------------------------
# 13. Sensitivity summaries
# ------------------------------------------------------------------------------

main_contrast <- patient_site_contrasts[
  AnalysisSet == "Main_AllSpots",
  .(
    PatientID,
    Site,
    Signature,
    Contrast,
    MainDelta = Delta
  )
]

sens_contrast <- patient_site_contrasts[
  AnalysisSet == "Sensitivity_Genes_ge_200",
  .(
    PatientID,
    Site,
    Signature,
    Contrast,
    SensDelta = Delta
  )
]

contrast_sensitivity <- merge(
  main_contrast,
  sens_contrast,
  by = c(
    "PatientID",
    "Site",
    "Signature",
    "Contrast"
  ),
  all = FALSE
)

contrast_sensitivity_summary <- contrast_sensitivity[
  is.finite(
    MainDelta
  ) &
    is.finite(
      SensDelta
    ),
  .(
    N = .N,
    SignAgreementRate = mean(
      sign(
        MainDelta
      ) ==
        sign(
          SensDelta
        )
    ),
    SpearmanRho = if (
      .N >= 4L
    ) {
      suppressWarnings(
        cor(
          MainDelta,
          SensDelta,
          method = "spearman"
        )
      )
    } else {
      NA_real_
    },
    MedianAbsDifference = median(
      abs(
        MainDelta - SensDelta
      )
    )
  ),
  by = .(
    Site,
    Signature,
    Contrast
  )
]

# ------------------------------------------------------------------------------
# 14. Save tables
# ------------------------------------------------------------------------------

safe_write_tsv(
  expression_qc,
  file.path(
    out_dir,
    "M7_4B_expression_zero_count_QC.tsv"
  )
)

safe_write_tsv(
  signature_definition,
  file.path(
    out_dir,
    "M7_4B_signature_definitions.tsv"
  )
)

safe_write_tsv(
  gene_audit,
  file.path(
    out_dir,
    "M7_4B_signature_gene_audit.tsv"
  )
)

safe_write_tsv(
  gene_availability_summary,
  file.path(
    out_dir,
    "M7_4B_signature_gene_availability_summary.tsv"
  )
)

safe_write_tsv(
  section_region,
  file.path(
    out_dir,
    "M7_4B_section_region_TME_scores.tsv"
  )
)

safe_write_tsv(
  patient_site_region,
  file.path(
    out_dir,
    "M7_4B_patient_site_region_TME_scores.tsv"
  )
)

safe_write_tsv(
  site_profile_summary,
  file.path(
    out_dir,
    "M7_4B_site_spatial_profile_summary.tsv"
  )
)

safe_write_tsv(
  patient_site_contrasts,
  file.path(
    out_dir,
    "M7_4B_patient_site_spatial_contrasts.tsv"
  )
)

safe_write_tsv(
  site_contrast_summary,
  file.path(
    out_dir,
    "M7_4B_site_spatial_contrast_summary.tsv"
  )
)

safe_write_tsv(
  se_tme_correlations,
  file.path(
    out_dir,
    "M7_4B_SE_TME_spatial_contrast_correlations.tsv"
  )
)

safe_write_tsv(
  matched_cross_site,
  file.path(
    out_dir,
    "M7_4B_matched_cross_site_TME_contrasts.tsv"
  )
)

safe_write_tsv(
  matched_cross_site_summary,
  file.path(
    out_dir,
    "M7_4B_matched_cross_site_TME_summary.tsv"
  )
)

safe_write_tsv(
  contrast_sensitivity_summary,
  file.path(
    out_dir,
    "M7_4B_contrast_sensitivity_summary.tsv"
  )
)

# ------------------------------------------------------------------------------
# 15. Plots
# ------------------------------------------------------------------------------

main_profile <- profile_long[
  AnalysisSet == "Main_AllSpots"
]

# A. Broad TME spatial profiles.
p_a <- ggplot(
  main_profile[
    Signature %in% BROAD_SIGNATURES
  ],
  aes(
    x = SpatialRegion,
    y = Value,
    group = PatientID
  )
) +
  geom_line(
    alpha = 0.16,
    linewidth = 0.35
  ) +
  stat_summary(
    aes(
      group = 1
    ),
    fun = median,
    geom = "line",
    linewidth = 0.9
  ) +
  stat_summary(
    aes(
      group = 1
    ),
    fun = median,
    geom = "point",
    size = 1.7
  ) +
  facet_grid(
    Signature ~ Site,
    scales = "free_y"
  ) +
  labs(
    x = "Spatial region",
    y = "Mean signature score",
    title = "Broad TME signature organization across the tumour-boundary axis",
    subtitle = "Patient-site unit; thin lines = patients, thick line = median"
  ) +
  theme_bw(
    base_size = 9
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  file.path(
    plot_dir,
    "M7_4B_A_broad_TME_spatial_profiles.pdf"
  ),
  p_a,
  width = 11,
  height = 10
)

# B. Fibroblast parent + CAF-state refinement.
p_b <- ggplot(
  main_profile[
    Signature %in% c(
      "Fibroblast",
      CAF_SIGNATURES
    )
  ],
  aes(
    x = SpatialRegion,
    y = Value,
    group = PatientID
  )
) +
  geom_line(
    alpha = 0.16,
    linewidth = 0.35
  ) +
  stat_summary(
    aes(
      group = 1
    ),
    fun = median,
    geom = "line",
    linewidth = 0.9
  ) +
  stat_summary(
    aes(
      group = 1
    ),
    fun = median,
    geom = "point",
    size = 1.7
  ) +
  facet_grid(
    Signature ~ Site,
    scales = "free_y"
  ) +
  labs(
    x = "Spatial region",
    y = "Mean signature score",
    title = "Fibroblast backbone and CAF-state spatial realization",
    subtitle = "CAF states are interpreted within the fibroblast hierarchy"
  ) +
  theme_bw(
    base_size = 9
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  file.path(
    plot_dir,
    "M7_4B_B_fibroblast_CAF_state_spatial_profiles.pdf"
  ),
  p_b,
  width = 11,
  height = 8.5
)

# C. SE5 contrast coupling to pre-specified TME candidates.
corr_main <- se_tme_correlations[
  AnalysisSet == "Main_AllSpots" &
    SE == "SE5"
]

p_c <- ggplot(
  corr_main,
  aes(
    x = Signature,
    y = Rho
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.35
  ) +
  geom_point(
    aes(
      shape = CandidateLayer
    ),
    size = 2
  ) +
  facet_grid(
    Contrast ~ Site
  ) +
  coord_cartesian(
    ylim = c(
      -1,
      1
    )
  ) +
  labs(
    x = "Pre-specified TME candidate",
    y = "Spearman rho",
    title = "SE5 spatial contrasts vs TME spatial contrasts",
    subtitle = "Site-specific patient-level coupling; no pooled inference"
  ) +
  theme_bw(
    base_size = 9
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  file.path(
    plot_dir,
    "M7_4B_C_SE5_TME_spatial_contrast_correlations.pdf"
  ),
  p_c,
  width = 11,
  height = 8
)

# D. SE7 contrast coupling to lymphoid/myeloid candidates.
corr_main_se7 <- se_tme_correlations[
  AnalysisSet == "Main_AllSpots" &
    SE == "SE7"
]

p_d <- ggplot(
  corr_main_se7,
  aes(
    x = Signature,
    y = Rho
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.35
  ) +
  geom_point(
    size = 2
  ) +
  facet_grid(
    Contrast ~ Site
  ) +
  coord_cartesian(
    ylim = c(
      -1,
      1
    )
  ) +
  labs(
    x = "Pre-specified TME candidate",
    y = "Spearman rho",
    title = "SE7 spatial contrasts vs lymphoid/myeloid spatial contrasts",
    subtitle = "Site-specific patient-level coupling; no pooled inference"
  ) +
  theme_bw(
    base_size = 9
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  file.path(
    plot_dir,
    "M7_4B_D_SE7_TME_spatial_contrast_correlations.pdf"
  ),
  p_d,
  width = 10,
  height = 8
)

# ------------------------------------------------------------------------------
# 16. Report
# ------------------------------------------------------------------------------

main_site_contrast <- site_contrast_summary[
  AnalysisSet == "Main_AllSpots"
]

main_corr <- se_tme_correlations[
  AnalysisSet == "Main_AllSpots"
]

main_cross_site <- matched_cross_site_summary[
  AnalysisSet == "Main_AllSpots"
]

report_lines <- c(
  paste0(
    "SCRIPT VERSION: ",
    VERSION
  ),
  "",
  "M7.4B targeted TME spatial anchoring",
  "====================================",
  "",
  "[DESIGN]",
  "Continuous author-derived TME signature scores are calculated on all raw",
  "Visium spots; spots are not hard-annotated as cell types.",
  "Broad compartments are interpreted first, followed by CAF-state refinement.",
  "",
  "[SIGNATURE HIERARCHY]",
  "Broad TME: Fibroblast, Macrophage, T cell, B cell, Plasma cell",
  "CAF states: myCAF, iCAF, apCAF",
  "SE5 candidates: Fibroblast -> myCAF/iCAF/apCAF; Macrophage comparator",
  "SE7 candidates: T cell/B cell/Plasma cell/Macrophage",
  "",
  "[IMPORTANT METHOD BOUNDARY]",
  "The original paper used iStar super-resolution imputation. This script uses",
  "the same curated Table S9 signatures but scores original Visium spots using",
  "mean log-normalized expression. It is an SE-centered adaptation, not an exact",
  "reproduction of the author's iStar analysis.",
  "",
  "[SIGNATURE DEFINITIONS]",
  paste(
    capture.output(
      print(
        signature_definition
      )
    ),
    collapse = "\n"
  ),
  "",
  "[GENE AVAILABILITY]",
  paste(
    capture.output(
      print(
        gene_availability_summary
      )
    ),
    collapse = "\n"
  ),
  "",
  "[ZERO-COUNT EXPRESSION QC]",
  "H5 columns with zero total gene-expression counts are treated as non-informative",
  "expression spots. They receive NA TME scores and are excluded from both the",
  "main and Genes>=200 spatial summaries; no expression value is imputed.",
  paste(
    capture.output(
      print(
        expression_qc[
          H5ZeroTotalCountSpots > 0 |
            FormalZeroTotalCountSpots > 0
        ]
      )
    ),
    collapse = "\n"
  ),
  "",
  "[FORMAL COHORT]",
  paste0(
    "Sections: ",
    uniqueN(
      spot_scores$SampleLabel
    )
  ),
  paste0(
    "Formal spots: ",
    nrow(
      spot_scores
    )
  ),
  "Pt-1B remains excluded because the frozen M7.3A formal cohort contains 48 sections.",
  "",
  "[MAIN SITE-LEVEL TME SPATIAL CONTRASTS]",
  paste(
    capture.output(
      print(
        main_site_contrast
      )
    ),
    collapse = "\n"
  ),
  "",
  "[MAIN SE-TME SPATIAL CONTRAST CORRELATIONS]",
  paste(
    capture.output(
      print(
        main_corr
      )
    ),
    collapse = "\n"
  ),
  "",
  "[MAIN MATCHED CROSS-SITE TME CONTRASTS]",
  paste(
    capture.output(
      print(
        main_cross_site
      )
    ),
    collapse = "\n"
  ),
  "",
  "[INTERPRETATION ORDER]",
  "1. First ask whether SE5 spatial organization follows the broad Fibroblast",
  "   backbone and/or Macrophage comparator.",
  "2. Only if Fibroblast is relevant, interpret myCAF/iCAF/apCAF as CAF-state",
  "   refinement rather than as three cell types parallel to Fibroblast.",
  "3. For SE7, assess T/B/Plasma/Macrophage without forcing a CAF-like story.",
  "4. Prioritize replication of the frozen M7.3B spatial contrasts, especially",
  "   the LiM-versus-PerM Juxta_minus_Edge difference for SE5.",
  "5. Nominal and BH-adjusted P values are exploratory support; effect direction,",
  "   cross-site pattern, patient consistency, and depth sensitivity are primary.",
  "6. Do not interpret TGFB1 as an independent myCAF validation in this stage",
  "   because TGFB1 is itself part of the Table S9 myCAF signature.",
  "",
  "[NEXT]",
  "Use these results to decide whether a narrower state-level follow-up is",
  "justified (for example a specific CAF state or, if broad macrophage is strong,",
  "selected TAM states)."
)

writeLines(
  report_lines,
  file.path(
    out_dir,
    "M7_4B_report.txt"
  )
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    out_dir,
    "M7_4B_sessionInfo.txt"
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
