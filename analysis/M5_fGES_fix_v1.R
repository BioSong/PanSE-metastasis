#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.3.3B v1 — Corrected state-restricted fGES anchoring of final T12 MPs
#
# PURPOSE
# -------
# Recompute the dataset-native fGES layer after fixing the section/status mapping
# problem detected in M5-Bio.3.3.
#
# The previous run used all 30 orig.ident values because no DiseaseStatus field
# was detected in the Seurat metadata. This script instead uses the FORMAL 22
# NMF sections as the authoritative section/status map:
#
#   PT: 10 sections
#   HM: 12 sections
#
# Therefore:
#   - PT MPs are correlated with fGES only within PT sections.
#   - HM MPs are correlated with fGES only within HM sections.
#   - Spots are NEVER treated as inferential replicates.
#   - Section-level Spearman rho is the basic observation.
#   - A patient-level sensitivity is added by taking the median rho across
#     multiple sections from the same patient before testing.
#
# IMPORTANT
# ---------
# - No NMF is rerun.
# - No MP definition is changed.
# - Hallmark / Reactome / GO-BP are NOT rerun.
# - No SE5/SE7 information is used.
# - fGES remains a supportive within-dataset functional layer, not independent
#   validation.
#
# INPUTS
# ------
# Final MP top50 genes:
#   .../M5_Bio_2_2B_GSE272362_final_T12_MP_v1/tables/
#   T12_final_MP_top50_genes.tsv
#
# Formal NMF section/status map:
#   .../M5_Bio_2_1_GSE272362_per_section_NMF/tables/
#   M5_Bio_2_1_v8_server_parallel_NMF_QC.tsv
#
# Spatial object:
#   ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/GSE272362/
#   PDAC_Updated.rds
#
# OUTPUT
# ------
# .../M5_Bio_3_3B_GSE272362_fGES_state_restricted_v1/
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(SeuratObject)
  library(ggplot2)
})

set.seed(20260928)

# ==============================================================================
# 0. Paths and parameters
# ==============================================================================

BASE <- "./SE_metastasis"

ROOT <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring"
)

MP_GENE_FILE <- file.path(
  ROOT,
  "M5_Bio_2_2B_GSE272362_final_T12_MP_v1",
  "tables",
  "T12_final_MP_top50_genes.tsv"
)

NMF_QC_FILE <- file.path(
  ROOT,
  "M5_Bio_2_1_GSE272362_per_section_NMF",
  "tables",
  "M5_Bio_2_1_v8_server_parallel_NMF_QC.tsv"
)

SPATIAL_RDS <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362",
  "PDAC_Updated.rds"
)

OUT_DIR <- file.path(
  ROOT,
  "M5_Bio_3_3B_GSE272362_fGES_state_restricted_v1"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
FIGURE_DIR <- file.path(OUT_DIR, "figures")
RDS_DIR <- file.path(OUT_DIR, "rds")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, FIGURE_DIR, RDS_DIR, REPORT_DIR)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

SECTION_META_COL <- "orig.ident"
SPATIAL_ASSAY <- "Spatial"
FGES_ASSAY <- "fges"

MIN_SPOTS_PER_SECTION <- 100L
MIN_SECTIONS_FOR_TEST <- 4L
MIN_PATIENTS_FOR_TEST <- 4L
TOP_N_FGES <- 6L

EXPECTED_PT_SECTIONS <- 10L
EXPECTED_HM_SECTIONS <- 12L

# ==============================================================================
# 1. Helpers
# ==============================================================================

get_assay_data_safe <- function(
    obj,
    assay_name,
    layer_name = "data"
) {
  if (!assay_name %in% Assays(obj)) {
    stop(
      "Assay not found: ",
      assay_name
    )
  }

  x <- tryCatch(
    SeuratObject::LayerData(
      obj,
      assay = assay_name,
      layer = layer_name
    ),
    error = function(e) NULL
  )

  if (is.null(x)) {
    x <- tryCatch(
      Seurat::GetAssayData(
        obj,
        assay = assay_name,
        slot = layer_name
      ),
      error = function(e) NULL
    )
  }

  if (is.null(x)) {
    stop(
      "Could not retrieve assay data: ",
      assay_name
    )
  }

  x
}


compute_sparse_gene_z_score <- function(
    expr,
    gene_sets
) {
  needed <- unique(
    unlist(
      gene_sets,
      use.names = FALSE
    )
  )

  genes <- intersect(
    needed,
    rownames(expr)
  )

  if (length(genes) == 0L) {
    stop("No MP genes are present in the spatial assay.")
  }

  x <- expr[
    genes,
    ,
    drop = FALSE
  ]

  gene_mean <- Matrix::rowMeans(x)
  gene_sq_mean <- Matrix::rowMeans(x ^ 2)

  gene_sd <- sqrt(
    pmax(
      gene_sq_mean - gene_mean ^ 2,
      0
    )
  )

  score_list <- list()
  coverage_rows <- list()

  for (mp in names(gene_sets)) {
    requested <- unique(
      gene_sets[[mp]]
    )

    present <- intersect(
      requested,
      rownames(x)
    )

    valid <- present[
      is.finite(
        gene_sd[present]
      ) &
        gene_sd[present] > 0
    ]

    coverage_rows[[mp]] <- data.table(
      MP_ID = mp,
      nGenesRequested = length(requested),
      nGenesPresent = length(present),
      nGenesUsed = length(valid),
      FractionUsed = length(valid) / length(requested),
      MissingGenes = paste(
        setdiff(
          requested,
          present
        ),
        collapse = " | "
      )
    )

    if (length(valid) == 0L) {
      stop(
        "No usable spatial genes for MP: ",
        mp
      )
    }

    xv <- x[
      valid,
      ,
      drop = FALSE
    ]

    inv_sd <- 1 / gene_sd[
      valid
    ]

    weighted <- Matrix::Diagonal(
      x = inv_sd
    ) %*% xv

    constant <- mean(
      gene_mean[
        valid
      ] /
        gene_sd[
          valid
        ]
    )

    score_list[[mp]] <- as.numeric(
      Matrix::colMeans(
        weighted
      ) - constant
    )
  }

  score_mat <- do.call(
    rbind,
    score_list
  )

  rownames(score_mat) <- names(
    score_list
  )

  colnames(score_mat) <- colnames(
    x
  )

  list(
    scores = score_mat,
    coverage = rbindlist(
      coverage_rows,
      fill = TRUE
    )
  )
}


safe_wilcox_p <- function(
    x,
    min_n
) {
  x <- x[
    is.finite(x)
  ]

  if (length(x) < min_n ||
      !any(x != 0)) {
    return(NA_real_)
  }

  tryCatch(
    suppressWarnings(
      wilcox.test(
        x,
        mu = 0,
        exact = FALSE
      )$p.value
    ),
    error = function(e) NA_real_
  )
}


summarize_correlations <- function(
    section_cor,
    patient_level = FALSE
) {
  if (nrow(section_cor) == 0L) {
    return(data.table())
  }

  if (!patient_level) {
    dt <- copy(
      section_cor
    )

    out <- dt[
      ,
      .(
        nSections = .N,
        nPatients = uniqueN(PatientID),
        MedianRho = as.numeric(
          median(SpearmanRho)
        ),
        MeanRho = as.numeric(
          mean(SpearmanRho)
        ),
        Q25Rho = as.numeric(
          quantile(
            SpearmanRho,
            0.25,
            names = FALSE
          )
        ),
        Q75Rho = as.numeric(
          quantile(
            SpearmanRho,
            0.75,
            names = FALSE
          )
        ),
        FractionPositive = as.numeric(
          mean(SpearmanRho > 0)
        ),
        FractionNegative = as.numeric(
          mean(SpearmanRho < 0)
        ),
        P_section = safe_wilcox_p(
          SpearmanRho,
          MIN_SECTIONS_FOR_TEST
        )
      ),
      by = .(
        MP_ID,
        DiseaseStatus,
        fGES
      )
    ]

    out[
      ,
      FDR_section_byMP := p.adjust(
        P_section,
        method = "BH"
      ),
      by = MP_ID
    ]

    return(out)
  }

  patient_dt <- section_cor[
    ,
    .(
      PatientRho = as.numeric(
        median(SpearmanRho)
      ),
      nSectionsPatient = .N
    ),
    by = .(
      MP_ID,
      DiseaseStatus,
      fGES,
      PatientID
    )
  ]

  out <- patient_dt[
    ,
    .(
      nPatients = .N,
      MedianPatientRho = as.numeric(
        median(PatientRho)
      ),
      MeanPatientRho = as.numeric(
        mean(PatientRho)
      ),
      FractionPatientsPositive = as.numeric(
        mean(PatientRho > 0)
      ),
      FractionPatientsNegative = as.numeric(
        mean(PatientRho < 0)
      ),
      P_patient = safe_wilcox_p(
        PatientRho,
        MIN_PATIENTS_FOR_TEST
      )
    ),
    by = .(
      MP_ID,
      DiseaseStatus,
      fGES
    )
  ]

  out[
    ,
    FDR_patient_byMP := p.adjust(
      P_patient,
      method = "BH"
    ),
    by = MP_ID
  ]

  list(
    patient_level = patient_dt,
    summary = out
  )
}


build_top_fges_table <- function(
    summary_dt,
    top_n = 6L
) {
  if (nrow(summary_dt) == 0L) {
    return(data.table())
  }

  rows <- list()
  idx <- 0L

  for (mp in unique(
    summary_dt$MP_ID
  )) {
    x <- summary_dt[
      MP_ID == mp
    ]

    pos <- x[
      is.finite(MedianRho)
    ]

    data.table::setorderv(
      pos,
      c(
        "MedianRho",
        "fGES"
      ),
      c(
        -1L,
        1L
      )
    )

    pos <- head(
      pos,
      top_n
    )

    if (nrow(pos) > 0L) {
      pos[
        ,
        Direction := "Positive"
      ]

      pos[
        ,
        Rank := seq_len(.N)
      ]

      idx <- idx + 1L
      rows[[idx]] <- pos
    }

    neg <- x[
      is.finite(MedianRho)
    ]

    data.table::setorderv(
      neg,
      c(
        "MedianRho",
        "fGES"
      ),
      c(
        1L,
        1L
      )
    )

    neg <- head(
      neg,
      top_n
    )

    if (nrow(neg) > 0L) {
      neg[
        ,
        Direction := "Negative"
      ]

      neg[
        ,
        Rank := seq_len(.N)
      ]

      idx <- idx + 1L
      rows[[idx]] <- neg
    }
  }

  rbindlist(
    rows,
    fill = TRUE
  )
}


plot_fges_heatmap <- function(
    summary_dt,
    out_file
) {
  plot_dt <- copy(
    summary_dt
  )

  if (nrow(plot_dt) == 0L) {
    return(invisible(NULL))
  }

  mp_order <- c(
    sort(
      unique(
        plot_dt$MP_ID[
          plot_dt$DiseaseStatus == "PT"
        ]
      )
    ),
    sort(
      unique(
        plot_dt$MP_ID[
          plot_dt$DiseaseStatus == "HM"
        ]
      )
    )
  )

  plot_dt[
    ,
    MP_ID := factor(
      MP_ID,
      levels = mp_order
    )
  ]

  p <- ggplot(
    plot_dt,
    aes(
      x = fGES,
      y = MP_ID,
      fill = MedianRho
    )
  ) +
    geom_tile() +
    scale_fill_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      limits = c(-1, 1)
    ) +
    labs(
      x = NULL,
      y = NULL,
      fill = "Median\nsection rho",
      title = "State-restricted spatial MP association with dataset-native fGES"
    ) +
    theme_bw(
      base_size = 9
    ) +
    theme(
      axis.text.x = element_text(
        angle = 60,
        hjust = 1,
        vjust = 1
      ),
      panel.grid = element_blank()
    )

  ggsave(
    out_file,
    p,
    width = 11,
    height = 5.4
  )

  invisible(NULL)
}


plot_section_rho_distribution <- function(
    section_cor,
    top_table,
    out_file
) {
  if (nrow(section_cor) == 0L ||
      nrow(top_table) == 0L) {
    return(invisible(NULL))
  }

  keep <- unique(
    top_table[
      Direction == "Positive" &
        Rank <= 3L,
      .(
        MP_ID,
        fGES
      )
    ]
  )

  plot_dt <- merge(
    section_cor,
    keep,
    by = c(
      "MP_ID",
      "fGES"
    ),
    all = FALSE
  )

  if (nrow(plot_dt) == 0L) {
    return(invisible(NULL))
  }

  plot_dt[
    ,
    MP_fGES := paste0(
      MP_ID,
      " :: ",
      fGES
    )
  ]

  p <- ggplot(
    plot_dt,
    aes(
      x = MP_fGES,
      y = SpearmanRho
    )
  ) +
    geom_hline(
      yintercept = 0,
      linetype = 2
    ) +
    geom_boxplot(
      outlier.shape = NA
    ) +
    geom_jitter(
      width = 0.12,
      height = 0,
      size = 1.4
    ) +
    coord_flip() +
    labs(
      x = NULL,
      y = "Section-level Spearman rho",
      title = "Section-level support for top positive MP–fGES associations"
    ) +
    theme_bw(
      base_size = 9
    )

  ggsave(
    out_file,
    p,
    width = 8.5,
    height = max(
      5.5,
      uniqueN(
        plot_dt$MP_fGES
      ) * 0.32
    )
  )

  invisible(NULL)
}

# ==============================================================================
# 2. Load final MP definitions and formal section map
# ==============================================================================

for (f in c(
  MP_GENE_FILE,
  NMF_QC_FILE,
  SPATIAL_RDS
)) {
  if (!file.exists(f)) {
    stop(
      "Required input file not found: ",
      f
    )
  }
}

mp_gene_dt <- fread(
  MP_GENE_FILE
)

required_mp_cols <- c(
  "MP_ID",
  "DiseaseStatus",
  "GeneRank",
  "Gene"
)

missing_mp_cols <- setdiff(
  required_mp_cols,
  names(mp_gene_dt)
)

if (length(missing_mp_cols) > 0L) {
  stop(
    "MP gene file missing columns: ",
    paste(
      missing_mp_cols,
      collapse = ", "
    )
  )
}

mp_sets <- split(
  mp_gene_dt[
    order(
      MP_ID,
      GeneRank
    )
  ]$Gene,
  mp_gene_dt[
    order(
      MP_ID,
      GeneRank
    )
  ]$MP_ID
)

mp_sets <- lapply(
  mp_sets,
  unique
)

mp_status_dt <- unique(
  mp_gene_dt[
    ,
    .(
      MP_ID,
      DiseaseStatus
    )
  ]
)

mp_status <- setNames(
  mp_status_dt$DiseaseStatus,
  mp_status_dt$MP_ID
)

qc <- fread(
  NMF_QC_FILE
)

required_qc_cols <- c(
  "ImageName",
  "PatientID",
  "DiseaseStatus",
  "CompletedAllRanks"
)

missing_qc_cols <- setdiff(
  required_qc_cols,
  names(qc)
)

if (length(missing_qc_cols) > 0L) {
  stop(
    "NMF QC file missing columns: ",
    paste(
      missing_qc_cols,
      collapse = ", "
    )
  )
}

formal_sections <- unique(
  qc[
    CompletedAllRanks == TRUE &
      DiseaseStatus %in% c(
        "PT",
        "HM"
      ),
    .(
      ImageName,
      PatientID,
      DiseaseStatus
    )
  ]
)

if (anyDuplicated(
  formal_sections$ImageName
)) {
  stop(
    "Formal ImageName values are not unique."
  )
}

n_pt <- formal_sections[
  DiseaseStatus == "PT",
  .N
]

n_hm <- formal_sections[
  DiseaseStatus == "HM",
  .N
]

if (n_pt != EXPECTED_PT_SECTIONS ||
    n_hm != EXPECTED_HM_SECTIONS) {
  stop(
    "Expected formal sections PT/HM = ",
    EXPECTED_PT_SECTIONS,
    "/",
    EXPECTED_HM_SECTIONS,
    "; observed ",
    n_pt,
    "/",
    n_hm,
    "."
  )
}

fwrite(
  formal_sections,
  file.path(
    TABLE_DIR,
    "formal_22_section_status_map.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 3. Load spatial object and enforce exact section matching
# ==============================================================================

obj <- readRDS(
  SPATIAL_RDS
)

if (!inherits(
  obj,
  "Seurat"
)) {
  stop(
    "Spatial input is not a Seurat object."
  )
}

meta <- obj[[]]

if (!SECTION_META_COL %in% names(meta)) {
  stop(
    "Required spatial section column not found: ",
    SECTION_META_COL
  )
}

spatial_section_values <- unique(
  as.character(
    meta[[SECTION_META_COL]]
  )
)

missing_formal_sections <- setdiff(
  formal_sections$ImageName,
  spatial_section_values
)

if (length(missing_formal_sections) > 0L) {
  stop(
    "These formal NMF sections are absent from spatial metadata ",
    SECTION_META_COL,
    ":\n",
    paste(
      missing_formal_sections,
      collapse = "\n"
    )
  )
}

extra_spatial_sections <- setdiff(
  spatial_section_values,
  formal_sections$ImageName
)

section_map <- setNames(
  formal_sections$DiseaseStatus,
  formal_sections$ImageName
)

patient_map <- setNames(
  formal_sections$PatientID,
  formal_sections$ImageName
)

meta_dt <- data.table(
  Spot = rownames(meta),
  ImageName = as.character(
    meta[[SECTION_META_COL]]
  )
)

meta_dt[
  ,
  FormalStatus := unname(
    section_map[
      ImageName
    ]
  )
]

meta_dt[
  ,
  PatientID := unname(
    patient_map[
      ImageName
    ]
  )
]

meta_dt[
  ,
  IncludedFormal22 := !is.na(
    FormalStatus
  )
]

section_spot_audit <- meta_dt[
  ,
  .(
    nSpots = .N,
    IncludedFormal22 = any(
      IncludedFormal22
    ),
    FormalStatus = {
      z <- unique(
        FormalStatus[
          !is.na(
            FormalStatus
          )
        ]
      )

      if (length(z) == 1L) {
        z
      } else {
        NA_character_
      }
    },
    PatientID = {
      z <- unique(
        PatientID[
          !is.na(
            PatientID
          )
        ]
      )

      if (length(z) == 1L) {
        z
      } else {
        NA_character_
      }
    }
  ),
  by = ImageName
]

data.table::setorderv(
  section_spot_audit,
  c(
    "IncludedFormal22",
    "FormalStatus",
    "ImageName"
  ),
  c(
    -1L,
    1L,
    1L
  )
)

fwrite(
  section_spot_audit,
  file.path(
    TABLE_DIR,
    "spatial_section_spot_audit.tsv"
  ),
  sep = "\t"
)

fwrite(
  data.table(
    ExtraSpatialSection = extra_spatial_sections
  ),
  file.path(
    TABLE_DIR,
    "excluded_nonformal_spatial_sections.tsv"
  ),
  sep = "\t"
)

formal_spots <- meta_dt[
  IncludedFormal22 == TRUE,
  Spot
]

if (length(formal_spots) == 0L) {
  stop(
    "No spots belong to the formal 22 sections."
  )
}

# ==============================================================================
# 4. Compute MP scores and align fGES within the formal 22 sections
# ==============================================================================

spatial_expr <- get_assay_data_safe(
  obj,
  SPATIAL_ASSAY,
  "data"
)

fges_mat <- get_assay_data_safe(
  obj,
  FGES_ASSAY,
  "data"
)

common_spots <- Reduce(
  intersect,
  list(
    formal_spots,
    colnames(
      spatial_expr
    ),
    colnames(
      fges_mat
    )
  )
)

if (length(common_spots) == 0L) {
  stop(
    "No common formal spots among Spatial assay and fGES assay."
  )
}

spatial_expr <- spatial_expr[
  ,
  common_spots,
  drop = FALSE
]

fges_mat <- fges_mat[
  ,
  common_spots,
  drop = FALSE
]

meta_formal <- meta_dt[
  match(
    common_spots,
    Spot
  )
]

if (!identical(
  meta_formal$Spot,
  common_spots
)) {
  stop(
    "Spot metadata could not be aligned exactly."
  )
}

message(
  "[INFO] Formal spots retained: ",
  length(common_spots)
)

score_res <- compute_sparse_gene_z_score(
  expr = spatial_expr,
  gene_sets = mp_sets
)

mp_score_mat <- score_res$scores

coverage <- merge(
  score_res$coverage,
  mp_status_dt,
  by = "MP_ID",
  all.x = TRUE,
  sort = FALSE
)

fwrite(
  coverage,
  file.path(
    TABLE_DIR,
    "MP_gene_coverage_in_formal22_spatial.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. State-restricted section-level MP–fGES correlations
# ==============================================================================

section_rows <- list()
idx <- 0L

for (sec in formal_sections$ImageName) {
  sec_status <- formal_sections[
    ImageName == sec,
    DiseaseStatus
  ]

  sec_patient <- formal_sections[
    ImageName == sec,
    PatientID
  ]

  sec_spots <- meta_formal[
    ImageName == sec,
    Spot
  ]

  sec_spots <- intersect(
    sec_spots,
    colnames(
      mp_score_mat
    )
  )

  if (length(sec_spots) < MIN_SPOTS_PER_SECTION) {
    warning(
      "Skipping section ",
      sec,
      ": only ",
      length(sec_spots),
      " matched spots."
    )

    next
  }

  eligible_mps <- names(
    mp_status
  )[
    mp_status == sec_status
  ]

  for (mp in eligible_mps) {
    x <- as.numeric(
      mp_score_mat[
        mp,
        sec_spots
      ]
    )

    if (all(!is.finite(x)) ||
        sd(
          x[
            is.finite(x)
          ]
        ) == 0) {
      next
    }

    for (fg in rownames(
      fges_mat
    )) {
      y <- as.numeric(
        fges_mat[
          fg,
          sec_spots
        ]
      )

      ok <- is.finite(x) &
        is.finite(y)

      if (sum(ok) < MIN_SPOTS_PER_SECTION) {
        next
      }

      if (sd(y[ok]) == 0) {
        next
      }

      rho <- suppressWarnings(
        cor(
          x[ok],
          y[ok],
          method = "spearman"
        )
      )

      idx <- idx + 1L

      section_rows[[idx]] <- data.table(
        MP_ID = mp,
        DiseaseStatus = sec_status,
        ImageName = sec,
        PatientID = sec_patient,
        fGES = fg,
        nSpots = sum(ok),
        SpearmanRho = as.numeric(
          rho
        )
      )
    }
  }
}

if (length(section_rows) == 0L) {
  stop(
    "No state-restricted MP–fGES correlations were produced."
  )
}

section_cor <- rbindlist(
  section_rows,
  fill = TRUE
)

fwrite(
  section_cor,
  file.path(
    TABLE_DIR,
    "MP_fGES_formal22_section_level_correlations.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Section-level and patient-level summaries
# ==============================================================================

section_summary <- summarize_correlations(
  section_cor = section_cor,
  patient_level = FALSE
)

patient_res <- summarize_correlations(
  section_cor = section_cor,
  patient_level = TRUE
)

patient_level <- patient_res$patient_level
patient_summary <- patient_res$summary

summary_combined <- merge(
  section_summary,
  patient_summary,
  by = c(
    "MP_ID",
    "DiseaseStatus",
    "fGES"
  ),
  all = TRUE,
  sort = FALSE
)

fwrite(
  section_summary,
  file.path(
    TABLE_DIR,
    "MP_fGES_formal22_section_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  patient_level,
  file.path(
    TABLE_DIR,
    "MP_fGES_formal22_patient_level_correlations.tsv"
  ),
  sep = "\t"
)

fwrite(
  patient_summary,
  file.path(
    TABLE_DIR,
    "MP_fGES_formal22_patient_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  summary_combined,
  file.path(
    TABLE_DIR,
    "MP_fGES_formal22_combined_summary.tsv"
  ),
  sep = "\t"
)

top_fges <- build_top_fges_table(
  section_summary,
  top_n = TOP_N_FGES
)

fwrite(
  top_fges,
  file.path(
    TABLE_DIR,
    "MP_fGES_formal22_top_positive_negative.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 7. Figures
# ==============================================================================

plot_fges_heatmap(
  summary_dt = section_summary,
  out_file = file.path(
    FIGURE_DIR,
    "MP_fGES_formal22_state_restricted_heatmap.pdf"
  )
)

plot_section_rho_distribution(
  section_cor = section_cor,
  top_table = top_fges,
  out_file = file.path(
    FIGURE_DIR,
    "MP_fGES_formal22_top_positive_section_distributions.pdf"
  )
)

# ==============================================================================
# 8. Save compact result object
# ==============================================================================

saveRDS(
  list(
    parameters = list(
      section_metadata_column = SECTION_META_COL,
      spatial_assay = SPATIAL_ASSAY,
      fges_assay = FGES_ASSAY,
      min_spots_per_section = MIN_SPOTS_PER_SECTION,
      min_sections_for_test = MIN_SECTIONS_FOR_TEST,
      min_patients_for_test = MIN_PATIENTS_FOR_TEST
    ),
    formal_sections = formal_sections,
    spatial_section_spot_audit = section_spot_audit,
    MP_gene_coverage = coverage,
    section_level_correlations = section_cor,
    section_summary = section_summary,
    patient_level_correlations = patient_level,
    patient_summary = patient_summary,
    combined_summary = summary_combined,
    top_fges = top_fges
  ),
  file.path(
    RDS_DIR,
    "M5_Bio_3_3B_fGES_state_restricted_core_results.rds"
  )
)

# ==============================================================================
# 9. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_3_3B_fGES_state_restricted_report.txt"
)

sink(
  report_file
)

cat(
  "M5-Bio.3.3B v1 — CORRECTED STATE-RESTRICTED fGES ANCHORING\n"
)
cat(
  "===========================================================\n\n"
)

cat(
  "CORRECTION\n"
)
cat(
  "The previous M5-Bio.3.3 run did not detect DiseaseStatus in the spatial\n"
)
cat(
  "metadata and therefore evaluated MP–fGES correlations across all 30\n"
)
cat(
  "orig.ident values. This corrected analysis uses the completed NMF QC table\n"
)
cat(
  "as the authoritative section/status map and restricts the analysis to the\n"
)
cat(
  "formal 10 PT + 12 HM sections.\n\n"
)

cat(
  "FORMAL SECTION COUNTS\n"
)
print(
  formal_sections[
    ,
    .(
      nSections = .N,
      nPatients = uniqueN(
        PatientID
      )
    ),
    by = DiseaseStatus
  ]
)
cat(
  "\n"
)

cat(
  "SPATIAL SECTION AUDIT\n"
)
print(
  section_spot_audit
)
cat(
  "\n"
)

cat(
  "EXCLUDED NONFORMAL orig.ident VALUES\n"
)
if (length(extra_spatial_sections) > 0L) {
  print(
    extra_spatial_sections
  )
} else {
  cat(
    "None.\n"
  )
}
cat(
  "\n"
)

cat(
  "MP GENE COVERAGE IN FORMAL22 SPATIAL DATA\n"
)
print(
  coverage
)
cat(
  "\n"
)

cat(
  "TOP POSITIVE / NEGATIVE fGES PER MP\n"
)
print(
  top_fges
)
cat(
  "\n"
)

cat(
  "SECTION-LEVEL SUMMARY\n"
)
print(
  section_summary
)
cat(
  "\n"
)

cat(
  "PATIENT-LEVEL SENSITIVITY SUMMARY\n"
)
print(
  patient_summary
)
cat(
  "\n"
)

cat(
  "INTERPRETATION BOUNDARY\n"
)
cat(
  "PT MPs are evaluated only in PT sections and HM MPs only in HM sections.\n"
)
cat(
  "Section-level Spearman rho is the primary observation. Patient-level\n"
)
cat(
  "results provide sensitivity to repeated sections from the same patient.\n"
)
cat(
  "fGES remains supportive because MP scores and fGES originate from the same\n"
)
cat(
  "spatial transcriptomes. It is not independent validation and is not used\n"
)
cat(
  "to redefine MPs.\n"
)

sink()

if (requireNamespace(
  "sessioninfo",
  quietly = TRUE
)) {
  writeLines(
    capture.output(
      sessioninfo::session_info()
    ),
    file.path(
      REPORT_DIR,
      "session_info.txt"
    )
  )
} else {
  writeLines(
    capture.output(
      sessionInfo()
    ),
    file.path(
      REPORT_DIR,
      "session_info.txt"
    )
  )
}

message(
  "\n[DONE] Corrected formal22 state-restricted fGES analysis."
)
message(
  "Report: ",
  report_file
)
message(
  "Combined summary: ",
  file.path(
    TABLE_DIR,
    "MP_fGES_formal22_combined_summary.tsv"
  )
)
