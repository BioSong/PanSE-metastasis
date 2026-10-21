#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.4.1 v1 — PT–HM spatial MP correspondence and remodeling
#
# PURPOSE
# -------
# Connect the independently derived PT and HM metaprograms after MP discovery,
# cellular annotation, and baseline functional annotation have been frozen.
#
# This step asks:
#   1) Which PT/HM MPs show direct gene-level correspondence?
#   2) Are reciprocal gene-level matches supported by similar scRNA cellular
#      identity profiles?
#   3) Are they supported by similar Hallmark functional profiles?
#   4) Which MPs appear state-specific, divergent, or one-to-many rather than
#      forming a simple PT–HM homologous pair?
#
# IMPORTANT
# ---------
# - No MP definition is changed.
# - No new NMF is run.
# - No SE5/SE7 information is used.
# - No composite correspondence score is constructed.
# - Gene-level correspondence is the primary axis.
# - Cellular and Hallmark similarities are parallel supporting axes.
# - Reciprocal-best matching is reported, but final biological interpretation
#   should be based on all axes rather than on an automatic winner.
#
# INPUTS
# ------
# Final MP genes:
#   .../M5_Bio_2_2B_GSE272362_final_T12_MP_v1/tables/
#   T12_final_MP_top50_genes.tsv
#
# scRNA annotation summaries:
#   .../M5_Bio_3_2_GSE272362_MP_cellular_annotation_v1/tables/
#   primary15_MP_score_summary.tsv
#   secondary25_MP_score_summary.tsv
#   broad9_MP_score_summary.tsv
#   MP_cellular_annotation_evidence_summary.tsv
#
# Functional annotation:
#   .../M5_Bio_3_3_GSE272362_MP_functional_annotation_v1/tables/
#   MP_functional_ORA_all.tsv
#   MP_functional_annotation_summary.tsv
#   NMF_gene_universe_frequency.tsv
#
# OUTPUT
# ------
# .../M5_Bio_4_1_GSE272362_PT_HM_MP_correspondence_v1/
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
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

MP_ROOT <- file.path(
  ROOT,
  "M5_Bio_2_2B_GSE272362_final_T12_MP_v1"
)

CELL_ROOT <- file.path(
  ROOT,
  "M5_Bio_3_2_GSE272362_MP_cellular_annotation_v1"
)

FUNC_ROOT <- file.path(
  ROOT,
  "M5_Bio_3_3_GSE272362_MP_functional_annotation_v1"
)

MP_GENE_FILE <- file.path(
  MP_ROOT,
  "tables",
  "T12_final_MP_top50_genes.tsv"
)

PRIMARY15_FILE <- file.path(
  CELL_ROOT,
  "tables",
  "primary15_MP_score_summary.tsv"
)

SECONDARY25_FILE <- file.path(
  CELL_ROOT,
  "tables",
  "secondary25_MP_score_summary.tsv"
)

BROAD9_FILE <- file.path(
  CELL_ROOT,
  "tables",
  "broad9_MP_score_summary.tsv"
)

CELL_EVIDENCE_FILE <- file.path(
  CELL_ROOT,
  "tables",
  "MP_cellular_annotation_evidence_summary.tsv"
)

ORA_FILE <- file.path(
  FUNC_ROOT,
  "tables",
  "MP_functional_ORA_all.tsv"
)

FUNC_SUMMARY_FILE <- file.path(
  FUNC_ROOT,
  "tables",
  "MP_functional_annotation_summary.tsv"
)

NMF_UNIVERSE_FILE <- file.path(
  FUNC_ROOT,
  "tables",
  "NMF_gene_universe_frequency.tsv"
)

OUT_DIR <- file.path(
  ROOT,
  "M5_Bio_4_1_GSE272362_PT_HM_MP_correspondence_v1"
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

# No arbitrary correspondence cutoff is used for the primary conclusion.
# Hypergeometric FDR is descriptive support for top50 overlap.
TOP_GENE_N <- 50L
HALLMARK_COLLECTION <- "Hallmark"
HALLMARK_UNIVERSE <- "status_union"

# ==============================================================================
# 1. Helpers
# ==============================================================================

safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) < 3L) {
    return(NA_real_)
  }

  if (sd(x[ok]) == 0 ||
      sd(y[ok]) == 0) {
    return(NA_real_)
  }

  suppressWarnings(
    cor(
      x[ok],
      y[ok],
      method = "spearman"
    )
  )
}


make_profile_matrix <- function(
    dt,
    value_col,
    group_col = "Group"
) {
  required <- c(
    "MP_ID",
    group_col,
    value_col
  )

  missing_cols <- setdiff(
    required,
    names(dt)
  )

  if (length(missing_cols) > 0L) {
    stop(
      "Profile table missing columns: ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }

  x <- dt[
    ,
    c(
      "MP_ID",
      group_col,
      value_col
    ),
    with = FALSE
  ]

  setnames(
    x,
    c(
      "MP_ID",
      "Feature",
      "Value"
    )
  )

  wide <- dcast(
    x,
    MP_ID ~ Feature,
    value.var = "Value"
  )

  mp_ids <- wide$MP_ID

  mat <- as.matrix(
    wide[
      ,
      -1,
      with = FALSE
    ]
  )

  storage.mode(mat) <- "numeric"
  rownames(mat) <- mp_ids

  mat
}


pairwise_profile_similarity <- function(
    pt_ids,
    hm_ids,
    mat,
    label
) {
  rows <- list()
  idx <- 0L

  common_ids <- intersect(
    c(pt_ids, hm_ids),
    rownames(mat)
  )

  if (length(common_ids) <
      length(
        unique(
          c(pt_ids, hm_ids)
        )
      )) {
    warning(
      label,
      ": some MPs are absent from the profile matrix."
    )
  }

  for (pt in pt_ids) {
    for (hm in hm_ids) {
      idx <- idx + 1L

      rho <- if (
        pt %in% rownames(mat) &&
          hm %in% rownames(mat)
      ) {
        safe_spearman(
          mat[pt, ],
          mat[hm, ]
        )
      } else {
        NA_real_
      }

      rows[[idx]] <- data.table(
        PT_MP = pt,
        HM_MP = hm,
        SimilarityLayer = label,
        SpearmanRho = as.numeric(rho)
      )
    }
  }

  rbindlist(
    rows,
    fill = TRUE
  )
}


add_reciprocal_best_flags <- function(
    pair_dt,
    value_col,
    prefix
) {
  x <- copy(
    pair_dt
  )

  if (!value_col %in% names(x)) {
    stop(
      "Missing similarity column: ",
      value_col
    )
  }

  pt_best <- x[
    ,
    .(
      PTBestValue = max(
        get(value_col),
        na.rm = TRUE
      )
    ),
    by = PT_MP
  ]

  hm_best <- x[
    ,
    .(
      HMBestValue = max(
        get(value_col),
        na.rm = TRUE
      )
    ),
    by = HM_MP
  ]

  x <- merge(
    x,
    pt_best,
    by = "PT_MP",
    all.x = TRUE,
    sort = FALSE
  )

  x <- merge(
    x,
    hm_best,
    by = "HM_MP",
    all.x = TRUE,
    sort = FALSE
  )

  pt_flag <- paste0(
    prefix,
    "_PT_best"
  )

  hm_flag <- paste0(
    prefix,
    "_HM_best"
  )

  reciprocal_flag <- paste0(
    prefix,
    "_ReciprocalBest"
  )

  x[
    ,
    (pt_flag) := is.finite(
      get(value_col)
    ) &
      get(value_col) == PTBestValue
  ]

  x[
    ,
    (hm_flag) := is.finite(
      get(value_col)
    ) &
      get(value_col) == HMBestValue
  ]

  x[
    ,
    (reciprocal_flag) :=
      get(pt_flag) &
        get(hm_flag)
  ]

  x[
    ,
    c(
      "PTBestValue",
      "HMBestValue"
    ) := NULL
  ]

  x
}


plot_pair_heatmap <- function(
    dt,
    value_col,
    title_text,
    fill_title,
    out_file,
    limits = NULL
) {
  p <- ggplot(
    dt,
    aes(
      x = HM_MP,
      y = PT_MP,
      fill = .data[[value_col]]
    )
  ) +
    geom_tile() +
    geom_text(
      aes(
        label = sprintf(
          "%.2f",
          .data[[value_col]]
        )
      ),
      size = 3
    ) +
    labs(
      x = "HM MP",
      y = "PT MP",
      fill = fill_title,
      title = title_text
    ) +
    theme_bw(
      base_size = 10
    ) +
    theme(
      panel.grid = element_blank()
    )

  if (is.null(limits)) {
    p <- p +
      scale_fill_gradient(
        low = "white",
        high = "red"
      )
  } else {
    p <- p +
      scale_fill_gradient2(
        low = "blue",
        mid = "white",
        high = "red",
        midpoint = 0,
        limits = limits
      )
  }

  ggsave(
    out_file,
    p,
    width = 6.5,
    height = 5.3
  )

  invisible(NULL)
}


# ==============================================================================
# 2. Input checks and final MP definitions
# ==============================================================================

required_files <- c(
  MP_GENE_FILE,
  PRIMARY15_FILE,
  SECONDARY25_FILE,
  BROAD9_FILE,
  CELL_EVIDENCE_FILE,
  ORA_FILE,
  FUNC_SUMMARY_FILE,
  NMF_UNIVERSE_FILE
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0L) {
  stop(
    "Missing required input files:\n",
    paste(
      missing_files,
      collapse = "\n"
    )
  )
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
    "Final MP gene file missing columns: ",
    paste(
      missing_mp_cols,
      collapse = ", "
    )
  )
}

mp_gene_dt <- mp_gene_dt[
  GeneRank <= TOP_GENE_N
]

mp_sets <- split(
  mp_gene_dt$Gene,
  mp_gene_dt$MP_ID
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

pt_ids <- sort(
  mp_status_dt[
    DiseaseStatus == "PT",
    MP_ID
  ]
)

hm_ids <- sort(
  mp_status_dt[
    DiseaseStatus == "HM",
    MP_ID
  ]
)

if (length(pt_ids) != 5L ||
    length(hm_ids) != 4L) {
  stop(
    "Expected 5 PT MPs and 4 HM MPs; observed ",
    length(pt_ids),
    " and ",
    length(hm_ids),
    "."
  )
}

# ==============================================================================
# 3. Gene-level PT–HM correspondence
# ==============================================================================

universe_dt <- fread(
  NMF_UNIVERSE_FILE
)

required_universe_cols <- c(
  "DiseaseStatus",
  "Gene"
)

missing_universe_cols <- setdiff(
  required_universe_cols,
  names(universe_dt)
)

if (length(missing_universe_cols) > 0L) {
  stop(
    "NMF universe table missing columns: ",
    paste(
      missing_universe_cols,
      collapse = ", "
    )
  )
}

pt_universe <- unique(
  universe_dt[
    DiseaseStatus == "PT",
    Gene
  ]
)

hm_universe <- unique(
  universe_dt[
    DiseaseStatus == "HM",
    Gene
  ]
)

shared_universe <- intersect(
  pt_universe,
  hm_universe
)

if (length(shared_universe) == 0L) {
  stop(
    "PT and HM NMF universes have no shared genes."
  )
}

gene_pair_rows <- list()
idx <- 0L

for (pt in pt_ids) {
  for (hm in hm_ids) {
    pt_genes <- intersect(
      mp_sets[[pt]],
      shared_universe
    )

    hm_genes <- intersect(
      mp_sets[[hm]],
      shared_universe
    )

    overlap_genes <- intersect(
      pt_genes,
      hm_genes
    )

    union_genes <- union(
      pt_genes,
      hm_genes
    )

    overlap_n <- length(
      overlap_genes
    )

    jaccard_value <- if (
      length(union_genes) > 0L
    ) {
      overlap_n /
        length(
          union_genes
        )
    } else {
      NA_real_
    }

    N <- length(
      shared_universe
    )

    K <- length(
      hm_genes
    )

    n <- length(
      pt_genes
    )

    p <- if (
      N > 0L &&
        K > 0L &&
        n > 0L
    ) {
      phyper(
        q = overlap_n - 1L,
        m = K,
        n = N - K,
        k = n,
        lower.tail = FALSE
      )
    } else {
      NA_real_
    }

    idx <- idx + 1L

    gene_pair_rows[[idx]] <- data.table(
      PT_MP = pt,
      HM_MP = hm,
      PTGenesInSharedUniverse = n,
      HMGenesInSharedUniverse = K,
      SharedUniverseSize = N,
      OverlapCount = overlap_n,
      Jaccard = as.numeric(
        jaccard_value
      ),
      HypergeomP = as.numeric(p),
      OverlapGenes = paste(
        overlap_genes,
        collapse = " | "
      )
    )
  }
}

gene_pairs <- rbindlist(
  gene_pair_rows,
  fill = TRUE
)

gene_pairs[
  ,
  HypergeomFDR := p.adjust(
    HypergeomP,
    method = "BH"
  )
]

gene_pairs <- add_reciprocal_best_flags(
  pair_dt = gene_pairs,
  value_col = "Jaccard",
  prefix = "Gene"
)

# ==============================================================================
# 4. Cellular-profile similarity
# ==============================================================================

primary15 <- fread(
  PRIMARY15_FILE
)

secondary25 <- fread(
  SECONDARY25_FILE
)

broad9 <- fread(
  BROAD9_FILE
)

for (nm in c(
  "primary15",
  "secondary25",
  "broad9"
)) {
  obj <- get(nm)

  if (!"MeanScore_GroupZ" %in%
      names(obj)) {
    stop(
      nm,
      " is missing MeanScore_GroupZ."
    )
  }
}

primary15_mat <- make_profile_matrix(
  primary15,
  value_col = "MeanScore_GroupZ"
)

secondary25_mat <- make_profile_matrix(
  secondary25,
  value_col = "MeanScore_GroupZ"
)

broad9_mat <- make_profile_matrix(
  broad9,
  value_col = "MeanScore_GroupZ"
)

primary15_sim <- pairwise_profile_similarity(
  pt_ids,
  hm_ids,
  primary15_mat,
  "primary15"
)

secondary25_sim <- pairwise_profile_similarity(
  pt_ids,
  hm_ids,
  secondary25_mat,
  "secondary25"
)

broad9_sim <- pairwise_profile_similarity(
  pt_ids,
  hm_ids,
  broad9_mat,
  "broad9"
)

primary15_wide <- primary15_sim[
  ,
  .(
    PT_MP,
    HM_MP,
    Primary15_Rho = SpearmanRho
  )
]

secondary25_wide <- secondary25_sim[
  ,
  .(
    PT_MP,
    HM_MP,
    Secondary25_Rho = SpearmanRho
  )
]

broad9_wide <- broad9_sim[
  ,
  .(
    PT_MP,
    HM_MP,
    Broad9_Rho = SpearmanRho
  )
]

# ==============================================================================
# 5. Hallmark-profile similarity
# ==============================================================================

ora <- fread(
  ORA_FILE
)

required_ora_cols <- c(
  "MP_ID",
  "Collection",
  "Universe",
  "Term",
  "FDR"
)

missing_ora_cols <- setdiff(
  required_ora_cols,
  names(ora)
)

if (length(missing_ora_cols) > 0L) {
  stop(
    "ORA table missing columns: ",
    paste(
      missing_ora_cols,
      collapse = ", "
    )
  )
}

hallmark <- ora[
  Collection == HALLMARK_COLLECTION &
    Universe == HALLMARK_UNIVERSE
]

hallmark[
  ,
  HallmarkStrength := -log10(
    pmax(
      FDR,
      1e-300
    )
  )
]

hallmark_mat <- make_profile_matrix(
  hallmark,
  value_col = "HallmarkStrength",
  group_col = "Term"
)

hallmark_sim <- pairwise_profile_similarity(
  pt_ids,
  hm_ids,
  hallmark_mat,
  "Hallmark"
)

hallmark_wide <- hallmark_sim[
  ,
  .(
    PT_MP,
    HM_MP,
    Hallmark_Rho = SpearmanRho
  )
]

# ==============================================================================
# 6. Cellular identity labels and integrated pair table
# ==============================================================================

cell_evidence <- fread(
  CELL_EVIDENCE_FILE
)

primary_identity <- cell_evidence[
  AnnotationLayer == "primary15",
  .(
    MP_ID,
    Primary15_TopScoreGroup = TopScoreGroup,
    Primary15_TopMarkerGroup = TopMarkerGroup
  )
]

broad_identity <- cell_evidence[
  AnnotationLayer == "broad9",
  .(
    MP_ID,
    Broad9_TopScoreGroup = TopScoreGroup,
    Broad9_TopMarkerGroup = TopMarkerGroup
  )
]

identity <- merge(
  primary_identity,
  broad_identity,
  by = "MP_ID",
  all = TRUE,
  sort = FALSE
)

pt_identity <- copy(
  identity
)

setnames(
  pt_identity,
  c(
    "MP_ID",
    "Primary15_TopScoreGroup",
    "Primary15_TopMarkerGroup",
    "Broad9_TopScoreGroup",
    "Broad9_TopMarkerGroup"
  ),
  c(
    "PT_MP",
    "PT_Primary15",
    "PT_Primary15Marker",
    "PT_Broad9",
    "PT_Broad9Marker"
  )
)

hm_identity <- copy(
  identity
)

setnames(
  hm_identity,
  c(
    "MP_ID",
    "Primary15_TopScoreGroup",
    "Primary15_TopMarkerGroup",
    "Broad9_TopScoreGroup",
    "Broad9_TopMarkerGroup"
  ),
  c(
    "HM_MP",
    "HM_Primary15",
    "HM_Primary15Marker",
    "HM_Broad9",
    "HM_Broad9Marker"
  )
)

pair_table <- Reduce(
  function(x, y) {
    merge(
      x,
      y,
      by = c(
        "PT_MP",
        "HM_MP"
      ),
      all = TRUE,
      sort = FALSE
    )
  },
  list(
    gene_pairs,
    primary15_wide,
    secondary25_wide,
    broad9_wide,
    hallmark_wide
  )
)

pair_table <- merge(
  pair_table,
  pt_identity,
  by = "PT_MP",
  all.x = TRUE,
  sort = FALSE
)

pair_table <- merge(
  pair_table,
  hm_identity,
  by = "HM_MP",
  all.x = TRUE,
  sort = FALSE
)

pair_table[
  ,
  SamePrimary15 :=
    !is.na(
      PT_Primary15
    ) &
      !is.na(
        HM_Primary15
      ) &
      PT_Primary15 ==
        HM_Primary15
]

pair_table[
  ,
  SameBroad9 :=
    !is.na(
      PT_Broad9
    ) &
      !is.na(
        HM_Broad9
      ) &
      PT_Broad9 ==
        HM_Broad9
]

# Rank each supporting dimension without combining them.
pair_table[
  ,
  GeneJaccardRankWithinPT := frank(
    -Jaccard,
    ties.method = "min"
  ),
  by = PT_MP
]

pair_table[
  ,
  GeneJaccardRankWithinHM := frank(
    -Jaccard,
    ties.method = "min"
  ),
  by = HM_MP
]

pair_table[
  ,
  Primary15RankWithinPT := frank(
    -Primary15_Rho,
    ties.method = "min",
    na.last = "keep"
  ),
  by = PT_MP
]

pair_table[
  ,
  HallmarkRankWithinPT := frank(
    -Hallmark_Rho,
    ties.method = "min",
    na.last = "keep"
  ),
  by = PT_MP
]

# Descriptive correspondence class only.
pair_table[
  ,
  CorrespondenceClass :=
    fifelse(
      Gene_ReciprocalBest,
      "Reciprocal-best gene correspondence",
      fifelse(
        Gene_PT_best |
          Gene_HM_best,
        "One-way best gene correspondence",
        "No best-match designation"
      )
    )
]

# ==============================================================================
# 7. PT- and HM-centered best-match summaries
# ==============================================================================

pt_best <- pair_table[
  Gene_PT_best == TRUE
]

data.table::setorderv(
  pt_best,
  c(
    "PT_MP",
    "Jaccard",
    "HM_MP"
  ),
  c(
    1L,
    -1L,
    1L
  )
)

hm_best <- pair_table[
  Gene_HM_best == TRUE
]

data.table::setorderv(
  hm_best,
  c(
    "HM_MP",
    "Jaccard",
    "PT_MP"
  ),
  c(
    1L,
    -1L,
    1L
  )
)

reciprocal_pairs <- pair_table[
  Gene_ReciprocalBest == TRUE
]

data.table::setorderv(
  reciprocal_pairs,
  c(
    "Jaccard",
    "PT_MP",
    "HM_MP"
  ),
  c(
    -1L,
    1L,
    1L
  )
)

# State-specific candidates: MPs with weak/no reciprocal gene match are not
# automatically called state-specific. We only output their best available pair
# for interpretation.
pt_correspondence_summary <- pt_best[
  ,
  .(
    PT_MP,
    Best_HM_MP = HM_MP,
    OverlapCount,
    Jaccard,
    HypergeomFDR,
    ReciprocalBest = Gene_ReciprocalBest,
    SamePrimary15,
    SameBroad9,
    Primary15_Rho,
    Secondary25_Rho,
    Broad9_Rho,
    Hallmark_Rho,
    PT_Primary15,
    HM_Primary15,
    PT_Broad9,
    HM_Broad9,
    OverlapGenes
  )
]

hm_correspondence_summary <- hm_best[
  ,
  .(
    HM_MP,
    Best_PT_MP = PT_MP,
    OverlapCount,
    Jaccard,
    HypergeomFDR,
    ReciprocalBest = Gene_ReciprocalBest,
    SamePrimary15,
    SameBroad9,
    Primary15_Rho,
    Secondary25_Rho,
    Broad9_Rho,
    Hallmark_Rho,
    HM_Primary15,
    PT_Primary15,
    HM_Broad9,
    PT_Broad9,
    OverlapGenes
  )
]

# ==============================================================================
# 8. Functional descriptive summaries for context only
# ==============================================================================

func_summary <- fread(
  FUNC_SUMMARY_FILE
)

func_keep <- func_summary[
  ,
  .(
    MP_ID,
    TopHallmark,
    TopReactome,
    TopGOBP
  )
]

pt_func <- copy(
  func_keep
)

setnames(
  pt_func,
  c(
    "MP_ID",
    "TopHallmark",
    "TopReactome",
    "TopGOBP"
  ),
  c(
    "PT_MP",
    "PT_TopHallmark",
    "PT_TopReactome",
    "PT_TopGOBP"
  )
)

hm_func <- copy(
  func_keep
)

setnames(
  hm_func,
  c(
    "MP_ID",
    "TopHallmark",
    "TopReactome",
    "TopGOBP"
  ),
  c(
    "HM_MP",
    "HM_TopHallmark",
    "HM_TopReactome",
    "HM_TopGOBP"
  )
)

reciprocal_pairs_context <- merge(
  reciprocal_pairs,
  pt_func,
  by = "PT_MP",
  all.x = TRUE,
  sort = FALSE
)

reciprocal_pairs_context <- merge(
  reciprocal_pairs_context,
  hm_func,
  by = "HM_MP",
  all.x = TRUE,
  sort = FALSE
)

# ==============================================================================
# 9. Save tables
# ==============================================================================

fwrite(
  pair_table,
  file.path(
    TABLE_DIR,
    "PT_HM_all_20_pair_correspondence.tsv"
  ),
  sep = "\t"
)

fwrite(
  reciprocal_pairs,
  file.path(
    TABLE_DIR,
    "PT_HM_reciprocal_best_gene_pairs.tsv"
  ),
  sep = "\t"
)

fwrite(
  reciprocal_pairs_context,
  file.path(
    TABLE_DIR,
    "PT_HM_reciprocal_best_pairs_with_context.tsv"
  ),
  sep = "\t"
)

fwrite(
  pt_correspondence_summary,
  file.path(
    TABLE_DIR,
    "PT_centered_best_HM_correspondence.tsv"
  ),
  sep = "\t"
)

fwrite(
  hm_correspondence_summary,
  file.path(
    TABLE_DIR,
    "HM_centered_best_PT_correspondence.tsv"
  ),
  sep = "\t"
)

fwrite(
  rbindlist(
    list(
      primary15_sim,
      secondary25_sim,
      broad9_sim,
      hallmark_sim
    ),
    fill = TRUE
  ),
  file.path(
    TABLE_DIR,
    "PT_HM_parallel_profile_similarity.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 10. Figures
# ==============================================================================

plot_pair_heatmap(
  dt = pair_table,
  value_col = "Jaccard",
  title_text = "PT–HM MP top50 gene-set correspondence",
  fill_title = "Jaccard",
  out_file = file.path(
    FIGURE_DIR,
    "PT_HM_gene_Jaccard_heatmap.pdf"
  ),
  limits = NULL
)

plot_pair_heatmap(
  dt = pair_table,
  value_col = "Primary15_Rho",
  title_text = "PT–HM MP similarity across 15 scRNA cell classes",
  fill_title = "Spearman rho",
  out_file = file.path(
    FIGURE_DIR,
    "PT_HM_primary15_similarity_heatmap.pdf"
  ),
  limits = c(-1, 1)
)

plot_pair_heatmap(
  dt = pair_table,
  value_col = "Secondary25_Rho",
  title_text = "PT–HM MP similarity across 25 refined scRNA states",
  fill_title = "Spearman rho",
  out_file = file.path(
    FIGURE_DIR,
    "PT_HM_secondary25_similarity_heatmap.pdf"
  ),
  limits = c(-1, 1)
)

plot_pair_heatmap(
  dt = pair_table,
  value_col = "Hallmark_Rho",
  title_text = "PT–HM MP Hallmark-profile similarity",
  fill_title = "Spearman rho",
  out_file = file.path(
    FIGURE_DIR,
    "PT_HM_Hallmark_similarity_heatmap.pdf"
  ),
  limits = c(-1, 1)
)

# A compact correspondence map: only reciprocal-best gene pairs.
if (nrow(reciprocal_pairs) > 0L) {
  plot_dt <- copy(
    reciprocal_pairs
  )

  plot_dt[
    ,
    Pair := paste0(
      PT_MP,
      " ↔ ",
      HM_MP
    )
  ]

  long <- melt(
    plot_dt,
    id.vars = c(
      "Pair",
      "PT_MP",
      "HM_MP"
    ),
    measure.vars = c(
      "Jaccard",
      "Primary15_Rho",
      "Secondary25_Rho",
      "Hallmark_Rho"
    ),
    variable.name = "Evidence",
    value.name = "Value"
  )

  p <- ggplot(
    long,
    aes(
      x = Evidence,
      y = Pair,
      fill = Value
    )
  ) +
    geom_tile() +
    geom_text(
      aes(
        label = sprintf(
          "%.2f",
          Value
        )
      ),
      size = 3
    ) +
    scale_fill_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0
    ) +
    labs(
      x = NULL,
      y = NULL,
      fill = "Value",
      title = "Parallel evidence for reciprocal-best PT–HM MP pairs"
    ) +
    theme_bw(
      base_size = 10
    ) +
    theme(
      panel.grid = element_blank()
    )

  ggsave(
    file.path(
      FIGURE_DIR,
      "PT_HM_reciprocal_pairs_parallel_evidence.pdf"
    ),
    p,
    width = 7.5,
    height = max(
      3.8,
      1.0 +
        0.65 *
          nrow(
            reciprocal_pairs
          )
    )
  )
}

# ==============================================================================
# 11. Save compact result object
# ==============================================================================

saveRDS(
  list(
    parameters = list(
      primary_axis = "Top50 gene Jaccard",
      statistical_support =
        "Hypergeometric overlap using shared PT/HM NMF-eligible gene universe",
      cellular_support = c(
        "primary15 score-profile Spearman",
        "secondary25 score-profile Spearman",
        "broad9 score-profile Spearman"
      ),
      functional_support =
        "Hallmark -log10(FDR) profile Spearman",
      composite_score = FALSE
    ),
    shared_NMF_universe = shared_universe,
    all_pairs = pair_table,
    reciprocal_pairs = reciprocal_pairs,
    PT_centered_best = pt_correspondence_summary,
    HM_centered_best = hm_correspondence_summary,
    reciprocal_pairs_context = reciprocal_pairs_context
  ),
  file.path(
    RDS_DIR,
    "M5_Bio_4_1_PT_HM_MP_correspondence_core_results.rds"
  )
)

# ==============================================================================
# 12. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_4_1_PT_HM_MP_correspondence_report.txt"
)

sink(
  report_file
)

cat(
  "M5-Bio.4.1 v1 — PT–HM SPATIAL MP CORRESPONDENCE\n"
)
cat(
  "=================================================\n\n"
)

cat(
  "ANALYSIS PRINCIPLE\n"
)
cat(
  "Gene-level top50 Jaccard is the primary correspondence axis.\n"
)
cat(
  "Cellular and Hallmark-profile similarities are parallel supporting axes.\n"
)
cat(
  "No composite score is constructed, and no SE5/SE7 information is used.\n\n"
)

cat(
  "MP COUNTS\n"
)
cat(
  "PT MPs: ",
  length(pt_ids),
  "\n",
  sep = ""
)
cat(
  "HM MPs: ",
  length(hm_ids),
  "\n\n",
  sep = ""
)

cat(
  "SHARED NMF-ELIGIBLE GENE UNIVERSE\n"
)
cat(
  length(shared_universe),
  " genes\n\n",
  sep = ""
)

cat(
  "RECIPROCAL-BEST GENE-LEVEL PAIRS\n"
)
if (nrow(reciprocal_pairs_context) > 0L) {
  print(
    reciprocal_pairs_context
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
  "PT-CENTERED BEST HM MATCHES\n"
)
print(
  pt_correspondence_summary
)
cat(
  "\n"
)

cat(
  "HM-CENTERED BEST PT MATCHES\n"
)
print(
  hm_correspondence_summary
)
cat(
  "\n"
)

cat(
  "INTERPRETATION RULE\n"
)
cat(
  "A reciprocal-best top50 gene match is evidence of direct program\n"
)
cat(
  "correspondence, but it is not sufficient by itself to claim complete\n"
)
cat(
  "biological conservation. Cellular and Hallmark-profile similarities should\n"
)
cat(
  "be inspected in parallel. A one-way best match may represent divergence,\n"
)
cat(
  "one-to-many remodeling, or a state-specific program rather than a failed\n"
)
cat(
  "pairing. No MP is automatically labeled conserved, remodeled, gained, or\n"
)
cat(
  "lost by this script.\n\n"
)

cat(
  "FREEZE BOUNDARY\n"
)
cat(
  "This analysis is intended to be the final PT–HM correspondence step of the\n"
)
cat(
  "M5 MP branch. If the results are coherent, the MP discovery/annotation/\n"
)
cat(
  "correspondence branch can be frozen without adding a broader exploratory\n"
)
cat(
  "screen.\n"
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
  "\n[DONE] PT–HM MP correspondence analysis."
)
message(
  "Report: ",
  report_file
)
message(
  "All pairs: ",
  file.path(
    TABLE_DIR,
    "PT_HM_all_20_pair_correspondence.tsv"
  )
)
