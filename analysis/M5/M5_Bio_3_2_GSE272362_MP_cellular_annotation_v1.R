#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.3.2 v1 — Cellular annotation of final T12 spatial MPs
#
# PURPOSE
# -------
# Annotate the 9 finalized T12 spatial metaprograms (PT 5, HM 4) using the
# GSE272362 scRNA reference object.
#
# Three annotation resolutions are used in parallel:
#   1) PRIMARY:   celltype_new1  (15 classes)
#   2) SECONDARY: celltypes      (25 classes)
#   3) BROAD:     celltype_new   (9 classes)
#
# Two independent evidence layers are generated:
#   A. Cell-level MP expression score:
#      mean standardized log-normalized expression of available MP genes.
#   B. MP-top50 vs annotation-specific marker overlap/enrichment:
#      markers are defined from group-average expression specificity and the
#      overlap is assessed by hypergeometric enrichment.
#
# IMPORTANT
# ---------
# - Final MP definitions are frozen and are NOT changed here.
# - No SE5/SE7 information is used.
# - No automatic biological renaming of MPs is performed.
# - No PT/HM stratification of scRNA cells is attempted because the audited
#   scRNA metadata does not contain a validated PT/HM/site field.
# - The purpose is cellular/state annotation only.
#
# INPUTS
# ------
# 1) scRNA object:
# ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/GSE272362/
#   scRNA-seq_Data_post_qc.rds
#
# 2) Final T12 MP genes:
# ./SE_metastasis/results/01_panCancer_LM/
#   M5_liver_associated_common_SE/M5_3_biological_anchoring/
#   M5_Bio_2_2B_GSE272362_final_T12_MP_v1/tables/
#   T12_final_MP_top50_genes.tsv
#
# OUTPUT
# ------
# ./SE_metastasis/results/01_panCancer_LM/
#   M5_liver_associated_common_SE/M5_3_biological_anchoring/
#   M5_Bio_3_2_GSE272362_MP_cellular_annotation_v1/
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

SCRNA_RDS <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362",
  "scRNA-seq_Data_post_qc.rds"
)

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

OUT_DIR <- file.path(
  ROOT,
  "M5_Bio_3_2_GSE272362_MP_cellular_annotation_v1"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
FIGURE_DIR <- file.path(OUT_DIR, "figures")
RDS_DIR <- file.path(OUT_DIR, "rds")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, FIGURE_DIR, RDS_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

PRIMARY_ANNOT <- "celltype_new1"
SECONDARY_ANNOT <- "celltypes"
BROAD_ANNOT <- "celltype_new"
DATASET_COL <- "dataset"

ANNOTATION_LAYERS <- c(
  primary15 = PRIMARY_ANNOT,
  secondary25 = SECONDARY_ANNOT,
  broad9 = BROAD_ANNOT
)

MARKER_TOP_N <- 200L
MIN_CELLS_PER_GROUP <- 20L
MIN_GENE_COVERAGE_FRACTION <- 0.80

if (!file.exists(SCRNA_RDS)) {
  stop("Missing scRNA object: ", SCRNA_RDS)
}

if (!file.exists(MP_GENE_FILE)) {
  stop("Missing final MP gene table: ", MP_GENE_FILE)
}

# ==============================================================================
# 1. Helpers
# ==============================================================================

get_rna_data <- function(obj) {
  x <- tryCatch(
    SeuratObject::LayerData(
      obj,
      assay = "RNA",
      layer = "data"
    ),
    error = function(e) NULL
  )

  if (is.null(x)) {
    x <- tryCatch(
      Seurat::GetAssayData(
        obj,
        assay = "RNA",
        slot = "data"
      ),
      error = function(e) NULL
    )
  }

  if (is.null(x)) {
    stop("Could not retrieve RNA normalized data.")
  }

  if (!inherits(x, "Matrix")) {
    x <- Matrix::Matrix(
      x,
      sparse = TRUE
    )
  }

  x
}


order_status_mp <- function(dt) {
  if (!all(c("DiseaseStatus", "MP_ID") %in% names(dt))) {
    stop("DiseaseStatus and MP_ID are required.")
  }

  dt[
    ,
    .StatusOrder_tmp := match(
      DiseaseStatus,
      c("PT", "HM")
    )
  ]

  data.table::setorderv(
    dt,
    c(
      ".StatusOrder_tmp",
      "MP_ID"
    )
  )

  dt[
    ,
    .StatusOrder_tmp := NULL
  ]

  invisible(dt)
}


build_membership_matrix <- function(groups) {
  f <- factor(groups)
  j <- as.integer(f)

  design <- Matrix::sparseMatrix(
    i = seq_along(j),
    j = j,
    x = 1,
    dims = c(
      length(j),
      nlevels(f)
    ),
    dimnames = list(
      NULL,
      levels(f)
    )
  )

  list(
    design = design,
    factor = f,
    counts = as.integer(
      tabulate(
        j,
        nbins = nlevels(f)
      )
    )
  )
}


compute_mp_scores <- function(
    expr,
    mp_sets
) {
  gene_mean <- Matrix::rowMeans(expr)
  gene_sq_mean <- Matrix::rowMeans(expr ^ 2)
  gene_sd <- sqrt(
    pmax(
      gene_sq_mean - gene_mean ^ 2,
      0
    )
  )

  score_list <- list()
  coverage_rows <- list()

  mp_names <- names(mp_sets)

  for (mp in mp_names) {
    genes_requested <- unique(
      mp_sets[[mp]]
    )

    genes_present <- intersect(
      genes_requested,
      rownames(expr)
    )

    valid_genes <- genes_present[
      is.finite(gene_sd[genes_present]) &
        gene_sd[genes_present] > 0
    ]

    coverage_rows[[mp]] <- data.table(
      MP_ID = mp,
      nGenesRequested = length(genes_requested),
      nGenesPresent = length(genes_present),
      nGenesUsed = length(valid_genes),
      FractionPresent = length(genes_present) /
        length(genes_requested),
      FractionUsed = length(valid_genes) /
        length(genes_requested),
      MissingGenes = paste(
        setdiff(
          genes_requested,
          genes_present
        ),
        collapse = " | "
      )
    )

    if (length(valid_genes) == 0L) {
      stop("No usable genes for MP: ", mp)
    }

    x <- expr[
      valid_genes,
      ,
      drop = FALSE
    ]

    inv_sd <- 1 / gene_sd[
      valid_genes
    ]

    scaled_positive <- Matrix::Diagonal(
      x = inv_sd
    ) %*% x

    constant_term <- mean(
      gene_mean[
        valid_genes
      ] /
        gene_sd[
          valid_genes
        ]
    )

    score <- Matrix::colMeans(
      scaled_positive
    ) - constant_term

    score_list[[mp]] <- as.numeric(
      score
    )
  }

  score_mat <- do.call(
    cbind,
    score_list
  )

  colnames(score_mat) <- names(
    score_list
  )

  rownames(score_mat) <- colnames(
    expr
  )

  coverage <- rbindlist(
    coverage_rows,
    fill = TRUE
  )

  list(
    scores = score_mat,
    coverage = coverage
  )
}


summarize_scores_by_group <- function(
    score_mat,
    groups,
    layer_name,
    dataset = NULL
) {
  if (length(groups) != nrow(score_mat)) {
    stop("Group vector length does not match score matrix rows.")
  }

  base_dt <- data.table(
    Cell = rownames(score_mat),
    Group = as.character(groups)
  )

  if (!is.null(dataset)) {
    if (length(dataset) != nrow(score_mat)) {
      stop("Dataset vector length does not match score matrix rows.")
    }

    base_dt[
      ,
      Dataset := as.character(dataset)
    ]
  }

  score_dt <- as.data.table(
    score_mat
  )

  dt <- cbind(
    base_dt,
    score_dt
  )

  mp_cols <- colnames(
    score_mat
  )

  long <- melt(
    dt,
    id.vars = setdiff(
      names(base_dt),
      "Cell"
    ),
    measure.vars = mp_cols,
    variable.name = "MP_ID",
    value.name = "MPScore"
  )

  if (is.null(dataset)) {
    out <- long[
      ,
      .(
        nCells = .N,
        MeanScore = as.numeric(
          mean(MPScore)
        ),
        MedianScore = as.numeric(
          median(MPScore)
        ),
        Q75Score = as.numeric(
          quantile(
            MPScore,
            probs = 0.75,
            names = FALSE
          )
        )
      ),
      by = .(
        Group,
        MP_ID
      )
    ]
  } else {
    out <- long[
      ,
      .(
        nCells = .N,
        MeanScore = as.numeric(
          mean(MPScore)
        ),
        MedianScore = as.numeric(
          median(MPScore)
        )
      ),
      by = .(
        Dataset,
        Group,
        MP_ID
      )
    ]
  }

  out[
    ,
    AnnotationLayer := layer_name
  ]

  out
}


add_within_mp_group_z <- function(dt) {
  out <- copy(dt)

  out[
    ,
    MeanScore_GroupZ := {
      s <- sd(MeanScore)

      if (!is.finite(s) || s == 0) {
        rep(
          0,
          .N
        )
      } else {
        as.numeric(
          scale(
            MeanScore
          )
        )
      }
    },
    by = .(
      AnnotationLayer,
      MP_ID
    )
  ]

  out
}


derive_group_markers <- function(
    expr,
    groups,
    layer_name,
    top_n = 200L,
    min_cells = 20L
) {
  keep_cells <- !is.na(groups) &
    nzchar(as.character(groups))

  expr2 <- expr[
    ,
    keep_cells,
    drop = FALSE
  ]

  groups2 <- as.character(
    groups[
      keep_cells
    ]
  )

  mem <- build_membership_matrix(
    groups2
  )

  design <- mem$design
  group_names <- colnames(
    design
  )

  n_by_group <- mem$counts
  total_n <- ncol(expr2)

  sum_expr <- expr2 %*% design
  total_sum <- Matrix::rowSums(
    expr2
  )

  rows <- list()

  for (j in seq_along(group_names)) {
    group_name <- group_names[j]
    n_in <- n_by_group[j]
    n_out <- total_n - n_in

    if (n_in < min_cells ||
        n_out < min_cells) {
      next
    }

    mean_in <- as.numeric(
      sum_expr[, j]
    ) / n_in

    mean_out <- (
      total_sum -
        as.numeric(
          sum_expr[, j]
        )
    ) / n_out

    delta <- mean_in - mean_out

    ord <- order(
      delta,
      decreasing = TRUE
    )

    positive_ord <- ord[
      delta[ord] > 0
    ]

    if (length(positive_ord) == 0L) {
      next
    }

    take <- head(
      positive_ord,
      top_n
    )

    rows[[group_name]] <- data.table(
      AnnotationLayer = layer_name,
      Group = group_name,
      MarkerRank = seq_along(take),
      Gene = rownames(expr2)[take],
      MeanExpressionIn = mean_in[take],
      MeanExpressionOut = mean_out[take],
      MeanExpressionDifference = delta[take],
      nCellsIn = as.integer(n_in),
      nCellsOut = as.integer(n_out)
    )
  }

  if (length(rows) == 0L) {
    return(
      data.table()
    )
  }

  rbindlist(
    rows,
    fill = TRUE
  )
}


marker_overlap_enrichment <- function(
    mp_sets,
    marker_dt,
    universe_genes,
    layer_name
) {
  if (nrow(marker_dt) == 0L) {
    return(
      data.table()
    )
  }

  marker_sets <- split(
    marker_dt$Gene,
    marker_dt$Group
  )

  universe <- unique(
    universe_genes
  )

  N <- length(
    universe
  )

  rows <- list()
  idx <- 0L

  for (mp in names(mp_sets)) {
    mp_genes <- intersect(
      unique(
        mp_sets[[mp]]
      ),
      universe
    )

    n <- length(
      mp_genes
    )

    for (group_name in names(marker_sets)) {
      markers <- intersect(
        unique(
          marker_sets[[group_name]]
        ),
        universe
      )

      K <- length(
        markers
      )

      overlap_genes <- intersect(
        mp_genes,
        markers
      )

      k <- length(
        overlap_genes
      )

      p <- if (
        n > 0L &&
          K > 0L &&
          N > K
      ) {
        phyper(
          q = k - 1L,
          m = K,
          n = N - K,
          k = n,
          lower.tail = FALSE
        )
      } else {
        NA_real_
      }

      idx <- idx + 1L

      rows[[idx]] <- data.table(
        AnnotationLayer = layer_name,
        MP_ID = mp,
        Group = group_name,
        MPGenesInUniverse = as.integer(n),
        MarkerGenesInUniverse = as.integer(K),
        OverlapCount = as.integer(k),
        OverlapFractionOfMP = if (
          n > 0L
        ) {
          k / n
        } else {
          NA_real_
        },
        P = as.numeric(p),
        OverlapGenes = paste(
          overlap_genes,
          collapse = " | "
        )
      )
    }
  }

  out <- rbindlist(
    rows,
    fill = TRUE
  )

  out[
    ,
    FDR := p.adjust(
      P,
      method = "BH"
    )
  ]

  out[
    ,
    NegLog10FDR := -log10(
      pmax(
        FDR,
        1e-300
      )
    )
  ]

  out
}


make_evidence_summary <- function(
    score_summary,
    overlap_summary,
    layer_name
) {
  s <- score_summary[
    AnnotationLayer == layer_name
  ]

  o <- overlap_summary[
    AnnotationLayer == layer_name
  ]

  mp_ids <- sort(
    unique(
      c(
        s$MP_ID,
        o$MP_ID
      )
    )
  )

  rows <- list()

  for (mp in mp_ids) {
    sx <- s[
      MP_ID == mp
    ]

    ox <- o[
      MP_ID == mp
    ]

    if (nrow(sx) > 0L) {
      data.table::setorderv(
        sx,
        c(
          "MeanScore_GroupZ",
          "MeanScore",
          "Group"
        ),
        c(
          -1L,
          -1L,
          1L
        )
      )
    }

    if (nrow(ox) > 0L) {
      data.table::setorderv(
        ox,
        c(
          "FDR",
          "OverlapCount",
          "Group"
        ),
        c(
          1L,
          -1L,
          1L
        )
      )
    }

    score_top <- head(
      sx$Group,
      3L
    )

    marker_top <- head(
      ox$Group,
      3L
    )

    rows[[mp]] <- data.table(
      AnnotationLayer = layer_name,
      MP_ID = mp,
      TopScoreGroup = if (
        length(score_top) >= 1L
      ) score_top[1] else NA_character_,
      Top3ScoreGroups = paste(
        score_top,
        collapse = " | "
      ),
      TopMarkerGroup = if (
        length(marker_top) >= 1L
      ) marker_top[1] else NA_character_,
      Top3MarkerGroups = paste(
        marker_top,
        collapse = " | "
      ),
      Top1Concordant = if (
        length(score_top) >= 1L &&
          length(marker_top) >= 1L
      ) {
        score_top[1] == marker_top[1]
      } else {
        NA
      },
      TopMarkerFDR = if (
        nrow(ox) >= 1L
      ) ox$FDR[1] else NA_real_,
      TopMarkerOverlap = if (
        nrow(ox) >= 1L
      ) ox$OverlapCount[1] else NA_integer_
    )
  }

  rbindlist(
    rows,
    fill = TRUE
  )
}


plot_score_heatmap <- function(
    dt,
    layer_name,
    title_text,
    out_file
) {
  x <- dt[
    AnnotationLayer == layer_name
  ]

  x[
    ,
    MP_ID := factor(
      MP_ID,
      levels = unique(
        MP_ID
      )
    )
  ]

  p <- ggplot(
    x,
    aes(
      x = Group,
      y = MP_ID,
      fill = MeanScore_GroupZ
    )
  ) +
    geom_tile() +
    scale_fill_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0
    ) +
    labs(
      x = NULL,
      y = NULL,
      fill = "Relative\nMP score",
      title = title_text
    ) +
    theme_bw(
      base_size = 9
    ) +
    theme(
      axis.text.x = element_text(
        angle = 55,
        hjust = 1,
        vjust = 1
      ),
      panel.grid = element_blank()
    )

  ggsave(
    out_file,
    p,
    width = max(
      7,
      length(
        unique(
          x$Group
        )
      ) * 0.42
    ),
    height = 4.8
  )
}


plot_overlap_heatmap <- function(
    dt,
    layer_name,
    title_text,
    out_file
) {
  x <- dt[
    AnnotationLayer == layer_name
  ]

  x[
    ,
    DisplayValue := pmin(
      NegLog10FDR,
      20
    )
  ]

  p <- ggplot(
    x,
    aes(
      x = Group,
      y = MP_ID,
      fill = DisplayValue
    )
  ) +
    geom_tile() +
    scale_fill_gradient(
      low = "white",
      high = "red"
    ) +
    labs(
      x = NULL,
      y = NULL,
      fill = "-log10 FDR\n(capped 20)",
      title = title_text
    ) +
    theme_bw(
      base_size = 9
    ) +
    theme(
      axis.text.x = element_text(
        angle = 55,
        hjust = 1,
        vjust = 1
      ),
      panel.grid = element_blank()
    )

  ggsave(
    out_file,
    p,
    width = max(
      7,
      length(
        unique(
          x$Group
        )
      ) * 0.42
    ),
    height = 4.8
  )
}

# ==============================================================================
# 2. Load data
# ==============================================================================

obj <- readRDS(
  SCRNA_RDS
)

if (!inherits(obj, "Seurat")) {
  stop("scRNA input is not a Seurat object.")
}

meta <- obj[[]]

required_meta <- c(
  PRIMARY_ANNOT,
  SECONDARY_ANNOT,
  BROAD_ANNOT,
  DATASET_COL
)

missing_meta <- setdiff(
  required_meta,
  names(meta)
)

if (length(missing_meta) > 0L) {
  stop(
    "Missing required metadata columns: ",
    paste(
      missing_meta,
      collapse = ", "
    )
  )
}

expr <- get_rna_data(
  obj
)

if (!identical(
  colnames(expr),
  rownames(meta)
)) {
  meta <- meta[
    colnames(expr),
    ,
    drop = FALSE
  ]
}

if (!identical(
  colnames(expr),
  rownames(meta)
)) {
  stop(
    "Could not align RNA expression cells and metadata rows."
  )
}

mp_genes_dt <- fread(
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
  names(mp_genes_dt)
)

if (length(missing_mp_cols) > 0L) {
  stop(
    "Final MP gene table is missing columns: ",
    paste(
      missing_mp_cols,
      collapse = ", "
    )
  )
}

order_status_mp(
  mp_genes_dt
)

mp_sets <- split(
  mp_genes_dt[
    order(
      GeneRank
    ),
    Gene
  ],
  mp_genes_dt[
    order(
      GeneRank
    ),
    MP_ID
  ]
)

mp_ids <- unique(
  mp_genes_dt$MP_ID
)

mp_sets <- mp_sets[
  mp_ids
]

# Check current Ident vs the primary 15-class field.
ident_concordance <- mean(
  as.character(
    Idents(obj)
  ) ==
    as.character(
      meta[[PRIMARY_ANNOT]]
    )
)

# ==============================================================================
# 3. Cell-level MP scores
# ==============================================================================

message("[STEP] Computing deterministic cell-level MP scores...")

score_res <- compute_mp_scores(
  expr = expr,
  mp_sets = mp_sets
)

score_mat <- score_res$scores
coverage <- score_res$coverage

coverage <- merge(
  coverage,
  unique(
    mp_genes_dt[
      ,
      .(
        MP_ID,
        DiseaseStatus
      )
    ]
  ),
  by = "MP_ID",
  all.x = TRUE,
  sort = FALSE
)

order_status_mp(
  coverage
)

fwrite(
  coverage,
  file.path(
    TABLE_DIR,
    "MP_gene_coverage_in_scRNA.tsv"
  ),
  sep = "\t"
)

if (any(
  coverage$FractionUsed <
    MIN_GENE_COVERAGE_FRACTION
)) {
  warning(
    "At least one MP uses <",
    MIN_GENE_COVERAGE_FRACTION,
    " of its top50 genes in the scRNA object."
  )
}

# Dataset-centered score matrix as a sensitivity layer.
score_centered <- score_mat

dataset_values <- as.character(
  meta[[DATASET_COL]]
)

for (mp in colnames(score_centered)) {
  x <- score_centered[, mp]

  dataset_means <- tapply(
    x,
    dataset_values,
    mean,
    na.rm = TRUE
  )

  score_centered[, mp] <- x -
    dataset_means[
      dataset_values
    ]
}

# ==============================================================================
# 4. Score summaries at three annotation resolutions
# ==============================================================================

score_summary_rows <- list()
score_summary_centered_rows <- list()
marker_rows <- list()
overlap_rows <- list()
evidence_rows <- list()

for (layer_name in names(ANNOTATION_LAYERS)) {
  annot_col <- ANNOTATION_LAYERS[[layer_name]]

  message(
    "[STEP] Annotation layer: ",
    layer_name,
    " (",
    annot_col,
    ")"
  )

  groups <- meta[[annot_col]]

  # Raw deterministic MP score.
  s <- summarize_scores_by_group(
    score_mat = score_mat,
    groups = groups,
    layer_name = layer_name
  )

  s <- add_within_mp_group_z(
    s
  )

  score_summary_rows[[layer_name]] <- s

  # Dataset-centered sensitivity score.
  sc <- summarize_scores_by_group(
    score_mat = score_centered,
    groups = groups,
    layer_name = layer_name
  )

  sc <- add_within_mp_group_z(
    sc
  )

  score_summary_centered_rows[[layer_name]] <- sc

  # Annotation-specific marker genes.
  markers <- derive_group_markers(
    expr = expr,
    groups = groups,
    layer_name = layer_name,
    top_n = MARKER_TOP_N,
    min_cells = MIN_CELLS_PER_GROUP
  )

  marker_rows[[layer_name]] <- markers

  # MP top50 vs marker enrichment.
  enrich <- marker_overlap_enrichment(
    mp_sets = mp_sets,
    marker_dt = markers,
    universe_genes = rownames(expr),
    layer_name = layer_name
  )

  overlap_rows[[layer_name]] <- enrich
}

score_summary <- rbindlist(
  score_summary_rows,
  fill = TRUE
)

score_summary_centered <- rbindlist(
  score_summary_centered_rows,
  fill = TRUE
)

marker_table <- rbindlist(
  marker_rows,
  fill = TRUE
)

overlap_table <- rbindlist(
  overlap_rows,
  fill = TRUE
)

# Add PT/HM metadata to all MP-level outputs.
mp_status_map <- unique(
  mp_genes_dt[
    ,
    .(
      MP_ID,
      DiseaseStatus
    )
  ]
)

score_summary <- merge(
  score_summary,
  mp_status_map,
  by = "MP_ID",
  all.x = TRUE,
  sort = FALSE
)

score_summary_centered <- merge(
  score_summary_centered,
  mp_status_map,
  by = "MP_ID",
  all.x = TRUE,
  sort = FALSE
)

overlap_table <- merge(
  overlap_table,
  mp_status_map,
  by = "MP_ID",
  all.x = TRUE,
  sort = FALSE
)

# ==============================================================================
# 5. Parallel evidence summaries
# ==============================================================================

for (layer_name in names(ANNOTATION_LAYERS)) {
  evidence_rows[[layer_name]] <- make_evidence_summary(
    score_summary = score_summary,
    overlap_summary = overlap_table,
    layer_name = layer_name
  )
}

evidence_summary <- rbindlist(
  evidence_rows,
  fill = TRUE
)

evidence_summary <- merge(
  evidence_summary,
  mp_status_map,
  by = "MP_ID",
  all.x = TRUE,
  sort = FALSE
)

# ==============================================================================
# 6. Dataset-stratified primary-15 audit
# ==============================================================================

primary_dataset_scores <- summarize_scores_by_group(
  score_mat = score_mat,
  groups = meta[[PRIMARY_ANNOT]],
  layer_name = "primary15",
  dataset = meta[[DATASET_COL]]
)

primary_dataset_scores <- merge(
  primary_dataset_scores,
  mp_status_map,
  by = "MP_ID",
  all.x = TRUE,
  sort = FALSE
)

primary_dataset_scores <- primary_dataset_scores[
  nCells >= MIN_CELLS_PER_GROUP
]

top_primary_by_dataset <- copy(
  primary_dataset_scores
)

data.table::setorderv(
  top_primary_by_dataset,
  c(
    "Dataset",
    "MP_ID",
    "MeanScore",
    "Group"
  ),
  c(
    1L,
    1L,
    -1L,
    1L
  )
)

top_primary_by_dataset <- top_primary_by_dataset[
  ,
  .SD[1],
  by = .(
    Dataset,
    MP_ID
  )
]

# ==============================================================================
# 7. Save tables
# ==============================================================================

fwrite(
  score_summary,
  file.path(
    TABLE_DIR,
    "MP_score_summary_by_annotation.tsv"
  ),
  sep = "\t"
)

fwrite(
  score_summary_centered,
  file.path(
    TABLE_DIR,
    "MP_score_summary_dataset_centered.tsv"
  ),
  sep = "\t"
)

fwrite(
  marker_table,
  file.path(
    TABLE_DIR,
    "annotation_specificity_markers_top200.tsv"
  ),
  sep = "\t"
)

fwrite(
  overlap_table,
  file.path(
    TABLE_DIR,
    "MP_marker_overlap_enrichment.tsv"
  ),
  sep = "\t"
)

fwrite(
  evidence_summary,
  file.path(
    TABLE_DIR,
    "MP_cellular_annotation_evidence_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  primary_dataset_scores,
  file.path(
    TABLE_DIR,
    "primary15_MP_score_by_dataset.tsv"
  ),
  sep = "\t"
)

fwrite(
  top_primary_by_dataset,
  file.path(
    TABLE_DIR,
    "primary15_top_celltype_by_dataset.tsv"
  ),
  sep = "\t"
)

# Per-layer convenience outputs.
for (layer_name in names(ANNOTATION_LAYERS)) {
  fwrite(
    score_summary[
      AnnotationLayer == layer_name
    ],
    file.path(
      TABLE_DIR,
      paste0(
        layer_name,
        "_MP_score_summary.tsv"
      )
    ),
    sep = "\t"
  )

  fwrite(
    overlap_table[
      AnnotationLayer == layer_name
    ],
    file.path(
      TABLE_DIR,
      paste0(
        layer_name,
        "_MP_marker_overlap.tsv"
      )
    ),
    sep = "\t"
  )
}

# ==============================================================================
# 8. Figures
# ==============================================================================

plot_score_heatmap(
  dt = score_summary,
  layer_name = "primary15",
  title_text = "Final MPs across 15 scRNA cell classes",
  out_file = file.path(
    FIGURE_DIR,
    "primary15_MP_score_heatmap.pdf"
  )
)

plot_score_heatmap(
  dt = score_summary,
  layer_name = "secondary25",
  title_text = "Final MPs across 25 refined scRNA states",
  out_file = file.path(
    FIGURE_DIR,
    "secondary25_MP_score_heatmap.pdf"
  )
)

plot_score_heatmap(
  dt = score_summary,
  layer_name = "broad9",
  title_text = "Final MPs across 9 broad scRNA lineages",
  out_file = file.path(
    FIGURE_DIR,
    "broad9_MP_score_heatmap.pdf"
  )
)

plot_overlap_heatmap(
  dt = overlap_table,
  layer_name = "primary15",
  title_text = "MP top50 enrichment in 15-class markers",
  out_file = file.path(
    FIGURE_DIR,
    "primary15_MP_marker_overlap_heatmap.pdf"
  )
)

plot_overlap_heatmap(
  dt = overlap_table,
  layer_name = "secondary25",
  title_text = "MP top50 enrichment in 25-state markers",
  out_file = file.path(
    FIGURE_DIR,
    "secondary25_MP_marker_overlap_heatmap.pdf"
  )
)

# ==============================================================================
# 9. Save compact core result
# ==============================================================================

saveRDS(
  list(
    parameters = list(
      primary_annotation = PRIMARY_ANNOT,
      secondary_annotation = SECONDARY_ANNOT,
      broad_annotation = BROAD_ANNOT,
      dataset_column = DATASET_COL,
      marker_top_n = MARKER_TOP_N,
      minimum_cells_per_group = MIN_CELLS_PER_GROUP,
      MP_score_definition =
        "Mean per-gene z-standardized RNA log-normalized expression"
    ),
    ident_primary_concordance = ident_concordance,
    MP_gene_coverage = coverage,
    score_summary = score_summary,
    score_summary_dataset_centered = score_summary_centered,
    marker_overlap = overlap_table,
    evidence_summary = evidence_summary,
    primary_dataset_scores = primary_dataset_scores,
    top_primary_by_dataset = top_primary_by_dataset
  ),
  file.path(
    RDS_DIR,
    "M5_Bio_3_2_MP_cellular_annotation_core_results.rds"
  )
)

# ==============================================================================
# 10. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_3_2_MP_cellular_annotation_report.txt"
)

sink(report_file)

cat(
  "M5-Bio.3.2 v1 — FINAL MP CELLULAR ANNOTATION\n"
)
cat(
  "===============================================\n\n"
)

cat(
  "INPUT scRNA OBJECT\n",
  SCRNA_RDS,
  "\n\n",
  sep = ""
)

cat(
  "FINAL MP INPUT\n",
  MP_GENE_FILE,
  "\n\n",
  sep = ""
)

cat(
  "ANNOTATION HIERARCHY\n"
)
cat(
  "Primary: celltype_new1 (15 classes)\n"
)
cat(
  "Secondary: celltypes (25 refined states)\n"
)
cat(
  "Broad sanity: celltype_new (9 lineages)\n\n"
)

cat(
  "CURRENT IDENT VS celltype_new1 CONCORDANCE\n"
)
cat(
  sprintf(
    "%.4f\n\n",
    ident_concordance
  )
)

cat(
  "MP GENE COVERAGE\n"
)
print(
  coverage
)
cat(
  "\n"
)

cat(
  "PRIMARY 15-CLASS PARALLEL EVIDENCE\n"
)

primary_evidence <- evidence_summary[
  AnnotationLayer == "primary15"
]

order_status_mp(
  primary_evidence
)

print(
  primary_evidence
)
cat(
  "\n"
)

cat(
  "SECONDARY 25-STATE PARALLEL EVIDENCE\n"
)

secondary_evidence <- evidence_summary[
  AnnotationLayer == "secondary25"
]

order_status_mp(
  secondary_evidence
)

print(
  secondary_evidence
)
cat(
  "\n"
)

cat(
  "BROAD 9-LINEAGE SANITY EVIDENCE\n"
)

broad_evidence <- evidence_summary[
  AnnotationLayer == "broad9"
]

order_status_mp(
  broad_evidence
)

print(
  broad_evidence
)
cat(
  "\n"
)

cat(
  "DATASET-STRATIFIED PRIMARY15 TOP CELL TYPE\n"
)
print(
  top_primary_by_dataset
)
cat(
  "\n"
)

cat(
  "INTERPRETATION RULE\n"
)
cat(
  "Cellular identity should be assigned from convergent evidence rather than\n"
)
cat(
  "from a single automatic ranking. The primary 15-class MP score is the main\n"
)
cat(
  "annotation layer; 25-state results refine the identity, and the 9-lineage\n"
)
cat(
  "result serves as broad sanity support. Marker-overlap enrichment is an\n"
)
cat(
  "independent supporting layer. Dataset-stratified results are used to detect\n"
)
cat(
  "whether a proposed identity is driven by only one integrated dataset.\n\n"
)

cat(
  "BOUNDARY\n"
)
cat(
  "No SE5/SE7 information, PT/HM scRNA stratification, or functional pathway\n"
)
cat(
  "annotation is used in this step. Final MP names are not changed automatically.\n"
)

sink()

if (requireNamespace("sessioninfo", quietly = TRUE)) {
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
  "\n[DONE] MP cellular annotation."
)
message(
  "Report: ",
  report_file
)
message(
  "Evidence summary: ",
  file.path(
    TABLE_DIR,
    "MP_cellular_annotation_evidence_summary.tsv"
  )
)
