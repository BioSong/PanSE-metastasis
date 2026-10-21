#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.3.3 v2 — Baseline functional annotation of final T12 spatial MPs
#
# PURPOSE
# -------
# Functionally annotate the 9 finalized T12 spatial metaprograms after their
# cellular identities have been established.
#
# Four complementary layers are used:
#   1) Hallmark ORA          — primary, compact functional coordinate system
#   2) Reactome ORA          — pathway-level refinement
#   3) GO Biological Process — process-level refinement
#   4) Dataset-native fGES   — spatially anchored supportive functional layer
#
# The first three analyses use the frozen MP top-50 genes. The fGES analysis
# computes MP scores in the GSE272362 spatial object and summarizes within-
# section Spearman correlations with the existing fGES assay.
#
# IMPORTANT BOUNDARIES
# --------------------
# - Final MP definitions are frozen and are NOT changed.
# - No SE5/SE7 information is used.
# - PT and HM MPs are not manually paired or renamed here.
# - Cellular identities from M5-Bio.3.2 are contextual information only; they
#   do not affect pathway statistics.
# - Spot-level fGES correlations are calculated within each section, but the
#   evidence unit is the section. Section-level rho values are summarized and
#   tested across sections; spots are not treated as independent replicates.
#
# INPUTS
# ------
# Final MP genes:
#   .../M5_Bio_2_2B_GSE272362_final_T12_MP_v1/tables/
#   T12_final_MP_top50_genes.tsv
#
# Per-section NMF results, used only to define the gene-selection universe:
#   .../M5_Bio_2_1_GSE272362_per_section_NMF/nmf_runs/.../*_nmf.RData
#
# Spatial object with fGES assay:
#   ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/GSE272362/
#   PDAC_Updated.rds
#
# Local MSigDB:
#   /Users/kai/SCI/MsigDb/msigdb.2026.1/
#
# OUTPUT
# ------
# .../M5_Bio_3_3_GSE272362_MP_functional_annotation_v1/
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

NMF_RUN_DIR <- file.path(
  ROOT,
  "M5_Bio_2_1_GSE272362_per_section_NMF",
  "nmf_runs"
)

SPATIAL_RDS <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362",
  "PDAC_Updated.rds"
)

CELLULAR_EVIDENCE_FILE <- file.path(
  ROOT,
  "M5_Bio_3_2_GSE272362_MP_cellular_annotation_v1",
  "tables",
  "MP_cellular_annotation_evidence_summary.tsv"
)

MSIGDB_DIR <- "/Users/kai/SCI/MsigDb/msigdb.2026.1"

HALLMARK_EXACT <- file.path(
  MSIGDB_DIR,
  "msigdb.2026.1.Hs.H.rds"
)

C2_FILE <- file.path(
  MSIGDB_DIR,
  "msigdb.2026.1.Hs.C2.rds"
)

C5_FILE <- file.path(
  MSIGDB_DIR,
  "msigdb.2026.1.Hs.C5.rds"
)

OUT_DIR <- file.path(
  ROOT,
  "M5_Bio_3_3_GSE272362_MP_functional_annotation_v1"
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

# ORA parameters.
GENESET_MIN_SIZE <- 10L
GENESET_MAX_SIZE <- 500L
MIN_OVERLAP_FOR_COMPACT <- 2L
COMPACT_TOP_N <- 8L
REDUNDANCY_JACCARD <- 0.50

# fGES parameters.
SPATIAL_SCORE_ASSAY <- "Spatial"
FGES_ASSAY <- "fges"
MIN_SPOTS_PER_SECTION <- 100L
MIN_SECTIONS_FOR_WILCOX <- 4L

# ==============================================================================
# 1. Helpers
# ==============================================================================

resolve_msigdb_file <- function(
    exact_candidates,
    regex_pattern,
    label
) {
  exact_existing <- exact_candidates[
    file.exists(
      exact_candidates
    )
  ]

  if (length(exact_existing) >= 1L) {
    return(
      normalizePath(
        exact_existing[1],
        mustWork = TRUE
      )
    )
  }

  if (!dir.exists(MSIGDB_DIR)) {
    stop(
      "MSigDB directory not found: ",
      MSIGDB_DIR
    )
  }

  candidates <- list.files(
    MSIGDB_DIR,
    pattern = "\\.rds$",
    full.names = TRUE,
    ignore.case = TRUE
  )

  hit <- candidates[
    grepl(
      regex_pattern,
      basename(candidates),
      ignore.case = TRUE,
      perl = TRUE
    )
  ]

  if (length(hit) == 1L) {
    return(
      normalizePath(
        hit,
        mustWork = TRUE
      )
    )
  }

  if (length(hit) == 0L) {
    stop(
      "Could not find ",
      label,
      " RDS in ",
      MSIGDB_DIR,
      "."
    )
  }

  stop(
    "Multiple candidate files found for ",
    label,
    ":\n",
    paste(
      basename(hit),
      collapse = "\n"
    ),
    "\nPlease set the exact path at the top of the script."
  )
}


normalize_geneset_object <- function(
    x,
    source_name
) {
  # Case 1: named list of character vectors.
  if (is.list(x) &&
      !is.data.frame(x) &&
      !is.null(names(x)) &&
      length(names(x)) == length(x)) {
    gs <- lapply(
      x,
      function(v) {
        unique(
          as.character(v)
        )
      }
    )

    gs <- gs[
      lengths(gs) > 0L
    ]

    return(gs)
  }

  # Case 2: data.frame/data.table with standard MSigDB-like columns.
  if (is.data.frame(x)) {
    nm <- names(x)

    gs_col_candidates <- c(
      "gs_name",
      "gene_set",
      "geneset",
      "pathway",
      "term",
      "name"
    )

    gene_col_candidates <- c(
      "db_gene_symbol",
      "gene_symbol",
      "gene",
      "symbol",
      "genes"
    )

    gs_col <- gs_col_candidates[
      gs_col_candidates %in% nm
    ]

    gene_col <- gene_col_candidates[
      gene_col_candidates %in% nm
    ]

    if (length(gs_col) >= 1L &&
        length(gene_col) >= 1L) {
      gs_col <- gs_col[1]
      gene_col <- gene_col[1]

      out <- split(
        as.character(
          x[[gene_col]]
        ),
        as.character(
          x[[gs_col]]
        )
      )

      out <- lapply(
        out,
        unique
      )

      out <- out[
        lengths(out) > 0L
      ]

      return(out)
    }
  }

  # Case 3: list containing a named geneset object.
  if (is.list(x)) {
    for (candidate_name in c(
      "genesets",
      "gene_sets",
      "pathways",
      "sets",
      "gs"
    )) {
      if (candidate_name %in% names(x)) {
        return(
          normalize_geneset_object(
            x[[candidate_name]],
            source_name
          )
        )
      }
    }
  }

  stop(
    "Unsupported gene-set RDS structure for ",
    source_name,
    "."
  )
}


extract_msigdb_subcollection <- function(
    df,
    label,
    subcollection_regex,
    gs_name_regex
) {
  if (!is.data.frame(df)) {
    stop(
      label,
      ": expected the local MSigDB RDS to contain a data.frame."
    )
  }

  required_cols <- c(
    "gs_name",
    "db_gene_symbol"
  )

  missing_cols <- setdiff(
    required_cols,
    names(df)
  )

  if (length(missing_cols) > 0L) {
    stop(
      label,
      ": missing required MSigDB columns: ",
      paste(
        missing_cols,
        collapse = ", "
      )
    )
  }

  keep <- rep(
    FALSE,
    nrow(df)
  )

  if ("gs_subcollection" %in% names(df)) {
    subcollection_value <- as.character(
      df$gs_subcollection
    )

    keep <- keep |
      grepl(
        subcollection_regex,
        subcollection_value,
        ignore.case = TRUE,
        perl = TRUE
      )
  }

  keep <- keep |
    grepl(
      gs_name_regex,
      as.character(
        df$gs_name
      ),
      ignore.case = TRUE,
      perl = TRUE
    )

  out <- df[
    keep,
    ,
    drop = FALSE
  ]

  if (nrow(out) == 0L) {
    available_subcollections <- if (
      "gs_subcollection" %in% names(df)
    ) {
      sort(
        unique(
          as.character(
            df$gs_subcollection
          )
        )
      )
    } else {
      character()
    }

    stop(
      "No ",
      label,
      " gene sets were extracted.\n",
      "Available gs_subcollection values include:\n",
      paste(
        head(
          available_subcollections,
          100L
        ),
        collapse = " | "
      )
    )
  }

  message(
    "[MSIGDB] ",
    label,
    ": ",
    length(
      unique(
        out$gs_name
      )
    ),
    " gene sets / ",
    nrow(out),
    " gene-membership rows"
  )

  out
}


clean_gene_sets <- function(
    gene_sets
) {
  out <- lapply(
    gene_sets,
    function(x) {
      x <- unique(
        as.character(x)
      )

      x <- x[
        !is.na(x) &
          nzchar(x)
      ]

      x
    }
  )

  out[
    lengths(out) > 0L
  ]
}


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
      "Could not retrieve ",
      assay_name,
      " assay ",
      layer_name,
      " matrix."
    )
  }

  x
}


find_metadata_column <- function(
    meta_names,
    preferred
) {
  exact <- preferred[
    preferred %in% meta_names
  ]

  if (length(exact) >= 1L) {
    return(
      exact[1]
    )
  }

  lower_names <- tolower(
    meta_names
  )

  for (candidate in preferred) {
    hit <- which(
      lower_names == tolower(candidate)
    )

    if (length(hit) >= 1L) {
      return(
        meta_names[
          hit[1]
        ]
      )
    }
  }

  NA_character_
}


extract_nmf_universe <- function(
    nmf_run_dir
) {
  files <- list.files(
    nmf_run_dir,
    pattern = "_nmf\\.RData$",
    recursive = TRUE,
    full.names = TRUE
  )

  if (length(files) == 0L) {
    stop(
      "No *_nmf.RData files found under: ",
      nmf_run_dir
    )
  }

  rows <- list()
  gene_counts <- list(
    PT = integer(),
    HM = integer()
  )

  section_counts <- c(
    PT = 0L,
    HM = 0L
  )

  for (f in files) {
    status <- if (
      grepl(
        paste0(
          .Platform$file.sep,
          "PT",
          .Platform$file.sep
        ),
        f,
        fixed = TRUE
      )
    ) {
      "PT"
    } else if (
      grepl(
        paste0(
          .Platform$file.sep,
          "HM",
          .Platform$file.sep
        ),
        f,
        fixed = TRUE
      )
    ) {
      "HM"
    } else {
      NA_character_
    }

    if (is.na(status)) {
      next
    }

    env <- new.env(
      parent = emptyenv()
    )

    load(
      f,
      envir = env
    )

    if (!exists(
      "w",
      envir = env,
      inherits = FALSE
    )) {
      stop(
        "Object 'w' missing from ",
        f
      )
    }

    genes <- unique(
      rownames(
        env$w
      )
    )

    section_counts[status] <- section_counts[status] + 1L

    tab <- table(
      genes
    )

    if (length(gene_counts[[status]]) == 0L) {
      gene_counts[[status]] <- as.integer(
        tab
      )

      names(
        gene_counts[[status]]
      ) <- names(tab)
    } else {
      old <- gene_counts[[status]]
      all_names <- union(
        names(old),
        names(tab)
      )

      merged <- integer(
        length(all_names)
      )

      names(merged) <- all_names

      merged[
        names(old)
      ] <- old

      merged[
        names(tab)
      ] <- merged[
        names(tab)
      ] + as.integer(
        tab
      )

      gene_counts[[status]] <- merged
    }

    rows[[length(rows) + 1L]] <- data.frame(
      File = f,
      DiseaseStatus = status,
      nGenes = length(genes),
      stringsAsFactors = FALSE
    )
  }

  manifest <- do.call(
    rbind,
    rows
  )

  universe_rows <- list()

  for (status in c(
    "PT",
    "HM"
  )) {
    counts <- gene_counts[[status]]

    dt <- data.frame(
      DiseaseStatus = status,
      Gene = names(counts),
      nSectionsPresent = as.integer(
        counts
      ),
      nSectionsTotal = as.integer(
        section_counts[status]
      ),
      FractionSectionsPresent =
        as.numeric(counts) /
          as.numeric(
            section_counts[status]
          ),
      stringsAsFactors = FALSE
    )

    universe_rows[[status]] <- dt
  }

  list(
    manifest = manifest,
    frequency = do.call(
      rbind,
      universe_rows
    ),
    union = list(
      PT = names(
        gene_counts$PT
      ),
      HM = names(
        gene_counts$HM
      )
    ),
    common50 = list(
      PT = names(
        gene_counts$PT
      )[
        gene_counts$PT >=
          ceiling(
            0.5 *
              section_counts["PT"]
          )
      ],
      HM = names(
        gene_counts$HM
      )[
        gene_counts$HM >=
          ceiling(
            0.5 *
              section_counts["HM"]
          )
      ]
    ),
    nSections = section_counts
  )
}


run_ora_collection <- function(
    mp_sets,
    mp_status,
    gene_sets,
    universes,
    collection_name,
    min_size = 10L,
    max_size = 500L,
    universe_label = "status_union"
) {
  rows <- list()
  idx <- 0L

  for (mp in names(mp_sets)) {
    status <- mp_status[
      mp
    ]

    universe <- unique(
      universes[[status]]
    )

    if (length(universe) == 0L) {
      stop(
        "Empty universe for status: ",
        status
      )
    }

    mp_genes <- intersect(
      unique(
        mp_sets[[mp]]
      ),
      universe
    )

    N <- length(
      universe
    )

    n <- length(
      mp_genes
    )

    if (n == 0L) {
      next
    }

    for (term in names(gene_sets)) {
      gs <- intersect(
        gene_sets[[term]],
        universe
      )

      K <- length(
        gs
      )

      if (K < min_size ||
          K > max_size) {
        next
      }

      overlap_genes <- intersect(
        mp_genes,
        gs
      )

      k <- length(
        overlap_genes
      )

      p <- phyper(
        q = k - 1L,
        m = K,
        n = N - K,
        k = n,
        lower.tail = FALSE
      )

      fold_enrichment <- if (
        k > 0L
      ) {
        (k / n) /
          (K / N)
      } else {
        0
      }

      idx <- idx + 1L

      rows[[idx]] <- data.frame(
        MP_ID = mp,
        DiseaseStatus = status,
        Collection = collection_name,
        Universe = universe_label,
        Term = term,
        UniverseSize = N,
        MPGenesInUniverse = n,
        GeneSetSizeInUniverse = K,
        OverlapCount = k,
        FoldEnrichment = fold_enrichment,
        P = p,
        OverlapGenes = paste(
          overlap_genes,
          collapse = " | "
        ),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(rows) == 0L) {
    return(
      data.frame()
    )
  }

  out <- do.call(
    rbind,
    rows
  )

  out$FDR <- NA_real_

  key <- interaction(
    out$MP_ID,
    out$Collection,
    out$Universe,
    drop = TRUE
  )

  for (lev in levels(key)) {
    ii <- which(
      key == lev
    )

    out$FDR[ii] <- p.adjust(
      out$P[ii],
      method = "BH"
    )
  }

  out$NegLog10FDR <- -log10(
    pmax(
      out$FDR,
      1e-300
    )
  )

  out
}


jaccard <- function(
    a,
    b
) {
  a <- unique(a)
  b <- unique(b)

  den <- length(
    union(
      a,
      b
    )
  )

  if (den == 0L) {
    return(0)
  }

  length(
    intersect(
      a,
      b
    )
  ) / den
}


compact_terms_for_mp <- function(
    ora_dt,
    gene_sets,
    top_n = 8L,
    fdr_cut = 0.05,
    min_overlap = 2L,
    redundancy_jaccard = 0.50
) {
  x <- ora_dt[
    is.finite(
      ora_dt$FDR
    ) &
      ora_dt$FDR <= fdr_cut &
      ora_dt$OverlapCount >= min_overlap,
    ,
    drop = FALSE
  ]

  if (nrow(x) == 0L) {
    x <- ora_dt[
      ora_dt$OverlapCount >= min_overlap,
      ,
      drop = FALSE
    ]
  }

  if (nrow(x) == 0L) {
    return(
      x
    )
  }

  ord <- order(
    x$FDR,
    -x$OverlapCount,
    -x$FoldEnrichment,
    x$Term,
    na.last = TRUE
  )

  x <- x[
    ord,
    ,
    drop = FALSE
  ]

  selected_rows <- integer()
  selected_terms <- character()

  for (i in seq_len(
    nrow(x)
  )) {
    term <- x$Term[i]

    if (!term %in% names(
      gene_sets
    )) {
      next
    }

    if (length(selected_terms) == 0L) {
      selected_rows <- c(
        selected_rows,
        i
      )

      selected_terms <- c(
        selected_terms,
        term
      )
    } else {
      sim <- vapply(
        selected_terms,
        function(s) {
          jaccard(
            gene_sets[[term]],
            gene_sets[[s]]
          )
        },
        numeric(1)
      )

      if (all(
        sim < redundancy_jaccard
      )) {
        selected_rows <- c(
          selected_rows,
          i
        )

        selected_terms <- c(
          selected_terms,
          term
        )
      }
    }

    if (length(selected_rows) >= top_n) {
      break
    }
  }

  out <- x[
    selected_rows,
    ,
    drop = FALSE
  ]

  out$CompactRank <- seq_len(
    nrow(out)
  )

  out
}


compact_collection <- function(
    ora_dt,
    gene_sets,
    collection_name
) {
  subset_dt <- ora_dt[
    ora_dt$Collection == collection_name &
      ora_dt$Universe == "status_union",
    ,
    drop = FALSE
  ]

  if (nrow(subset_dt) == 0L) {
    return(
      data.frame()
    )
  }

  rows <- list()
  idx <- 0L

  for (mp in unique(
    subset_dt$MP_ID
  )) {
    x <- subset_dt[
      subset_dt$MP_ID == mp,
      ,
      drop = FALSE
    ]

    y <- compact_terms_for_mp(
      ora_dt = x,
      gene_sets = gene_sets,
      top_n = COMPACT_TOP_N,
      fdr_cut = 0.05,
      min_overlap = MIN_OVERLAP_FOR_COMPACT,
      redundancy_jaccard =
        REDUNDANCY_JACCARD
    )

    if (nrow(y) > 0L) {
      idx <- idx + 1L
      rows[[idx]] <- y
    }
  }

  if (length(rows) == 0L) {
    return(
      data.frame()
    )
  }

  do.call(
    rbind,
    rows
  )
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

  x <- expr[
    genes,
    ,
    drop = FALSE
  ]

  gene_mean <- Matrix::rowMeans(
    x
  )

  gene_sq_mean <- Matrix::rowMeans(
    x ^ 2
  )

  gene_sd <- sqrt(
    pmax(
      gene_sq_mean -
        gene_mean ^ 2,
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

    coverage_rows[[mp]] <- data.frame(
      MP_ID = mp,
      nGenesRequested = length(
        requested
      ),
      nGenesPresent = length(
        present
      ),
      nGenesUsed = length(
        valid
      ),
      stringsAsFactors = FALSE
    )

    if (length(valid) == 0L) {
      stop(
        "No valid spatial genes for ",
        mp
      )
    }

    xv <- x[
      valid,
      ,
      drop = FALSE
    ]

    inv_sd <- 1 /
      gene_sd[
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

    score_list[[mp]] <-
      as.numeric(
        Matrix::colMeans(
          weighted
        ) -
          constant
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
    coverage = do.call(
      rbind,
      coverage_rows
    )
  )
}


run_fges_section_correlations <- function(
    mp_score_mat,
    fges_mat,
    meta,
    section_col,
    status_col,
    mp_status,
    min_spots = 100L
) {
  common_spots <- Reduce(
    intersect,
    list(
      colnames(
        mp_score_mat
      ),
      colnames(
        fges_mat
      ),
      rownames(
        meta
      )
    )
  )

  if (length(common_spots) == 0L) {
    stop(
      "No common spots among MP scores, fGES and metadata."
    )
  }

  mp_score_mat <- mp_score_mat[
    ,
    common_spots,
    drop = FALSE
  ]

  fges_mat <- fges_mat[
    ,
    common_spots,
    drop = FALSE
  ]

  meta2 <- meta[
    common_spots,
    ,
    drop = FALSE
  ]

  section_vec <- as.character(
    meta2[[section_col]]
  )

  if (!is.na(status_col)) {
    status_vec <- as.character(
      meta2[[status_col]]
    )
  } else {
    status_vec <- rep(
      NA_character_,
      length(
        section_vec
      )
    )
  }

  sections <- unique(
    section_vec
  )

  rows <- list()
  idx <- 0L

  for (sec in sections) {
    sec_idx <- which(
      section_vec == sec
    )

    if (length(sec_idx) < min_spots) {
      next
    }

    sec_status <- unique(
      status_vec[
        sec_idx
      ]
    )

    sec_status <- sec_status[
      !is.na(
        sec_status
      ) &
        nzchar(
          sec_status
        )
    ]

    sec_status <- if (
      length(sec_status) == 1L
    ) {
      sec_status
    } else {
      NA_character_
    }

    for (mp in rownames(
      mp_score_mat
    )) {
      desired_status <- mp_status[
        mp
      ]

      if (!is.na(status_col) &&
          !is.na(sec_status) &&
          desired_status != sec_status) {
        next
      }

      x <- mp_score_mat[
        mp,
        sec_idx
      ]

      if (sd(x) == 0 ||
          all(!is.finite(x))) {
        next
      }

      for (fg in rownames(
        fges_mat
      )) {
        y <- as.numeric(
          fges_mat[
            fg,
            sec_idx
          ]
        )

        ok <- is.finite(x) &
          is.finite(y)

        if (sum(ok) < min_spots) {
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

        rows[[idx]] <- data.frame(
          MP_ID = mp,
          DiseaseStatus = desired_status,
          Section = sec,
          SectionStatus = sec_status,
          fGES = fg,
          nSpots = sum(ok),
          SpearmanRho = as.numeric(
            rho
          ),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(rows) == 0L) {
    return(
      data.frame()
    )
  }

  do.call(
    rbind,
    rows
  )
}


summarize_fges <- function(
    section_cor,
    min_sections_for_test = 4L
) {
  if (nrow(section_cor) == 0L) {
    return(
      data.frame()
    )
  }

  keys <- unique(
    section_cor[
      ,
      c(
        "MP_ID",
        "DiseaseStatus",
        "fGES"
      ),
      drop = FALSE
    ]
  )

  rows <- vector(
    "list",
    nrow(keys)
  )

  for (i in seq_len(
    nrow(keys)
  )) {
    mp <- keys$MP_ID[i]
    status <- keys$DiseaseStatus[i]
    fg <- keys$fGES[i]

    x <- section_cor$SpearmanRho[
      section_cor$MP_ID == mp &
        section_cor$fGES == fg
    ]

    x <- x[
      is.finite(x)
    ]

    p <- NA_real_

    if (length(x) >=
        min_sections_for_test &&
        any(x != 0)) {
      p <- tryCatch(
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

    rows[[i]] <- data.frame(
      MP_ID = mp,
      DiseaseStatus = status,
      fGES = fg,
      nSections = length(x),
      MedianRho = if (
        length(x) > 0L
      ) median(x) else NA_real_,
      MeanRho = if (
        length(x) > 0L
      ) mean(x) else NA_real_,
      FractionPositive = if (
        length(x) > 0L
      ) mean(x > 0) else NA_real_,
      FractionNegative = if (
        length(x) > 0L
      ) mean(x < 0) else NA_real_,
      P = p,
      stringsAsFactors = FALSE
    )
  }

  out <- do.call(
    rbind,
    rows
  )

  out$FDR <- p.adjust(
    out$P,
    method = "BH"
  )

  out
}


make_functional_summary <- function(
    mp_ids,
    mp_status,
    compact_h,
    compact_r,
    compact_g,
    fges_summary
) {
  rows <- list()

  collapse_terms <- function(
      dt,
      mp,
      n = 5L
  ) {
    x <- dt[
      dt$MP_ID == mp,
      ,
      drop = FALSE
    ]

    if (nrow(x) == 0L) {
      return("")
    }

    x <- x[
      order(
        x$CompactRank
      ),
      ,
      drop = FALSE
    ]

    paste(
      head(
        x$Term,
        n
      ),
      collapse = " | "
    )
  }

  collapse_fges <- function(
      dt,
      mp,
      positive = TRUE,
      n = 5L
  ) {
    x <- dt[
      dt$MP_ID == mp &
        is.finite(
          dt$MedianRho
        ),
      ,
      drop = FALSE
    ]

    if (nrow(x) == 0L) {
      return("")
    }

    if (positive) {
      x <- x[
        order(
          -x$MedianRho
        ),
        ,
        drop = FALSE
      ]
    } else {
      x <- x[
        order(
          x$MedianRho
        ),
        ,
        drop = FALSE
      ]
    }

    x <- head(
      x,
      n
    )

    paste(
      paste0(
        x$fGES,
        " (rho=",
        sprintf(
          "%.2f",
          x$MedianRho
        ),
        ")"
      ),
      collapse = " | "
    )
  }

  for (mp in mp_ids) {
    rows[[mp]] <- data.frame(
      MP_ID = mp,
      DiseaseStatus = unname(
        mp_status[
          mp
        ]
      ),
      TopHallmark = collapse_terms(
        compact_h,
        mp
      ),
      TopReactome = collapse_terms(
        compact_r,
        mp
      ),
      TopGOBP = collapse_terms(
        compact_g,
        mp
      ),
      TopPositive_fGES = collapse_fges(
        fges_summary,
        mp,
        positive = TRUE
      ),
      TopNegative_fGES = collapse_fges(
        fges_summary,
        mp,
        positive = FALSE
      ),
      stringsAsFactors = FALSE
    )
  }

  do.call(
    rbind,
    rows
  )
}


plot_hallmark_heatmap <- function(
    ora_hallmark,
    out_file
) {
  x <- ora_hallmark[
    ora_hallmark$Universe == "status_union",
    ,
    drop = FALSE
  ]

  # Keep terms with at least one FDR <= 0.05 across MPs; if too few, use the
  # 20 strongest terms overall.
  sig_terms <- unique(
    x$Term[
      is.finite(
        x$FDR
      ) &
        x$FDR <= 0.05
    ]
  )

  if (length(sig_terms) < 5L) {
    term_strength <- aggregate(
      NegLog10FDR ~ Term,
      data = x,
      FUN = max,
      na.rm = TRUE
    )

    term_strength <- term_strength[
      order(
        -term_strength$NegLog10FDR
      ),
      ,
      drop = FALSE
    ]

    sig_terms <- head(
      term_strength$Term,
      20L
    )
  }

  plot_dt <- x[
    x$Term %in% sig_terms,
    c(
      "MP_ID",
      "Term",
      "NegLog10FDR"
    ),
    drop = FALSE
  ]

  plot_dt$NegLog10FDR[
    !is.finite(
      plot_dt$NegLog10FDR
    )
  ] <- 0

  plot_dt$Display <- pmin(
    plot_dt$NegLog10FDR,
    20
  )

  p <- ggplot(
    plot_dt,
    aes(
      x = Term,
      y = MP_ID,
      fill = Display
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
      title = "Hallmark enrichment of final spatial MPs"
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
    width = max(
      9,
      length(
        unique(
          plot_dt$Term
        )
      ) * 0.38
    ),
    height = 5.2
  )
}


plot_compact_dotplot <- function(
    compact_dt,
    title_text,
    out_file
) {
  if (nrow(compact_dt) == 0L) {
    return(
      invisible(NULL)
    )
  }

  plot_dt <- compact_dt

  plot_dt$TermLabel <- factor(
    paste0(
      plot_dt$MP_ID,
      " :: ",
      plot_dt$Term
    ),
    levels = rev(
      unique(
        paste0(
          plot_dt$MP_ID,
          " :: ",
          plot_dt$Term
        )
      )
    )
  )

  p <- ggplot(
    plot_dt,
    aes(
      x = FoldEnrichment,
      y = TermLabel,
      size = OverlapCount,
      fill = NegLog10FDR
    )
  ) +
    geom_point(
      shape = 21
    ) +
    scale_fill_gradient(
      low = "white",
      high = "red"
    ) +
    labs(
      x = "Fold enrichment",
      y = NULL,
      size = "Overlap",
      fill = "-log10 FDR",
      title = title_text
    ) +
    theme_bw(
      base_size = 8
    )

  ggsave(
    out_file,
    p,
    width = 9,
    height = max(
      6,
      nrow(plot_dt) * 0.20
    )
  )
}


plot_fges_heatmap <- function(
    fges_summary,
    out_file
) {
  if (nrow(fges_summary) == 0L) {
    return(
      invisible(NULL)
    )
  }

  plot_dt <- fges_summary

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
      limits = c(
        -1,
        1
      )
    ) +
    labs(
      x = NULL,
      y = NULL,
      fill = "Median\nsection rho",
      title = "Spatial MP association with dataset-native fGES"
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
    height = 5.2
  )
}

# ==============================================================================
# 2. Load final MPs and define PT/HM NMF gene universes
# ==============================================================================

if (!file.exists(
  MP_GENE_FILE
)) {
  stop(
    "Final MP gene file not found: ",
    MP_GENE_FILE
  )
}

mp_gene_dt <- data.table::fread(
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
  names(
    mp_gene_dt
  )
)

if (length(
  missing_mp_cols
) > 0L) {
  stop(
    "MP gene table missing columns: ",
    paste(
      missing_mp_cols,
      collapse = ", "
    )
  )
}

mp_ids <- unique(
  mp_gene_dt$MP_ID
)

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
    c(
      "MP_ID",
      "DiseaseStatus"
    ),
    with = FALSE
  ]
)

mp_status <- setNames(
  mp_status_dt$DiseaseStatus,
  mp_status_dt$MP_ID
)

message(
  "[STEP] Building NMF gene-selection universes..."
)

nmf_universe <- extract_nmf_universe(
  NMF_RUN_DIR
)

data.table::fwrite(
  data.table::as.data.table(
    nmf_universe$manifest
  ),
  file.path(
    TABLE_DIR,
    "NMF_universe_section_manifest.tsv"
  ),
  sep = "\t"
)

data.table::fwrite(
  data.table::as.data.table(
    nmf_universe$frequency
  ),
  file.path(
    TABLE_DIR,
    "NMF_gene_universe_frequency.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 3. Load local MSigDB collections
# ==============================================================================

for (f in c(
  HALLMARK_EXACT,
  C2_FILE,
  C5_FILE
)) {
  if (!file.exists(f)) {
    stop(
      "Required local MSigDB file not found: ",
      f
    )
  }
}

HALLMARK_FILE <- normalizePath(
  HALLMARK_EXACT,
  mustWork = TRUE
)

C2_FILE <- normalizePath(
  C2_FILE,
  mustWork = TRUE
)

C5_FILE <- normalizePath(
  C5_FILE,
  mustWork = TRUE
)

message(
  "[MSIGDB] Hallmark file: ",
  HALLMARK_FILE
)
message(
  "[MSIGDB] C2 file: ",
  C2_FILE
)
message(
  "[MSIGDB] C5 file: ",
  C5_FILE
)

hallmark_raw <- readRDS(
  HALLMARK_FILE
)

c2_raw <- readRDS(
  C2_FILE
)

c5_raw <- readRDS(
  C5_FILE
)

# The user's local 2026.1 files are MSigDB membership data.frames with columns
# including gs_name, gs_collection, gs_subcollection and db_gene_symbol.
# Reactome is extracted from the complete C2 file, and GO Biological Process
# is extracted from the complete C5 file.
reactome_raw <- extract_msigdb_subcollection(
  df = c2_raw,
  label = "Reactome",
  subcollection_regex = "REACTOME",
  gs_name_regex = "^REACTOME_"
)

gobp_raw <- extract_msigdb_subcollection(
  df = c5_raw,
  label = "GO Biological Process",
  subcollection_regex = "^GO[:._ -]?BP$|GOBP|BIOLOGICAL[ _-]?PROCESS",
  gs_name_regex = "^GOBP_"
)

hallmark <- clean_gene_sets(
  normalize_geneset_object(
    hallmark_raw,
    "Hallmark"
  )
)

reactome <- clean_gene_sets(
  normalize_geneset_object(
    reactome_raw,
    "Reactome"
  )
)

gobp <- clean_gene_sets(
  normalize_geneset_object(
    gobp_raw,
    "GO_BP"
  )
)

if (length(hallmark) == 0L) {
  stop("Hallmark extraction produced zero gene sets.")
}

if (length(reactome) == 0L) {
  stop("Reactome extraction produced zero gene sets.")
}

if (length(gobp) == 0L) {
  stop("GO Biological Process extraction produced zero gene sets.")
}

reactome_subcollections <- if (
  "gs_subcollection" %in% names(reactome_raw)
) {
  paste(
    sort(
      unique(
        as.character(
          reactome_raw$gs_subcollection
        )
      )
    ),
    collapse = " | "
  )
} else {
  ""
}

gobp_subcollections <- if (
  "gs_subcollection" %in% names(gobp_raw)
) {
  paste(
    sort(
      unique(
        as.character(
          gobp_raw$gs_subcollection
        )
      )
    ),
    collapse = " | "
  )
} else {
  ""
}

geneset_manifest <- data.frame(
  Collection = c(
    "Hallmark",
    "Reactome",
    "GO_BP"
  ),
  File = c(
    HALLMARK_FILE,
    C2_FILE,
    C5_FILE
  ),
  ExtractedSubcollection = c(
    "H",
    reactome_subcollections,
    gobp_subcollections
  ),
  nGeneSets = c(
    length(hallmark),
    length(reactome),
    length(gobp)
  ),
  stringsAsFactors = FALSE
)

data.table::fwrite(
  data.table::as.data.table(
    geneset_manifest
  ),
  file.path(
    TABLE_DIR,
    "geneset_collection_manifest.tsv"
  ),
  sep = "\t"
)

# Keep a small audit of the local MSigDB structure used in this run.
msigdb_structure_audit <- data.frame(
  File = c(
    HALLMARK_FILE,
    C2_FILE,
    C5_FILE
  ),
  ObjectClass = c(
    paste(
      class(hallmark_raw),
      collapse = ","
    ),
    paste(
      class(c2_raw),
      collapse = ","
    ),
    paste(
      class(c5_raw),
      collapse = ","
    )
  ),
  nRows = c(
    if (is.data.frame(hallmark_raw)) nrow(hallmark_raw) else NA_integer_,
    if (is.data.frame(c2_raw)) nrow(c2_raw) else NA_integer_,
    if (is.data.frame(c5_raw)) nrow(c5_raw) else NA_integer_
  ),
  stringsAsFactors = FALSE
)

data.table::fwrite(
  data.table::as.data.table(
    msigdb_structure_audit
  ),
  file.path(
    TABLE_DIR,
    "msigdb_local_structure_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 4. ORA — primary status-union universe + common50 sensitivity
# ==============================================================================

message(
  "[STEP] Running Hallmark / Reactome / GO BP ORA..."
)

collections <- list(
  Hallmark = hallmark,
  Reactome = reactome,
  GO_BP = gobp
)

ora_rows <- list()
idx <- 0L

for (collection_name in names(
  collections
)) {
  gs <- collections[[collection_name]]

  idx <- idx + 1L

  ora_rows[[idx]] <- run_ora_collection(
    mp_sets = mp_sets,
    mp_status = mp_status,
    gene_sets = gs,
    universes = nmf_universe$union,
    collection_name = collection_name,
    min_size = GENESET_MIN_SIZE,
    max_size = GENESET_MAX_SIZE,
    universe_label = "status_union"
  )

  # Sensitivity analysis with genes present in >=50% of sections of the same
  # disease status.
  idx <- idx + 1L

  ora_rows[[idx]] <- run_ora_collection(
    mp_sets = mp_sets,
    mp_status = mp_status,
    gene_sets = gs,
    universes = nmf_universe$common50,
    collection_name = collection_name,
    min_size = GENESET_MIN_SIZE,
    max_size = GENESET_MAX_SIZE,
    universe_label = "status_common50"
  )
}

ora_all <- do.call(
  rbind,
  ora_rows
)

data.table::fwrite(
  data.table::as.data.table(
    ora_all
  ),
  file.path(
    TABLE_DIR,
    "MP_functional_ORA_all.tsv"
  ),
  sep = "\t"
)

# Main compact terms are selected only from the primary status-union universe.
compact_hallmark <- compact_collection(
  ora_dt = ora_all,
  gene_sets = hallmark,
  collection_name = "Hallmark"
)

compact_reactome <- compact_collection(
  ora_dt = ora_all,
  gene_sets = reactome,
  collection_name = "Reactome"
)

compact_gobp <- compact_collection(
  ora_dt = ora_all,
  gene_sets = gobp,
  collection_name = "GO_BP"
)

data.table::fwrite(
  data.table::as.data.table(
    compact_hallmark
  ),
  file.path(
    TABLE_DIR,
    "Hallmark_compact_MP_annotation.tsv"
  ),
  sep = "\t"
)

data.table::fwrite(
  data.table::as.data.table(
    compact_reactome
  ),
  file.path(
    TABLE_DIR,
    "Reactome_compact_MP_annotation.tsv"
  ),
  sep = "\t"
)

data.table::fwrite(
  data.table::as.data.table(
    compact_gobp
  ),
  file.path(
    TABLE_DIR,
    "GOBP_compact_MP_annotation.tsv"
  ),
  sep = "\t"
)

# Hallmark sensitivity concordance: best terms in union vs common50.
hallmark_main <- ora_all[
  ora_all$Collection == "Hallmark" &
    ora_all$Universe ==
      "status_union",
  ,
  drop = FALSE
]

hallmark_sens <- ora_all[
  ora_all$Collection == "Hallmark" &
    ora_all$Universe ==
      "status_common50",
  ,
  drop = FALSE
]

best_hallmark <- function(
    x
) {
  rows <- list()

  for (mp in unique(
    x$MP_ID
  )) {
    z <- x[
      x$MP_ID == mp,
      ,
      drop = FALSE
    ]

    z <- z[
      order(
        z$FDR,
        -z$OverlapCount,
        -z$FoldEnrichment
      ),
      ,
      drop = FALSE
    ]

    rows[[mp]] <- z[
      1,
      c(
        "MP_ID",
        "DiseaseStatus",
        "Universe",
        "Term",
        "OverlapCount",
        "FoldEnrichment",
        "FDR"
      ),
      drop = FALSE
    ]
  }

  do.call(
    rbind,
    rows
  )
}

hallmark_best_main <- best_hallmark(
  hallmark_main
)

hallmark_best_sens <- best_hallmark(
  hallmark_sens
)

hallmark_sensitivity <- merge(
  hallmark_best_main,
  hallmark_best_sens,
  by = c(
    "MP_ID",
    "DiseaseStatus"
  ),
  suffixes = c(
    "_union",
    "_common50"
  ),
  all = TRUE,
  sort = FALSE
)

hallmark_sensitivity$SameTopHallmark <-
  hallmark_sensitivity$Term_union ==
    hallmark_sensitivity$Term_common50

data.table::fwrite(
  data.table::as.data.table(
    hallmark_sensitivity
  ),
  file.path(
    TABLE_DIR,
    "Hallmark_universe_sensitivity.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. Dataset-native fGES spatial functional anchoring
# ==============================================================================

message(
  "[STEP] Spatial fGES functional anchoring..."
)

if (!file.exists(
  SPATIAL_RDS
)) {
  stop(
    "Spatial object not found: ",
    SPATIAL_RDS
  )
}

spatial_obj <- readRDS(
  SPATIAL_RDS
)

if (!inherits(
  spatial_obj,
  "Seurat"
)) {
  stop(
    "PDAC_Updated.rds is not a Seurat object."
  )
}

if (!FGES_ASSAY %in%
    Assays(
      spatial_obj
    )) {
  stop(
    "fGES assay not found in spatial object."
  )
}

if (!SPATIAL_SCORE_ASSAY %in%
    Assays(
      spatial_obj
    )) {
  stop(
    "Spatial score assay not found: ",
    SPATIAL_SCORE_ASSAY
  )
}

spatial_expr <- get_assay_data_safe(
  spatial_obj,
  SPATIAL_SCORE_ASSAY,
  "data"
)

fges_mat <- get_assay_data_safe(
  spatial_obj,
  FGES_ASSAY,
  "data"
)

meta <- spatial_obj[[]]

section_col <- find_metadata_column(
  names(
    meta
  ),
  c(
    "ImageName",
    "image_name",
    "section",
    "Section",
    "sample",
    "sample_id",
    "orig.ident"
  )
)

if (is.na(
  section_col
)) {
  stop(
    "Could not identify section metadata column."
  )
}

status_col <- find_metadata_column(
  names(
    meta
  ),
  c(
    "DiseaseStatus",
    "disease_status",
    "Status",
    "status"
  )
)

if (is.na(
  status_col
)) {
  warning(
    "No disease-status metadata column detected. ",
    "fGES correlations will use all eligible sections for every MP."
  )
}

mp_spatial_score <- compute_sparse_gene_z_score(
  expr = spatial_expr,
  gene_sets = mp_sets
)

data.table::fwrite(
  data.table::as.data.table(
    mp_spatial_score$coverage
  ),
  file.path(
    TABLE_DIR,
    "MP_gene_coverage_in_spatial_assay.tsv"
  ),
  sep = "\t"
)

fges_section_cor <- run_fges_section_correlations(
  mp_score_mat =
    mp_spatial_score$scores,
  fges_mat = fges_mat,
  meta = meta,
  section_col = section_col,
  status_col = status_col,
  mp_status = mp_status,
  min_spots = MIN_SPOTS_PER_SECTION
)

fges_summary <- summarize_fges(
  section_cor = fges_section_cor,
  min_sections_for_test =
    MIN_SECTIONS_FOR_WILCOX
)

data.table::fwrite(
  data.table::as.data.table(
    fges_section_cor
  ),
  file.path(
    TABLE_DIR,
    "MP_fGES_section_level_correlations.tsv"
  ),
  sep = "\t"
)

data.table::fwrite(
  data.table::as.data.table(
    fges_summary
  ),
  file.path(
    TABLE_DIR,
    "MP_fGES_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Integrated functional summary — descriptive, not a composite score
# ==============================================================================

functional_summary <- make_functional_summary(
  mp_ids = mp_ids,
  mp_status = mp_status,
  compact_h = compact_hallmark,
  compact_r = compact_reactome,
  compact_g = compact_gobp,
  fges_summary = fges_summary
)

# Optionally attach the already-completed primary cellular identity evidence.
if (file.exists(
  CELLULAR_EVIDENCE_FILE
)) {
  cellular <- data.table::fread(
    CELLULAR_EVIDENCE_FILE
  )

  cellular_primary <- cellular[
    cellular$AnnotationLayer ==
      "primary15",
    c(
      "MP_ID",
      "TopScoreGroup",
      "TopMarkerGroup",
      "Top1Concordant"
    ),
    with = FALSE
  ]

  names(
    cellular_primary
  ) <- c(
    "MP_ID",
    "Primary15_TopScoreGroup",
    "Primary15_TopMarkerGroup",
    "Primary15_Top1Concordant"
  )

  functional_summary <- merge(
    functional_summary,
    as.data.frame(
      cellular_primary
    ),
    by = "MP_ID",
    all.x = TRUE,
    sort = FALSE
  )
}

data.table::fwrite(
  data.table::as.data.table(
    functional_summary
  ),
  file.path(
    TABLE_DIR,
    "MP_functional_annotation_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 7. Figures
# ==============================================================================

plot_hallmark_heatmap(
  ora_hallmark = hallmark_main,
  out_file = file.path(
    FIGURE_DIR,
    "Hallmark_MP_enrichment_heatmap.pdf"
  )
)

plot_compact_dotplot(
  compact_dt = compact_reactome,
  title_text =
    "Compact Reactome annotation of final spatial MPs",
  out_file = file.path(
    FIGURE_DIR,
    "Reactome_compact_MP_dotplot.pdf"
  )
)

plot_compact_dotplot(
  compact_dt = compact_gobp,
  title_text =
    "Compact GO biological-process annotation of final spatial MPs",
  out_file = file.path(
    FIGURE_DIR,
    "GOBP_compact_MP_dotplot.pdf"
  )
)

plot_fges_heatmap(
  fges_summary = fges_summary,
  out_file = file.path(
    FIGURE_DIR,
    "MP_fGES_median_section_rho_heatmap.pdf"
  )
)

# ==============================================================================
# 8. Save compact core object
# ==============================================================================

saveRDS(
  list(
    parameters = list(
      ORA_universe =
        "status-specific union of genes eligible for NMF in >=1 section",
      ORA_sensitivity_universe =
        "status-specific genes eligible for NMF in >=50% sections",
      geneset_min_size =
        GENESET_MIN_SIZE,
      geneset_max_size =
        GENESET_MAX_SIZE,
      compact_top_n =
        COMPACT_TOP_N,
      compact_redundancy_jaccard =
        REDUNDANCY_JACCARD,
      fGES_section_column =
        section_col,
      fGES_status_column =
        status_col,
      fGES_min_spots_per_section =
        MIN_SPOTS_PER_SECTION
    ),
    geneset_manifest =
      geneset_manifest,
    NMF_universe =
      nmf_universe,
    ORA_all =
      ora_all,
    compact_hallmark =
      compact_hallmark,
    compact_reactome =
      compact_reactome,
    compact_gobp =
      compact_gobp,
    hallmark_sensitivity =
      hallmark_sensitivity,
    fGES_section_correlations =
      fges_section_cor,
    fGES_summary =
      fges_summary,
    functional_summary =
      functional_summary
  ),
  file.path(
    RDS_DIR,
    "M5_Bio_3_3_MP_functional_annotation_core_results.rds"
  )
)

# ==============================================================================
# 9. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_3_3_MP_functional_annotation_report.txt"
)

sink(
  report_file
)

cat(
  "M5-Bio.3.3 v2 — BASELINE FUNCTIONAL ANNOTATION OF FINAL MPs\n"
)
cat(
  "===========================================================\n\n"
)

cat(
  "ANALYSIS BOUNDARY\n"
)
cat(
  "Final T12 MP definitions are frozen. No SE5/SE7 information is used.\n"
)
cat(
  "PT/HM MPs are not manually paired or renamed in this step.\n\n"
)

cat(
  "GENE-SET COLLECTIONS (LOCAL MSigDB 2026.1)\n"
)
print(
  geneset_manifest
)
cat(
  "\n"
)

cat(
  "NMF UNIVERSE\n"
)
cat(
  "PT sections: ",
  nmf_universe$nSections["PT"],
  "\n",
  sep = ""
)
cat(
  "HM sections: ",
  nmf_universe$nSections["HM"],
  "\n",
  sep = ""
)
cat(
  "PT union genes: ",
  length(
    nmf_universe$union$PT
  ),
  "\n",
  sep = ""
)
cat(
  "HM union genes: ",
  length(
    nmf_universe$union$HM
  ),
  "\n",
  sep = ""
)
cat(
  "PT common50 genes: ",
  length(
    nmf_universe$common50$PT
  ),
  "\n",
  sep = ""
)
cat(
  "HM common50 genes: ",
  length(
    nmf_universe$common50$HM
  ),
  "\n\n",
  sep = ""
)

cat(
  "HALLMARK UNIVERSE SENSITIVITY\n"
)
print(
  hallmark_sensitivity
)
cat(
  "\n"
)

cat(
  "COMPACT HALLMARK ANNOTATION\n"
)
print(
  compact_hallmark[
    ,
    c(
      "MP_ID",
      "DiseaseStatus",
      "CompactRank",
      "Term",
      "OverlapCount",
      "FoldEnrichment",
      "FDR"
    ),
    drop = FALSE
  ]
)
cat(
  "\n"
)

cat(
  "COMPACT REACTOME ANNOTATION\n"
)
print(
  compact_reactome[
    ,
    c(
      "MP_ID",
      "DiseaseStatus",
      "CompactRank",
      "Term",
      "OverlapCount",
      "FoldEnrichment",
      "FDR"
    ),
    drop = FALSE
  ]
)
cat(
  "\n"
)

cat(
  "COMPACT GO-BP ANNOTATION\n"
)
print(
  compact_gobp[
    ,
    c(
      "MP_ID",
      "DiseaseStatus",
      "CompactRank",
      "Term",
      "OverlapCount",
      "FoldEnrichment",
      "FDR"
    ),
    drop = FALSE
  ]
)
cat(
  "\n"
)

cat(
  "fGES SPATIAL ANCHORING\n"
)
cat(
  "Section column: ",
  section_col,
  "\n",
  sep = ""
)
cat(
  "Status column: ",
  ifelse(
    is.na(status_col),
    "<not detected>",
    status_col
  ),
  "\n\n",
  sep = ""
)

top_fges_report <- fges_summary[
  is.finite(
    fges_summary$MedianRho
  ),
  ,
  drop = FALSE
]

top_fges_report <- top_fges_report[
  order(
    top_fges_report$MP_ID,
    -abs(
      top_fges_report$MedianRho
    )
  ),
  ,
  drop = FALSE
]

top_fges_report <- do.call(
  rbind,
  lapply(
    split(
      top_fges_report,
      top_fges_report$MP_ID
    ),
    function(z) {
      head(
        z,
        8L
      )
    }
  )
)

print(
  top_fges_report
)
cat(
  "\n"
)

cat(
  "INTEGRATED DESCRIPTIVE SUMMARY\n"
)
print(
  functional_summary
)
cat(
  "\n"
)

cat(
  "INTERPRETATION RULE\n"
)
cat(
  "Hallmark is the primary compact functional coordinate system. Reactome and\n"
)
cat(
  "GO-BP refine pathway/process meaning. Dataset-native fGES is supportive and\n"
)
cat(
  "is summarized at section level; it is not an independent validation because\n"
)
cat(
  "both MP scores and fGES originate from the same spatial transcriptomes.\n"
)
cat(
  "No composite functional score is constructed.\n"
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
  "\n[DONE] MP baseline functional annotation."
)
message(
  "Report: ",
  report_file
)
message(
  "Summary: ",
  file.path(
    TABLE_DIR,
    "MP_functional_annotation_summary.tsv"
  )
)
