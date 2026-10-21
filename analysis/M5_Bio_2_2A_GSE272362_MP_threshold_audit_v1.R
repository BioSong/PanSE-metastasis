#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.2.2A v1 — GSE272362 MP threshold sensitivity audit
#
# PURPOSE
# -------
# Audit whether the MP clustering overlap threshold of 15 is too stringent for
# this PDAC PT/HM spatial dataset.
#
# IMPORTANT:
# - The robust NMF filtering result is FROZEN and is NOT recomputed.
# - The same 78 PT and 78 HM robust-selected programs are used at every setting.
# - Only the two MP clustering overlap thresholds are varied JOINTLY:
#       10, 11, 12, 13, 14, 15
# - MIN_GROUP_SIZE remains fixed at 4.
# - PT and HM remain completely separate.
# - No SE5/SE7 or biological annotation is used.
#
# Anchor settings:
# - T12 = Greenwald et al. public Spatial_Glioma implementation
# - T15 = current M5-Bio.2.2 main setting / stricter reference
#
# The aim is NOT to select the threshold that gives the largest number of MPs.
# The aim is to identify a stability range and determine whether T15 suppresses
# recurrent, patient-supported program structure.
#
# INPUTS
# ------
# Existing M5-Bio.2.2 results:
#   .../M5_Bio_2_2_GSE272362_recurrent_spatial_MP_v1/
#       rds/M5_Bio_2_2_core_results.rds
#       tables/PT_HM_selected_program_top50.tsv
#
# Existing M5-Bio.2.1 results (for NMF-loading tie-breaking):
#   .../M5_Bio_2_1_GSE272362_per_section_NMF/
#       tables/M5_Bio_2_1_v8_server_parallel_NMF_QC.tsv
#       nmf_runs/.../<section>_nmf.RData
#
# OUTPUT
# ------
# .../M5_Bio_2_2A_GSE272362_MP_threshold_audit_v1/
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(ggplot2)
})

set.seed(20260911)

# ==============================================================================
# 0. Paths and frozen parameters
# ==============================================================================

BASE <- "./SE_metastasis"

ROOT <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring"
)

BIO21_ROOT <- file.path(
  ROOT,
  "M5_Bio_2_1_GSE272362_per_section_NMF"
)

BIO22_ROOT <- file.path(
  ROOT,
  "M5_Bio_2_2_GSE272362_recurrent_spatial_MP_v1"
)

OUT_ROOT <- file.path(
  ROOT,
  "M5_Bio_2_2A_GSE272362_MP_threshold_audit_v1"
)

TABLE_DIR <- file.path(OUT_ROOT, "tables")
FIGURE_DIR <- file.path(OUT_ROOT, "figures")
RDS_DIR <- file.path(OUT_ROOT, "rds")
REPORT_DIR <- file.path(OUT_ROOT, "reports")

for (d in c(TABLE_DIR, FIGURE_DIR, RDS_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

CORE_FILE <- file.path(
  BIO22_ROOT,
  "rds",
  "M5_Bio_2_2_core_results.rds"
)

SELECTED_TOP50_FILE <- file.path(
  BIO22_ROOT,
  "tables",
  "PT_HM_selected_program_top50.tsv"
)

NMF_QC_FILE <- file.path(
  BIO21_ROOT,
  "tables",
  "M5_Bio_2_1_v8_server_parallel_NMF_QC.tsv"
)

TOP_N <- 50L
THRESHOLDS <- 10:15
MIN_GROUP_SIZE <- 4L
STATUSES <- c("PT", "HM")
REFERENCE_THRESHOLD <- 15L
GREENWALD_THRESHOLD <- 12L

# ==============================================================================
# 1. Input checks
# ==============================================================================

required_files <- c(
  CORE_FILE,
  SELECTED_TOP50_FILE,
  NMF_QC_FILE
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0L) {
  stop(
    "Missing required files:\n",
    paste(missing_files, collapse = "\n")
  )
}

core <- readRDS(CORE_FILE)
selected_top50 <- fread(SELECTED_TOP50_FILE)
nmf_qc <- fread(NMF_QC_FILE)

required_core <- c(
  "program_meta",
  "filter_audit"
)

missing_core <- setdiff(
  required_core,
  names(core)
)

if (length(missing_core) > 0L) {
  stop(
    "Core result is missing objects: ",
    paste(missing_core, collapse = ", ")
  )
}

program_meta <- as.data.table(
  copy(core$program_meta)
)

filter_audit <- as.data.table(
  copy(core$filter_audit)
)

required_top50_cols <- c(
  "DiseaseStatus",
  "Program",
  "GeneRank",
  "Gene"
)

missing_top50_cols <- setdiff(
  required_top50_cols,
  names(selected_top50)
)

if (length(missing_top50_cols) > 0L) {
  stop(
    "Selected top50 table is missing columns: ",
    paste(missing_top50_cols, collapse = ", ")
  )
}

# Freeze exactly the robust-selected programs from M5-Bio.2.2.
selected_programs_expected <- filter_audit[
  SelectedFinal == TRUE,
  Program
]

selected_programs_from_table <- unique(
  selected_top50$Program
)

if (!setequal(
  selected_programs_expected,
  selected_programs_from_table
)) {
  stop(
    "Selected program identities in filter_audit and top50 table do not match."
  )
}

selected_counts <- selected_top50[
  ,
  .(
    nGenes = uniqueN(Gene)
  ),
  by = .(
    DiseaseStatus,
    Program
  )
]

if (any(selected_counts$nGenes != TOP_N)) {
  stop(
    "At least one selected program does not have exactly 50 unique genes."
  )
}

# ==============================================================================
# 2. Helpers
# ==============================================================================

make_gene_sets <- function(dt) {
  split_dt <- split(
    dt[
      order(
        Program,
        GeneRank
      )
    ],
    by = "Program",
    keep.by = TRUE
  )

  out <- lapply(
    split_dt,
    function(z) {
      as.character(z$Gene)
    }
  )

  names(out) <- vapply(
    split_dt,
    function(z) {
      z$Program[1]
    },
    character(1)
  )

  out
}


overlap_matrix_from_sets <- function(gene_sets) {
  if (length(gene_sets) == 0L) {
    return(
      matrix(
        integer(),
        nrow = 0L,
        ncol = 0L
      )
    )
  }

  program_names <- names(gene_sets)

  genes <- sort(
    unique(
      unlist(
        gene_sets,
        use.names = FALSE
      )
    )
  )

  i <- match(
    unlist(
      gene_sets,
      use.names = FALSE
    ),
    genes
  )

  j <- rep(
    seq_along(gene_sets),
    times = lengths(gene_sets)
  )

  inc <- Matrix::sparseMatrix(
    i = i,
    j = j,
    x = 1,
    dims = c(
      length(genes),
      length(gene_sets)
    ),
    dimnames = list(
      genes,
      program_names
    )
  )

  ov <- as.matrix(
    crossprod(inc)
  )

  storage.mode(ov) <- "integer"
  ov
}


safe_max <- function(x) {
  if (length(x) == 0L || all(is.na(x))) {
    return(NA_real_)
  }

  max(
    x,
    na.rm = TRUE
  )
}


build_consensus <- function(
    member_programs,
    gene_sets,
    program_to_section,
    w_by_section,
    top_n = 50L
) {
  all_genes <- unlist(
    gene_sets[member_programs],
    use.names = FALSE
  )

  freq <- sort(
    table(all_genes),
    decreasing = TRUE
  )

  genes <- names(freq)

  max_loading <- vapply(
    genes,
    function(g) {
      vals <- vapply(
        member_programs,
        function(p) {
          sec <- program_to_section[[p]]
          w <- w_by_section[[sec]]

          if (!g %in% rownames(w) ||
              !p %in% colnames(w)) {
            return(NA_real_)
          }

          as.numeric(
            w[g, p]
          )
        },
        numeric(1)
      )

      safe_max(vals)
    },
    numeric(1)
  )

  max_loading[
    !is.finite(max_loading)
  ] <- -Inf

  dt <- data.table(
    Gene = genes,
    Frequency = as.integer(
      freq[genes]
    ),
    MaxNMFLoading = as.numeric(
      max_loading[genes]
    )
  )

  setorder(
    dt,
    -Frequency,
    -MaxNMFLoading,
    Gene
  )

  dt[
    seq_len(
      min(
        top_n,
        .N
      )
    )
  ]
}


cluster_recurrent_programs <- function(
    status,
    threshold,
    selected_programs,
    gene_sets,
    overlap_selected,
    program_meta,
    program_to_section,
    w_by_section,
    min_group_size = 4L
) {
  remaining <- selected_programs

  clusters <- list()
  consensus_list <- list()

  cluster_index <- 1L

  while (length(remaining) > 0L) {
    M <- overlap_selected[
      remaining,
      remaining,
      drop = FALSE
    ]

    neighbor_counts <- vapply(
      remaining,
      function(p) {
        sum(
          M[p, ] >= threshold
        ) - 1L
      },
      integer(1)
    )

    if (length(neighbor_counts) == 0L) {
      break
    }

    max_neighbors <- max(
      neighbor_counts,
      na.rm = TRUE
    )

    # Matches the public Greenwald implementation:
    # while (Sorted_intersection[1] > Min_group_size)
    if (!is.finite(max_neighbors) ||
        max_neighbors <= min_group_size) {
      break
    }

    founder_candidates <- names(
      neighbor_counts[
        neighbor_counts == max_neighbors
      ]
    )

    if (length(founder_candidates) > 1L) {
      support_sum <- vapply(
        founder_candidates,
        function(p) {
          sum(
            M[
              p,
              M[p, ] >= threshold
            ],
            na.rm = TRUE
          )
        },
        numeric(1)
      )

      founder_candidates <- founder_candidates[
        order(
          -support_sum,
          founder_candidates
        )
      ]
    }

    founder <- founder_candidates[1]

    current_cluster <- founder

    consensus_dt <- build_consensus(
      member_programs = current_cluster,
      gene_sets = gene_sets,
      program_to_section = program_to_section,
      w_by_section = w_by_section,
      top_n = TOP_N
    )

    current_consensus <- consensus_dt$Gene

    pool <- setdiff(
      remaining,
      founder
    )

    repeat {
      if (length(pool) == 0L) {
        break
      }

      add_scores <- vapply(
        pool,
        function(p) {
          length(
            intersect(
              current_consensus,
              gene_sets[[p]]
            )
          )
        },
        integer(1)
      )

      best_score <- max(
        add_scores,
        na.rm = TRUE
      )

      if (!is.finite(best_score) ||
          best_score < threshold) {
        break
      }

      best_candidates <- names(
        add_scores[
          add_scores == best_score
        ]
      )

      if (length(best_candidates) > 1L) {
        member_support <- vapply(
          best_candidates,
          function(p) {
            sum(
              overlap_selected[
                p,
                current_cluster
              ],
              na.rm = TRUE
            )
          },
          numeric(1)
        )

        best_candidates <- best_candidates[
          order(
            -member_support,
            best_candidates
          )
        ]
      }

      next_program <- best_candidates[1]

      current_cluster <- c(
        current_cluster,
        next_program
      )

      pool <- setdiff(
        pool,
        next_program
      )

      consensus_dt <- build_consensus(
        member_programs = current_cluster,
        gene_sets = gene_sets,
        program_to_section = program_to_section,
        w_by_section = w_by_section,
        top_n = TOP_N
      )

      current_consensus <- consensus_dt$Gene
    }

    mp_id <- sprintf(
      "%s_T%02d_MP%02d",
      status,
      threshold,
      cluster_index
    )

    clusters[[mp_id]] <- current_cluster
    consensus_list[[mp_id]] <- consensus_dt

    remaining <- setdiff(
      remaining,
      current_cluster
    )

    cluster_index <- cluster_index + 1L
  }

  membership_rows <- list()
  summary_rows <- list()
  consensus_rows <- list()

  if (length(clusters) > 0L) {
    for (mp_id in names(clusters)) {
      members <- clusters[[mp_id]]

      meta_sub <- program_meta[
        Program %in% members
      ]

      consensus_dt <- copy(
        consensus_list[[mp_id]]
      )

      member_consensus_overlap <- vapply(
        members,
        function(p) {
          length(
            intersect(
              gene_sets[[p]],
              consensus_dt$Gene
            )
          )
        },
        integer(1)
      )

      membership_rows[[mp_id]] <- data.table(
        Threshold = threshold,
        MP_ID = mp_id,
        Program = members,
        ImageName = meta_sub[
          match(
            members,
            Program
          ),
          ImageName
        ],
        PatientID = meta_sub[
          match(
            members,
            Program
          ),
          PatientID
        ],
        DiseaseStatus = status,
        MemberConsensusOverlap = as.integer(
          member_consensus_overlap
        )
      )

      summary_rows[[mp_id]] <- data.table(
        Threshold = threshold,
        MP_ID = mp_id,
        DiseaseStatus = status,
        FounderProgram = members[1],
        nPrograms = length(members),
        nSections = uniqueN(
          meta_sub$ImageName
        ),
        nPatients = uniqueN(
          meta_sub$PatientID
        ),
        SectionIndependent4plus =
          uniqueN(meta_sub$ImageName) >= 4L,
        PatientIndependent3plus =
          uniqueN(meta_sub$PatientID) >= 3L,
        MedianMemberConsensusOverlap =
          median(member_consensus_overlap),
        MinMemberConsensusOverlap =
          min(member_consensus_overlap),
        MaxMemberConsensusOverlap =
          max(member_consensus_overlap)
      )

      consensus_dt[
        ,
        `:=`(
          Threshold = threshold,
          MP_ID = mp_id,
          DiseaseStatus = status,
          GeneRank = seq_len(.N)
        )
      ]

      setcolorder(
        consensus_dt,
        c(
          "Threshold",
          "MP_ID",
          "DiseaseStatus",
          "GeneRank",
          "Gene",
          "Frequency",
          "MaxNMFLoading"
        )
      )

      consensus_rows[[mp_id]] <- consensus_dt
    }
  }

  membership <- if (length(membership_rows) > 0L) {
    rbindlist(
      membership_rows,
      fill = TRUE
    )
  } else {
    data.table()
  }

  summary <- if (length(summary_rows) > 0L) {
    rbindlist(
      summary_rows,
      fill = TRUE
    )
  } else {
    data.table()
  }

  consensus <- if (length(consensus_rows) > 0L) {
    rbindlist(
      consensus_rows,
      fill = TRUE
    )
  } else {
    data.table()
  }

  clustered_programs <- unique(
    membership$Program
  )

  unclustered <- setdiff(
    selected_programs,
    clustered_programs
  )

  list(
    threshold = threshold,
    clusters = clusters,
    membership = membership,
    summary = summary,
    consensus = consensus,
    unclustered = unclustered
  )
}


match_to_reference <- function(
    target_summary,
    target_consensus,
    ref_summary,
    ref_consensus
) {
  if (nrow(target_summary) == 0L) {
    return(data.table())
  }

  ref_sets <- split(
    ref_consensus$Gene,
    ref_consensus$MP_ID
  )

  target_sets <- split(
    target_consensus$Gene,
    target_consensus$MP_ID
  )

  rows <- lapply(
    names(target_sets),
    function(mp) {
      x <- target_sets[[mp]]

      overlaps <- vapply(
        ref_sets,
        function(y) {
          length(
            intersect(
              x,
              y
            )
          )
        },
        integer(1)
      )

      best_ref <- names(
        overlaps
      )[
        which.max(
          overlaps
        )
      ]

      best_overlap <- max(
        overlaps
      )

      best_jaccard <- best_overlap /
        (
          length(x) +
            length(
              ref_sets[[best_ref]]
            ) -
            best_overlap
        )

      meta <- target_summary[
        MP_ID == mp
      ][1]

      data.table(
        Threshold = meta$Threshold,
        DiseaseStatus = meta$DiseaseStatus,
        MP_ID = mp,
        nPrograms = meta$nPrograms,
        nSections = meta$nSections,
        nPatients = meta$nPatients,
        BestReferenceMP = best_ref,
        BestReferenceOverlap = best_overlap,
        BestReferenceJaccard = best_jaccard,
        HasReferenceMatch15 =
          best_overlap >= 15L
      )
    }
  )

  rbindlist(
    rows,
    fill = TRUE
  )
}


reference_recovery <- function(
    target_consensus,
    ref_summary,
    ref_consensus,
    threshold_value,
    status
) {
  target_sets <- split(
    target_consensus$Gene,
    target_consensus$MP_ID
  )

  ref_sets <- split(
    ref_consensus$Gene,
    ref_consensus$MP_ID
  )

  rows <- lapply(
    names(ref_sets),
    function(ref_mp) {
      x <- ref_sets[[ref_mp]]

      overlaps <- vapply(
        target_sets,
        function(y) {
          length(
            intersect(
              x,
              y
            )
          )
        },
        integer(1)
      )

      best_target <- names(
        overlaps
      )[
        which.max(
          overlaps
        )
      ]

      best_overlap <- max(
        overlaps
      )

      data.table(
        Threshold = threshold_value,
        DiseaseStatus = status,
        ReferenceMP = ref_mp,
        BestTargetMP = best_target,
        BestConsensusOverlap = best_overlap,
        RecoveredAt15 =
          best_overlap >= 15L,
        RecoveredAt20 =
          best_overlap >= 20L,
        RecoveredAt25 =
          best_overlap >= 25L
      )
    }
  )

  rbindlist(
    rows,
    fill = TRUE
  )
}

# ==============================================================================
# 3. Load selected program gene sets and NMF loading matrices
# ==============================================================================

gene_sets_all <- make_gene_sets(
  selected_top50
)

program_to_section <- setNames(
  program_meta$ImageName,
  program_meta$Program
)

w_by_section <- list()

for (ii in seq_len(nrow(nmf_qc))) {
  sec <- nmf_qc$ImageName[ii]
  status <- nmf_qc$DiseaseStatus[ii]

  f <- nmf_qc$FinalNMFOutput[ii]

  if (!file.exists(f)) {
    f <- file.path(
      BIO21_ROOT,
      "nmf_runs",
      status,
      sec,
      paste0(
        sec,
        "_nmf.RData"
      )
    )
  }

  if (!file.exists(f)) {
    stop(
      "Missing NMF RData for ",
      sec,
      ": ",
      f
    )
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
      "Object 'w' not found in ",
      f
    )
  }

  w_by_section[[sec]] <- env$w
}

# ==============================================================================
# 4. Run threshold grid
# ==============================================================================

all_results <- list()
summary_rows <- list()
membership_rows <- list()
consensus_rows <- list()

for (status in STATUSES) {
  selected_programs <- filter_audit[
    DiseaseStatus == status &
      SelectedFinal == TRUE,
    Program
  ]

  gene_sets_status <- gene_sets_all[
    selected_programs
  ]

  overlap_status <- overlap_matrix_from_sets(
    gene_sets_status
  )

  for (thr in THRESHOLDS) {
    message(
      "[AUDIT] ",
      status,
      " threshold=",
      thr
    )

    res <- cluster_recurrent_programs(
      status = status,
      threshold = thr,
      selected_programs = selected_programs,
      gene_sets = gene_sets_all,
      overlap_selected = overlap_status,
      program_meta = program_meta,
      program_to_section = program_to_section,
      w_by_section = w_by_section,
      min_group_size = MIN_GROUP_SIZE
    )

    key <- paste0(
      status,
      "_T",
      thr
    )

    all_results[[key]] <- res

    if (nrow(res$summary) > 0L) {
      summary_rows[[key]] <- res$summary
    }

    if (nrow(res$membership) > 0L) {
      membership_rows[[key]] <- res$membership
    }

    if (nrow(res$consensus) > 0L) {
      consensus_rows[[key]] <- res$consensus
    }
  }
}

mp_summary <- rbindlist(
  summary_rows,
  fill = TRUE
)

mp_membership <- rbindlist(
  membership_rows,
  fill = TRUE
)

mp_consensus <- rbindlist(
  consensus_rows,
  fill = TRUE
)

# ==============================================================================
# 5. Threshold-level summaries
# ==============================================================================

selected_n <- filter_audit[
  SelectedFinal == TRUE,
  .(
    nSelectedPrograms = .N
  ),
  by = DiseaseStatus
]

threshold_summary <- mp_summary[
  ,
  .(
    nMPs = .N,
    nClusteredPrograms = sum(nPrograms),
    MedianProgramsPerMP = median(nPrograms),
    MedianSectionsPerMP = median(nSections),
    MinSectionsPerMP = min(nSections),
    MedianPatientsPerMP = median(nPatients),
    MinPatientsPerMP = min(nPatients),
    nMPsSection4plus = sum(
      SectionIndependent4plus
    ),
    nMPsPatient3plus = sum(
      PatientIndependent3plus
    )
  ),
  by = .(
    DiseaseStatus,
    Threshold
  )
]

threshold_summary <- merge(
  threshold_summary,
  selected_n,
  by = "DiseaseStatus",
  all.x = TRUE
)

threshold_summary[
  ,
  FractionSelectedProgramsClustered :=
    nClusteredPrograms /
      nSelectedPrograms
]

setorder(
  threshold_summary,
  DiseaseStatus,
  Threshold
)

# ==============================================================================
# 6. Compare every threshold with T15 reference
# ==============================================================================

reference_match_rows <- list()
reference_recovery_rows <- list()

for (status in STATUSES) {
  ref_summary <- mp_summary[
    DiseaseStatus == status &
      Threshold == REFERENCE_THRESHOLD
  ]

  ref_consensus <- mp_consensus[
    DiseaseStatus == status &
      Threshold == REFERENCE_THRESHOLD
  ]

  for (thr in THRESHOLDS) {
    target_summary <- mp_summary[
      DiseaseStatus == status &
        Threshold == thr
    ]

    target_consensus <- mp_consensus[
      DiseaseStatus == status &
        Threshold == thr
    ]

    key <- paste(
      status,
      thr,
      sep = "_"
    )

    reference_match_rows[[key]] <- match_to_reference(
      target_summary = target_summary,
      target_consensus = target_consensus,
      ref_summary = ref_summary,
      ref_consensus = ref_consensus
    )

    reference_recovery_rows[[key]] <- reference_recovery(
      target_consensus = target_consensus,
      ref_summary = ref_summary,
      ref_consensus = ref_consensus,
      threshold_value = thr,
      status = status
    )
  }
}

reference_match <- rbindlist(
  reference_match_rows,
  fill = TRUE
)

reference_recovery_table <- rbindlist(
  reference_recovery_rows,
  fill = TRUE
)

reference_recovery_summary <- reference_recovery_table[
  ,
  .(
    nReferenceMPs = .N,
    nRecoveredAt15 = sum(RecoveredAt15),
    FractionRecoveredAt15 = mean(RecoveredAt15),
    nRecoveredAt20 = sum(RecoveredAt20),
    FractionRecoveredAt20 = mean(RecoveredAt20),
    nRecoveredAt25 = sum(RecoveredAt25),
    FractionRecoveredAt25 = mean(RecoveredAt25)
  ),
  by = .(
    DiseaseStatus,
    Threshold
  )
]

# Additional lower-threshold MPs that are not simply T15 counterparts.
additional_mp_audit <- reference_match[
  Threshold < REFERENCE_THRESHOLD &
    HasReferenceMatch15 == FALSE
]

# ==============================================================================
# 7. Focused T12 vs T15 comparison
# ==============================================================================

t12_t15_summary <- threshold_summary[
  Threshold %in% c(
    GREENWALD_THRESHOLD,
    REFERENCE_THRESHOLD
  )
]

t12_t15_mp <- reference_match[
  Threshold == GREENWALD_THRESHOLD
]

t12_additional_independent <- t12_t15_mp[
  HasReferenceMatch15 == FALSE &
    nSections >= 4L &
    nPatients >= 3L
]

# ==============================================================================
# 8. Save tables
# ==============================================================================

fwrite(
  threshold_summary,
  file.path(
    TABLE_DIR,
    "threshold_summary_10_to_15.tsv"
  ),
  sep = "\t"
)

fwrite(
  mp_summary,
  file.path(
    TABLE_DIR,
    "all_threshold_MP_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  mp_membership,
  file.path(
    TABLE_DIR,
    "all_threshold_MP_membership.tsv"
  ),
  sep = "\t"
)

fwrite(
  mp_consensus,
  file.path(
    TABLE_DIR,
    "all_threshold_MP_top50_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  reference_match,
  file.path(
    TABLE_DIR,
    "MP_best_match_to_T15.tsv"
  ),
  sep = "\t"
)

fwrite(
  reference_recovery_table,
  file.path(
    TABLE_DIR,
    "T15_reference_MP_recovery_by_threshold.tsv"
  ),
  sep = "\t"
)

fwrite(
  reference_recovery_summary,
  file.path(
    TABLE_DIR,
    "T15_reference_recovery_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  additional_mp_audit,
  file.path(
    TABLE_DIR,
    "lower_threshold_MPs_without_T15_match.tsv"
  ),
  sep = "\t"
)

fwrite(
  t12_t15_summary,
  file.path(
    TABLE_DIR,
    "T12_vs_T15_threshold_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  t12_t15_mp,
  file.path(
    TABLE_DIR,
    "T12_MPs_best_match_to_T15.tsv"
  ),
  sep = "\t"
)

fwrite(
  t12_additional_independent,
  file.path(
    TABLE_DIR,
    "T12_additional_independent_MPs.tsv"
  ),
  sep = "\t"
)

saveRDS(
  all_results,
  file.path(
    RDS_DIR,
    "all_threshold_clustering_results.rds"
  )
)

# ==============================================================================
# 9. Figures
# ==============================================================================

p1 <- ggplot(
  threshold_summary,
  aes(
    x = Threshold,
    y = nMPs,
    shape = DiseaseStatus,
    group = DiseaseStatus
  )
) +
  geom_line() +
  geom_point(
    size = 2.5
  ) +
  scale_x_continuous(
    breaks = THRESHOLDS
  ) +
  labs(
    x = "Program-overlap threshold",
    y = "Number of recurrent MPs",
    shape = "Status",
    title = "MP number across clustering thresholds"
  ) +
  theme_bw(
    base_size = 11
  )

ggsave(
  file.path(
    FIGURE_DIR,
    "threshold_vs_MP_number.pdf"
  ),
  p1,
  width = 6.5,
  height = 4.5
)

p2 <- ggplot(
  threshold_summary,
  aes(
    x = Threshold,
    y = FractionSelectedProgramsClustered,
    shape = DiseaseStatus,
    group = DiseaseStatus
  )
) +
  geom_line() +
  geom_point(
    size = 2.5
  ) +
  scale_x_continuous(
    breaks = THRESHOLDS
  ) +
  scale_y_continuous(
    limits = c(
      0,
      1
    )
  ) +
  labs(
    x = "Program-overlap threshold",
    y = "Fraction of robust-selected programs assigned to MPs",
    shape = "Status",
    title = "Program retention across clustering thresholds"
  ) +
  theme_bw(
    base_size = 11
  )

ggsave(
  file.path(
    FIGURE_DIR,
    "threshold_vs_clustered_fraction.pdf"
  ),
  p2,
  width = 6.5,
  height = 4.5
)

p3 <- ggplot(
  threshold_summary,
  aes(
    x = Threshold,
    y = MedianPatientsPerMP,
    shape = DiseaseStatus,
    group = DiseaseStatus
  )
) +
  geom_line() +
  geom_point(
    size = 2.5
  ) +
  scale_x_continuous(
    breaks = THRESHOLDS
  ) +
  labs(
    x = "Program-overlap threshold",
    y = "Median patients per MP",
    shape = "Status",
    title = "Patient recurrence across clustering thresholds"
  ) +
  theme_bw(
    base_size = 11
  )

ggsave(
  file.path(
    FIGURE_DIR,
    "threshold_vs_patient_recurrence.pdf"
  ),
  p3,
  width = 6.5,
  height = 4.5
)

p4 <- ggplot(
  reference_recovery_summary,
  aes(
    x = Threshold,
    y = FractionRecoveredAt15,
    shape = DiseaseStatus,
    group = DiseaseStatus
  )
) +
  geom_line() +
  geom_point(
    size = 2.5
  ) +
  scale_x_continuous(
    breaks = THRESHOLDS
  ) +
  scale_y_continuous(
    limits = c(
      0,
      1
    )
  ) +
  labs(
    x = "Program-overlap threshold",
    y = "Fraction of T15 MPs recovered (consensus overlap >=15)",
    shape = "Status",
    title = "Recovery of strict T15 MP structure"
  ) +
  theme_bw(
    base_size = 11
  )

ggsave(
  file.path(
    FIGURE_DIR,
    "T15_MP_recovery_across_thresholds.pdf"
  ),
  p4,
  width = 6.5,
  height = 4.5
)

# ==============================================================================
# 10. Text report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_2_2A_MP_threshold_audit_report.txt"
)

sink(
  report_file
)

cat(
  "M5-Bio.2.2A v1 — MP THRESHOLD SENSITIVITY AUDIT\n"
)
cat(
  "=================================================\n\n"
)

cat(
  "AUDIT PRINCIPLE\n"
)
cat(
  "The robust NMF filtering result is frozen. Only the MP clustering\n"
)
cat(
  "overlap threshold is varied jointly from 10 to 15, with MIN_GROUP_SIZE=4.\n"
)
cat(
  "The objective is to assess stability, not maximize MP number.\n\n"
)

cat(
  "ANCHORS\n"
)
cat(
  "T12: Greenwald public Spatial_Glioma implementation.\n"
)
cat(
  "T15: current stricter M5-Bio.2.2 reference.\n\n"
)

cat(
  "FROZEN SELECTED PROGRAM COUNTS\n"
)
print(
  selected_n
)
cat(
  "\n"
)

cat(
  "THRESHOLD SUMMARY\n"
)
print(
  threshold_summary
)
cat(
  "\n"
)

cat(
  "T15 REFERENCE RECOVERY\n"
)
print(
  reference_recovery_summary
)
cat(
  "\n"
)

cat(
  "FOCUSED T12 VS T15\n"
)
print(
  t12_t15_summary
)
cat(
  "\n"
)

cat(
  "T12 MPs MATCHED TO T15\n"
)
print(
  t12_t15_mp
)
cat(
  "\n"
)

cat(
  "T12 ADDITIONAL PATIENT-SUPPORTED MPs WITHOUT A T15 MATCH\n"
)
if (nrow(t12_additional_independent) > 0L) {
  print(
    t12_additional_independent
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
  "DECISION FRAMEWORK\n"
)
cat(
  "1. Do not choose the setting that simply maximizes nMPs.\n"
)
cat(
  "2. Prefer a stability plateau where major MPs persist across adjacent thresholds.\n"
)
cat(
  "3. Check whether lower thresholds reveal additional MPs supported by >=4 sections\n"
)
cat(
  "   and >=3 patients that are not merely T15 counterparts.\n"
)
cat(
  "4. Check whether lower thresholds instead merge distinct T15 structures into broad MPs.\n"
)
cat(
  "5. T12 has special methodological relevance because it is the threshold in the\n"
)
cat(
  "   public Greenwald Spatial_Glioma MP implementation.\n"
)
cat(
  "6. Freeze the threshold before any scRNA annotation, SE5/SE7 analysis, or biological\n"
)
cat(
  "   interpretation is inspected.\n\n"
)

cat(
  "INTERPRETATION BOUNDARY\n"
)
cat(
  "No SE5/SE7 information and no biological annotation were used in this audit.\n"
)

sink()

message(
  "\n[DONE] MP threshold audit."
)
message(
  "Report: ",
  report_file
)
message(
  "Main table: ",
  file.path(
    TABLE_DIR,
    "threshold_summary_10_to_15.tsv"
  )
)
