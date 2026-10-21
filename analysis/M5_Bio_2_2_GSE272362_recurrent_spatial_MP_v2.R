#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.2.2 v2 — GSE272362 recurrent spatial MP discovery (local project paths)
#
# PURPOSE
# -------
# Build recurrent spatial metaprograms (MPs) separately for PT and HM from the
# completed per-section NMF results.
#
# Formal logic:
#   1) top-50 genes per NMF program
#   2) robust NMF filtering:
#        intra_min = 35
#        intra_max = 10
#        inter_min = 10
#   3) PT and HM are processed separately
#   4) iterative recurrent-program clustering:
#        MIN_INTERSECT_INITIAL = 15
#        MIN_INTERSECT_CLUSTER = 15
#        MIN_GROUP_SIZE = 4
#   5) consensus MP top-50 genes are UPDATED after each added program
#      using recurrence frequency across member programs; ties are broken by
#      maximal NMF loading across member programs.
#   6) section-level and patient-level recurrence are reported separately.
#
# IMPORTANT BOUNDARIES
# --------------------
# - SE5 / SE7 are NOT used anywhere in this script.
# - No biological annotation is performed here.
# - PT and HM MPs are discovered independently.
# - Patient-level recurrence is audited but is NOT used to delete MPs at this
#   stage; this avoids introducing an arbitrary extra cutoff before inspection.
#
# INPUT
# -----
# Previous M5-Bio.2.1 result directory:
#   ./SE_metastasis/results/01_panCancer_LM/
#   M5_liver_associated_common_SE/M5_3_biological_anchoring/
#   M5_Bio_2_1_GSE272362_per_section_NMF
#
# Required:
#   tables/M5_Bio_2_1_v8_server_parallel_NMF_QC.tsv
#   nmf_runs/PT/<section>/<section>_nmf.RData
#   nmf_runs/HM/<section>/<section>_nmf.RData
#
# Optional cross-check:
#   tables/<section>_NMF_program_top50.tsv
#
# OUTPUT
# ------
# ./SE_metastasis/results/01_panCancer_LM/
# M5_liver_associated_common_SE/M5_3_biological_anchoring/
# M5_Bio_2_2_GSE272362_recurrent_spatial_MP_v1
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

set.seed(20260911)

# ==============================================================================
# 0. Configuration
# ==============================================================================

BASE <- "./SE_metastasis"

INPUT_ROOT <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring",
  "M5_Bio_2_1_GSE272362_per_section_NMF"
)

OUTPUT_ROOT <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring",
  "M5_Bio_2_2_GSE272362_recurrent_spatial_MP_v1"
)

TABLE_DIR <- file.path(OUTPUT_ROOT, "tables")
RDS_DIR <- file.path(OUTPUT_ROOT, "rds")
FIGURE_DIR <- file.path(OUTPUT_ROOT, "figures")
REPORT_DIR <- file.path(OUTPUT_ROOT, "reports")

for (d in c(TABLE_DIR, RDS_DIR, FIGURE_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

QC_FILE <- file.path(
  INPUT_ROOT,
  "tables",
  "M5_Bio_2_1_v8_server_parallel_NMF_QC.tsv"
)

NMF_RUN_DIR <- file.path(INPUT_ROOT, "nmf_runs")
TOP50_TABLE_DIR <- file.path(INPUT_ROOT, "tables")

TOP_N <- 50L

# Robust filtering.
INTRA_MIN <- 35L
INTRA_MAX <- 10L
INTER_MIN <- 10L

# Recurrent MP clustering.
MIN_INTERSECT_INITIAL <- 15L
MIN_INTERSECT_CLUSTER <- 15L
MIN_GROUP_SIZE <- 4L

STATUSES <- c("PT", "HM")

# ==============================================================================
# 1. Basic checks
# ==============================================================================

if (!file.exists(QC_FILE)) {
  stop("Missing QC file: ", QC_FILE)
}

if (!dir.exists(NMF_RUN_DIR)) {
  stop("Missing NMF run directory: ", NMF_RUN_DIR)
}

qc <- fread(QC_FILE)

required_qc_cols <- c(
  "ImageName",
  "PatientID",
  "DiseaseStatus",
  "CompletedAllRanks",
  "nPrograms",
  "FinalNMFOutput"
)

missing_qc_cols <- setdiff(required_qc_cols, names(qc))

if (length(missing_qc_cols) > 0) {
  stop(
    "QC file is missing columns: ",
    paste(missing_qc_cols, collapse = ", ")
  )
}

qc <- qc[DiseaseStatus %in% STATUSES]

if (nrow(qc) != 22L) {
  warning(
    "Expected 22 PT/HM sections; observed ",
    nrow(qc),
    "."
  )
}

if (any(qc$CompletedAllRanks != TRUE)) {
  stop("At least one PT/HM section is not fully completed.")
}

if (any(qc$nPrograms != 65L)) {
  stop("At least one section does not contain 65 NMF programs.")
}

if (sum(qc$DiseaseStatus == "PT") != 10L ||
    sum(qc$DiseaseStatus == "HM") != 12L) {
  warning(
    "Expected 10 PT and 12 HM sections; observed PT=",
    sum(qc$DiseaseStatus == "PT"),
    ", HM=",
    sum(qc$DiseaseStatus == "HM"),
    "."
  )
}

# ==============================================================================
# 2. Helpers
# ==============================================================================

parse_program_id <- function(program_ids) {
  m <- regexec(
    "\\.([0-9]+)\\.([0-9]+)$",
    program_ids
  )

  z <- regmatches(program_ids, m)

  rank <- vapply(
    z,
    function(x) {
      if (length(x) >= 3L) {
        as.integer(x[2])
      } else {
        NA_integer_
      }
    },
    integer(1)
  )

  factor_id <- vapply(
    z,
    function(x) {
      if (length(x) >= 3L) {
        as.integer(x[3])
      } else {
        NA_integer_
      }
    },
    integer(1)
  )

  data.table(
    Program = program_ids,
    Rank = rank,
    Factor = factor_id
  )
}


top_genes_from_w <- function(w, top_n = 50L) {
  if (is.null(colnames(w)) || is.null(rownames(w))) {
    stop("W matrix must have both row names and column names.")
  }

  out <- vapply(
    seq_len(ncol(w)),
    function(j) {
      v <- w[, j]
      ord <- order(v, decreasing = TRUE)
      genes_ordered <- rownames(w)[ord]
      genes_ordered[
        seq_len(
          min(
            top_n,
            length(genes_ordered)
          )
        )
      ]
    },
    character(top_n)
  )

  colnames(out) <- colnames(w)
  out
}


matrix_to_gene_sets <- function(top_mat) {
  out <- lapply(
    seq_len(ncol(top_mat)),
    function(j) {
      unique(as.character(top_mat[, j]))
    }
  )

  names(out) <- colnames(top_mat)
  out
}


overlap_matrix_from_sets <- function(gene_sets) {
  if (length(gene_sets) == 0L) {
    return(
      matrix(
        numeric(),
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
  max(x, na.rm = TRUE)
}


# Build an updated top-50 consensus signature from all programs currently in a
# cluster. Primary ranking = recurrence frequency. Tie-break = maximal NMF
# loading across cluster-member programs, then gene symbol for determinism.
build_consensus <- function(
    member_programs,
    gene_sets,
    program_to_section,
    w_by_section,
    top_n = 50L
) {
  if (length(member_programs) == 0L) {
    stop("Cannot build consensus from zero programs.")
  }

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

          as.numeric(w[g, p])
        },
        numeric(1)
      )

      safe_max(vals)
    },
    numeric(1)
  )

  max_loading[!is.finite(max_loading)] <- -Inf

  consensus_dt <- data.table(
    Gene = genes,
    Frequency = as.integer(freq[genes]),
    MaxNMFLoading = as.numeric(max_loading[genes])
  )

  setorder(
    consensus_dt,
    -Frequency,
    -MaxNMFLoading,
    Gene
  )

  consensus_dt[
    seq_len(
      min(
        top_n,
        .N
      )
    )
  ]
}


# Exact robust-filter logic adapted to explicit section metadata.
# This avoids substring matching problems such as HM2 vs HM2_2.
robust_filter_one_status <- function(
    status,
    program_meta,
    gene_sets,
    overlap_all,
    intra_min = 35L,
    intra_max = 10L,
    inter_min = 10L
) {
  pm <- copy(
    program_meta[
      DiseaseStatus == status
    ]
  )

  status_programs <- pm$Program

  if (length(status_programs) == 0L) {
    stop("No programs found for status: ", status)
  }

  ov <- overlap_all[
    status_programs,
    status_programs,
    drop = FALSE
  ]

  pm[
    ,
    `:=`(
      BestIntraOverlap = NA_real_,
      IntraPass = FALSE,
      BestInterSectionOverlap = NA_real_,
      InterPass = FALSE,
      BestOtherPatientOverlap = NA_real_,
      IndependentPatientSupport10 = FALSE,
      SelectedFinal = FALSE
    )
  ]

  # Step 1: within-section recurrence.
  for (sec in unique(pm$ImageName)) {
    p_sec <- pm[
      ImageName == sec,
      Program
    ]

    for (p in p_sec) {
      others <- setdiff(p_sec, p)

      best <- if (length(others) > 0L) {
        max(
          ov[p, others],
          na.rm = TRUE
        )
      } else {
        NA_real_
      }

      pm[
        Program == p,
        `:=`(
          BestIntraOverlap = best,
          IntraPass = is.finite(best) &&
            best >= intra_min
        )
      ]
    }
  }

  intra_programs <- pm[
    IntraPass == TRUE,
    Program
  ]

  if (length(intra_programs) == 0L) {
    return(
      list(
        audit = pm,
        selected = character(),
        intra_programs = character()
      )
    )
  }

  ov_intra <- ov[
    intra_programs,
    intra_programs,
    drop = FALSE
  ]

  # Step 2: cross-section support and patient-aware audit.
  for (p in intra_programs) {
    sec <- pm[
      Program == p,
      ImageName
    ]

    pat <- pm[
      Program == p,
      PatientID
    ]

    other_sections <- pm[
      IntraPass == TRUE &
        ImageName != sec,
      Program
    ]

    other_patients <- pm[
      IntraPass == TRUE &
        PatientID != pat,
      Program
    ]

    best_inter <- if (length(other_sections) > 0L) {
      max(
        ov_intra[p, other_sections],
        na.rm = TRUE
      )
    } else {
      NA_real_
    }

    best_patient <- if (length(other_patients) > 0L) {
      max(
        ov_intra[p, other_patients],
        na.rm = TRUE
      )
    } else {
      NA_real_
    }

    pm[
      Program == p,
      `:=`(
        BestInterSectionOverlap = best_inter,
        InterPass = is.finite(best_inter) &&
          best_inter >= inter_min,
        BestOtherPatientOverlap = best_patient,
        IndependentPatientSupport10 =
          is.finite(best_patient) &&
          best_patient >= inter_min
      )
    ]
  }

  # Step 3: within each section, retain nonredundant programs in descending
  # order of cross-section support. This mirrors robust_nmf_programs():
  # first keep the strongest cross-section-supported program, then keep a new
  # program only if its overlap with all already-kept programs is <= intra_max.
  final_selected <- character()

  for (sec in unique(pm$ImageName)) {
    candidates_dt <- pm[
      ImageName == sec &
        IntraPass == TRUE &
        InterPass == TRUE,
      .(
        Program,
        BestInterSectionOverlap
      )
    ]

    if (nrow(candidates_dt) == 0L) {
      next
    }

    setorder(
      candidates_dt,
      -BestInterSectionOverlap,
      Program
    )

    selected_sec <- candidates_dt$Program[1]

    if (nrow(candidates_dt) > 1L) {
      for (idx in 2:nrow(candidates_dt)) {
        p <- candidates_dt$Program[idx]

        redundancy <- max(
          ov[p, selected_sec],
          na.rm = TRUE
        )

        if (is.finite(redundancy) &&
            redundancy <= intra_max) {
          selected_sec <- c(
            selected_sec,
            p
          )
        }
      }
    }

    final_selected <- c(
      final_selected,
      selected_sec
    )
  }

  pm[
    Program %in% final_selected,
    SelectedFinal := TRUE
  ]

  list(
    audit = pm,
    selected = final_selected,
    intra_programs = intra_programs
  )
}


cluster_recurrent_programs <- function(
    status,
    selected_programs,
    gene_sets,
    overlap_selected,
    program_meta,
    program_to_section,
    w_by_section,
    min_initial = 15L,
    min_cluster = 15L,
    min_group_size = 4L
) {
  if (length(selected_programs) == 0L) {
    return(
      list(
        clusters = list(),
        mp_consensus = list(),
        membership = data.table(),
        summary = data.table(),
        unclustered = character()
      )
    )
  }

  remaining <- selected_programs

  clusters <- list()
  mp_consensus <- list()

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
          M[p, ] >= min_initial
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

    # Author-code-compatible stopping rule:
    # stop when the strongest founder has <= MIN_GROUP_SIZE neighbors.
    if (!is.finite(max_neighbors) ||
        max_neighbors <= min_group_size) {
      break
    }

    seed_candidates <- names(
      neighbor_counts[
        neighbor_counts == max_neighbors
      ]
    )

    if (length(seed_candidates) > 1L) {
      support_sum <- vapply(
        seed_candidates,
        function(p) {
          sum(
            M[p, M[p, ] >= min_initial],
            na.rm = TRUE
          )
        },
        numeric(1)
      )

      seed_order <- order(
        -support_sum,
        seed_candidates
      )

      seed <- seed_candidates[
        seed_order[1]
      ]
    } else {
      seed <- seed_candidates[1]
    }

    current_cluster <- seed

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
      seed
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
          best_score < min_cluster) {
        break
      }

      best_candidates <- names(
        add_scores[
          add_scores == best_score
        ]
      )

      # Deterministic tie-breaking:
      # prefer the program with larger total overlap to current members.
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

        ord <- order(
          -member_support,
          best_candidates
        )

        next_program <- best_candidates[
          ord[1]
        ]
      } else {
        next_program <- best_candidates[1]
      }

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
      "%s_MP%02d",
      status,
      cluster_index
    )

    clusters[[mp_id]] <- current_cluster
    mp_consensus[[mp_id]] <- consensus_dt

    remaining <- setdiff(
      remaining,
      current_cluster
    )

    cluster_index <- cluster_index + 1L
  }

  membership_rows <- list()
  summary_rows <- list()

  if (length(clusters) > 0L) {
    for (mp_id in names(clusters)) {
      members <- clusters[[mp_id]]
      consensus_genes <- mp_consensus[[mp_id]]$Gene

      meta_sub <- program_meta[
        Program %in% members
      ]

      member_overlap <- vapply(
        members,
        function(p) {
          length(
            intersect(
              gene_sets[[p]],
              consensus_genes
            )
          )
        },
        integer(1)
      )

      mem <- merge(
        data.table(
          Program = members,
          MP_ID = mp_id,
          MemberConsensusOverlap = as.integer(
            member_overlap[members]
          )
        ),
        meta_sub[
          ,
          .(
            Program,
            ImageName,
            PatientID,
            DiseaseStatus,
            Rank,
            Factor
          )
        ],
        by = "Program",
        all.x = TRUE,
        sort = FALSE
      )

      setcolorder(
        mem,
        c(
          "MP_ID",
          "Program",
          "ImageName",
          "PatientID",
          "DiseaseStatus",
          "Rank",
          "Factor",
          "MemberConsensusOverlap"
        )
      )

      membership_rows[[mp_id]] <- mem

      n_programs <- length(members)
      n_sections <- uniqueN(meta_sub$ImageName)
      n_patients <- uniqueN(meta_sub$PatientID)

      summary_rows[[mp_id]] <- data.table(
        MP_ID = mp_id,
        DiseaseStatus = status,
        FounderProgram = members[1],
        nPrograms = n_programs,
        nSections = n_sections,
        nPatients = n_patients,
        SectionIndependent4plus = n_sections >= 4L,
        PatientIndependent3plus = n_patients >= 3L,
        MedianMemberConsensusOverlap = median(
          member_overlap
        ),
        MinMemberConsensusOverlap = min(
          member_overlap
        ),
        MaxMemberConsensusOverlap = max(
          member_overlap
        )
      )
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

  clustered_programs <- unique(
    unlist(
      clusters,
      use.names = FALSE
    )
  )

  unclustered <- setdiff(
    selected_programs,
    clustered_programs
  )

  list(
    clusters = clusters,
    mp_consensus = mp_consensus,
    membership = membership,
    summary = summary,
    unclustered = unclustered
  )
}


save_consensus_table <- function(
    mp_consensus,
    status
) {
  rows <- list()

  if (length(mp_consensus) == 0L) {
    return(data.table())
  }

  for (mp_id in names(mp_consensus)) {
    dt <- copy(
      mp_consensus[[mp_id]]
    )

    dt[
      ,
      `:=`(
        MP_ID = mp_id,
        DiseaseStatus = status,
        GeneRank = seq_len(.N)
      )
    ]

    setcolorder(
      dt,
      c(
        "MP_ID",
        "DiseaseStatus",
        "GeneRank",
        "Gene",
        "Frequency",
        "MaxNMFLoading"
      )
    )

    rows[[mp_id]] <- dt
  }

  rbindlist(
    rows,
    fill = TRUE
  )
}


plot_overlap_heatmap <- function(
    overlap_mat,
    membership,
    unclustered,
    status,
    out_file
) {
  if (nrow(overlap_mat) == 0L) {
    return(invisible(NULL))
  }

  clustered_order <- character()

  if (nrow(membership) > 0L) {
    for (mp_id in unique(membership$MP_ID)) {
      clustered_order <- c(
        clustered_order,
        membership[
          MP_ID == mp_id,
          Program
        ]
      )
    }
  }

  ord <- c(
    clustered_order,
    sort(unclustered)
  )

  ord <- unique(
    ord[
      ord %in% rownames(overlap_mat)
    ]
  )

  if (length(ord) == 0L) {
    ord <- rownames(overlap_mat)
  }

  mat <- overlap_mat[
    ord,
    ord,
    drop = FALSE
  ]

  pdf(
    out_file,
    width = 7,
    height = 7
  )

  op <- par(
    mar = c(3, 3, 3, 2)
  )

  image(
    x = seq_len(ncol(mat)),
    y = seq_len(nrow(mat)),
    z = t(mat[nrow(mat):1, , drop = FALSE]),
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = paste0(
      status,
      " robust-program overlap"
    )
  )

  box()

  par(op)
  dev.off()

  invisible(NULL)
}

# ==============================================================================
# 3. Load the 22 completed NMF results
# ==============================================================================

w_by_section <- list()
h_by_section <- list()
top50_by_section <- list()
program_meta_rows <- list()
top50_crosscheck_rows <- list()

for (ii in seq_len(nrow(qc))) {
  sec <- qc$ImageName[ii]
  pat <- qc$PatientID[ii]
  status <- qc$DiseaseStatus[ii]

  f <- qc$FinalNMFOutput[ii]

  if (!file.exists(f)) {
    # Fallback to the expected stable directory if paths were moved.
    f <- file.path(
      NMF_RUN_DIR,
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
      "Missing final NMF file for ",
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

  if (!all(c("w", "h") %in% ls(env))) {
    stop(
      "File does not contain both w and h: ",
      f
    )
  }

  w <- env$w
  h <- env$h

  if (ncol(w) != 65L ||
      nrow(h) != 65L) {
    stop(
      sec,
      ": expected 65 programs in w/h."
    )
  }

  if (!identical(
    colnames(w),
    rownames(h)
  )) {
    stop(
      sec,
      ": W/H program names do not match."
    )
  }

  top50 <- top_genes_from_w(
    w,
    TOP_N
  )

  w_by_section[[sec]] <- w
  h_by_section[[sec]] <- h
  top50_by_section[[sec]] <- top50

  parsed <- parse_program_id(
    colnames(w)
  )

  if (anyNA(parsed$Rank) ||
      anyNA(parsed$Factor)) {
    stop(
      sec,
      ": failed to parse program rank/factor."
    )
  }

  parsed[
    ,
    `:=`(
      ImageName = sec,
      PatientID = pat,
      DiseaseStatus = status
    )
  ]

  setcolorder(
    parsed,
    c(
      "Program",
      "ImageName",
      "PatientID",
      "DiseaseStatus",
      "Rank",
      "Factor"
    )
  )

  program_meta_rows[[sec]] <- parsed

  # Optional cross-check against the previously exported top50 TSV.
  tsv <- file.path(
    TOP50_TABLE_DIR,
    paste0(
      sec,
      "_NMF_program_top50.tsv"
    )
  )

  if (file.exists(tsv)) {
    z <- fread(tsv)

    required_top_cols <- c(
      "Program",
      "RankWithinProgram",
      "Gene"
    )

    if (all(required_top_cols %in% names(z))) {
      z <- z[
        order(
          Program,
          RankWithinProgram
        )
      ]

      from_w <- rbindlist(
        lapply(
          seq_len(ncol(top50)),
          function(j) {
            data.table(
              Program = colnames(top50)[j],
              RankWithinProgram = seq_len(
                nrow(top50)
              ),
              Gene = top50[, j]
            )
          }
        )
      )

      from_w <- from_w[
        order(
          Program,
          RankWithinProgram
        )
      ]

      same <- identical(
        z[
          ,
          .(
            Program,
            RankWithinProgram,
            Gene
          )
        ],
        from_w[
          ,
          .(
            Program,
            RankWithinProgram,
            Gene
          )
        ]
      )

      top50_crosscheck_rows[[sec]] <- data.table(
        ImageName = sec,
        Top50TSVPresent = TRUE,
        Top50MatchesW = same
      )
    } else {
      top50_crosscheck_rows[[sec]] <- data.table(
        ImageName = sec,
        Top50TSVPresent = TRUE,
        Top50MatchesW = NA
      )
    }
  } else {
    top50_crosscheck_rows[[sec]] <- data.table(
      ImageName = sec,
      Top50TSVPresent = FALSE,
      Top50MatchesW = NA
    )
  }

  rm(
    env,
    w,
    h,
    top50,
    parsed
  )
  gc()
}

program_meta <- rbindlist(
  program_meta_rows,
  fill = TRUE
)

if (anyDuplicated(program_meta$Program)) {
  stop("Program IDs are not globally unique.")
}

top50_crosscheck <- rbindlist(
  top50_crosscheck_rows,
  fill = TRUE
)

fwrite(
  top50_crosscheck,
  file.path(
    TABLE_DIR,
    "top50_W_vs_export_crosscheck.tsv"
  ),
  sep = "\t"
)

if (any(
  top50_crosscheck$Top50TSVPresent == TRUE &
    top50_crosscheck$Top50MatchesW == FALSE,
  na.rm = TRUE
)) {
  stop(
    "At least one exported top50 TSV does not match W-derived top50 genes."
  )
}

# Global program-to-section mapping.
program_to_section <- setNames(
  program_meta$ImageName,
  program_meta$Program
)

# Gene-set list for all 1430 candidate programs.
gene_sets_all <- list()

for (sec in names(top50_by_section)) {
  x <- matrix_to_gene_sets(
    top50_by_section[[sec]]
  )

  gene_sets_all <- c(
    gene_sets_all,
    x
  )
}

if (length(gene_sets_all) != nrow(program_meta)) {
  stop(
    "Gene-set count does not match program metadata count."
  )
}

# ==============================================================================
# 4. Robust filtering, separately for PT and HM
# ==============================================================================

filter_results <- list()
filter_audit_all <- list()
filter_summary_rows <- list()

for (status in STATUSES) {
  message(
    "\n[ROBUST FILTER] ",
    status
  )

  p_status <- program_meta[
    DiseaseStatus == status,
    Program
  ]

  gene_sets_status <- gene_sets_all[
    p_status
  ]

  overlap_status_all <- overlap_matrix_from_sets(
    gene_sets_status
  )

  res <- robust_filter_one_status(
    status = status,
    program_meta = program_meta,
    gene_sets = gene_sets_all,
    overlap_all = overlap_status_all,
    intra_min = INTRA_MIN,
    intra_max = INTRA_MAX,
    inter_min = INTER_MIN
  )

  filter_results[[status]] <- res
  filter_audit_all[[status]] <- res$audit

  audit <- res$audit

  filter_summary_rows[[status]] <- data.table(
    DiseaseStatus = status,
    nSections = uniqueN(audit$ImageName),
    nPatients = uniqueN(audit$PatientID),
    nCandidatePrograms = nrow(audit),
    nIntraPass35 = sum(audit$IntraPass),
    nInterPass10 = sum(audit$InterPass),
    nSelectedFinal = sum(audit$SelectedFinal),
    nSelectedWithOtherPatientSupport10 = sum(
      audit$SelectedFinal &
        audit$IndependentPatientSupport10
    )
  )

  saveRDS(
    overlap_status_all,
    file.path(
      RDS_DIR,
      paste0(
        status,
        "_all_candidate_program_overlap.rds"
      )
    )
  )

  fwrite(
    audit,
    file.path(
      TABLE_DIR,
      paste0(
        status,
        "_program_filter_audit.tsv"
      )
    ),
    sep = "\t"
  )
}

filter_audit <- rbindlist(
  filter_audit_all,
  fill = TRUE
)

filter_summary <- rbindlist(
  filter_summary_rows,
  fill = TRUE
)

fwrite(
  filter_audit,
  file.path(
    TABLE_DIR,
    "PT_HM_program_filter_audit.tsv"
  ),
  sep = "\t"
)

fwrite(
  filter_summary,
  file.path(
    TABLE_DIR,
    "robust_filter_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. Recurrent MP clustering, separately for PT and HM
# ==============================================================================

mp_results <- list()
mp_summary_all <- list()
mp_membership_all <- list()
mp_genes_all <- list()
unclustered_all <- list()
selected_top50_all <- list()

for (status in STATUSES) {
  message(
    "\n[MP CLUSTERING] ",
    status
  )

  selected_programs <- filter_results[[status]]$selected

  if (length(selected_programs) == 0L) {
    warning(
      "No robust selected programs for ",
      status
    )
    next
  }

  selected_sets <- gene_sets_all[
    selected_programs
  ]

  overlap_selected <- overlap_matrix_from_sets(
    selected_sets
  )

  res <- cluster_recurrent_programs(
    status = status,
    selected_programs = selected_programs,
    gene_sets = gene_sets_all,
    overlap_selected = overlap_selected,
    program_meta = program_meta,
    program_to_section = program_to_section,
    w_by_section = w_by_section,
    min_initial = MIN_INTERSECT_INITIAL,
    min_cluster = MIN_INTERSECT_CLUSTER,
    min_group_size = MIN_GROUP_SIZE
  )

  mp_results[[status]] <- res

  mp_summary_all[[status]] <- res$summary
  mp_membership_all[[status]] <- res$membership

  mp_genes <- save_consensus_table(
    res$mp_consensus,
    status
  )

  mp_genes_all[[status]] <- mp_genes

  unclustered_meta <- program_meta[
    Program %in% res$unclustered
  ]

  if (nrow(unclustered_meta) > 0L) {
    unclustered_meta[
      ,
      Reason := "Passed robust filter but not assigned to a recurrent MP"
    ]
  }

  unclustered_all[[status]] <- unclustered_meta

  selected_top50 <- rbindlist(
    lapply(
      selected_programs,
      function(p) {
        data.table(
          DiseaseStatus = status,
          Program = p,
          GeneRank = seq_along(
            gene_sets_all[[p]]
          ),
          Gene = gene_sets_all[[p]]
        )
      }
    )
  )

  selected_top50_all[[status]] <- selected_top50

  # Save status-specific objects.
  saveRDS(
    selected_sets,
    file.path(
      RDS_DIR,
      paste0(
        status,
        "_robust_selected_program_top50.rds"
      )
    )
  )

  saveRDS(
    overlap_selected,
    file.path(
      RDS_DIR,
      paste0(
        status,
        "_robust_selected_program_overlap.rds"
      )
    )
  )

  saveRDS(
    res,
    file.path(
      RDS_DIR,
      paste0(
        status,
        "_recurrent_MP_result.rds"
      )
    )
  )

  fwrite(
    res$summary,
    file.path(
      TABLE_DIR,
      paste0(
        status,
        "_MP_summary.tsv"
      )
    ),
    sep = "\t"
  )

  fwrite(
    res$membership,
    file.path(
      TABLE_DIR,
      paste0(
        status,
        "_MP_membership.tsv"
      )
    ),
    sep = "\t"
  )

  fwrite(
    mp_genes,
    file.path(
      TABLE_DIR,
      paste0(
        status,
        "_MP_top50_genes.tsv"
      )
    ),
    sep = "\t"
  )

  fwrite(
    unclustered_meta,
    file.path(
      TABLE_DIR,
      paste0(
        status,
        "_unclustered_robust_programs.tsv"
      )
    ),
    sep = "\t"
  )

  fwrite(
    selected_top50,
    file.path(
      TABLE_DIR,
      paste0(
        status,
        "_selected_program_top50.tsv"
      )
    ),
    sep = "\t"
  )

  plot_overlap_heatmap(
    overlap_mat = overlap_selected,
    membership = res$membership,
    unclustered = res$unclustered,
    status = status,
    out_file = file.path(
      FIGURE_DIR,
      paste0(
        status,
        "_robust_program_overlap_heatmap.pdf"
      )
    )
  )
}

mp_summary <- if (length(mp_summary_all) > 0L) {
  rbindlist(
    mp_summary_all,
    fill = TRUE
  )
} else {
  data.table()
}

mp_membership <- if (length(mp_membership_all) > 0L) {
  rbindlist(
    mp_membership_all,
    fill = TRUE
  )
} else {
  data.table()
}

mp_genes <- if (length(mp_genes_all) > 0L) {
  rbindlist(
    mp_genes_all,
    fill = TRUE
  )
} else {
  data.table()
}

unclustered <- if (length(unclustered_all) > 0L) {
  rbindlist(
    unclustered_all,
    fill = TRUE
  )
} else {
  data.table()
}

selected_top50 <- if (length(selected_top50_all) > 0L) {
  rbindlist(
    selected_top50_all,
    fill = TRUE
  )
} else {
  data.table()
}

fwrite(
  mp_summary,
  file.path(
    TABLE_DIR,
    "PT_HM_MP_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  mp_membership,
  file.path(
    TABLE_DIR,
    "PT_HM_MP_membership.tsv"
  ),
  sep = "\t"
)

fwrite(
  mp_genes,
  file.path(
    TABLE_DIR,
    "PT_HM_MP_top50_genes.tsv"
  ),
  sep = "\t"
)

fwrite(
  unclustered,
  file.path(
    TABLE_DIR,
    "PT_HM_unclustered_robust_programs.tsv"
  ),
  sep = "\t"
)

fwrite(
  selected_top50,
  file.path(
    TABLE_DIR,
    "PT_HM_selected_program_top50.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_2_2_recurrent_spatial_MP_report.txt"
)

sink(report_file)

cat(
  "M5-Bio.2.2 v1 — GSE272362 RECURRENT SPATIAL MP DISCOVERY\n"
)
cat(
  "=========================================================\n\n"
)

cat(
  "INPUT ROOT\n",
  INPUT_ROOT,
  "\n\n",
  sep = ""
)

cat(
  "PARAMETERS\n"
)
cat(
  "Top genes per NMF program: ",
  TOP_N,
  "\n",
  sep = ""
)
cat(
  "Robust filter: intra_min=",
  INTRA_MIN,
  ", intra_max=",
  INTRA_MAX,
  ", inter_min=",
  INTER_MIN,
  "\n",
  sep = ""
)
cat(
  "MP clustering: MIN_INTERSECT_INITIAL=",
  MIN_INTERSECT_INITIAL,
  ", MIN_INTERSECT_CLUSTER=",
  MIN_INTERSECT_CLUSTER,
  ", MIN_GROUP_SIZE=",
  MIN_GROUP_SIZE,
  "\n\n",
  sep = ""
)

cat(
  "TOP50 CROSS-CHECK\n"
)
print(
  top50_crosscheck
)
cat(
  "\n"
)

cat(
  "ROBUST FILTER SUMMARY\n"
)
print(
  filter_summary
)
cat(
  "\n"
)

cat(
  "MP SUMMARY\n"
)
print(
  mp_summary
)
cat(
  "\n"
)

if (nrow(mp_summary) > 0L) {
  cat(
    "STATUS-LEVEL MP COUNTS\n"
  )

  print(
    mp_summary[
      ,
      .(
        nMPs = .N,
        MedianProgramsPerMP = median(nPrograms),
        MedianSectionsPerMP = median(nSections),
        MedianPatientsPerMP = median(nPatients),
        nMPsWithAtLeast4Sections = sum(
          SectionIndependent4plus
        ),
        nMPsWithAtLeast3Patients = sum(
          PatientIndependent3plus
        )
      ),
      by = DiseaseStatus
    ]
  )

  cat(
    "\n"
  )
}

cat(
  "PATIENT-INDEPENDENCE NOTE\n"
)
cat(
  "IU_PDA_HM2 and IU_PDA_HM2_2 originate from the same patient.\n"
)
cat(
  "Robust filtering follows the section-level author framework; an additional\n"
)
cat(
  "BestOtherPatientOverlap / IndependentPatientSupport10 audit is reported.\n"
)
cat(
  "Final MP tables report both nSections and nPatients. No MP is automatically\n"
)
cat(
  "deleted solely by an added patient-count threshold at this stage.\n\n"
)

cat(
  "CONSENSUS NOTE\n"
)
cat(
  "Unlike a founder-only simplified implementation, the MP top-50 signature is\n"
)
cat(
  "recomputed after each program is added: genes are ranked by recurrence\n"
)
cat(
  "frequency across cluster-member programs; cutoff ties are resolved using\n"
)
cat(
  "maximal NMF loading across member programs.\n\n"
)

cat(
  "INTERPRETATION BOUNDARY\n"
)
cat(
  "This step defines recurrent spatial MPs independently in PT and HM.\n"
)
cat(
  "No SE5/SE7 information and no biological annotation are used.\n"
)

sink()

# Save core objects for subsequent biological annotation / PT-HM comparison.
saveRDS(
  list(
    qc = qc,
    program_meta = program_meta,
    filter_summary = filter_summary,
    filter_audit = filter_audit,
    mp_summary = mp_summary,
    mp_membership = mp_membership,
    mp_genes = mp_genes,
    unclustered = unclustered,
    parameters = list(
      TOP_N = TOP_N,
      INTRA_MIN = INTRA_MIN,
      INTRA_MAX = INTRA_MAX,
      INTER_MIN = INTER_MIN,
      MIN_INTERSECT_INITIAL = MIN_INTERSECT_INITIAL,
      MIN_INTERSECT_CLUSTER = MIN_INTERSECT_CLUSTER,
      MIN_GROUP_SIZE = MIN_GROUP_SIZE
    )
  ),
  file.path(
    RDS_DIR,
    "M5_Bio_2_2_core_results.rds"
  )
)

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
  "\n[DONE] M5-Bio.2.2 recurrent spatial MP discovery."
)
message(
  "Report: ",
  report_file
)
message(
  "Main summary: ",
  file.path(
    TABLE_DIR,
    "PT_HM_MP_summary.tsv"
  )
)
