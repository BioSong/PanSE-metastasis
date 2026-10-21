#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.2.2 — GSE272362 rank-ablation audit for spatial NMF
#
# PURPOSE
# -------
# Use the already-completed V4 pilot NMF results to test whether the formal
# per-section rank range can be shortened WITHOUT rerunning NMF.
#
# Compared rank subsets:
#   2:8
#   2:9
#   2:10
#   2:11  (full reference)
#
# The audit focuses on whether robust programs contributed only by higher ranks
# are already represented by lower-rank programs.
#
# IMPORTANT
# ---------
# - No NMF is rerun.
# - No SE5/SE7 information is used.
# - No MP biological annotation is used.
# - This script does NOT automatically choose the final rank range.
#   It only generates evidence for that decision.
#
# INPUT
# -----
# Existing V4 pilot final files:
#   .../nmf_runs/PT/IU_PDA_T1/IU_PDA_T1_nmf.RData
#   .../nmf_runs/HM/IU_PDA_HM10/IU_PDA_HM10_nmf.RData
#
# Each file must contain:
#   w = genes x programs
#   h = programs x spots
#
# OUTPUT
# ------
# Tables:
#   1. per_program_full_robustness.tsv
#   2. rank_subset_summary.tsv
#   3. omitted_program_best_matches.tsv
#   4. full_family_membership.tsv
#   5. rank_subset_family_coverage.tsv
#   6. per_rank_robustness_summary.tsv
#
# Figures:
#   1. rank_subset_omitted_program_recovery.png
#   2. rank_subset_family_coverage.png
#
# Report:
#   M5_Bio_2_2_rank_ablation_report.txt
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

set.seed(20260907)

# ==============================================================================
# 0. Configuration
# ==============================================================================

BASE <- "./SE_metastasis"

V4_ROOT <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring",
  "M5_Bio_2_1_GSE272362_per_section_NMF_v4"
)

V4_NMF_DIR <- file.path(V4_ROOT, "nmf_runs")

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring",
  "M5_Bio_2_2_GSE272362_rank_ablation_audit"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
FIGURE_DIR <- file.path(OUT_DIR, "figures")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, FIGURE_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Frozen pilot sections.
TARGET_SECTIONS <- c(
  "IU_PDA_T1",
  "IU_PDA_HM10"
)

# Rank subsets to compare.
RANK_SUBSETS <- list(
  R2_8  = 2:8,
  R2_9  = 2:9,
  R2_10 = 2:10,
  R2_11 = 2:11
)

FULL_RANKS <- 2:11

TOP_N <- 50L

# Cancer Cell / Greenwald-inspired thresholds.
# >=35: stringent within-section cross-rank robustness.
ROBUST_OVERLAP <- 35L

# >=15: downstream MP-family-level similarity threshold.
FAMILY_OVERLAP <- 15L

# ==============================================================================
# 1. Helpers
# ==============================================================================

parse_rank <- function(program_names) {
  # Program names were created as:
  #   <section>.<rank>.<factor>
  # Parse the last two dot-delimited numeric fields.
  m <- regexec("\\.([0-9]+)\\.([0-9]+)$", program_names)
  z <- regmatches(program_names, m)

  rank <- vapply(
    z,
    function(x) {
      if (length(x) >= 3) as.integer(x[2]) else NA_integer_
    },
    integer(1)
  )

  factor_id <- vapply(
    z,
    function(x) {
      if (length(x) >= 3) as.integer(x[3]) else NA_integer_
    },
    integer(1)
  )

  data.table(
    Program = program_names,
    Rank = rank,
    Factor = factor_id
  )
}

top_genes_from_w <- function(w, top_n = 50L) {
  out <- lapply(
    seq_len(ncol(w)),
    function(j) {
      v <- w[, j]
      names(sort(v, decreasing = TRUE))[
        seq_len(min(top_n, length(v)))
      ]
    }
  )

  names(out) <- colnames(w)
  out
}

overlap_matrix <- function(gene_sets) {
  n <- length(gene_sets)
  nm <- names(gene_sets)

  mat <- matrix(
    0L,
    nrow = n,
    ncol = n,
    dimnames = list(nm, nm)
  )

  for (i in seq_len(n)) {
    mat[i, i] <- length(gene_sets[[i]])

    if (i < n) {
      for (j in (i + 1):n) {
        ov <- length(
          intersect(
            gene_sets[[i]],
            gene_sets[[j]]
          )
        )
        mat[i, j] <- ov
        mat[j, i] <- ov
      }
    }
  }

  mat
}

jaccard_from_overlap <- function(overlap, n1 = 50, n2 = 50) {
  denom <- n1 + n2 - overlap
  ifelse(denom > 0, overlap / denom, NA_real_)
}

# Full-reference robust programs:
# A program is "robust" if it has >= ROBUST_OVERLAP top-gene overlap with
# at least one program from a DIFFERENT rank in the same section.
compute_full_robustness <- function(program_dt, ov_mat) {

  res <- lapply(
    seq_len(nrow(program_dt)),
    function(i) {

      p <- program_dt$Program[i]
      r <- program_dt$Rank[i]

      candidates <- program_dt[
        Rank != r,
        Program
      ]

      if (length(candidates) == 0) {
        return(
          data.table(
            Program = p,
            Rank = r,
            BestCrossRankProgram = NA_character_,
            BestCrossRankOverlap = NA_integer_,
            BestCrossRankJaccard = NA_real_,
            Robust35 = FALSE
          )
        )
      }

      vals <- ov_mat[p, candidates, drop = TRUE]
      best_idx <- which.max(vals)
      best_p <- candidates[best_idx]
      best_ov <- as.integer(vals[best_idx])

      data.table(
        Program = p,
        Rank = r,
        BestCrossRankProgram = best_p,
        BestCrossRankOverlap = best_ov,
        BestCrossRankJaccard = jaccard_from_overlap(best_ov),
        Robust35 = best_ov >= ROBUST_OVERLAP
      )
    }
  )

  rbindlist(res)
}

# Robust programs inside a reduced rank subset are recomputed using only the
# ranks available in that subset.
compute_subset_robustness <- function(program_dt, ov_mat, ranks) {

  sub_dt <- program_dt[Rank %in% ranks]

  res <- lapply(
    seq_len(nrow(sub_dt)),
    function(i) {

      p <- sub_dt$Program[i]
      r <- sub_dt$Rank[i]

      candidates <- sub_dt[
        Rank != r,
        Program
      ]

      if (length(candidates) == 0) {
        return(
          data.table(
            Program = p,
            Rank = r,
            BestCrossRankOverlap = NA_integer_,
            Robust35 = FALSE
          )
        )
      }

      vals <- ov_mat[p, candidates, drop = TRUE]
      best_ov <- as.integer(max(vals))

      data.table(
        Program = p,
        Rank = r,
        BestCrossRankOverlap = best_ov,
        Robust35 = best_ov >= ROBUST_OVERLAP
      )
    }
  )

  rbindlist(res)
}

# Build connected components among FULL robust programs using overlap >=15.
# This is only an audit representation of within-section program families.
connected_components <- function(programs, ov_mat, threshold = 15L) {

  if (length(programs) == 0) {
    return(
      data.table(
        Program = character(),
        FamilyID = integer()
      )
    )
  }

  adj <- ov_mat[
    programs,
    programs,
    drop = FALSE
  ] >= threshold

  diag(adj) <- FALSE

  visited <- setNames(
    rep(FALSE, length(programs)),
    programs
  )

  family <- setNames(
    rep(NA_integer_, length(programs)),
    programs
  )

  fid <- 0L

  for (start in programs) {

    if (visited[[start]]) next

    fid <- fid + 1L
    queue <- start
    visited[[start]] <- TRUE
    family[[start]] <- fid

    while (length(queue) > 0) {

      cur <- queue[1]
      queue <- queue[-1]

      nbrs <- programs[
        adj[cur, programs, drop = TRUE]
      ]

      for (nb in nbrs) {
        if (!visited[[nb]]) {
          visited[[nb]] <- TRUE
          family[[nb]] <- fid
          queue <- c(queue, nb)
        }
      }
    }
  }

  data.table(
    Program = names(family),
    FamilyID = as.integer(family)
  )
}

# ==============================================================================
# 2. Locate pilot final NMF files
# ==============================================================================

if (!dir.exists(V4_NMF_DIR)) {
  stop("V4 NMF directory not found: ", V4_NMF_DIR)
}

all_final_files <- list.files(
  V4_NMF_DIR,
  pattern = "_nmf\\.RData$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(all_final_files) == 0) {
  stop("No final *_nmf.RData files found under: ", V4_NMF_DIR)
}

file_dt <- data.table(
  File = all_final_files,
  FileName = basename(all_final_files)
)

file_dt[
  ,
  Section := sub("_nmf\\.RData$", "", FileName)
]

file_dt <- file_dt[
  Section %in% TARGET_SECTIONS
]

missing_sections <- setdiff(
  TARGET_SECTIONS,
  file_dt$Section
)

if (length(missing_sections) > 0) {
  stop(
    "Missing final pilot NMF files for: ",
    paste(missing_sections, collapse = ", ")
  )
}

# Infer PT/HM from path.
file_dt[
  ,
  DiseaseStatus := fifelse(
    grepl("/PT/", File, fixed = TRUE),
    "PT",
    fifelse(
      grepl("/HM/", File, fixed = TRUE),
      "HM",
      NA_character_
    )
  )
]

fwrite(
  file_dt,
  file.path(
    TABLE_DIR,
    "pilot_NMF_files_used.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 3. Rank-ablation audit
# ==============================================================================

all_full_robustness <- list()
all_subset_summary <- list()
all_omitted_matches <- list()
all_family_membership <- list()
all_family_coverage <- list()
all_per_rank_summary <- list()

for (ii in seq_len(nrow(file_dt))) {

  section <- file_dt$Section[ii]
  status  <- file_dt$DiseaseStatus[ii]
  f       <- file_dt$File[ii]

  message("\n============================================================")
  message("Section: ", section, " | ", status)
  message("File: ", f)
  message("============================================================")

  env <- new.env(parent = emptyenv())
  load(f, envir = env)

  if (!exists("w", envir = env, inherits = FALSE)) {
    stop("Object 'w' not found in: ", f)
  }

  w <- get("w", envir = env)

  if (ncol(w) != sum(FULL_RANKS)) {
    stop(
      section,
      ": expected 65 programs, observed ",
      ncol(w)
    )
  }

  program_dt <- parse_rank(
    colnames(w)
  )

  if (anyNA(program_dt$Rank)) {
    stop(
      section,
      ": failed to parse rank from some program names."
    )
  }

  if (!setequal(unique(program_dt$Rank), FULL_RANKS)) {
    stop(
      section,
      ": program ranks are not exactly 2:11."
    )
  }

  top50 <- top_genes_from_w(
    w,
    top_n = TOP_N
  )

  ov <- overlap_matrix(top50)

  # --------------------------------------------------------------------------
  # 3A. Full-reference robustness
  # --------------------------------------------------------------------------

  full_rob <- compute_full_robustness(
    program_dt,
    ov
  )

  full_rob[
    ,
    `:=`(
      Section = section,
      DiseaseStatus = status
    )
  ]

  setcolorder(
    full_rob,
    c(
      "Section",
      "DiseaseStatus",
      "Program",
      "Rank",
      "BestCrossRankProgram",
      "BestCrossRankOverlap",
      "BestCrossRankJaccard",
      "Robust35"
    )
  )

  all_full_robustness[[section]] <- full_rob

  # Per-rank full-reference QC.
  per_rank <- full_rob[
    ,
    .(
      nPrograms = .N,
      nRobust35 = sum(Robust35),
      PropRobust35 = mean(Robust35),
      MedianBestCrossRankOverlap = median(
        BestCrossRankOverlap,
        na.rm = TRUE
      ),
      MinBestCrossRankOverlap = min(
        BestCrossRankOverlap,
        na.rm = TRUE
      )
    ),
    by = .(
      Section,
      DiseaseStatus,
      Rank
    )
  ]

  all_per_rank_summary[[section]] <- per_rank

  # --------------------------------------------------------------------------
  # 3B. Full robust program families
  # --------------------------------------------------------------------------

  full_robust_programs <- full_rob[
    Robust35 == TRUE,
    Program
  ]

  family_dt <- connected_components(
    programs = full_robust_programs,
    ov_mat = ov,
    threshold = FAMILY_OVERLAP
  )

  family_dt[
    ,
    `:=`(
      Section = section,
      DiseaseStatus = status
    )
  ]

  family_dt <- merge(
    family_dt,
    program_dt,
    by = "Program",
    all.x = TRUE,
    sort = FALSE
  )

  setcolorder(
    family_dt,
    c(
      "Section",
      "DiseaseStatus",
      "FamilyID",
      "Program",
      "Rank",
      "Factor"
    )
  )

  all_family_membership[[section]] <- family_dt

  # --------------------------------------------------------------------------
  # 3C. Rank-subset audit
  # --------------------------------------------------------------------------

  for (subset_name in names(RANK_SUBSETS)) {

    ranks <- RANK_SUBSETS[[subset_name]]
    max_rank <- max(ranks)

    sub_rob <- compute_subset_robustness(
      program_dt = program_dt,
      ov_mat = ov,
      ranks = ranks
    )

    subset_robust_programs <- sub_rob[
      Robust35 == TRUE,
      Program
    ]

    omitted_full_robust <- full_rob[
      Robust35 == TRUE &
        Rank > max_rank
    ]

    # Best lower-rank match for robust programs omitted by the reduced subset.
    omitted_match_dt <- data.table()

    if (nrow(omitted_full_robust) > 0) {

      match_rows <- lapply(
        seq_len(nrow(omitted_full_robust)),
        function(j) {

          p <- omitted_full_robust$Program[j]
          r <- omitted_full_robust$Rank[j]

          candidates <- subset_robust_programs

          if (length(candidates) == 0) {
            return(
              data.table(
                Program = p,
                Rank = r,
                BestSubsetProgram = NA_character_,
                BestSubsetRank = NA_integer_,
                BestSubsetOverlap = NA_integer_,
                BestSubsetJaccard = NA_real_,
                Covered35 = FALSE,
                Covered15 = FALSE
              )
            )
          }

          vals <- ov[p, candidates, drop = TRUE]
          best_idx <- which.max(vals)
          best_p <- candidates[best_idx]
          best_ov <- as.integer(vals[best_idx])

          best_rank <- program_dt[
            Program == best_p,
            Rank
          ]

          data.table(
            Program = p,
            Rank = r,
            BestSubsetProgram = best_p,
            BestSubsetRank = best_rank,
            BestSubsetOverlap = best_ov,
            BestSubsetJaccard = jaccard_from_overlap(best_ov),
            Covered35 = best_ov >= ROBUST_OVERLAP,
            Covered15 = best_ov >= FAMILY_OVERLAP
          )
        }
      )

      omitted_match_dt <- rbindlist(match_rows)

      omitted_match_dt[
        ,
        `:=`(
          Section = section,
          DiseaseStatus = status,
          RankSubset = subset_name,
          MaxRank = max_rank
        )
      ]

      setcolorder(
        omitted_match_dt,
        c(
          "Section",
          "DiseaseStatus",
          "RankSubset",
          "MaxRank",
          "Program",
          "Rank",
          "BestSubsetProgram",
          "BestSubsetRank",
          "BestSubsetOverlap",
          "BestSubsetJaccard",
          "Covered35",
          "Covered15"
        )
      )

      all_omitted_matches[[paste(section, subset_name, sep = "__")]] <- omitted_match_dt
    }

    # Family representation in the reduced rank subset.
    family_cov <- family_dt[
      ,
      .(
        FamilySize = .N,
        MinRank = min(Rank),
        MaxRank = max(Rank),
        HasProgramWithinSubset = any(Rank %in% ranks),
        nProgramsWithinSubset = sum(Rank %in% ranks)
      ),
      by = .(
        Section,
        DiseaseStatus,
        FamilyID
      )
    ]

    family_cov[
      ,
      `:=`(
        RankSubset = subset_name,
        MaxRankSubset = max_rank
      )
    ]

    all_family_coverage[[paste(section, subset_name, sep = "__")]] <- family_cov

    # Summary.
    n_omitted <- nrow(omitted_full_robust)

    summary_row <- data.table(
      Section = section,
      DiseaseStatus = status,
      RankSubset = subset_name,
      MaxRank = max_rank,

      nProgramsInSubset = nrow(
        program_dt[Rank %in% ranks]
      ),

      nSubsetRobust35 = sum(
        sub_rob$Robust35
      ),

      PropSubsetRobust35 = mean(
        sub_rob$Robust35
      ),

      nFullRobust35 = nrow(
        full_rob[
          Robust35 == TRUE
        ]
      ),

      nOmittedFullRobust35 = n_omitted,

      OmittedCovered35 = if (n_omitted > 0) {
        sum(omitted_match_dt$Covered35)
      } else {
        0L
      },

      OmittedCoverage35 = if (n_omitted > 0) {
        mean(omitted_match_dt$Covered35)
      } else {
        1
      },

      OmittedCovered15 = if (n_omitted > 0) {
        sum(omitted_match_dt$Covered15)
      } else {
        0L
      },

      OmittedCoverage15 = if (n_omitted > 0) {
        mean(omitted_match_dt$Covered15)
      } else {
        1
      },

      MedianBestOverlapOmitted = if (n_omitted > 0) {
        median(
          omitted_match_dt$BestSubsetOverlap,
          na.rm = TRUE
        )
      } else {
        NA_real_
      },

      MinBestOverlapOmitted = if (n_omitted > 0) {
        min(
          omitted_match_dt$BestSubsetOverlap,
          na.rm = TRUE
        )
      } else {
        NA_real_
      },

      nPotentiallyUniqueOmitted_LT15 = if (n_omitted > 0) {
        sum(
          omitted_match_dt$BestSubsetOverlap < FAMILY_OVERLAP,
          na.rm = TRUE
        )
      } else {
        0L
      },

      nFullFamilies = uniqueN(
        family_dt$FamilyID
      ),

      nFamiliesRepresented = sum(
        family_cov$HasProgramWithinSubset
      ),

      FamilyCoverage = mean(
        family_cov$HasProgramWithinSubset
      )
    )

    all_subset_summary[[paste(section, subset_name, sep = "__")]] <- summary_row
  }
}

# ==============================================================================
# 4. Combine and save tables
# ==============================================================================

full_robustness_dt <- rbindlist(
  all_full_robustness,
  fill = TRUE
)

subset_summary_dt <- rbindlist(
  all_subset_summary,
  fill = TRUE
)

omitted_matches_dt <- if (length(all_omitted_matches) > 0) {
  rbindlist(
    all_omitted_matches,
    fill = TRUE
  )
} else {
  data.table()
}

family_membership_dt <- rbindlist(
  all_family_membership,
  fill = TRUE
)

family_coverage_dt <- rbindlist(
  all_family_coverage,
  fill = TRUE
)

per_rank_summary_dt <- rbindlist(
  all_per_rank_summary,
  fill = TRUE
)

fwrite(
  full_robustness_dt,
  file.path(
    TABLE_DIR,
    "per_program_full_robustness.tsv"
  ),
  sep = "\t"
)

fwrite(
  subset_summary_dt,
  file.path(
    TABLE_DIR,
    "rank_subset_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  omitted_matches_dt,
  file.path(
    TABLE_DIR,
    "omitted_program_best_matches.tsv"
  ),
  sep = "\t"
)

fwrite(
  family_membership_dt,
  file.path(
    TABLE_DIR,
    "full_family_membership.tsv"
  ),
  sep = "\t"
)

fwrite(
  family_coverage_dt,
  file.path(
    TABLE_DIR,
    "rank_subset_family_coverage.tsv"
  ),
  sep = "\t"
)

fwrite(
  per_rank_summary_dt,
  file.path(
    TABLE_DIR,
    "per_rank_robustness_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. Figures
# ==============================================================================

subset_order <- c(
  "R2_8",
  "R2_9",
  "R2_10",
  "R2_11"
)

plot_dt <- melt(
  subset_summary_dt[
    ,
    .(
      Section,
      DiseaseStatus,
      RankSubset,
      OmittedCoverage35,
      OmittedCoverage15
    )
  ],
  id.vars = c(
    "Section",
    "DiseaseStatus",
    "RankSubset"
  ),
  variable.name = "Metric",
  value.name = "Coverage"
)

plot_dt[
  ,
  RankSubset := factor(
    RankSubset,
    levels = subset_order
  )
]

plot_dt[
  ,
  Metric := factor(
    Metric,
    levels = c(
      "OmittedCoverage35",
      "OmittedCoverage15"
    ),
    labels = c(
      "Omitted robust programs recovered at overlap >=35",
      "Omitted robust programs represented at overlap >=15"
    )
  )
]

p1 <- ggplot(
  plot_dt,
  aes(
    x = RankSubset,
    y = Coverage,
    group = Metric,
    shape = Metric
  )
) +
  geom_line(
    aes(group = Metric),
    linewidth = 0.7
  ) +
  geom_point(
    size = 2.5
  ) +
  facet_wrap(
    ~ Section,
    nrow = 1
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Rank subset",
    y = "Recovery fraction",
    shape = NULL,
    title = "Recovery of robust programs omitted by rank truncation"
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom"
  )

ggsave(
  file.path(
    FIGURE_DIR,
    "rank_subset_omitted_program_recovery.png"
  ),
  p1,
  width = 9,
  height = 4.8,
  dpi = 300
)

family_plot_dt <- copy(
  subset_summary_dt
)

family_plot_dt[
  ,
  RankSubset := factor(
    RankSubset,
    levels = subset_order
  )
]

p2 <- ggplot(
  family_plot_dt,
  aes(
    x = RankSubset,
    y = FamilyCoverage,
    group = Section,
    shape = DiseaseStatus
  )
) +
  geom_line(
    aes(group = Section),
    linewidth = 0.7
  ) +
  geom_point(
    size = 2.5
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Rank subset",
    y = "Full-family representation",
    shape = "Status",
    title = "Representation of full 2:11 robust-program families"
  ) +
  theme_bw(base_size = 11)

ggsave(
  file.path(
    FIGURE_DIR,
    "rank_subset_family_coverage.png"
  ),
  p2,
  width = 7,
  height = 4.8,
  dpi = 300
)

# ==============================================================================
# 6. Text report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_2_2_rank_ablation_report.txt"
)

sink(report_file)

cat("M5-Bio.2.2 — GSE272362 RANK-ABLATION AUDIT\n")
cat("===========================================\n\n")

cat("PURPOSE\n")
cat(
  "Use the already-completed V4 pilot NMF results to determine whether\n",
  "the formal rank range can be shortened without materially losing\n",
  "robust recurrent program information.\n\n",
  sep = ""
)

cat("PILOT SECTIONS\n")
print(
  file_dt[
    ,
    .(
      Section,
      DiseaseStatus,
      File
    )
  ]
)
cat("\n")

cat("DEFINITIONS\n")
cat(
  "Top genes per program: ", TOP_N, "\n",
  "Full-reference ranks: 2:11\n",
  "Robust program: >= ", ROBUST_OVERLAP,
  " top-gene overlap with at least one program from a different rank\n",
  "Family-level similarity threshold: >= ", FAMILY_OVERLAP,
  " top-gene overlap\n\n",
  sep = ""
)

cat("PER-RANK ROBUSTNESS UNDER THE FULL 2:11 REFERENCE\n")
print(
  per_rank_summary_dt[
    order(
      DiseaseStatus,
      Section,
      Rank
    )
  ]
)
cat("\n")

cat("RANK-SUBSET SUMMARY\n")
print(
  subset_summary_dt[
    order(
      DiseaseStatus,
      Section,
      MaxRank
    )
  ]
)
cat("\n")

cat("HOW TO READ THE MAIN METRICS\n")
cat(
  "OmittedCoverage35:\n",
  "  Among robust full-reference programs contributed only by ranks above\n",
  "  the reduced maximum rank, the fraction having a >=35-gene match among\n",
  "  robust programs retained in the reduced rank set.\n\n",
  "OmittedCoverage15:\n",
  "  Same logic at the looser 15-gene MP-family similarity threshold.\n\n",
  "nPotentiallyUniqueOmitted_LT15:\n",
  "  Robust high-rank programs whose best lower-rank match has <15 genes\n",
  "  overlapping; these deserve special attention because they may represent\n",
  "  biology not captured by the reduced rank range.\n\n",
  "FamilyCoverage:\n",
  "  Fraction of robust-program families defined under the full 2:11 result\n",
  "  that contain at least one program within the reduced rank subset.\n\n",
  sep = ""
)

cat("OMITTED ROBUST PROGRAMS WITH BEST LOWER-RANK MATCH\n")
if (nrow(omitted_matches_dt) > 0) {
  print(
    omitted_matches_dt[
      order(
        DiseaseStatus,
        Section,
        MaxRank,
        Rank,
        BestSubsetOverlap
      )
    ]
  )
} else {
  cat("None.\n")
}
cat("\n")

cat("DECISION BOUNDARY\n")
cat(
  "This audit does NOT automatically select a final rank range.\n",
  "The preferred reduced rank range should retain the major full-reference\n",
  "program families in BOTH PT and HM, while leaving few or no robust\n",
  "high-rank programs without a meaningful lower-rank counterpart.\n",
  "The rank decision should be frozen before running additional discovery\n",
  "sections and must not use SE5/SE7 or downstream biological results.\n",
  sep = ""
)

sink()

if (requireNamespace("sessioninfo", quietly = TRUE)) {
  writeLines(
    capture.output(sessioninfo::session_info()),
    file.path(
      REPORT_DIR,
      "session_info.txt"
    )
  )
} else {
  writeLines(
    capture.output(sessionInfo()),
    file.path(
      REPORT_DIR,
      "session_info.txt"
    )
  )
}

message("\n[DONE]")
message("Report: ", report_file)
message(
  "Main summary: ",
  file.path(
    TABLE_DIR,
    "rank_subset_summary.tsv"
  )
)
