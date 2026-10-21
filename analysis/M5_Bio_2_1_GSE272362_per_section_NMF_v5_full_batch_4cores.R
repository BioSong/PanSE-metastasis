#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.2.1 v6 — GSE272362 full-batch spatial NMF
# RESUMABLE / CHECKPOINTED / OPTIONAL PARALLEL VERSION
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(NMF)
})

set.seed(20260904)

BASE <- "./SE_metastasis"

INPUT_RDS <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362", "PDAC_Updated.rds"
)

MANIFEST_FILE <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362", "manifest",
  "GSE272362_spatial_manifest.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring",
  "M5_Bio_2_1_GSE272362_per_section_NMF_v4"
)

# NOTE:
# The formal batch intentionally reuses the existing v4 result directory so that
# the two completed pilot sections/ranks are detected and skipped. The SCRIPT
# filename is versioned (v5), but previously completed checkpoints are preserved.

TABLE_DIR  <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
NMF_DIR    <- file.path(OUT_DIR, "nmf_runs")
CACHE_DIR  <- file.path(OUT_DIR, "nmf_input_cache")

for (d in c(TABLE_DIR, REPORT_DIR, NMF_DIR, CACHE_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# "pilot" = one PT + one HM
# "all"   = all PT + HM sections
RUN_MODE <- "all"
# Optional manual section restriction, e.g. c("IMAGE_NAME")
TARGET_SECTIONS <- NULL

# Full formal framework remains 2:11.
ALL_RANKS <- 2:11

# Full-batch run on a 16-GB / 8-core machine:
#   RANKS_TO_RUN <- 2:11
# Each section x rank is checkpointed immediately.
# Existing checkpoints are skipped automatically, so interruption is safe.
RANKS_TO_RUN <- 2:11

NRUN       <- 5
NMF_METHOD <- "snmf/r"

# Parallelize the 5 repeated NMF runs within each rank.
# 16-GB RAM: use 4 cores as the default compromise between speed and memory.
N_CORES <- 4
MEAN_EXPRESSION_THRESHOLD <- 0.4
TOP_N_GENES <- 50
ROBUST_INTRA_MIN <- 35

# Cache dense NMF input for fast restart; uses extra disk space.
CACHE_PREPROCESSED_INPUT <- TRUE

# Existing section×rank checkpoints are skipped.
OVERWRITE_EXISTING_RANKS <- FALSE

FAIL_FAST <- TRUE

message("[CONFIG] RUN_MODE = ", RUN_MODE)
message("[CONFIG] RANKS_TO_RUN = ", paste(RANKS_TO_RUN, collapse = ", "))
message("[CONFIG] N_CORES = ", N_CORES)

if (!identical(RUN_MODE, "all")) {
  stop("Formal batch script expects RUN_MODE = 'all'.")
}
if (!identical(as.integer(RANKS_TO_RUN), as.integer(2:11))) {
  stop("Formal batch script expects RANKS_TO_RUN = 2:11.")
}

safe <- function(expr, default = NULL) {
  tryCatch(expr, error = function(e) default)
}

get_spatial_counts <- function(obj) {
  x <- safe(
    SeuratObject::LayerData(obj, assay = "Spatial", layer = "counts"),
    NULL
  )
  if (is.null(x)) {
    x <- safe(
      Seurat::GetAssayData(obj, assay = "Spatial", slot = "counts"),
      NULL
    )
  }
  if (is.null(x)) stop("Could not retrieve Spatial raw counts.")
  x
}

preprocess_for_nmf <- function(counts) {
  lib <- Matrix::colSums(counts)
  keep_spot <- is.finite(lib) & lib > 0
  counts <- counts[, keep_spot, drop = FALSE]
  if (ncol(counts) < 20) stop("Too few non-zero spots.")

  keep_gene <- Matrix::rowSums(counts) > 0
  counts <- counts[keep_gene, , drop = FALSE]

  lib <- Matrix::colSums(counts)
  sf <- 1e6 / lib
  m_cpm <- counts %*% Matrix::Diagonal(x = sf)

  m_log <- as(m_cpm, "dgCMatrix")
  m_log@x <- log2(1 + (m_log@x / 10))

  mu  <- Matrix::rowMeans(m_log)
  mu2 <- Matrix::rowMeans(m_log ^ 2)
  vv  <- pmax(mu2 - mu^2, 0)

  keep <- is.finite(mu) & is.finite(vv) &
    vv > 0 & mu > MEAN_EXPRESSION_THRESHOLD

  m_log <- m_log[keep, , drop = FALSE]

  if (nrow(m_log) < 500) {
    stop("Too few genes retained after preprocessing: ", nrow(m_log))
  }

  m_dense <- as.matrix(m_log)
  m_centered <- sweep(
    m_dense, MARGIN = 1,
    STATS = rowMeans(m_dense), FUN = "-"
  )
  m_centered[m_centered < 0] <- 0

  keep2 <- rowSums(m_centered) > 0
  m_centered <- m_centered[keep2, , drop = FALSE]

  list(
    matrix = m_centered,
    nInputSpots = ncol(counts),
    nDetectedGenes = nrow(counts),
    nGenesAfterMeanVarFilter = sum(keep),
    nGenesFinal = nrow(m_centered),
    medianLibrarySize = median(lib),
    minLibrarySize = min(lib),
    maxLibrarySize = max(lib)
  )
}

rank_checkpoint_file <- function(section_dir, rank_k) {
  file.path(section_dir, sprintf("rank_%02d_checkpoint.rds", rank_k))
}

get_parallel_option <- function() {
  if (N_CORES <= 1) return("-p")
  if (!requireNamespace("doParallel", quietly = TRUE)) {
    warning("doParallel not installed; falling back to sequential NMF.")
    return("-p")
  }
  paste0("p", N_CORES)
}

run_one_rank <- function(m, rank_k, section_name, section_dir, seed_i) {
  ckpt <- rank_checkpoint_file(section_dir, rank_k)

  if (file.exists(ckpt) && !OVERWRITE_EXISTING_RANKS) {
    message("[SKIP] ", section_name, " rank ", rank_k, " already complete.")
    return(readRDS(ckpt))
  }

  message(
    "[RUN] ", section_name,
    " rank=", rank_k,
    " | nrun=", NRUN,
    " | option=", get_parallel_option()
  )

  set.seed(seed_i)
  t0 <- Sys.time()

  res <- NMF::nmf(
    x = m,
    rank = rank_k,
    nrun = NRUN,
    method = NMF_METHOD,
    .options = get_parallel_option()
  )

  W <- NMF::basis(res)
  H <- NMF::coef(res)

  prog_names <- paste0(
    section_name, ".", rank_k, ".", seq_len(rank_k)
  )
  colnames(W) <- prog_names
  rownames(H) <- prog_names

  runtime_min <- as.numeric(
    difftime(Sys.time(), t0, units = "mins")
  )

  out <- list(
    Section = section_name,
    Rank = rank_k,
    nrun = NRUN,
    Method = NMF_METHOD,
    RuntimeMinutes = runtime_min,
    w = W,
    h = H
  )

  tmp <- paste0(ckpt, ".tmp")
  saveRDS(out, tmp, compress = FALSE)
  if (file.exists(ckpt)) unlink(ckpt)
  if (!file.rename(tmp, ckpt)) {
    stop("Could not finalize checkpoint: ", ckpt)
  }

  message(
    "[SAVED] rank=", rank_k,
    " | runtime=", sprintf("%.2f", runtime_min), " min"
  )

  rm(res)
  gc()

  out
}

combine_all_completed_ranks <- function(section_name, section_dir) {
  needed <- vapply(
    ALL_RANKS,
    function(k) file.exists(rank_checkpoint_file(section_dir, k)),
    logical(1)
  )

  if (!all(needed)) {
    message(
      "[INCOMPLETE] ", section_name,
      " missing ranks: ",
      paste(ALL_RANKS[!needed], collapse = ", ")
    )
    return(NULL)
  }

  rank_objs <- lapply(
    ALL_RANKS,
    function(k) readRDS(rank_checkpoint_file(section_dir, k))
  )

  w <- do.call(cbind, lapply(rank_objs, `[[`, "w"))
  h <- do.call(rbind, lapply(rank_objs, `[[`, "h"))

  if (!identical(colnames(w), rownames(h))) {
    stop("Combined W/H program names do not match.")
  }

  if (ncol(w) != sum(ALL_RANKS)) {
    stop("Unexpected total number of programs.")
  }

  final_file <- file.path(
    section_dir, paste0(section_name, "_nmf.RData")
  )
  save(w, h, file = final_file)

  list(w = w, h = h, final_file = final_file)
}

program_top_genes <- function(w, top_n = 50L) {
  apply(
    w, 2,
    function(v) {
      names(sort(v, decreasing = TRUE))[
        seq_len(min(top_n, length(v)))
      ]
    }
  )
}

program_robustness_qc <- function(top_mat, section_name, status) {
  if (is.null(dim(top_mat)) || ncol(top_mat) < 2) {
    return(data.table())
  }

  ov <- apply(
    top_mat, 2,
    function(g1) {
      apply(
        top_mat, 2,
        function(g2) length(intersect(g1, g2))
      )
    }
  )

  second_best <- apply(
    ov, 2,
    function(x) {
      sx <- sort(x, decreasing = TRUE)
      if (length(sx) >= 2) sx[2] else NA_real_
    }
  )

  data.table(
    ImageName = section_name,
    DiseaseStatus = status,
    Program = colnames(top_mat),
    SecondBestWithinSectionOverlap = as.numeric(second_best),
    PassIntra35_QC = second_best >= ROBUST_INTRA_MIN
  )
}

load_or_build_nmf_input <- function(section_name, image_cells, all_counts) {
  cache_file <- file.path(
    CACHE_DIR, paste0(section_name, "_nmf_input_cache.rds")
  )

  if (CACHE_PREPROCESSED_INPUT && file.exists(cache_file)) {
    message("[CACHE] Loading: ", basename(cache_file))
    return(readRDS(cache_file))
  }

  counts <- all_counts[, image_cells, drop = FALSE]
  prep <- preprocess_for_nmf(counts)

  if (CACHE_PREPROCESSED_INPUT) {
    message("[CACHE] Saving: ", basename(cache_file))
    saveRDS(prep, cache_file, compress = FALSE)
  }

  prep
}

if (!file.exists(INPUT_RDS)) stop("Missing input object: ", INPUT_RDS)
if (!file.exists(MANIFEST_FILE)) stop("Missing manifest: ", MANIFEST_FILE)

manifest <- fread(MANIFEST_FILE)

required_manifest_cols <- c(
  "ImageName", "PatientID", "DiseaseStatus", "nSpots"
)

missing_cols <- setdiff(required_manifest_cols, names(manifest))
if (length(missing_cols) > 0) {
  stop("Manifest missing columns: ", paste(missing_cols, collapse = ", "))
}

analysis_manifest <- manifest[
  DiseaseStatus %in% c("PT", "HM")
]

analysis_manifest[, StatusOrder := match(DiseaseStatus, c("PT", "HM"))]
setorder(
  analysis_manifest,
  StatusOrder,
  PatientID,
  ImageName
)
analysis_manifest[, StatusOrder := NULL]

if (RUN_MODE == "pilot") {
  run_manifest <- rbindlist(
    list(
      analysis_manifest[DiseaseStatus == "PT"][1],
      analysis_manifest[DiseaseStatus == "HM"][1]
    ),
    use.names = TRUE,
    fill = TRUE
  )
} else if (RUN_MODE == "all") {
  run_manifest <- copy(analysis_manifest)
} else {
  stop("RUN_MODE must be 'pilot' or 'all'.")
}

if (!is.null(TARGET_SECTIONS)) {
  run_manifest <- run_manifest[ImageName %in% TARGET_SECTIONS]
  if (nrow(run_manifest) == 0) stop("TARGET_SECTIONS matched no sections.")
}

if (!all(RANKS_TO_RUN %in% ALL_RANKS)) {
  stop("RANKS_TO_RUN must be a subset of 2:11.")
}

fwrite(
  run_manifest,
  file.path(
    TABLE_DIR,
    paste0("M5_Bio_2_1_v6_", RUN_MODE, "_run_manifest.tsv")
  ),
  sep = "\t"
)

message("Loading object: ", INPUT_RDS)
obj <- readRDS(INPUT_RDS)

if (!"Spatial" %in% Assays(obj)) {
  stop("Spatial assay is absent.")
}

all_counts <- get_spatial_counts(obj)

message(
  "Spatial counts: ",
  nrow(all_counts), " genes x ",
  ncol(all_counts), " spots."
)

qc_rows <- list()
robust_rows <- list()
failure_rows <- list()

for (ii in seq_len(nrow(run_manifest))) {

  row <- run_manifest[ii]
  im <- row$ImageName
  status <- row$DiseaseStatus
  patient <- row$PatientID

  message("\n============================================================")
  message("[", ii, "/", nrow(run_manifest), "] ", im, " | ", status)
  message("Ranks requested: ", paste(RANKS_TO_RUN, collapse = ", "))
  message("============================================================")

  section_dir <- file.path(NMF_DIR, status, im)
  dir.create(section_dir, recursive = TRUE, showWarnings = FALSE)

  section_result <- tryCatch({

    image_cells <- intersect(
      Cells(obj[[im]]),
      colnames(all_counts)
    )
    if (length(image_cells) == 0) {
      stop("No image spots found in Spatial counts.")
    }

    prep <- load_or_build_nmf_input(
      section_name = im,
      image_cells = image_cells,
      all_counts = all_counts
    )

    m <- prep$matrix

    message(
      "NMF input: ",
      nrow(m), " genes x ",
      ncol(m), " spots."
    )

    for (rank_k in RANKS_TO_RUN) {
      run_one_rank(
        m = m,
        rank_k = rank_k,
        section_name = im,
        section_dir = section_dir,
        seed_i = 20260904 + ii * 100 + rank_k
      )
    }

    combined <- combine_all_completed_ranks(
      section_name = im,
      section_dir = section_dir
    )

    rank_status <- rbindlist(
      lapply(ALL_RANKS, function(k) {
        f <- rank_checkpoint_file(section_dir, k)
        if (!file.exists(f)) {
          return(data.table(
            ImageName = im,
            DiseaseStatus = status,
            Rank = k,
            Completed = FALSE,
            RuntimeMinutes = NA_real_,
            Checkpoint = f
          ))
        }
        z <- readRDS(f)
        data.table(
          ImageName = im,
          DiseaseStatus = status,
          Rank = k,
          Completed = TRUE,
          RuntimeMinutes = z$RuntimeMinutes,
          Checkpoint = f
        )
      })
    )

    fwrite(
      rank_status,
      file.path(
        TABLE_DIR,
        paste0(im, "_rank_checkpoint_status.tsv")
      ),
      sep = "\t"
    )

    if (is.null(combined)) {
      return(list(
        qc = data.table(
          ImageName = im,
          PatientID = patient,
          DiseaseStatus = status,
          nImageSpots = length(image_cells),
          nGenesFinalNMF = prep$nGenesFinal,
          nCompletedRanks = sum(rank_status$Completed),
          CompletedAllRanks = FALSE,
          nPrograms = NA_integer_,
          FinalNMFOutput = NA_character_
        ),
        robust = data.table()
      ))
    }

    w <- combined$w
    h <- combined$h

    top50 <- program_top_genes(w, TOP_N_GENES)

    top50_long <- rbindlist(
      lapply(seq_len(ncol(top50)), function(j) {
        data.table(
          ImageName = im,
          DiseaseStatus = status,
          Program = colnames(top50)[j],
          RankWithinProgram = seq_len(nrow(top50)),
          Gene = top50[, j]
        )
      })
    )

    fwrite(
      top50_long,
      file.path(TABLE_DIR, paste0(im, "_NMF_program_top50.tsv")),
      sep = "\t"
    )

    robust_dt <- program_robustness_qc(
      top50,
      section_name = im,
      status = status
    )

    list(
      qc = data.table(
        ImageName = im,
        PatientID = patient,
        DiseaseStatus = status,
        nImageSpots = length(image_cells),
        nGenesFinalNMF = prep$nGenesFinal,
        nCompletedRanks = sum(rank_status$Completed),
        CompletedAllRanks = TRUE,
        nPrograms = ncol(w),
        nProgramsPassIntra35_QC = sum(
          robust_dt$PassIntra35_QC,
          na.rm = TRUE
        ),
        PropProgramsPassIntra35_QC = mean(
          robust_dt$PassIntra35_QC,
          na.rm = TRUE
        ),
        FinalNMFOutput = combined$final_file
      ),
      robust = robust_dt
    )

  }, error = function(e) {
    data.table(
      ImageName = im,
      PatientID = patient,
      DiseaseStatus = status,
      Error = conditionMessage(e)
    )
  })

  if (is.data.table(section_result) && "Error" %in% names(section_result)) {
    failure_rows[[im]] <- section_result
    message("[FAILED] ", section_result$Error)

    if (FAIL_FAST) {
      fwrite(
        rbindlist(failure_rows, fill = TRUE),
        file.path(TABLE_DIR, "M5_Bio_2_1_v6_failures.tsv"),
        sep = "\t"
      )
      stop("Stopping because FAIL_FAST=TRUE.")
    }
  } else {
    qc_rows[[im]] <- section_result$qc
    robust_rows[[im]] <- section_result$robust

    message(
      "[SECTION STATUS] completed ranks=",
      section_result$qc$nCompletedRanks,
      "/",
      length(ALL_RANKS),
      " | all complete=",
      section_result$qc$CompletedAllRanks
    )
  }

  gc()
}

qc_table <- if (length(qc_rows) > 0) {
  rbindlist(qc_rows, fill = TRUE)
} else data.table()

robust_table <- if (length(robust_rows) > 0) {
  rbindlist(robust_rows, fill = TRUE)
} else data.table()

failure_table <- if (length(failure_rows) > 0) {
  rbindlist(failure_rows, fill = TRUE)
} else data.table()

fwrite(
  qc_table,
  file.path(
    TABLE_DIR,
    paste0("M5_Bio_2_1_v6_", RUN_MODE, "_NMF_QC.tsv")
  ),
  sep = "\t"
)

fwrite(
  robust_table,
  file.path(
    TABLE_DIR,
    paste0("M5_Bio_2_1_v6_", RUN_MODE, "_program_robustness_QC.tsv")
  ),
  sep = "\t"
)

if (nrow(failure_table) > 0) {
  fwrite(
    failure_table,
    file.path(TABLE_DIR, "M5_Bio_2_1_v6_failures.tsv"),
    sep = "\t"
  )
}

report_file <- file.path(
  REPORT_DIR,
  paste0("M5_Bio_2_1_v6_", RUN_MODE, "_report.txt")
)

sink(report_file)

cat("M5-Bio.2.1 v6 — FULL-BATCH RESUMABLE PER-SECTION NMF\n")
cat("==========================================\n\n")

cat("Run mode: ", RUN_MODE, "\n", sep = "")
cat("Ranks requested this run: ", paste(RANKS_TO_RUN, collapse = ", "), "\n", sep = "")
cat("Formal ranks: ", paste(ALL_RANKS, collapse = ", "), "\n", sep = "")
cat("nrun: ", NRUN, "\n", sep = "")
cat("method: ", NMF_METHOD, "\n", sep = "")
cat("requested cores: ", N_CORES, "\n", sep = "")
cat("parallel option: ", get_parallel_option(), "\n\n", sep = "")

cat("Resume logic:\n")
cat("  - each completed section x rank is checkpointed immediately\n")
cat("  - existing checkpoints are skipped automatically\n")
cat("  - final *_nmf.RData is created after all ranks 2:11 exist\n\n")

cat("Section-level QC:\n")
print(qc_table)
cat("\n")

if (nrow(robust_table) > 0) {
  cat("Robustness QC for fully completed sections:\n")
  print(
    robust_table[
      ,
      .(
        nPrograms = .N,
        MedianSecondBestOverlap = median(
          SecondBestWithinSectionOverlap,
          na.rm = TRUE
        ),
        nPassIntra35 = sum(PassIntra35_QC, na.rm = TRUE),
        PropPassIntra35 = mean(PassIntra35_QC, na.rm = TRUE)
      ),
      by = .(ImageName, DiseaseStatus)
    ]
  )
  cat("\n")
}

if (nrow(failure_table) > 0) {
  cat("Failures:\n")
  print(failure_table)
  cat("\n")
}

cat("Interpretation boundary:\n")
cat("  MP discovery only; no SE5/SE7 information is used.\n")

sink()

message("\n[DONE]")
message("Report: ", report_file)
