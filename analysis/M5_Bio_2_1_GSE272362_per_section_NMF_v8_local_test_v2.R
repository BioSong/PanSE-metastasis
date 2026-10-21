#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.2.1 v8-local-test-v2 — GSE272362 parallel NMF architecture test
# Architecture:
#   - outer level: multiple section x rank tasks in parallel
#   - inner level: each NMF task uses 5 cores for nrun = 5
#
# Formal analysis parameters are unchanged:
#   ranks = 2:11
#   nrun = 5
#   method = snmf/r
#
# Local test target:
#   2 pilot sections x ranks 2:3 only
#   2 concurrent section x rank tasks
#   x 2 NMF cores per task
#   = up to 4 active NMF cores
#
# Purpose: validate cache -> worker -> NMF -> checkpoint -> combine -> QC/log flow.
#
# Resume logic:
#   - each completed section x rank is saved immediately
#   - existing checkpoints are skipped automatically
#   - the stable result directory is shared with v7, so old checkpoints can
#     be reused if copied to the same server path
#
# Required files in the existing local project structure:
#   ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/GSE272362/PDAC_Updated.rds
#   ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/GSE272362/manifest/GSE272362_spatial_manifest.tsv
#
# Required R packages:
#   Seurat, SeuratObject, Matrix, data.table, NMF, doParallel
# ==============================================================================

# Avoid hidden BLAS/OpenMP oversubscription inside each NMF worker.
Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  NUMEXPR_NUM_THREADS = "1"
)

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(NMF)
})

set.seed(20260904)

# ==============================================================================
# 0. Configuration
# ==============================================================================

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

# Completely isolated local-test output.
# It does NOT read/write the formal V4/V7/V8 checkpoint directory.
OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring",
  "M5_Bio_2_1_GSE272362_per_section_NMF_v8_local_test_v2"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
NMF_DIR <- file.path(OUT_DIR, "nmf_runs")
CACHE_DIR <- file.path(OUT_DIR, "nmf_input_cache")
TASK_LOG_DIR <- file.path(OUT_DIR, "task_logs")

for (d in c(TABLE_DIR, REPORT_DIR, NMF_DIR, CACHE_DIR, TASK_LOG_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

RUN_MODE <- "local_test"
TARGET_SECTIONS <- c(
  "IU_PDA_T1",
  "IU_PDA_HM10"
)

# For the architecture test, only ranks 2 and 3 are required.
# ALL_RANKS is also 2:3 so the test can exercise the final combine/QC step.
ALL_RANKS <- 2:3
RANKS_TO_RUN <- 2:3

NRUN <- 5L
NMF_METHOD <- "snmf/r"

# Parallel architecture.
N_CONCURRENT_TASKS <- 2L
N_CORES_PER_NMF_TASK <- 2L
TARGET_ACTIVE_NMF_CORES <- N_CONCURRENT_TASKS * N_CORES_PER_NMF_TASK

MEAN_EXPRESSION_THRESHOLD <- 0.4
TOP_N_GENES <- 50L
ROBUST_INTRA_MIN <- 35L

CACHE_PREPROCESSED_INPUT <- TRUE
OVERWRITE_EXISTING_RANKS <- FALSE

# Local test: allow independent tasks to finish so all worker/log behavior is visible.
STOP_AFTER_BATCH_IF_FAILURES <- TRUE

message("[CONFIG] BASE = ", BASE)
message("[CONFIG] INPUT_RDS = ", INPUT_RDS)
message("[CONFIG] MANIFEST_FILE = ", MANIFEST_FILE)
message("[CONFIG] OUT_DIR = ", OUT_DIR)
message("[CONFIG] RUN_MODE = ", RUN_MODE)
message("[CONFIG] RANKS_TO_RUN = ", paste(RANKS_TO_RUN, collapse = ", "))
message("[CONFIG] N_CONCURRENT_TASKS = ", N_CONCURRENT_TASKS)
message("[CONFIG] N_CORES_PER_NMF_TASK = ", N_CORES_PER_NMF_TASK)
message("[CONFIG] TARGET_ACTIVE_NMF_CORES = ", TARGET_ACTIVE_NMF_CORES)

if (!identical(RUN_MODE, "local_test")) {
  stop("Local test expects RUN_MODE = 'local_test'.")
}
if (!identical(as.integer(ALL_RANKS), as.integer(2:3))) {
  stop("Local test expects ALL_RANKS = 2:3.")
}
if (!identical(as.integer(RANKS_TO_RUN), as.integer(2:3))) {
  stop("Local test expects RANKS_TO_RUN = 2:3.")
}
if (!identical(TARGET_SECTIONS, c("IU_PDA_T1", "IU_PDA_HM10"))) {
  stop("Local test expects exactly IU_PDA_T1 and IU_PDA_HM10.")
}
if (NRUN != 5L) {
  stop("Local test keeps the formal NRUN = 5.")
}
if (N_CORES_PER_NMF_TASK > NRUN) {
  stop("N_CORES_PER_NMF_TASK should not exceed NRUN.")
}

detected_cores <- suppressWarnings(parallel::detectCores(logical = TRUE))
if (is.finite(detected_cores) &&
    TARGET_ACTIVE_NMF_CORES > detected_cores) {
  warning(
    "Requested active NMF cores (", TARGET_ACTIVE_NMF_CORES,
    ") exceed detected logical cores (", detected_cores, ")."
  )
}

# ==============================================================================
# 1. Generic helpers
# ==============================================================================

safe <- function(expr, default = NULL) {
  tryCatch(expr, error = function(e) default)
}

get_script_path <- function() {
  # Case 1: the script is run interactively with source(...).
  # source() records the current file path in a frame-level `ofile`.
  fr <- sys.frames()
  if (length(fr) > 0) {
    for (i in rev(seq_along(fr))) {
      ofile <- fr[[i]]$ofile
      if (!is.null(ofile) && length(ofile) == 1 && nzchar(ofile)) {
        return(
          normalizePath(
            ofile,
            mustWork = TRUE
          )
        )
      }
    }
  }

  # Case 2: the script is run non-interactively with Rscript.
  ca <- commandArgs(trailingOnly = FALSE)
  fa <- grep("^--file=", ca, value = TRUE)

  if (length(fa) > 0) {
    return(
      normalizePath(
        sub("^--file=", "", fa[1]),
        mustWork = TRUE
      )
    )
  }

  stop(
    "Could not determine current script path. ",
    "Run with source(<full_path>) or Rscript <script.R>."
  )
}

rank_checkpoint_file <- function(section_dir, rank_k) {
  file.path(
    section_dir,
    sprintf("rank_%02d_checkpoint.rds", rank_k)
  )
}

cache_file_for_section <- function(section_name) {
  file.path(
    CACHE_DIR,
    paste0(section_name, "_nmf_input_cache.rds")
  )
}

worker_log_file <- function(section_name, status, rank_k) {
  file.path(
    TASK_LOG_DIR,
    sprintf(
      "%s_%s_rank_%02d.log",
      status,
      section_name,
      rank_k
    )
  )
}

get_parallel_option <- function() {
  if (N_CORES_PER_NMF_TASK <= 1L) {
    return("-p")
  }
  if (!requireNamespace("doParallel", quietly = TRUE)) {
    stop(
      "Package 'doParallel' is required for inner NMF parallelization."
    )
  }
  paste0("p", N_CORES_PER_NMF_TASK)
}

# ==============================================================================
# 2. NMF preprocessing helpers
# ==============================================================================

get_spatial_counts <- function(obj) {
  x <- safe(
    SeuratObject::LayerData(
      obj,
      assay = "Spatial",
      layer = "counts"
    ),
    NULL
  )

  if (is.null(x)) {
    x <- safe(
      Seurat::GetAssayData(
        obj,
        assay = "Spatial",
        slot = "counts"
      ),
      NULL
    )
  }

  if (is.null(x)) {
    stop("Could not retrieve Spatial raw counts.")
  }

  x
}

preprocess_for_nmf <- function(counts) {
  lib <- Matrix::colSums(counts)

  keep_spot <- is.finite(lib) & lib > 0
  counts <- counts[, keep_spot, drop = FALSE]

  if (ncol(counts) < 20) {
    stop("Too few non-zero spots.")
  }

  keep_gene <- Matrix::rowSums(counts) > 0
  counts <- counts[keep_gene, , drop = FALSE]

  lib <- Matrix::colSums(counts)
  sf <- 1e6 / lib
  m_cpm <- counts %*% Matrix::Diagonal(x = sf)

  m_log <- as(m_cpm, "dgCMatrix")
  m_log@x <- log2(1 + (m_log@x / 10))

  mu <- Matrix::rowMeans(m_log)
  mu2 <- Matrix::rowMeans(m_log ^ 2)
  vv <- pmax(mu2 - mu^2, 0)

  keep <- is.finite(mu) &
    is.finite(vv) &
    vv > 0 &
    mu > MEAN_EXPRESSION_THRESHOLD

  m_log <- m_log[keep, , drop = FALSE]

  if (nrow(m_log) < 500) {
    stop(
      "Too few genes retained after preprocessing: ",
      nrow(m_log)
    )
  }

  m_dense <- as.matrix(m_log)

  m_centered <- sweep(
    m_dense,
    MARGIN = 1,
    STATS = rowMeans(m_dense),
    FUN = "-"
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

# ==============================================================================
# 3. Worker mode: one section x rank task
# ==============================================================================

run_worker <- function(section_name, status, rank_k, seed_i) {
  section_dir <- file.path(
    NMF_DIR,
    status,
    section_name
  )
  dir.create(
    section_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  ckpt <- rank_checkpoint_file(
    section_dir,
    rank_k
  )

  if (file.exists(ckpt) &&
      !OVERWRITE_EXISTING_RANKS) {
    message(
      "[SKIP] ",
      section_name,
      " rank ",
      rank_k,
      " already complete."
    )
    return(invisible(0L))
  }

  cache_file <- cache_file_for_section(
    section_name
  )

  if (!file.exists(cache_file)) {
    stop(
      "Missing preprocessed cache for section ",
      section_name,
      ": ",
      cache_file
    )
  }

  message(
    "[WORKER START] ",
    section_name,
    " | ",
    status,
    " | rank=",
    rank_k
  )

  prep <- readRDS(cache_file)
  m <- prep$matrix

  message(
    "NMF input: ",
    nrow(m),
    " genes x ",
    ncol(m),
    " spots."
  )

  message(
    "nrun=",
    NRUN,
    " | method=",
    NMF_METHOD,
    " | option=",
    get_parallel_option()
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
    section_name,
    ".",
    rank_k,
    ".",
    seq_len(rank_k)
  )

  colnames(W) <- prog_names
  rownames(H) <- prog_names

  runtime_min <- as.numeric(
    difftime(
      Sys.time(),
      t0,
      units = "mins"
    )
  )

  out <- list(
    Section = section_name,
    DiseaseStatus = status,
    Rank = rank_k,
    nrun = NRUN,
    Method = NMF_METHOD,
    RuntimeMinutes = runtime_min,
    w = W,
    h = H
  )

  tmp <- paste0(
    ckpt,
    ".tmp.",
    Sys.getpid()
  )

  saveRDS(
    out,
    tmp,
    compress = FALSE
  )

  if (file.exists(ckpt)) {
    unlink(ckpt)
  }

  if (!file.rename(tmp, ckpt)) {
    stop(
      "Could not finalize checkpoint: ",
      ckpt
    )
  }

  message(
    "[SAVED] ",
    section_name,
    " rank=",
    rank_k,
    " | runtime=",
    sprintf("%.2f", runtime_min),
    " min"
  )

  rm(res, W, H, m, prep)
  gc()

  invisible(0L)
}

# ==============================================================================
# 4. Post-NMF helpers
# ==============================================================================

combine_all_completed_ranks <- function(
    section_name,
    status
) {
  section_dir <- file.path(
    NMF_DIR,
    status,
    section_name
  )

  needed <- vapply(
    ALL_RANKS,
    function(k) {
      file.exists(
        rank_checkpoint_file(
          section_dir,
          k
        )
      )
    },
    logical(1)
  )

  if (!all(needed)) {
    return(NULL)
  }

  rank_objs <- lapply(
    ALL_RANKS,
    function(k) {
      readRDS(
        rank_checkpoint_file(
          section_dir,
          k
        )
      )
    }
  )

  w <- do.call(
    cbind,
    lapply(
      rank_objs,
      function(z) z$w
    )
  )

  h <- do.call(
    rbind,
    lapply(
      rank_objs,
      function(z) z$h
    )
  )

  if (!identical(colnames(w), rownames(h))) {
    stop(
      section_name,
      ": combined W/H program names do not match."
    )
  }

  if (ncol(w) != sum(ALL_RANKS)) {
    stop(
      section_name,
      ": unexpected total number of programs: ",
      ncol(w)
    )
  }

  final_file <- file.path(
    section_dir,
    paste0(
      section_name,
      "_nmf.RData"
    )
  )

  save(
    w,
    h,
    file = final_file
  )

  list(
    w = w,
    h = h,
    final_file = final_file
  )
}

program_top_genes <- function(
    w,
    top_n = 50L
) {
  apply(
    w,
    2,
    function(v) {
      names(
        sort(
          v,
          decreasing = TRUE
        )
      )[
        seq_len(
          min(
            top_n,
            length(v)
          )
        )
      ]
    }
  )
}

program_robustness_qc <- function(
    top_mat,
    section_name,
    status
) {
  if (is.null(dim(top_mat)) ||
      ncol(top_mat) < 2) {
    return(data.table())
  }

  ov <- apply(
    top_mat,
    2,
    function(g1) {
      apply(
        top_mat,
        2,
        function(g2) {
          length(
            intersect(
              g1,
              g2
            )
          )
        }
      )
    }
  )

  second_best <- apply(
    ov,
    2,
    function(x) {
      sx <- sort(
        x,
        decreasing = TRUE
      )
      if (length(sx) >= 2) {
        sx[2]
      } else {
        NA_real_
      }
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

# ==============================================================================
# 5. Parse execution mode
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) > 0 &&
    identical(args[1], "--worker")) {

  if (length(args) != 5) {
    stop(
      "Worker mode requires: ",
      "--worker <section> <status> <rank> <seed>"
    )
  }

  section_name <- args[2]
  status <- args[3]
  rank_k <- as.integer(args[4])
  seed_i <- as.integer(args[5])

  if (is.na(rank_k) ||
      !rank_k %in% ALL_RANKS) {
    stop("Invalid worker rank.")
  }

  if (!status %in% c("PT", "HM")) {
    stop("Invalid worker DiseaseStatus.")
  }

  run_worker(
    section_name = section_name,
    status = status,
    rank_k = rank_k,
    seed_i = seed_i
  )

  quit(
    save = "no",
    status = 0L
  )
}

# ==============================================================================
# 6. Master mode: package/input checks
# ==============================================================================

master_packages <- c(
  "Seurat",
  "SeuratObject",
  "Matrix",
  "data.table",
  "NMF",
  "doParallel"
)

missing_packages <- master_packages[
  !vapply(
    master_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  stop(
    "Missing R packages: ",
    paste(
      missing_packages,
      collapse = ", "
    )
  )
}

if (!file.exists(INPUT_RDS)) {
  stop(
    "Missing input object: ",
    INPUT_RDS
  )
}

if (!file.exists(MANIFEST_FILE)) {
  stop(
    "Missing manifest: ",
    MANIFEST_FILE
  )
}

SCRIPT_PATH <- get_script_path()

# ==============================================================================
# 7. Build analysis manifest
# ==============================================================================

manifest <- fread(
  MANIFEST_FILE
)

required_manifest_cols <- c(
  "ImageName",
  "PatientID",
  "DiseaseStatus",
  "nSpots"
)

missing_cols <- setdiff(
  required_manifest_cols,
  names(manifest)
)

if (length(missing_cols) > 0) {
  stop(
    "Manifest missing columns: ",
    paste(
      missing_cols,
      collapse = ", "
    )
  )
}

analysis_manifest <- manifest[
  DiseaseStatus %in% c(
    "PT",
    "HM"
  )
]

analysis_manifest[
  ,
  StatusOrder := match(
    DiseaseStatus,
    c("PT", "HM")
  )
]

setorder(
  analysis_manifest,
  StatusOrder,
  PatientID,
  ImageName
)

analysis_manifest[
  ,
  StatusOrder := NULL
]

run_manifest <- copy(
  analysis_manifest
)

if (!is.null(TARGET_SECTIONS)) {
  run_manifest <- run_manifest[
    ImageName %in% TARGET_SECTIONS
  ]

  if (nrow(run_manifest) == 0) {
    stop(
      "TARGET_SECTIONS matched no sections."
    )
  }
}

fwrite(
  run_manifest,
  file.path(
    TABLE_DIR,
    "M5_Bio_2_1_v8_local_test_v2_run_manifest.tsv"
  ),
  sep = "\t"
)

message(
  "[MASTER] Sections: ",
  nrow(run_manifest)
)

# ==============================================================================
# 8. Build/reuse preprocessed NMF input caches
# ==============================================================================

message(
  "[MASTER] Loading spatial object for cache preparation: ",
  INPUT_RDS
)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
})

obj <- readRDS(
  INPUT_RDS
)

if (!"Spatial" %in% Assays(obj)) {
  stop(
    "Spatial assay is absent."
  )
}

all_counts <- get_spatial_counts(
  obj
)

message(
  "[MASTER] Spatial counts: ",
  nrow(all_counts),
  " genes x ",
  ncol(all_counts),
  " spots."
)

cache_qc_rows <- vector(
  "list",
  nrow(run_manifest)
)

for (ii in seq_len(nrow(run_manifest))) {
  row <- run_manifest[ii]

  im <- row$ImageName
  status <- row$DiseaseStatus

  cache_file <- cache_file_for_section(
    im
  )

  message(
    "[CACHE ",
    ii,
    "/",
    nrow(run_manifest),
    "] ",
    im,
    " | ",
    status
  )

  if (CACHE_PREPROCESSED_INPUT &&
      file.exists(cache_file)) {

    prep <- readRDS(
      cache_file
    )

    message(
      "  [CACHE EXISTS] ",
      basename(cache_file)
    )

  } else {

    image_cells <- intersect(
      Cells(obj[[im]]),
      colnames(all_counts)
    )

    if (length(image_cells) == 0) {
      stop(
        "No image spots found for ",
        im
      )
    }

    counts <- all_counts[
      ,
      image_cells,
      drop = FALSE
    ]

    prep <- preprocess_for_nmf(
      counts
    )

    saveRDS(
      prep,
      cache_file,
      compress = FALSE
    )

    message(
      "  [CACHE SAVED] ",
      basename(cache_file)
    )

    rm(counts)
    gc()
  }

  cache_qc_rows[[ii]] <- data.table(
    ImageName = im,
    PatientID = row$PatientID,
    DiseaseStatus = status,
    nGenesFinalNMF = prep$nGenesFinal,
    nSpotsFinalNMF = ncol(prep$matrix),
    CacheFile = cache_file
  )

  rm(prep)
  gc()
}

cache_qc <- rbindlist(
  cache_qc_rows,
  fill = TRUE
)

fwrite(
  cache_qc,
  file.path(
    TABLE_DIR,
    "M5_Bio_2_1_v8_local_test_v2_cache_QC.tsv"
  ),
  sep = "\t"
)

# Free the large Seurat object before parallel NMF subprocesses are launched.
rm(
  obj,
  all_counts
)
gc()

# ==============================================================================
# 9. Build section x rank task table
# ==============================================================================

task_list <- vector(
  "list",
  nrow(run_manifest) * length(RANKS_TO_RUN)
)

kk <- 0L

# Rank-major order distributes concurrent tasks across different sections.
for (rank_k in RANKS_TO_RUN) {
  for (ii in seq_len(nrow(run_manifest))) {
    kk <- kk + 1L

    row <- run_manifest[ii]

    section_dir <- file.path(
      NMF_DIR,
      row$DiseaseStatus,
      row$ImageName
    )

    dir.create(
      section_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )

    ckpt <- rank_checkpoint_file(
      section_dir,
      rank_k
    )

    task_list[[kk]] <- data.table(
      TaskID = kk,
      ImageName = row$ImageName,
      PatientID = row$PatientID,
      DiseaseStatus = row$DiseaseStatus,
      Rank = rank_k,
      Seed = 20260904L + ii * 100L + rank_k,
      Checkpoint = ckpt,
      AlreadyComplete = file.exists(ckpt)
    )
  }
}

task_table <- rbindlist(
  task_list,
  fill = TRUE
)

fwrite(
  task_table,
  file.path(
    TABLE_DIR,
    "M5_Bio_2_1_v8_local_test_v2_task_manifest.tsv"
  ),
  sep = "\t"
)

tasks_to_run <- task_table[
  AlreadyComplete == FALSE |
    OVERWRITE_EXISTING_RANKS == TRUE
]

message(
  "[MASTER] Total section x rank tasks: ",
  nrow(task_table)
)

message(
  "[MASTER] Existing checkpoints skipped: ",
  sum(
    task_table$AlreadyComplete &
      !OVERWRITE_EXISTING_RANKS
  )
)

message(
  "[MASTER] Tasks to run now: ",
  nrow(tasks_to_run)
)

# ==============================================================================
# 10. Parallel launcher
# ==============================================================================

launch_one_task <- function(task_row) {
  im <- task_row$ImageName
  status <- task_row$DiseaseStatus
  rank_k <- task_row$Rank
  seed_i <- task_row$Seed

  log_file <- worker_log_file(
    im,
    status,
    rank_k
  )

  if (file.exists(log_file)) {
    unlink(log_file)
  }

  rscript_bin <- file.path(
    R.home("bin"),
    "Rscript"
  )

  cmd_args <- c(
    SCRIPT_PATH,
    "--worker",
    im,
    status,
    as.character(rank_k),
    as.character(seed_i)
  )

  t0 <- Sys.time()

  exit_status <- system2(
    command = rscript_bin,
    args = cmd_args,
    stdout = log_file,
    stderr = log_file,
    wait = TRUE
  )

  elapsed_min <- as.numeric(
    difftime(
      Sys.time(),
      t0,
      units = "mins"
    )
  )

  data.table(
    TaskID = task_row$TaskID,
    ImageName = im,
    PatientID = task_row$PatientID,
    DiseaseStatus = status,
    Rank = rank_k,
    ExitStatus = as.integer(exit_status),
    ElapsedMinutes = elapsed_min,
    CheckpointExists = file.exists(
      task_row$Checkpoint
    ),
    LogFile = log_file
  )
}

if (nrow(tasks_to_run) > 0) {

  message(
    "[MASTER] Launching ",
    N_CONCURRENT_TASKS,
    " concurrent tasks x ",
    N_CORES_PER_NMF_TASK,
    " NMF cores/task."
  )

  message(
    "[MASTER] Target active NMF cores = ",
    TARGET_ACTIVE_NMF_CORES
  )

  # Linux/CentOS dynamic scheduling.
  launch_results <- parallel::mclapply(
    X = seq_len(nrow(tasks_to_run)),
    FUN = function(j) {
      launch_one_task(
        tasks_to_run[j]
      )
    },
    mc.cores = N_CONCURRENT_TASKS,
    mc.preschedule = FALSE
  )

  task_results <- rbindlist(
    launch_results,
    fill = TRUE
  )

} else {

  task_results <- data.table(
    TaskID = integer(),
    ImageName = character(),
    PatientID = character(),
    DiseaseStatus = character(),
    Rank = integer(),
    ExitStatus = integer(),
    ElapsedMinutes = numeric(),
    CheckpointExists = logical(),
    LogFile = character()
  )
}

fwrite(
  task_results,
  file.path(
    TABLE_DIR,
    "M5_Bio_2_1_v8_local_test_v2_task_results.tsv"
  ),
  sep = "\t"
)

failed_tasks <- task_results[
  ExitStatus != 0L |
    CheckpointExists == FALSE
]

if (nrow(failed_tasks) > 0) {
  fwrite(
    failed_tasks,
    file.path(
      TABLE_DIR,
      "M5_Bio_2_1_v8_local_test_v2_failed_tasks.tsv"
    ),
    sep = "\t"
  )

  message(
    "[MASTER] Failed tasks: ",
    nrow(failed_tasks)
  )
}

# ==============================================================================
# 11. Combine ranks and generate section-level QC
# ==============================================================================

qc_rows <- list()
robust_rows <- list()

for (ii in seq_len(nrow(run_manifest))) {
  row <- run_manifest[ii]

  im <- row$ImageName
  status <- row$DiseaseStatus
  patient <- row$PatientID

  section_dir <- file.path(
    NMF_DIR,
    status,
    im
  )

  rank_status <- rbindlist(
    lapply(
      ALL_RANKS,
      function(k) {
        f <- rank_checkpoint_file(
          section_dir,
          k
        )

        if (!file.exists(f)) {
          return(
            data.table(
              ImageName = im,
              DiseaseStatus = status,
              Rank = k,
              Completed = FALSE,
              RuntimeMinutes = NA_real_,
              Checkpoint = f
            )
          )
        }

        z <- readRDS(
          f
        )

        data.table(
          ImageName = im,
          DiseaseStatus = status,
          Rank = k,
          Completed = TRUE,
          RuntimeMinutes = z$RuntimeMinutes,
          Checkpoint = f
        )
      }
    )
  )

  fwrite(
    rank_status,
    file.path(
      TABLE_DIR,
      paste0(
        im,
        "_rank_checkpoint_status.tsv"
      )
    ),
    sep = "\t"
  )

  cache_file <- cache_file_for_section(
    im
  )

  prep <- readRDS(
    cache_file
  )

  combined <- combine_all_completed_ranks(
    section_name = im,
    status = status
  )

  if (is.null(combined)) {
    qc_rows[[im]] <- data.table(
      ImageName = im,
      PatientID = patient,
      DiseaseStatus = status,
      nImageSpots = ncol(prep$matrix),
      nGenesFinalNMF = prep$nGenesFinal,
      nCompletedRanks = sum(rank_status$Completed),
      CompletedAllRanks = FALSE,
      nPrograms = NA_integer_,
      nProgramsPassIntra35_QC = NA_integer_,
      PropProgramsPassIntra35_QC = NA_real_,
      FinalNMFOutput = NA_character_
    )

    rm(prep)
    gc()
    next
  }

  w <- combined$w
  h <- combined$h

  top50 <- program_top_genes(
    w,
    TOP_N_GENES
  )

  top50_long <- rbindlist(
    lapply(
      seq_len(ncol(top50)),
      function(j) {
        data.table(
          ImageName = im,
          DiseaseStatus = status,
          Program = colnames(top50)[j],
          RankWithinProgram = seq_len(nrow(top50)),
          Gene = top50[, j]
        )
      }
    )
  )

  fwrite(
    top50_long,
    file.path(
      TABLE_DIR,
      paste0(
        im,
        "_NMF_program_top50.tsv"
      )
    ),
    sep = "\t"
  )

  robust_dt <- program_robustness_qc(
    top_mat = top50,
    section_name = im,
    status = status
  )

  qc_rows[[im]] <- data.table(
    ImageName = im,
    PatientID = patient,
    DiseaseStatus = status,
    nImageSpots = ncol(prep$matrix),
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
  )

  robust_rows[[im]] <- robust_dt

  message(
    "[SECTION STATUS] ",
    im,
    " | completed ranks=",
    sum(rank_status$Completed),
    "/",
    length(ALL_RANKS),
    " | all complete=TRUE"
  )

  rm(
    prep,
    w,
    h,
    top50,
    top50_long,
    robust_dt,
    combined
  )
  gc()
}

qc_table <- if (length(qc_rows) > 0) {
  rbindlist(
    qc_rows,
    fill = TRUE
  )
} else {
  data.table()
}

robust_table <- if (length(robust_rows) > 0) {
  rbindlist(
    robust_rows,
    fill = TRUE
  )
} else {
  data.table()
}

fwrite(
  qc_table,
  file.path(
    TABLE_DIR,
    "M5_Bio_2_1_v8_local_test_v2_NMF_QC.tsv"
  ),
  sep = "\t"
)

fwrite(
  robust_table,
  file.path(
    TABLE_DIR,
    "M5_Bio_2_1_v8_local_test_v2_program_robustness_QC.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 12. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_2_1_v8_local_test_v2_report.txt"
)

sink(
  report_file
)

cat(
  "M5-Bio.2.1 v8 — LOCAL PARALLEL ARCHITECTURE TEST v2\n"
)
cat(
  "================================================\n\n"
)

cat(
  "BASE: ",
  BASE,
  "\n",
  sep = ""
)

cat(
  "Sections: ",
  nrow(run_manifest),
  "\n",
  sep = ""
)

cat(
  "Formal ranks: ",
  paste(
    ALL_RANKS,
    collapse = ", "
  ),
  "\n",
  sep = ""
)

cat(
  "nrun: ",
  NRUN,
  "\n",
  sep = ""
)

cat(
  "method: ",
  NMF_METHOD,
  "\n",
  sep = ""
)

cat(
  "Concurrent section x rank tasks: ",
  N_CONCURRENT_TASKS,
  "\n",
  sep = ""
)

cat(
  "NMF cores per task: ",
  N_CORES_PER_NMF_TASK,
  "\n",
  sep = ""
)

cat(
  "Target active NMF cores: ",
  TARGET_ACTIVE_NMF_CORES,
  "\n\n",
  sep = ""
)

cat(
  "Total section x rank tasks: ",
  nrow(task_table),
  "\n",
  sep = ""
)

cat(
  "Existing checkpoints skipped: ",
  sum(
    task_table$AlreadyComplete &
      !OVERWRITE_EXISTING_RANKS
  ),
  "\n",
  sep = ""
)

cat(
  "Tasks launched this run: ",
  nrow(tasks_to_run),
  "\n",
  sep = ""
)

cat(
  "Failed launched tasks: ",
  nrow(failed_tasks),
  "\n\n",
  sep = ""
)

cat(
  "Section-level QC:\n"
)
print(
  qc_table
)
cat(
  "\n"
)

if (nrow(robust_table) > 0) {
  cat(
    "Robustness QC for fully completed sections:\n"
  )

  print(
    robust_table[
      ,
      .(
        nPrograms = .N,
        MedianSecondBestOverlap = median(
          SecondBestWithinSectionOverlap,
          na.rm = TRUE
        ),
        nPassIntra35 = sum(
          PassIntra35_QC,
          na.rm = TRUE
        ),
        PropPassIntra35 = mean(
          PassIntra35_QC,
          na.rm = TRUE
        )
      ),
      by = .(
        ImageName,
        DiseaseStatus
      )
    ]
  )

  cat(
    "\n"
  )
}

if (nrow(failed_tasks) > 0) {
  cat(
    "Failed tasks:\n"
  )
  print(
    failed_tasks
  )
  cat(
    "\n"
  )
}

cat(
  "Interpretation boundary:\n"
)
cat(
  "  MP discovery only; no SE5/SE7 information is used.\n"
)

sink()

message(
  "\n[DONE]"
)
message(
  "Report: ",
  report_file
)

if (nrow(failed_tasks) > 0 &&
    STOP_AFTER_BATCH_IF_FAILURES) {
  stop(
    "One or more section x rank tasks failed. ",
    "Other tasks were allowed to finish. ",
    "Review failed_tasks.tsv and task logs, then rerun the same script; ",
    "completed checkpoints will be skipped."
  )
}
