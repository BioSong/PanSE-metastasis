#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.2.1 — GSE272362 per-section spatial NMF pilot
#
# PURPOSE
# -------
# Start Stage II / Angle 4 (Spatial MP discovery).
#
# This script:
#   1) reads the already-standardized GSE272362 manifest;
#   2) selects PT and HM sections only;
#   3) extracts Spatial raw counts section-by-section;
#   4) applies the Greenwald-style preprocessing used as the upstream basis for
#      the Cancer Cell spatial-MP framework:
#         CPM -> log2(1 + CPM/10)
#         remove zero-variance genes
#         retain genes with mean expression > 0.4
#         gene-wise centering
#         negative values -> 0
#   5) runs NMF independently for ranks 2:11, nrun=5, method="snmf/r";
#   6) combines the best basis/coef matrices across ranks into:
#         w = genes x programs
#         h = programs x spots
#      and saves *_nmf.RData files compatible with the downstream
#      Visium_NMF_MP.R logic;
#   7) audits top-50 program recurrence within each section.
#
# IMPORTANT
# ---------
# - This is MP discovery only.
# - No SE5/SE7 information is used.
# - PT and HM remain separate biological sites.
# - No MP annotation, PT-HM correspondence, pathway analysis, RCTD analysis,
#   regional enrichment, or SE-MP association is performed here.
#
# DEFAULT RUN MODE
# ----------------
# RUN_MODE = "pilot"
#   -> runs one PT section + one HM section to validate runtime/memory/output.
#
# After the pilot is reviewed, change:
# RUN_MODE = "all"
#   -> runs all 10 PT + 12 HM sections.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(NMF)
})

set.seed(20260903)

# ==============================================================================
# 0. Configuration
# ==============================================================================

BASE <- "./SE_metastasis"

INPUT_RDS <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362",
  "PDAC_Updated.rds"
)

MANIFEST_FILE <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362",
  "manifest",
  "GSE272362_spatial_manifest.tsv"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring",
  "M5_Bio_2_1_GSE272362_per_section_NMF"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
NMF_DIR    <- file.path(OUT_DIR, "nmf_runs")

for (d in c(TABLE_DIR, REPORT_DIR, NMF_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# "pilot" = one PT + one HM
# "all"   = all PT + HM sections
RUN_MODE <- "pilot"

# NMF framework
RANKS      <- 2:11
NRUN       <- 5
NMF_METHOD <- "snmf/r"

# Greenwald-style preprocessing
MEAN_EXPRESSION_THRESHOLD <- 0.4

# Cancer Cell downstream program definition
TOP_N_GENES <- 50

# Cancer Cell robust-program threshold; here used for QC only.
# Formal filtering is performed in the next Angle-4 script.
ROBUST_INTRA_MIN <- 35

# Do not save dense preprocessed matrices by default; they are reconstructable.
SAVE_PREPROCESSED_INPUT <- FALSE

# Fail rather than silently continuing if a selected section cannot complete.
FAIL_FAST <- TRUE

# ==============================================================================
# 1. Helpers
# ==============================================================================

safe <- function(expr, default = NULL) {
  tryCatch(expr, error = function(e) default)
}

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

  # Remove zero-library spots.
  lib <- Matrix::colSums(counts)
  keep_spot <- is.finite(lib) & lib > 0
  counts <- counts[, keep_spot, drop = FALSE]

  if (ncol(counts) < 20) {
    stop("Too few non-zero spots after library-size filtering.")
  }

  # Remove genes absent in the current section.
  keep_gene <- Matrix::rowSums(counts) > 0
  counts <- counts[keep_gene, , drop = FALSE]

  # CPM normalization while preserving sparsity.
  lib <- Matrix::colSums(counts)
  sf <- 1e6 / lib

  m_cpm <- counts %*% Matrix::Diagonal(x = sf)

  # log2(1 + CPM/10), preserving sparse zero structure.
  m_log <- as(m_cpm, "dgCMatrix")
  m_log@x <- log2(1 + (m_log@x / 10))

  # Gene-wise mean and variance without densifying first.
  mu  <- Matrix::rowMeans(m_log)
  mu2 <- Matrix::rowMeans(m_log ^ 2)
  vv  <- pmax(mu2 - mu^2, 0)

  keep <- is.finite(mu) &
    is.finite(vv) &
    vv > 0 &
    mu > MEAN_EXPRESSION_THRESHOLD

  m_log <- m_log[keep, , drop = FALSE]
  mu <- mu[keep]

  if (nrow(m_log) < 500) {
    stop(
      "Only ", nrow(m_log),
      " genes retained after NMF preprocessing; expected substantially more."
    )
  }

  # NMF package expects a conventional non-negative matrix.
  # Densify only after strong gene filtering.
  m_dense <- as.matrix(m_log)

  # Gene-wise centering.
  m_centered <- sweep(
    m_dense,
    MARGIN = 1,
    STATS = rowMeans(m_dense),
    FUN = "-"
  )

  # NMF requires non-negative input.
  m_centered[m_centered < 0] <- 0

  # Remove any gene that became identically zero after centering/truncation.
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

extract_nmf_matrices <- function(res, section_name) {

  fit_list <- NULL

  if ("fit" %in% slotNames(res)) {
    fit_list <- res@fit
  }

  if (is.null(fit_list)) {
    fit_list <- safe(res$fit, NULL)
  }

  if (is.null(fit_list) || length(fit_list) == 0) {
    stop("Could not extract per-rank NMF fits from NMF result.")
  }

  W_list <- list()
  H_list <- list()

  for (nm in names(fit_list)) {

    fit <- fit_list[[nm]]

    W <- NMF::basis(fit)
    H <- NMF::coef(fit)

    rank_k <- ncol(W)

    prog_names <- paste0(
      section_name,
      ".",
      rank_k,
      ".",
      seq_len(rank_k)
    )

    colnames(W) <- prog_names
    rownames(H) <- prog_names

    W_list[[nm]] <- W
    H_list[[nm]] <- H
  }

  w <- do.call(cbind, W_list)
  h <- do.call(rbind, H_list)

  if (!identical(colnames(w), rownames(h))) {
    stop("Program names in W and H do not match.")
  }

  list(w = w, h = h)
}

program_top_genes <- function(w, top_n = 50L) {

  apply(
    w,
    2,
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
    top_mat,
    2,
    function(g1) {
      apply(
        top_mat,
        2,
        function(g2) length(intersect(g1, g2))
      )
    }
  )

  second_best <- apply(
    ov,
    2,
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

# ==============================================================================
# 2. Input checks
# ==============================================================================

if (!file.exists(INPUT_RDS)) {
  stop("Missing input object: ", INPUT_RDS)
}

if (!file.exists(MANIFEST_FILE)) {
  stop(
    "Missing standardized manifest: ",
    MANIFEST_FILE,
    "\nRun the previously frozen GSE272362 manifest step first."
  )
}

manifest <- fread(MANIFEST_FILE)

required_manifest_cols <- c(
  "ImageName",
  "PatientID",
  "DiseaseStatus",
  "nSpots"
)

missing_cols <- setdiff(required_manifest_cols, names(manifest))
if (length(missing_cols) > 0) {
  stop(
    "Manifest missing columns: ",
    paste(missing_cols, collapse = ", ")
  )
}

analysis_manifest <- manifest[
  DiseaseStatus %in% c("PT", "HM")
]

if (analysis_manifest[, sum(DiseaseStatus == "PT")] != 10) {
  warning(
    "Expected 10 PT sections; observed ",
    analysis_manifest[, sum(DiseaseStatus == "PT")]
  )
}

if (analysis_manifest[, sum(DiseaseStatus == "HM")] != 12) {
  warning(
    "Expected 12 HM sections; observed ",
    analysis_manifest[, sum(DiseaseStatus == "HM")]
  )
}

# data.table::setorder() only accepts column names, not expressions such as
# factor(DiseaseStatus, ...). Create an explicit temporary ordering column.
analysis_manifest[, StatusOrder := match(DiseaseStatus, c("PT", "HM"))]

setorder(
  analysis_manifest,
  StatusOrder,
  PatientID,
  ImageName
)

analysis_manifest[, StatusOrder := NULL]

if (RUN_MODE == "pilot") {

  pilot_pt <- analysis_manifest[
    DiseaseStatus == "PT"
  ][1]

  pilot_hm <- analysis_manifest[
    DiseaseStatus == "HM"
  ][1]

  run_manifest <- rbindlist(
    list(pilot_pt, pilot_hm),
    use.names = TRUE,
    fill = TRUE
  )

} else if (RUN_MODE == "all") {

  run_manifest <- copy(analysis_manifest)

} else {

  stop("RUN_MODE must be 'pilot' or 'all'.")
}

fwrite(
  run_manifest,
  file.path(
    TABLE_DIR,
    paste0("M5_Bio_2_1_", RUN_MODE, "_run_manifest.tsv")
  ),
  sep = "\t"
)

# ==============================================================================
# 3. Load object and counts once
# ==============================================================================

message("Loading object: ", INPUT_RDS)
t_load <- Sys.time()

obj <- readRDS(INPUT_RDS)

message(
  "Loaded in ",
  sprintf(
    "%.2f",
    as.numeric(difftime(Sys.time(), t_load, units = "mins"))
  ),
  " minutes."
)

if (!"Spatial" %in% Assays(obj)) {
  stop("Spatial assay is absent.")
}

all_counts <- get_spatial_counts(obj)

message(
  "Spatial counts: ",
  nrow(all_counts),
  " genes x ",
  ncol(all_counts),
  " spots."
)

# ==============================================================================
# 4. Per-section preprocessing + NMF
# ==============================================================================

qc_rows <- list()
robust_rows <- list()
fail_rows <- list()

for (ii in seq_len(nrow(run_manifest))) {

  row <- run_manifest[ii]

  im <- row$ImageName
  status <- row$DiseaseStatus
  patient <- row$PatientID

  message("\n============================================================")
  message(
    "[", ii, "/", nrow(run_manifest), "] ",
    im, " | ", patient, " | ", status
  )
  message("============================================================")

  t0 <- Sys.time()

  section_result <- tryCatch({

    image_cells <- intersect(
      Cells(obj[[im]]),
      colnames(all_counts)
    )

    if (length(image_cells) == 0) {
      stop("No image spots found in Spatial counts.")
    }

    counts <- all_counts[, image_cells, drop = FALSE]

    prep <- preprocess_for_nmf(counts)
    m <- prep$matrix

    message(
      "NMF input: ",
      nrow(m), " genes x ",
      ncol(m), " spots."
    )

    if (SAVE_PREPROCESSED_INPUT) {
      input_dir <- file.path(NMF_DIR, status, "preprocessed_inputs")
      dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
      saveRDS(
        m,
        file.path(input_dir, paste0(im, "_nmf_input.rds")),
        compress = FALSE
      )
    }

    # Deterministic section-specific RNG seed.
    set.seed(20260903 + ii)

    message(
      "Running NMF ranks ",
      min(RANKS), ":", max(RANKS),
      "; nrun=", NRUN,
      "; method=", NMF_METHOD
    )

    res <- NMF::nmf(
      x = m,
      rank = RANKS,
      nrun = NRUN,
      method = NMF_METHOD,
      .opt = list(
        debug = FALSE,
        parallel = FALSE,
        shared.memory = FALSE,
        verbose = TRUE
      )
    )

    wh <- extract_nmf_matrices(
      res,
      section_name = im
    )

    w <- wh$w
    h <- wh$h

    expected_programs <- sum(RANKS)

    if (ncol(w) != expected_programs) {
      stop(
        "Expected ", expected_programs,
        " programs across ranks; observed ",
        ncol(w)
      )
    }

    out_status_dir <- file.path(NMF_DIR, status)
    dir.create(
      out_status_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )

    nmf_out <- file.path(
      out_status_dir,
      paste0(im, "_nmf.RData")
    )

    # Save exactly the objects expected by the downstream Cancer Cell-style code.
    save(w, h, file = nmf_out)

    top50 <- program_top_genes(
      w,
      top_n = TOP_N_GENES
    )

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
      file.path(
        TABLE_DIR,
        paste0(im, "_NMF_program_top50.tsv")
      ),
      sep = "\t"
    )

    robust_dt <- program_robustness_qc(
      top50,
      section_name = im,
      status = status
    )

    runtime_min <- as.numeric(
      difftime(Sys.time(), t0, units = "mins")
    )

    qc <- data.table(
      ImageName = im,
      PatientID = patient,
      DiseaseStatus = status,
      nManifestSpots = row$nSpots,
      nImageSpots = length(image_cells),
      nInputSpots = prep$nInputSpots,
      nDetectedGenes = prep$nDetectedGenes,
      nGenesAfterMeanVarFilter = prep$nGenesAfterMeanVarFilter,
      nGenesFinalNMF = prep$nGenesFinal,
      MedianLibrarySize = prep$medianLibrarySize,
      MinLibrarySize = prep$minLibrarySize,
      MaxLibrarySize = prep$maxLibrarySize,
      RankMin = min(RANKS),
      RankMax = max(RANKS),
      nRanks = length(RANKS),
      nrun = NRUN,
      Method = NMF_METHOD,
      nPrograms = ncol(w),
      nProgramsPassIntra35_QC = sum(
        robust_dt$PassIntra35_QC,
        na.rm = TRUE
      ),
      PropProgramsPassIntra35_QC = mean(
        robust_dt$PassIntra35_QC,
        na.rm = TRUE
      ),
      RuntimeMinutes = runtime_min,
      NMFOutput = nmf_out
    )

    list(
      qc = qc,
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

  if (
    is.data.table(section_result) &&
    "Error" %in% names(section_result)
  ) {

    fail_rows[[im]] <- section_result
    message("[FAILED] ", section_result$Error)

    if (FAIL_FAST) {
      fwrite(
        rbindlist(fail_rows, fill = TRUE),
        file.path(TABLE_DIR, "M5_Bio_2_1_failures.tsv"),
        sep = "\t"
      )
      stop("Stopping because FAIL_FAST=TRUE.")
    }

  } else {

    qc_rows[[im]] <- section_result$qc
    robust_rows[[im]] <- section_result$robust

    message(
      "[OK] ",
      im,
      " | programs=",
      section_result$qc$nPrograms,
      " | intra35 pass=",
      section_result$qc$nProgramsPassIntra35_QC,
      "/",
      section_result$qc$nPrograms
    )
  }

  gc()
}

# ==============================================================================
# 5. Outputs
# ==============================================================================

qc_table <- if (length(qc_rows) > 0) {
  rbindlist(qc_rows, fill = TRUE)
} else {
  data.table()
}

robust_table <- if (length(robust_rows) > 0) {
  rbindlist(robust_rows, fill = TRUE)
} else {
  data.table()
}

failure_table <- if (length(fail_rows) > 0) {
  rbindlist(fail_rows, fill = TRUE)
} else {
  data.table()
}

fwrite(
  qc_table,
  file.path(
    TABLE_DIR,
    paste0("M5_Bio_2_1_", RUN_MODE, "_NMF_QC.tsv")
  ),
  sep = "\t"
)

fwrite(
  robust_table,
  file.path(
    TABLE_DIR,
    paste0("M5_Bio_2_1_", RUN_MODE, "_program_robustness_QC.tsv")
  ),
  sep = "\t"
)

if (nrow(failure_table) > 0) {
  fwrite(
    failure_table,
    file.path(TABLE_DIR, "M5_Bio_2_1_failures.tsv"),
    sep = "\t"
  )
}

# ==============================================================================
# 6. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  paste0("M5_Bio_2_1_", RUN_MODE, "_report.txt")
)

sink(report_file)

cat("M5-Bio.2.1 — GSE272362 PER-SECTION SPATIAL NMF\n")
cat("================================================\n\n")

cat("RUN MODE\n")
cat("  ", RUN_MODE, "\n\n", sep = "")

cat("BIOLOGICAL SCOPE\n")
cat(
  "  Angle 4: independent spatial MP discovery.\n",
  "  No SE5/SE7 information was used.\n",
  "  PT and HM were processed as separate section sets.\n\n",
  sep = ""
)

cat("INPUT\n")
cat("  Object: ", INPUT_RDS, "\n", sep = "")
cat("  Manifest: ", MANIFEST_FILE, "\n\n", sep = "")

cat("PREPROCESSING\n")
cat("  raw Spatial counts\n")
cat("  -> CPM\n")
cat("  -> log2(1 + CPM/10)\n")
cat("  -> zero-variance removal\n")
cat(
  "  -> row mean > ",
  MEAN_EXPRESSION_THRESHOLD,
  "\n",
  sep = ""
)
cat("  -> gene-wise centering\n")
cat("  -> negative values set to zero\n\n")

cat("NMF\n")
cat(
  "  ranks: ",
  paste(range(RANKS), collapse = ":"),
  "\n",
  sep = ""
)
cat("  nrun: ", NRUN, "\n", sep = "")
cat("  method: ", NMF_METHOD, "\n", sep = "")
cat(
  "  expected programs per section: ",
  sum(RANKS),
  "\n\n",
  sep = ""
)

cat("SECTION-LEVEL QC\n")
print(qc_table)
cat("\n")

cat("WITHIN-SECTION TOP50 RECURRENCE QC\n")
if (nrow(robust_table) > 0) {
  robust_summary <- robust_table[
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
  print(robust_summary)
} else {
  cat("  No robustness table produced.\n")
}
cat("\n")

if (nrow(failure_table) > 0) {
  cat("FAILURES\n")
  print(failure_table)
  cat("\n")
}

cat("INTERPRETATION BOUNDARY\n")
cat(
  "  This step establishes whether the published-style per-section NMF\n",
  "  machinery runs stably on GSE272362. It does not yet define recurrent\n",
  "  PT or HM metaprograms. Formal robust-program filtering and recurrent\n",
  "  MP clustering are the next Angle-4 step.\n",
  sep = ""
)

sink()

if (requireNamespace("sessioninfo", quietly = TRUE)) {
  writeLines(
    capture.output(sessioninfo::session_info()),
    file.path(REPORT_DIR, "session_info.txt")
  )
} else {
  writeLines(
    capture.output(sessionInfo()),
    file.path(REPORT_DIR, "session_info.txt")
  )
}

message("\n[DONE]")
message("Report: ", report_file)
message(
  "QC: ",
  file.path(
    TABLE_DIR,
    paste0("M5_Bio_2_1_", RUN_MODE, "_NMF_QC.tsv")
  )
)
