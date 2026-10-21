#!/usr/bin/env Rscript

# ==============================================================================
# VERSION: 2026-09-03-v3
# M6.8A — GSE294385 site-matched MP annotation for SE-centered analysis
#
# PURPOSE
#   Build the biological annotation layer required for formal M6.8.
#
#   Primary CRC sections:
#       score with author-defined CRC_* MPs
#
#   Liver paired Micro+Macro sections:
#       score with author-defined CLiM_* MPs
#
#   Each spot is assigned to its highest-scoring MP following the paper's
#   spatial-MP annotation logic. SE5 / SE7 are then attached to the same spots,
#   but NO MP-SE association analysis is performed in this module.
#
# BIOLOGICAL BOUNDARY
#   - SE remains the research object.
#   - MPs are supporting biological annotations only.
#   - Micro is NOT assumed to be a linear early state of Macro.
#   - NO MP Micro-vs-Macro testing.
#   - NO MP abundance screening.
#   - NO MP-SE correlation testing.
#   - NO new MP definition or selection.
#
# COHORT
#   1) all 12 paired liver Micro+Macro sections (10 patients);
#   2) primary CRC sections only from patients who also have paired liver
#      Micro+Macro sections (expected 8 sections from 5 patients).
#
# SCORING
#   - raw counts -> log2(CPM + 1), slide-wise;
#   - sparse-safe reproduction of scalop::sigScores default scoring logic;
#   - spots assigned to the MP with the highest score;
#   - top1-top2 score margin retained only as annotation QC.
#
# INPUTS
#   standardized expression / metadata / coordinates
#   M6.4 SE recovery objects
#   M6.8 CRC-CLiM MP correspondence gene-set table
#
# OUTPUT
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_8A_site_matched_MP_annotation/
#       objects/
#         <SampleID>_SE_MP_context.rds
#       tables/
#         M6_8A_analysis_cohort.tsv
#         M6_8A_MP_annotation_audit.tsv
#         M6_8A_MP_assignment_QC.tsv
#       reports/
#         M6_8A_site_matched_MP_annotation_report.txt
#
# NOTE
#   No plot is intentionally produced here. This is a frozen preparation/QC
#   module for the later SE-conditioned spatial architecture analysis.
# ==============================================================================

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
})

options(stringsAsFactors = FALSE, width = 260)

set.seed(20260903)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

STD_ROOT <- file.path(
  BASE, "data", "standardized", "02_MicroMacro",
  "GSE294385_CRC_MicroMacro_Visium"
)

EXPR_DIR <- file.path(
  STD_ROOT, "expression"
)

SPOT_META_FILE <- file.path(
  STD_ROOT, "metadata",
  "M6_1_spot_metadata_after_qc.tsv.gz"
)

HIERARCHY_FILE <- file.path(
  STD_ROOT, "metadata",
  "M6_2_sample_hierarchy.tsv"
)

COORD_FILE <- file.path(
  STD_ROOT, "metadata",
  "M6_3_spatial_coordinates.tsv.gz"
)

M64_OBJ_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_4_SE_recovery_landscape", "objects"
)

MP_GENESET_FILE <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_8_CRC_CLiM_MP_correspondence", "tables",
  "M6_8_CRC_CLiM_MP_gene_sets.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_8A_site_matched_MP_annotation"
)

OBJ_DIR <- file.path(OUT_DIR, "objects")
TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(OBJ_DIR, TABLE_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

for (f in c(
  SPOT_META_FILE,
  HIERARCHY_FILE,
  COORD_FILE,
  MP_GENESET_FILE
)) {
  if (!file.exists(f)) {
    stop("Missing required input: ", f)
  }
}

if (!dir.exists(EXPR_DIR)) {
  stop("Missing expression directory: ", EXPR_DIR)
}

if (!dir.exists(M64_OBJ_DIR)) {
  stop("Missing M6.4 object directory: ", M64_OBJ_DIR)
}

# ------------------------------------------------------------------------------
# 1. Package guard
# ------------------------------------------------------------------------------

if (!requireNamespace("scalop", quietly = TRUE)) {
  stop(
    "Package 'scalop' is required because the Cancer Cell paper used ",
    "scalop to score spatial MPs and assigned each spot to its highest-scoring MP.\n",
    "Install a working scalop package in this R environment, then rerun."
  )
}

SCALOP_VERSION <- as.character(
  utils::packageVersion("scalop")
)

# ------------------------------------------------------------------------------
# 2. Frozen definitions
# ------------------------------------------------------------------------------

SE_FOCAL <- c("SE5", "SE7")

MICRO_TUMOR <- "Liver micrometastasis tumor"
MICRO_STROMA <- "Liver micrometastasis stroma"
MACRO_TUMOR <- "Liver macrometastasis tumor"
MACRO_STROMA <- "Liver macrometastasis stroma"

# scalop::sigScores defaults used explicitly for reproducibility.
SCALOP_CENTER_ROWS <- TRUE
SCALOP_CENTER <- TRUE
SCALOP_EXPR_CENTER <- TRUE
SCALOP_EXPR_NBIN <- 30L
SCALOP_EXPR_BINSIZE <- 100L
SCALOP_CONSERVED_GENES <- 0.70
SCALOP_REPLACE <- FALSE

# ------------------------------------------------------------------------------
# 3. Helpers
# ------------------------------------------------------------------------------

trim_chr <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  x
}

log2_cpm <- function(counts) {

  lib_size <- Matrix::colSums(counts)

  if (any(!is.finite(lib_size)) || any(lib_size <= 0)) {
    stop("At least one spot has zero/non-finite library size.")
  }

  cpm <- counts %*% Matrix::Diagonal(
    x = as.numeric(1e6 / lib_size)
  )

  out <- log1p(cpm) / log(2)

  rownames(out) <- rownames(counts)
  colnames(out) <- colnames(counts)

  methods::as(out, "dgCMatrix")
}

# ------------------------------------------------------------------------------
# Sparse-safe scoring helpers
#
# scalop::sigScores default logic:
#   1) row-center the expression matrix;
#   2) calculate mean expression of each signature;
#   3) generate expression-bin-matched control signatures;
#   4) subtract matched-control scores.
#
# For a gene set G:
#
#   colMeans(rowcenter(M)[G, ])
#     = colMeans(M[G, ]) - mean(rowMeans(M[G, ]))
#
# Hence full sparse->dense row-centering is mathematically unnecessary.
# ------------------------------------------------------------------------------

sparse_centered_base_scores <- function(
    m,
    sigs,
    conserved.genes = 0.70) {

  if (is.character(sigs)) {
    sigs <- list(Signature = sigs)
  }

  sigs_filtered <- lapply(
    sigs,
    function(g) {
      # Deliberately retain duplicate genes. scalop::binmatch can generate
      # duplicated control genes across matched bins, and scalop::baseScores
      # would also count those duplicated rows.
      g[g %in% rownames(m)]
    }
  )

  frac <- lengths(sigs_filtered) / lengths(sigs)

  if (any(frac < conserved.genes)) {
    stop(
      "Signature gene retention below conserved.genes for: ",
      paste(names(sigs)[frac < conserved.genes], collapse = ", ")
    )
  }

  res <- vapply(
    sigs_filtered,
    function(g) {

      subm <- m[
        g,
        ,
        drop = FALSE
      ]

      Matrix::colMeans(subm) -
        mean(Matrix::rowMeans(subm))
    },
    numeric(ncol(m))
  )

  if (is.null(dim(res))) {
    res <- matrix(
      res,
      ncol = 1L,
      dimnames = list(
        colnames(m),
        names(sigs_filtered)[1]
      )
    )
  } else {
    rownames(res) <- colnames(m)
    colnames(res) <- names(sigs_filtered)
  }

  res
}

sparse_sig_scores <- function(
    m,
    sigs,
    expr.nbin = 30L,
    expr.binsize = 100L,
    conserved.genes = 0.70,
    replace = FALSE) {

  if (is.character(sigs)) {
    sigs <- list(Signature = sigs)
  }

  sigs_filtered <- lapply(
    sigs,
    function(g) {
      g[g %in% rownames(m)]
    }
  )

  frac <- lengths(sigs_filtered) / lengths(sigs)

  if (any(frac < conserved.genes)) {
    stop(
      "Signature gene retention below conserved.genes for: ",
      paste(names(sigs)[frac < conserved.genes], collapse = ", ")
    )
  }

  # IMPORTANT:
  # Do NOT call scalop::bin(mat = m) on dgCMatrix.
  # Its internal default FUN is base::rowMeans(), which causes
  # "'x' must be an array of at least two dimensions".
  #
  # Passing the same row-mean statistic as a named numeric vector is
  # mathematically equivalent and remains sparse-safe.
  gene_means <- Matrix::rowMeans(m)
  names(gene_means) <- rownames(m)

  expr_bins <- scalop::bin(
    x = gene_means,
    breaks = expr.nbin
  )

  if (!all(unlist(sigs_filtered) %in% names(expr_bins))) {
    stop("Not all signature genes are represented in expression bins.")
  }

  # Retain scalop's own expression-bin-matched control implementation.
  expr_sigs <- lapply(
    sigs_filtered,
    function(g) {
      scalop::binmatch(
        Group = g,
        bins = expr_bins,
        n = expr.binsize,
        replace = replace
      )
    }
  )

  names(expr_sigs) <- names(sigs_filtered)

  real_scores <- sparse_centered_base_scores(
    m,
    sigs_filtered,
    conserved.genes = conserved.genes
  )

  control_scores <- sparse_centered_base_scores(
    m,
    expr_sigs,
    conserved.genes = 0
  )

  list(
    scores = real_scores - control_scores,
    expr_bins = expr_bins,
    control_signatures = expr_sigs
  )
}

# One small internal unit test:
# compare the sparse algebra to scalop::sigScores on a small dense matrix,
# supplying fixed control signatures so that both calculations are identical.
validate_sparse_engine <- function() {

  set.seed(20260903)

  genes <- paste0("g", seq_len(120))
  cells <- paste0("c", seq_len(20))

  m <- matrix(
    rexp(120 * 20),
    nrow = 120,
    ncol = 20,
    dimnames = list(genes, cells)
  )

  sigs <- list(
    A = genes[1:10],
    B = genes[11:20]
  )

  ctrls <- list(
    A = genes[21:50],
    B = genes[51:80]
  )

  ref <- scalop::sigScores(
    m = m,
    sigs = sigs,
    groups = NULL,
    center.rows = TRUE,
    center = TRUE,
    expr.center = TRUE,
    expr.sigs = ctrls,
    conserved.genes = 0.70
  )

  ref <- as.matrix(ref)

  ms <- methods::as(m, "dgCMatrix")

  ours <- sparse_centered_base_scores(
    ms,
    sigs,
    conserved.genes = 0.70
  ) -
    sparse_centered_base_scores(
      ms,
      ctrls,
      conserved.genes = 0
    )

  ref <- ref[
    rownames(ours),
    colnames(ours),
    drop = FALSE
  ]

  err <- max(
    abs(ref - ours),
    na.rm = TRUE
  )

  if (!is.finite(err) || err > 1e-10) {
    stop(
      "Sparse scoring equivalence test failed. Max abs difference = ",
      signif(err, 6)
    )
  }

  err
}

ENGINE_MAX_ABS_ERROR <- validate_sparse_engine()

cat(
  "Sparse scoring equivalence check PASS; max abs error = ",
  format(ENGINE_MAX_ABS_ERROR, scientific = TRUE),
  "\n",
  sep = ""
)

extract_se_context <- function(seobj, spot_ids) {

  if (
    is.null(seobj$SEonly) ||
    is.null(seobj$inferred_ncells)
  ) {
    stop("M6.4 object missing SEonly or inferred_ncells.")
  }

  se_mat <- as.matrix(seobj$SEonly)

  if (!all(SE_FOCAL %in% colnames(se_mat))) {
    stop("M6.4 object missing SE5 / SE7.")
  }

  if (
    is.null(rownames(se_mat)) ||
    !all(spot_ids %in% rownames(se_mat))
  ) {
    stop("Could not align SEonly to spots.")
  }

  se_mat <- se_mat[
    spot_ids,
    SE_FOCAL,
    drop = FALSE
  ]

  nc <- seobj$inferred_ncells

  if (is.null(names(nc))) {
    stop("M6.4 inferred_ncells has no spot names.")
  }

  if (!all(spot_ids %in% names(nc))) {
    stop("Could not align inferred_ncells to spots.")
  }

  list(
    se = se_mat,
    ncells = as.numeric(nc[spot_ids])
  )
}

define_state_compartment <- function(organ, layer3) {

  state <- rep("Other", length(layer3))
  compartment <- rep("Other", length(layer3))

  if (organ == "Colon") {

    is_tumor <- grepl(
      "^Tumor cells",
      layer3
    )

    is_stroma <- grepl(
      "^Tumor stroma",
      layer3
    )

    state[is_tumor | is_stroma] <- "Primary"
    compartment[is_tumor] <- "Tumor"
    compartment[is_stroma] <- "Stroma"

  } else if (organ == "Liver") {

    state[layer3 == MICRO_TUMOR] <- "Micro"
    state[layer3 == MICRO_STROMA] <- "Micro"
    state[layer3 == MACRO_TUMOR] <- "Macro"
    state[layer3 == MACRO_STROMA] <- "Macro"

    compartment[
      layer3 %in% c(
        MICRO_TUMOR,
        MACRO_TUMOR
      )
    ] <- "Tumor"

    compartment[
      layer3 %in% c(
        MICRO_STROMA,
        MACRO_STROMA
      )
    ] <- "Stroma"
  }

  data.table(
    State = state,
    Compartment = compartment
  )
}

# ------------------------------------------------------------------------------
# 4. Load frozen metadata / MP definitions
# ------------------------------------------------------------------------------

spot_meta <- fread(
  SPOT_META_FILE,
  showProgress = FALSE
)

hier <- fread(
  HIERARCHY_FILE,
  showProgress = FALSE
)

coords <- fread(
  COORD_FILE,
  showProgress = FALSE
)

mp_gene_dt <- fread(
  MP_GENESET_FILE,
  showProgress = FALSE
)

required_spot <- c(
  "CompositeBarcode",
  "SampleID",
  "LocalBarcode",
  "Layer1",
  "Layer2",
  "Layer3"
)

required_hier <- c(
  "SampleID",
  "PatientID",
  "Organ",
  "SectionMicroMacroClass"
)

required_coord <- c(
  "CompositeBarcode",
  "SampleID",
  "array_row",
  "array_col"
)

required_mp <- c(
  "Site",
  "MPHeader",
  "MP",
  "Gene"
)

for (z in list(
  list(x = spot_meta, req = required_spot, nm = "M6.1 spot metadata"),
  list(x = hier, req = required_hier, nm = "M6.2 hierarchy"),
  list(x = coords, req = required_coord, nm = "M6.3 coordinates"),
  list(x = mp_gene_dt, req = required_mp, nm = "M6.8 MP gene sets")
)) {

  miss <- setdiff(
    z$req,
    names(z$x)
  )

  if (length(miss)) {
    stop(
      z$nm,
      " missing required columns: ",
      paste(miss, collapse = ", ")
    )
  }
}

# ------------------------------------------------------------------------------
# 5. Analysis cohort
# ------------------------------------------------------------------------------

paired_liver <- hier[
  Organ == "Liver" &
    SectionMicroMacroClass == "Micro+Macro"
]

primary_patient_ids <- unique(
  hier[
    Organ == "Colon",
    PatientID
  ]
)

triple_patients <- intersect(
  unique(paired_liver$PatientID),
  primary_patient_ids
)

primary_focus <- hier[
  Organ == "Colon" &
    PatientID %in% triple_patients
]

cohort <- rbindlist(
  list(
    primary_focus[
      ,
      .(
        SampleID,
        PatientID,
        Organ,
        SectionMicroMacroClass,
        SignatureSite = "CRC",
        CohortRole = "MatchedPrimary"
      )
    ],
    paired_liver[
      ,
      .(
        SampleID,
        PatientID,
        Organ,
        SectionMicroMacroClass,
        SignatureSite = "CLiM",
        CohortRole = "PairedLiver"
      )
    ]
  ),
  use.names = TRUE,
  fill = TRUE
)

setorder(
  cohort,
  PatientID,
  Organ,
  SampleID
)

if (nrow(paired_liver) != 12L) {
  warning(
    "Expected 12 paired liver sections; found ",
    nrow(paired_liver)
  )
}

if (uniqueN(paired_liver$PatientID) != 10L) {
  warning(
    "Expected 10 paired-liver patients; found ",
    uniqueN(paired_liver$PatientID)
  )
}

if (length(triple_patients) != 5L) {
  warning(
    "Expected 5 patients with Primary + paired liver data; found ",
    length(triple_patients)
  )
}

if (nrow(primary_focus) != 8L) {
  warning(
    "Expected 8 matched Primary sections; found ",
    nrow(primary_focus)
  )
}

fwrite(
  cohort,
  file.path(
    TABLE_DIR,
    "M6_8A_analysis_cohort.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 6. Site-specific signature lists
# ------------------------------------------------------------------------------

make_sig_list <- function(site_name) {

  x <- mp_gene_dt[
    Site == site_name
  ]

  if (!nrow(x)) {
    stop("No MP signatures for site: ", site_name)
  }

  sigs <- split(
    x$Gene,
    x$MPHeader
  )

  sigs <- lapply(
    sigs,
    function(g) unique(
      trim_chr(g)[!is.na(trim_chr(g))]
    )
  )

  sigs[
    order(names(sigs))
  ]
}

crc_sigs <- make_sig_list("CRC")
clim_sigs <- make_sig_list("CLiM")

if (length(crc_sigs) != 11L) {
  warning(
    "Expected 11 CRC MPs; found ",
    length(crc_sigs)
  )
}

if (length(clim_sigs) != 14L) {
  warning(
    "Expected 14 CLiM MPs; found ",
    length(clim_sigs)
  )
}

# ------------------------------------------------------------------------------
# 7. Per-sample site-matched MP scoring + SE attachment
# ------------------------------------------------------------------------------

audit_rows <- list()
assignment_rows <- list()

for (ii in seq_len(nrow(cohort))) {

  sid <- cohort$SampleID[[ii]]
  pid <- as.character(cohort$PatientID[[ii]])
  organ <- as.character(cohort$Organ[[ii]])
  sig_site <- cohort$SignatureSite[[ii]]

  message(
    "[", ii, "/", nrow(cohort), "] ",
    sid, " | Patient ", pid,
    " | ", organ,
    " | signatures=", sig_site
  )

  count_file <- file.path(
    EXPR_DIR,
    paste0(sid, ".rds")
  )

  se_file <- file.path(
    M64_OBJ_DIR,
    paste0(sid, "_SE_deconvolution.rds")
  )

  if (!file.exists(count_file)) {
    stop("Missing expression file: ", count_file)
  }

  if (!file.exists(se_file)) {
    stop("Missing M6.4 SE object: ", se_file)
  }

  # ---------------------------------------------------------------------------
  # 7a. Canonical spot metadata + coordinates
  # ---------------------------------------------------------------------------

  md <- merge(
    spot_meta[
      SampleID == sid,
      .(
        CompositeBarcode,
        LocalBarcode,
        Layer1,
        Layer2,
        Layer3
      )
    ],
    coords[
      SampleID == sid,
      .(
        CompositeBarcode,
        array_row,
        array_col
      )
    ],
    by = "CompositeBarcode",
    all = FALSE,
    sort = FALSE
  )

  if (!nrow(md)) {
    stop("No spot metadata after coordinate merge: ", sid)
  }

  if (anyDuplicated(md$CompositeBarcode)) {
    stop("Duplicate CompositeBarcode in merged metadata: ", sid)
  }

  setorder(
    md,
    array_row,
    array_col,
    CompositeBarcode
  )

  spot_ids <- md$CompositeBarcode

  # ---------------------------------------------------------------------------
  # 7b. Expression
  # ---------------------------------------------------------------------------

  counts <- readRDS(
    count_file
  )

  if (!inherits(counts, "Matrix")) {
    counts <- methods::as(
      counts,
      "dgCMatrix"
    )
  }

  if (
    is.null(colnames(counts)) ||
    !all(spot_ids %in% colnames(counts))
  ) {
    stop("Could not align expression columns to spots: ", sid)
  }

  counts <- counts[
    ,
    spot_ids,
    drop = FALSE
  ]

  detected <- Matrix::rowSums(counts) > 0

  counts <- counts[
    detected,
    ,
    drop = FALSE
  ]

  normdat <- log2_cpm(
    counts
  )

  # ---------------------------------------------------------------------------
  # 7c. Site-matched author MP signatures
  # ---------------------------------------------------------------------------

  sigs <- if (sig_site == "CRC") {
    crc_sigs
  } else if (sig_site == "CLiM") {
    clim_sigs
  } else {
    stop("Unexpected SignatureSite: ", sig_site)
  }

  sig_names <- names(sigs)

  n_sig_genes <- vapply(
    sigs,
    length,
    integer(1)
  )

  n_present <- vapply(
    sigs,
    function(g) {
      length(
        intersect(
          g,
          rownames(normdat)
        )
      )
    },
    integer(1)
  )

  coverage <- n_present / n_sig_genes

  if (any(coverage < SCALOP_CONSERVED_GENES)) {
    stop(
      sid,
      ": one or more MP signatures have <70% gene coverage: ",
      paste(
        sig_names[coverage < SCALOP_CONSERVED_GENES],
        collapse = ", "
      )
    )
  }

  # ---------------------------------------------------------------------------
  # 7d. Sparse-safe reproduction of scalop scoring
  #
  # Direct scalop::sigScores is intentionally avoided for the full Visium
  # matrix because its internals are not sparse-safe. The default scoring
  # algebra is reproduced exactly while scalop::bin / binmatch are retained.
  # ---------------------------------------------------------------------------

  set.seed(
    20260903 + ii
  )

  score_res <- sparse_sig_scores(
    m = normdat,
    sigs = sigs,
    expr.nbin = SCALOP_EXPR_NBIN,
    expr.binsize = SCALOP_EXPR_BINSIZE,
    conserved.genes = SCALOP_CONSERVED_GENES,
    replace = SCALOP_REPLACE
  )

  score_mat <- score_res$scores

  if (!identical(rownames(score_mat), spot_ids)) {
    score_mat <- score_mat[
      spot_ids,
      sig_names,
      drop = FALSE
    ]
  }

  if (any(!is.finite(score_mat))) {
    stop("Non-finite MP score detected: ", sid)
  }

  # ---------------------------------------------------------------------------
  # 7e. Highest-scoring MP assignment + ambiguity QC
  # ---------------------------------------------------------------------------

  top1_idx <- max.col(
    score_mat,
    ties.method = "first"
  )

  top1_score <- score_mat[
    cbind(
      seq_len(nrow(score_mat)),
      top1_idx
    )
  ]

  score_tmp <- score_mat

  score_tmp[
    cbind(
      seq_len(nrow(score_tmp)),
      top1_idx
    )
  ] <- -Inf

  top2_idx <- max.col(
    score_tmp,
    ties.method = "first"
  )

  top2_score <- score_tmp[
    cbind(
      seq_len(nrow(score_tmp)),
      top2_idx
    )
  ]

  margin <- top1_score - top2_score

  top1_header <- colnames(score_mat)[
    top1_idx
  ]

  top2_header <- colnames(score_mat)[
    top2_idx
  ]

  top1_base <- sub(
    "^(CRC|CLiM)_",
    "",
    top1_header
  )

  # ---------------------------------------------------------------------------
  # 7f. Attach SE5 / SE7 and pathology state
  # ---------------------------------------------------------------------------

  seobj <- readRDS(
    se_file
  )

  sec <- extract_se_context(
    seobj,
    spot_ids
  )

  state_comp <- define_state_compartment(
    organ = organ,
    layer3 = md$Layer3
  )

  spot_context <- data.table(
    CompositeBarcode = spot_ids,
    LocalBarcode = md$LocalBarcode,
    SampleID = sid,
    PatientID = pid,
    Organ = organ,
    SignatureSite = sig_site,
    Layer1 = md$Layer1,
    Layer2 = md$Layer2,
    Layer3 = md$Layer3,
    array_row = md$array_row,
    array_col = md$array_col,
    State = state_comp$State,
    Compartment = state_comp$Compartment,
    SE5 = as.numeric(
      sec$se[, "SE5"]
    ),
    SE7 = as.numeric(
      sec$se[, "SE7"]
    ),
    InferredNCells = sec$ncells,
    MP = top1_base,
    MPHeader = top1_header,
    MPScoreTop1 = top1_score,
    MPHeaderTop2 = top2_header,
    MPScoreTop2 = top2_score,
    MPScoreMargin = margin
  )

  # ---------------------------------------------------------------------------
  # 7g. Compact reusable per-sample object
  # ---------------------------------------------------------------------------

  out_obj <- list(
    sample = list(
      SampleID = sid,
      PatientID = pid,
      Organ = organ,
      SignatureSite = sig_site,
      scalop_version = SCALOP_VERSION,
      scoring_engine =
        "Sparse-safe algebraic reproduction of scalop::sigScores defaults",
      sparse_engine_max_abs_error = ENGINE_MAX_ABS_ERROR
    ),
    spot_context = spot_context,
    MP_scores = score_mat,
    MP_signatures_used = sigs,
    MP_control_signatures_used = score_res$control_signatures
  )

  saveRDS(
    out_obj,
    file.path(
      OBJ_DIR,
      paste0(
        sid,
        "_SE_MP_context.rds"
      )
    ),
    compress = "gzip"
  )

  # ---------------------------------------------------------------------------
  # 7h. Sample-level annotation QC
  # ---------------------------------------------------------------------------

  relevant <- spot_context[
    State %in% c(
      "Primary",
      "Micro",
      "Macro"
    )
  ]

  audit_rows[[sid]] <- data.table(
    SampleID = sid,
    PatientID = pid,
    Organ = organ,
    SignatureSite = sig_site,
    nSpotsAll = nrow(spot_context),
    nRelevantLesionSpots = nrow(relevant),
    nMPsScored = ncol(score_mat),
    MinSignatureGeneCoverage = min(coverage),
    MedianSignatureGeneCoverage = median(coverage),
    ExactTopScoreTies = sum(
      abs(margin) < .Machine$double.eps^0.5
    ),
    MedianTop1Top2Margin = median(
      margin
    ),
    P05Top1Top2Margin = as.numeric(
      quantile(
        margin,
        probs = 0.05,
        names = FALSE,
        type = 7
      )
    ),
    nPrimarySpots = sum(
      spot_context$State == "Primary"
    ),
    nMicroSpots = sum(
      spot_context$State == "Micro"
    ),
    nMacroSpots = sum(
      spot_context$State == "Macro"
    ),
    nTumorSpotsRelevant = sum(
      spot_context$State %in% c(
        "Primary",
        "Micro",
        "Macro"
      ) &
        spot_context$Compartment == "Tumor"
    ),
    nStromaSpotsRelevant = sum(
      spot_context$State %in% c(
        "Primary",
        "Micro",
        "Macro"
      ) &
        spot_context$Compartment == "Stroma"
    )
  )

  # Descriptive annotation QC only.
  # This is NOT used for MP screening or biological inference.
  assn <- relevant[
    ,
    .(
      nSpots = .N,
      FractionWithinRelevantSpots = .N / nrow(relevant)
    ),
    by = .(
      State,
      Compartment,
      MPHeader,
      MP
    )
  ]

  assn[
    ,
    `:=`(
      SampleID = sid,
      PatientID = pid,
      Organ = organ,
      SignatureSite = sig_site
    )
  ]

  assignment_rows[[sid]] <- assn[
    ,
    .(
      SampleID,
      PatientID,
      Organ,
      SignatureSite,
      State,
      Compartment,
      MPHeader,
      MP,
      nSpots,
      FractionWithinRelevantSpots
    )
  ]

  rm(
    counts,
    normdat,
    score_res,
    score_mat,
    score_tmp,
    seobj,
    out_obj
  )

  gc()
}

# ------------------------------------------------------------------------------
# 8. Save QC tables
# ------------------------------------------------------------------------------

audit_dt <- rbindlist(
  audit_rows,
  use.names = TRUE,
  fill = TRUE
)

assignment_dt <- rbindlist(
  assignment_rows,
  use.names = TRUE,
  fill = TRUE
)

setorder(
  audit_dt,
  PatientID,
  Organ,
  SampleID
)

setorder(
  assignment_dt,
  PatientID,
  Organ,
  SampleID,
  State,
  Compartment,
  -nSpots
)

fwrite(
  audit_dt,
  file.path(
    TABLE_DIR,
    "M6_8A_MP_annotation_audit.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  assignment_dt,
  file.path(
    TABLE_DIR,
    "M6_8A_MP_assignment_QC.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 9. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "M6_8A_site_matched_MP_annotation_report.txt"
)

con <- file(
  report_file,
  open = "wt"
)

sink(con)

cat("============================================================\n")
cat("M6.8A GSE294385 site-matched MP annotation\n")
cat("VERSION: 2026-09-03-v3\n")
cat("============================================================\n\n")

cat("[ANALYTICAL BOUNDARY]\n")
cat("- SE is the research object; MPs are supporting biological annotations.\n")
cat("- No MP Micro-vs-Macro test, abundance screen, or MP-SE correlation.\n")
cat("- Micro is not assumed to be a simple linear early state of Macro.\n\n")

cat("[COHORT]\n")
cat("Paired liver Micro+Macro sections: ",
    nrow(paired_liver), "\n", sep = "")
cat("Patients represented by paired liver sections: ",
    uniqueN(paired_liver$PatientID), "\n", sep = "")
cat("Patients with matched Primary + paired liver sections: ",
    length(triple_patients), "\n", sep = "")
cat("Matched Primary CRC sections: ",
    nrow(primary_focus), "\n", sep = "")
cat("Total scored sections: ",
    nrow(cohort), "\n\n", sep = "")

cat("[SITE-MATCHED MP DEFINITIONS]\n")
cat("Primary CRC sections use CRC_* MPs: ",
    length(crc_sigs), "\n", sep = "")
cat("Liver sections use CLiM_* MPs: ",
    length(clim_sigs), "\n\n", sep = "")

cat("[MP SCORING]\n")
cat("scalop version: ", SCALOP_VERSION, "\n", sep = "")
cat("Input expression: slide-wise log2(CPM + 1).\n")
cat("Direct scalop::sigScores is not applied to the large sparse Visium matrix.\n")
cat("Reason: scalop::bin(mat=...) uses base::rowMeans on sparse Matrix objects,\n")
cat("and scalop::rowcenter() forces sparse-to-dense conversion.\n")
cat("This module reproduces the same default scoring algebra sparsely while\n")
cat("retaining scalop::bin and scalop::binmatch for matched control genes.\n")
cat("Internal equivalence test vs scalop::sigScores on dense test data:\n")
cat("  max absolute difference = ",
    format(ENGINE_MAX_ABS_ERROR, scientific = TRUE),
    "\n", sep = "")
cat("Parameters:\n")
cat("  row-centering = TRUE (algebraic sparse implementation)\n")
cat("  expression-bin centering = TRUE\n")
cat("  expr.nbin = ", SCALOP_EXPR_NBIN, "\n", sep = "")
cat("  expr.binsize = ", SCALOP_EXPR_BINSIZE, "\n", sep = "")
cat("  conserved.genes = ", SCALOP_CONSERVED_GENES, "\n", sep = "")
cat("  replace = ", SCALOP_REPLACE, "\n", sep = "")
cat("Each spot is assigned to its highest-scoring site-matched MP.\n\n")

cat("[ANNOTATION QC]\n")
print(
  audit_dt,
  row.names = FALSE
)
cat("\n")

cat("[GLOBAL QC SUMMARY]\n")
cat("Minimum signature gene coverage across samples: ",
    sprintf("%.4f", min(audit_dt$MinSignatureGeneCoverage)),
    "\n", sep = "")
cat("Median sample-level top1-top2 MP score margin: ",
    signif(median(audit_dt$MedianTop1Top2Margin), 5),
    "\n", sep = "")
cat("Total exact top-score ties: ",
    sum(audit_dt$ExactTopScoreTies),
    "\n\n", sep = "")

cat("[OUTPUT OBJECT]\n")
cat("objects/<SampleID>_SE_MP_context.rds contains:\n")
cat("  - spot pathology / coordinates\n")
cat("  - continuous SE5 / SE7 abundance\n")
cat("  - inferred cell-number weight\n")
cat("  - site-matched MP scores\n")
cat("  - highest-scoring MP annotation\n")
cat("  - top1-top2 MP score margin\n\n")

cat("[NEXT]\n")
cat("If annotation QC is satisfactory, use these frozen objects to reconstruct\n")
cat("SE5- and SE7-conditioned malignant-stromal spatial program architecture.\n")
cat("The next module should compare SE-associated architecture, not restart\n")
cat("standalone MP comparisons across Primary, Micro, and Macro.\n")

sink()
close(con)

message("M6.8A completed.")
message("Results: ", OUT_DIR)
message("Report:  ", report_file)
