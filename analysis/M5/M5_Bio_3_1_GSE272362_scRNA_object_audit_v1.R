#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.3.1 v1 — GSE272362 scRNA object audit
#
# PURPOSE
# -------
# Audit scRNA-seq_Data_post_qc.rds BEFORE any MP scoring or biological
# annotation. The goal is to determine:
#
#   1) what assays / reductions / identities are present;
#   2) what metadata columns may encode cell type, cell state, sample, patient,
#      tissue/site, PT/HM status, or other biological annotations;
#   3) how many cells / levels each candidate metadata field contains;
#   4) whether candidate annotations resemble the RCTD reference labels already
#      used in the spatial object;
#   5) whether PT/HM, sample, and patient information can be reconstructed
#      directly from the scRNA object.
#
# IMPORTANT
# ---------
# - This script performs AUDIT ONLY.
# - It does NOT score any MP.
# - It does NOT use SE5/SE7.
# - It does NOT assign biological labels to the final MPs.
#
# INPUT
# -----
# ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/GSE272362/
#   scRNA-seq_Data_post_qc.rds
#
# OUTPUT
# ------
# ./SE_metastasis/results/01_panCancer_LM/
#   M5_liver_associated_common_SE/M5_3_biological_anchoring/
#   M5_Bio_3_1_GSE272362_scRNA_object_audit_v1/
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Seurat)
  library(SeuratObject)
})

# ==============================================================================
# 0. Paths
# ==============================================================================

BASE <- "./SE_metastasis"

INPUT_RDS <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362",
  "scRNA-seq_Data_post_qc.rds"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring",
  "M5_Bio_3_1_GSE272362_scRNA_object_audit_v1"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, REPORT_DIR)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

if (!file.exists(INPUT_RDS)) {
  stop("Input file not found: ", INPUT_RDS)
}

# ==============================================================================
# 1. Helpers
# ==============================================================================

safe_character <- function(x) {
  if (is.factor(x)) {
    return(as.character(x))
  }

  if (inherits(x, "Date") || inherits(x, "POSIXt")) {
    return(as.character(x))
  }

  as.character(x)
}


safe_n_unique <- function(x) {
  length(
    unique(
      x[
        !is.na(x)
      ]
    )
  )
}


safe_first_values <- function(
    x,
    n = 12L
) {
  vals <- unique(
    safe_character(
      x[
        !is.na(x)
      ]
    )
  )

  vals <- vals[
    nzchar(vals)
  ]

  if (length(vals) == 0L) {
    return("")
  }

  paste(
    head(
      vals,
      n
    ),
    collapse = " | "
  )
}


is_categorical_candidate <- function(
    x,
    max_levels = 200L
) {
  if (is.list(x)) {
    return(FALSE)
  }

  if (is.factor(x) ||
      is.character(x) ||
      is.logical(x)) {
    return(
      safe_n_unique(x) <= max_levels
    )
  }

  if (is.numeric(x) ||
      is.integer(x)) {
    n_unique <- safe_n_unique(x)

    return(
      n_unique > 0L &&
        n_unique <= 30L
    )
  }

  FALSE
}


regex_flag <- function(
    names_vec,
    pattern
) {
  grepl(
    pattern,
    names_vec,
    ignore.case = TRUE,
    perl = TRUE
  )
}


write_level_counts <- function(
    meta,
    column_name,
    out_file
) {
  x <- meta[[column_name]]

  dt <- data.table(
    Value = safe_character(x)
  )

  dt[
    is.na(Value) | Value == "",
    Value := "<NA_or_blank>"
  ]

  counts <- dt[
    ,
    .(
      nCells = .N
    ),
    by = Value
  ]

  counts[
    ,
    Fraction := nCells / sum(nCells)
  ]

  data.table::setorderv(
    counts,
    c(
      "nCells",
      "Value"
    ),
    c(
      -1L,
      1L
    )
  )

  fwrite(
    counts,
    out_file,
    sep = "\t"
  )

  counts
}


# ==============================================================================
# 2. Load object
# ==============================================================================

obj <- readRDS(
  INPUT_RDS
)

if (!inherits(obj, "Seurat")) {
  stop(
    "Expected a Seurat object; observed class: ",
    paste(
      class(obj),
      collapse = ", "
    )
  )
}

meta <- obj[[]]

if (nrow(meta) != ncol(obj)) {
  stop(
    "Metadata row count does not match object cell count."
  )
}

meta_dt <- as.data.table(
  meta,
  keep.rownames = "Cell"
)

# ==============================================================================
# 3. Global object summary
# ==============================================================================

assays <- Assays(obj)
reductions <- Reductions(obj)

images <- tryCatch(
  Images(obj),
  error = function(e) character()
)

default_assay <- DefaultAssay(obj)

ident_values <- as.character(
  Idents(obj)
)

ident_summary <- data.table(
  Identity = ident_values
)

ident_summary <- ident_summary[
  ,
  .(
    nCells = .N
  ),
  by = Identity
]

ident_summary[
  ,
  Fraction := nCells / sum(nCells)
]

data.table::setorderv(
  ident_summary,
  c(
    "nCells",
    "Identity"
  ),
  c(
    -1L,
    1L
  )
)

fwrite(
  ident_summary,
  file.path(
    TABLE_DIR,
    "current_Ident_counts.tsv"
  ),
  sep = "\t"
)

object_summary <- data.table(
  Metric = c(
    "ObjectClass",
    "nCells",
    "nFeatures_DefaultAssay",
    "DefaultAssay",
    "nAssays",
    "Assays",
    "nReductions",
    "Reductions",
    "nImages",
    "Images",
    "nMetadataColumns",
    "nCurrentIdentLevels"
  ),
  Value = c(
    paste(
      class(obj),
      collapse = ", "
    ),
    as.character(
      ncol(obj)
    ),
    as.character(
      nrow(obj[[default_assay]])
    ),
    default_assay,
    as.character(
      length(assays)
    ),
    paste(
      assays,
      collapse = " | "
    ),
    as.character(
      length(reductions)
    ),
    paste(
      reductions,
      collapse = " | "
    ),
    as.character(
      length(images)
    ),
    paste(
      images,
      collapse = " | "
    ),
    as.character(
      ncol(meta)
    ),
    as.character(
      safe_n_unique(ident_values)
    )
  )
)

fwrite(
  object_summary,
  file.path(
    TABLE_DIR,
    "object_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 4. Assay / layer audit
# ==============================================================================

assay_rows <- list()

for (assay_name in assays) {
  assay_obj <- obj[[assay_name]]

  layers <- tryCatch(
    Layers(assay_obj),
    error = function(e) character()
  )

  assay_rows[[assay_name]] <- data.table(
    Assay = assay_name,
    Class = paste(
      class(assay_obj),
      collapse = ", "
    ),
    nFeatures = nrow(assay_obj),
    nCells = ncol(assay_obj),
    nLayers = length(layers),
    Layers = paste(
      layers,
      collapse = " | "
    )
  )
}

assay_summary <- rbindlist(
  assay_rows,
  fill = TRUE
)

fwrite(
  assay_summary,
  file.path(
    TABLE_DIR,
    "assay_layer_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. Metadata column audit
# ==============================================================================

meta_names <- names(meta)

annotation_pattern <- paste(
  c(
    "cell.?type",
    "celltype",
    "cell.?state",
    "state",
    "annotation",
    "annot",
    "subtype",
    "lineage",
    "identity",
    "ident",
    "cluster",
    "major",
    "minor",
    "class"
  ),
  collapse = "|"
)

sample_pattern <- paste(
  c(
    "^sample$",
    "sample",
    "orig\\.ident",
    "library",
    "batch",
    "dataset",
    "patient",
    "donor",
    "case",
    "subject",
    "individual"
  ),
  collapse = "|"
)

tissue_pattern <- paste(
  c(
    "tissue",
    "site",
    "organ",
    "disease",
    "status",
    "primary",
    "metast",
    "source",
    "location",
    "condition",
    "group",
    "origin"
  ),
  collapse = "|"
)

qc_pattern <- paste(
  c(
    "^nCount",
    "^nFeature",
    "percent",
    "mito",
    "doublet",
    "score",
    "^SCT_",
    "^RNA_"
  ),
  collapse = "|"
)

annotation_flag <- regex_flag(
  meta_names,
  annotation_pattern
)

sample_flag <- regex_flag(
  meta_names,
  sample_pattern
)

tissue_flag <- regex_flag(
  meta_names,
  tissue_pattern
)

qc_flag <- regex_flag(
  meta_names,
  qc_pattern
)

metadata_summary_rows <- lapply(
  seq_along(meta_names),
  function(i) {
    nm <- meta_names[i]
    x <- meta[[nm]]

    data.table(
      Column = nm,
      RClass = paste(
        class(x),
        collapse = ", "
      ),
      nUniqueNonNA = safe_n_unique(x),
      nNA = sum(
        is.na(x)
      ),
      FractionNA = mean(
        is.na(x)
      ),
      ExampleValues = safe_first_values(
        x,
        n = 12L
      ),
      AnnotationNameCandidate = annotation_flag[i],
      SamplePatientCandidate = sample_flag[i],
      TissueStatusCandidate = tissue_flag[i],
      QCTechnicalCandidate = qc_flag[i],
      LowCardinalityCategorical =
        is_categorical_candidate(
          x,
          max_levels = 200L
        )
    )
  }
)

metadata_summary <- rbindlist(
  metadata_summary_rows,
  fill = TRUE
)

fwrite(
  metadata_summary,
  file.path(
    TABLE_DIR,
    "metadata_column_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Candidate biological / sample metadata counts
# ==============================================================================

candidate_columns <- metadata_summary[
  (
    AnnotationNameCandidate |
      SamplePatientCandidate |
      TissueStatusCandidate
  ) &
    LowCardinalityCategorical == TRUE,
  Column
]

candidate_columns <- unique(
  candidate_columns
)

candidate_level_summary <- list()

for (nm in candidate_columns) {
  safe_name <- gsub(
    "[^A-Za-z0-9_.-]+",
    "_",
    nm
  )

  counts <- write_level_counts(
    meta = meta,
    column_name = nm,
    out_file = file.path(
      TABLE_DIR,
      paste0(
        "metadata_levels__",
        safe_name,
        ".tsv"
      )
    )
  )

  candidate_level_summary[[nm]] <- data.table(
    Column = nm,
    nLevelsIncludingNA = nrow(counts),
    TopLevel = counts$Value[1],
    TopLevel_nCells = counts$nCells[1],
    TopLevel_Fraction = counts$Fraction[1]
  )
}

candidate_level_summary_dt <- if (
  length(candidate_level_summary) > 0L
) {
  rbindlist(
    candidate_level_summary,
    fill = TRUE
  )
} else {
  data.table(
    Column = character(),
    nLevelsIncludingNA = integer(),
    TopLevel = character(),
    TopLevel_nCells = integer(),
    TopLevel_Fraction = numeric()
  )
}

fwrite(
  candidate_level_summary_dt,
  file.path(
    TABLE_DIR,
    "candidate_metadata_level_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 7. Candidate annotation columns: score by practical usefulness
# ==============================================================================

annotation_candidates <- metadata_summary[
  AnnotationNameCandidate == TRUE &
    LowCardinalityCategorical == TRUE &
    nUniqueNonNA >= 2L
]

if (nrow(annotation_candidates) > 0L) {
  annotation_candidates[
    ,
    AnnotationAuditScore :=
      fifelse(
        nUniqueNonNA >= 4L &
          nUniqueNonNA <= 80L,
        2L,
        0L
      ) +
      fifelse(
        FractionNA <= 0.05,
        1L,
        0L
      ) +
      fifelse(
        grepl(
          "cell.?type|celltype|cell.?state|annotation|subtype|lineage",
          Column,
          ignore.case = TRUE,
          perl = TRUE
        ),
        2L,
        0L
      )
  ]

  data.table::setorderv(
    annotation_candidates,
    c(
      "AnnotationAuditScore",
      "nUniqueNonNA",
      "Column"
    ),
    c(
      -1L,
      1L,
      1L
    )
  )
}

fwrite(
  annotation_candidates,
  file.path(
    TABLE_DIR,
    "candidate_annotation_columns.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 8. Candidate sample / patient / tissue columns
# ==============================================================================

sample_tissue_candidates <- metadata_summary[
  (
    SamplePatientCandidate |
      TissueStatusCandidate
  ) &
    LowCardinalityCategorical == TRUE &
    nUniqueNonNA >= 2L
]

if (nrow(sample_tissue_candidates) > 0L) {
  data.table::setorderv(
    sample_tissue_candidates,
    c(
      "nUniqueNonNA",
      "Column"
    ),
    c(
      1L,
      1L
    )
  )
}

fwrite(
  sample_tissue_candidates,
  file.path(
    TABLE_DIR,
    "candidate_sample_patient_tissue_columns.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 9. Explicit RCTD-label concordance audit
# ==============================================================================

# These are the labels already present in the spatial GSE272362 RCTD references.
rctd_labels <- c(
  "B cells",
  "CAF-S1",
  "CAF-S4",
  "Endothelial cells",
  "Epithelial cells",
  "Hepatocytes",
  "Myeloid",
  "NK cells",
  "T cells",
  "Fibroblasts",
  "Monocytes",
  "TAM",
  "PVL",
  "Normal Epithelial cells",
  "T-NK cells",
  "Tumor Epithelial cells",
  "C1Q-TAM",
  "CD1C-DC",
  "CD4+ Naive",
  "CLEC9A-DC",
  "Cytotoxic-NK-like",
  "FCN1-Monocytes",
  "iCAF",
  "IL1B-Monocytes",
  "LAMP3-DC",
  "myCAF",
  "Prolif T",
  "S100A8-Monocytes",
  "SPP1-TAM",
  "Tregs",
  "CD4+ cells",
  "CD8-NK cells",
  "DCs",
  "FCN1-TAM",
  "Proliferative T cells"
)

rctd_audit_rows <- list()

for (nm in candidate_columns) {
  vals <- unique(
    safe_character(
      meta[[nm]]
    )
  )

  vals <- vals[
    !is.na(vals) &
      nzchar(vals)
  ]

  exact_overlap <- intersect(
    vals,
    rctd_labels
  )

  rctd_audit_rows[[nm]] <- data.table(
    Column = nm,
    nMetadataLevels = length(vals),
    nExactRCTDLabelMatches = length(
      exact_overlap
    ),
    ExactRCTDLabelMatches = paste(
      exact_overlap,
      collapse = " | "
    )
  )
}

rctd_audit <- if (
  length(rctd_audit_rows) > 0L
) {
  rbindlist(
    rctd_audit_rows,
    fill = TRUE
  )
} else {
  data.table(
    Column = character(),
    nMetadataLevels = integer(),
    nExactRCTDLabelMatches = integer(),
    ExactRCTDLabelMatches = character()
  )
}

if (nrow(rctd_audit) > 0L) {
  data.table::setorderv(
    rctd_audit,
    c(
      "nExactRCTDLabelMatches",
      "nMetadataLevels",
      "Column"
    ),
    c(
      -1L,
      1L,
      1L
    )
  )
}

fwrite(
  rctd_audit,
  file.path(
    TABLE_DIR,
    "RCTD_label_concordance_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 10. Pairwise cross-tabs among the most plausible fields
# ==============================================================================

# Keep this audit compact: only low-cardinality candidate fields with <=50 levels.
cross_candidates <- metadata_summary[
  (
    AnnotationNameCandidate |
      SamplePatientCandidate |
      TissueStatusCandidate
  ) &
    LowCardinalityCategorical == TRUE &
    nUniqueNonNA >= 2L &
    nUniqueNonNA <= 50L,
  Column
]

cross_candidates <- unique(
  cross_candidates
)

cross_manifest <- list()
cross_index <- 0L

if (length(cross_candidates) >= 2L) {
  for (i in seq_len(length(cross_candidates) - 1L)) {
    for (j in (i + 1L):length(cross_candidates)) {
      a <- cross_candidates[i]
      b <- cross_candidates[j]

      xa <- safe_character(
        meta[[a]]
      )

      xb <- safe_character(
        meta[[b]]
      )

      dt <- data.table(
        A = xa,
        B = xb
      )

      dt[
        is.na(A) | A == "",
        A := "<NA_or_blank>"
      ]

      dt[
        is.na(B) | B == "",
        B := "<NA_or_blank>"
      ]

      tab <- dt[
        ,
        .(
          nCells = .N
        ),
        by = .(
          A,
          B
        )
      ]

      safe_a <- gsub(
        "[^A-Za-z0-9_.-]+",
        "_",
        a
      )

      safe_b <- gsub(
        "[^A-Za-z0-9_.-]+",
        "_",
        b
      )

      file_name <- paste0(
        "crosstab__",
        safe_a,
        "__BY__",
        safe_b,
        ".tsv"
      )

      fwrite(
        tab,
        file.path(
          TABLE_DIR,
          file_name
        ),
        sep = "\t"
      )

      cross_index <- cross_index + 1L

      cross_manifest[[cross_index]] <- data.table(
        ColumnA = a,
        ColumnB = b,
        nLevelsA = safe_n_unique(
          meta[[a]]
        ),
        nLevelsB = safe_n_unique(
          meta[[b]]
        ),
        File = file_name
      )
    }
  }
}

cross_manifest_dt <- if (
  length(cross_manifest) > 0L
) {
  rbindlist(
    cross_manifest,
    fill = TRUE
  )
} else {
  data.table(
    ColumnA = character(),
    ColumnB = character(),
    nLevelsA = integer(),
    nLevelsB = integer(),
    File = character()
  )
}

fwrite(
  cross_manifest_dt,
  file.path(
    TABLE_DIR,
    "candidate_metadata_crosstab_manifest.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 11. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_3_1_scRNA_object_audit_report.txt"
)

sink(
  report_file
)

cat(
  "M5-Bio.3.1 v1 — GSE272362 scRNA OBJECT AUDIT\n"
)
cat(
  "================================================\n\n"
)

cat(
  "INPUT\n",
  INPUT_RDS,
  "\n\n",
  sep = ""
)

cat(
  "OBJECT SUMMARY\n"
)
print(
  object_summary
)
cat(
  "\n"
)

cat(
  "ASSAY / LAYER SUMMARY\n"
)
print(
  assay_summary
)
cat(
  "\n"
)

cat(
  "CURRENT IDENTS\n"
)
print(
  ident_summary
)
cat(
  "\n"
)

cat(
  "TOP CANDIDATE ANNOTATION COLUMNS\n"
)
if (nrow(annotation_candidates) > 0L) {
  print(
    annotation_candidates[
      seq_len(
        min(
          20L,
          .N
        )
      )
    ]
  )
} else {
  cat(
    "No annotation-like metadata column detected automatically.\n"
  )
}
cat(
  "\n"
)

cat(
  "CANDIDATE SAMPLE / PATIENT / TISSUE COLUMNS\n"
)
if (nrow(sample_tissue_candidates) > 0L) {
  print(
    sample_tissue_candidates[
      seq_len(
        min(
          30L,
          .N
        )
      )
    ]
  )
} else {
  cat(
    "No sample/patient/tissue-like metadata column detected automatically.\n"
  )
}
cat(
  "\n"
)

cat(
  "RCTD LABEL CONCORDANCE\n"
)
if (nrow(rctd_audit) > 0L) {
  print(
    rctd_audit[
      seq_len(
        min(
          30L,
          .N
        )
      )
    ]
  )
} else {
  cat(
    "No candidate categorical metadata columns were available for comparison.\n"
  )
}
cat(
  "\n"
)

cat(
  "AUDIT BOUNDARY\n"
)
cat(
  "This step only inventories the scRNA object and its existing metadata.\n"
)
cat(
  "No MP score, cell-state assignment, pathway annotation, SE5/SE7 analysis,\n"
)
cat(
  "or biological reinterpretation is performed here.\n"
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
  "\n[DONE] scRNA object audit."
)
message(
  "Report: ",
  report_file
)
message(
  "Metadata audit: ",
  file.path(
    TABLE_DIR,
    "metadata_column_audit.tsv"
  )
)
