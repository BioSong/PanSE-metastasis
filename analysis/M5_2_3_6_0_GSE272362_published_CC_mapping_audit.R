#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.3.6.0 — GSE272362 published CompositionCluster mapping audit
#
# Script:
#   M5_2_3_6_0_GSE272362_published_CC_mapping_audit.R
#
# PURPOSE
#   Before rebuilding M5.2.3.6, determine which cluster annotations actually
#   exist in PDAC_Updated.rds and whether any field plausibly corresponds to the
#   published K=10 CompositionCluster solution.
#
# IMPORTANT
#   This script performs AUDIT ONLY.
#   It does NOT:
#     - alter the Seurat object
#     - rerun ISCHIA / k-means
#     - relabel K=12 clusters as published CC1-CC10
#     - perform any SE5/SE7 biological analysis
#
# QUESTIONS
#   1) Which metadata fields look like CC / CompositionCluster / ISCHIA labels?
#   2) How many non-missing unique labels does each field contain?
#   3) Does any field contain a clean CC1-CC10 solution?
#   4) What is the relationship among candidate fields?
#   5) Are cluster annotations stored elsewhere in object@misc or object-level
#      attributes?
#
# INPUT
#   ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/
#   GSE272362/PDAC_Updated.rds
#
# OUTPUT
#   .../M5_2_3_6_0_published_CC_mapping_audit/
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
})

# ==============================================================================
# 0. Paths
# ==============================================================================

BASE <- "./SE_metastasis"

OBJECT_FILE <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362",
  "PDAC_Updated.rds"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_6_0_published_CC_mapping_audit"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")

CLEAN_OUTPUT_DIR <- TRUE

if (CLEAN_OUTPUT_DIR && dir.exists(OUT_DIR)) {
  unlink(OUT_DIR, recursive = TRUE, force = TRUE)
}

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(OBJECT_FILE)) {
  stop("Missing object: ", OBJECT_FILE)
}

# ==============================================================================
# 1. Helpers
# ==============================================================================

is_cluster_like_name <- function(x) {
  grepl(
    paste(
      c(
        "compositioncluster",
        "composition_cluster",
        "compcluster",
        "cc_",
        "^cc$",
        "ischia",
        "cluster",
        "ecotype"
      ),
      collapse = "|"
    ),
    x,
    ignore.case = TRUE
  )
}

normalize_cc_label <- function(x) {

  x <- as.character(x)
  x <- trimws(x)
  x[x == ""] <- NA_character_

  # convert obvious pure integers to CC#
  pure_num <- grepl("^[0-9]+$", x)
  x[pure_num] <- paste0("CC", x[pure_num])

  # remove common prefixes
  x <- sub(
    "^CompositionCluster[_\\. -]*",
    "",
    x,
    ignore.case = TRUE
  )

  x <- sub(
    "^Cluster[_\\. -]*",
    "",
    x,
    ignore.case = TRUE
  )

  # convert again if prefix removal leaves an integer
  pure_num2 <- grepl("^[0-9]+$", x)
  x[pure_num2] <- paste0("CC", x[pure_num2])

  # normalize case
  is_cc <- grepl("^CC[0-9]+$", x, ignore.case = TRUE)
  x[is_cc] <- toupper(x[is_cc])

  x
}

sort_cc_labels <- function(x) {

  x <- unique(na.omit(as.character(x)))

  if (!length(x)) return(character())

  n <- suppressWarnings(
    as.integer(sub("^CC", "", x, ignore.case = TRUE))
  )

  if (all(is.finite(n))) {
    return(x[order(n)])
  }

  sort(x)
}

looks_like_exact_k10 <- function(x) {

  z <- normalize_cc_label(x)
  z <- unique(na.omit(z))

  identical(
    sort_cc_labels(z),
    paste0("CC", 1:10)
  )
}

safe_object_names <- function(x) {
  tryCatch(
    names(x),
    error = function(e) character()
  )
}

# ==============================================================================
# 2. Read object
# ==============================================================================

message("Reading large object:")
message("  ", OBJECT_FILE)

t0 <- Sys.time()
obj <- readRDS(OBJECT_FILE)

message(
  "Loaded in ",
  sprintf(
    "%.2f",
    as.numeric(difftime(Sys.time(), t0, units = "mins"))
  ),
  " min."
)

md <- as.data.table(
  obj@meta.data,
  keep.rownames = "Barcode"
)

# ==============================================================================
# 3. Metadata-wide field audit
# ==============================================================================

field_audit <- rbindlist(
  lapply(
    setdiff(names(md), "Barcode"),
    function(nm) {

      x <- md[[nm]]

      non_na <- !is.na(x)

      ux_raw <- unique(
        as.character(x[non_na])
      )

      ux_norm <- unique(
        na.omit(
          normalize_cc_label(x)
        )
      )

      data.table(
        Field = nm,
        Class = paste(class(x), collapse = ";"),
        ClusterLikeName = is_cluster_like_name(nm),
        nRows = length(x),
        nNonMissing = sum(non_na),
        FractionNonMissing = mean(non_na),
        nUniqueRaw = length(ux_raw),
        nUniqueNormalized = length(ux_norm),
        ExactCC1toCC10 = looks_like_exact_k10(x),
        RawLevelsPreview = paste(
          head(sort(as.character(ux_raw)), 30),
          collapse = " | "
        ),
        NormalizedLevelsPreview = paste(
          head(sort_cc_labels(ux_norm), 30),
          collapse = " | "
        )
      )
    }
  ),
  use.names = TRUE,
  fill = TRUE
)

# Candidate fields:
#   A) name looks relevant
#   B) exact CC1-CC10 regardless of name
#   C) 2-30 unique categories and field name contains "cluster"
candidate_fields <- field_audit[
  ClusterLikeName == TRUE |
    ExactCC1toCC10 == TRUE
]

setorder(
  candidate_fields,
  -ExactCC1toCC10,
  Field
)

fwrite(
  field_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_all_metadata_field_audit.tsv"
  ),
  sep = "\t"
)

fwrite(
  candidate_fields,
  file.path(
    TABLE_DIR,
    "GSE272362_cluster_candidate_fields.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 4. Detailed level counts for every candidate field
# ==============================================================================

level_count_list <- list()

for (nm in candidate_fields$Field) {

  x_raw <- as.character(md[[nm]])
  x_norm <- normalize_cc_label(x_raw)

  z <- data.table(
    Field = nm,
    RawLabel = x_raw,
    NormalizedLabel = x_norm
  )

  level_count_list[[nm]] <- z[
    ,
    .N,
    by = .(
      Field,
      RawLabel,
      NormalizedLabel
    )
  ][
    order(Field, -N)
  ]
}

level_counts <- if (length(level_count_list)) {
  rbindlist(
    level_count_list,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

fwrite(
  level_counts,
  file.path(
    TABLE_DIR,
    "GSE272362_cluster_candidate_level_counts.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. Pairwise cross-tabs among candidate cluster fields
# ==============================================================================

pairwise_summary_list <- list()
pairwise_long_list <- list()

candidate_names <- candidate_fields$Field

if (length(candidate_names) >= 2) {

  pair_id <- 0L

  for (i in seq_len(length(candidate_names) - 1L)) {
    for (j in (i + 1L):length(candidate_names)) {

      a <- candidate_names[i]
      b <- candidate_names[j]

      za <- normalize_cc_label(md[[a]])
      zb <- normalize_cc_label(md[[b]])

      ok <- !is.na(za) & !is.na(zb)

      pair_id <- pair_id + 1L

      pairwise_summary_list[[pair_id]] <- data.table(
        FieldA = a,
        FieldB = b,
        nComplete = sum(ok),
        nUniqueA = uniqueN(za[ok]),
        nUniqueB = uniqueN(zb[ok]),
        ExactSameLabelFraction = if (sum(ok) > 0) {
          mean(za[ok] == zb[ok])
        } else {
          NA_real_
        }
      )

      if (sum(ok) > 0) {

        zz <- data.table(
          LabelA = za[ok],
          LabelB = zb[ok]
        )[
          ,
          .N,
          by = .(
            LabelA,
            LabelB
          )
        ]

        zz[
          ,
          `:=`(
            FieldA = a,
            FieldB = b
          )
        ]

        setcolorder(
          zz,
          c(
            "FieldA",
            "FieldB",
            "LabelA",
            "LabelB",
            "N"
          )
        )

        pairwise_long_list[[pair_id]] <- zz
      }
    }
  }
}

pairwise_summary <- if (length(pairwise_summary_list)) {
  rbindlist(
    pairwise_summary_list,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

pairwise_long <- if (length(pairwise_long_list)) {
  rbindlist(
    pairwise_long_list,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

fwrite(
  pairwise_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_cluster_candidate_pairwise_summary.tsv"
  ),
  sep = "\t"
)

fwrite(
  pairwise_long,
  file.path(
    TABLE_DIR,
    "GSE272362_cluster_candidate_pairwise_crosstabs.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Search object@misc and object structure for CC / ISCHIA clues
# ==============================================================================

misc_names <- safe_object_names(obj@misc)

misc_audit <- data.table(
  MiscName = misc_names,
  ClusterLikeName = is_cluster_like_name(misc_names)
)

fwrite(
  misc_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_object_misc_name_audit.tsv"
  ),
  sep = "\t"
)

# Top-level structure audit.
structure_audit <- data.table(
  Component = c(
    "Assays",
    "Reductions",
    "Images",
    "Graphs",
    "Neighbors",
    "Commands",
    "Misc"
  ),
  Names = c(
    paste(Assays(obj), collapse = " | "),
    paste(Reductions(obj), collapse = " | "),
    paste(Images(obj), collapse = " | "),
    paste(names(obj@graphs), collapse = " | "),
    paste(names(obj@neighbors), collapse = " | "),
    paste(names(obj@commands), collapse = " | "),
    paste(misc_names, collapse = " | ")
  )
)

fwrite(
  structure_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_object_structure_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 7. Focused audit of known / likely fields if present
# ==============================================================================

known_fields <- c(
  "cc_ischia_12",
  "cc_12",
  "CompositionCluster_CC",
  "CompositionCluster",
  "ischia_12",
  "cc_ischia_10",
  "cc_10",
  "ischia_10"
)

known_present <- intersect(
  known_fields,
  names(md)
)

known_summary <- rbindlist(
  lapply(
    known_fields,
    function(nm) {

      if (!nm %in% names(md)) {
        return(
          data.table(
            Field = nm,
            Present = FALSE,
            nNonMissing = NA_integer_,
            nUniqueNormalized = NA_integer_,
            ExactCC1toCC10 = FALSE,
            Levels = NA_character_
          )
        )
      }

      z <- normalize_cc_label(md[[nm]])

      data.table(
        Field = nm,
        Present = TRUE,
        nNonMissing = sum(!is.na(z)),
        nUniqueNormalized = uniqueN(z, na.rm = TRUE),
        ExactCC1toCC10 = looks_like_exact_k10(z),
        Levels = paste(
          sort_cc_labels(z),
          collapse = " | "
        )
      )
    }
  ),
  use.names = TRUE,
  fill = TRUE
)

fwrite(
  known_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_known_CC_fields_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 8. Decision table
# ==============================================================================

exact_k10_fields <- field_audit[
  ExactCC1toCC10 == TRUE,
  Field
]

decision <- data.table(
  Criterion = c(
    "Any exact metadata CC1-CC10 field found",
    "Number of exact metadata CC1-CC10 fields",
    "Any known cc_10 / ischia_10 field present",
    "cc_ischia_12 present",
    "cc_ischia_12 unique normalized labels"
  ),
  Result = c(
    ifelse(
      length(exact_k10_fields) > 0,
      "YES",
      "NO"
    ),
    as.character(length(exact_k10_fields)),
    ifelse(
      any(
        known_summary[
          Field %in% c(
            "cc_ischia_10",
            "cc_10",
            "ischia_10"
          ),
          Present
        ],
        na.rm = TRUE
      ),
      "YES",
      "NO"
    ),
    ifelse(
      "cc_ischia_12" %in% names(md),
      "YES",
      "NO"
    ),
    if ("cc_ischia_12" %in% names(md)) {
      as.character(
        uniqueN(
          normalize_cc_label(
            md[["cc_ischia_12"]]
          ),
          na.rm = TRUE
        )
      )
    } else {
      NA_character_
    }
  )
)

fwrite(
  decision,
  file.path(
    TABLE_DIR,
    "GSE272362_published_CC_mapping_decision.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 9. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "GSE272362_M5_2_3_6_0_published_CC_mapping_audit_report.txt"
)

sink(report_file)

cat("GSE272362 M5.2.3.6.0 — PUBLISHED CC MAPPING AUDIT\n")
cat("==================================================\n\n")

cat("PURPOSE\n")
cat(
  "Determine whether PDAC_Updated.rds contains a metadata field that can be\n",
  "directly identified as the published K=10 CompositionCluster solution.\n\n",
  sep = ""
)

cat("KNOWN FIELD AUDIT\n")
print(known_summary)
cat("\n")

cat("DECISION SUMMARY\n")
print(decision)
cat("\n")

cat("EXACT CC1-CC10 METADATA FIELDS\n")
if (length(exact_k10_fields)) {
  print(exact_k10_fields)
} else {
  cat("None detected.\n")
}
cat("\n")

cat("CLUSTER-LIKE CANDIDATE METADATA FIELDS\n")
print(candidate_fields)
cat("\n")

cat("OBJECT MISC NAMES\n")
if (length(misc_names)) {
  print(misc_names)
} else {
  cat("No object@misc entries.\n")
}
cat("\n")

cat("INTERPRETATION RULE\n")
cat(
  "A field is NOT accepted as the published CC1-CC10 mapping merely because\n",
  "its labels are named CC1, CC2, etc. Cluster numbering is solution-specific.\n",
  "If only a K=12 field is available, published K=10 identities must be recovered\n",
  "from a genuine published annotation/mapping or reconstructed and mapped using\n",
  "the author's published cluster-composition profiles.\n\n",
  sep = ""
)

cat("NEXT STEP\n")
cat(
  "If no genuine K=10 annotation is found, do not rerun M5.2.3.6 yet. First locate\n",
  "a published/author K=10 mapping resource or reconstruct K=10 followed by explicit\n",
  "mapping to the published CC identities. Do not equate new k-means cluster IDs\n",
  "with published CC numbers by label alone.\n",
  sep = ""
)

sink()

message("")
message("M5.2.3.6.0 mapping audit complete.")
message("Main report:")
message("  ", report_file)
message("")
message("Most important tables:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_known_CC_fields_audit.tsv"
  )
)
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_cluster_candidate_fields.tsv"
  )
)
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_published_CC_mapping_decision.tsv"
  )
)
