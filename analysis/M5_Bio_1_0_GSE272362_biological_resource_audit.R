#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.1.0 — GSE272362 biological-resource audit
#
# Purpose:
#   Audit PDAC_Updated.rds before any new biological analysis.
#
# This script does NOT perform SE5/SE7 association testing, DE, pathway
# screening, or new biological scoring. It only inventories dataset-native
# biological resources already stored in the object.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

cat("\n============================================================\n")
cat("M5-Bio.1.0 — GSE272362 biological-resource audit\n")
cat("============================================================\n\n")

BASE <- "./SE_metastasis"

INPUT_RDS <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362", "PDAC_Updated.rds"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring",
  "M5_Bio_1_0_GSE272362_resource_audit"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(INPUT_RDS)) {
  stop("Missing input object: ", INPUT_RDS)
}

safe <- function(expr, default = NULL) {
  tryCatch(expr, error = function(e) default)
}

collapse_chr <- function(x) {
  if (is.null(x) || length(x) == 0) return("")
  paste(as.character(x), collapse = "; ")
}

get_assay_layers <- function(assay_obj) {
  out <- character()

  if (requireNamespace("SeuratObject", quietly = TRUE)) {
    out <- safe(SeuratObject::Layers(assay_obj), character())
  }

  if (length(out) == 0) {
    sn <- safe(slotNames(assay_obj), character())
    out <- intersect(sn, c("counts", "data", "scale.data"))
  }

  unique(out)
}

get_assay_features <- function(assay_obj) {
  rn <- safe(rownames(assay_obj), NULL)
  if (!is.null(rn) && length(rn) > 0) return(rn)

  layers <- get_assay_layers(assay_obj)

  for (lay in layers) {
    m <- NULL

    if (requireNamespace("SeuratObject", quietly = TRUE)) {
      m <- safe(
        SeuratObject::LayerData(assay_obj, layer = lay),
        NULL
      )
    }

    if (!is.null(m) && !is.null(rownames(m))) {
      return(rownames(m))
    }
  }

  character()
}

get_assay_dim <- function(assay_obj) {
  d <- safe(dim(assay_obj), NULL)

  if (!is.null(d) && length(d) == 2) {
    return(c(nFeatures = d[1], nCells = d[2]))
  }

  feats <- get_assay_features(assay_obj)
  cells <- safe(colnames(assay_obj), character())

  c(
    nFeatures = length(feats),
    nCells = length(cells)
  )
}

pattern_table <- function(strings, source_name) {

  patterns <- list(
    RCTD = "(?i)rctd|weight",
    Fibroblast_CAF = "(?i)fibro|caf|mycaf|icaf|stellate",
    Immune = "(?i)immune|lymph|t[_ .-]?nk|tcell|t_cell|bcell|b_cell|cd4|cd8|nk|myeloid|macroph|mono|neutro|dc",
    Epithelial_Tumor = "(?i)epithelial|tumou?r|malignan|cancer|ductal|ep_",
    Hepatic = "(?i)hepat|liver|clec4g|lsec",
    PROGENy_Pathway = "(?i)progeny|pathway|egfr|mapk|pi3k|tgfb|tnfa|nfkb|hypoxia|vegf|trail|wnt|jak|stat|p53",
    CompositionCluster = "(?i)composition.?cluster|comp.?cluster|cluster.?composition|cc_?[0-9]+",
    SE = "(?i)^se[0-9]+$|spatial.?ecotype|ecotype"
  )

  rbindlist(
    lapply(names(patterns), function(nm) {

      hit <- grep(
        patterns[[nm]],
        strings,
        value = TRUE,
        perl = TRUE
      )

      data.table(
        Source = source_name,
        PatternClass = nm,
        nMatches = length(hit),
        Matches = collapse_chr(hit)
      )
    }),
    fill = TRUE
  )
}

flatten_named_object <- function(
  x,
  prefix = "",
  depth = 0,
  max_depth = 3
) {

  if (depth > max_depth) return(data.table())

  nm <- safe(names(x), NULL)

  if (is.null(nm) || length(nm) == 0) {
    return(data.table())
  }

  rbindlist(
    lapply(nm, function(n) {

      obj <- safe(x[[n]], NULL)

      path <- if (prefix == "") {
        n
      } else {
        paste0(prefix, "$", n)
      }

      dd <- safe(dim(obj), NULL)

      row <- data.table(
        Path = path,
        Class = collapse_chr(class(obj)),
        Length = safe(length(obj), NA_integer_),
        Dim = if (is.null(dd)) "" else paste(dd, collapse = " x ")
      )

      child <- data.table()

      if (
        !is.null(obj) &&
        (is.list(obj) || is.environment(obj)) &&
        depth < max_depth
      ) {
        child <- flatten_named_object(
          obj,
          prefix = path,
          depth = depth + 1,
          max_depth = max_depth
        )
      }

      rbind(row, child, fill = TRUE)
    }),
    fill = TRUE
  )
}

# ------------------------------------------------------------------------------
# Load object
# ------------------------------------------------------------------------------

cat("Loading: ", INPUT_RDS, "\n", sep = "")

obj <- readRDS(INPUT_RDS)

obj_class <- class(obj)
n_spots <- safe(ncol(obj), NA_integer_)
n_features_default <- safe(nrow(obj), NA_integer_)

cat(
  "Object class: ",
  paste(obj_class, collapse = ", "),
  "\n",
  sep = ""
)

cat(
  "Default dimensions: ",
  n_features_default,
  " features x ",
  n_spots,
  " spots\n\n",
  sep = ""
)

# ------------------------------------------------------------------------------
# Metadata audit
# ------------------------------------------------------------------------------

meta <- safe(obj@meta.data, NULL)

if (is.null(meta)) {
  meta <- safe(obj[[]], NULL)
}

if (is.null(meta)) {
  stop("Could not retrieve object metadata.")
}

meta_cols <- colnames(meta)

meta_summary <- data.table(
  Column = meta_cols,
  Class = vapply(
    meta,
    function(x) paste(class(x), collapse = ";"),
    character(1)
  ),
  nUnique = vapply(
    meta,
    function(x) uniqueN(x),
    integer(1)
  ),
  nMissing = vapply(
    meta,
    function(x) sum(is.na(x)),
    integer(1)
  )
)

fwrite(
  meta_summary,
  file.path(TABLE_DIR, "metadata_columns_audit.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# Assay audit
# ------------------------------------------------------------------------------

assay_names <- safe(names(obj@assays), character())

assay_summary <- rbindlist(
  lapply(assay_names, function(a) {

    aa <- safe(obj[[a]], NULL)
    dims <- get_assay_dim(aa)
    layers <- get_assay_layers(aa)
    feats <- get_assay_features(aa)

    data.table(
      Assay = a,
      Class = collapse_chr(class(aa)),
      nFeatures = unname(dims["nFeatures"]),
      nCells = unname(dims["nCells"]),
      Layers = collapse_chr(layers),
      FirstFeatures = collapse_chr(head(feats, 20))
    )
  }),
  fill = TRUE
)

if (nrow(assay_summary) == 0) {
  assay_summary <- data.table(
    Assay = character(),
    Class = character(),
    nFeatures = integer(),
    nCells = integer(),
    Layers = character(),
    FirstFeatures = character()
  )
}

fwrite(
  assay_summary,
  file.path(TABLE_DIR, "assay_summary.tsv"),
  sep = "\t"
)

assay_pattern_scan <- rbindlist(
  lapply(assay_names, function(a) {

    aa <- safe(obj[[a]], NULL)
    feats <- get_assay_features(aa)

    pattern_table(
      feats,
      paste0("Assay:", a)
    )
  }),
  fill = TRUE
)

if (nrow(assay_pattern_scan) == 0) {
  assay_pattern_scan <- data.table(
    Source = character(),
    PatternClass = character(),
    nMatches = integer(),
    Matches = character()
  )
}

fwrite(
  assay_pattern_scan,
  file.path(TABLE_DIR, "assay_feature_pattern_scan.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# Metadata biological-resource scan
# ------------------------------------------------------------------------------

metadata_pattern_scan <- pattern_table(
  meta_cols,
  "Metadata"
)

fwrite(
  metadata_pattern_scan,
  file.path(TABLE_DIR, "metadata_pattern_scan.tsv"),
  sep = "\t"
)

bio_meta_regex <- paste(
  c(
    "rctd", "weight",
    "fibro", "caf", "mycaf", "icaf",
    "immune", "lymph", "t_nk", "tcell", "bcell",
    "cd4", "cd8", "nk",
    "myeloid", "macroph", "mono", "neutro", "dc",
    "epithelial", "tumor", "tumour", "malignan", "ductal",
    "hepat", "liver", "clec4g", "lsec",
    "progeny", "pathway",
    "composition", "cc_",
    "^se[0-9]+$", "ecotype"
  ),
  collapse = "|"
)

bio_meta_cols <- grep(
  bio_meta_regex,
  meta_cols,
  value = TRUE,
  ignore.case = TRUE,
  perl = TRUE
)

if (length(bio_meta_cols) > 0) {

  bio_meta_audit <- rbindlist(
    lapply(bio_meta_cols, function(nm) {

      x <- meta[[nm]]

      q <- if (is.numeric(x)) {
        suppressWarnings(
          quantile(
            x,
            probs = c(0, 0.25, 0.5, 0.75, 1),
            na.rm = TRUE,
            names = FALSE
          )
        )
      } else {
        rep(NA_real_, 5)
      }

      data.table(
        Column = nm,
        Class = collapse_chr(class(x)),
        nUnique = uniqueN(x),
        nMissing = sum(is.na(x)),
        Min = q[1],
        Q25 = q[2],
        Median = q[3],
        Q75 = q[4],
        Max = q[5],
        ExampleValues = collapse_chr(
          head(unique(as.character(x)), 15)
        )
      )
    }),
    fill = TRUE
  )

} else {

  bio_meta_audit <- data.table(
    Column = character(),
    Class = character(),
    nUnique = integer(),
    nMissing = integer(),
    Min = numeric(),
    Q25 = numeric(),
    Median = numeric(),
    Q75 = numeric(),
    Max = numeric(),
    ExampleValues = character()
  )
}

fwrite(
  bio_meta_audit,
  file.path(
    TABLE_DIR,
    "candidate_biological_metadata_fields.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# Reductions / images / graphs
# ------------------------------------------------------------------------------

reductions <- safe(names(obj@reductions), character())
images <- safe(names(obj@images), character())
graphs <- safe(names(obj@graphs), character())

reduction_summary <- rbindlist(
  lapply(reductions, function(r) {

    rr <- safe(obj[[r]], NULL)
    emb <- safe(rr@cell.embeddings, NULL)

    data.table(
      Reduction = r,
      Class = collapse_chr(class(rr)),
      Dimensions = if (is.null(emb)) {
        ""
      } else {
        paste(dim(emb), collapse = " x ")
      },
      FirstAxes = if (is.null(emb)) {
        ""
      } else {
        collapse_chr(head(colnames(emb), 20))
      }
    )
  }),
  fill = TRUE
)

if (nrow(reduction_summary) == 0) {
  reduction_summary <- data.table(
    Reduction = character(),
    Class = character(),
    Dimensions = character(),
    FirstAxes = character()
  )
}

fwrite(
  reduction_summary,
  file.path(TABLE_DIR, "reduction_summary.tsv"),
  sep = "\t"
)

fwrite(
  data.table(Image = images),
  file.path(TABLE_DIR, "image_names.tsv"),
  sep = "\t"
)

fwrite(
  data.table(Graph = graphs),
  file.path(TABLE_DIR, "graph_names.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# misc / tools
# ------------------------------------------------------------------------------

misc_obj <- safe(obj@misc, list())
tools_obj <- safe(obj@tools, list())

misc_tree <- flatten_named_object(
  misc_obj,
  prefix = "misc",
  max_depth = 3
)

tools_tree <- flatten_named_object(
  tools_obj,
  prefix = "tools",
  max_depth = 3
)

if (nrow(misc_tree) == 0) {
  misc_tree <- data.table(
    Path = character(),
    Class = character(),
    Length = integer(),
    Dim = character()
  )
}

if (nrow(tools_tree) == 0) {
  tools_tree <- data.table(
    Path = character(),
    Class = character(),
    Length = integer(),
    Dim = character()
  )
}

fwrite(
  misc_tree,
  file.path(TABLE_DIR, "misc_tree_audit.tsv"),
  sep = "\t"
)

fwrite(
  tools_tree,
  file.path(TABLE_DIR, "tools_tree_audit.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# High-priority resource presence
# ------------------------------------------------------------------------------

all_names <- unique(
  c(
    meta_cols,
    assay_names,
    reductions,
    images,
    graphs,
    misc_tree$Path,
    tools_tree$Path
  )
)

high_priority_patterns <- data.table(
  Resource = c(
    "RCTD",
    "PROGENy",
    "CAF_fibroblast",
    "Immune_myeloid_lymphoid",
    "Epithelial_tumor",
    "Hepatic_host",
    "CompositionCluster",
    "SpatialEcotype"
  ),
  Regex = c(
    "(?i)rctd|weight",
    "(?i)progeny",
    "(?i)fibro|caf|mycaf|icaf|stellate",
    "(?i)immune|lymph|t[_ .-]?nk|tcell|bcell|cd4|cd8|myeloid|macroph|mono|neutro|dc",
    "(?i)epithelial|tumou?r|malignan|ductal",
    "(?i)hepat|liver|clec4g|lsec",
    "(?i)composition.?cluster|comp.?cluster|cc_?[0-9]+",
    "(?i)spatial.?ecotype|ecotype|^se[0-9]+$"
  )
)

resource_presence <- rbindlist(
  lapply(
    seq_len(nrow(high_priority_patterns)),
    function(i) {

      rr <- high_priority_patterns[i]

      hits <- grep(
        rr$Regex,
        all_names,
        value = TRUE,
        perl = TRUE
      )

      data.table(
        Resource = rr$Resource,
        PresentInObject = length(hits) > 0,
        nMatches = length(hits),
        Matches = collapse_chr(hits)
      )
    }
  ),
  fill = TRUE
)

fwrite(
  resource_presence,
  file.path(
    TABLE_DIR,
    "high_priority_resource_presence.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# Composition-cluster audit
# ------------------------------------------------------------------------------

cc_cols <- grep(
  "(?i)composition.?cluster|comp.?cluster|^cc_?[0-9]*$|cluster",
  meta_cols,
  value = TRUE,
  perl = TRUE
)

if (length(cc_cols) > 0) {

  cc_audit <- rbindlist(
    lapply(cc_cols, function(nm) {

      x <- meta[[nm]]
      vals <- sort(unique(as.character(x)))

      data.table(
        Column = nm,
        nUnique = length(vals),
        Values = collapse_chr(head(vals, 100))
      )
    }),
    fill = TRUE
  )

} else {

  cc_audit <- data.table(
    Column = character(),
    nUnique = integer(),
    Values = character()
  )
}

fwrite(
  cc_audit,
  file.path(
    TABLE_DIR,
    "composition_cluster_metadata_audit.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# Sample / section identifiers
# ------------------------------------------------------------------------------

id_regex <- "(?i)sample|patient|section|slide|dataset|study|status|tissue|organ|metast|primary|tumou?r"

id_cols <- grep(
  id_regex,
  meta_cols,
  value = TRUE,
  perl = TRUE
)

if (length(id_cols) > 0) {

  id_audit <- rbindlist(
    lapply(id_cols, function(nm) {

      x <- meta[[nm]]

      data.table(
        Column = nm,
        nUnique = uniqueN(x),
        nMissing = sum(is.na(x)),
        ExampleValues = collapse_chr(
          head(unique(as.character(x)), 40)
        )
      )
    }),
    fill = TRUE
  )

} else {

  id_audit <- data.table(
    Column = character(),
    nUnique = integer(),
    nMissing = integer(),
    ExampleValues = character()
  )
}

fwrite(
  id_audit,
  file.path(
    TABLE_DIR,
    "sample_section_identifier_audit.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# Minimal decision table
# ------------------------------------------------------------------------------

present_for <- function(resource_name) {
  x <- resource_presence[
    Resource == resource_name,
    PresentInObject
  ]
  length(x) == 1 && isTRUE(x)
}

decision <- data.table(
  BiologicalLayer = c(
    "RCTD cell-type weights",
    "PROGENy pathway activity",
    "CAF/fibroblast annotation or score",
    "Immune/myeloid/lymphoid annotation or score",
    "Epithelial/tumor annotation or score",
    "Hepatic/host annotation or score",
    "Published composition-cluster labels"
  ),
  DetectedInObject = c(
    present_for("RCTD"),
    present_for("PROGENy"),
    present_for("CAF_fibroblast"),
    present_for("Immune_myeloid_lymphoid"),
    present_for("Epithelial_tumor"),
    present_for("Hepatic_host"),
    nrow(cc_audit) > 0
  ),
  ProposedM5BioRole = c(
    "High priority if explicit continuous weights are present",
    "Secondary only; use only if needed after multicellular context is established",
    "High priority for SE5 biological anchoring",
    "High priority for SE7 biological anchoring",
    "Contextual support for host-tumor mixture interpretation",
    "High priority for SE7 transition/host integration",
    "Required contextual axis already used in frozen M5 spatial analysis"
  ),
  ActionAfterAudit = c(
    "Inspect exact fields/assay before formal analysis",
    "Do not import/rescore unless clearly necessary",
    "Prefer dataset-native annotation over a new CAF signature",
    "Prefer dataset-native annotation over a new immune-state screen",
    "Use as contextual support, not a new screen",
    "Use only if dataset-native and interpretable",
    "Reuse validated K=10 mapping; do not redefine"
  )
)

fwrite(
  decision,
  file.path(
    TABLE_DIR,
    "M5Bio_resource_decision_table.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_1_0_GSE272362_resource_audit_report.txt"
)

sink(report_file)

cat("M5-Bio.1.0 — GSE272362 BIOLOGICAL RESOURCE AUDIT\n")
cat("=================================================\n\n")

cat("INPUT\n")
cat(INPUT_RDS, "\n\n")

cat("OBJECT\n")
cat(
  "Class: ",
  collapse_chr(obj_class),
  "\n",
  sep = ""
)
cat(
  "Default dimensions: ",
  n_features_default,
  " x ",
  n_spots,
  "\n\n",
  sep = ""
)

cat("ASSAYS\n")
print(assay_summary)
cat("\n")

cat("REDUCTIONS\n")
print(reduction_summary)
cat("\n")

cat("IMAGES\n")
print(data.table(Image = images))
cat("\n")

cat("GRAPHS\n")
print(data.table(Graph = graphs))
cat("\n")

cat("HIGH-PRIORITY RESOURCE PRESENCE\n")
print(resource_presence)
cat("\n")

cat("CANDIDATE BIOLOGICAL METADATA FIELDS\n")
if (nrow(bio_meta_audit) > 0) {
  print(bio_meta_audit)
} else {
  cat("No obvious biological fields detected by name.\n")
}
cat("\n")

cat("COMPOSITION-CLUSTER METADATA\n")
if (nrow(cc_audit) > 0) {
  print(cc_audit)
} else {
  cat("No obvious composition-cluster field detected.\n")
}
cat("\n")

cat("SAMPLE / SECTION IDENTIFIERS\n")
print(id_audit)
cat("\n")

cat("MISC TREE\n")
print(misc_tree)
cat("\n")

cat("TOOLS TREE\n")
print(tools_tree)
cat("\n")

cat("RESOURCE DECISION TABLE\n")
print(decision)
cat("\n")

cat("INTERPRETATION BOUNDARY\n")
cat(
  "- This audit does not establish any biological association with SE5 or SE7.\n",
  "- Name-based detection is only resource discovery; detected fields must be\n",
  "  inspected before quantitative use.\n",
  "- Dataset-native biological annotations are preferred over newly constructed scores.\n",
  "- No broad pathway or cell-state screen should be started from this audit.\n",
  "- Formal M5-Bio.1 must remain SE5/SE7-centered and context-based.\n",
  sep = ""
)

sink()

cat("\nAudit complete.\n\n")
cat("Priority outputs:\n")
cat(
  "  ",
  file.path(TABLE_DIR, "high_priority_resource_presence.tsv"),
  "\n",
  sep = ""
)
cat(
  "  ",
  file.path(TABLE_DIR, "candidate_biological_metadata_fields.tsv"),
  "\n",
  sep = ""
)
cat(
  "  ",
  file.path(TABLE_DIR, "assay_summary.tsv"),
  "\n",
  sep = ""
)
cat(
  "  ",
  file.path(TABLE_DIR, "composition_cluster_metadata_audit.tsv"),
  "\n",
  sep = ""
)
cat(
  "  ",
  file.path(TABLE_DIR, "M5Bio_resource_decision_table.tsv"),
  "\n",
  sep = ""
)
cat(
  "  ",
  report_file,
  "\n",
  sep = ""
)

cat(
  "\nDo not proceed to formal SE5/SE7 biology until these audit outputs are reviewed.\n"
)
