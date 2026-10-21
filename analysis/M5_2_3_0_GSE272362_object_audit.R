#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.3.0 — GSE272362 PDAC_Updated.rds object audit
#
# Input:
#   ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/
#     GSE272362/PDAC_Updated.rds
#
# Purpose:
#   Structural audit only. No normalization, reclustering or SE inference.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
})

BASE <- "./SE_metastasis"

INPUT_FILE <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362", "PDAC_Updated.rds"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_0_object_audit"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

if (!file.exists(INPUT_FILE)) stop("Input file not found: ", INPUT_FILE)

safe_class <- function(x) paste(class(x), collapse = ";")

top_values_string <- function(x, n = 8L) {
  xx <- as.character(x)
  xx[is.na(xx)] <- "<NA>"
  tab <- sort(table(xx), decreasing = TRUE)
  if (!length(tab)) return("")
  k <- min(n, length(tab))
  paste(
    paste0(names(tab)[seq_len(k)], " (n=", as.integer(tab[seq_len(k)]), ")"),
    collapse = " | "
  )
}

message("Reading large object: ", INPUT_FILE)
t0 <- Sys.time()
obj <- readRDS(INPUT_FILE)
read_minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
message("Loaded in ", sprintf("%.2f", read_minutes), " min.")

# ------------------------------------------------------------------------------
# 1. Basic object
# ------------------------------------------------------------------------------

basic <- data.table(
  InputFile = INPUT_FILE,
  FileSizeGB = file.info(INPUT_FILE)$size / 1024^3,
  ObjectClass = safe_class(obj),
  InstalledSeurat = as.character(packageVersion("Seurat")),
  InstalledSeuratObject = as.character(packageVersion("SeuratObject")),
  ReadMinutes = read_minutes,
  nCells = ncol(obj),
  nFeaturesDefaultAssay = nrow(obj),
  DefaultAssay = DefaultAssay(obj)
)

fwrite(
  basic,
  file.path(TABLE_DIR, "GSE272362_object_basic_audit.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 2. Assays and layers
# ------------------------------------------------------------------------------

assay_rows <- list()

for (a in Assays(obj)) {

  aa <- obj[[a]]
  layers <- tryCatch(Layers(aa), error = function(e) character())

  if (!length(layers)) layers <- NA_character_

  for (ly in layers) {

    dd <- if (is.na(ly)) {
      NA_character_
    } else {
      tryCatch(
        paste(
          dim(
            SeuratObject::LayerData(
              object = obj,
              assay = a,
              layer = ly
            )
          ),
          collapse = " x "
        ),
        error = function(e) paste0("ERROR: ", conditionMessage(e))
      )
    }

    assay_rows[[paste(a, ly, sep = "__")]] <- data.table(
      Assay = a,
      AssayClass = safe_class(aa),
      Layer = ly,
      LayerDim = dd,
      nFeatures = nrow(aa),
      nCells = ncol(aa)
    )
  }
}

assay_audit <- rbindlist(assay_rows, fill = TRUE)

fwrite(
  assay_audit,
  file.path(TABLE_DIR, "GSE272362_assay_layer_audit.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 3. Gene IDs
# ------------------------------------------------------------------------------

gene_rows <- list()

for (a in Assays(obj)) {

  g <- rownames(obj[[a]])

  gene_rows[[a]] <- data.table(
    Assay = a,
    nGenes = length(g),
    ENSGFraction = mean(grepl("^ENSG[0-9]+", g)),
    nMTprefix = sum(grepl("^MT-", g, ignore.case = TRUE)),
    ExampleGenes = paste(head(g, 20), collapse = ", ")
  )
}

gene_audit <- rbindlist(gene_rows, fill = TRUE)

fwrite(
  gene_audit,
  file.path(TABLE_DIR, "GSE272362_gene_identifier_audit.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 4. Metadata
# ------------------------------------------------------------------------------

md <- obj[[]]

meta_summary <- rbindlist(
  lapply(names(md), function(nm) {
    x <- md[[nm]]
    data.table(
      Column = nm,
      Class = safe_class(x),
      nUnique = uniqueN(x, na.rm = FALSE),
      nNA = sum(is.na(x)),
      FractionNA = mean(is.na(x)),
      TopValues = top_values_string(x, 8L)
    )
  }),
  fill = TRUE
)

fwrite(
  meta_summary,
  file.path(TABLE_DIR, "GSE272362_metadata_column_summary.tsv"),
  sep = "\t"
)

candidate_pattern <- paste(
  c(
    "sample","patient","subject","donor","slide","section","slice","library",
    "tissue","site","organ","status","condition","group","disease",
    "tumou?r","cancer","met","metast","primary","normal","adjacent","para",
    "region","cluster","annotation","celltype","cell_type","batch",
    "orig.ident","dataset"
  ),
  collapse = "|"
)

candidate_cols <- names(md)[
  grepl(candidate_pattern, names(md), ignore.case = TRUE)
]

candidate_meta <- meta_summary[Column %in% candidate_cols]

fwrite(
  candidate_meta,
  file.path(TABLE_DIR, "GSE272362_candidate_metadata_fields.tsv"),
  sep = "\t"
)

status_pattern <- paste(
  c("primary","prim","metast","liver","lm","normal","adjacent","para","tumor","tumour","pdac","pancrea"),
  collapse = "|"
)

status_rows <- list()

for (nm in candidate_cols) {
  vals <- unique(as.character(md[[nm]]))
  vals <- vals[!is.na(vals)]
  hits <- vals[grepl(status_pattern, vals, ignore.case = TRUE)]
  if (length(hits)) {
    status_rows[[nm]] <- data.table(
      Column = nm,
      nCandidateValues = length(hits),
      CandidateValues = paste(head(hits, 50), collapse = " | ")
    )
  }
}

status_candidates <- if (length(status_rows)) {
  rbindlist(status_rows, fill = TRUE)
} else {
  data.table(
    Column = character(),
    nCandidateValues = integer(),
    CandidateValues = character()
  )
}

fwrite(
  status_candidates,
  file.path(TABLE_DIR, "GSE272362_candidate_status_values.tsv"),
  sep = "\t"
)

sample_like <- candidate_meta[
  nUnique >= 2 & nUnique <= 100 & FractionNA < 0.5
]

fwrite(
  sample_like,
  file.path(TABLE_DIR, "GSE272362_sample_like_metadata_fields.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 5. Reductions / graphs / clustering / processing state
# ------------------------------------------------------------------------------

reds <- tryCatch(Reductions(obj), error = function(e) character())

red_audit <- if (length(reds)) {
  rbindlist(
    lapply(reds, function(r) {
      dd <- tryCatch(dim(Embeddings(obj, r)), error = function(e) c(NA, NA))
      data.table(
        Reduction = r,
        ReductionClass = safe_class(obj[[r]]),
        nCells = dd[1],
        nDimensions = dd[2]
      )
    }),
    fill = TRUE
  )
} else {
  data.table()
}

fwrite(
  red_audit,
  file.path(TABLE_DIR, "GSE272362_reduction_audit.tsv"),
  sep = "\t"
)

graphs <- tryCatch(Graphs(obj), error = function(e) character())

fwrite(
  data.table(Graph = graphs),
  file.path(TABLE_DIR, "GSE272362_graph_audit.tsv"),
  sep = "\t"
)

cluster_cols <- names(md)[
  grepl("seurat_clusters|cluster|ident", names(md), ignore.case = TRUE)
]

cluster_audit <- meta_summary[Column %in% cluster_cols]

fwrite(
  cluster_audit,
  file.path(TABLE_DIR, "GSE272362_cluster_field_audit.tsv"),
  sep = "\t"
)

command_names <- tryCatch(names(obj@commands), error = function(e) character())

processing <- data.table(
  HasRNA = "RNA" %in% Assays(obj),
  HasSpatial = "Spatial" %in% Assays(obj),
  HasSCT = "SCT" %in% Assays(obj),
  HasPCA = "pca" %in% reds,
  HasUMAP = "umap" %in% reds,
  HasGraphs = length(graphs) > 0,
  HasClusterMetadata = length(cluster_cols) > 0,
  nCommands = length(command_names),
  CommandNames = paste(head(command_names, 50), collapse = " | ")
)

fwrite(
  processing,
  file.path(TABLE_DIR, "GSE272362_processing_state_audit.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 6. Spatial images / FOVs
# ------------------------------------------------------------------------------

images <- tryCatch(Images(obj), error = function(e) character())

image_rows <- list()
image_meta_rows <- list()

for (im in images) {

  img <- obj[[im]]

  img_cells <- tryCatch(
    Cells(img),
    error = function(e) character()
  )

  coord_dim <- tryCatch(
    paste(dim(GetTissueCoordinates(img)), collapse = " x "),
    error = function(e) NA_character_
  )

  image_rows[[im]] <- data.table(
    ImageName = im,
    ImageClass = safe_class(img),
    nSpots = length(img_cells),
    CoordinateDim = coord_dim
  )

  img_cells <- intersect(img_cells, rownames(md))

  if (length(img_cells) && length(candidate_cols)) {

    md_sub <- md[img_cells, , drop = FALSE]

    for (nm in candidate_cols) {

      image_meta_rows[[paste(im, nm, sep = "__")]] <- data.table(
        ImageName = im,
        nSpots = length(img_cells),
        MetadataColumn = nm,
        nUnique = uniqueN(md_sub[[nm]], na.rm = FALSE),
        TopValues = top_values_string(md_sub[[nm]], 10L)
      )
    }
  }
}

image_audit <- if (length(image_rows)) {
  rbindlist(image_rows, fill = TRUE)
} else {
  data.table()
}

image_meta <- if (length(image_meta_rows)) {
  rbindlist(image_meta_rows, fill = TRUE)
} else {
  data.table()
}

fwrite(
  image_audit,
  file.path(TABLE_DIR, "GSE272362_spatial_image_audit.tsv"),
  sep = "\t"
)

fwrite(
  image_meta,
  file.path(TABLE_DIR, "GSE272362_image_metadata_summary.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 7. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "GSE272362_M5_2_3_0_object_audit_report.txt"
)

sink(report_file)

cat("GSE272362 M5.2.3.0 — PDAC_Updated.rds OBJECT AUDIT\n")
cat("===================================================\n\n")

cat("BASIC OBJECT\n")
print(basic)
cat("\n")

cat("ASSAYS / LAYERS\n")
print(assay_audit)
cat("\n")

cat("GENE IDENTIFIERS\n")
print(gene_audit)
cat("\n")

cat("PROCESSING STATE\n")
print(processing)
cat("\n")

cat("REDUCTIONS\n")
print(red_audit)
cat("\n")

cat("SPATIAL IMAGES / FOVs\n")
print(image_audit)
cat("\n")

cat("CANDIDATE BIOLOGICAL METADATA FIELDS\n")
print(candidate_meta)
cat("\n")

cat("CANDIDATE STATUS VALUES\n")
print(status_candidates)
cat("\n")

cat("SAMPLE-LIKE METADATA FIELDS\n")
print(sample_like)
cat("\n")

cat("CLUSTER / IDENT FIELDS\n")
print(cluster_audit)
cat("\n")

cat("IMPORTANT\n")
cat(
  "This script does not assign PT, LM, adjacent, normal, tumor or boundary labels.\n",
  "The next analysis should be designed only after reviewing the existing\n",
  "metadata and image/FOV structure identified here.\n\n",
  sep = ""
)

cat("PRIORITY OUTPUTS TO REVIEW\n")
cat("1. GSE272362_candidate_metadata_fields.tsv\n")
cat("2. GSE272362_candidate_status_values.tsv\n")
cat("3. GSE272362_sample_like_metadata_fields.tsv\n")
cat("4. GSE272362_image_metadata_summary.tsv\n")
cat("5. GSE272362_spatial_image_audit.tsv\n")
cat("6. GSE272362_assay_layer_audit.tsv\n")

sink()

message("GSE272362 object audit complete.")
message("Report: ", report_file)
