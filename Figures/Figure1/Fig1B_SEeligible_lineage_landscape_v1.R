#!/usr/bin/env Rscript

# Figure 1B — Pan-cancer single-cell / SE-eligible lineage landscape
# NOTE v2: UMAP enlarged; coverage axis zoomed to 80–100%; right labels include sample coverage and cell counts; clipping fixed.
# Version: v2
# Purpose:
#   1) 30,000-cell downsample UMAP highlighting the 9 Spatial EcoTyper-eligible lineages
#   2) Compact sample-coverage summary for the 9 lineages
#
# Design principles:
#   - No biological re-analysis; use frozen metadata / original UMAP coordinates only.
#   - Other/NonSE cells are shown in light grey.
#   - Right-hand coverage plot doubles as the lineage key, so the UMAP does not need a large legend.
#   - Arial, 6–8 pt, publication-sized output.
#
# Expected project root:
#   ./SE_metastasis
#
# The script searches for:
#   metadata/harmonized/01_panCancer_LM/cell_metadata_master.tsv.gz
#   data/source/**/scPLM*.h5ad
# and, when necessary, lineage-mapped metadata containing SpatialEcoTyperCellType.
#
# Outputs:
#   ./SE_metastasis/results/Figure1/Fig1B_SEeligible_lineage_landscape_v2.pdf
#   ./SE_metastasis/results/Figure1/Fig1B_SEeligible_lineage_landscape_v2.png
#   ./SE_metastasis/results/Figure1/Fig1B_lineage_coverage_v2.tsv
#   ./SE_metastasis/results/Figure1/Fig1B_downsample_cells_v2.tsv.gz

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(rhdf5)
})

# -----------------------------
# 0. Global settings
# -----------------------------
PROJECT_DIR <- "./SE_metastasis"
OUT_DIR <- file.path(PROJECT_DIR, "results", "Figure1")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

SEED <- 20260929L
N_SHOW <- 30000L
FONT_FAMILY <- "Arial"

# Publication-oriented panel size; adjust only at final figure assembly if necessary.
OUT_WIDTH_MM <- 94
OUT_HEIGHT_MM <- 56

# Nine official Spatial EcoTyper reference lineages used in this project.
LINEAGES <- c(
  "B", "CD4T", "CD8T", "NK", "Plasma",
  "Macrophage", "DC", "Fibroblast", "Endothelial"
)

# Stable, distinct lineage palette. Keep this mapping fixed for later figure revisions.
LINEAGE_COLORS <- c(
  B           = "#4E79A7",
  CD4T        = "#59A14F",
  CD8T        = "#2A9D8F",
  NK          = "#8E6CBE",
  Plasma      = "#E76F51",
  Macrophage  = "#B565A7",
  DC          = "#F28E2B",
  Fibroblast  = "#D1495B",
  Endothelial = "#76B7B2"
)
OTHER_COLOR <- "#E5E5E5"

# -----------------------------
# 1. Helper functions
# -----------------------------
first_existing <- function(paths) {
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0L) return(NA_character_)
  hit[[1L]]
}

find_files <- function(root, pattern) {
  if (!dir.exists(root)) return(character())
  list.files(root, pattern = pattern, recursive = TRUE,
             full.names = TRUE, ignore.case = TRUE)
}

pick_column <- function(dt, candidates, required = TRUE, what = "column") {
  hit <- candidates[candidates %in% names(dt)]
  if (length(hit) > 0L) return(hit[[1L]])
  if (required) {
    stop(
      sprintf(
        "Cannot find %s. Tried: %s\nAvailable columns include: %s",
        what,
        paste(candidates, collapse = ", "),
        paste(head(names(dt), 40), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  NA_character_
}

read_metadata <- function(path) {
  message("Reading metadata: ", path)
  fread(path, na.strings = c("NA", "", "NaN"))
}

# Read UMAP from H5AD without loading the full expression matrix.
read_h5ad_umap <- function(h5ad_path) {
  message("Reading CellID + X_umap from H5AD: ", h5ad_path)

  ids <- h5read(h5ad_path, "/obs/_index")
  ids <- as.character(ids)

  um <- h5read(h5ad_path, "/obsm/X_umap")
  um <- as.matrix(um)

  if (nrow(um) == 2L && ncol(um) == length(ids)) {
    um <- t(um)
  }
  if (ncol(um) != 2L || nrow(um) != length(ids)) {
    stop(
      sprintf(
        "Unexpected X_umap dimensions: %s; expected %d x 2.",
        paste(dim(um), collapse = " x "), length(ids)
      ),
      call. = FALSE
    )
  }

  data.table(
    CellID = ids,
    UMAP1 = um[, 1],
    UMAP2 = um[, 2]
  )
}

# If master metadata does not yet contain the Spatial EcoTyper lineage mapping,
# collect mapped metadata files recursively and merge by CellID.
load_lineage_mapping <- function(project_dir) {
  candidates <- unique(c(
    find_files(file.path(project_dir, "data"), "cell_metadata.*with.*SE.*\\.tsv(\\.gz)?$"),
    find_files(file.path(project_dir, "data"), "cell_metadata.*SE.*\\.tsv(\\.gz)?$"),
    find_files(file.path(project_dir, "metadata"), "cell_metadata.*SE.*\\.tsv(\\.gz)?$")
  ))

  if (length(candidates) == 0L) return(NULL)

  message("Found lineage-mapped metadata files: ", length(candidates))
  lst <- lapply(candidates, function(f) {
    x <- fread(f, na.strings = c("NA", "", "NaN"))
    cell_col <- pick_column(
      x,
      c("CellID", "cell_id", "Cell", "cell", "barcode", "Barcode"),
      required = FALSE
    )
    lineage_col <- pick_column(
      x,
      c(
        "SpatialEcoTyperCellType", "SpatialEcoTyper_CellType",
        "SE_CellType", "SE_celltype", "SE_lineage", "SpatialEcoTyper_lineage"
      ),
      required = FALSE
    )
    if (is.na(cell_col) || is.na(lineage_col)) return(NULL)
    x[, .(
      CellID = as.character(get(cell_col)),
      SpatialEcoTyperCellType = as.character(get(lineage_col))
    )]
  })

  lst <- Filter(Negate(is.null), lst)
  if (length(lst) == 0L) return(NULL)

  out <- unique(rbindlist(lst, use.names = TRUE, fill = TRUE), by = "CellID")
  out
}

# -----------------------------
# 2. Locate and read metadata
# -----------------------------
master_candidates <- c(
  file.path(PROJECT_DIR, "metadata", "harmonized", "01_panCancer_LM", "cell_metadata_master.tsv.gz"),
  file.path(PROJECT_DIR, "metadata", "harmonized", "01_panCancer_LM", "cell_metadata_master.tsv"),
  file.path(PROJECT_DIR, "data", "standardized", "01_panCancer_LM", "scRNA", "cell_metadata_master.tsv.gz")
)
MASTER_META <- first_existing(master_candidates)

if (is.na(MASTER_META)) {
  extra <- unique(c(
    find_files(file.path(PROJECT_DIR, "metadata"), "cell_metadata_master.*\\.tsv(\\.gz)?$"),
    find_files(file.path(PROJECT_DIR, "data"), "cell_metadata_master.*\\.tsv(\\.gz)?$")
  ))
  if (length(extra) > 0L) MASTER_META <- extra[[1L]]
}

if (is.na(MASTER_META)) {
  stop("Cannot locate cell_metadata_master.tsv(.gz) under ./SE_metastasis.", call. = FALSE)
}

meta <- read_metadata(MASTER_META)

cell_col <- pick_column(
  meta,
  c("CellID", "cell_id", "Cell", "cell", "barcode", "Barcode"),
  what = "CellID column"
)
sample_col <- pick_column(
  meta,
  c("SampleID", "Sample_ID", "Sample_accession", "sample_id", "sample"),
  what = "SampleID column"
)

if (cell_col != "CellID") setnames(meta, cell_col, "CellID")
meta[, CellID := as.character(CellID)]

lineage_col <- pick_column(
  meta,
  c(
    "SpatialEcoTyperCellType", "SpatialEcoTyper_CellType",
    "SE_CellType", "SE_celltype", "SE_lineage", "SpatialEcoTyper_lineage"
  ),
  required = FALSE
)

if (is.na(lineage_col)) {
  mapping <- load_lineage_mapping(PROJECT_DIR)
  if (is.null(mapping)) {
    stop(
      paste0(
        "Master metadata does not contain a Spatial EcoTyper lineage column, ",
        "and no lineage-mapped metadata file could be found recursively."
      ),
      call. = FALSE
    )
  }
  meta <- merge(meta, mapping, by = "CellID", all.x = TRUE, sort = FALSE)
  lineage_col <- "SpatialEcoTyperCellType"
} else if (lineage_col != "SpatialEcoTyperCellType") {
  setnames(meta, lineage_col, "SpatialEcoTyperCellType")
  lineage_col <- "SpatialEcoTyperCellType"
}

# Normalize only naming variants; do NOT reannotate biology.
meta[, SpatialEcoTyperCellType := trimws(as.character(SpatialEcoTyperCellType))]
meta[SpatialEcoTyperCellType %in% c("", "NA", "None", "Other", "NonSE"),
     SpatialEcoTyperCellType := NA_character_]

# -----------------------------
# 3. Locate UMAP coordinates
# -----------------------------
# Prefer UMAP columns already present in metadata; otherwise read X_umap from H5AD.
umap1_col <- pick_column(meta, c("UMAP1", "UMAP_1", "umap_1", "X_umap_1"), required = FALSE)
umap2_col <- pick_column(meta, c("UMAP2", "UMAP_2", "umap_2", "X_umap_2"), required = FALSE)

if (!is.na(umap1_col) && !is.na(umap2_col)) {
  umap_dt <- meta[, .(
    CellID,
    UMAP1 = as.numeric(get(umap1_col)),
    UMAP2 = as.numeric(get(umap2_col))
  )]
} else {
  h5ad_candidates <- unique(c(
    find_files(file.path(PROJECT_DIR, "data", "source"), "scPLM.*\\.h5ad$"),
    find_files(file.path(PROJECT_DIR, "data", "raw"), "scPLM.*\\.h5ad$"),
    find_files(file.path(PROJECT_DIR, "data"), "scPLM.*\\.h5ad$")
  ))
  if (length(h5ad_candidates) == 0L) {
    stop(
      "No UMAP columns in metadata and no scPLM*.h5ad file found under ./SE_metastasis/data.",
      call. = FALSE
    )
  }
  H5AD <- h5ad_candidates[[1L]]
  umap_dt <- read_h5ad_umap(H5AD)
}

# -----------------------------
# 4. Build plotting table + QC
# -----------------------------
keep_cols <- unique(c("CellID", sample_col, "SpatialEcoTyperCellType"))
meta_small <- meta[, ..keep_cols]

# If sample_col was not literally SampleID, standardize only for plotting/QC.
if (sample_col != "SampleID") setnames(meta_small, sample_col, "SampleID")
meta_small[, SampleID := as.character(SampleID)]

plot_dt <- merge(umap_dt, meta_small, by = "CellID", all.x = TRUE, sort = FALSE)

plot_dt[, Lineage := fifelse(
  SpatialEcoTyperCellType %in% LINEAGES,
  SpatialEcoTyperCellType,
  "Other/NonSE"
)]
plot_dt[, Lineage := factor(Lineage, levels = c("Other/NonSE", LINEAGES))]

n_total <- nrow(plot_dt)
n_eligible <- plot_dt[Lineage != "Other/NonSE", .N]
eligible_pct <- 100 * n_eligible / n_total
n_samples_total <- uniqueN(plot_dt$SampleID, na.rm = TRUE)

message(sprintf("Cells in plotting table: %s", format(n_total, big.mark = ",")))
message(sprintf(
  "SE-eligible: %s (%.1f%%)",
  format(n_eligible, big.mark = ","), eligible_pct
))
message(sprintf("Unique samples: %d", n_samples_total))

# Project-specific sanity checks. Warnings only: the script still reports the actual data.
if (n_total != 460337L) {
  warning(sprintf("Expected 460,337 cells from the frozen atlas; found %d.", n_total))
}
if (n_eligible != 296185L) {
  warning(sprintf("Expected 296,185 SE-eligible cells; found %d.", n_eligible))
}

# -----------------------------
# 5. Reproducible 30k downsample
# -----------------------------
set.seed(SEED)
idx <- sample.int(n_total, size = min(N_SHOW, n_total), replace = FALSE)
show_dt <- plot_dt[idx]

# Draw grey background first, colored lineages second.
show_other <- show_dt[Lineage == "Other/NonSE"]
show_eligible <- show_dt[Lineage != "Other/NonSE"]

fwrite(
  show_dt[, .(CellID, UMAP1, UMAP2, SampleID, Lineage)],
  file.path(OUT_DIR, "Fig1B_downsample_cells_v2.tsv.gz"),
  sep = "\t"
)

# -----------------------------
# 6. Coverage summary
# -----------------------------
coverage <- plot_dt[Lineage %in% LINEAGES,
  .(
    Cells = .N,
    Samples = uniqueN(SampleID, na.rm = TRUE)
  ),
  by = .(Lineage = as.character(Lineage))
]

coverage[, SampleCoveragePct := 100 * Samples / n_samples_total]
coverage[, CellCountLabel := ifelse(
  Cells >= 1000,
  sprintf("%.1fk", Cells / 1000),
  as.character(Cells)
)]
coverage[, Label := sprintf("%d/%d · %s", Samples, n_samples_total, CellCountLabel)]
coverage[, Lineage := factor(Lineage, levels = rev(LINEAGES))]

fwrite(
  coverage[order(match(as.character(Lineage), LINEAGES))],
  file.path(OUT_DIR, "Fig1B_lineage_coverage_v2.tsv"),
  sep = "\t"
)

# -----------------------------
# 7. Plot — left UMAP
# -----------------------------
p_umap <- ggplot() +
  geom_point(
    data = show_other,
    aes(x = UMAP1, y = UMAP2),
    color = OTHER_COLOR,
    size = 0.16,
    alpha = 0.26,
    stroke = 0
  ) +
  geom_point(
    data = show_eligible,
    aes(x = UMAP1, y = UMAP2, color = Lineage),
    size = 0.23,
    alpha = 0.82,
    stroke = 0
  ) +
  scale_color_manual(values = LINEAGE_COLORS, drop = FALSE) +
  coord_equal() +
  labs(
    title = "SE-eligible lineages",
    subtitle = sprintf("30,000-cell view; Other/NonSE in grey")
  ) +
  theme_void(base_family = FONT_FAMILY, base_size = 7) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      family = FONT_FAMILY, face = "bold", size = 7.8,
      hjust = 0, margin = margin(b = 1.2, unit = "mm")
    ),
    plot.subtitle = element_text(
      family = FONT_FAMILY, size = 6.5, color = "#555555",
      hjust = 0, margin = margin(b = 1.5, unit = "mm")
    ),
    plot.margin = margin(1.0, 0.5, 1.0, 0.8, unit = "mm")
  )

# -----------------------------
# 8. Plot — right coverage summary
# -----------------------------
# Point size encodes total cell count; x encodes sample coverage.
p_cov <- ggplot(coverage, aes(x = SampleCoveragePct, y = Lineage)) +
  geom_segment(
    aes(x = 80, xend = SampleCoveragePct, yend = Lineage),
    linewidth = 0.35,
    color = "#D8D8D8"
  ) +
  geom_point(
    aes(size = Cells, fill = Lineage),
    shape = 21,
    color = "white",
    stroke = 0.35,
    alpha = 0.96
  ) +
  geom_text(
    aes(label = Label),
    hjust = 0,
    nudge_x = 0.7,
    family = FONT_FAMILY,
    size = 6 / ggplot2::.pt,
    color = "#333333"
  ) +
  scale_fill_manual(values = LINEAGE_COLORS, drop = FALSE) +
  scale_size_continuous(range = c(2.0, 3.7), guide = "none") +
  scale_x_continuous(
    limits = c(80, 120),
    breaks = c(80, 90, 100),
    labels = c("80", "90", "100"),
    expand = c(0, 0)
  ) +
  labs(
    title = "Lineage coverage",
    subtitle = sprintf(
      "%s cells eligible (%.1f%%)",
      format(n_eligible, big.mark = ","),
      eligible_pct
    ),
    x = "Sample coverage (%)",
    y = NULL
  ) +
  theme_classic(base_family = FONT_FAMILY, base_size = 7) +
  theme(
    legend.position = "none",
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_text(
      family = FONT_FAMILY, size = 6.3, color = "#222222",
      margin = margin(r = 1.2, unit = "mm")
    ),
    axis.text.x = element_text(
      family = FONT_FAMILY, size = 6, color = "#333333"
    ),
    axis.title.x = element_text(
      family = FONT_FAMILY, size = 6.5,
      margin = margin(t = 1.0, unit = "mm")
    ),
    plot.title = element_text(
      family = FONT_FAMILY, face = "bold", size = 7.8,
      margin = margin(b = 1.2, unit = "mm")
    ),
    plot.subtitle = element_text(
      family = FONT_FAMILY, size = 6.5, color = "#555555",
      margin = margin(b = 1.5, unit = "mm")
    ),
    plot.margin = margin(1.0, 2.0, 1.0, 1.2, unit = "mm")
  )

# -----------------------------
# 9. Assemble Figure 1B
# -----------------------------
p_final <- p_umap + p_cov +
  plot_layout(widths = c(1.42, 1.0)) +
  plot_annotation(
    tag_levels = list(c("B")),
    theme = theme(
      plot.tag = element_text(
        family = FONT_FAMILY,
        face = "bold",
        size = 9.5,
        color = "black"
      ),
      plot.tag.position = c(0.004, 0.992)
    )
  )

pdf_out <- file.path(OUT_DIR, "Fig1B_SEeligible_lineage_landscape_v2.pdf")
png_out <- file.path(OUT_DIR, "Fig1B_SEeligible_lineage_landscape_v2.png")

ggsave(
  pdf_out, p_final,
  width = OUT_WIDTH_MM, height = OUT_HEIGHT_MM,
  units = "mm", device = cairo_pdf,
  bg = "white"
)

ggsave(
  png_out, p_final,
  width = OUT_WIDTH_MM, height = OUT_HEIGHT_MM,
  units = "mm", dpi = 600,
  bg = "white"
)

message("Done.")
message("PDF: ", pdf_out)
message("PNG: ", png_out)
message("Coverage table: ", file.path(OUT_DIR, "Fig1B_lineage_coverage_v2.tsv"))
