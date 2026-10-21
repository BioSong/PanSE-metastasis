#!/usr/bin/env Rscript

# =============================================================================
# M1_7_finalize_and_plot_Figure1B_v2.R
#
# FIXED VERSION
#
# Why v1 failed:
#   metadata/harmonized/.../cell_metadata_master_with_SE.tsv.gz was created
#   before RecoverSE and therefore does NOT contain the final "SE" column.
#
# This version:
#   1) Uses the existing 30,000-cell UMAP table for coordinates + lineage labels.
#   2) Reads final SE assignments from the 11 cancer-specific M1 RecoverSE files.
#   3) Matches SE back to exactly the same 30,000 cells by CellID.
#   4) Draws two side-by-side UMAPs:
#        left  = 9 Spatial EcoTyper reference lineages + NonSE
#        right = SE1-SE9 + NonSE
#
# It does NOT rerun RecoverSE or regenerate the 30,000-cell downsample.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop(
    "Package 'patchwork' is required. Install once with:\n",
    "install.packages('patchwork')"
  )
}
suppressPackageStartupMessages(library(patchwork))

# -----------------------------------------------------------------------------
# 0. SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

fig1_data_dir <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "Figure1_data"
)

out_dir <- file.path(
  fig1_data_dir,
  "final"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

umap_tbl_file <- file.path(
  fig1_data_dir,
  "Fig1B_UMAP_downsample_30000.tsv.gz"
)

m1_root <- file.path(
  project_dir,
  "results", "01_panCancer_LM", "M1_SE_recovery"
)

cancer_order <- c(
  "CRC", "PDAC", "GC", "UVM",
  "LUAD", "TNBC", "PNET", "SINET",
  "HCC", "ICC", "Normal"
)

out_pdf <- file.path(
  out_dir,
  "Figure1B_UMAP_draft.pdf"
)

out_png <- file.path(
  out_dir,
  "Figure1B_UMAP_draft.png"
)

# -----------------------------------------------------------------------------
# 1. PALETTES / LEVELS
# -----------------------------------------------------------------------------

lineage_levels <- c(
  "B", "Plasma",
  "CD4T", "CD8T", "NK",
  "DC", "Macrophage",
  "Fibroblast", "Endothelial",
  "NonSE"
)

se_levels <- c(
  paste0("SE", 1:9),
  "NonSE"
)

lineage_cols <- c(
  B = "#4C78A8",
  Plasma = "#9ECAE1",
  CD4T = "#F58518",
  CD8T = "#54A24B",
  NK = "#E45756",
  DC = "#B279A2",
  Macrophage = "#8C564B",
  Fibroblast = "#ECA82C",
  Endothelial = "#72B7B2",
  NonSE = "#D0D0D0"
)

se_cols <- c(
  SE1 = "#4E79A7",
  SE2 = "#F28E2B",
  SE3 = "#E15759",
  SE4 = "#76B7B2",
  SE5 = "#59A14F",
  SE6 = "#EDC948",
  SE7 = "#B07AA1",
  SE8 = "#FF9DA7",
  SE9 = "#9C755F",
  NonSE = "#D0D0D0"
)

# -----------------------------------------------------------------------------
# 2. READ THE EXISTING 30K UMAP TABLE
# -----------------------------------------------------------------------------

message("[1/6] Reading 30,000-cell UMAP table ...")

if (!file.exists(umap_tbl_file)) {
  stop(
    "UMAP table not found:\n",
    umap_tbl_file
  )
}

umap_tbl <- fread(
  umap_tbl_file,
  data.table = TRUE,
  showProgress = FALSE,
  na.strings = c("NA", "")
)

required_umap_cols <- c(
  "CellID",
  "UMAP_1",
  "UMAP_2",
  "SE_eligible",
  "SpatialEcoTyperCellType"
)

miss_umap <- setdiff(
  required_umap_cols,
  names(umap_tbl)
)

if (length(miss_umap) > 0) {
  stop(
    "UMAP table is missing columns: ",
    paste(miss_umap, collapse = ", ")
  )
}

if (anyDuplicated(umap_tbl$CellID)) {
  stop("Duplicated CellID values in the 30K UMAP table.")
}

# -----------------------------------------------------------------------------
# 3. READ FINAL SE ASSIGNMENTS FROM THE M1 RECOVERY OUTPUTS
# -----------------------------------------------------------------------------

message("[2/6] Reading final SE assignments from M1 RecoverSE outputs ...")

se_list <- vector(
  "list",
  length(cancer_order)
)

names(se_list) <- cancer_order

for (cancer in cancer_order) {

  f <- file.path(
    m1_root,
    cancer,
    paste0(
      cancer,
      "_cell_metadata_with_SE_recovery.tsv.gz"
    )
  )

  if (!file.exists(f)) {
    stop(
      "Missing M1 recovery file for ",
      cancer,
      ":\n",
      f
    )
  }

  header <- names(
    fread(
      f,
      nrows = 0,
      showProgress = FALSE
    )
  )

  required_cols <- c(
    "CellID",
    "SE_eligible",
    "SpatialEcoTyperCellType",
    "SE"
  )

  miss <- setdiff(
    required_cols,
    header
  )

  if (length(miss) > 0) {
    stop(
      cancer,
      " recovery file is missing columns: ",
      paste(miss, collapse = ", ")
    )
  }

  z <- fread(
    f,
    select = required_cols,
    data.table = TRUE,
    showProgress = FALSE,
    na.strings = c("NA", "")
  )

  z[, CancerType_file := cancer]

  se_list[[cancer]] <- z
}

se_meta <- rbindlist(
  se_list,
  use.names = TRUE,
  fill = TRUE
)

rm(se_list)
invisible(gc())

if (anyDuplicated(se_meta$CellID)) {
  dup <- se_meta[
    duplicated(CellID) | duplicated(CellID, fromLast = TRUE),
    unique(CellID)
  ]

  stop(
    "Duplicated CellIDs across M1 recovery files. Examples: ",
    paste(head(dup, 10), collapse = ", ")
  )
}

message(
  "  M1 recovery metadata cells: ",
  format(nrow(se_meta), big.mark = ",")
)

# -----------------------------------------------------------------------------
# 4. MATCH FINAL SE TO THE EXACT SAME 30K CELLS
# -----------------------------------------------------------------------------

message("[3/6] Matching final SE labels to the same 30,000 cells ...")

idx <- match(
  umap_tbl$CellID,
  se_meta$CellID
)

if (anyNA(idx)) {
  missing_ids <- umap_tbl$CellID[is.na(idx)]

  stop(
    "Some 30K UMAP CellIDs are absent from the M1 recovery files. Examples: ",
    paste(head(missing_ids, 10), collapse = ", ")
  )
}

# Keep original UMAP row order exactly.
plot_dt <- copy(umap_tbl)

plot_dt[
  ,
  FinalSE := se_meta$SE[idx]
]

# Optional consistency audit: lineage mapping should agree between the two files.
lineage_from_m1 <- se_meta$SpatialEcoTyperCellType[idx]
eligible_from_m1 <- se_meta$SE_eligible[idx]

lineage_mismatch <- sum(
  fifelse(
    is.na(plot_dt$SpatialEcoTyperCellType),
    "",
    as.character(plot_dt$SpatialEcoTyperCellType)
  ) !=
    fifelse(
      is.na(lineage_from_m1),
      "",
      as.character(lineage_from_m1)
    )
)

eligible_mismatch <- sum(
  fifelse(
    is.na(plot_dt$SE_eligible),
    FALSE,
    plot_dt$SE_eligible %in% TRUE
  ) !=
    fifelse(
      is.na(eligible_from_m1),
      FALSE,
      eligible_from_m1 %in% TRUE
    )
)

if (lineage_mismatch > 0 || eligible_mismatch > 0) {
  warning(
    "Metadata consistency check found ",
    lineage_mismatch,
    " lineage mismatch(es) and ",
    eligible_mismatch,
    " eligible-flag mismatch(es). ",
    "Plotting will continue using the existing UMAP-table lineage annotation."
  )
}

# -----------------------------------------------------------------------------
# 5. BUILD PANEL LABELS
# -----------------------------------------------------------------------------

message("[4/6] Preparing Cell type and SE annotations ...")

official_lineages <- lineage_levels[
  lineage_levels != "NonSE"
]

# Left:
# only the 9 official reference lineages receive colors.
# Everything else is explicitly NonSE.
plot_dt[
  ,
  PlotCellType := fifelse(
    SE_eligible %in% TRUE &
      SpatialEcoTyperCellType %in% official_lineages,
    as.character(SpatialEcoTyperCellType),
    "NonSE"
  )
]

plot_dt[
  ,
  PlotCellType := factor(
    PlotCellType,
    levels = lineage_levels
  )
]

# Right:
# only final SE1-SE9 assignments receive colors.
# This NonSE includes:
#   (a) cells outside the 9 reference lineages, AND
#   (b) eligible cells that were not assigned to final SE1-SE9.
plot_dt[
  ,
  PlotSE := fifelse(
    !is.na(FinalSE) &
      FinalSE %in% paste0("SE", 1:9),
    FinalSE,
    "NonSE"
  )
]

plot_dt[
  ,
  PlotSE := factor(
    PlotSE,
    levels = se_levels
  )
]

# -----------------------------------------------------------------------------
# 6. FULL-ATLAS COUNTS FOR THE SUBTITLE
# -----------------------------------------------------------------------------

total_n <- nrow(se_meta)

eligible_n <- se_meta[
  SE_eligible %in% TRUE &
    SpatialEcoTyperCellType %in% official_lineages,
  .N
]

assigned_n <- se_meta[
  !is.na(SE) &
    SE %in% paste0("SE", 1:9),
  .N
]

eligible_pct <- 100 * eligible_n / total_n
assigned_pct_all <- 100 * assigned_n / total_n
assigned_pct_eligible <- 100 * assigned_n / eligible_n

message(
  "  Total atlas cells: ",
  format(total_n, big.mark = ",")
)
message(
  "  SE-eligible cells: ",
  format(eligible_n, big.mark = ","),
  " (",
  sprintf("%.1f%%", eligible_pct),
  ")"
)
message(
  "  Final SE1-SE9 cells: ",
  format(assigned_n, big.mark = ","),
  " (",
  sprintf("%.1f%% of all cells", assigned_pct_all),
  "; ",
  sprintf("%.1f%% of eligible cells", assigned_pct_eligible),
  ")"
)

# -----------------------------------------------------------------------------
# 7. DRAW UMAPS
# -----------------------------------------------------------------------------

message("[5/6] Plotting dual UMAP ...")

theme_umap <- theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    plot.subtitle = element_text(
      size = 9.5,
      lineheight = 1.05
    ),
    axis.title = element_text(
      size = 10.5
    ),
    axis.text = element_text(
      size = 8.5
    ),
    legend.title = element_blank(),
    legend.text = element_text(
      size = 9
    ),
    legend.key.height = grid::unit(
      0.48,
      "cm"
    ),
    plot.margin = margin(
      6, 6, 6, 6
    )
  )

# ---------- LEFT: CELL TYPE ----------

p_cell <- ggplot() +
  geom_point(
    data = plot_dt[
      PlotCellType == "NonSE"
    ],
    aes(
      x = UMAP_1,
      y = UMAP_2
    ),
    color = lineage_cols["NonSE"],
    size = 0.18,
    alpha = 0.27
  ) +
  geom_point(
    data = plot_dt[
      PlotCellType != "NonSE"
    ],
    aes(
      x = UMAP_1,
      y = UMAP_2,
      color = PlotCellType
    ),
    size = 0.24,
    alpha = 0.82
  ) +
  # invisible layer forces NonSE into the legend
  geom_point(
    data = data.table(
      UMAP_1 = Inf,
      UMAP_2 = Inf,
      PlotCellType = factor(
        lineage_levels,
        levels = lineage_levels
      )
    ),
    aes(
      x = UMAP_1,
      y = UMAP_2,
      color = PlotCellType
    ),
    alpha = 0,
    size = 0.1
  ) +
  scale_color_manual(
    values = lineage_cols,
    breaks = lineage_levels,
    drop = FALSE
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        size = 3,
        alpha = 1
      )
    )
  ) +
  labs(
    title = "Cell type",
    subtitle = "Nine Spatial EcoTyper reference lineages; all other cells are shown as NonSE.",
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  theme_umap

# ---------- RIGHT: FINAL SE ----------

p_se <- ggplot() +
  geom_point(
    data = plot_dt[
      PlotSE == "NonSE"
    ],
    aes(
      x = UMAP_1,
      y = UMAP_2
    ),
    color = se_cols["NonSE"],
    size = 0.18,
    alpha = 0.27
  ) +
  geom_point(
    data = plot_dt[
      PlotSE != "NonSE"
    ],
    aes(
      x = UMAP_1,
      y = UMAP_2,
      color = PlotSE
    ),
    size = 0.24,
    alpha = 0.82
  ) +
  # invisible layer forces NonSE into the legend
  geom_point(
    data = data.table(
      UMAP_1 = Inf,
      UMAP_2 = Inf,
      PlotSE = factor(
        se_levels,
        levels = se_levels
      )
    ),
    aes(
      x = UMAP_1,
      y = UMAP_2,
      color = PlotSE
    ),
    alpha = 0,
    size = 0.1
  ) +
  scale_color_manual(
    values = se_cols,
    breaks = se_levels,
    drop = FALSE
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        size = 3,
        alpha = 1
      )
    )
  ) +
  labs(
    title = "Spatial ecotype",
    subtitle = "Cells assigned to final SE1-SE9 are colored; all remaining cells are shown as NonSE.",
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  theme_umap

main_subtitle <- sprintf(
  paste0(
    "30,000 identical cells are shown in both panels. ",
    "%s/%s cells are SE-eligible (%.1f%%); ",
    "%s cells were assigned to final SE1-SE9 ",
    "(%.1f%% of eligible cells)."
  ),
  format(
    eligible_n,
    big.mark = ","
  ),
  format(
    total_n,
    big.mark = ","
  ),
  eligible_pct,
  format(
    assigned_n,
    big.mark = ","
  ),
  assigned_pct_eligible
)

caption_text <- paste0(
  "NonSE has panel-specific meaning: ",
  "in the Cell type panel, NonSE denotes cells outside the nine official reference lineages; ",
  "in the Spatial ecotype panel, NonSE additionally includes SE-eligible cells ",
  "that were not assigned to final SE1-SE9."
)

fig1b <- p_cell + p_se +
  plot_layout(
    ncol = 2,
    widths = c(1, 1)
  ) +
  plot_annotation(
    title = "Figure 1B. Pan-cancer single-cell landscape in cell-type and spatial-ecotype coordinates",
    subtitle = main_subtitle,
    caption = caption_text,
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 15,
        hjust = 0
      ),
      plot.subtitle = element_text(
        size = 10.5,
        hjust = 0,
        lineheight = 1.05
      ),
      plot.caption = element_text(
        size = 8.7,
        hjust = 0,
        color = "#555555"
      )
    )
  )

# -----------------------------------------------------------------------------
# 8. SAVE
# -----------------------------------------------------------------------------

message("[6/6] Saving ...")

ggsave(
  filename = out_pdf,
  plot = fig1b,
  width = 15.5,
  height = 7.6,
  units = "in",
  bg = "white"
)

ggsave(
  filename = out_png,
  plot = fig1b,
  width = 15.5,
  height = 7.6,
  units = "in",
  dpi = 360,
  bg = "white"
)

# Save the exact plotting table too, useful for later Figure 1 freeze.
fwrite(
  plot_dt,
  file.path(
    fig1_data_dir,
    "Fig1B_UMAP_downsample_30000_with_finalSE.tsv.gz"
  ),
  sep = "\t",
  quote = FALSE,
  na = "NA",
  compress = "gzip"
)

message("")
message("Done.")
message("PDF: ", out_pdf)
message("PNG: ", out_png)
message(
  "Plot data: ",
  file.path(
    fig1_data_dir,
    "Fig1B_UMAP_downsample_30000_with_finalSE.tsv.gz"
  )
)
