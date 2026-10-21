#!/usr/bin/env Rscript

# ==============================================================================
# Fig3J_PT_HM_MP_correspondence_v2.R
#
# Figure 3J — compact PT-to-HM spatial MP correspondence
#
# Designed for final Figure 3 layout:
#   MAIN BODY = 33 mm wide x 62 mm high
#   Legend is placed below and is NOT included in the 62 mm body height.
#
# All displayed text is 7 pt.
#
# Frozen M5-Bio.4.1 correspondence results only.
# No statistics are recalculated.
#
# Output:
#   ./SE_metastasis/Figures/Figure 3/Figure 3J/
# ==============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

# ==============================================================================
# 0. Paths
# ==============================================================================

BASE <- "./SE_metastasis"

OUT_DIR <- file.path(
  BASE,
  "Figures",
  "Figure 3",
  "Figure 3J"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ==============================================================================
# 1. Typography
#
# ggplot theme text uses pt directly.
# geom_text/annotate size uses mm, so convert 7 pt -> mm.
# ==============================================================================

FONT_FAMILY <- "Arial"
FONT_PT <- 7
PT_TO_MM <- 1 / 2.845276
FONT_MM <- FONT_PT * PT_TO_MM

# ==============================================================================
# 2. Frozen node annotations
#
# Identity wording is deliberately compact because Figure 3H already provides
# the detailed cellular-identity landscape.
# ==============================================================================

nodes <- data.table(
  MP_ID = c(
    "PT_MP01", "PT_MP02", "PT_MP03", "PT_MP04", "PT_MP05",
    "HM_MP01", "HM_MP02", "HM_MP03", "HM_MP04"
  ),

  DisplayID = c(
    "PT-MP01", "PT-MP02", "PT-MP03", "PT-MP04", "PT-MP05",
    "HM-MP01", "HM-MP02", "HM-MP03", "HM-MP04"
  ),

  Status = c(
    rep("PT", 5),
    rep("HM", 4)
  ),

  Identity = c(
    "myCAF",
    "C1Q-TAM",
    "Epithelial",
    "Epithelial",
    "PVL",
    "myCAF",
    "Hepatocyte",
    "C1Q-TAM",
    "Epithelial"
  ),

  IdentityFamily = c(
    "Fibroblast / ECM",
    "Myeloid",
    "Epithelial",
    "Epithelial",
    "Perivascular",
    "Fibroblast / ECM",
    "Hepatocyte",
    "Myeloid",
    "Epithelial"
  )
)

# ==============================================================================
# 3. Frozen correspondence edges
#
# Main-text compact display:
#
# 3 reciprocal-best gene-level correspondences:
#   PT_MP01 <-> HM_MP01   J = 0.1807
#   PT_MP02 <-> HM_MP03   J = 0.5385
#   PT_MP03 <-> HM_MP04   J = 0.2048
#
# Additional one-way correspondence:
#   PT_MP04 -> HM_MP04    J = 0.1905
#
# Weak but significant PT-centered best link:
#   PT_MP05 -> HM_MP01    J = 0.0440
#
# HM_MP02 -> PT_MP05 has J = 0.0154 and non-significant FDR and is omitted
# from the compact main-text panel. HM_MP02 is therefore visually isolated,
# emphasizing the HM-specific hepatocyte program.
# ==============================================================================

edges <- data.table(
  PT_MP = c(
    "PT_MP01",
    "PT_MP02",
    "PT_MP03",
    "PT_MP04",
    "PT_MP05"
  ),

  HM_MP = c(
    "HM_MP01",
    "HM_MP03",
    "HM_MP04",
    "HM_MP04",
    "HM_MP01"
  ),

  Jaccard = c(
    0.18072289,
    0.53846154,
    0.20481928,
    0.19047619,
    0.04395604
  ),

  EdgeClass = c(
    "Reciprocal-best",
    "Reciprocal-best",
    "Reciprocal-best",
    "One-way best",
    "Weak one-way"
  )
)

# ==============================================================================
# 4. Compact layout
#
# Left: PT
# Right: HM
#
# Ordering emphasizes homologous biological families while preserving
# the epithelial many-to-one pattern and isolated HM hepatocyte program.
# ==============================================================================

pos <- data.table(
  MP_ID = c(
    "PT_MP01",
    "PT_MP02",
    "PT_MP03",
    "PT_MP04",
    "PT_MP05",
    "HM_MP01",
    "HM_MP03",
    "HM_MP04",
    "HM_MP02"
  ),

  x = c(
    rep(0, 5),
    rep(1, 4)
  ),

  y = c(
    5.00,
    4.00,
    3.05,
    2.12,
    1.10,
    5.00,
    4.00,
    2.58,
    1.10
  )
)

nodes <- merge(
  nodes,
  pos,
  by = "MP_ID",
  all.x = TRUE
)

stopifnot(
  !any(is.na(nodes$x)),
  !any(is.na(nodes$y))
)

edges <- merge(
  edges,
  pos[, .(PT_MP = MP_ID, x0 = x, y0 = y)],
  by = "PT_MP",
  all.x = TRUE
)

edges <- merge(
  edges,
  pos[, .(HM_MP = MP_ID, x1 = x, y1 = y)],
  by = "HM_MP",
  all.x = TRUE
)

# ==============================================================================
# 5. Display settings
# ==============================================================================

family_cols <- c(
  "Fibroblast / ECM" = "#C67C5A",
  "Myeloid"          = "#557DA5",
  "Epithelial"       = "#B65B70",
  "Perivascular"     = "#8A7AAE",
  "Hepatocyte"       = "#B49A45"
)

# edge width encodes Jaccard
j_min <- min(edges$Jaccard)
j_max <- max(edges$Jaccard)

edges[
  ,
  LineWidth := rescale(
    Jaccard,
    to = c(0.30, 1.20),
    from = c(j_min, j_max)
  )
]

edges[
  ,
  LineAlpha := fifelse(
    EdgeClass == "Reciprocal-best",
    0.90,
    fifelse(
      EdgeClass == "One-way best",
      0.60,
      0.25
    )
  )
]

edges[
  ,
  LineType := fifelse(
    EdgeClass == "Reciprocal-best",
    "solid",
    "22"
  )
]

edges[
  ,
  LineColour := fifelse(
    EdgeClass == "Reciprocal-best",
    "#4A4A4A",
    "#8A8A8A"
  )
]

# curvature only to avoid overlap
edges[, Curvature := 0]
edges[PT_MP == "PT_MP03" & HM_MP == "HM_MP04", Curvature := 0.10]
edges[PT_MP == "PT_MP04" & HM_MP == "HM_MP04", Curvature := -0.13]
edges[PT_MP == "PT_MP05" & HM_MP == "HM_MP01", Curvature := -0.18]

# ==============================================================================
# 6. Main body plot — EXACT 33 x 62 mm
# ==============================================================================

p_main <- ggplot()

# guide columns
p_main <- p_main +
  annotate(
    "segment",
    x = 0, xend = 0,
    y = 0.72, yend = 5.30,
    linewidth = 0.22,
    colour = "grey78"
  ) +
  annotate(
    "segment",
    x = 1, xend = 1,
    y = 0.72, yend = 5.30,
    linewidth = 0.22,
    colour = "grey78"
  )

# edges
for (i in seq_len(nrow(edges))) {

  e <- edges[i]

  p_main <- p_main +
    annotate(
      "curve",
      x = e$x0,
      y = e$y0,
      xend = e$x1,
      yend = e$y1,
      curvature = e$Curvature,
      linewidth = e$LineWidth,
      alpha = e$LineAlpha,
      linetype = e$LineType,
      colour = e$LineColour,
      lineend = "round"
    )
}

# nodes
p_main <- p_main +
  geom_point(
    data = nodes,
    aes(
      x = x,
      y = y,
      fill = IdentityFamily
    ),
    shape = 21,
    size = 4.25,
    stroke = 0.55,
    colour = "white"
  )

# PT labels
p_main <- p_main +
  geom_text(
    data = nodes[Status == "PT"],
    aes(
      x = x - 0.075,
      y = y + 0.10,
      label = DisplayID
    ),
    hjust = 1,
    family = FONT_FAMILY,
    fontface = "bold",
    size = FONT_MM,
    colour = "black"
  ) +
  geom_text(
    data = nodes[Status == "PT"],
    aes(
      x = x - 0.075,
      y = y - 0.16,
      label = Identity
    ),
    hjust = 1,
    family = FONT_FAMILY,
    size = FONT_MM,
    colour = "grey35"
  )

# HM labels
p_main <- p_main +
  geom_text(
    data = nodes[Status == "HM"],
    aes(
      x = x + 0.075,
      y = y + 0.10,
      label = DisplayID
    ),
    hjust = 0,
    family = FONT_FAMILY,
    fontface = "bold",
    size = FONT_MM,
    colour = "black"
  ) +
  geom_text(
    data = nodes[Status == "HM"],
    aes(
      x = x + 0.075,
      y = y - 0.16,
      label = Identity
    ),
    hjust = 0,
    family = FONT_FAMILY,
    size = FONT_MM,
    colour = "grey35"
  )

# compact column headers
p_main <- p_main +
  annotate(
    "text",
    x = 0,
    y = 5.58,
    label = "PT",
    family = FONT_FAMILY,
    fontface = "bold",
    size = FONT_MM,
    colour = "black"
  ) +
  annotate(
    "text",
    x = 1,
    y = 5.58,
    label = "HM",
    family = FONT_FAMILY,
    fontface = "bold",
    size = FONT_MM,
    colour = "black"
  )

# small central labels for biological structure
p_main <- p_main +
  annotate(
    "text",
    x = 0.50,
    y = 5.18,
    label = "CAF",
    family = FONT_FAMILY,
    size = FONT_MM,
    colour = "grey35"
  ) +
  annotate(
    "text",
    x = 0.50,
    y = 4.18,
    label = "Myeloid",
    family = FONT_FAMILY,
    size = FONT_MM,
    colour = "grey35"
  ) +
  annotate(
    "text",
    x = 0.50,
    y = 2.78,
    label = "Epithelial",
    family = FONT_FAMILY,
    size = FONT_MM,
    colour = "grey35"
  )

p_main <- p_main +
  scale_fill_manual(
    values = family_cols,
    guide = "none"
  ) +
  coord_cartesian(
    xlim = c(-0.58, 1.58),
    ylim = c(0.68, 5.72),
    clip = "off"
  ) +
  theme_void(
    base_family = FONT_FAMILY,
    base_size = FONT_PT
  ) +
  theme(
    plot.margin = margin(
      t = 1.5,
      r = 1.5,
      b = 1.5,
      l = 1.5,
      unit = "mm"
    )
  )

# ==============================================================================
# 7. Separate legend below the main body
#
# Kept separate so the main plot remains exactly 33 x 62 mm.
# ==============================================================================

legend_df <- data.table(
  y = c(2, 1),
  label = c(
    "reciprocal-best",
    "one-way / weak"
  ),
  type = c(
    "solid",
    "22"
  ),
  alpha = c(
    0.90,
    0.55
  ),
  colour = c(
    "#4A4A4A",
    "#8A8A8A"
  )
)

p_legend <- ggplot() +

  geom_segment(
    data = legend_df,
    aes(
      x = 0.02,
      xend = 0.24,
      y = y,
      yend = y,
      linetype = type,
      alpha = alpha,
      colour = colour
    ),
    linewidth = 0.75,
    lineend = "round",
    show.legend = FALSE
  ) +

  geom_text(
    data = legend_df,
    aes(
      x = 0.29,
      y = y,
      label = label
    ),
    hjust = 0,
    family = FONT_FAMILY,
    size = FONT_MM,
    colour = "black"
  ) +

  scale_linetype_identity() +
  scale_alpha_identity() +
  scale_colour_identity() +

  coord_cartesian(
    xlim = c(0, 1),
    ylim = c(0.55, 2.45),
    clip = "off"
  ) +

  theme_void(
    base_family = FONT_FAMILY,
    base_size = FONT_PT
  ) +

  theme(
    plot.margin = margin(
      t = 0,
      r = 1.5,
      b = 0,
      l = 1.5,
      unit = "mm"
    )
  )

# ==============================================================================
# 8. Export body / legend / combined panel
# ==============================================================================

# Exact requested main body
ggsave(
  filename = file.path(
    OUT_DIR,
    "Fig3J_PT_HM_MP_correspondence_body_v2.pdf"
  ),
  plot = p_main,
  width = 33,
  height = 62,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  filename = file.path(
    OUT_DIR,
    "Fig3J_PT_HM_MP_correspondence_body_v2.png"
  ),
  plot = p_main,
  width = 33,
  height = 62,
  units = "mm",
  dpi = 600
)

# Legend only
ggsave(
  filename = file.path(
    OUT_DIR,
    "Fig3J_PT_HM_MP_correspondence_legend_v2.pdf"
  ),
  plot = p_legend,
  width = 33,
  height = 10,
  units = "mm",
  device = cairo_pdf
)

# Combined convenience version:
# 62 mm body + 10 mm legend = 72 mm total
p_full <- p_main / p_legend +
  plot_layout(
    heights = c(62, 10)
  )

ggsave(
  filename = file.path(
    OUT_DIR,
    "Fig3J_PT_HM_MP_correspondence_v2.pdf"
  ),
  plot = p_full,
  width = 33,
  height = 72,
  units = "mm",
  device = cairo_pdf
)

ggsave(
  filename = file.path(
    OUT_DIR,
    "Fig3J_PT_HM_MP_correspondence_v2.png"
  ),
  plot = p_full,
  width = 33,
  height = 72,
  units = "mm",
  dpi = 600
)

# exact plotting data
fwrite(
  nodes,
  file.path(
    OUT_DIR,
    "Fig3J_nodes_plotdata_v2.tsv"
  ),
  sep = "\t"
)

fwrite(
  edges,
  file.path(
    OUT_DIR,
    "Fig3J_edges_plotdata_v2.tsv"
  ),
  sep = "\t"
)

cat("\n============================================\n")
cat("Figure 3J compact v2 completed\n")
cat("Main body: 33 x 62 mm\n")
cat("Font size: 7 pt\n")
cat("Output directory:\n", OUT_DIR, "\n")
cat("============================================\n")
