#!/usr/bin/env Rscript

# Figure 3F — Synthesis of distinct SE5 and SE7 spatial remodeling modes
# Version: v3
#
# Conceptual summary only. No new statistical analysis is performed.
#
# Frozen interpretation:
#   SE5:
#     - overall PT -> HM tendency is downward
#     - within HM, residual SE5 is redistributed toward invasive-border context
#     - compatible lesion-side organization is seen in CRC LM
#     - primary HCC leading edge does not reproduce this enrichment
#
#   SE7:
#     - PT -> HM change is weaker / heterogeneous
#     - host liver -> transition / leading edge shows recurrent increase
#     - deeper tumor / invasive-border gain is not consistently maintained
#
# Output:
#   ./SE_metastasis/Figures/Figure 3/Figure 3F/

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})

# ------------------------------------------------------------------------------
# 0. Output
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

OUT_DIR <- file.path(
  BASE,
  "Figures",
  "Figure 3",
  "Figure 3F"
)

dir.create(
  OUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

FONT_FAMILY <- "Arial"

OUT_WIDTH_MM  <- 118
OUT_HEIGHT_MM <- 54

COL_SE5 <- "#D89B20"
COL_SE7 <- "#7A4EAB"

COL_HOST <- "#EEF3F8"
COL_TRANSITION <- "#F4F1ED"
COL_LESION <- "#FBF0F0"

COL_HOST_TEXT <- "#5F7388"
COL_LESION_TEXT <- "#9A5D5D"
COL_NEUTRAL <- "#555555"

# ------------------------------------------------------------------------------
# 1. Build conceptual spatial profiles
# ------------------------------------------------------------------------------

x <- seq(0, 3, length.out = 240)

# Spatial zones:
# 0.0–1.0  host liver
# 1.0–2.0  transition / edge
# 2.0–3.0  lesion-side / invasive-border context

# SE5:
# modest host signal, gradual rise through transition,
# strongest toward invasive-border context.
y_se5 <- 0.18 +
  0.10 * plogis((x - 0.95) * 5.5) +
  0.48 * plogis((x - 1.85) * 6.5)

# SE7:
# host -> transition increase, followed by no consistent further increase.
y_se7 <- 0.18 +
  0.48 * plogis((x - 0.90) * 7.0) -
  0.10 * plogis((x - 2.05) * 7.0)

df_se5 <- data.frame(
  x = x,
  y = y_se5,
  SE = "SE5"
)

df_se7 <- data.frame(
  x = x,
  y = y_se7,
  SE = "SE7"
)

# ------------------------------------------------------------------------------
# 2. Common spatial background
# ------------------------------------------------------------------------------

zone_rects <- data.frame(
  xmin = c(0, 1, 2),
  xmax = c(1, 2, 3),
  ymin = -Inf,
  ymax = Inf,
  fill = c(
    COL_HOST,
    COL_TRANSITION,
    COL_LESION
  )
)

zone_labels <- data.frame(
  x = c(0.50, 1.50, 2.50),
  y = c(0.94, 0.94, 0.94),
  label = c(
    "Host liver",
    "Transition / edge",
    "Lesion-side"
  ),
  color = c(
    COL_HOST_TEXT,
    COL_NEUTRAL,
    COL_LESION_TEXT
  )
)

# ------------------------------------------------------------------------------
# 3. SE5 panel
# ------------------------------------------------------------------------------

p5 <- ggplot() +

  geom_rect(
    data = zone_rects,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    fill = zone_rects$fill,
    color = NA
  ) +

  geom_vline(
    xintercept = c(1, 2),
    linewidth = 0.28,
    linetype = "22",
    color = "#B8B8B8"
  ) +

  geom_line(
    data = df_se5,
    aes(
      x = x,
      y = y
    ),
    linewidth = 2.1,
    color = COL_SE5,
    lineend = "round"
  ) +

  geom_point(
    data = data.frame(
      x = 2.63,
      y = approx(
        df_se5$x,
        df_se5$y,
        xout = 2.63
      )$y
    ),
    aes(
      x = x,
      y = y
    ),
    shape = 21,
    size = 3.5,
    stroke = 0.7,
    fill = "white",
    color = COL_SE5
  ) +

  geom_text(
    data = zone_labels,
    aes(
      x = x,
      y = y,
      label = label,
      color = color
    ),
    family = FONT_FAMILY,
    size = 5.1 / 2.845,
    fontface = "plain",
    show.legend = FALSE
  ) +

  scale_color_identity() +

  annotate(
    "text",
    x = 0.02,
    y = 0.76,
    label = "SE5",
    hjust = 0,
    family = FONT_FAMILY,
    fontface = "bold",
    size = 7.2 / 2.845,
    color = COL_SE5
  ) +

  annotate(
    "text",
    x = 0.02,
    y = 0.63,
    label = "PT \u2192 HM overall tendency \u2193",
    hjust = 0,
    family = FONT_FAMILY,
    size = 5.3 / 2.845,
    color = COL_NEUTRAL
  ) +

  annotate(
    "text",
    x = 2.94,
    y = 0.60,
    label = "Invasive-border\nredistribution",
    hjust = 1,
    vjust = 1,
    family = FONT_FAMILY,
    fontface = "bold",
    size = 5.2 / 2.845,
    lineheight = 0.95,
    color = COL_SE5
  ) +

  annotate(
    "segment",
    x = 2.36,
    xend = 2.64,
    y = 0.60,
    yend = 0.70,
    linewidth = 0.38,
    color = COL_SE5,
    arrow = arrow(
      length = unit(1.3, "mm"),
      type = "closed"
    )
  ) +

  annotate(
    "text",
    x = 1.50,
    y = 0.075,
    label = "PDAC + CRC support   |   not reproduced at primary HCC leading edge",
    family = FONT_FAMILY,
    size = 4.8 / 2.845,
    color = "#626262"
  ) +

  coord_cartesian(
    xlim = c(0, 3),
    ylim = c(0, 1),
    clip = "off"
  ) +

  theme_void(
    base_family = FONT_FAMILY
  ) +

  theme(
    plot.margin = margin(
      t = 1,
      r = 2,
      b = 1,
      l = 2
    )
  )

# ------------------------------------------------------------------------------
# 4. SE7 panel
# ------------------------------------------------------------------------------

p7 <- ggplot() +

  geom_rect(
    data = zone_rects,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    fill = zone_rects$fill,
    color = NA
  ) +

  geom_vline(
    xintercept = c(1, 2),
    linewidth = 0.28,
    linetype = "22",
    color = "#B8B8B8"
  ) +

  geom_line(
    data = df_se7,
    aes(
      x = x,
      y = y
    ),
    linewidth = 2.1,
    color = COL_SE7,
    lineend = "round"
  ) +

  geom_point(
    data = data.frame(
      x = 1.53,
      y = approx(
        df_se7$x,
        df_se7$y,
        xout = 1.53
      )$y
    ),
    aes(
      x = x,
      y = y
    ),
    shape = 21,
    size = 3.5,
    stroke = 0.7,
    fill = "white",
    color = COL_SE7
  ) +

  geom_text(
    data = zone_labels,
    aes(
      x = x,
      y = y,
      label = label,
      color = color
    ),
    family = FONT_FAMILY,
    size = 5.1 / 2.845,
    fontface = "plain",
    show.legend = FALSE
  ) +

  scale_color_identity() +

  annotate(
    "text",
    x = 0.02,
    y = 0.76,
    label = "SE7",
    hjust = 0,
    family = FONT_FAMILY,
    fontface = "bold",
    size = 7.2 / 2.845,
    color = COL_SE7
  ) +

  annotate(
    "text",
    x = 0.02,
    y = 0.63,
    label = "PT \u2192 HM remodeling is heterogeneous",
    hjust = 0,
    family = FONT_FAMILY,
    size = 5.3 / 2.845,
    color = COL_NEUTRAL
  ) +

  annotate(
    "text",
    x = 1.62,
    y = 0.58,
    label = "Transition / edge\norganization",
    hjust = 0.5,
    vjust = 1,
    family = FONT_FAMILY,
    fontface = "bold",
    size = 5.2 / 2.845,
    lineheight = 0.95,
    color = COL_SE7
  ) +

  annotate(
    "segment",
    x = 1.62,
    xend = 1.55,
    y = 0.59,
    yend = 0.70,
    linewidth = 0.38,
    color = COL_SE7,
    arrow = arrow(
      length = unit(1.3, "mm"),
      type = "closed"
    )
  ) +

  annotate(
    "text",
    x = 1.50,
    y = 0.075,
    label = "PDAC + HCC concordant   |   no consistent further gain deeper in tumor",
    family = FONT_FAMILY,
    size = 4.8 / 2.845,
    color = "#626262"
  ) +

  coord_cartesian(
    xlim = c(0, 3),
    ylim = c(0, 1),
    clip = "off"
  ) +

  theme_void(
    base_family = FONT_FAMILY
  ) +

  theme(
    plot.margin = margin(
      t = 1,
      r = 2,
      b = 1,
      l = 2
    )
  )

# ------------------------------------------------------------------------------
# 5. Assemble without external dependencies
# ------------------------------------------------------------------------------

# Base grid assembly avoids requiring patchwork/cowplot.
g5 <- ggplotGrob(p5)
g7 <- ggplotGrob(p7)

# The unused grobTree object from v1 was removed.
# A viewport is not a grob and therefore cannot be passed to grobTree().
# The figure is assembled directly below with pushViewport()/grid.draw().

# A helper function is used during drawing to place the two ggplot grobs.
draw_figure <- function() {
  grid.newpage()

  grid.rect(
    gp = gpar(
      fill = "white",
      col = NA
    )
  )

  grid.text(
    "F",
    x = unit(0.012, "npc"),
    y = unit(0.965, "npc"),
    just = c("left", "top"),
    gp = gpar(
      fontfamily = FONT_FAMILY,
      fontsize = 9,
      fontface = "plain"
    )
  )

  pushViewport(
    viewport(
      x = unit(0.51, "npc"),
      y = unit(0.72, "npc"),
      width = unit(0.94, "npc"),
      height = unit(0.40, "npc")
    )
  )
  grid.draw(g5)
  popViewport()

  pushViewport(
    viewport(
      x = unit(0.51, "npc"),
      y = unit(0.27, "npc"),
      width = unit(0.94, "npc"),
      height = unit(0.40, "npc")
    )
  )
  grid.draw(g7)
  popViewport()
}

# ------------------------------------------------------------------------------
# 6. Export
# ------------------------------------------------------------------------------

PDF_FILE <- file.path(
  OUT_DIR,
  "Fig3F_SE5_SE7_spatial_remodeling_synthesis_v3.pdf"
)

PNG_FILE <- file.path(
  OUT_DIR,
  "Fig3F_SE5_SE7_spatial_remodeling_synthesis_v3.png"
)

cairo_pdf(
  filename = PDF_FILE,
  width = OUT_WIDTH_MM / 25.4,
  height = OUT_HEIGHT_MM / 25.4,
  family = FONT_FAMILY
)
draw_figure()
dev.off()

png(
  filename = PNG_FILE,
  width = OUT_WIDTH_MM / 25.4,
  height = OUT_HEIGHT_MM / 25.4,
  units = "in",
  res = 600,
  type = "cairo",
  bg = "white"
)
draw_figure()
dev.off()

message("Figure 3F v3 completed.")
message("PDF: ", PDF_FILE)
message("PNG: ", PNG_FILE)
