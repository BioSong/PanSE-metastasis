#!/usr/bin/env Rscript
###############################################################################
# Figure 5I | SE5 spatial correspondence with Fibroblast / myCAF / Macrophage
# v1 | Main Figure 5: supplementary bottom-row panel
#
# Biology: targeted cellular anchoring of site-dependent SE5 spatial behavior.
# Main_AllSpots SE5 only; frozen patient-level correlations, no recomputation.
# - Broad TME: Fibroblast and Macrophage
# - Within-Fibroblast CAF-state refinement: myCAF
# - Two pre-specified contrasts: Edge-Core and Juxta-Edge; four PDAC sites.
# 4 sites x 2 contrasts x 3 signatures = 24 source coefficients.
#
# Each * means the original within-SE/site/contrast BH-adjusted P < 0.05.
# myCAF is nested within CAF biology; correlations do not establish causality.
#
# Output: Figures/Figure 5/Figure 5I/
#   Fig5I_PDAC_SE5_Fibroblast_myCAF_spatial_correlations.{svg,pdf,png}
#   Fig5I_PDAC_SE5_Fibroblast_myCAF_spatial_correlations_plotdata.tsv
#   Fig5I_PDAC_SE5_Fibroblast_myCAF_spatial_correlations_QA.txt
# SVG text editable using svglite, PDF vector, PNG 600 dpi.
###############################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(svglite)
})

# ---- 1. Frozen input and Figure 5 output -------------------------------------
PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
INPUT_OVERRIDE <- NULL  # Optional absolute path if data were moved.
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results", "03_MultiOrgan", "PDAC_Nature2025")
INPUT_BASENAME <- "M7_4B_SE_TME_spatial_contrast_correlations.tsv"
OUTPUT_DIR <- file.path(PROJECT_ROOT, "Figures", "Figure 5", "Figure 5I")
OUTPUT_STEM <- "Fig5I_PDAC_SE5_Fibroblast_myCAF_spatial_correlations"

# Designed for placement next to a compact Figure 5J at the bottom of Figure 5.
FIG_W_MM <- 111
FIG_H_MM <- 49
DPI <- 600
FONT <- "Arial"
INK <- "#262626"

SITE_ORDER <- c("Primary", "LiM", "LuM", "PerM")
CONTRAST_ORDER <- c("Edge_minus_Core", "Juxta_minus_Edge")
CONTRAST_LABEL <- c(
  Edge_minus_Core = "Edge − Core",
  Juxta_minus_Edge = "Juxta − Edge"
)
SIG_ORDER <- c("Fibroblast", "myCAF", "Macrophage")
EXPECTED_LAYER <- c(Fibroblast = "Broad_TME",
                    myCAF = "CAF_state_refinement",
                    Macrophage = "Broad_TME")
EXPECTED_N_EDGE <- c(Primary = 12L, LiM = 10L, LuM = 6L, PerM = 11L)
EXPECTED_N_JUXTA <- c(Primary = 13L, LiM = 11L, LuM = 6L, PerM = 12L)

# Correlation scale matches preceding SE-centered blue-negative/red-positive plots.
NEGATIVE_BLUE <- "#4E79A7"
NEUTRAL <- "#F8F6F4"
POSITIVE_RED <- "#C86569"

locate_frozen_input <- function() {
  if (!is.null(INPUT_OVERRIDE) && length(INPUT_OVERRIDE) == 1L &&
      !is.na(INPUT_OVERRIDE) && nzchar(INPUT_OVERRIDE)) {
    if (!file.exists(INPUT_OVERRIDE)) {
      stop("Missing INPUT_OVERRIDE: ", INPUT_OVERRIDE, call. = FALSE)
    }
    return(normalizePath(INPUT_OVERRIDE, mustWork = TRUE))
  }
  preferred <- file.path(RESULTS_ROOT, "M7_4B_TME_spatial_anchoring", INPUT_BASENAME)
  if (file.exists(preferred)) return(normalizePath(preferred, mustWork = TRUE))
  if (!dir.exists(RESULTS_ROOT)) {
    stop("Missing results root: ", RESULTS_ROOT, call. = FALSE)
  }
  hits <- list.files(RESULTS_ROOT, recursive = TRUE, full.names = TRUE,
                     pattern = "^M7_4B_SE_TME_spatial_contrast_correlations\\.tsv$")
  hits <- hits[basename(hits) == INPUT_BASENAME & file.exists(hits)]
  if (length(hits) != 1L) {
    stop("Expected one frozen M7.4B table; found ", length(hits),
         ". Set INPUT_OVERRIDE if needed.", call. = FALSE)
  }
  normalizePath(hits[[1L]], mustWork = TRUE)
}

input_file <- locate_frozen_input()
message("[INPUT] ", input_file)
raw <- fread(input_file)
required <- c("AnalysisSet", "Site", "SE", "Signature", "CandidateLayer",
              "Contrast", "N", "Rho", "P", "P_BH_within_SE_site_contrast")
missing_columns <- setdiff(required, names(raw))
if (length(missing_columns)) {
  stop("Frozen table missing columns: ", paste(missing_columns, collapse = ", "),
       call. = FALSE)
}
for (nm in c("AnalysisSet", "Site", "SE", "Signature", "CandidateLayer", "Contrast")) {
  set(raw, j = nm, value = trimws(as.character(raw[[nm]])))
}

# ---- 2. Reuse exactly the original frozen correlations -----------------------
d <- copy(raw)[
  AnalysisSet == "Main_AllSpots" & SE == "SE5" &
    Site %in% SITE_ORDER & Contrast %in% CONTRAST_ORDER &
    Signature %in% SIG_ORDER
]
if (nrow(d) != 24L) {
  stop("Figure 5I expects 24 SE5 correlation rows, got ", nrow(d), call. = FALSE)
}
if (anyDuplicated(d, by = c("Site", "Contrast", "Signature"))) {
  stop("Duplicated Site / Contrast / Signature combinations.", call. = FALSE)
}
expected_keys <- CJ(Site = SITE_ORDER, Contrast = CONTRAST_ORDER,
                    Signature = SIG_ORDER, sorted = FALSE)
key_text <- function(z) paste(z$Site, z$Contrast, z$Signature, sep = "|")
if (!setequal(key_text(d), key_text(expected_keys))) {
  stop("Missing/unexpected frozen correlation combinations.", call. = FALSE)
}
if (any(d$CandidateLayer != unname(EXPECTED_LAYER[d$Signature]))) {
  stop("Fibroblast/myCAF/Macrophage layers do not match frozen M7.4B.", call. = FALSE)
}
for (nm in c("N", "Rho", "P", "P_BH_within_SE_site_contrast")) {
  if (!is.numeric(d[[nm]]) || any(!is.finite(d[[nm]]))) {
    stop("Invalid numeric field in frozen data: ", nm, call. = FALSE)
  }
}
if (any(abs(d$Rho) > 1) || any(d$P < 0 | d$P > 1) ||
    any(d$P_BH_within_SE_site_contrast < 0 |
        d$P_BH_within_SE_site_contrast > 1)) {
  stop("Frozen correlation / P values outside valid range.", call. = FALSE)
}
expected_n <- vapply(seq_len(nrow(d)), function(i) {
  site <- d$Site[[i]]
  if (d$Contrast[[i]] == "Edge_minus_Core") {
    EXPECTED_N_EDGE[[site]]
  } else {
    EXPECTED_N_JUXTA[[site]]
  }
}, integer(1))
if (!identical(as.integer(d$N), as.integer(expected_n))) {
  stop("Patient counts differ from frozen M7.4B cohort.", call. = FALSE)
}

# Audit specific frozen anchor results; stop rather than plot the wrong SE.
anchors <- data.table(
  Site = c("Primary", "Primary", "LiM", "LuM", "PerM"),
  Contrast = c("Edge_minus_Core", "Edge_minus_Core",
               "Juxta_minus_Edge", "Juxta_minus_Edge", "Juxta_minus_Edge"),
  Signature = c("Fibroblast", "myCAF", "Fibroblast", "Fibroblast", "myCAF"),
  ExpectedRho = c(0.853146853, 0.839160839, 0.781818182,
                  0.942857143, 0.748251748)
)
audit <- merge(anchors, d[, .(Site, Contrast, Signature, Rho)],
               by = c("Site", "Contrast", "Signature"), all.x = TRUE,
               sort = FALSE)
if (nrow(audit) != nrow(anchors) || anyNA(audit$Rho) ||
    any(abs(audit$Rho - audit$ExpectedRho) > 1e-5)) {
  stop("Biological anchor correlations disagree with frozen results.", call. = FALSE)
}
message("[QA] 24/24 fixed SE5 coefficients and original adjusted P values verified.")

# ---- 3. Figure-facing values; original statistics remain unmodified ----------
d[, AdjustedSignificant := P_BH_within_SE_site_contrast < 0.05]
d[, Display := paste0(sprintf("%.2f", Rho),
                       fifelse(AdjustedSignificant, "*", ""))]
d[, TextColor := fifelse(abs(Rho) >= 0.72, "#FFFFFF", INK)]
d[, SiteF := factor(Site, levels = SITE_ORDER)]
d[, ContrastF := factor(CONTRAST_LABEL[Contrast],
                        levels = unname(CONTRAST_LABEL[CONTRAST_ORDER]))]
# ggplot draws discrete y from bottom to top: Fibroblast first is top.
d[, SignatureF := factor(Signature, levels = rev(SIG_ORDER))]
setorder(d, ContrastF, SignatureF, SiteF)

# Exact plotted values retained for manuscript submission and panel reproduction.
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
plotdata_path <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, "_plotdata.tsv"))
plotdata <- d[, .(
  Panel = "Figure 5I", AnalysisSet, SE, Site, Contrast,
  Signature, CandidateLayer, N, Rho, P,
  P_BH_within_SE_site_contrast, AdjustedSignificant, Display
)]
fwrite(plotdata, plotdata_path, sep = "\t")

# ---- 4. Compact main-figure matrix ------------------------------------------
p <- ggplot(d, aes(x = SiteF, y = SignatureF)) +
  geom_tile(aes(fill = Rho), width = 0.94, height = 0.86,
            color = "#FFFFFF", linewidth = 0.30) +
  geom_text(aes(label = Display, color = TextColor),
            size = 2.35, family = FONT, show.legend = FALSE) +
  facet_grid(rows = vars(ContrastF), scales = "free_y",
             space = "free_y", switch = "y", drop = FALSE) +
  scale_color_identity() +
  scale_fill_gradient2(
    low = NEGATIVE_BLUE, mid = NEUTRAL, high = POSITIVE_RED,
    midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1),
    name = expression("Spearman " * rho),
    guide = guide_colorbar(
      title.position = "left", title.hjust = 0,
      barwidth = grid::unit(25, "mm"),
      barheight = grid::unit(2.2, "mm"),
      ticks = TRUE, frame.colour = NA
    )
  ) +
  scale_x_discrete(position = "top", limits = SITE_ORDER,
                   expand = expansion(add = 0.07)) +
  scale_y_discrete(limits = rev(SIG_ORDER),
                   expand = expansion(add = 0.08)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_family = FONT, base_size = 7) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x.top = element_text(size = 7.0, face = "bold", color = INK,
                                   margin = margin(b = 2)),
    axis.text.y = element_text(size = 6.6, color = INK,
                               margin = margin(r = 2.5)),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(size = 6.6, color = INK,
                                     angle = 90, margin = margin(r = 1)),
    panel.spacing.y = grid::unit(1.5, "mm"),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 6.4, color = INK),
    legend.text = element_text(size = 6.0, color = INK),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(-3, 0, -2, 0),
    plot.margin = margin(2.5, 3, 2, 2.5, unit = "mm")
  )

# ---- 5. Editable SVG, vector PDF, and high-res PNG ----------------------------
svg_file <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".svg"))
pdf_file <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".pdf"))
png_file <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".png"))
save_plot <- function(path, device, ...) {
  ggsave(filename = path, plot = p, width = FIG_W_MM,
         height = FIG_H_MM, units = "mm", bg = "white",
         device = device, ...)
}
save_plot(svg_file, svglite::svglite, fix_text_size = FALSE)
if (isTRUE(capabilities("cairo"))) {
  save_plot(pdf_file, grDevices::cairo_pdf)
} else {
  save_plot(pdf_file, grDevices::pdf)
}
save_plot(png_file, "png", dpi = DPI)

qa_file <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, "_QA.txt"))
writeLines(c(
  "Figure 5I | SE5–Fibroblast/myCAF spatial correspondence",
  "Frozen M7.4B Main_AllSpots SE5; patient-level Spearman rho, no recomputation.",
  "4 sites x 2 contrasts x 3 signatures = 24 coefficients.",
  "Broad_TME: Fibroblast, Macrophage. CAF_state_refinement: myCAF.",
  "Asterisk: original P_BH_within_SE_site_contrast < 0.05.",
  "myCAF is a CAF-state interpretation of the Fibroblast layer, not an independent validation.",
  "Macrophage is a comparator; significance of correlation differences was not tested.",
  "Panel dimensions: 111 x 49 mm; planned beside Figure 5J in new bottom row.",
  paste("Input:", input_file),
  paste("Plotdata:", plotdata_path),
  paste("SVG:", svg_file), paste("PDF:", pdf_file), paste("PNG:", png_file)
), qa_file)
message("[OUTPUT] ", svg_file)
message("[OUTPUT] ", pdf_file)
message("[OUTPUT] ", png_file)
message("[OUTPUT] ", plotdata_path)
message("[DONE] Figure 5I v1")
