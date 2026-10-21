###############################################################################
# Figure 6C | Patient-level spatial correspondence of SE5 and Fibroblast
# Script version v1
#
# Source 1: Frozen M7.3B patient-site SE5 contrasts
# Source 2: Frozen M7.4B patient-site Fibroblast signature contrasts
# Source 3: Frozen M7.4B SE--TME correlation summary (rho and BH P)
#
# Figure: three metastatic sites, patient-level paired Juxta-minus-Edge
#         SE5 abundance contrast vs Fibroblast signature-score contrast.
#         The trend line is descriptive only. No inferential tests are rerun.
#
# Output: SVG (editable text), PDF, 600-dpi PNG
#         SE_metastasis/Figures/Figure 6/Figure 6C/
# Script revisions should increment the script filename but preserve results
# directory and output basename when no analysis or figure definition changes.
###############################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(svglite)
})

# ---- 0. Configuration --------------------------------------------------------
PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
RESULTS_ROOT <- file.path(PROJECT_ROOT, "results", "03_MultiOrgan", "PDAC_Nature2025")

# Optional explicit file overrides; usually leave NULL.
SE5_INPUT_OVERRIDE <- NULL
FIBROBLAST_INPUT_OVERRIDE <- NULL
CORRELATION_INPUT_OVERRIDE <- NULL

OUTPUT_DIR <- file.path(PROJECT_ROOT, "Figures", "Figure 6", "Figure 6C")
OUTPUT_STEM <- "Fig6C_PDAC_SE5_Fibroblast_spatial_correspondence"

FONT_FAMILY <- "Arial"
FIG_WIDTH_MM <- 138
FIG_HEIGHT_MM <- 55
DPI <- 600
INK <- "#292929"
SITE_ORDER <- c("LiM", "LuM", "PerM")
SITE_COLORS <- c(LiM = "#4E79A7", LuM = "#5BA89A", PerM = "#D06E71")
CONTRAST_TARGET <- "Juxta_minus_Edge"

# ---- 1. Locate the exact existing frozen inputs -----------------------------
find_exact_file <- function(filename, override = NULL) {
  if (!is.null(override) && length(override) == 1L && nzchar(override)) {
    if (!file.exists(override)) stop("File override does not exist: ", override, call. = FALSE)
    return(normalizePath(override, mustWork = TRUE))
  }
  if (!dir.exists(RESULTS_ROOT)) stop("Results root does not exist: ", RESULTS_ROOT, call. = FALSE)
  possible <- list.files(RESULTS_ROOT, recursive = TRUE, full.names = TRUE)
  hits <- possible[basename(possible) == filename]
  hits <- hits[file.exists(hits) & !dir.exists(hits)]
  if (length(hits) != 1L) {
    stop("Expected exactly one copy of ", filename, " under ", RESULTS_ROOT,
         "; found ", length(hits), ".",
         if (length(hits)) paste0("\n", paste(hits, collapse = "\n")) else "",
         "\nSpecify the corresponding *_INPUT_OVERRIDE if needed.", call. = FALSE)
  }
  normalizePath(hits[[1L]], mustWork = TRUE)
}

se5_path <- find_exact_file("M7_3B_patient_site_spatial_contrasts.tsv", SE5_INPUT_OVERRIDE)
fib_path <- find_exact_file("M7_4B_patient_site_spatial_contrasts.tsv", FIBROBLAST_INPUT_OVERRIDE)
cor_path <- find_exact_file("M7_4B_SE_TME_spatial_contrast_correlations.tsv", CORRELATION_INPUT_OVERRIDE)
message("[INPUT] SE5: ", se5_path)
message("[INPUT] Fibroblast: ", fib_path)
message("[INPUT] Correlations: ", cor_path)

se5_raw <- fread(se5_path)
fib_raw <- fread(fib_path)
cor_raw <- fread(cor_path)

require_cols <- function(dt, cols, label) {
  missing <- setdiff(cols, names(dt))
  if (length(missing)) {
    stop(label, " missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  }
}
require_cols(se5_raw,
             c("AnalysisSet", "PatientID", "Site", "SE", "Contrast", "Delta"), "M7.3B")
require_cols(fib_raw,
             c("AnalysisSet", "PatientID", "Site", "Signature", "Contrast", "Delta"), "M7.4B")
require_cols(cor_raw,
             c("AnalysisSet", "Site", "SE", "Signature", "CandidateLayer",
               "Contrast", "N", "Rho", "P_BH_within_SE_site_contrast"), "M7.4B correlations")

# ---- 2. One row per patient + site in frozen Main_AllSpots -------------------
se5_dt <- copy(se5_raw)[
  trimws(as.character(AnalysisSet)) == "Main_AllSpots" &
    trimws(as.character(SE)) == "SE5" &
    trimws(as.character(Contrast)) == CONTRAST_TARGET &
    trimws(as.character(Site)) %in% SITE_ORDER,
  .(PatientID = trimws(as.character(PatientID)),
    Site = trimws(as.character(Site)),
    SE5Delta = as.numeric(Delta))
]
fib_dt <- copy(fib_raw)[
  trimws(as.character(AnalysisSet)) == "Main_AllSpots" &
    trimws(as.character(Signature)) == "Fibroblast" &
    trimws(as.character(Contrast)) == CONTRAST_TARGET &
    trimws(as.character(Site)) %in% SITE_ORDER,
  .(PatientID = trimws(as.character(PatientID)),
    Site = trimws(as.character(Site)),
    FibroblastDelta = as.numeric(Delta))
]

if (anyDuplicated(se5_dt[, .(PatientID, Site)]) ||
    anyDuplicated(fib_dt[, .(PatientID, Site)])) {
  stop("Duplicate patient/site combinations in main frozen contrasts.", call. = FALSE)
}

plot_dt <- merge(se5_dt, fib_dt, by = c("PatientID", "Site"), all = FALSE)
if (nrow(plot_dt) != 29L ||
    anyNA(plot_dt[, .(PatientID, Site, SE5Delta, FibroblastDelta)]) ||
    any(!is.finite(plot_dt$SE5Delta)) || any(!is.finite(plot_dt$FibroblastDelta))) {
  stop("Expected 29 complete patient-site matched SE5/Fibroblast values.", call. = FALSE)
}
if (!setequal(paste(se5_dt$PatientID, se5_dt$Site),
              paste(fib_dt$PatientID, fib_dt$Site))) {
  stop("M7.3B and M7.4B patient/site cohorts do not match.", call. = FALSE)
}

rho_ref <- copy(cor_raw)[
  trimws(as.character(AnalysisSet)) == "Main_AllSpots" &
    trimws(as.character(SE)) == "SE5" &
    trimws(as.character(Signature)) == "Fibroblast" &
    trimws(as.character(CandidateLayer)) == "Broad_TME" &
    trimws(as.character(Contrast)) == CONTRAST_TARGET &
    trimws(as.character(Site)) %in% SITE_ORDER,
  .(Site = trimws(as.character(Site)),
    N = as.integer(N),
    Rho = as.numeric(Rho),
    BH_P = as.numeric(P_BH_within_SE_site_contrast))
]

if (nrow(rho_ref) != 3L || anyDuplicated(rho_ref$Site) ||
    any(!is.finite(rho_ref$Rho)) || any(!is.finite(rho_ref$BH_P))) {
  stop("Missing or invalid correlation rows for LiM/LuM/PerM.", call. = FALSE)
}

expected_n <- c(LiM = 11L, LuM = 6L, PerM = 12L)
for (which_site in SITE_ORDER) {
  d <- plot_dt[Site == which_site]
  r <- rho_ref[Site == which_site]
  if (nrow(d) != expected_n[[which_site]] || r$N[[1L]] != nrow(d)) {
    stop("Patient count mismatch in ", which_site, call. = FALSE)
  }
  # Descriptive QA only: the plotted patient values must reproduce the
  # original Spearman coefficient; never recalculate P for the figure.
  observed_rho <- suppressWarnings(cor(d$SE5Delta, d$FibroblastDelta, method = "spearman"))
  if (!is.finite(observed_rho) || abs(observed_rho - r$Rho[[1L]]) > 1e-6) {
    stop("Patient-level correlation differs from frozen M7.4B result in ",
         which_site, call. = FALSE)
  }
  message(sprintf("[QA] %s  n=%d  rho=%.4f  BH-P=%.4g",
                  which_site, nrow(d), observed_rho, r$BH_P[[1L]]))
}

# ---- 3. Site-specific scatterplots with an illustrative linear guide --------
# An individual patient is a biological replicate. The grey linear fit is
# descriptive only, not the reported Spearman test or a mechanistic model.
plot_dt[, Site := factor(Site, levels = SITE_ORDER)]
plot_dt[, SiteLabel := factor(
  paste0(as.character(Site), " (n=", expected_n[as.character(Site)], ")"),
  levels = paste0(SITE_ORDER, " (n=", expected_n[SITE_ORDER], ")")
)]
rho_ref[, SiteLabel := factor(
  paste0(Site, " (n=", expected_n[Site], ")"),
  levels = levels(plot_dt$SiteLabel)
)]
rho_ref[, Annotation := sprintf("rho = %.2f    BH P = %.3f", Rho, BH_P)]

# Keep comparable x scales; free y scales preserve detail despite
# larger fibroblast contrast dispersion in LiM.
x_min <- -0.072
x_max <-  0.058
rho_ref[, x_label := x_min + 0.005]
ann_y <- plot_dt[, .(max_y = max(FibroblastDelta), min_y = min(FibroblastDelta)),
                  by = SiteLabel]
ann_y[, y_label := max_y + 0.14 * pmax(max_y - min_y, 0.10)]
rho_ref <- merge(rho_ref, ann_y[, .(SiteLabel, y_label)],
                 by = "SiteLabel", all.x = TRUE, sort = FALSE)

p <- ggplot(plot_dt, aes(x = SE5Delta, y = FibroblastDelta)) +
  geom_hline(yintercept = 0, colour = "#B9BFC5", linetype = "dashed", linewidth = 0.26) +
  geom_vline(xintercept = 0, colour = "#B9BFC5", linetype = "dashed", linewidth = 0.26) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "#757F87", linewidth = 0.52, alpha = 0.85) +
  geom_point(aes(fill = Site), shape = 21, size = 2.05,
             stroke = 0.43, colour = "#43515D", alpha = 0.95) +
  geom_text(data = rho_ref,
            aes(x = x_label, y = y_label, label = Annotation),
            inherit.aes = FALSE,
            hjust = 0, vjust = 1, family = FONT_FAMILY,
            size = 2.05, colour = INK) +
  facet_grid(. ~ SiteLabel, scales = "free_y") +
  scale_fill_manual(values = SITE_COLORS, guide = "none") +
  scale_x_continuous(limits = c(x_min, x_max),
                     breaks = c(-0.05, 0, 0.05),
                     labels = c("-0.05", "0", "+0.05"),
                     expand = expansion(mult = 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.20))) +
  labs(x = "SE5 (Juxta - Edge)", y = "Fibroblast (Juxta - Edge)") +
  theme_classic(base_family = FONT_FAMILY, base_size = 7) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(size = 8, colour = INK, face = "bold",
                              margin = margin(b = 3, unit = "pt")),
    panel.spacing.x = grid::unit(3.5, "mm"),
    axis.line = element_line(linewidth = 0.35, colour = INK),
    axis.ticks = element_line(linewidth = 0.28, colour = INK),
    axis.text = element_text(size = 6.2, colour = INK),
    axis.title = element_text(size = 7, colour = INK),
    axis.title.x = element_text(margin = margin(t = 5, unit = "pt")),
    axis.title.y = element_text(margin = margin(r = 5, unit = "pt")),
    plot.margin = margin(4, 3, 4, 3, unit = "mm")
  )

# ---- 4. Standardized outputs -------------------------------------------------
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
svg_path <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".svg"))
pdf_path <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".pdf"))
png_path <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".png"))

save_panel <- function(path, device, ...) {
  ggplot2::ggsave(filename = path, plot = p, device = device,
                  width = FIG_WIDTH_MM, height = FIG_HEIGHT_MM,
                  units = "mm", bg = "white", ...)
}

save_panel(svg_path, svglite::svglite, fix_text_size = FALSE)
if (isTRUE(capabilities("cairo"))) {
  save_panel(pdf_path, grDevices::cairo_pdf)
} else {
  save_panel(pdf_path, grDevices::pdf)
}
save_panel(png_path, "png", dpi = DPI)

message("[OUTPUT] ", svg_path)
message("[OUTPUT] ", pdf_path)
message("[OUTPUT] ", png_path)
message("[DONE] Figure 6C v1")
