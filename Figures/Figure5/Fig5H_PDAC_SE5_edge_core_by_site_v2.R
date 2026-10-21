#!/usr/bin/env Rscript
# =============================================================================
# Figure 5H  |  SE5 tumour-side Edge minus Core abundance contrast
# Correction v3: exclude region-ineligible patient-site contrasts before QA
# Inputs:  M7_3B_patient_site_spatial_contrasts.tsv (Main_AllSpots only)
# Output:  SE_metastasis/Figures/Figure 5/Figure 5H/
# No additional statistical hypothesis tests are carried out.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
INPUT_OVERRIDE <- NULL  # Optional, specify existing full TSV path if necessary

RESULTS_ROOT <- file.path(PROJECT_ROOT, "results", "03_MultiOrgan", "PDAC_Nature2025")
OUTPUT_DIR <- file.path(PROJECT_ROOT, "Figures", "Figure 5", "Figure 5H")
OUTPUT_STEM <- "Fig5H_PDAC_SE5_edge_core_by_site_v1"

SITE_ORDER <- c("Primary", "LiM", "LuM", "PerM")
SITE_COLORS <- c(Primary = "#7A7A7A", LiM = "#4E79A7",
                 LuM = "#5BA89A", PerM = "#D06E71")

# Frozen M7.3B direct contrasts (raw, two-sided Wilcoxon P; patient unit).
# Only displayed, not recalculated here.
frozen <- data.table(
  Site = SITE_ORDER,
  ExpectedN = c(12L, 10L, 6L, 11L),
  ExpectedPositive = c(11L, 9L, 5L, 8L),
  ExpectedMedian = c(0.0293003965, 0.0100722301, 0.0120682500, 0.0234430600),
  P = c(0.003263717, 0.052787001, 0.401678166, 0.045446946)
)

find_one_input <- function(root, filename) {
  direct <- file.path(root, "M7_3_spatial_boundary", filename)
  if (file.exists(direct)) return(direct)
  hits <- list.files(root, pattern = paste0("^", gsub("\\.", "\\\\.", filename), "$"),
                     recursive = TRUE, full.names = TRUE)
  hits <- hits[file.exists(hits) & !dir.exists(hits)]
  if (length(hits) != 1L) {
    stop("Expected exactly one input file named ", filename,
         " under ", root, "; found ", length(hits),
         if (length(hits)) paste0("\n", paste(hits, collapse = "\n")) else "",
         call. = FALSE)
  }
  hits[[1L]]
}

input_file <- if (!is.null(INPUT_OVERRIDE) && nzchar(INPUT_OVERRIDE)) {
  INPUT_OVERRIDE
} else {
  find_one_input(RESULTS_ROOT, "M7_3B_patient_site_spatial_contrasts.tsv")
}
if (!file.exists(input_file)) stop("Input file not found: ", input_file, call. = FALSE)
message("[INPUT] ", normalizePath(input_file))

raw <- fread(input_file, showProgress = FALSE)
required <- c("AnalysisSet", "PatientID", "Site", "SE", "Contrast",
              "RegionA", "RegionB", "RegionAValue", "RegionBValue", "Delta")
missing <- setdiff(required, names(raw))
if (length(missing)) {
  stop("Input missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
}
for (nm in c("AnalysisSet", "PatientID", "Site", "SE", "Contrast",
             "RegionA", "RegionB")) {
  set(raw, j = nm, value = trimws(as.character(raw[[nm]])))
}

d_all <- raw[
  AnalysisSet == "Main_AllSpots" & SE == "SE5" &
    Contrast == "Edge_minus_Core" & Site %in% SITE_ORDER,
  .(PatientID, Site, RegionA, RegionB,
    RegionAValue = as.numeric(RegionAValue),
    RegionBValue = as.numeric(RegionBValue),
    Delta = as.numeric(Delta))
]
if (!nrow(d_all)) {
  stop("No Main_AllSpots SE5 Edge_minus_Core rows.", call. = FALSE)
}
if (anyDuplicated(d_all, by = c("PatientID", "Site"))) {
  stop("Duplicate PatientID-Site rows found.", call. = FALSE)
}
if (!all(d_all$RegionA == "Tumour Edge" &
         d_all$RegionB == "Tumour Core")) {
  stop("Input contrast region definition differs from Edge - Core.",
       call. = FALSE)
}

# Missing Tumour Core for one site of Pt-12, Pt-6 and Pt-13 is documented
# in frozen M7.3B. These patient-site contrasts are formally ineligible.
# Exclude only rows with unavailable Core; do not impute or set Delta to zero.
ineligible <- d_all[!is.finite(Delta)]
if (nrow(ineligible)) {
  unexpected <- ineligible[
    !is.finite(RegionAValue) | is.finite(RegionBValue)
  ]
  if (nrow(unexpected)) {
    print(unexpected)
    stop("Unexpected non-finite Delta not explained by missing Tumour Core.",
         call. = FALSE)
  }
  expected_ineligible <- data.table(
    PatientID = c("Pt-12", "Pt-6", "Pt-13"),
    Site = c("Primary", "LiM", "PerM")
  )
  actual_keys <- paste(ineligible$PatientID, ineligible$Site, sep = "|")
  expected_keys <- paste(expected_ineligible$PatientID,
                         expected_ineligible$Site, sep = "|")
  if (!setequal(actual_keys, expected_keys) ||
      length(actual_keys) != length(expected_keys)) {
    print(ineligible)
    stop("Missing-region patient-site entries differ from frozen M7.3B.",
         call. = FALSE)
  }
  message("[QA] Excluding ", nrow(ineligible),
          " patient-site contrast(s) with unavailable Tumour Core:")
  print(ineligible[, .(PatientID, Site, RegionBValue, Delta)])
}

d <- d_all[is.finite(Delta)]
if (!nrow(d) || any(!is.finite(d$Delta))) {
  stop("No valid finite patient-site contrasts after region eligibility QA.",
       call. = FALSE)
}
# Exclusion reproduces the pre-specified patient-level cohort, n=39.
if (nrow(d) != sum(frozen$ExpectedN)) {
  stop("Eligible observation count differs from frozen M7.3B (expected 39).",
       call. = FALSE)
}

summary <- d[, .(
  N = .N,
  Positive = sum(Delta > 0),
  Negative = sum(Delta < 0),
  Zero = sum(Delta == 0),
  MedianDelta = median(Delta)
), by = Site]
summary <- merge(summary, frozen, by = "Site", all = TRUE, sort = FALSE)
if (anyNA(summary[, .(N, Positive, MedianDelta, P)])) {
  stop("Missing site group or frozen statistic in summary.", call. = FALSE)
}
if (any(summary$N != summary$ExpectedN) ||
    any(summary$Positive != summary$ExpectedPositive) ||
    any(abs(summary$MedianDelta - summary$ExpectedMedian) > 1e-5)) {
  print(summary)
  stop("M7.3B frozen sample size/direction/median QA did not match.", call. = FALSE)
}
summary[, Site := factor(Site, levels = SITE_ORDER)]
setorder(summary, Site)
d[, Site := factor(Site, levels = SITE_ORDER)]

message("[QA] Matched frozen M7.3B summary:")
print(summary[, .(Site, N, Positive, MedianDelta, P)])

fmt_p <- function(x) ifelse(x < 0.001, "P < 0.001", paste0("P = ", sprintf("%.3f", x)))
summary[, Annotation := paste0(Positive, "/", N, " >0\n", fmt_p(P))]
summary[, XLab := paste0(as.character(Site), "\nn=", N)]
xlabels <- setNames(summary$XLab, as.character(summary$Site))

set.seed(5105)
y_bottom <- min(d$Delta) - 0.012
y_top <- max(d$Delta) + 0.036
summary[, AnnotY := y_top - 0.007]

p <- ggplot(d, aes(x = Site, y = Delta)) +
  geom_hline(yintercept = 0, colour = "#9DA3A9",
             linewidth = 0.35, linetype = "22") +
  geom_boxplot(aes(fill = Site), width = 0.48, outlier.shape = NA,
               linewidth = 0.43, colour = "#464646", alpha = 0.26) +
  geom_point(aes(fill = Site), shape = 21, size = 1.5,
             stroke = 0.25, colour = "#444444", alpha = 0.92,
             position = position_jitter(width = 0.095, height = 0)) +
  geom_text(data = summary, inherit.aes = FALSE,
            aes(x = Site, y = AnnotY, label = Annotation),
            size = 1.95, family = "Arial", colour = "#484848",
            lineheight = 0.92, vjust = 1.0) +
  scale_fill_manual(values = SITE_COLORS, breaks = SITE_ORDER) +
  scale_x_discrete(labels = xlabels, drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0))) +
  coord_cartesian(ylim = c(y_bottom, y_top), clip = "off") +
  labs(x = NULL, y = "SE5 abundance\n(Edge - Core)") +
  theme_classic(base_family = "Arial", base_size = 7) +
  theme(
    axis.title.y = element_text(size = 7.0, margin = margin(r = 3, unit = "pt")),
    axis.text.x = element_text(size = 6.5, colour = "#303030", lineheight = 0.95),
    axis.text.y = element_text(size = 6.3, colour = "#303030"),
    axis.line = element_line(linewidth = 0.36, colour = "#333333"),
    axis.ticks = element_line(linewidth = 0.33, colour = "#333333"),
    axis.ticks.length = unit(1.4, "pt"),
    panel.grid = element_blank(),
    legend.position = "none",
    plot.margin = margin(3.5, 3.0, 2.5, 2.5, unit = "mm")
  )

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
file_pdf <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".pdf"))
file_png <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, ".png"))
file_qa  <- file.path(OUTPUT_DIR, paste0(OUTPUT_STEM, "_summary.tsv"))

fwrite(summary[, .(Site, N, Positive, Negative, Zero, MedianDelta, P)],
       file_qa, sep = "\t")

ggsave(file_pdf, plot = p, width = 79, height = 57, units = "mm",
       device = grDevices::cairo_pdf, bg = "white")
ggsave(file_png, plot = p, width = 79, height = 57, units = "mm",
       dpi = 600, bg = "white")
message("[OUTPUT] ", file_pdf)
message("[OUTPUT] ", file_png)
message("[OUTPUT] ", file_qa)
message("[DONE]")
