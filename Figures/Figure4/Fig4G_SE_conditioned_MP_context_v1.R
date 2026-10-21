#!/usr/bin/env Rscript
# =============================================================================
# Figure 4G | SE-conditioned MP context in CRC liver Micro / Macro
# Fig4G_SE_conditioned_MP_context_v2.R
#
# Frozen source: M6.8B / M6_8B_patient_context_profiles.tsv
# Plotting only: patient-level descriptive aggregation, no MP discovery,
# spatial scoring, resampling, or per-MP significance testing.
#
# Red = positive SE-conditioned interface context relative to density baseline.
# Blue = negative context relative to density baseline.
# Dot size = fraction of patients agreeing with the median effect direction.
#
# Figure 4G is restricted to Micro/Macro and CLiM MPs, which share a program
# definition. The Primary CRC MP homology is reserved for Figure 4H/I.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
  library(grid)
})

BASE <- "./SE_metastasis"
RESULTS_ROOT <- file.path(BASE, "results", "02_MicroMacro", "GSE294385")
OUT_DIR <- file.path(BASE, "Figures", "Figure 4", "Figure 4G")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Optionally set an exact path here if multiple copies of the frozen table exist.
CONTEXT_FILE_OVERRIDE <- NA_character_

# --------------------- 1. Resolve frozen file ------------------------------
# Actual frozen filename (verified against the user's screenshot):
#   M6_8B_patient_context_profiles.tsv
# Older/alternative exports may be named patient_context_profiles.tsv.
# Search is limited to M6.8B source data; no substitute datasets are used.
if (!dir.exists(RESULTS_ROOT)) {
  stop("M6 results directory not found: ", RESULTS_ROOT)
}

if (is.na(CONTEXT_FILE_OVERRIDE)) {
  files <- list.files(
    RESULTS_ROOT,
    pattern = "^(M6_8B_)?patient_context_profiles\\.tsv$",
    full.names = TRUE,
    recursive = TRUE,
    ignore.case = TRUE
  )
  files <- files[file.exists(files)]

  # Prefer the official prefixed filename wherever it is found.
  prefixed <- files[tolower(basename(files)) ==
                      "m6_8b_patient_context_profiles.tsv"]
  if (length(prefixed)) files <- prefixed

  # Do not silently select among duplicate frozen tables.
  if (length(files) == 0L) {
    message("[QA] Context TSV files available under M6 results:\n")
    other <- list.files(
      RESULTS_ROOT, pattern = "context.*\\.tsv$",
      recursive = TRUE, full.names = TRUE, ignore.case = TRUE
    )
    if (length(other)) message(paste(other, collapse = "\n"))
    stop(
      "M6_8B_patient_context_profiles.tsv was not found under:\n",
      RESULTS_ROOT,
      "\nSet CONTEXT_FILE_OVERRIDE to its full local path."
    )
  }
  if (length(files) > 1L) {
    stop(
      "Multiple context tables were found; specify CONTEXT_FILE_OVERRIDE:\n",
      paste(files, collapse = "\n")
    )
  }
  CONTEXT_FILE <- files[[1L]]
} else {
  CONTEXT_FILE <- CONTEXT_FILE_OVERRIDE
}

if (!file.exists(CONTEXT_FILE)) stop("Input not found: ", CONTEXT_FILE)
raw <- fread(CONTEXT_FILE, showProgress = FALSE)
cat("[Input] ", CONTEXT_FILE, "\n", sep = "")
cat("[Columns] ", paste(names(raw), collapse = ", "), "\n", sep = "")

# --------------------- 2. Strict schema adapter ---------------------------
# No automatic interpretation of unrelated numeric columns. Only accepted
# alternative names for the same frozen M6.8B patient-context fields.
get_field <- function(dt, accepted, label, required = TRUE) {
  nms <- names(dt)
  hits <- nms[tolower(nms) %in% tolower(accepted)]
  if (length(hits) != 1L) {
    if (!required && length(hits) == 0L) return(NA_character_)
    stop("Cannot uniquely identify '", label, "' in frozen file. Accepted: ",
         paste(accepted, collapse = ", "),
         "\nActual columns: ", paste(nms, collapse = ", "))
  }
  hits[[1L]]
}

patient_col <- get_field(raw, c("PatientID", "patient_id"), "patient ID")
state_col <- get_field(raw, c("State", "LesionState"), "lesion state")
se_col <- get_field(raw, c("SE", "FocalSE", "Ecotype"), "focal SE")
feature_col <- get_field(raw, c("Feature", "ContextFeature", "ProgramFeature"),
                         "interface feature", required = FALSE)
value_col <- get_field(raw,
                       c("ContextDelta", "Context_Delta", "ContextDelta_ObsMinusBaseline"),
                       "patient-level context delta", required = FALSE)

if (!is.na(feature_col)) {
  if (is.na(value_col)) {
    stop("Long-format context table found, but ContextDelta column is missing.\n",
         "Available columns: ", paste(names(raw), collapse = ", "))
  }
  dt <- data.table(
    PatientID = as.character(raw[[patient_col]]),
    State = as.character(raw[[state_col]]),
    SE = as.character(raw[[se_col]]),
    Feature = as.character(raw[[feature_col]]),
    ContextDelta = suppressWarnings(as.numeric(raw[[value_col]]))
  )
} else {
  # Support a frozen wide patient-context profile with one column per feature.
  feature_cols <- grep("^(TumorSide|StromaSide)::CLiM_", names(raw),
                       value = TRUE, ignore.case = TRUE)
  if (length(feature_cols) == 0L) {
    stop("No Feature field and no TumorSide::CLiM_/StromaSide::CLiM_ ",
         "columns were found.\nAvailable columns: ",
         paste(names(raw), collapse = ", "))
  }
  dt <- data.table(
    PatientID = as.character(raw[[patient_col]]),
    State = as.character(raw[[state_col]]),
    SE = as.character(raw[[se_col]])
  )
  dt <- cbind(dt, raw[, ..feature_cols])
  dt <- melt(dt,
             id.vars = c("PatientID", "State", "SE"),
             measure.vars = feature_cols,
             variable.name = "Feature", value.name = "ContextDelta")
  dt[, ContextDelta := suppressWarnings(as.numeric(ContextDelta))]
}

dt[, `:=`(State = trimws(State), SE = toupper(trimws(SE)),
           Feature = trimws(Feature))]
dt <- dt[State %in% c("Micro", "Macro") & SE %in% c("SE5", "SE7")]
if (nrow(dt) == 0L) stop("No Micro/Macro × SE5/SE7 context rows in frozen file.")
if (anyNA(dt$ContextDelta) || any(!is.finite(dt$ContextDelta))) {
  stop("Non-finite ContextDelta values encountered. Check frozen source.")
}
if (anyNA(dt$PatientID) || any(dt$PatientID == "")) {
  stop("Missing PatientID. The patient must be the biological unit.")
}

# Accept exactly the side :: CLiM-program expression used in the report.
if (any(!grepl("^(TumorSide|StromaSide)::CLiM_", dt$Feature))) {
  bad <- unique(dt[!grepl("^(TumorSide|StromaSide)::CLiM_", Feature), Feature])
  stop("Unrecognized MP feature labels; no silent remapping:\n",
       paste(head(bad, 20L), collapse = "\n"))
}
dt[, Side := sub("::.*$", "", Feature)]
dt[, MP := sub("^(TumorSide|StromaSide)::CLiM_", "", Feature)]

# Same patient may have several liver sections. Preserve patient equal-weighting:
# only descriptive aggregation within already frozen patient-level rows.
patient_dt <- dt[, .(ContextDelta = median(ContextDelta)),
                 by = .(PatientID, State, SE, Side, MP)]

# --------------------- 3. Cohort QA --------------------------------------
cohort_qa <- unique(patient_dt[, .(State, SE, PatientID)])[
  , .(nPatients = uniqueN(PatientID)), by = .(State, SE)
]
print(cohort_qa)
if (any(cohort_qa$nPatients != 10L) || nrow(cohort_qa) != 4L) {
  stop("Expected 10 patients each for Micro/Macro × SE5/SE7. ",
       "Check frozen patient-level input.")
}

MP_ORDER <- c(
  "myCAF", "iCAF", "SMC", "Endo",
  "T_B", "Mac_CD68", "Mac_CLEC4G", "Neutrophil", "Inflammatory",
  "Hepatocyte", "EP_KRT7", "TU_CEACAM5", "TU_SLC2A1", "TU_Cycling"
)

observed_mps <- unique(patient_dt$MP)
if (!setequal(observed_mps, MP_ORDER)) {
  stop("Expected exactly the 14 frozen CLiM MPs.\nMissing: ",
       paste(setdiff(MP_ORDER, observed_mps), collapse = ", "),
       "\nExtra: ", paste(setdiff(observed_mps, MP_ORDER), collapse = ", "))
}

# --------------------- 4. Plot-only summaries -----------------------------
plot_dt <- patient_dt[
  , .(
    MedianContextDelta = median(ContextDelta),
    FractionPositive = mean(ContextDelta > 0),
    nPatients = uniqueN(PatientID)
  ), by = .(State, SE, Side, MP)
]

plot_dt[, DirectionConsistency := fifelse(
  MedianContextDelta >= 0, FractionPositive, 1 - FractionPositive
)]

# n=10 in each subgroup; never render an unavailable cell as a zero.
if (any(plot_dt$nPatients != 10L)) {
  warning("Some MP contexts have fewer than 10 patients; inspect the QA table.")
}

xmap <- CJ(SE = c("SE5", "SE7"), State = c("Micro", "Macro"),
           Side = c("TumorSide", "StromaSide"))
xmap[, X := fifelse(SE == "SE5", 0L, 4L) +
              fifelse(State == "Micro", 0L, 2L) +
              fifelse(Side == "TumorSide", 1L, 2L)]
plot_dt <- merge(plot_dt, xmap, by = c("SE", "State", "Side"), all.x = TRUE)
plot_dt[, Y := match(MP, rev(MP_ORDER))]
if (anyNA(plot_dt$X) || anyNA(plot_dt$Y)) stop("Invalid plot coordinates.")

# Audit key frozen biological anchors from M6.8B report (no overriding values).
anchor <- plot_dt[
  (SE == "SE5" & MP == "myCAF") |
  (SE == "SE7" & MP %in% c("T_B", "Hepatocyte", "Mac_CLEC4G")),
  .(State, SE, Side, MP, MedianContextDelta, FractionPositive)
][order(SE, MP, State, Side)]
cat("\n[Key context rows]\n")
print(anchor)

# --------------------- 5. Publication plot -------------------------------
SE_COLS <- c(SE5 = "#E3A42A", SE7 = "#8E67C7")
val_lim <- max(abs(plot_dt$MedianContextDelta), na.rm = TRUE)
val_lim <- ceiling(val_lim / 0.05) * 0.05
if (!is.finite(val_lim) || val_lim < 0.05) val_lim <- 0.05

canvas <- CJ(X = 1:8, Y = 1:14)
pt_to_mm <- 1 / 2.845276

p <- ggplot() +
  geom_tile(data = canvas, aes(x = X, y = Y),
            width = 0.86, height = 0.86,
            fill = "#F7F7F7", color = "#E9E9E9", linewidth = 0.20) +
  geom_point(data = plot_dt,
             aes(x = X, y = Y, fill = MedianContextDelta,
                 size = DirectionConsistency),
             shape = 21, color = "#555555", stroke = 0.19) +
  # Stable, unambiguous separators for the state and SE blocks.
  annotate("segment", x = 2.5, xend = 2.5, y = 0.5, yend = 14.5,
           colour = "#B8B8B8", linewidth = 0.25) +
  annotate("segment", x = 4.5, xend = 4.5, y = 0.5, yend = 14.5,
           colour = "#747474", linewidth = 0.47) +
  annotate("segment", x = 6.5, xend = 6.5, y = 0.5, yend = 14.5,
           colour = "#B8B8B8", linewidth = 0.25) +
  annotate("segment", x = 0.5, xend = 8.5, y = 10.5, yend = 10.5,
           colour = "#DDDDDD", linewidth = 0.26) +
  annotate("segment", x = 0.5, xend = 8.5, y = 5.5, yend = 5.5,
           colour = "#DDDDDD", linewidth = 0.26) +
  annotate("segment", x = 0.5, xend = 8.5, y = 4.5, yend = 4.5,
           colour = "#DDDDDD", linewidth = 0.26) +
  # Group headers, not descriptive panel titles.
  annotate("text", x = 2.5, y = 16.00, label = "SE5",
           family = "Arial", fontface = "bold", size = 7 * pt_to_mm) +
  annotate("text", x = 6.5, y = 16.00, label = "SE7",
           family = "Arial", fontface = "bold", size = 7 * pt_to_mm) +
  annotate("segment", x = 0.64, xend = 4.35, y = 15.68, yend = 15.68,
           linewidth = 0.85, colour = SE_COLS[["SE5"]]) +
  annotate("segment", x = 4.64, xend = 8.35, y = 15.68, yend = 15.68,
           linewidth = 0.85, colour = SE_COLS[["SE7"]]) +
  annotate("text", x = c(1.5, 3.5, 5.5, 7.5),
           y = 15.10, label = c("Micro", "Macro", "Micro", "Macro"),
           family = "Arial", size = 7 * pt_to_mm) +
  scale_x_continuous(breaks = 1:8,
                     labels = rep(c("T", "S"), 4),
                     limits = c(0.5, 8.5), expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:14,
                     labels = rev(MP_ORDER),
                     limits = c(0.5, 16.25), expand = c(0, 0)) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
    limits = c(-val_lim, val_lim), oob = squish,
    name = "SE-conditioned\ncontext delta"
  ) +
  scale_size_continuous(
    range = c(1.2, 4.0), limits = c(0.5, 1.0),
    breaks = c(0.6, 0.8, 1), labels = c("60%", "80%", "100%"),
    name = "Same-direction\npatients"
  ) +
  guides(
    fill = guide_colorbar(order = 1, title.position = "top",
                          barwidth = unit(29, "mm"), barheight = unit(2.5, "mm")),
    size = guide_legend(order = 2, title.position = "top", nrow = 1,
                        override.aes = list(fill = "grey65", color = "grey50"))
  ) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_classic(base_family = "Arial", base_size = 7) +
  theme(
    plot.title = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(size = 7, colour = "black", margin = margin(t = 1)),
    axis.text.y = element_text(size = 7, colour = "black", margin = margin(r = 1.5)),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 6.5, colour = "black"),
    legend.text = element_text(size = 6.5, colour = "black"),
    legend.spacing.x = unit(1, "mm"),
    plot.margin = margin(t = 2, r = 2, b = 1, l = 1, unit = "mm")
  )

# --------------------- 6. Export ------------------------------------------
pdf_out <- file.path(OUT_DIR, "Fig4G_SE_conditioned_MP_context_v1.pdf")
png_out <- file.path(OUT_DIR, "Fig4G_SE_conditioned_MP_context_v1.png")

ggsave(pdf_out, p, width = 120, height = 91, units = "mm", device = cairo_pdf)
ggsave(png_out, p, width = 120, height = 91, units = "mm", dpi = 600,
       bg = "white")

fwrite(plot_dt,
       file.path(OUT_DIR, "Fig4G_MP_context_plotdata_v1.tsv"), sep = "\t")
fwrite(cohort_qa,
       file.path(OUT_DIR, "Fig4G_cohort_QA_v1.tsv"), sep = "\t")

cat("\nFigure 4G plotting completed (script v2)\n")
cat("Input: ", CONTEXT_FILE, "\n", sep = "")
cat("PDF: ", pdf_out, "\nPNG: ", png_out, "\n", sep = "")
