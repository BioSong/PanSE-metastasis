#!/usr/bin/env Rscript
# =============================================================================
# Fig4F_tumor_stroma_coordination_v1.R
# Figure 4F | M6.7 GSE294385 frozen tumor–stroma ecological coordination
#
# Left: patient-level cosine similarity of paired Micro→Macro tumor/stroma
#       nine-SE CLR remodeling vectors (lollipop; zero = no alignment).
# Right: paired tumor–stroma Aitchison separation in Micro and Macro.
#
# This script ONLY plots frozen M6.7 results. No SE recovery, CLR
# calculation, vector re-estimation or inferential testing is performed.
# All printed P values are the prespecified frozen results in the M6.7 report.
# ============================================================================

rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(grid)
})

# ---------------------------------------------------------------------------
# 0. Paths. Identify the SINGLE exact M6.7 frozen filename under GSE294385.
#    This avoids guessing the M6.7 subdirectory name.
# ---------------------------------------------------------------------------
BASE <- "./SE_metastasis"
RESULT_ROOT <- file.path(BASE, "results", "02_MicroMacro", "GSE294385")
OUT_DIR <- file.path(BASE, "Figures", "Figure 4", "Figure 4F")
SOURCE_FILENAME <- "M6_7_patient_tumor_stroma_geometry.tsv"

if (!dir.exists(RESULT_ROOT)) stop("Missing result root:\n", RESULT_ROOT)

all_files <- list.files(RESULT_ROOT, recursive = TRUE, full.names = TRUE,
                        include.dirs = FALSE)
matched <- all_files[basename(all_files) == SOURCE_FILENAME]
if (length(matched) != 1L) {
  stop("Expected exactly one frozen M6.7 geometry table named ",
       SOURCE_FILENAME, " under\n", RESULT_ROOT,
       "\nFound: ", length(matched),
       if (length(matched)) paste0("\n", paste(matched, collapse = "\n")) else "")
}
INPUT_FILE <- matched[[1L]]
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Load and audit schema. The remodeling cosine has a fixed frozen name.
#    Aitchison separation names can vary between analysis versions;
#    use restricted, validated name matching rather than any data guesswork.
# ---------------------------------------------------------------------------
dt <- fread(INPUT_FILE, showProgress = FALSE)
required <- c("PatientID", "TumorStromaRemodelingCosine")
missing <- setdiff(required, names(dt))
if (length(missing)) {
  stop("Frozen M6.7 geometry is missing: ", paste(missing, collapse = ", "),
       "\nActual columns: ", paste(names(dt), collapse = ", "))
}

dt[, PatientID := as.character(PatientID)]
EXPECTED_IDS <- c("1", "2", "3", "4", "6", "7", "8", "9", "10", "11")
if (nrow(dt) != 10L || anyDuplicated(dt$PatientID) ||
    !setequal(dt$PatientID, EXPECTED_IDS)) {
  stop("Unexpected M6.7 patient cohort. Expected exactly patients: ",
       paste(EXPECTED_IDS, collapse = ", "),
       "\nObserved: ", paste(dt$PatientID, collapse = ", "))
}

# Strict column identification: first exact normalized aliases, then a
# single distance/Aitchison field containing Micro or Macro. Excludes deltas.
identify_distance_column <- function(DT, state) {
  nms <- names(DT)
  norm <- gsub("[^a-z0-9]", "", tolower(nms))
  s <- tolower(state)
  aliases <- c(
    paste0(s, "tumorstromadistance"),
    paste0("tumorstromadistance", s),
    paste0(s, "tumorstromaaitchisondistance"),
    paste0("tumorstromaaitchisondistance", s),
    paste0(s, "tumorstromagapdistance"),
    paste0("tumorstromagapdistance", s),
    paste0(s, "tumorstromagap"),
    paste0("tumorstromagap", s),
    paste0(s, "compartmentdistance"),
    paste0("compartmentdistance", s)
  )
  hit <- which(norm %in% aliases)
  if (length(hit) == 1L) return(nms[[hit]])
  if (length(hit) > 1L) {
    stop("Ambiguous exact ", state, " distance columns: ",
         paste(nms[hit], collapse = ", "))
  }

  candidates <- which(grepl(s, norm, fixed = TRUE) &
    grepl("distance|aitchison", norm) &
    !grepl("delta|change|difference|sensitivity|unweighted", norm))
  if (length(candidates) == 1L) return(nms[[candidates]])
  stop("Cannot uniquely identify the frozen ", state,
       " tumor–stroma Aitchison-distance field.\nCandidates: ",
       if (length(candidates)) paste(nms[candidates], collapse = ", ") else "none",
       "\nAll columns: ", paste(nms, collapse = ", "),
       "\nNo inferred distance values have been substituted.")
}

micro_col <- identify_distance_column(dt, "Micro")
macro_col <- identify_distance_column(dt, "Macro")
if (identical(micro_col, macro_col)) stop("Micro and Macro distance columns are identical.")

cols <- c("TumorStromaRemodelingCosine", micro_col, macro_col)
for (nm in cols) {
  if (!is.numeric(dt[[nm]]) || any(!is.finite(dt[[nm]]))) {
    stop("Non-numeric or non-finite M6.7 frozen column: ", nm)
  }
}

# ---------------------------------------------------------------------------
# 2. Frozen-analysis QA. Stop rather than drawing a misleading plot.
#    Rounded report values allow a small tolerance for file precision.
# ---------------------------------------------------------------------------
cos_values <- dt$TumorStromaRemodelingCosine
micro_values <- dt[[micro_col]]
macro_values <- dt[[macro_col]]

check_close <- function(observed, expected, label, tol = 0.015) {
  if (abs(observed - expected) > tol) {
    stop("M6.7 QA mismatch for ", label, ": expected approximately ",
         expected, "; observed ", signif(observed, 7),
         ". Please verify input and column selection.")
  }
}
check_close(median(cos_values), 0.577449, "median cosine")
check_close(median(micro_values), 0.717958, "Micro separation")
check_close(median(macro_values), 0.853376, "Macro separation")
check_close(median(macro_values - micro_values), 0.153345, "median paired separation change")

if (sum(cos_values > 0) != 9L || sum(cos_values < 0) != 1L) {
  stop("M6.7 QA failed: expected 9 positive and 1 negative remodeling cosine.")
}
if (sum(macro_values > micro_values) != 6L ||
    sum(macro_values < micro_values) != 4L) {
  stop("M6.7 QA failed: expected 6 increased / 4 decreased separations.")
}

cat("\n[QA] Frozen M6.7 input: ", INPUT_FILE, "\n", sep = "")
cat("[QA] Micro distance field: ", micro_col, "\n", sep = "")
cat("[QA] Macro distance field: ", macro_col, "\n", sep = "")
cat("[QA] 10 patients, 9/10 positive cosines; patient medians match report.\n")

# Patient identity order is fixed and shared with the other Figure 4 panels.
dt[, PatientNum := as.integer(PatientID)]
setorder(dt, PatientNum)
dt[, PatientNum := NULL]
dt[, Patient := factor(paste0("P", PatientID),
                       levels = rev(paste0("P", EXPECTED_IDS)))]

# ---------------------------------------------------------------------------
# 3. Layout and publication typography
# ---------------------------------------------------------------------------
FONT <- "Arial"
FONT_PT <- 7
FONT_MM <- FONT_PT / 2.845276
COL_MICRO <- "#5B8DB8"
COL_MACRO <- "#C65C5C"
COL_POS <- "#526D7E"
COL_NEG <- "#C0C4C8"
COL_GUIDE <- "#A8ADB1"

base_theme <- theme_classic(base_family = FONT, base_size = FONT_PT) +
  theme(
    plot.title = element_blank(),
    axis.text = element_text(size = FONT_PT, colour = "black"),
    axis.title = element_text(size = FONT_PT, colour = "black"),
    axis.line = element_line(linewidth = 0.30),
    axis.ticks = element_line(linewidth = 0.28),
    axis.ticks.length = unit(1.2, "mm"),
    panel.grid = element_blank(),
    plot.margin = margin(2, 3, 2, 3, unit = "mm")
  )

# ---------------------------------------------------------------------------
# 4. Left: 9D tumor–stroma remodeling direction concordance
# ---------------------------------------------------------------------------
p_cos <- ggplot(dt, aes(y = Patient)) +
  geom_vline(xintercept = 0, colour = COL_GUIDE, linetype = "dashed",
             linewidth = 0.35) +
  geom_segment(aes(x = 0, xend = TumorStromaRemodelingCosine,
                   yend = Patient),
               linewidth = 0.52, colour = "grey66") +
  geom_point(aes(x = TumorStromaRemodelingCosine,
                 fill = TumorStromaRemodelingCosine > 0),
             shape = 21, size = 2.65, stroke = 0.35,
             colour = "#35404A") +
  scale_fill_manual(values = c(`TRUE` = COL_POS, `FALSE` = COL_NEG),
                    guide = "none") +
  scale_x_continuous(breaks = c(-0.2, 0, 0.5, 1),
                     limits = c(-0.25, 1.05),
                     expand = expansion(mult = 0)) +
  labs(x = "Tumor–stroma ΔCLR cosine", y = NULL) +
  annotate("text", x = 0.98, y = 10.65,
           label = "9/10 positive\nP = 0.00586", hjust = 1,
           size = FONT_MM, family = FONT, lineheight = 0.95) +
  coord_cartesian(ylim = c(0.65, 11.3), clip = "off") +
  base_theme +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())

# ---------------------------------------------------------------------------
# 5. Right: compartment distinction in Micro and Macro
# ---------------------------------------------------------------------------
sep_dt <- rbindlist(list(
  dt[, .(PatientID, State = "Micro", Distance = get(micro_col))],
  dt[, .(PatientID, State = "Macro", Distance = get(macro_col))]
))
sep_dt[, State := factor(State, levels = c("Micro", "Macro"))]
med_dt <- sep_dt[, .(Median = median(Distance)), by = State]

p_sep <- ggplot(sep_dt, aes(x = State, y = Distance, group = PatientID)) +
  geom_line(linewidth = 0.42, colour = "grey68", alpha = 0.85) +
  geom_point(aes(fill = State), shape = 21, size = 2.55,
             stroke = 0.32, colour = "#424242") +
  geom_segment(data = med_dt,
               aes(x = as.numeric(State) - 0.17,
                   xend = as.numeric(State) + 0.17,
                   y = Median, yend = Median),
               inherit.aes = FALSE, colour = "black", linewidth = 0.85) +
  scale_fill_manual(values = c(Micro = COL_MICRO, Macro = COL_MACRO),
                    guide = "none") +
  scale_x_discrete(drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.24))) +
  labs(x = NULL, y = "Tumor–stroma Aitchison distance") +
  annotate("text", x = 1.5,
           y = max(sep_dt$Distance) + 0.12 * diff(range(c(0, sep_dt$Distance))),
           label = "P = 0.322", size = FONT_MM, family = FONT) +
  base_theme

# ---------------------------------------------------------------------------
# 6. Export combined and independently for final 180 mm figure assembly.
# ---------------------------------------------------------------------------
p_4f <- p_cos + p_sep + plot_layout(widths = c(1.08, 0.92))

save_panel <- function(plot, stem, width_mm, height_mm) {
  ggsave(file.path(OUT_DIR, paste0(stem, ".pdf")), plot,
         width = width_mm, height = height_mm, units = "mm",
         device = cairo_pdf, bg = "white")
  ggsave(file.path(OUT_DIR, paste0(stem, ".png")), plot,
         width = width_mm, height = height_mm, units = "mm",
         dpi = 600, bg = "white")
}

save_panel(p_4f, "Fig4F_tumor_stroma_coordination_v1", 112, 55)
save_panel(p_cos, "Fig4F_remodeling_cosine_v1", 61, 55)
save_panel(p_sep, "Fig4F_compartment_separation_v1", 51, 55)

fwrite(dt[, .(
  PatientID,
  TumorStromaRemodelingCosine,
  MicroTumorStromaDistance = get(micro_col),
  MacroTumorStromaDistance = get(macro_col)
)], file.path(OUT_DIR, "Fig4F_patient_plotdata_v1.tsv"),
sep = "\t", quote = FALSE)

cat("\nFigure 4F plotting completed.\n")
cat("Source:", INPUT_FILE, "\n")
cat("Output:", OUT_DIR, "\n")
