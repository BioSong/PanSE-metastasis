#!/usr/bin/env Rscript
# ============================================================================
# Figure 4I | SE7-associated interface architecture across lesion states
# Fig4I_SE7_homologous_architecture_v1.R
#
# PLOTTING ONLY. Reads M6.8B frozen patient-level SE-conditioned MP context.
# Uses the pre-established CRC/CLiM MP-family correspondence for selected
# families, not an additional MP similarity/abundance screen.
#
# A horizontal position relative to the state-specific zero line represents
# patient-median SE-conditioned ContextDelta (not MP abundance).
# Filled circles = Tumor-side; open circles = Stroma-side.
# Connectors join two sides of the SAME family within the SAME state; they
# are not temporal trajectories or evidence of cell-cell communication.
#
# Liver-only MP families lack a credible primary CRC counterpart: display NA,
# never substitute zero. N=5 patients (Primary), N=10 (Micro and Macro).
#
# IMPORTANT: Same row order, value scale and layout as Fig4H (SE5).
# No per-MP hypothesis tests, reanalysis, or P values are calculated.
# Biological interpretation:
# - Primary/Micro/Macro T_B and Mac_CD68 comprise a recurrent backbone.
# - Hepatocyte, Mac_CLEC4G and EP_KRT7 in liver lesions may show host-
#   conditioned remodeling, not replacement of that backbone.
# - Neutrophil/Inflammatory MPs are included in Fig4G but intentionally not
#   added here to preserve EXACT row comparability with Fig4H.
# - Between-state absolute magnitudes should be interpreted cautiously because
#   Primary uses CRC MPs and liver lesions use CLiM MPs.
# ============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

# --- 0. User paths ----------------------------------------------------------
BASE <- "./SE_metastasis"
RESULTS_ROOT <- file.path(BASE, "results", "02_MicroMacro", "GSE294385")
OUT_DIR <- file.path(BASE, "Figures", "Figure 4", "Figure 4I")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Optional explicit path, if the frozen source was moved during disk recovery.
CONTEXT_FILE_OVERRIDE <- NA_character_

# --- 1. Resolve exact frozen file ------------------------------------------
if (!is.na(CONTEXT_FILE_OVERRIDE)) {
  context_file <- CONTEXT_FILE_OVERRIDE
} else {
  if (!dir.exists(RESULTS_ROOT)) stop("Results root not found: ", RESULTS_ROOT)
  hits <- list.files(
    RESULTS_ROOT, pattern = "^M6_8B_patient_context_profiles\\.tsv$",
    full.names = TRUE, recursive = TRUE, ignore.case = TRUE
  )
  hits <- hits[file.exists(hits)]
  if (length(hits) != 1L) {
    stop(
      "Expected exactly one M6_8B_patient_context_profiles.tsv under:\n",
      RESULTS_ROOT, "\nFound ", length(hits), " files.\n",
      if (length(hits)) paste(hits, collapse = "\n") else "",
      "\nSet CONTEXT_FILE_OVERRIDE to the exact frozen input path."
    )
  }
  context_file <- hits[[1L]]
}
if (!file.exists(context_file)) stop("Frozen table missing: ", context_file)
raw <- fread(context_file, showProgress = FALSE)
message("[Input] ", context_file)

# --- 2. Strict schema validation -------------------------------------------
required <- c("PatientID", "State", "SE", "Feature", "ContextDelta")
missing_cols <- setdiff(required, names(raw))
if (length(missing_cols)) {
  stop("Frozen table missing columns: ", paste(missing_cols, collapse = ", "),
       "\nObserved: ", paste(names(raw), collapse = ", "))
}

src <- data.table(
  PatientID = trimws(as.character(raw$PatientID)),
  State = trimws(as.character(raw$State)),
  SE = toupper(trimws(as.character(raw$SE))),
  Feature = trimws(as.character(raw$Feature)),
  ContextDelta = suppressWarnings(as.numeric(raw$ContextDelta))
)
src <- src[State %in% c("Primary", "Micro", "Macro") &
             SE %in% c("SE5", "SE7")]
if (nrow(src) == 0L) stop("No Primary/Micro/Macro x SE5/SE7 rows in input.")
if (anyNA(src$PatientID) || any(src$PatientID == "")) {
  stop("Missing patient identifier in frozen input.")
}
if (anyNA(src$ContextDelta) || any(!is.finite(src$ContextDelta))) {
  stop("Non-finite ContextDelta; cannot draw a data-grounded figure.")
}
feature_pattern <- "^(TumorSide|StromaSide)::(CRC|CLiM)_.+$"
if (any(!grepl(feature_pattern, src$Feature))) {
  stop("Unexpected Feature name(s):\n",
       paste(head(unique(src[!grepl(feature_pattern, Feature), Feature]), 15L),
             collapse = "\n"))
}
src[, Side := sub("::.*$", "", Feature)]
src[, Site := sub("^(TumorSide|StromaSide)::(CRC|CLiM)_.+$", "\\2", Feature)]
src[, Family := sub("^(TumorSide|StromaSide)::(CRC|CLiM)_", "", Feature)]

# The original analysis used distinct CRC and CLiM gene programs.
# Only the frozen homologous families are aligned across program definitions.
if (any(src[State == "Primary", Site != "CRC"]) ||
    any(src[State %in% c("Micro", "Macro"), Site != "CLiM"])) {
  stop("State/program-site mismatch: Primary must be CRC, liver states CLiM.")
}

# Patient-level rows must already be frozen; do not silently collapse duplicates.
keys <- c("PatientID", "State", "SE", "Side", "Family")
if (anyDuplicated(src, by = keys)) {
  stop("Duplicated patient/state/SE/side/family records. Resolve source duplication.")
}

# --- 3. Pre-specified biologically relevant families -----------------------
# The first five have frozen primary CRC <-> CLiM family correspondence.
# The final three are liver-only program families without a credible primary
# CRC equivalent; Primary cells are intentionally marked unavailable.
FAMILIES <- c(
  "myCAF", "iCAF", "SMC", "Mac_CD68", "T_B",
  "Hepatocyte", "Mac_CLEC4G", "EP_KRT7"
)
HOMOLOGOUS <- c("myCAF", "iCAF", "SMC", "Mac_CD68", "T_B")
LIVER_ONLY <- setdiff(FAMILIES, HOMOLOGOUS)
STATES <- c("Primary", "Micro", "Macro")
SIDES <- c("TumorSide", "StromaSide")

# Both SEs are summarized to set the SAME horizontal scale for 4H/4I.
use <- src[Family %in% FAMILIES]
if (nrow(use) == 0L) stop("None of the requested MP families was found.")
qa_patient <- unique(use[, .(SE, State, PatientID)])[
  , .(nPatients = uniqueN(PatientID)), by = .(SE, State)
]
for (se in c("SE5", "SE7")) {
  for (state in STATES) {
    expected_n <- if (state == "Primary") 5L else 10L
    observed <- qa_patient[SE == se & State == state, nPatients]
    if (length(observed) != 1L || observed != expected_n) {
      stop("Unexpected cohort size for ", se, " / ", state,
           ". Expected ", expected_n, " patients, got ",
           paste(observed, collapse = ", "))
    }
  }
}

expected <- CJ(SE = c("SE5", "SE7"), State = STATES,
               Family = FAMILIES, Side = SIDES)
expected <- expected[!(State == "Primary" & Family %in% LIVER_ONLY)]

# Each analyzable family must have a value for both sides at every state.
observed <- unique(use[, .(SE, State, Family, Side)])
missing_feature <- expected[!observed, on = .(SE, State, Family, Side)]
if (nrow(missing_feature) > 0L) {
  stop("The frozen table lacks expected MP family/side combinations:\n",
       paste(capture.output(print(missing_feature)), collapse = "\n"))
}

# --- 4. Descriptive patient-median context only ----------------------------
med <- use[
  , .(
    MedianContextDelta = median(ContextDelta),
    FractionPositive = mean(ContextDelta > 0),
    nPatients = uniqueN(PatientID)
  ), by = .(SE, State, Family, Side)
]

# Comparison scale fixed from BOTH SEs, same set of families and states.
# At least 0.3 so two Figure panels retain a common interpretable scale.
lim_raw <- max(abs(med$MedianContextDelta), na.rm = TRUE)
EFFECT_LIMIT <- max(0.30, ceiling(lim_raw * 10) / 10)
if (!is.finite(EFFECT_LIMIT)) stop("Invalid context-effect scale.")
message("[Shared H/I scale] +/-", EFFECT_LIMIT, " ContextDelta")

# --- 5. Position for compact side-by-side state profiles -------------------
STATE_X <- c(Primary = 0.50, Micro = 1.60, Macro = 2.70)
ROW_Y <- setNames(rev(seq_along(FAMILIES)), FAMILIES)
MAX_OFFSET <- 0.44

plot_dt <- copy(med[SE == "SE7" & Family %in% FAMILIES])
plot_dt[, X0 := unname(STATE_X[State])]
plot_dt[, X := X0 + MedianContextDelta / EFFECT_LIMIT * MAX_OFFSET]
plot_dt[, Y := unname(ROW_Y[Family])]
plot_dt[, Ypt := Y + fifelse(Side == "TumorSide", 0.125, -0.125)]

# Exact patient coverage for plotted points (Primary = 5, liver = 10).
plot_dt[, ExpectedN := fifelse(State == "Primary", 5L, 10L)]
if (any(plot_dt$nPatients != plot_dt$ExpectedN)) {
  stop("Some MP contexts are missing patient-level observations.")
}
if (anyNA(plot_dt$X) || anyNA(plot_dt$Y)) stop("Invalid figure coordinates.")

link_dt <- dcast(plot_dt,
                 State + Family + Y ~ Side,
                 value.var = c("X", "Ypt"))
if (anyNA(link_dt$X_TumorSide) || anyNA(link_dt$X_StromaSide)) {
  stop("Missing tumor/stroma point for a paired family/context.")
}

# Indicate unavailable PRIMARY host-specific families, without imputing zero.
na_dt <- data.table(
  X = unname(STATE_X[["Primary"]]),
  Y = unname(ROW_Y[LIVER_ONLY]),
  label = "-"
)

# --- 6. Draw, without any panel title -------------------------------------
FONT <- "Arial"
PT_MM <- 1 / 2.845276
SE7_COL <- "#8D68B7"  # purple, consistent with SE7 in Figures 3/4

base <- data.table(State = STATES, X0 = as.numeric(STATE_X))
ticks <- CJ(State = STATES, Val = c(-0.2, 0, 0.2))
ticks[, X := unname(STATE_X[State]) + Val / EFFECT_LIMIT * MAX_OFFSET]
ticks[, Label := fifelse(Val > 0, "+0.2", fifelse(Val < 0, "-0.2", "0"))]

p <- ggplot() +
  # Very faint guides help judge the sign without making another heatmap.
  geom_segment(data = base,
               aes(x = X0, xend = X0, y = 0.50, yend = 8.48),
               colour = "#858585", linewidth = 0.34) +
  geom_segment(data = ticks[Val != 0],
               aes(x = X, xend = X, y = 0.52, yend = 8.48),
               colour = "#E9E9E9", linewidth = 0.18) +
  annotate("segment", x = 0.06, xend = 3.14, y = 3.48, yend = 3.48,
           colour = "#D7D7D7", linewidth = 0.35) +
  geom_segment(data = link_dt,
               aes(x = X_TumorSide, xend = X_StromaSide,
                   y = Ypt_TumorSide, yend = Ypt_StromaSide),
               colour = "#929292", linewidth = 0.42, alpha = 0.72) +
  geom_point(data = plot_dt,
             aes(x = X, y = Ypt, fill = Side),
             shape = 21, colour = SE7_COL, size = 2.05,
             stroke = 0.53) +
  geom_text(data = na_dt,
            aes(x = X, y = Y, label = label),
            family = FONT, size = 7 * PT_MM, colour = "grey72") +
  geom_text(data = base,
            aes(x = X0, y = 8.88, label = State),
            family = FONT, size = 7 * PT_MM, fontface = "bold") +
  geom_text(data = ticks,
            aes(x = X, y = 0.20, label = Label),
            family = FONT, size = 6.4 * PT_MM, colour = "#454545") +
  scale_fill_manual(
    values = c(TumorSide = SE7_COL, StromaSide = "white"),
    breaks = c("TumorSide", "StromaSide"),
    labels = c("Tumor-side", "Stroma-side"),
    name = NULL
  ) +
  scale_x_continuous(limits = c(0.01, 3.19), expand = c(0, 0),
                     breaks = NULL) +
  scale_y_continuous(
    limits = c(-0.08, 9.06),
    breaks = seq_along(FAMILIES),
    labels = rev(FAMILIES),
    expand = c(0, 0)
  ) +
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = NULL) +
  guides(fill = guide_legend(nrow = 1,
                             override.aes = list(size = 2.8))) +
  theme_classic(base_family = FONT, base_size = 7) +
  theme(
    plot.title = element_blank(),
    axis.title = element_blank(),
    axis.text.y = element_text(size = 7, colour = "black",
                               margin = margin(r = 1.5)),
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    axis.line = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 7),
    legend.key.width = unit(4, "mm"),
    legend.key.height = unit(3.5, "mm"),
    legend.spacing.x = unit(1.0, "mm"),
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0),
    plot.margin = margin(t = 2.5, r = 2.0, b = 0.8, l = 1.5, unit = "mm")
  )

# --- 7. Export with frozen provenance --------------------------------------
pdf_out <- file.path(OUT_DIR, "Fig4I_SE7_homologous_architecture_v1.pdf")
png_out <- file.path(OUT_DIR, "Fig4I_SE7_homologous_architecture_v1.png")
ggsave(pdf_out, p, width = 87, height = 77, units = "mm", device = cairo_pdf,
       bg = "white")
ggsave(png_out, p, width = 87, height = 77, units = "mm", dpi = 600,
       bg = "white")

fwrite(plot_dt,
       file.path(OUT_DIR, "Fig4I_SE7_homologous_architecture_plotdata_v1.tsv"),
       sep = "\t")
fwrite(qa_patient,
       file.path(OUT_DIR, "Fig4I_patient_count_QA_v1.tsv"),
       sep = "\t")
writeLines(c(
  paste0("Input: ", context_file),
  paste0("Shared +/- ContextDelta scale: ", EFFECT_LIMIT),
  "SE7; Primary uses CRC MP signatures; Micro/Macro use CLiM signatures.",
  "myCAF/iCAF/SMC/Mac_CD68/T_B are frozen homologous families.",
  "Hepatocyte/Mac_CLEC4G/EP_KRT7 are liver-only; Primary NA, not zero.",
  "Solid circle, Tumor-side; open circle, Stroma-side.",
  "Data are patient-level median SE-conditioned interface ContextDelta.",
  "No new biological tests were performed."
), con = file.path(OUT_DIR, "Fig4I_source_QA_v1.txt"))

message("[OK] Figure 4I: ", pdf_out)
message("[OK] Figure 4I: ", png_out)
