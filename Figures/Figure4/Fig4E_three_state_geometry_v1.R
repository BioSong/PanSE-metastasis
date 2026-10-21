#!/usr/bin/env Rscript
# ============================================================================
# Fig4E_three_state_geometry_v1.R
# Figure 4E | GSE294385, M6.6 frozen three-state CLR geometry
#
# Two quantitative views of the SAME frozen 9-dimensional geometry:
#   Left  Micro projection on the Primary–Macro line versus its
#         perpendicular Aitchison displacement from that line.
#   Right Angle between Primary->Micro and Micro->Macro CLR vectors.
#
# Plotting only: NO re-estimation of PCA, CLR vectors, or statistical tests.
# Small-panel style: no title, Arial, 7 pt, white background.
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
# 0. Input / output
# ---------------------------------------------------------------------------
BASE <- "./SE_metastasis"
GEOMETRY_FILE <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_6_three_state_ecological_structure", "tables",
  "M6_6_three_state_geometry.tsv"
)
OUT_DIR <- file.path(BASE, "Figures", "Figure 4", "Figure 4E")

if (!file.exists(GEOMETRY_FILE)) {
  stop("Missing frozen M6.6 input:\n", GEOMETRY_FILE,
       "\nPlease check the M6.6 result directory; do not substitute M6.5 tables.")
}
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 1. Read actual frozen 9D geometry
# ---------------------------------------------------------------------------
dt <- fread(GEOMETRY_FILE, showProgress = FALSE)
required <- c(
  "PatientID", "TransitionVectorCosine", "TransitionAngleDegrees",
  "MicroProjectionOnPrimaryMacroLine", "MicroDistanceToPrimaryMacroLine"
)
missing <- setdiff(required, names(dt))
if (length(missing)) {
  stop("M6.6 geometry table missing columns: ", paste(missing, collapse = ", "),
       "\nObserved columns: ", paste(names(dt), collapse = ", "))
}

frozen_ids <- c("1", "6", "9", "10", "11")
dt[, PatientID := as.character(PatientID)]
if (anyDuplicated(dt$PatientID)) stop("Duplicate patient rows in frozen geometry table.")
if (!setequal(dt$PatientID, frozen_ids) || nrow(dt) != 5L) {
  stop("Unexpected matched cohort. Expected 5 patients: ",
       paste(frozen_ids, collapse = ", "),
       "; observed: ", paste(dt$PatientID, collapse = ", "))
}
num_cols <- setdiff(required, "PatientID")
for (nm in num_cols) {
  if (!is.numeric(dt[[nm]]) || any(!is.finite(dt[[nm]]))) {
    stop("Invalid numeric geometry column: ", nm)
  }
}

# QA: angular and cosine values should describe the same frozen vectors.
err <- abs(acos(pmax(-1, pmin(1, dt$TransitionVectorCosine))) * 180 / pi -
             dt$TransitionAngleDegrees)
if (any(err > 0.05)) stop("Frozen angle and cosine columns disagree (>0.05 degrees).")

if (any(dt$MicroProjectionOnPrimaryMacroLine < 0 |
        dt$MicroProjectionOnPrimaryMacroLine > 1)) {
  warning("At least one Micro projection lies outside the Primary–Macro segment.")
}

# Order patients by identifier, not by statistical magnitude.
dt[, PatientNumeric := as.integer(PatientID)]
setorder(dt, PatientNumeric)
dt[, PatientNumeric := NULL]
dt[, PatientLabel := paste0("P", PatientID)]
dt[, PatientLabel := factor(PatientLabel,
                            levels = rev(paste0("P", frozen_ids)))]

cat("\n[QA] M6.6 geometry input:\n", GEOMETRY_FILE, "\n", sep = "")
print(dt[, .(
  PatientID, TransitionVectorCosine, TransitionAngleDegrees,
  MicroProjectionOnPrimaryMacroLine, MicroDistanceToPrimaryMacroLine
)])

# ---------------------------------------------------------------------------
# 2. Consistent design
# ---------------------------------------------------------------------------
FONT <- "Arial"
TXT_PT <- 7
TXT_MM <- TXT_PT / 2.845276
COL_MICRO <- "#5B8DB8"
COL_LINE <- "#59626A"
COL_GUIDE <- "#B7BCC2"

common_theme <- theme_classic(base_family = FONT, base_size = TXT_PT) +
  theme(
    plot.title = element_blank(),
    axis.title = element_text(size = TXT_PT, colour = "black"),
    axis.text = element_text(size = TXT_PT, colour = "black"),
    axis.line = element_line(linewidth = 0.30, colour = "black"),
    axis.ticks = element_line(linewidth = 0.28, colour = "black"),
    axis.ticks.length = unit(1.2, "mm"),
    panel.grid = element_blank(),
    plot.margin = margin(2.5, 2.5, 2.5, 2.5, unit = "mm")
  )

# ---------------------------------------------------------------------------
# 3. Left: genuine patient-level projection and off-axis displacement
#
# x=0 corresponds to Primary; x=1 to Macro *along the direct line only*.
# y=0 means the Micro point lies exactly on that line.
# This is not a pseudo-PCA or a physical tissue coordinate.
# ---------------------------------------------------------------------------

# Label positions avoid collision between P10 and P11 in the compact panel.
label_offset <- data.table(
  PatientID = c("1", "6", "9", "10", "11"),
  dx = c( 0.050,  0.045,  0.055, -0.055,  0.055),
  dy = c(-0.065,  0.055, -0.030, -0.075,  0.070),
  hjust = c(0, 0, 0, 1, 0)
)
left_dt <- merge(dt, label_offset, by = "PatientID", sort = FALSE)
left_dt[, label_x := MicroProjectionOnPrimaryMacroLine + dx]
left_dt[, label_y := MicroDistanceToPrimaryMacroLine + dy]

p_left <- ggplot(left_dt,
                 aes(x = MicroProjectionOnPrimaryMacroLine,
                     y = MicroDistanceToPrimaryMacroLine)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = COL_GUIDE, linewidth = 0.32) +
  geom_vline(xintercept = c(0, 1), linetype = "dotted",
             colour = COL_GUIDE, linewidth = 0.32) +
  geom_segment(aes(xend = MicroProjectionOnPrimaryMacroLine,
                   y = 0, yend = MicroDistanceToPrimaryMacroLine),
               colour = "grey83", linewidth = 0.38) +
  geom_point(shape = 21, size = 2.7, stroke = 0.35,
             fill = COL_MICRO, colour = "#354655") +
  geom_text(aes(x = label_x, y = label_y, label = PatientLabel,
                hjust = hjust), size = TXT_MM, family = FONT,
            inherit.aes = FALSE, colour = "black", show.legend = FALSE) +
  scale_x_continuous(breaks = c(0, 0.5, 1),
                     limits = c(-0.10, 1.12),
                     expand = expansion(mult = 0)) +
  scale_y_continuous(breaks = c(0, 0.5, 1),
                     limits = c(-0.02, 1.13),
                     expand = expansion(mult = 0)) +
  labs(x = "Projection on Primary–Macro", y = "Off-axis Aitchison distance") +
  coord_cartesian(clip = "off") +
  common_theme

# ---------------------------------------------------------------------------
# 4. Right: actual 9D transition-vector angles, five matched patients
# ---------------------------------------------------------------------------
right_dt <- copy(dt)
right_dt[, AngleLabel := sprintf("%.1f°", TransitionAngleDegrees)]
right_dt[, AngleLabelX := TransitionAngleDegrees + 3.2]

p_right <- ggplot(right_dt,
                  aes(y = PatientLabel)) +
  geom_vline(xintercept = 90, colour = "grey60",
             linetype = "dashed", linewidth = 0.35) +
  geom_segment(aes(x = 90, xend = TransitionAngleDegrees,
                   yend = PatientLabel),
               linewidth = 0.60, colour = COL_LINE) +
  geom_point(aes(x = TransitionAngleDegrees),
             shape = 21, size = 2.8, stroke = 0.35,
             fill = COL_MICRO, colour = "#354655") +
  geom_text(aes(x = AngleLabelX, label = AngleLabel),
            size = TXT_MM, hjust = 0, family = FONT,
            colour = "black") +
  scale_x_continuous(breaks = c(90, 120, 150),
                     limits = c(88, 164),
                     expand = expansion(mult = 0)) +
  scale_y_discrete(drop = FALSE) +
  labs(x = "Transition angle (°)", y = NULL) +
  coord_cartesian(clip = "off") +
  common_theme +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank()
  )

# ---------------------------------------------------------------------------
# 5. Save each sub-plot and combined Figure 4E
# ---------------------------------------------------------------------------
p_4e <- p_left + p_right + plot_layout(widths = c(1.06, 0.94))

save_figure <- function(plot, stem, width_mm, height_mm) {
  ggsave(file.path(OUT_DIR, paste0(stem, ".pdf")), plot,
         width = width_mm, height = height_mm, units = "mm", device = cairo_pdf,
         bg = "white")
  ggsave(file.path(OUT_DIR, paste0(stem, ".png")), plot,
         width = width_mm, height = height_mm, units = "mm", dpi = 600,
         bg = "white")
}

save_figure(p_4e, "Fig4E_three_state_geometry_v1", 112, 53)
save_figure(p_left, "Fig4E_projection_displacement_v1", 59, 53)
save_figure(p_right, "Fig4E_transition_angles_v1", 53, 53)

fwrite(dt[, .(
  PatientID, TransitionVectorCosine, TransitionAngleDegrees,
  MicroProjectionOnPrimaryMacroLine, MicroDistanceToPrimaryMacroLine
)], file.path(OUT_DIR, "Fig4E_three_state_geometry_plotdata_v1.tsv"),
sep = "\t", quote = FALSE)

cat("\nFigure 4E completed.\n")
cat("Patient count:", nrow(dt), "\n")
cat("Angles > 90 degrees:", sum(dt$TransitionAngleDegrees > 90), "/", nrow(dt), "\n")
cat("Output:", OUT_DIR, "\n")
