###############################################################################
# Fig5A_PDAC_multisite_cohort_design_v13.R
# v13 Nature-inspired site-dominant circular cohort visualization.
#   Four site sectors are proportional to frozen section counts.
#   Repeated patient identity is encoded using 13 fixed muted colors.
#   Metastatic breadth uses a separate neutral-grey ring.
#   Outer bar ring is omitted, retaining a clean three-layer design.
#   A two-row patient color key replaces numerals in the wheel.
#   The site ring width is modestly increased by 25% relative to v12, as requested.
#   No statistical reanalysis; same formal 48 sections / 13 patients.
#
# Figure 5A. PDAC multi-site cohort overview
#
# Frozen formal PDAC cohort: 48 sections, 13 patients.
# Output directory is unchanged from previous Figure 5A scripts.
# Versioned outputs are written ONLY to Figures/Figure 5/Figure 5A.
# Previous scripts and plots are never overwritten.
#
###############################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

###############################################################################
# 0. Configuration
###############################################################################
PROJECT_ROOT <- "/Users/kai/BaiduSyncdisk/SE_metastasis"
MANIFEST_OVERRIDE <- NULL
DESIGN_OVERRIDE   <- NULL

OUTDIR <- file.path(PROJECT_ROOT, "Figures", "Figure 5", "Figure 5A")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

BASE_FAMILY <- "Arial"
BASE_SIZE   <- 7

# Figure 5A dimensions (a compact but legible inset at manuscript scale)
FIG_W_MM <- 76
FIG_H_MM <- 82
DPI <- 600

SITE_ORDER <- c("Primary", "LiM", "LuM", "PerM")
SITE_COLS <- c(Primary = "#7A7A7A", LiM = "#4E79A7",
               LuM = "#5BA89A", PerM = "#D06E71")

# Ring radii, innermost to outermost.
# Values are geometric layout units; no data transformation.
# v13 widens the innermost site ring by 25% vs v12 by reducing the inner radius only.
R_SITE0 <- 0.8025
R_SITE1 <- 1.14
R_PAT0 <- 1.19
R_PAT1 <- 1.51
R_BREADTH0 <- 1.57
R_BREADTH1 <- 1.69

# Small angular gaps: sector separation is stronger than patient separation.
SITE_GAP <- 0.0070
PATIENT_GAP <- 0.0012

TEXT_COL <- "#202020"
# Distinct but restrained patient colors. Stable across all four site sectors.
PATIENT_COLS <- setNames(c(
  "#B69BBF", "#C6A171", "#77A8A3", "#9BAB80", "#C78D9F",
  "#88A4C4", "#D1A889", "#9D98BD", "#84A390", "#BF97B0",
  "#82AABC", "#BDB37A", "#B49F96"
), paste0("Pt-", seq_len(13)))

# Breadth must read as a separate neutral annotation, not another site palette.
BREADTH_COLS <- c(`1` = "#E4E7EB", `2` = "#ABB3BD", `3` = "#687481")
LINE_COL <- "#FFFFFF"
BG_FILL <- "white"

###############################################################################
# 1. Utilities
###############################################################################
find_first_existing <- function(paths) {
  paths <- unique(paths[!is.na(paths) & nzchar(paths)])
  hit <- paths[file.exists(paths)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

find_col <- function(dt, candidates) {
  nm <- names(dt)
  idx <- which(tolower(nm) %in% tolower(candidates))
  if (length(idx) == 0) return(NA_character_)
  nm[idx[1]]
}

parse_bool <- function(x) {
  if (is.logical(x)) return(x)
  x0 <- tolower(trimws(as.character(x)))
  out <- rep(NA, length(x0))
  out[x0 %in% c("true", "t", "1", "yes", "y", "included", "keep", "kept", "pass")] <- TRUE
  out[x0 %in% c("false", "f", "0", "no", "n", "excluded", "drop", "dropped", "fail")] <- FALSE
  out
}

normalize_site <- function(x) {
  x0 <- tolower(trimws(as.character(x)))
  out <- rep(NA_character_, length(x0))
  out[x0 %in% c("primary", "pt")] <- "Primary"
  out[x0 %in% c("lim", "liver", "liver metastasis", "liver_met")] <- "LiM"
  out[x0 %in% c("lum", "lung", "lung metastasis", "lung_met")] <- "LuM"
  out[x0 %in% c("perm", "peritoneal", "peritoneum", "peritoneal metastasis", "peritoneal_met", "pm")] <- "PerM"
  out
}

extract_patient_num <- function(x) {
  y <- sub(".*?(\\d+).*", "\\1", as.character(x))
  suppressWarnings(as.integer(y))
}

polar_text_df <- function(ymin, ymax) {
  mid <- (ymin + ymax) / 2
  angle <- 90 - 360 * mid
  angle2 <- ifelse(angle < -90, angle + 180, angle)
  hjust <- ifelse(angle < -90, 1, 0)
  data.table(mid = mid, angle = angle2, hjust = hjust)
}

save_plot_safe <- function(plot, pdf_file, png_file, width_mm, height_mm, dpi = 600) {
  ok_cairo <- capabilities("cairo")
  if (isTRUE(ok_cairo)) {
    ggsave(pdf_file, plot, width = width_mm / 25.4, height = height_mm / 25.4,
           units = "in", device = cairo_pdf, bg = BG_FILL)
  } else {
    ggsave(pdf_file, plot, width = width_mm / 25.4, height = height_mm / 25.4,
           units = "in", bg = BG_FILL)
  }
  ggsave(png_file, plot, width = width_mm / 25.4, height = height_mm / 25.4,
         units = "in", dpi = dpi, bg = BG_FILL)
}

###############################################################################
# 2. Read manifest and optional design annotation
###############################################################################
manifest_path <- find_first_existing(c(
  MANIFEST_OVERRIDE,
  file.path(PROJECT_ROOT, "data", "standardized", "03_MultiOrgan", "PDAC_Nature2025", "M7_0_sample_manifest.tsv")
))
if (is.na(manifest_path)) {
  stop("M7_0_sample_manifest.tsv not found.")
}
message("[INFO] manifest: ", manifest_path)
manifest <- fread(manifest_path)

ann_path <- find_first_existing(c(
  DESIGN_OVERRIDE,
  file.path(PROJECT_ROOT, "data", "standardized", "03_MultiOrgan", "PDAC_Nature2025", "M7_0b_sample_design_annotation.tsv")
))
ann <- NULL
if (!is.na(ann_path)) {
  message("[INFO] design annotation: ", ann_path)
  ann <- fread(ann_path)
}

###############################################################################
# 3. Harmonize columns and identify formal analysis cohort
###############################################################################
patient_col  <- find_col(manifest, c("PatientID", "patient_id", "Patient"))
site_col     <- find_col(manifest, c("Site", "site", "CandidateSites", "MetastaticOrgan", "metastaticorgan"))
sample_col   <- find_col(manifest, c("SampleLabel", "samplelabel", "SampleID", "SampleKey", "samplekey"))
analysis_col <- find_col(manifest, c("AnalysisCohort", "analysiscohort"))
human_col    <- find_col(manifest, c("IsHumanStudySample", "ishumanstudysample"))
pdx_col      <- find_col(manifest, c("IsPDX", "ispdx"))

if (is.na(patient_col) || is.na(site_col) || is.na(sample_col)) {
  stop("Manifest must contain SampleLabel, PatientID, and Site-like columns.")
}

DT <- copy(manifest)
DT[, PatientID := as.character(get(patient_col))]
DT[, SampleLabel := as.character(get(sample_col))]
DT[, Site := normalize_site(get(site_col))]
DT[, IsHumanStudySample := if (!is.na(human_col)) parse_bool(get(human_col)) else TRUE]
DT[, IsPDX := if (!is.na(pdx_col)) parse_bool(get(pdx_col)) else FALSE]
DT <- DT[IsHumanStudySample == TRUE & (is.na(IsPDX) | IsPDX == FALSE)]
DT <- DT[!is.na(PatientID) & !is.na(Site)]
DT <- DT[Site %in% SITE_ORDER]
DT[, KeepFormal := TRUE]

# Prefer explicit design annotation, if available
if (!is.null(ann)) {
  ann_sample_col <- find_col(ann, c("SampleLabel", "samplelabel", "SampleID", "SampleKey", "samplekey"))
  if (!is.na(ann_sample_col)) {
    ANN <- copy(ann)
    ANN[, SampleLabel := as.character(get(ann_sample_col))]
    include_col <- find_col(ANN, c(
      "IncludeFormal", "includeformal", "IncludeFinal", "includefinal",
      "Include", "include", "Keep", "keep", "UseInMainAnalysis",
      "useinmainanalysis", "FinalAnalysis", "finalanalysis", "Pass", "pass"
    ))
    if (!is.na(include_col)) {
      ANN[, KeepFormalAnn := parse_bool(get(include_col))]
      DT <- merge(DT, ANN[, .(SampleLabel, KeepFormalAnn)], by = "SampleLabel", all.x = TRUE)
      DT[!is.na(KeepFormalAnn), KeepFormal := KeepFormalAnn]
      DT[, KeepFormalAnn := NULL]
    }
  }
}

# Fallback to AnalysisCohort == Core49_candidate if needed
if ((all(DT$KeepFormal == TRUE, na.rm = TRUE) || sum(DT$KeepFormal, na.rm = TRUE) > 48) && !is.na(analysis_col)) {
  DT[, AnalysisCohort_use := as.character(get(analysis_col))]
  if (any(DT$AnalysisCohort_use == "Core49_candidate", na.rm = TRUE)) {
    DT[, KeepFormal := AnalysisCohort_use == "Core49_candidate"]
  }
}

DT_use <- DT[KeepFormal == TRUE]
if (nrow(DT_use) == 49 && any(DT_use$SampleLabel == "Pt-1B")) {
  DT_use <- DT_use[SampleLabel != "Pt-1B"]
}

# QA
site_summary <- DT_use[, .N, by = Site][match(SITE_ORDER, Site)]
message("[QA] formal cohort sections: ", nrow(DT_use))
message("[QA] formal cohort patients: ", uniqueN(DT_use$PatientID))
print(site_summary)

expected_sites <- c(Primary = 13L, LiM = 15L, LuM = 6L, PerM = 14L)
if (nrow(DT_use) != 48L || uniqueN(DT_use$PatientID) != 13L ||
    anyNA(site_summary$N) ||
    !identical(as.integer(site_summary$N), as.integer(expected_sites))) {
  stop("Frozen M7 formal cohort mismatch: expected 48 sections, 13 patients and ",
       "Primary/LiM/LuM/PerM = 13/15/6/14. Inspect source manifest.")
}
if (anyDuplicated(DT_use$SampleLabel)) {
  stop("Duplicated SampleLabel in formal cohort; cannot draw one block per section.")
}


###############################################################################
# 4. Derive patient-site section counts and metastatic breadth
###############################################################################

site_totals <- DT_use[, .(NSections = .N,
                          NPatients = uniqueN(PatientID)), by = Site]
site_totals[, SiteOrder := match(Site, SITE_ORDER)]
setorder(site_totals, SiteOrder)
if (!identical(as.integer(site_totals$NSections), c(13L, 15L, 6L, 14L)) ||
    !identical(as.integer(site_totals$NPatients), c(13L, 11L, 6L, 12L))) {
  stop("Site-level section/patient counts do not match frozen M7 cohort")
}

patient_site <- DT_use[, .(NSections = .N), by = .(Site, PatientID)]
patient_site[, SiteOrder := match(Site, SITE_ORDER)]
patient_site[, PatientNumber := extract_patient_num(PatientID)]
if (anyNA(patient_site$PatientNumber) ||
    anyDuplicated(patient_site[, .(Site, PatientID)])) {
  stop("Patient/site identifiers are missing or non-unique")
}

# Breadth counts DISTINCT metastatic sites, not Primary and not section count.
met_sites <- patient_site[Site != "Primary",
                          .(NMetSites = uniqueN(Site)), by = PatientID]
patient_site <- merge(patient_site, met_sites, by = "PatientID", all.x = TRUE)
if (anyNA(patient_site$NMetSites) ||
    any(!patient_site$NMetSites %in% 1:3)) {
  stop("Unexpected number of metastatic sites per patient")
}

# Frozen cross-check. Every patient contributes one Primary section.
primary_check <- patient_site[Site == "Primary"]
if (nrow(primary_check) != 13L ||
    any(primary_check$NSections != 1L) ||
    sum(patient_site$NSections) != 48L ||
    nrow(patient_site) != 42L ||
    !identical(sort(unique(patient_site$PatientNumber)), 1:13)) {
  stop("Frozen PDAC patient-site design does not match M7.0 / M7.2")
}

# Site sector ANGLES are proportional to total SECTION count.
site_totals[, start := shift(cumsum(NSections), fill = 0L) / 48]
site_totals[, end := cumsum(NSections) / 48]
site_totals[, ymin := start + SITE_GAP / 2]
site_totals[, ymax := end - SITE_GAP / 2]
site_totals[, mid := (start + end) / 2]
site_totals[, Label := sprintf("%s\n%d", as.character(Site), NSections)]
site_totals[, Site := factor(Site, levels = SITE_ORDER)]

# Within each site, patient segment width encodes the number of sections.
patient_site[, Site := factor(Site, levels = SITE_ORDER)]
setorder(patient_site, SiteOrder, PatientNumber)
patient_site <- merge(patient_site,
                      site_totals[, .(Site, SiteStart = start, SiteEnd = end)],
                      by = "Site", sort = FALSE)
setorder(patient_site, SiteOrder, PatientNumber)
patient_site[, cumulative_sections := cumsum(NSections), by = Site]
patient_site[, start := SiteStart + (cumulative_sections - NSections) / 48]
patient_site[, end := SiteStart + cumulative_sections / 48]
patient_site[, ymin := start + PATIENT_GAP / 2]
patient_site[, ymax := end - PATIENT_GAP / 2]
patient_site[, mid := (ymin + ymax) / 2]
patient_site[, NMetSites := as.character(NMetSites)]
if (length(setdiff(unique(patient_site$PatientID), names(PATIENT_COLS))) > 0L) {
  stop("Unknown patient in formal cohort; patient color key is not complete")
}

# Create independent legend swatches in a small key under the wheel.
# All data used in arcs are exported for auditing.
fwrite(site_totals[, .(Site, NSections, NPatients, start, end)],
       file.path(OUTDIR, "Fig5A_site_summary_v13.tsv"), sep = "\t")
fwrite(patient_site[, .(Site, PatientID, NSections, NMetSites,
                         start, end)],
       file.path(OUTDIR, "Fig5A_patient_site_counts_v13.tsv"), sep = "\t")
fwrite(DT_use[, .(SampleLabel, PatientID, Site)],
       file.path(OUTDIR, "Fig5A_section_manifest_used_v13.tsv"), sep = "\t")

message("[QA] 48 sections; 13 patients; 42 patient-site blocks")
print(site_totals[, .(Site, NSections, NPatients)])
print(unique(patient_site[, .(PatientID, NMetSites)]))

###############################################################################
# 5. Draw rings, all sharing exactly the frozen patient-site angle geometry.
###############################################################################

plot_xmax <- R_BREADTH1 + 0.12

# Main site sectors and patient color ring use a shared manual fill scale.
# Mapping fill = PatientID preserves a patient's identity in every site.
p <- ggplot() +
  geom_rect(
    data = site_totals,
    aes(xmin = R_SITE0, xmax = R_SITE1,
        ymin = ymin, ymax = ymax, fill = Site),
    colour = LINE_COL, linewidth = 0.33
  ) +
  geom_rect(
    data = patient_site,
    aes(xmin = R_PAT0, xmax = R_PAT1,
        ymin = ymin, ymax = ymax, fill = PatientID),
    colour = LINE_COL, linewidth = 0.19
  )

# Low-saturation greys make metastatic breadth distinct from patient colors.
for (breadth in c("1", "2", "3")) {
  p <- p + geom_rect(
    data = patient_site[NMetSites == breadth],
    aes(xmin = R_BREADTH0, xmax = R_BREADTH1,
        ymin = ymin, ymax = ymax),
    fill = BREADTH_COLS[[breadth]], colour = LINE_COL, linewidth = 0.12
  )
}

# Three concentric rings only: site, patient identity, metastatic breadth.
p <- p +
  scale_fill_manual(values = c(SITE_COLS, PATIENT_COLS)) +
  coord_polar(theta = "y", start = 0, direction = 1, clip = "off") +
  xlim(0, plot_xmax) +
  geom_text(
    data = site_totals,
    aes(x = (R_SITE0 + R_SITE1)/2, y = mid, label = Label),
    family = BASE_FAMILY, size = 1.60, lineheight = 0.98,
    colour = "white", fontface = "bold"
  ) +
  annotate(
    "text", x = 0, y = 0.5,
    label = "48\nsections\n13 patients",
    family = BASE_FAMILY, size = 2.30,
    lineheight = 1.10, colour = TEXT_COL,
    hjust = 0.5, vjust = 0.5
  ) +
  guides(fill = "none") +
  theme_void(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
  theme(plot.margin = margin(0.4, 0.4, 0.3, 0.4, unit = "mm"))

###############################################################################
# 6. Compact key. Two rows identify the 13 patients by their fixed colors.
#    The third row explains metastatic-breadth greys.
###############################################################################

# An explicit grid legend avoids increasing the circumference of the wheel.
# Dimensions are in viewport fractions; labels are in pt at export size.
draw_key <- function() {
  grid::pushViewport(grid::viewport(x = 0, y = 0,
                                    width = 1, height = 1,
                                    just = c("left", "bottom")))
  for (i in seq_len(13)) {
    r <- (i - 1L) %/% 7L
    c <- (i - 1L) %% 7L
    xi <- 0.055 + c * 0.134
    yi <- 0.79 - r * 0.27
    grid::grid.rect(x = grid::unit(xi, "npc"),
                    y = grid::unit(yi, "npc"),
                    width = grid::unit(0.022, "npc"),
                    height = grid::unit(0.115, "npc"),
                    gp = grid::gpar(fill = PATIENT_COLS[[i]], col = NA))
    grid::grid.text(names(PATIENT_COLS)[i],
                    x = grid::unit(xi + 0.020, "npc"),
                    y = grid::unit(yi, "npc"),
                    just = c("left", "centre"),
                    gp = grid::gpar(col = TEXT_COL, fontsize = 5.7,
                                    fontfamily = BASE_FAMILY))
  }

  key_y <- 0.18
  grid::grid.text("Met. sites", x = grid::unit(0.052, "npc"),
                  y = grid::unit(key_y, "npc"),
                  just = c("left", "centre"),
                  gp = grid::gpar(col = TEXT_COL, fontsize = 6,
                                  fontfamily = BASE_FAMILY))
  for (k in 1:3) {
    bx <- 0.250 + (k - 1L) * 0.137
    grid::grid.rect(x = grid::unit(bx, "npc"),
                    y = grid::unit(key_y, "npc"),
                    width = grid::unit(0.025, "npc"),
                    height = grid::unit(0.13, "npc"),
                    gp = grid::gpar(fill = BREADTH_COLS[[k]],
                                    col = "#EDEDED", lwd = 0.3))
    grid::grid.text(as.character(k),
                    x = grid::unit(bx + 0.024, "npc"),
                    y = grid::unit(key_y, "npc"),
                    just = c("left", "centre"),
                    gp = grid::gpar(col = TEXT_COL, fontsize = 6,
                                    fontfamily = BASE_FAMILY))
  }

  grid::popViewport()
}

compose <- function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(
    nrow = 2, ncol = 1,
    heights = grid::unit(c(0.815, 0.185), "null")
  )))
  print(p, vp = grid::viewport(layout.pos.row = 1), newpage = FALSE)
  grid::pushViewport(grid::viewport(layout.pos.row = 2))
  draw_key()
  grid::popViewport(2)
}

###############################################################################
# 7. Export to the existing Figure 5A folder without overwriting previous versions.
###############################################################################

pdf_file <- file.path(OUTDIR, "Fig5A_PDAC_multisite_cohort_design_v13.pdf")
png_file <- file.path(OUTDIR, "Fig5A_PDAC_multisite_cohort_design_v13.png")

if (isTRUE(capabilities("cairo"))) {
  grDevices::cairo_pdf(pdf_file, width = FIG_W_MM / 25.4,
                       height = FIG_H_MM / 25.4)
} else {
  grDevices::pdf(pdf_file, width = FIG_W_MM / 25.4,
                 height = FIG_H_MM / 25.4, family = "sans")
}
compose()
grDevices::dev.off()

grDevices::png(png_file,
               width = FIG_W_MM / 25.4, height = FIG_H_MM / 25.4,
               units = "in", res = DPI,
               type = if (capabilities("cairo")) "cairo" else "Xlib",
               bg = "white")
compose()
grDevices::dev.off()

message("[OUTPUT] ", pdf_file)
message("[OUTPUT] ", png_file)
message("[DONE] Figure 5A v13 three-layer site-dominant wheel")
