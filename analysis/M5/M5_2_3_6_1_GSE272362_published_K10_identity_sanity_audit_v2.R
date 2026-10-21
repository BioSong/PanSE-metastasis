#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.3.6.1 — GSE272362 published K=10 identity sanity audit
# VERSION: 2026-09-01-v2-typefix
#
# Script:
#   M5_2_3_6_1_GSE272362_published_K10_identity_sanity_audit.R
#
# PURPOSE
#   Validate that cc_ischia_10 in PDAC_Updated.rds behaves consistently with the
#   published K=10 CompositionCluster identities before SE5/SE7 are introduced.
#
# THIS STEP USES ONLY:
#   - the frozen independent RCTD host->lesion axis from M5.2.3.4
#   - the author's cc_ischia_10 labels
#
# THIS STEP DOES NOT USE:
#   - SE1-SE9
#   - SE5 / SE7
#   - cc_ischia_12
#   - any new clustering
#
# EXPECTED PUBLISHED CONTEXT TO AUDIT:
#
#   CC6 = healthy-liver / liver-side ecotype
#   CC8 = liver-specific abnormal transition zone
#   CC7 = metastatic invasive-border ecotype
#
# Therefore, along the independently defined axis:
#
#     host/liver ---------------- interface ---------------- metastatic lesion
#        negative                    0                          positive
#
# the expected relative ordering is:
#
#                       CC6  <  CC8  <  CC7
#
# Note:
#   "CC7 invasive border" does NOT require CC7 to be the deepest tumour-core
#   compartment. The main sanity criterion is that it lies lesion-ward of CC8,
#   while CC6 is liver-ward.
#
# INPUTS
#   1) PDAC_Updated.rds
#   2) M5.2.3.4 principal host-lesion domain spots
#
# OUTPUT
#   Clean audit tables, maps and report.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(ggplot2)
})

cat("\n============================================================\n")
cat("Running M5.2.3.6.1 VERSION 2026-09-01-v2-typefix\n")
cat("============================================================\n\n")

set.seed(20260901)

# ==============================================================================
# 0. Paths and frozen settings
# ==============================================================================

BASE <- "./SE_metastasis"

OBJECT_FILE <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362",
  "PDAC_Updated.rds"
)

AXIS_SPOT_FILE <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_4_SE_host_lesion_spatial_organization",
  "tables",
  "GSE272362_HM_principal_axis_SE_spots.tsv.gz"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_6_1_published_K10_identity_sanity_audit"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

CLEAN_OUTPUT_DIR <- TRUE

if (CLEAN_OUTPUT_DIR && dir.exists(OUT_DIR)) {
  unlink(OUT_DIR, recursive = TRUE, force = TRUE)
}

for (d in c(TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (!file.exists(OBJECT_FILE)) {
  stop("Missing object: ", OBJECT_FILE)
}

if (!file.exists(AXIS_SPOT_FILE)) {
  stop("Missing principal-axis spot table: ", AXIS_SPOT_FILE)
}

AUTHOR_CC_FIELD <- "cc_ischia_10"
FOCUS_CC <- c("CC6", "CC8", "CC7")

# Minimum number of spots required before a section-level CC median position is
# considered stable enough for the formal ordering audit.
MIN_CC_SPOTS_PER_SECTION <- 20L

SCALED_BIN_WIDTH <- 0.10

# ==============================================================================
# 1. Helpers
# ==============================================================================

normalize_cc <- function(x) {

  x <- as.character(x)
  x <- trimws(x)
  x[x == ""] <- NA_character_

  is_num <- grepl("^[0-9]+$", x)
  x[is_num] <- paste0("CC", x[is_num])

  x <- sub(
    "^CompositionCluster[_\\. -]*",
    "",
    x,
    ignore.case = TRUE
  )

  x <- sub(
    "^Cluster[_\\. -]*",
    "",
    x,
    ignore.case = TRUE
  )

  is_num2 <- grepl("^[0-9]+$", x)
  x[is_num2] <- paste0("CC", x[is_num2])

  is_cc <- grepl("^CC[0-9]+$", x, ignore.case = TRUE)
  x[is_cc] <- toupper(x[is_cc])

  x
}

safe_median <- function(x) {
  # Explicit numeric coercion avoids data.table group-binding failures when
  # median(integer_vector) returns integer for some groups and double for others.
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(median(x, na.rm = TRUE))
}

q25 <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(
    quantile(
      x,
      0.25,
      na.rm = TRUE,
      names = FALSE
    )
  )
}

q75 <- function(x) {
  if (!length(x) || all(is.na(x))) return(NA_real_)
  as.numeric(
    quantile(
      x,
      0.75,
      na.rm = TRUE,
      names = FALSE
    )
  )
}

# ==============================================================================
# 2. Read frozen principal-domain spots
# ==============================================================================

message("Reading frozen M5.2.3.4 principal-axis spots:")
message("  ", AXIS_SPOT_FILE)

axis <- fread(
  AXIS_SPOT_FILE,
  showProgress = TRUE
)

required_axis <- c(
  "Barcode",
  "ImageName",
  "PatientID",
  "X",
  "Y",
  "SignedHostLesionDistance",
  "SectionScaledPosition"
)

missing_axis <- setdiff(
  required_axis,
  names(axis)
)

if (length(missing_axis)) {
  stop(
    "Axis table missing columns: ",
    paste(missing_axis, collapse = ", ")
  )
}

# ==============================================================================
# 3. Load cc_ischia_10 from original object
# ==============================================================================

message("Reading PDAC_Updated.rds ...")

t0 <- Sys.time()
obj <- readRDS(OBJECT_FILE)

message(
  "Loaded in ",
  sprintf(
    "%.2f",
    as.numeric(
      difftime(
        Sys.time(),
        t0,
        units = "mins"
      )
    )
  ),
  " min."
)

if (!AUTHOR_CC_FIELD %in% colnames(obj@meta.data)) {
  stop(
    "Expected published K=10 field not found: ",
    AUTHOR_CC_FIELD
  )
}

cc_meta <- data.table(
  Barcode = rownames(obj@meta.data),
  PublishedK10CC = normalize_cc(
    obj@meta.data[[AUTHOR_CC_FIELD]]
  )
)

# Verify exact K=10 label set.
observed_labels <- sort(
  unique(
    na.omit(
      cc_meta$PublishedK10CC
    )
  )
)

expected_labels <- paste0(
  "CC",
  1:10
)

if (!setequal(observed_labels, expected_labels)) {
  warning(
    "cc_ischia_10 does not contain exactly CC1-CC10.\n",
    "Observed: ",
    paste(observed_labels, collapse = ", ")
  )
}

# Release large object early.
rm(obj)
gc()

# ==============================================================================
# 4. Merge K=10 annotation onto the six frozen principal domains
# ==============================================================================

dat <- merge(
  axis,
  cc_meta,
  by = "Barcode",
  all.x = TRUE
)

merge_audit <- data.table(
  AuthorCCField = AUTHOR_CC_FIELD,
  nPrincipalAxisSpots = nrow(axis),
  nMatchedK10CC = sum(!is.na(dat$PublishedK10CC)),
  MatchFraction = mean(!is.na(dat$PublishedK10CC)),
  nUniqueK10CC = uniqueN(dat$PublishedK10CC, na.rm = TRUE)
)

fwrite(
  merge_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_merge_audit.tsv"
  ),
  sep = "\t"
)

if (merge_audit$MatchFraction < 0.95) {
  warning(
    "Only ",
    round(100 * merge_audit$MatchFraction, 2),
    "% of principal-axis spots matched cc_ischia_10."
  )
}

dat <- dat[
  !is.na(PublishedK10CC)
]

# Save exact analysis spots used for later reproducibility.
fwrite(
  dat[
    ,
    .(
      Barcode,
      ImageName,
      PatientID,
      X,
      Y,
      SignedHostLesionDistance,
      SectionScaledPosition,
      PublishedK10CC
    )
  ],
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_principal_axis_spots.tsv.gz"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. All K=10 CC geography along independent axis
# ==============================================================================

all_cc_section <- dat[
  ,
  .(
    nSpots = .N,
    MedianScaledPosition = safe_median(
      SectionScaledPosition
    ),
    MedianSignedGraphDistance = safe_median(
      SignedHostLesionDistance
    )
  ),
  by = .(
    ImageName,
    PatientID,
    PublishedK10CC
  )
]

section_total <- dat[
  ,
  .(
    SectionTotalSpots = .N
  ),
  by = .(
    ImageName,
    PatientID
  )
]

all_cc_section <- merge(
  all_cc_section,
  section_total,
  by = c(
    "ImageName",
    "PatientID"
  ),
  all.x = TRUE
)

all_cc_section[
  ,
  FractionOfPrincipalDomain :=
    nSpots /
    SectionTotalSpots
]

all_cc_summary <- all_cc_section[
  ,
  .(
    nSectionsPresent = .N,
    MedianSpotsPerSection = as.numeric(
      median(nSpots, na.rm = TRUE)
    ),
    MedianFractionOfPrincipalDomain = as.numeric(
      median(FractionOfPrincipalDomain, na.rm = TRUE)
    ),
    MedianScaledPositionAcrossSections = as.numeric(
      median(MedianScaledPosition, na.rm = TRUE)
    ),
    Q25ScaledPosition = q25(
      MedianScaledPosition
    ),
    Q75ScaledPosition = q75(
      MedianScaledPosition
    )
  ),
  by = PublishedK10CC
]

all_cc_summary[
  ,
  CCNumber := suppressWarnings(
    as.integer(
      sub("^CC", "", PublishedK10CC)
    )
  )
]

setorder(
  all_cc_summary,
  CCNumber
)

fwrite(
  all_cc_section,
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_allCC_section_geography.tsv"
  ),
  sep = "\t"
)

fwrite(
  all_cc_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_allCC_geography_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Focused CC6 / CC8 / CC7 identity sanity audit
# ==============================================================================

focus_section <- all_cc_section[
  PublishedK10CC %in% FOCUS_CC
]

focus_section[
  ,
  StableSectionEstimate :=
    nSpots >= MIN_CC_SPOTS_PER_SECTION
]

# Wide tables for nSpots and median position.
focus_pos_wide <- dcast(
  focus_section[
    StableSectionEstimate == TRUE
  ],
  ImageName + PatientID ~ PublishedK10CC,
  value.var = "MedianScaledPosition"
)

focus_n_wide <- dcast(
  focus_section,
  ImageName + PatientID ~ PublishedK10CC,
  value.var = "nSpots"
)

for (cc in FOCUS_CC) {

  if (!cc %in% names(focus_pos_wide)) {
    focus_pos_wide[
      ,
      (cc) := NA_real_
    ]
  }

  if (!cc %in% names(focus_n_wide)) {
    focus_n_wide[
      ,
      (cc) := 0L
    ]
  }
}

setnames(
  focus_n_wide,
  old = FOCUS_CC,
  new = paste0(
    FOCUS_CC,
    "_nSpots"
  )
)

focus_audit <- merge(
  focus_pos_wide,
  focus_n_wide,
  by = c(
    "ImageName",
    "PatientID"
  ),
  all = TRUE
)

# Presence / stability indicators.
focus_audit[
  ,
  HasStableCC6 := is.finite(CC6)
]

focus_audit[
  ,
  HasStableCC8 := is.finite(CC8)
]

focus_audit[
  ,
  HasStableCC7 := is.finite(CC7)
]

focus_audit[
  ,
  HasStableAllThree :=
    HasStableCC6 &
    HasStableCC8 &
    HasStableCC7
]

# The published expected relative ordering.
focus_audit[
  ,
  PublishedOrder_CC6_CC8_CC7 :=
    HasStableAllThree &
    CC6 < CC8 &
    CC8 < CC7
]

# Partial ordering is still informative when CC8 is absent or sparse.
focus_audit[
  ,
  CC6_liverward_of_CC7 :=
    HasStableCC6 &
    HasStableCC7 &
    CC6 < CC7
]

focus_audit[
  ,
  CC6_host_side :=
    HasStableCC6 &
    CC6 < 0
]

focus_audit[
  ,
  CC7_lesionward_of_CC6 :=
    CC6_liverward_of_CC7
]

focus_audit[
  ,
  CC8_between_CC6_CC7 :=
    HasStableAllThree &
    CC6 < CC8 &
    CC8 < CC7
]

fwrite(
  focus_section,
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_CC6_CC8_CC7_section_geography.tsv"
  ),
  sep = "\t"
)

fwrite(
  focus_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_CC6_CC8_CC7_identity_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 7. Summary decision
# ==============================================================================

n_sections <- uniqueN(dat$ImageName)

summary_decision <- data.table(
  Metric = c(
    "Eligible principal-domain sections",
    "Sections with stable CC6",
    "Sections with stable CC8",
    "Sections with stable CC7",
    "Sections with stable CC6+CC7",
    "Sections with CC6 liverward of CC7",
    "Sections with stable CC6+CC8+CC7",
    "Sections following CC6<CC8<CC7"
  ),
  Value = c(
    n_sections,

    sum(
      focus_audit$HasStableCC6,
      na.rm = TRUE
    ),

    sum(
      focus_audit$HasStableCC8,
      na.rm = TRUE
    ),

    sum(
      focus_audit$HasStableCC7,
      na.rm = TRUE
    ),

    sum(
      focus_audit$HasStableCC6 &
        focus_audit$HasStableCC7,
      na.rm = TRUE
    ),

    sum(
      focus_audit$CC6_liverward_of_CC7,
      na.rm = TRUE
    ),

    sum(
      focus_audit$HasStableAllThree,
      na.rm = TRUE
    ),

    sum(
      focus_audit$PublishedOrder_CC6_CC8_CC7,
      na.rm = TRUE
    )
  )
)

fwrite(
  summary_decision,
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_identity_sanity_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 8. Continuous-axis bin profiles of CC6 / CC8 / CC7
# ==============================================================================

dat[
  ,
  ScaledBin := round(
    SectionScaledPosition /
      SCALED_BIN_WIDTH
  ) * SCALED_BIN_WIDTH
]

dat[
  ScaledBin < -1,
  ScaledBin := -1
]

dat[
  ScaledBin > 1,
  ScaledBin := 1
]

bin_focus <- dat[
  PublishedK10CC %in% FOCUS_CC,
  .(
    nSpots = .N
  ),
  by = .(
    ImageName,
    PatientID,
    ScaledBin,
    PublishedK10CC
  )
]

bin_total <- dat[
  ,
  .(
    BinTotalSpots = .N
  ),
  by = .(
    ImageName,
    PatientID,
    ScaledBin
  )
]

bin_focus <- merge(
  bin_focus,
  bin_total,
  by = c(
    "ImageName",
    "PatientID",
    "ScaledBin"
  ),
  all.x = TRUE
)

bin_focus[
  ,
  FractionWithinBin :=
    nSpots /
    BinTotalSpots
]

bin_focus_summary <- bin_focus[
  ,
  .(
    nSections = .N,
    MedianFraction = as.numeric(
      median(FractionWithinBin, na.rm = TRUE)
    ),
    Q25 = q25(
      FractionWithinBin
    ),
    Q75 = q75(
      FractionWithinBin
    )
  ),
  by = .(
    PublishedK10CC,
    ScaledBin
  )
]

fwrite(
  bin_focus,
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_CC6_CC8_CC7_axis_profiles_section.tsv"
  ),
  sep = "\t"
)

fwrite(
  bin_focus_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_CC6_CC8_CC7_axis_profiles_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 9. Figures
# ==============================================================================

# ------------------------------------------------------------------------------
# 9.1 All K=10 CCs along independent axis
# ------------------------------------------------------------------------------

plot_allcc <- copy(
  all_cc_summary
)

p_allcc <- ggplot(
  plot_allcc,
  aes(
    x = reorder(
      PublishedK10CC,
      MedianScaledPositionAcrossSections
    ),
    y = MedianScaledPositionAcrossSections
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_errorbar(
    aes(
      ymin = Q25ScaledPosition,
      ymax = Q75ScaledPosition
    ),
    width = 0.15
  ) +
  geom_point(size = 3) +
  coord_flip() +
  labs(
    x = NULL,
    y = "Median host-to-lesion position across sections",
    title = "GSE272362 published K=10 CompositionClusters along the independent host-to-lesion axis",
    subtitle = "Negative = liver/host side; positive = metastatic-lesion side."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_published_K10_allCC_host_lesion_positions.png"
  ),
  p_allcc,
  width = 7.5,
  height = 6.6,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 9.2 Section-level CC6 / CC8 / CC7 ordering
# ------------------------------------------------------------------------------

plot_focus <- focus_section[
  StableSectionEstimate == TRUE
]

plot_focus[
  ,
  PublishedK10CC := factor(
    PublishedK10CC,
    levels = FOCUS_CC
  )
]

p_focus <- ggplot(
  plot_focus,
  aes(
    x = PublishedK10CC,
    y = MedianScaledPosition,
    group = ImageName
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_line(
    alpha = 0.35
  ) +
  geom_point(
    aes(shape = PatientID),
    size = 3
  ) +
  labs(
    x = "Published K=10 CompositionCluster",
    y = "Median independent host-to-lesion position",
    title = "GSE272362 published CC6 / CC8 / CC7 identity sanity audit",
    subtitle = paste0(
      "Expected relative geography: CC6 liver side -> CC8 transition -> CC7 invasive border; ",
      "section-level estimates require >= ",
      MIN_CC_SPOTS_PER_SECTION,
      " spots."
    )
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_published_K10_CC6_CC8_CC7_section_positions.png"
  ),
  p_focus,
  width = 8.8,
  height = 5.8,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 9.3 Continuous profiles along frozen independent axis
# ------------------------------------------------------------------------------

plot_bin <- copy(
  bin_focus_summary
)

plot_bin[
  ,
  PublishedK10CC := factor(
    PublishedK10CC,
    levels = FOCUS_CC
  )
]

p_bin <- ggplot(
  plot_bin,
  aes(
    x = ScaledBin,
    y = MedianFraction
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = 2
  ) +
  geom_ribbon(
    aes(
      ymin = Q25,
      ymax = Q75
    ),
    alpha = 0.20
  ) +
  geom_line(
    linewidth = 0.9
  ) +
  facet_wrap(
    ~PublishedK10CC,
    nrow = 1,
    scales = "free_y"
  ) +
  labs(
    x = "Independent host -> interface -> lesion position",
    y = "Median fraction of spots in bin",
    title = "GSE272362 published CC6 / CC8 / CC7 along the independent axis",
    subtitle = "This plot uses cc_ischia_10 only; no SE information is involved."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_published_K10_CC6_CC8_CC7_axis_profiles.png"
  ),
  p_bin,
  width = 10.2,
  height = 4.7,
  dpi = 320
)

# ------------------------------------------------------------------------------
# 9.4 Spatial maps of CC6 / CC8 / CC7 in the six principal domains
# ------------------------------------------------------------------------------

map_dt <- copy(dat)

map_dt[
  ,
  K10Context := fifelse(
    PublishedK10CC %in% FOCUS_CC,
    PublishedK10CC,
    "Other_CC"
  )
]

map_dt[
  ,
  K10Context := factor(
    K10Context,
    levels = c(
      "Other_CC",
      "CC6",
      "CC8",
      "CC7"
    )
  )
]

p_map <- ggplot(
  map_dt,
  aes(
    x = X,
    y = Y,
    color = K10Context
  )
) +
  geom_point(
    size = 0.34,
    alpha = 0.9
  ) +
  facet_wrap(
    ~ImageName,
    scales = "free",
    ncol = 3
  ) +
  scale_color_manual(
    values = c(
      Other_CC = "grey82",
      CC6 = "#2166AC",
      CC8 = "#FDB863",
      CC7 = "#B2182B"
    ),
    name = "Published K=10 CC"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "GSE272362 published K=10 CC6 / CC8 / CC7 spatial context",
    subtitle = "Blue = CC6; orange = CC8; red = CC7; grey = other published K=10 ecotypes."
  ) +
  theme_void(base_size = 8) +
  theme(
    aspect.ratio = 1,
    strip.text = element_text(size = 7),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "GSE272362_published_K10_CC6_CC8_CC7_spatial_maps.png"
  ),
  p_map,
  width = 11,
  height = 7.5,
  dpi = 320
)

# ==============================================================================
# 10. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "GSE272362_M5_2_3_6_1_published_K10_identity_sanity_audit_report.txt"
)

sink(report_file)

cat("GSE272362 M5.2.3.6.1 — PUBLISHED K=10 IDENTITY SANITY AUDIT\n")
cat("================================================================\n\n")

cat("AUTHOR FIELD\n")
cat(AUTHOR_CC_FIELD, "\n\n")

cat("PURPOSE\n")
cat(
  "Validate the published K=10 identities against the independently frozen\n",
  "RCTD host->lesion coordinate BEFORE introducing any Spatial EcoTyper SE.\n\n",
  sep = ""
)

cat("EXPECTED PUBLISHED CONTEXT\n")
cat(
  "CC6 = healthy-liver / liver-side ecotype\n",
  "CC8 = liver-specific abnormal transition zone\n",
  "CC7 = metastatic invasive-border ecotype\n\n",
  sep = ""
)

cat("IMPORTANT INTERPRETATION\n")
cat(
  "The expected relationship is relative spatial ordering (CC6 < CC8 < CC7).\n",
  "CC7 does not need to be the deepest tumour-core compartment because it is\n",
  "described as an invasive-border ecotype.\n\n",
  sep = ""
)

cat("MERGE AUDIT\n")
print(merge_audit)
cat("\n")

cat("ALL K=10 GEOGRAPHY SUMMARY\n")
print(all_cc_summary)
cat("\n")

cat("CC6 / CC8 / CC7 SECTION GEOGRAPHY\n")
print(focus_section)
cat("\n")

cat("CC6 / CC8 / CC7 IDENTITY AUDIT\n")
print(focus_audit)
cat("\n")

cat("SUMMARY DECISION TABLE\n")
print(summary_decision)
cat("\n")

cat("DECISION RULE\n")
cat(
  "If cc_ischia_10 shows a biologically coherent liver-to-transition-to-invasive\n",
  "ordering across the independent axis, it can be accepted as the published K=10\n",
  "context annotation for the rebuilt M5.2.3.6. If the ordering is not coherent,\n",
  "do not proceed to SE5/SE7 contextual interpretation until mapping is resolved.\n",
  sep = ""
)

sink()

message("")
message("M5.2.3.6.1 complete.")
message("Main report:")
message("  ", report_file)
message("")
message("Most important outputs:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_CC6_CC8_CC7_identity_audit.tsv"
  )
)
message(
  "  ",
  file.path(
    TABLE_DIR,
    "GSE272362_published_K10_identity_sanity_summary.tsv"
  )
)
message(
  "  ",
  file.path(
    PLOT_DIR,
    "GSE272362_published_K10_CC6_CC8_CC7_section_positions.png"
  )
)
message(
  "  ",
  file.path(
    PLOT_DIR,
    "GSE272362_published_K10_CC6_CC8_CC7_spatial_maps.png"
  )
)
