#!/usr/bin/env Rscript

# ==============================================================================
# M6.5 — GSE294385 micro→macro paired ecological remodeling
#
# INPUT
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_4_SE_recovery_landscape/tables/M6_4_Layer3_region_SE_summary.tsv
#
#   ./SE_metastasis/data/standardized/02_MicroMacro/
#     GSE294385_CRC_MicroMacro_Visium/metadata/M6_2_sample_hierarchy.tsv
#
# OUTPUT
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_5_micro_macro_paired_remodeling/
#
# FROZEN DESIGN
#   1) Primary biological unit = patient.
#   2) Primary paired structure = liver sections containing BOTH micro and macro.
#   3) Within each section:
#        Macro - Micro
#      is computed first.
#   4) If one patient contributes >1 paired section, section deltas are averaged
#      equally within that patient. Spots are never treated as independent n.
#   5) Formal inference uses patient-level paired deltas.
#   6) Compositional inference uses CLR of the 9-SE composition.
#   7) Raw SE-only fractions are retained for intuitive effect-size display.
#
# ANALYSIS HIERARCHY
#   A. Whole lesion (primary):
#        micro tumor + micro stroma
#        versus
#        macro tumor + macro stroma
#      pooled using InferNCells-weighted OFFICIAL component fractions, followed
#      by SE-only renormalization.
#
#   B. Tumor and stroma compartments (secondary localization/decomposition).
#
#   C. All-9 SEs are shown as background structure; they are NOT used to
#      re-screen or redefine key SEs.
#
#   D. SE5 and SE7 are the two fixed prespecified SEs.
#      Primary formal tests = Whole-lesion SE5 and SE7.
#      Tumor/stroma SE5/SE7 tests are secondary localization analyses.
#
# NO new SE score/index/composite is created.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

set.seed(20260902)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

M64_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_4_SE_recovery_landscape"
)

REGION_FILE <- file.path(
  M64_DIR, "tables",
  "M6_4_Layer3_region_SE_summary.tsv"
)

HIERARCHY_FILE <- file.path(
  BASE, "data", "standardized", "02_MicroMacro",
  "GSE294385_CRC_MicroMacro_Visium",
  "metadata", "M6_2_sample_hierarchy.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_5_micro_macro_paired_remodeling"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

for (f in c(REGION_FILE, HIERARCHY_FILE)) {
  if (!file.exists(f)) stop("Missing input: ", f)
}

# ------------------------------------------------------------------------------
# 1. Constants / exact pathological labels
# ------------------------------------------------------------------------------

SE_LEVELS <- paste0("SE", 1:9)

REGION_LABELS <- list(
  MicroTumor  = "Liver micrometastasis tumor",
  MicroStroma = "Liver micrometastasis stroma",
  MacroTumor  = "Liver macrometastasis tumor",
  MacroStroma = "Liver macrometastasis stroma"
)

CLR_EPS <- 1e-8

# ------------------------------------------------------------------------------
# 2. Load data and identify the frozen paired liver cohort
# ------------------------------------------------------------------------------

reg <- fread(REGION_FILE, showProgress = FALSE)
hier <- fread(HIERARCHY_FILE, showProgress = FALSE)

required_reg <- c(
  "SampleID", "PatientID", "Organ",
  "SectionMicroMacroClass", "Layer3",
  "nSpots", "SumInferredNCells",
  paste0("OfficialW_", c("NonSE", SE_LEVELS)),
  paste0("SEonlyW_", SE_LEVELS),
  paste0("SEonlyU_", SE_LEVELS)
)

required_hier <- c(
  "SampleID", "PatientID", "Organ",
  "SectionMicroMacroClass"
)

for (x in list(
  list(dt = reg, req = required_reg, nm = "M6_4 region summary"),
  list(dt = hier, req = required_hier, nm = "M6_2 hierarchy")
)) {
  miss <- setdiff(x$req, names(x$dt))
  if (length(miss)) {
    stop(
      x$nm, " missing columns: ",
      paste(miss, collapse = ", ")
    )
  }
}

paired_samples <- hier[
  Organ == "Liver" &
    SectionMicroMacroClass == "Micro+Macro",
  unique(SampleID)
]

if (length(paired_samples) != 12L) {
  warning(
    "Expected 12 liver Micro+Macro sections; found ",
    length(paired_samples)
  )
}

paired_hier <- hier[SampleID %in% paired_samples]

if (uniqueN(paired_hier$PatientID) != 10L) {
  warning(
    "Expected 10 patients represented by the paired sections; found ",
    uniqueN(paired_hier$PatientID)
  )
}

# Optional recurrence/sample-type metadata from M6.2, if present.
sample_type_lookup <- NULL
if ("SampleType_TableS1" %in% names(hier)) {
  sample_type_lookup <- hier[
    ,
    .(
      SampleID,
      SampleType_TableS1
    )
  ]
}

# ------------------------------------------------------------------------------
# 3. Helpers
# ------------------------------------------------------------------------------

clr_transform <- function(p, eps = CLR_EPS) {

  p <- as.numeric(p)

  if (length(p) != 9L) {
    stop("CLR input must contain exactly 9 SE fractions.")
  }

  if (any(!is.finite(p))) {
    return(rep(NA_real_, 9L))
  }

  p <- pmax(p, eps)
  p <- p / sum(p)

  lp <- log(p)
  lp - mean(lp)
}

safe_wilcox <- function(x) {

  x <- as.numeric(x)
  x <- x[is.finite(x)]

  if (length(x) < 3L) {
    return(
      list(
        n = length(x),
        statistic = NA_real_,
        p = NA_real_,
        exact = FALSE
      )
    )
  }

  # Exact Wilcoxon is valid only without zero differences or ties in |x|.
  use_exact <- (
    length(x) <= 50L &&
      !any(x == 0) &&
      !anyDuplicated(abs(x))
  )

  fit <- suppressWarnings(
    wilcox.test(
      x,
      mu = 0,
      alternative = "two.sided",
      exact = use_exact,
      correct = FALSE
    )
  )

  list(
    n = length(x),
    statistic = unname(fit$statistic),
    p = fit$p.value,
    exact = use_exact
  )
}

direction_label <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_character_)

  med <- median(x)

  if (med > 0) return("Macro > Micro")
  if (med < 0) return("Macro < Micro")
  "No median shift"
}

# ------------------------------------------------------------------------------
# 4. Construct three paired analysis levels
#    WholeLesion (primary), Tumor, Stroma
# ------------------------------------------------------------------------------

official_cols <- paste0(
  "OfficialW_",
  c("NonSE", SE_LEVELS)
)

se_w_cols <- paste0("SEonlyW_", SE_LEVELS)
se_u_cols <- paste0("SEonlyU_", SE_LEVELS)

get_region_row <- function(sample_id, label) {

  x <- reg[
    SampleID == sample_id &
      Layer3 == label
  ]

  if (nrow(x) == 0L) return(NULL)

  if (nrow(x) != 1L) {
    stop(
      sample_id, " has ", nrow(x),
      " rows for Layer3 label: ", label
    )
  }

  x
}

pool_official_regions <- function(rows) {

  if (!length(rows)) stop("No region rows supplied.")

  x <- rbindlist(rows, use.names = TRUE, fill = TRUE)

  w <- as.numeric(x$SumInferredNCells)

  if (
    any(!is.finite(w)) ||
    any(w < 0) ||
    sum(w) <= 0
  ) {
    stop("Invalid InferNCells weights while pooling regions.")
  }

  comp <- as.matrix(
    x[, ..official_cols]
  )

  pooled <- colSums(
    comp * w
  ) / sum(w)

  names(pooled) <- sub(
    "^OfficialW_",
    "",
    official_cols
  )

  pooled <- pooled / sum(pooled)

  seonly <- pooled[SE_LEVELS]
  seonly <- seonly / sum(seonly)

  list(
    official = pooled,
    seonly = seonly,
    nSpots = sum(x$nSpots),
    sumNCells = sum(w)
  )
}

section_rows <- list()

for (sid in paired_samples) {

  h <- paired_hier[SampleID == sid]

  if (nrow(h) != 1L) {
    stop("Expected one hierarchy row for ", sid)
  }

  pid <- as.character(h$PatientID[[1]])

  micro_t <- get_region_row(
    sid,
    REGION_LABELS$MicroTumor
  )

  micro_s <- get_region_row(
    sid,
    REGION_LABELS$MicroStroma
  )

  macro_t <- get_region_row(
    sid,
    REGION_LABELS$MacroTumor
  )

  macro_s <- get_region_row(
    sid,
    REGION_LABELS$MacroStroma
  )

  if (
    is.null(micro_t) ||
    is.null(micro_s) ||
    is.null(macro_t) ||
    is.null(macro_s)
  ) {
    stop(
      sid,
      " is a frozen Micro+Macro liver section but lacks one of the ",
      "four required Layer3 regions."
    )
  }

  # ---------------------------------------------------------------------------
  # 4a. Whole lesion: pool tumor + stroma using official weighted fractions.
  # ---------------------------------------------------------------------------

  micro_whole <- pool_official_regions(
    list(micro_t, micro_s)
  )

  macro_whole <- pool_official_regions(
    list(macro_t, macro_s)
  )

  whole <- data.table(
    SampleID = sid,
    PatientID = pid,
    AnalysisLevel = "WholeLesion",
    Micro_nSpots = micro_whole$nSpots,
    Macro_nSpots = macro_whole$nSpots,
    Micro_SumNCells = micro_whole$sumNCells,
    Macro_SumNCells = macro_whole$sumNCells
  )

  for (se in SE_LEVELS) {
    whole[[paste0("MicroProp_", se)]] <- micro_whole$seonly[[se]]
    whole[[paste0("MacroProp_", se)]] <- macro_whole$seonly[[se]]
  }

  # ---------------------------------------------------------------------------
  # 4b. Tumor and stroma: direct region summaries from M6.4.
  # ---------------------------------------------------------------------------

  build_compartment <- function(
    micro_row,
    macro_row,
    level_name
  ) {

    out <- data.table(
      SampleID = sid,
      PatientID = pid,
      AnalysisLevel = level_name,
      Micro_nSpots = as.integer(micro_row$nSpots[[1]]),
      Macro_nSpots = as.integer(macro_row$nSpots[[1]]),
      Micro_SumNCells = as.numeric(micro_row$SumInferredNCells[[1]]),
      Macro_SumNCells = as.numeric(macro_row$SumInferredNCells[[1]])
    )

    for (se in SE_LEVELS) {
      out[[paste0("MicroProp_", se)]] <-
        as.numeric(micro_row[[paste0("SEonlyW_", se)]][[1]])

      out[[paste0("MacroProp_", se)]] <-
        as.numeric(macro_row[[paste0("SEonlyW_", se)]][[1]])

      out[[paste0("MicroPropU_", se)]] <-
        as.numeric(micro_row[[paste0("SEonlyU_", se)]][[1]])

      out[[paste0("MacroPropU_", se)]] <-
        as.numeric(macro_row[[paste0("SEonlyU_", se)]][[1]])
    }

    out
  }

  tumor <- build_compartment(
    micro_t,
    macro_t,
    "Tumor"
  )

  stroma <- build_compartment(
    micro_s,
    macro_s,
    "Stroma"
  )

  section_rows[[sid]] <- rbindlist(
    list(
      whole,
      tumor,
      stroma
    ),
    fill = TRUE,
    use.names = TRUE
  )
}

section_wide <- rbindlist(
  section_rows,
  fill = TRUE,
  use.names = TRUE
)

if (!is.null(sample_type_lookup)) {
  section_wide <- merge(
    section_wide,
    sample_type_lookup,
    by = "SampleID",
    all.x = TRUE,
    sort = FALSE
  )
}

# ------------------------------------------------------------------------------
# 5. Compute section-level raw and CLR differences
# ------------------------------------------------------------------------------

section_long_rows <- list()

for (i in seq_len(nrow(section_wide))) {

  r <- section_wide[i]

  micro_p <- as.numeric(
    r[
      ,
      paste0("MicroProp_", SE_LEVELS),
      with = FALSE
    ]
  )

  macro_p <- as.numeric(
    r[
      ,
      paste0("MacroProp_", SE_LEVELS),
      with = FALSE
    ]
  )

  micro_clr <- clr_transform(micro_p)
  macro_clr <- clr_transform(macro_p)

  # Unweighted sensitivity is available for Tumor/Stroma.
  has_unweighted <- all(
    paste0("MicroPropU_", SE_LEVELS) %in% names(r)
  ) &&
    !all(
      is.na(
        unlist(
          r[
            ,
            paste0("MicroPropU_", SE_LEVELS),
            with = FALSE
          ]
        )
      )
    )

  micro_clr_u <- rep(NA_real_, 9)
  macro_clr_u <- rep(NA_real_, 9)
  micro_p_u <- rep(NA_real_, 9)
  macro_p_u <- rep(NA_real_, 9)

  if (has_unweighted) {

    micro_p_u <- as.numeric(
      r[
        ,
        paste0("MicroPropU_", SE_LEVELS),
        with = FALSE
      ]
    )

    macro_p_u <- as.numeric(
      r[
        ,
        paste0("MacroPropU_", SE_LEVELS),
        with = FALSE
      ]
    )

    micro_clr_u <- clr_transform(micro_p_u)
    macro_clr_u <- clr_transform(macro_p_u)
  }

  for (j in seq_along(SE_LEVELS)) {

    se <- SE_LEVELS[[j]]

    section_long_rows[[
      paste(
        r$SampleID,
        r$AnalysisLevel,
        se,
        sep = "||"
      )
    ]] <- data.table(
      SampleID = r$SampleID,
      PatientID = as.character(r$PatientID),
      AnalysisLevel = r$AnalysisLevel,
      SE = se,
      Micro_nSpots = r$Micro_nSpots,
      Macro_nSpots = r$Macro_nSpots,
      Micro_SumNCells = r$Micro_SumNCells,
      Macro_SumNCells = r$Macro_SumNCells,
      MicroProp = micro_p[[j]],
      MacroProp = macro_p[[j]],
      DeltaProp_MacroMinusMicro =
        macro_p[[j]] - micro_p[[j]],
      MicroCLR = micro_clr[[j]],
      MacroCLR = macro_clr[[j]],
      DeltaCLR_MacroMinusMicro =
        macro_clr[[j]] - micro_clr[[j]],
      MicroProp_unweighted = micro_p_u[[j]],
      MacroProp_unweighted = macro_p_u[[j]],
      DeltaProp_unweighted =
        macro_p_u[[j]] - micro_p_u[[j]],
      MicroCLR_unweighted = micro_clr_u[[j]],
      MacroCLR_unweighted = macro_clr_u[[j]],
      DeltaCLR_unweighted =
        macro_clr_u[[j]] - micro_clr_u[[j]]
    )
  }
}

section_long <- rbindlist(
  section_long_rows,
  use.names = TRUE,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 6. Aggregate multiple paired sections equally within patient
# ------------------------------------------------------------------------------

patient_long <- section_long[
  ,
  .(
    nSections = uniqueN(SampleID),
    Micro_nSpots_total = sum(Micro_nSpots),
    Macro_nSpots_total = sum(Macro_nSpots),

    MicroProp = mean(MicroProp, na.rm = TRUE),
    MacroProp = mean(MacroProp, na.rm = TRUE),
    DeltaProp_MacroMinusMicro =
      mean(DeltaProp_MacroMinusMicro, na.rm = TRUE),

    MicroCLR = mean(MicroCLR, na.rm = TRUE),
    MacroCLR = mean(MacroCLR, na.rm = TRUE),
    DeltaCLR_MacroMinusMicro =
      mean(DeltaCLR_MacroMinusMicro, na.rm = TRUE),

    MicroProp_unweighted = if (
      all(is.na(MicroProp_unweighted))
    ) {
      NA_real_
    } else {
      mean(MicroProp_unweighted, na.rm = TRUE)
    },

    MacroProp_unweighted = if (
      all(is.na(MacroProp_unweighted))
    ) {
      NA_real_
    } else {
      mean(MacroProp_unweighted, na.rm = TRUE)
    },

    DeltaCLR_unweighted = if (
      all(is.na(DeltaCLR_unweighted))
    ) {
      NA_real_
    } else {
      mean(DeltaCLR_unweighted, na.rm = TRUE)
    }
  ),
  by = .(
    PatientID,
    AnalysisLevel,
    SE
  )
]

# ------------------------------------------------------------------------------
# 7. All-9 background summaries
# ------------------------------------------------------------------------------

all9_rows <- list()

for (level in c("WholeLesion", "Tumor", "Stroma")) {

  for (se in SE_LEVELS) {

    x <- patient_long[
      AnalysisLevel == level &
        SE == se
    ]

    d <- x$DeltaCLR_MacroMinusMicro
    d <- d[is.finite(d)]

    w <- safe_wilcox(d)

    raw_d <- x$DeltaProp_MacroMinusMicro
    raw_d <- raw_d[is.finite(raw_d)]

    all9_rows[[
      paste(level, se, sep = "||")
    ]] <- data.table(
      AnalysisLevel = level,
      SE = se,
      nPatients = length(d),
      MedianDeltaCLR = median(d),
      MeanDeltaCLR = mean(d),
      PositivePatients = sum(d > 0),
      NegativePatients = sum(d < 0),
      ZeroPatients = sum(d == 0),
      Direction = direction_label(d),
      WilcoxonStatistic = w$statistic,
      WilcoxonP_descriptive = w$p,
      WilcoxonExact = w$exact,
      MedianDeltaProp =
        median(raw_d, na.rm = TRUE),
      MeanDeltaProp =
        mean(raw_d, na.rm = TRUE)
    )
  }
}

all9_summary <- rbindlist(
  all9_rows,
  use.names = TRUE,
  fill = TRUE
)

all9_summary[
  ,
  BH_FDR_within_level :=
    p.adjust(
      WilcoxonP_descriptive,
      method = "BH"
    ),
  by = AnalysisLevel
]

# Preserve the predefined analysis-level and SE order.
# data.table::setorder() accepts column names, not expressions,
# so create explicit temporary ordering columns first.
all9_summary[
  ,
  AnalysisLevelOrder := match(
    AnalysisLevel,
    c("WholeLesion", "Tumor", "Stroma")
  )
]

all9_summary[
  ,
  SEorder := match(SE, SE_LEVELS)
]

setorder(
  all9_summary,
  AnalysisLevelOrder,
  SEorder
)

all9_summary[
  ,
  c("AnalysisLevelOrder", "SEorder") := NULL
]

# ------------------------------------------------------------------------------
# 8. Prespecified SE5 / SE7 formal tests
# ------------------------------------------------------------------------------

primary_se <- c("SE5", "SE7")

prespecified <- all9_summary[
  SE %in% primary_se
]

prespecified[
  ,
  TestRole := fifelse(
    AnalysisLevel == "WholeLesion",
    "Primary whole-lesion test",
    "Secondary compartment localization"
  )
]

prespecified[
  ,
  ExpectedDirection := fifelse(
    SE == "SE5",
    "Macro > Micro",
    "Macro < Micro"
  )
]

prespecified[
  ,
  DirectionConsistentWithHypothesis :=
    Direction == ExpectedDirection
]

# Multiple-testing adjustment only within the 2 primary whole-lesion tests.
prespecified[
  ,
  PrimaryBH_FDR := NA_real_
]

idx_primary <- which(
  prespecified$AnalysisLevel == "WholeLesion"
)

prespecified$PrimaryBH_FDR[idx_primary] <- p.adjust(
  prespecified$WilcoxonP_descriptive[idx_primary],
  method = "BH"
)

# Secondary compartment tests: report their own BH across 4 tests, but do not
# use them to re-select SEs.
prespecified[
  ,
  SecondaryBH_FDR := NA_real_
]

idx_secondary <- which(
  prespecified$AnalysisLevel %in% c("Tumor", "Stroma")
)

prespecified$SecondaryBH_FDR[idx_secondary] <- p.adjust(
  prespecified$WilcoxonP_descriptive[idx_secondary],
  method = "BH"
)

# ------------------------------------------------------------------------------
# 9. Sensitivity analyses for SE5 / SE7
# ------------------------------------------------------------------------------

sensitivity_rows <- list()

# 9a. Unweighted section summaries for Tumor and Stroma.
for (level in c("Tumor", "Stroma")) {

  for (se in primary_se) {

    x <- patient_long[
      AnalysisLevel == level &
        SE == se
    ]

    d <- x$DeltaCLR_unweighted
    d <- d[is.finite(d)]

    w <- safe_wilcox(d)

    sensitivity_rows[[
      paste("Unweighted", level, se, sep = "||")
    ]] <- data.table(
      SensitivityAnalysis =
        "Unweighted region composition",
      AnalysisLevel = level,
      SE = se,
      nPatients = length(d),
      MedianDeltaCLR = median(d),
      PositivePatients = sum(d > 0),
      NegativePatients = sum(d < 0),
      Direction = direction_label(d),
      WilcoxonP = w$p
    )
  }
}

# 9b. Weighted tumor analysis after excluding section-pairs with <10 micro-tumor spots.
tumor_sections_keep <- unique(
  section_long[
    AnalysisLevel == "Tumor" &
      Micro_nSpots >= 10,
    .(
      SampleID,
      PatientID
    )
  ]
)

tumor_filtered <- section_long[
  AnalysisLevel == "Tumor" &
    SampleID %in% tumor_sections_keep$SampleID
]

tumor_filtered_patient <- tumor_filtered[
  ,
  .(
    DeltaCLR_MacroMinusMicro =
      mean(DeltaCLR_MacroMinusMicro, na.rm = TRUE)
  ),
  by = .(
    PatientID,
    SE
  )
]

for (se in primary_se) {

  x <- tumor_filtered_patient[SE == se]
  d <- x$DeltaCLR_MacroMinusMicro
  d <- d[is.finite(d)]

  w <- safe_wilcox(d)

  sensitivity_rows[[
    paste("MicroTumorSpotsGE10", se, sep = "||")
  ]] <- data.table(
    SensitivityAnalysis =
      "Weighted tumor; retain sections with >=10 micro-tumor spots",
    AnalysisLevel = "Tumor",
    SE = se,
    nPatients = length(d),
    MedianDeltaCLR = median(d),
    PositivePatients = sum(d > 0),
    NegativePatients = sum(d < 0),
    Direction = direction_label(d),
    WilcoxonP = w$p
  )
}

sensitivity <- rbindlist(
  sensitivity_rows,
  use.names = TRUE,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 10. Write compact result tables
# ------------------------------------------------------------------------------

fwrite(
  section_long,
  file.path(
    TABLE_DIR,
    "M6_5_section_pair_deltas.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  patient_long,
  file.path(
    TABLE_DIR,
    "M6_5_patient_pair_deltas.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  all9_summary,
  file.path(
    TABLE_DIR,
    "M6_5_All9_background_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  prespecified,
  file.path(
    TABLE_DIR,
    "M6_5_SE5_SE7_prespecified_tests.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  sensitivity,
  file.path(
    TABLE_DIR,
    "M6_5_SE5_SE7_sensitivity.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 11. Plot 1 — patient-level All-9 delta-CLR heatmap
# ------------------------------------------------------------------------------

heat_dt <- patient_long[
  ,
  .(
    PatientID,
    AnalysisLevel,
    SE,
    DeltaCLR_MacroMinusMicro
  )
]

heat_dt[
  ,
  PatientID := factor(
    PatientID,
    levels = sort(
      unique(PatientID)
    )
  )
]

heat_dt[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

heat_dt[
  ,
  AnalysisLevel := factor(
    AnalysisLevel,
    levels = c(
      "WholeLesion",
      "Tumor",
      "Stroma"
    )
  )
]

p_heat <- ggplot(
  heat_dt,
  aes(
    x = SE,
    y = PatientID,
    fill = DeltaCLR_MacroMinusMicro
  )
) +
  geom_tile() +
  facet_grid(
    AnalysisLevel ~ .
  ) +
  scale_fill_gradient2(
    midpoint = 0,
    name = expression(Delta*"CLR\n(Macro - Micro)")
  ) +
  labs(
    x = NULL,
    y = "Patient",
    title = "Patient-level micro-to-macro All-9 SE remodeling",
    subtitle = paste(
      "Positive values indicate higher relative representation in macro lesions;",
      "each patient contributes one paired delta."
    )
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    strip.text.y = element_text(angle = 0),
    legend.position = "right"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_5_All9_patient_deltaCLR_heatmap.png"
  ),
  p_heat,
  width = 8.8,
  height = 9.5,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_5_All9_patient_deltaCLR_heatmap.pdf"
  ),
  p_heat,
  width = 8.8,
  height = 9.5
)

# ------------------------------------------------------------------------------
# 12. Plot 2 — prespecified SE5 / SE7 paired patient compositions
# ------------------------------------------------------------------------------

pair_plot <- patient_long[
  SE %in% primary_se,
  .(
    PatientID,
    AnalysisLevel,
    SE,
    MicroProp,
    MacroProp
  )
]

pair_plot_long <- melt(
  pair_plot,
  id.vars = c(
    "PatientID",
    "AnalysisLevel",
    "SE"
  ),
  measure.vars = c(
    "MicroProp",
    "MacroProp"
  ),
  variable.name = "Stage",
  value.name = "SEonlyComposition"
)

pair_plot_long[
  ,
  Stage := fifelse(
    Stage == "MicroProp",
    "Micro",
    "Macro"
  )
]

pair_plot_long[
  ,
  Stage := factor(
    Stage,
    levels = c("Micro", "Macro")
  )
]

pair_plot_long[
  ,
  AnalysisLevel := factor(
    AnalysisLevel,
    levels = c(
      "WholeLesion",
      "Tumor",
      "Stroma"
    )
  )
]

pair_plot_long[
  ,
  SE := factor(
    SE,
    levels = primary_se
  )
]

p_pair <- ggplot(
  pair_plot_long,
  aes(
    x = Stage,
    y = SEonlyComposition,
    group = PatientID
  )
) +
  geom_line(
    alpha = 0.60
  ) +
  geom_point(
    size = 2.0
  ) +
  facet_grid(
    AnalysisLevel ~ SE,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = "Patient-level SE-only composition",
    title = "Prespecified SE5 and SE7 changes from micro- to macrometastasis",
    subtitle = "Lines connect patient-level paired values after equal aggregation of multiple sections."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_5_SE5_SE7_patient_paired_composition.png"
  ),
  p_pair,
  width = 8.4,
  height = 9.0,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_5_SE5_SE7_patient_paired_composition.pdf"
  ),
  p_pair,
  width = 8.4,
  height = 9.0
)

# ------------------------------------------------------------------------------
# 13. Plot 3 — All-9 median patient-level delta CLR
# ------------------------------------------------------------------------------

sum_plot <- copy(all9_summary)

sum_plot[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

sum_plot[
  ,
  AnalysisLevel := factor(
    AnalysisLevel,
    levels = c(
      "WholeLesion",
      "Tumor",
      "Stroma"
    )
  )
]

p_summary <- ggplot(
  sum_plot,
  aes(
    x = SE,
    y = MedianDeltaCLR
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(
    size = 2.6
  ) +
  facet_grid(
    AnalysisLevel ~ .
  ) +
  labs(
    x = NULL,
    y = expression("Median patient " * Delta * "CLR (Macro - Micro)"),
    title = "All-9 SE remodeling background across lesion scale"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_5_All9_median_deltaCLR_summary.png"
  ),
  p_summary,
  width = 8.2,
  height = 8.0,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_5_All9_median_deltaCLR_summary.pdf"
  ),
  p_summary,
  width = 8.2,
  height = 8.0
)

# ------------------------------------------------------------------------------
# 14. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "M6_5_micro_macro_paired_remodeling_report.txt"
)

whole_primary <- prespecified[
  AnalysisLevel == "WholeLesion"
]

secondary <- prespecified[
  AnalysisLevel %in% c("Tumor", "Stroma")
]

n_sections_per_patient <- unique(
  section_long[
    ,
    .(
      PatientID,
      SampleID
    )
  ]
)[
  ,
  .N,
  by = PatientID
]

sink(report_file)

cat("============================================================\n")
cat("M6.5 GSE294385 micro→macro paired ecological remodeling\n")
cat("============================================================\n\n")

cat("[DESIGN]\n")
cat("Primary biological unit: patient.\n")
cat("Paired liver Micro+Macro sections: ", length(paired_samples), "\n", sep = "")
cat("Patients represented: ", uniqueN(paired_hier$PatientID), "\n", sep = "")
cat("Patients with >1 paired section: ",
    sum(n_sections_per_patient$N > 1), "\n", sep = "")
cat("Section deltas are computed first; multiple sections are averaged equally within patient.\n")
cat("Formal compositional inference uses CLR of the 9-SE composition.\n")
cat("Spots are never treated as independent biological replicates.\n\n")

cat("[ANALYSIS LEVELS]\n")
cat("WholeLesion: micro tumor+stroma vs macro tumor+stroma; pooled by InferNCells-weighted official fractions.\n")
cat("Tumor: micro tumor vs macro tumor.\n")
cat("Stroma: micro stroma vs macro stroma.\n\n")

cat("[PRIMARY PRESPECIFIED TESTS: WHOLE LESION]\n")
print(
  whole_primary[
    ,
    .(
      SE,
      nPatients,
      MedianDeltaCLR,
      MedianDeltaProp,
      PositivePatients,
      NegativePatients,
      Direction,
      ExpectedDirection,
      DirectionConsistentWithHypothesis,
      WilcoxonP = WilcoxonP_descriptive,
      PrimaryBH_FDR
    )
  ],
  row.names = FALSE
)
cat("\n")

cat("[SECONDARY LOCALIZATION: TUMOR / STROMA]\n")
print(
  secondary[
    ,
    .(
      AnalysisLevel,
      SE,
      nPatients,
      MedianDeltaCLR,
      MedianDeltaProp,
      PositivePatients,
      NegativePatients,
      Direction,
      ExpectedDirection,
      DirectionConsistentWithHypothesis,
      WilcoxonP = WilcoxonP_descriptive,
      SecondaryBH_FDR
    )
  ],
  row.names = FALSE
)
cat("\n")

cat("[ALL-9 BACKGROUND]\n")
cat("All 9 SEs were evaluated only to characterize the broader compositional remodeling background.\n")
cat("All-9 results are not used to re-select or redefine key SEs.\n\n")
print(
  all9_summary[
    AnalysisLevel == "WholeLesion",
    .(
      SE,
      nPatients,
      MedianDeltaCLR,
      PositivePatients,
      NegativePatients,
      Direction,
      WilcoxonP_descriptive,
      BH_FDR_within_level
    )
  ],
  row.names = FALSE
)
cat("\n")

cat("[SENSITIVITY]\n")
print(
  sensitivity,
  row.names = FALSE
)
cat("\n")

cat("[INTERPRETATION BOUNDARY]\n")
cat("- Cross-sectional micro and macro lesions are treated as lesion-scale states, not a directly observed temporal trajectory.\n")
cat("- A positive delta means higher relative SE representation in macro than micro; a negative delta means the reverse.\n")
cat("- Whole-lesion SE5/SE7 tests are primary because SE is a multicellular ecological coordinate.\n")
cat("- Tumor/stroma analyses localize the same signal and do not redefine the primary research object.\n")
cat("- All-9 background is descriptive and cannot be used as a new candidate-screening step.\n\n")

cat("[OUTPUTS]\n")
cat("tables/M6_5_section_pair_deltas.tsv\n")
cat("tables/M6_5_patient_pair_deltas.tsv\n")
cat("tables/M6_5_All9_background_summary.tsv\n")
cat("tables/M6_5_SE5_SE7_prespecified_tests.tsv\n")
cat("tables/M6_5_SE5_SE7_sensitivity.tsv\n")
cat("plots/M6_5_All9_patient_deltaCLR_heatmap.png/pdf\n")
cat("plots/M6_5_SE5_SE7_patient_paired_composition.png/pdf\n")
cat("plots/M6_5_All9_median_deltaCLR_summary.png/pdf\n")

sink()

message("M6.5 completed.")
message("Results: ", OUT_DIR)
message("Report:  ", report_file)
