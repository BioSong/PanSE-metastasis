#!/usr/bin/env Rscript

# ==============================================================================
# M6.7 — GSE294385 tumor–stroma ecological coordination during Micro→Macro
#
# PURPOSE
#   Move beyond repeated compartment-wise abundance comparisons.
#   Ask whether malignant-region and stromal-region ecologies are reorganized
#   in a coordinated manner as lesions shift from Micro to Macro.
#
# INPUT
#   Frozen M6.5 patient-level paired table.
#
# PRIMARY QUESTION
#   For each patient, define two 9-SE CLR transition vectors:
#
#     ΔTumor  = CLR(Tumor_Macro)  - CLR(Tumor_Micro)
#     ΔStroma = CLR(Stroma_Macro) - CLR(Stroma_Micro)
#
#   Their cosine / angle quantifies whether the two compartments move through
#   SE ecological space in a coordinated direction.
#
# SECONDARY STRUCTURAL QUESTIONS
#   1) Does tumor–stroma Aitchison distance systematically decrease/increase
#      from Micro to Macro?
#      -> distinguishes coordinated remodeling from simple convergence.
#
#   2) Is the tumor-vs-stroma contrast orientation preserved or rewired?
#      For each state:
#        Gap = CLR(Tumor) - CLR(Stroma)
#      Compare Gap_Micro vs Gap_Macro by cosine/angle.
#
# SENSITIVITY
#   - unweighted M6.5 region compositions
#   - weighted 7-SE subcomposition after excluding prespecified SE5 and SE7
#     (re-closed and re-CLR transformed; NOT simple deletion of CLR columns)
#
# ANALYTICAL BOUNDARY
#   - patient is biological n (10 patients)
#   - spots/SE coordinates are never treated as independent replicates
#   - no new SE screen
#   - SE5/SE7 remain prespecified interpretive coordinates
#   - cosine, angle and Aitchison distance are standard geometric quantities,
#     not newly invented composite scores
#
# OUTPUT
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_7_tumor_stroma_ecological_coordination/
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

set.seed(20260902)

# ------------------------------------------------------------------------------
# 0. Paths and constants
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

M65_FILE <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_5_micro_macro_paired_remodeling", "tables",
  "M6_5_patient_pair_deltas.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_7_tumor_stroma_ecological_coordination"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (!file.exists(M65_FILE)) {
  stop("Missing frozen M6.5 input: ", M65_FILE)
}

SE_LEVELS <- paste0("SE", 1:9)
FOCAL_SE <- c("SE5", "SE7")
SE_EXCL_FOCAL <- setdiff(SE_LEVELS, FOCAL_SE)

CLR_EPS <- 1e-8

# ------------------------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------------------------

clr_transform <- function(p, eps = CLR_EPS) {

  p <- as.numeric(p)

  if (
    !length(p) ||
    any(!is.finite(p))
  ) {
    return(rep(NA_real_, length(p)))
  }

  p <- pmax(p, eps)
  p <- p / sum(p)

  lp <- log(p)
  lp - mean(lp)
}

vec_norm <- function(x) {

  x <- as.numeric(x)

  if (any(!is.finite(x))) {
    return(NA_real_)
  }

  sqrt(sum(x^2))
}

vec_cosine <- function(a, b) {

  a <- as.numeric(a)
  b <- as.numeric(b)

  na <- vec_norm(a)
  nb <- vec_norm(b)

  if (
    !is.finite(na) ||
    !is.finite(nb) ||
    na == 0 ||
    nb == 0
  ) {
    return(NA_real_)
  }

  out <- sum(a * b) / (na * nb)

  max(-1, min(1, out))
}

vec_angle_deg <- function(a, b) {

  c <- vec_cosine(a, b)

  if (!is.finite(c)) {
    return(NA_real_)
  }

  acos(c) * 180 / pi
}

aitchison_distance_from_clr <- function(a, b) {

  a <- as.numeric(a)
  b <- as.numeric(b)

  if (
    length(a) != length(b) ||
    any(!is.finite(a)) ||
    any(!is.finite(b))
  ) {
    return(NA_real_)
  }

  sqrt(sum((a - b)^2))
}

safe_wilcox0 <- function(x) {

  x <- as.numeric(x)
  x <- x[is.finite(x)]

  if (length(x) < 3L) {
    return(
      list(
        n = length(x),
        statistic = NA_real_,
        p = NA_real_
      )
    )
  }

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
    p = fit$p.value
  )
}

# ------------------------------------------------------------------------------
# 2. Load frozen M6.5 patient-level data
# ------------------------------------------------------------------------------

x <- fread(
  M65_FILE,
  showProgress = FALSE
)

required_cols <- c(
  "PatientID",
  "AnalysisLevel",
  "SE",
  "MicroProp",
  "MacroProp",
  "MicroCLR",
  "MacroCLR",
  "DeltaCLR_MacroMinusMicro",
  "MicroProp_unweighted",
  "MacroProp_unweighted",
  "DeltaCLR_unweighted"
)

miss <- setdiff(required_cols, names(x))

if (length(miss)) {
  stop(
    "M6.5 patient table missing columns: ",
    paste(miss, collapse = ", ")
  )
}

x[, PatientID := as.character(PatientID)]

x <- x[
  AnalysisLevel %in% c(
    "Tumor",
    "Stroma"
  ) &
    SE %in% SE_LEVELS
]

patients <- sort(unique(x$PatientID))

if (length(patients) != 10L) {
  warning(
    "Expected 10 M6.5 patient-level paired patients; found ",
    length(patients)
  )
}

# Validate complete 9-SE vectors.
audit <- x[
  ,
  .(
    nSE = uniqueN(SE)
  ),
  by = .(
    PatientID,
    AnalysisLevel
  )
]

if (any(audit$nSE != 9L)) {
  stop("At least one patient/compartment lacks a complete 9-SE vector.")
}

# ------------------------------------------------------------------------------
# 3. Coordinate-level remodeling table
# ------------------------------------------------------------------------------

coord <- dcast(
  x,
  PatientID + SE ~ AnalysisLevel,
  value.var = c(
    "MicroProp",
    "MacroProp",
    "MicroCLR",
    "MacroCLR",
    "DeltaCLR_MacroMinusMicro",
    "MicroProp_unweighted",
    "MacroProp_unweighted",
    "DeltaCLR_unweighted"
  )
)

setnames(
  coord,
  old = c(
    "DeltaCLR_MacroMinusMicro_Tumor",
    "DeltaCLR_MacroMinusMicro_Stroma"
  ),
  new = c(
    "Tumor_DeltaCLR",
    "Stroma_DeltaCLR"
  )
)

coord[
  ,
  SameDirection :=
    sign(Tumor_DeltaCLR) ==
    sign(Stroma_DeltaCLR)
]

coord[
  ,
  Prespecified :=
    SE %in% FOCAL_SE
]

# ------------------------------------------------------------------------------
# 4. Patient-level tumor–stroma geometry
# ------------------------------------------------------------------------------

patient_rows <- list()
sensitivity_rows <- list()

for (pid in patients) {

  z <- coord[
    PatientID == pid
  ]

  z[
    ,
    SE := factor(
      SE,
      levels = SE_LEVELS
    )
  ]

  setorder(z, SE)

  # Weighted 9-SE CLR state vectors from frozen M6.5.
  tumor_micro <- z$MicroCLR_Tumor
  tumor_macro <- z$MacroCLR_Tumor
  stroma_micro <- z$MicroCLR_Stroma
  stroma_macro <- z$MacroCLR_Stroma

  delta_tumor <- tumor_macro - tumor_micro
  delta_stroma <- stroma_macro - stroma_micro

  # Tumor-vs-stroma contrast vectors within state.
  gap_micro <- tumor_micro - stroma_micro
  gap_macro <- tumor_macro - stroma_macro

  d_micro <- aitchison_distance_from_clr(
    tumor_micro,
    stroma_micro
  )

  d_macro <- aitchison_distance_from_clr(
    tumor_macro,
    stroma_macro
  )

  coordination_cos <- vec_cosine(
    delta_tumor,
    delta_stroma
  )

  coordination_angle <- vec_angle_deg(
    delta_tumor,
    delta_stroma
  )

  gap_cos <- vec_cosine(
    gap_micro,
    gap_macro
  )

  gap_angle <- vec_angle_deg(
    gap_micro,
    gap_macro
  )

  patient_rows[[pid]] <- data.table(
    PatientID = pid,

    TumorStromaDistance_Micro =
      d_micro,

    TumorStromaDistance_Macro =
      d_macro,

    DeltaTumorStromaDistance_MacroMinusMicro =
      d_macro - d_micro,

    TumorRemodelingMagnitude =
      vec_norm(delta_tumor),

    StromaRemodelingMagnitude =
      vec_norm(delta_stroma),

    TumorStromaRemodelingCosine =
      coordination_cos,

    TumorStromaRemodelingAngleDegrees =
      coordination_angle,

    CompartmentContrastCosine_MicroVsMacro =
      gap_cos,

    CompartmentContrastAngleDegrees_MicroVsMacro =
      gap_angle
  )

  # ---------------------------------------------------------------------------
  # Sensitivity A: unweighted region composition
  # ---------------------------------------------------------------------------

  delta_tumor_unweighted <-
    z$DeltaCLR_unweighted_Tumor

  delta_stroma_unweighted <-
    z$DeltaCLR_unweighted_Stroma

  sensitivity_rows[[
    paste(pid, "unweighted", sep = "||")
  ]] <- data.table(
    PatientID = pid,
    SensitivityAnalysis =
      "Unweighted region composition",
    TumorStromaRemodelingCosine =
      vec_cosine(
        delta_tumor_unweighted,
        delta_stroma_unweighted
      ),
    TumorStromaRemodelingAngleDegrees =
      vec_angle_deg(
        delta_tumor_unweighted,
        delta_stroma_unweighted
      )
  )

  # ---------------------------------------------------------------------------
  # Sensitivity B: remove SE5/SE7 correctly as a 7-part subcomposition.
  # Re-close proportions and re-CLR transform before constructing vectors.
  # ---------------------------------------------------------------------------

  z7 <- z[
    as.character(SE) %in% SE_EXCL_FOCAL
  ]

  tumor_micro_7 <- clr_transform(
    z7$MicroProp_Tumor
  )

  tumor_macro_7 <- clr_transform(
    z7$MacroProp_Tumor
  )

  stroma_micro_7 <- clr_transform(
    z7$MicroProp_Stroma
  )

  stroma_macro_7 <- clr_transform(
    z7$MacroProp_Stroma
  )

  delta_tumor_7 <-
    tumor_macro_7 - tumor_micro_7

  delta_stroma_7 <-
    stroma_macro_7 - stroma_micro_7

  sensitivity_rows[[
    paste(pid, "exclude57", sep = "||")
  ]] <- data.table(
    PatientID = pid,
    SensitivityAnalysis =
      "Weighted 7-SE subcomposition excluding SE5/SE7",
    TumorStromaRemodelingCosine =
      vec_cosine(
        delta_tumor_7,
        delta_stroma_7
      ),
    TumorStromaRemodelingAngleDegrees =
      vec_angle_deg(
        delta_tumor_7,
        delta_stroma_7
      )
  )
}

patient_geometry <- rbindlist(
  patient_rows,
  use.names = TRUE,
  fill = TRUE
)

sensitivity <- rbindlist(
  sensitivity_rows,
  use.names = TRUE,
  fill = TRUE
)

# Add primary weighted result to same sensitivity table for plotting/reporting.
primary_coord <- patient_geometry[
  ,
  .(
    PatientID,
    SensitivityAnalysis =
      "Primary weighted All-9",
    TumorStromaRemodelingCosine,
    TumorStromaRemodelingAngleDegrees
  )
]

coordination_all <- rbindlist(
  list(
    primary_coord,
    sensitivity
  ),
  use.names = TRUE,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 5. SE-coordinate background summary
# ------------------------------------------------------------------------------

se_summary <- coord[
  ,
  .(
    nPatients = uniqueN(PatientID),

    MedianTumorDeltaCLR =
      median(
        Tumor_DeltaCLR,
        na.rm = TRUE
      ),

    MedianStromaDeltaCLR =
      median(
        Stroma_DeltaCLR,
        na.rm = TRUE
      ),

    SameDirectionPatients =
      sum(
        SameDirection,
        na.rm = TRUE
      ),

    OppositeDirectionPatients =
      sum(
        !SameDirection,
        na.rm = TRUE
      ),

    Prespecified =
      unique(Prespecified)
  ),
  by = SE
]

se_summary[
  ,
  DirectionConcordanceFraction :=
    SameDirectionPatients /
    nPatients
]

# No per-SE hypothesis tests: this is background decomposition only.

# ------------------------------------------------------------------------------
# 6. Formal structural tests
# ------------------------------------------------------------------------------

primary_test <- safe_wilcox0(
  patient_geometry$TumorStromaRemodelingCosine
)

distance_test <- safe_wilcox0(
  patient_geometry$DeltaTumorStromaDistance_MacroMinusMicro
)

unweighted_test <- safe_wilcox0(
  sensitivity[
    SensitivityAnalysis ==
      "Unweighted region composition",
    TumorStromaRemodelingCosine
  ]
)

exclude57_test <- safe_wilcox0(
  sensitivity[
    SensitivityAnalysis ==
      "Weighted 7-SE subcomposition excluding SE5/SE7",
    TumorStromaRemodelingCosine
  ]
)

test_summary <- data.table(
  Analysis = c(
    "Primary: weighted All-9 tumor–stroma remodeling cosine vs 0",
    "Secondary: Macro-Micro change in tumor–stroma Aitchison distance vs 0",
    "Sensitivity: unweighted All-9 tumor–stroma remodeling cosine vs 0",
    "Sensitivity: weighted 7-SE subcomposition excluding SE5/SE7 cosine vs 0"
  ),

  nPatients = c(
    primary_test$n,
    distance_test$n,
    unweighted_test$n,
    exclude57_test$n
  ),

  Median = c(
    median(
      patient_geometry$TumorStromaRemodelingCosine,
      na.rm = TRUE
    ),

    median(
      patient_geometry$DeltaTumorStromaDistance_MacroMinusMicro,
      na.rm = TRUE
    ),

    median(
      sensitivity[
        SensitivityAnalysis ==
          "Unweighted region composition",
        TumorStromaRemodelingCosine
      ],
      na.rm = TRUE
    ),

    median(
      sensitivity[
        SensitivityAnalysis ==
          "Weighted 7-SE subcomposition excluding SE5/SE7",
        TumorStromaRemodelingCosine
      ],
      na.rm = TRUE
    )
  ),

  PositivePatients = c(
    sum(
      patient_geometry$TumorStromaRemodelingCosine > 0,
      na.rm = TRUE
    ),

    sum(
      patient_geometry$DeltaTumorStromaDistance_MacroMinusMicro > 0,
      na.rm = TRUE
    ),

    sensitivity[
      SensitivityAnalysis ==
        "Unweighted region composition",
      sum(
        TumorStromaRemodelingCosine > 0,
        na.rm = TRUE
      )
    ],

    sensitivity[
      SensitivityAnalysis ==
        "Weighted 7-SE subcomposition excluding SE5/SE7",
      sum(
        TumorStromaRemodelingCosine > 0,
        na.rm = TRUE
      )
    ]
  ),

  NegativePatients = c(
    sum(
      patient_geometry$TumorStromaRemodelingCosine < 0,
      na.rm = TRUE
    ),

    sum(
      patient_geometry$DeltaTumorStromaDistance_MacroMinusMicro < 0,
      na.rm = TRUE
    ),

    sensitivity[
      SensitivityAnalysis ==
        "Unweighted region composition",
      sum(
        TumorStromaRemodelingCosine < 0,
        na.rm = TRUE
      )
    ],

    sensitivity[
      SensitivityAnalysis ==
        "Weighted 7-SE subcomposition excluding SE5/SE7",
      sum(
        TumorStromaRemodelingCosine < 0,
        na.rm = TRUE
      )
    ]
  ),

  WilcoxonStatistic = c(
    primary_test$statistic,
    distance_test$statistic,
    unweighted_test$statistic,
    exclude57_test$statistic
  ),

  WilcoxonP = c(
    primary_test$p,
    distance_test$p,
    unweighted_test$p,
    exclude57_test$p
  )
)

# ------------------------------------------------------------------------------
# 7. Save tables
# ------------------------------------------------------------------------------

fwrite(
  patient_geometry,
  file.path(
    TABLE_DIR,
    "M6_7_patient_tumor_stroma_geometry.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  coord[
    ,
    .(
      PatientID,
      SE,
      Tumor_DeltaCLR,
      Stroma_DeltaCLR,
      SameDirection,
      Prespecified
    )
  ],
  file.path(
    TABLE_DIR,
    "M6_7_SE_coordinate_remodeling.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  se_summary,
  file.path(
    TABLE_DIR,
    "M6_7_SE_coordinate_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  coordination_all,
  file.path(
    TABLE_DIR,
    "M6_7_coordination_sensitivity.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  test_summary,
  file.path(
    TABLE_DIR,
    "M6_7_structural_tests.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 8. Plot 1 — patient-level tumor–stroma remodeling coordination
# ------------------------------------------------------------------------------

plot_coord <- copy(
  coordination_all
)

plot_coord[
  ,
  PatientID := factor(
    PatientID,
    levels = patients
  )
]

plot_coord[
  ,
  SensitivityAnalysis := factor(
    SensitivityAnalysis,
    levels = c(
      "Primary weighted All-9",
      "Unweighted region composition",
      "Weighted 7-SE subcomposition excluding SE5/SE7"
    )
  )
]

p_coord <- ggplot(
  plot_coord,
  aes(
    x = PatientID,
    y = TumorStromaRemodelingCosine,
    shape = SensitivityAnalysis
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_point(
    size = 2.6,
    position = position_dodge(
      width = 0.45
    )
  ) +
  coord_cartesian(
    ylim = c(-1, 1)
  ) +
  labs(
    x = "Patient",
    y = "Cosine between Tumor and Stroma Micro→Macro ΔCLR vectors",
    shape = NULL,
    title = "Tumor and stroma undergo coordinated ecological remodeling during lesion expansion",
    subtitle = "Positive cosine indicates that the two compartments move in a shared direction through SE space."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_7_patient_tumor_stroma_coordination.png"
  ),
  p_coord,
  width = 9.0,
  height = 5.2,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_7_patient_tumor_stroma_coordination.pdf"
  ),
  p_coord,
  width = 9.0,
  height = 5.2
)

# ------------------------------------------------------------------------------
# 9. Plot 2 — tumor–stroma separation is not assumed to converge
# ------------------------------------------------------------------------------

distance_long <- melt(
  patient_geometry[
    ,
    .(
      PatientID,
      Micro =
        TumorStromaDistance_Micro,
      Macro =
        TumorStromaDistance_Macro
    )
  ],
  id.vars = "PatientID",
  variable.name = "LesionScale",
  value.name = "TumorStromaAitchisonDistance"
)

distance_long[
  ,
  LesionScale := factor(
    LesionScale,
    levels = c(
      "Micro",
      "Macro"
    )
  )
]

p_dist <- ggplot(
  distance_long,
  aes(
    x = LesionScale,
    y = TumorStromaAitchisonDistance,
    group = PatientID
  )
) +
  geom_line(
    alpha = 0.65
  ) +
  geom_point(
    size = 2.2
  ) +
  labs(
    x = NULL,
    y = "Tumor–stroma Aitchison distance",
    title = "Tumor–stroma ecological separation across lesion scale",
    subtitle = "This distinguishes coordinated movement from simple compartment convergence."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_7_tumor_stroma_distance_paired.png"
  ),
  p_dist,
  width = 5.4,
  height = 5.2,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_7_tumor_stroma_distance_paired.pdf"
  ),
  p_dist,
  width = 5.4,
  height = 5.2
)

# ------------------------------------------------------------------------------
# 10. Plot 3 — All-9 paired compartment remodeling background
# ------------------------------------------------------------------------------

heat <- rbindlist(
  list(
    coord[
      ,
      .(
        PatientID,
        Compartment = "Tumor",
        SE,
        DeltaCLR = Tumor_DeltaCLR
      )
    ],
    coord[
      ,
      .(
        PatientID,
        Compartment = "Stroma",
        SE,
        DeltaCLR = Stroma_DeltaCLR
      )
    ]
  )
)

heat[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

heat[
  ,
  Compartment := factor(
    Compartment,
    levels = c(
      "Tumor",
      "Stroma"
    )
  )
]

heat[
  ,
  RowLabel := paste(
    PatientID,
    Compartment,
    sep = " | "
  )
]

row_levels <- unlist(
  lapply(
    patients,
    function(pid) {
      c(
        paste(pid, "Tumor", sep = " | "),
        paste(pid, "Stroma", sep = " | ")
      )
    }
  )
)

heat[
  ,
  RowLabel := factor(
    RowLabel,
    levels = rev(row_levels)
  )
]

p_heat <- ggplot(
  heat,
  aes(
    x = SE,
    y = RowLabel,
    fill = DeltaCLR
  )
) +
  geom_tile() +
  scale_fill_gradient2(
    midpoint = 0,
    name = expression(Delta * "CLR\n(Macro-Micro)")
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "All-9 tumor–stroma remodeling vectors across patients",
    subtitle = "Adjacent Tumor/Stroma rows within a patient visualize coordinate-level directional concordance."
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_7_All9_tumor_stroma_deltaCLR_heatmap.png"
  ),
  p_heat,
  width = 8.8,
  height = 7.2,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_7_All9_tumor_stroma_deltaCLR_heatmap.pdf"
  ),
  p_heat,
  width = 8.8,
  height = 7.2
)

# ------------------------------------------------------------------------------
# 11. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "M6_7_tumor_stroma_ecological_coordination_report.txt"
)

con <- file(
  report_file,
  open = "wt"
)

sink(con)

cat("============================================================\n")
cat("M6.7 GSE294385 tumor–stroma ecological coordination\n")
cat("============================================================\n\n")

cat("[QUESTION]\n")
cat("Does Micro→Macro lesion expansion reorganize malignant-region and stromal-region\n")
cat("ecologies in a coordinated direction, rather than simply changing each compartment\n")
cat("independently?\n\n")

cat("[COHORT]\n")
cat("Patient-level paired cohort: ", length(patients), " patients\n", sep = "")
cat("Patient IDs: ", paste(patients, collapse = ", "), "\n")
cat("Biological n = patient; spots and SE coordinates are not independent replicates.\n\n")

cat("[PRIMARY: TUMOR–STROMA REMODELING COORDINATION]\n")
cat("For each patient:\n")
cat("  ΔTumor  = CLR(Tumor Macro)  - CLR(Tumor Micro)\n")
cat("  ΔStroma = CLR(Stroma Macro) - CLR(Stroma Micro)\n")
cat("Cosine >0 means the two compartments move in a shared direction through SE space.\n\n")

cat("Median weighted All-9 cosine: ",
    sprintf("%.6f", median(patient_geometry$TumorStromaRemodelingCosine, na.rm=TRUE)),
    "\n", sep="")
cat("Median weighted All-9 angle (degrees): ",
    sprintf("%.3f", median(patient_geometry$TumorStromaRemodelingAngleDegrees, na.rm=TRUE)),
    "\n", sep="")
cat("Positive / negative patients: ",
    sum(patient_geometry$TumorStromaRemodelingCosine > 0, na.rm=TRUE),
    " / ",
    sum(patient_geometry$TumorStromaRemodelingCosine < 0, na.rm=TRUE),
    "\n", sep="")
cat("Wilcoxon cosine vs 0: P = ",
    format(primary_test$p, digits=6),
    "\n\n", sep="")

print(
  patient_geometry[
    ,
    .(
      PatientID,
      TumorStromaRemodelingCosine,
      TumorStromaRemodelingAngleDegrees,
      TumorRemodelingMagnitude,
      StromaRemodelingMagnitude
    )
  ]
)
cat("\n")

cat("[SECONDARY: TUMOR–STROMA SEPARATION]\n")
cat("Median Micro tumor–stroma Aitchison distance: ",
    sprintf("%.6f", median(patient_geometry$TumorStromaDistance_Micro, na.rm=TRUE)),
    "\n", sep="")
cat("Median Macro tumor–stroma Aitchison distance: ",
    sprintf("%.6f", median(patient_geometry$TumorStromaDistance_Macro, na.rm=TRUE)),
    "\n", sep="")
cat("Median Macro-Micro distance change: ",
    sprintf("%.6f", median(patient_geometry$DeltaTumorStromaDistance_MacroMinusMicro, na.rm=TRUE)),
    "\n", sep="")
cat("Patients with increased / decreased separation: ",
    sum(patient_geometry$DeltaTumorStromaDistance_MacroMinusMicro > 0, na.rm=TRUE),
    " / ",
    sum(patient_geometry$DeltaTumorStromaDistance_MacroMinusMicro < 0, na.rm=TRUE),
    "\n", sep="")
cat("Wilcoxon distance change vs 0: P = ",
    format(distance_test$p, digits=6),
    "\n\n", sep="")

cat("[COMPARTMENT CONTRAST ORIENTATION]\n")
cat("Gap(state) = CLR(Tumor state) - CLR(Stroma state).\n")
cat("Median Micro-vs-Macro gap cosine: ",
    sprintf("%.6f", median(patient_geometry$CompartmentContrastCosine_MicroVsMacro, na.rm=TRUE)),
    "\n", sep="")
cat("Median Micro-vs-Macro gap angle (degrees): ",
    sprintf("%.3f", median(patient_geometry$CompartmentContrastAngleDegrees_MicroVsMacro, na.rm=TRUE)),
    "\n", sep="")
cat("This is descriptive: it asks whether the tumor-vs-stroma contrast structure is preserved\n")
cat("or substantially reoriented during lesion expansion.\n\n")

cat("[SENSITIVITY]\n")
print(
  test_summary[
    grepl("^Sensitivity", Analysis)
  ]
)
cat("\n")

cat("[ALL-9 COORDINATE BACKGROUND]\n")
cat("No per-SE significance screening is performed here.\n")
cat("SE5/SE7 remain prespecified interpretive coordinates.\n\n")
print(se_summary)
cat("\n")

cat("[INTERPRETATION BOUNDARY]\n")
cat("- A positive tumor–stroma remodeling cosine indicates coordinated ecological movement;\n")
cat("  it does not imply identical tumor and stromal compositions.\n")
cat("- Tumor–stroma Aitchison distance is analyzed separately to distinguish coordination\n")
cat("  from simple compartment convergence/divergence.\n")
cat("- Cross-sectional Micro/Macro states are lesion-scale states, not direct temporal observation.\n")
cat("- No new SE candidate selection or composite ecological score is introduced.\n\n")

cat("[OUTPUTS]\n")
cat("tables/M6_7_patient_tumor_stroma_geometry.tsv\n")
cat("tables/M6_7_SE_coordinate_remodeling.tsv\n")
cat("tables/M6_7_SE_coordinate_summary.tsv\n")
cat("tables/M6_7_coordination_sensitivity.tsv\n")
cat("tables/M6_7_structural_tests.tsv\n")
cat("plots/M6_7_patient_tumor_stroma_coordination.png/pdf\n")
cat("plots/M6_7_tumor_stroma_distance_paired.png/pdf\n")
cat("plots/M6_7_All9_tumor_stroma_deltaCLR_heatmap.png/pdf\n")

sink()
close(con)

cat("M6.7 completed.\n")
cat("Results: ", OUT_DIR, "\n", sep = "")
cat("Report:  ", report_file, "\n", sep = "")
