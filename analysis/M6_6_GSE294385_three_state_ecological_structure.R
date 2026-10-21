#!/usr/bin/env Rscript

# ==============================================================================
# M6.6 — GSE294385 Primary–Micro–Macro ecological state structure
#
# PURPOSE
#   Move beyond another round of pairwise differential testing.
#   Ask whether micrometastasis is simply an intermediate point between
#   primary CRC and established liver macrometastasis, or a distinct
#   higher-order ecological state in the existing 9-SE CLR/Aitchison space.
#
# COHORT
#   Patient-matched Primary CRC + liver Micro + liver Macro:
#   5 patients, identified from frozen M6.2 hierarchy.
#
# STATE CONSTRUCTION
#   Primary:
#     all pathology Layer3 regions beginning with
#       "Tumor cells..." or "Tumor stroma..."
#     within each primary colon section.
#     Non-neoplastic colon, necrosis, Other, LVI and PNI are excluded.
#
#   Micro:
#     liver micrometastasis tumor + stroma
#
#   Macro:
#     liver macrometastasis tumor + stroma
#
#   Region pooling within a section:
#     InferNCells-weighted official SpatialEcoTyper fractions
#     -> exclude NonSE
#     -> renormalize SE1-SE9
#
#   Multiple sections from one patient:
#     each section is first converted to CLR coordinates;
#     section CLR vectors are averaged equally within patient.
#     The patient-level SE composition is the Aitchison center
#     (inverse CLR of the mean CLR).
#
# ANALYSIS
#   No formal 3-group significance screen is used (n=5).
#   The analysis is structural/geometric:
#     1) patient-matched Primary -> Micro -> Macro trajectories in CLR space
#     2) Aitchison distances among the three states
#     3) angle between Primary->Micro and Micro->Macro transition vectors
#     4) perpendicular distance of Micro from the direct Primary--Macro line
#     5) All-9 transition vectors as background
#     6) prespecified SE5/SE7 trajectories for interpretation
#
# INTERPRETATION
#   - angle <90°: two transition vectors broadly point in the same direction
#   - angle >90°: the second transition reverses part of the first transition
#   - Micro-to-line distance near 0: Micro lies close to the direct
#     Primary--Macro path
#   - larger Micro-to-line distance: Micro occupies an off-axis ecological state
#
#   These are standard geometric quantities in CLR/Aitchison space, not a new
#   composite score/index.
#
# OUTPUT
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_6_three_state_ecological_structure/
#       tables/
#       plots/
#       reports/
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

STD_ROOT <- file.path(
  BASE, "data", "standardized", "02_MicroMacro",
  "GSE294385_CRC_MicroMacro_Visium"
)

HIERARCHY_FILE <- file.path(
  STD_ROOT, "metadata",
  "M6_2_sample_hierarchy.tsv"
)

REGION_FILE <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_4_SE_recovery_landscape", "tables",
  "M6_4_Layer3_region_SE_summary.tsv"
)

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_6_three_state_ecological_structure"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

for (f in c(HIERARCHY_FILE, REGION_FILE)) {
  if (!file.exists(f)) stop("Missing input: ", f)
}

# ------------------------------------------------------------------------------
# 1. Fixed definitions
# ------------------------------------------------------------------------------

SE_LEVELS <- paste0("SE", 1:9)
FOCAL_SE <- c("SE5", "SE7")

OFFICIAL_COLS <- paste0(
  "OfficialW_",
  c("NonSE", SE_LEVELS)
)

MICRO_LABELS <- c(
  "Liver micrometastasis tumor",
  "Liver micrometastasis stroma"
)

MACRO_LABELS <- c(
  "Liver macrometastasis tumor",
  "Liver macrometastasis stroma"
)

CLR_EPS <- 1e-8

# ------------------------------------------------------------------------------
# 2. Load frozen data
# ------------------------------------------------------------------------------

hier <- fread(
  HIERARCHY_FILE,
  showProgress = FALSE
)

reg <- fread(
  REGION_FILE,
  showProgress = FALSE
)

required_hier <- c(
  "SampleID", "PatientID",
  "Organ", "SectionMicroMacroClass"
)

required_reg <- c(
  "SampleID", "PatientID", "Organ",
  "Layer3", "nSpots", "SumInferredNCells",
  OFFICIAL_COLS
)

for (x in list(
  list(dt=hier, req=required_hier, nm="M6.2 hierarchy"),
  list(dt=reg, req=required_reg, nm="M6.4 Layer3 region summary")
)) {
  miss <- setdiff(x$req, names(x$dt))
  if (length(miss)) {
    stop(
      x$nm, " missing columns: ",
      paste(miss, collapse=", ")
    )
  }
}

# PatientID as character avoids accidental ordering assumptions.
hier[, PatientID := as.character(PatientID)]
reg[, PatientID := as.character(PatientID)]

# ------------------------------------------------------------------------------
# 3. Identify the patient-matched three-state cohort
# ------------------------------------------------------------------------------

primary_patients <- unique(
  hier[
    Organ == "Colon",
    PatientID
  ]
)

micro_patients <- unique(
  hier[
    Organ == "Liver" &
      grepl(
        "micrometastasis tumor",
        ifelse(is.na(Layer3_observed), "", Layer3_observed),
        ignore.case = TRUE
      ),
    PatientID
  ]
)

macro_patients <- unique(
  hier[
    Organ == "Liver" &
      grepl(
        "macrometastasis tumor",
        ifelse(is.na(Layer3_observed), "", Layer3_observed),
        ignore.case = TRUE
      ),
    PatientID
  ]
)

triple_patients <- sort(
  Reduce(
    intersect,
    list(
      primary_patients,
      micro_patients,
      macro_patients
    )
  )
)

if (length(triple_patients) != 5L) {
  warning(
    "Expected 5 patient-matched Primary+LiverMicro+LiverMacro patients; found ",
    length(triple_patients)
  )
}

# For Micro/Macro state construction, retain only sections that contain BOTH.
# This preserves direct continuity with the paired M6.5 cohort.
paired_liver <- hier[
  PatientID %in% triple_patients &
    Organ == "Liver" &
    SectionMicroMacroClass == "Micro+Macro"
]

triple_with_paired <- unique(paired_liver$PatientID)

if (!setequal(triple_patients, triple_with_paired)) {
  missing_pid <- setdiff(
    triple_patients,
    triple_with_paired
  )

  stop(
    "The following triple-state patient(s) lack a liver Micro+Macro paired section: ",
    paste(missing_pid, collapse=", ")
  )
}

# ------------------------------------------------------------------------------
# 4. Helpers
# ------------------------------------------------------------------------------

clr_transform <- function(p, eps = CLR_EPS) {

  p <- as.numeric(p)

  if (length(p) != length(SE_LEVELS)) {
    stop("CLR input must contain SE1-SE9.")
  }

  if (any(!is.finite(p))) {
    stop("Non-finite SE composition.")
  }

  p <- pmax(p, eps)
  p <- p / sum(p)

  lp <- log(p)
  lp - mean(lp)
}

inverse_clr <- function(z) {

  z <- as.numeric(z)

  ez <- exp(z - max(z))
  ez / sum(ez)
}

aitchison_distance <- function(z1, z2) {
  sqrt(
    sum(
      (as.numeric(z1) - as.numeric(z2))^2
    )
  )
}

vector_angle_deg <- function(a, b) {

  a <- as.numeric(a)
  b <- as.numeric(b)

  na <- sqrt(sum(a^2))
  nb <- sqrt(sum(b^2))

  if (
    !is.finite(na) ||
      !is.finite(nb) ||
      na == 0 ||
      nb == 0
  ) {
    return(NA_real_)
  }

  cosv <- sum(a * b) / (na * nb)
  cosv <- max(-1, min(1, cosv))

  acos(cosv) * 180 / pi
}

vector_cosine <- function(a, b) {

  a <- as.numeric(a)
  b <- as.numeric(b)

  na <- sqrt(sum(a^2))
  nb <- sqrt(sum(b^2))

  if (
    !is.finite(na) ||
      !is.finite(nb) ||
      na == 0 ||
      nb == 0
  ) {
    return(NA_real_)
  }

  sum(a * b) / (na * nb)
}

pool_regions_to_section <- function(x) {

  if (!nrow(x)) {
    stop("No regions supplied for section state construction.")
  }

  w <- as.numeric(
    x$SumInferredNCells
  )

  if (
    any(!is.finite(w)) ||
      any(w < 0) ||
      sum(w) <= 0
  ) {
    stop("Invalid InferNCells weights.")
  }

  comp <- as.matrix(
    x[, ..OFFICIAL_COLS]
  )

  pooled <- colSums(
    comp * w
  ) / sum(w)

  names(pooled) <- sub(
    "^OfficialW_",
    "",
    OFFICIAL_COLS
  )

  pooled <- pooled / sum(pooled)

  seonly <- pooled[SE_LEVELS]

  if (
    any(!is.finite(seonly)) ||
      sum(seonly) <= 0
  ) {
    stop("Invalid pooled SE-only composition.")
  }

  seonly <- seonly / sum(seonly)

  list(
    composition = seonly,
    clr = clr_transform(seonly),
    nSpots = sum(x$nSpots),
    SumInferredNCells = sum(w)
  )
}

# ------------------------------------------------------------------------------
# 5. Construct section-level Primary / Micro / Macro states
# ------------------------------------------------------------------------------

section_state_rows <- list()

for (pid in triple_patients) {

  # ---------------------------------------------------------------------------
  # 5a. Primary CRC sections
  # ---------------------------------------------------------------------------

  primary_sections <- hier[
    PatientID == pid &
      Organ == "Colon",
    SampleID
  ]

  for (sid in primary_sections) {

    x <- reg[
      SampleID == sid &
        (
          grepl(
            "^Tumor cells",
            Layer3
          ) |
          grepl(
            "^Tumor stroma",
            Layer3
          )
        )
    ]

    if (!nrow(x)) {
      stop(
        "No primary tumor/tumor-stroma Layer3 regions for ",
        sid
      )
    }

    st <- pool_regions_to_section(x)

    row <- data.table(
      PatientID = pid,
      SampleID = sid,
      State = "Primary",
      nSpots = st$nSpots,
      SumInferredNCells = st$SumInferredNCells
    )

    for (j in seq_along(SE_LEVELS)) {
      se <- SE_LEVELS[[j]]
      row[[paste0("Prop_", se)]] <-
        st$composition[[j]]
      row[[paste0("CLR_", se)]] <-
        st$clr[[j]]
    }

    section_state_rows[[
      paste(pid, sid, "Primary", sep="||")
    ]] <- row
  }

  # ---------------------------------------------------------------------------
  # 5b. Paired liver sections: Micro / Macro
  # ---------------------------------------------------------------------------

  liver_sections <- paired_liver[
    PatientID == pid,
    SampleID
  ]

  for (sid in liver_sections) {

    for (state in c("Micro", "Macro")) {

      labels <- if (state == "Micro") {
        MICRO_LABELS
      } else {
        MACRO_LABELS
      }

      x <- reg[
        SampleID == sid &
          Layer3 %in% labels
      ]

      if (!nrow(x)) {
        stop(
          sid, " lacks ", state,
          " tumor+stroma regions."
        )
      }

      st <- pool_regions_to_section(x)

      row <- data.table(
        PatientID = pid,
        SampleID = sid,
        State = state,
        nSpots = st$nSpots,
        SumInferredNCells = st$SumInferredNCells
      )

      for (j in seq_along(SE_LEVELS)) {
        se <- SE_LEVELS[[j]]
        row[[paste0("Prop_", se)]] <-
          st$composition[[j]]
        row[[paste0("CLR_", se)]] <-
          st$clr[[j]]
      }

      section_state_rows[[
        paste(pid, sid, state, sep="||")
      ]] <- row
    }
  }
}

section_states <- rbindlist(
  section_state_rows,
  use.names = TRUE,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 6. Patient-level state = equal Aitchison average across sections
# ------------------------------------------------------------------------------

clr_cols <- paste0(
  "CLR_",
  SE_LEVELS
)

patient_state_rows <- list()

for (pid in triple_patients) {

  for (state in c(
    "Primary",
    "Micro",
    "Macro"
  )) {

    x <- section_states[
      PatientID == pid &
        State == state
    ]

    if (!nrow(x)) {
      stop(
        "Missing ", state,
        " state for patient ", pid
      )
    }

    z <- colMeans(
      as.matrix(
        x[, ..clr_cols]
      )
    )

    p <- inverse_clr(z)

    row <- data.table(
      PatientID = pid,
      State = state,
      nSections = uniqueN(x$SampleID),
      SectionIDs = paste(
        sort(unique(x$SampleID)),
        collapse = ";"
      ),
      nSpots_total = sum(x$nSpots)
    )

    for (j in seq_along(SE_LEVELS)) {
      se <- SE_LEVELS[[j]]

      row[[paste0("Prop_", se)]] <-
        p[[j]]

      row[[paste0("CLR_", se)]] <-
        z[[j]]
    }

    patient_state_rows[[
      paste(pid, state, sep="||")
    ]] <- row
  }
}

patient_states <- rbindlist(
  patient_state_rows,
  use.names = TRUE,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 7. Geometry of Primary -> Micro -> Macro
# ------------------------------------------------------------------------------

geometry_rows <- list()
transition_rows <- list()

for (pid in triple_patients) {

  p_row <- patient_states[
    PatientID == pid &
      State == "Primary"
  ]

  mi_row <- patient_states[
    PatientID == pid &
      State == "Micro"
  ]

  ma_row <- patient_states[
    PatientID == pid &
      State == "Macro"
  ]

  zP <- as.numeric(
    p_row[, ..clr_cols]
  )

  zMi <- as.numeric(
    mi_row[, ..clr_cols]
  )

  zMa <- as.numeric(
    ma_row[, ..clr_cols]
  )

  v_PM <- zMi - zP
  v_MM <- zMa - zMi
  v_direct <- zMa - zP

  d_P_Mi <- aitchison_distance(
    zP,
    zMi
  )

  d_Mi_Ma <- aitchison_distance(
    zMi,
    zMa
  )

  d_P_Ma <- aitchison_distance(
    zP,
    zMa
  )

  angle <- vector_angle_deg(
    v_PM,
    v_MM
  )

  cosine <- vector_cosine(
    v_PM,
    v_MM
  )

  direct_norm2 <- sum(
    v_direct^2
  )

  projection_t <- if (
    is.finite(direct_norm2) &&
      direct_norm2 > 0
  ) {
    sum(
      (zMi - zP) *
        v_direct
    ) / direct_norm2
  } else {
    NA_real_
  }

  z_proj <- if (
    is.finite(projection_t)
  ) {
    zP + projection_t * v_direct
  } else {
    rep(
      NA_real_,
      length(zP)
    )
  }

  micro_line_distance <- if (
    all(is.finite(z_proj))
  ) {
    aitchison_distance(
      zMi,
      z_proj
    )
  } else {
    NA_real_
  }

  geometry_rows[[pid]] <- data.table(
    PatientID = pid,
    d_Primary_Micro = d_P_Mi,
    d_Micro_Macro = d_Mi_Ma,
    d_Primary_Macro = d_P_Ma,
    TransitionVectorCosine =
      cosine,
    TransitionAngleDegrees =
      angle,
    MicroProjectionOnPrimaryMacroLine =
      projection_t,
    MicroDistanceToPrimaryMacroLine =
      micro_line_distance
  )

  for (j in seq_along(SE_LEVELS)) {

    se <- SE_LEVELS[[j]]

    transition_rows[[
      paste(pid, se, sep="||")
    ]] <- data.table(
      PatientID = pid,
      SE = se,
      DeltaCLR_PrimaryToMicro =
        v_PM[[j]],
      DeltaCLR_MicroToMacro =
        v_MM[[j]],
      DeltaCLR_PrimaryToMacro =
        v_direct[[j]],
      SignReversalBetweenTransitions =
        sign(v_PM[[j]]) !=
        sign(v_MM[[j]])
    )
  }
}

geometry <- rbindlist(
  geometry_rows,
  use.names = TRUE,
  fill = TRUE
)

transition_vectors <- rbindlist(
  transition_rows,
  use.names = TRUE,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 8. Prespecified SE5/SE7 three-state summary
# ------------------------------------------------------------------------------

focal_long <- melt(
  patient_states[
    ,
    c(
      "PatientID",
      "State",
      paste0("Prop_", FOCAL_SE),
      paste0("CLR_", FOCAL_SE)
    ),
    with = FALSE
  ],
  id.vars = c(
    "PatientID",
    "State"
  ),
  measure.vars = patterns(
    Prop = "^Prop_",
    CLR = "^CLR_"
  ),
  variable.name = "SE"
)

# data.table patterns() returns SE index; restore names.
focal_long[
  ,
  SE := FOCAL_SE[
    as.integer(SE)
  ]
]

focal_summary <- focal_long[
  ,
  .(
    MedianProp = median(
      Prop,
      na.rm = TRUE
    ),
    MedianCLR = median(
      CLR,
      na.rm = TRUE
    )
  ),
  by = .(
    State,
    SE
  )
]

# ------------------------------------------------------------------------------
# 9. Save compact result tables
# ------------------------------------------------------------------------------

fwrite(
  section_states,
  file.path(
    TABLE_DIR,
    "M6_6_section_state_SE.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  patient_states,
  file.path(
    TABLE_DIR,
    "M6_6_patient_three_state_SE.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  geometry,
  file.path(
    TABLE_DIR,
    "M6_6_three_state_geometry.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  transition_vectors,
  file.path(
    TABLE_DIR,
    "M6_6_All9_transition_vectors.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  focal_summary,
  file.path(
    TABLE_DIR,
    "M6_6_SE5_SE7_three_state_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 10. Plot 1 — CLR-PCA patient trajectories
# ------------------------------------------------------------------------------

clr_mat <- as.matrix(
  patient_states[
    ,
    ..clr_cols
  ]
)

rownames(clr_mat) <- paste(
  patient_states$PatientID,
  patient_states$State,
  sep = "_"
)

pca <- prcomp(
  clr_mat,
  center = TRUE,
  scale. = FALSE
)

pca_var <- (
  pca$sdev^2 /
    sum(pca$sdev^2)
)

pca_dt <- data.table(
  PatientID = patient_states$PatientID,
  State = patient_states$State,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
)

pca_dt[
  ,
  State := factor(
    State,
    levels = c(
      "Primary",
      "Micro",
      "Macro"
    )
  )
]

setorder(
  pca_dt,
  PatientID,
  State
)

p_pca <- ggplot(
  pca_dt,
  aes(
    x = PC1,
    y = PC2,
    group = PatientID
  )
) +
  geom_path(
    arrow = arrow(
      length = unit(
        0.12,
        "inches"
      ),
      type = "closed"
    ),
    alpha = 0.65
  ) +
  geom_point(
    aes(shape = State),
    size = 3
  ) +
  geom_text(
    aes(label = PatientID),
    nudge_y = 0.08,
    size = 3
  ) +
  labs(
    x = paste0(
      "PC1 (",
      sprintf(
        "%.1f",
        100 * pca_var[[1]]
      ),
      "%)"
    ),
    y = paste0(
      "PC2 (",
      sprintf(
        "%.1f",
        100 * pca_var[[2]]
      ),
      "%)"
    ),
    title = "Patient-matched Primary–Micro–Macro trajectories in 9-SE CLR space",
    subtitle = "Arrows connect cross-sectional ecological states within each patient."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_CLR_PCA_patient_trajectories.png"
  ),
  p_pca,
  width = 8.0,
  height = 6.2,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_CLR_PCA_patient_trajectories.pdf"
  ),
  p_pca,
  width = 8.0,
  height = 6.2
)

# ------------------------------------------------------------------------------
# 11. Plot 2 — All-9 two-step transition vectors
# ------------------------------------------------------------------------------

trans_plot <- melt(
  transition_vectors,
  id.vars = c(
    "PatientID",
    "SE"
  ),
  measure.vars = c(
    "DeltaCLR_PrimaryToMicro",
    "DeltaCLR_MicroToMacro"
  ),
  variable.name = "Transition",
  value.name = "DeltaCLR"
)

trans_plot[
  ,
  Transition := factor(
    Transition,
    levels = c(
      "DeltaCLR_PrimaryToMicro",
      "DeltaCLR_MicroToMacro"
    ),
    labels = c(
      "Primary→Micro",
      "Micro→Macro"
    )
  )
]

trans_plot[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

p_heat <- ggplot(
  trans_plot,
  aes(
    x = SE,
    y = interaction(
      PatientID,
      Transition,
      sep = " | "
    ),
    fill = DeltaCLR
  )
) +
  geom_tile() +
  scale_fill_gradient2(
    midpoint = 0,
    name = expression(Delta * "CLR")
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "All-9 SE transition vectors across the two lesion-establishment steps",
    subtitle = "Opposite signs across the two transitions indicate non-monotonic remodeling."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_All9_two_step_transition_heatmap.png"
  ),
  p_heat,
  width = 9.0,
  height = 7.4,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_All9_two_step_transition_heatmap.pdf"
  ),
  p_heat,
  width = 9.0,
  height = 7.4
)

# ------------------------------------------------------------------------------
# 12. Plot 3 — SE5 / SE7 three-state patient trajectories
# ------------------------------------------------------------------------------

focal_plot <- focal_long[
  SE %in% FOCAL_SE
]

focal_plot[
  ,
  State := factor(
    State,
    levels = c(
      "Primary",
      "Micro",
      "Macro"
    )
  )
]

focal_plot[
  ,
  SE := factor(
    SE,
    levels = FOCAL_SE
  )
]

p_focal <- ggplot(
  focal_plot,
  aes(
    x = State,
    y = Prop,
    group = PatientID
  )
) +
  geom_line(
    alpha = 0.65
  ) +
  geom_point(
    size = 2.1
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = "Patient-level SE-only composition",
    title = "Prespecified SE5 and SE7 across Primary–Micro–Macro ecological states"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_SE5_SE7_three_state_trajectories.png"
  ),
  p_focal,
  width = 7.8,
  height = 4.8,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_SE5_SE7_three_state_trajectories.pdf"
  ),
  p_focal,
  width = 7.8,
  height = 4.8
)

# ------------------------------------------------------------------------------
# 13. Plot 4 — standard geometric quantities
# ------------------------------------------------------------------------------

geom_plot <- melt(
  geometry,
  id.vars = "PatientID",
  measure.vars = c(
    "d_Primary_Micro",
    "d_Micro_Macro",
    "d_Primary_Macro",
    "MicroDistanceToPrimaryMacroLine"
  ),
  variable.name = "Geometry",
  value.name = "AitchisonDistance"
)

geom_plot[
  ,
  Geometry := factor(
    Geometry,
    levels = c(
      "d_Primary_Micro",
      "d_Micro_Macro",
      "d_Primary_Macro",
      "MicroDistanceToPrimaryMacroLine"
    ),
    labels = c(
      "Primary–Micro",
      "Micro–Macro",
      "Primary–Macro",
      "Micro→Primary–Macro line"
    )
  )
]

p_geom <- ggplot(
  geom_plot,
  aes(
    x = Geometry,
    y = AitchisonDistance,
    group = PatientID
  )
) +
  geom_line(
    alpha = 0.55
  ) +
  geom_point(
    size = 2.2
  ) +
  labs(
    x = NULL,
    y = "Aitchison distance",
    title = "Patient-level geometry of the three ecological states"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(
      angle = 25,
      hjust = 1
    )
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_three_state_geometry.png"
  ),
  p_geom,
  width = 8.0,
  height = 5.2,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_three_state_geometry.pdf"
  ),
  p_geom,
  width = 8.0,
  height = 5.2
)

# ------------------------------------------------------------------------------
# 14. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "M6_6_three_state_ecological_structure_report.txt"
)

# Focal transition direction counts.
focal_transition <- transition_vectors[
  SE %in% FOCAL_SE
]

focal_direction_summary <- focal_transition[
  ,
  .(
    nPatients = .N,
    PrimaryToMicro_Positive =
      sum(
        DeltaCLR_PrimaryToMicro > 0
      ),
    PrimaryToMicro_Negative =
      sum(
        DeltaCLR_PrimaryToMicro < 0
      ),
    MicroToMacro_Positive =
      sum(
        DeltaCLR_MicroToMacro > 0
      ),
    MicroToMacro_Negative =
      sum(
        DeltaCLR_MicroToMacro < 0
      ),
    SignReversalPatients =
      sum(
        SignReversalBetweenTransitions
      ),
    MedianDeltaCLR_PrimaryToMicro =
      median(
        DeltaCLR_PrimaryToMicro
      ),
    MedianDeltaCLR_MicroToMacro =
      median(
        DeltaCLR_MicroToMacro
      )
  ),
  by = SE
]

con <- file(
  report_file,
  open = "wt"
)

sink(con)

cat("============================================================\n")
cat("M6.6 GSE294385 Primary–Micro–Macro ecological state structure\n")
cat("============================================================\n\n")

cat("[QUESTION]\n")
cat("Is micrometastasis a simple intermediate state between primary CRC and\n")
cat("established liver macrometastasis, or an off-axis ecological state during\n")
cat("metastatic establishment?\n\n")

cat("[COHORT]\n")
cat("Patient-matched triple-state patients: ",
    length(triple_patients), "\n", sep="")
cat("Patient IDs: ",
    paste(triple_patients, collapse=", "), "\n", sep="")
cat("Primary CRC sections represented: ",
    section_states[State=="Primary", uniqueN(SampleID)], "\n", sep="")
cat("Paired liver Micro+Macro sections represented: ",
    section_states[State=="Micro", uniqueN(SampleID)], "\n\n", sep="")

cat("[STATE CONSTRUCTION]\n")
cat("Primary state = pathology-defined primary tumor-cell + tumor-stroma regions only.\n")
cat("Micro/Macro states = tumor + stroma from the same paired liver Micro+Macro sections.\n")
cat("Within section: InferNCells-weighted official fractions -> SE-only renormalization.\n")
cat("Within patient: section CLR vectors averaged equally (Aitchison center).\n\n")

cat("[THREE-STATE GEOMETRY]\n")
print(
  geometry,
  row.names = FALSE
)
cat("\n")

cat("Interpretation:\n")
cat("- TransitionAngleDegrees <90 indicates broadly aligned Primary->Micro and Micro->Macro vectors.\n")
cat("- >90 indicates that Micro->Macro reverses part of the Primary->Micro ecological shift.\n")
cat("- MicroDistanceToPrimaryMacroLine quantifies how far the Micro state lies from the direct\n")
cat("  Primary--Macro line in standard CLR/Aitchison geometry.\n\n")

cat("[PRESPECIFIED SE5 / SE7 TRANSITION DIRECTIONS]\n")
print(
  focal_direction_summary,
  row.names = FALSE
)
cat("\n")

cat("[SE5 / SE7 STATE MEDIANS]\n")
print(
  focal_summary,
  row.names = FALSE
)
cat("\n")

cat("[ANALYTICAL BOUNDARY]\n")
cat("- n=5 is used for patient-matched structural evidence, not a 9-SE significance screen.\n")
cat("- Primary->Micro->Macro represents cross-sectional ecological states, not a directly observed\n")
cat("  temporal lineage or proof of clonal ancestry.\n")
cat("- The analysis does not assume that Micro must lie between Primary and Macro.\n")
cat("- SE5/SE7 are interpreted because they were fixed upstream; All-9 vectors provide background.\n")
cat("- No new composite ecological score or candidate-selection step is introduced.\n\n")

cat("[OUTPUTS]\n")
cat("tables/M6_6_section_state_SE.tsv\n")
cat("tables/M6_6_patient_three_state_SE.tsv\n")
cat("tables/M6_6_three_state_geometry.tsv\n")
cat("tables/M6_6_All9_transition_vectors.tsv\n")
cat("tables/M6_6_SE5_SE7_three_state_summary.tsv\n")
cat("plots/M6_6_CLR_PCA_patient_trajectories.png/pdf\n")
cat("plots/M6_6_All9_two_step_transition_heatmap.png/pdf\n")
cat("plots/M6_6_SE5_SE7_three_state_trajectories.png/pdf\n")
cat("plots/M6_6_three_state_geometry.png/pdf\n\n")

cat("[NEXT]\n")
cat("If Micro consistently deviates from the direct Primary--Macro path and the two transition\n")
cat("vectors are non-aligned/reversing, the next step should ask how the multicellular ecological\n")
cat("relationship between malignant and stromal compartments is reorganized from Micro to Macro.\n")
cat("If Micro instead lies near the direct path, the second layer should be interpreted as a more\n")
cat("continuous lesion-scale ecological progression.\n")

sink()
close(con)

cat("M6.6 completed.\n")
cat("Results: ", OUT_DIR, "\n", sep="")
cat("Report:  ", report_file, "\n", sep="")
