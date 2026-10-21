#!/usr/bin/env Rscript

# ==============================================================================
# M6.6 — GSE294385 pathology-defined host↔lesion spatial organization
#
# PURPOSE
#   After M6.5 established patient-level micro→macro compositional remodeling,
#   M6.6 asks whether the SPATIAL ORGANIZATION of the same SE landscape changes
#   with lesion scale.
#
# CORE PRINCIPLE
#   The spatial axis is defined independently from SE values.
#   It uses only:
#     - author pathology labels (Layer2/Layer3)
#     - Visium hex-grid coordinates
#
#   This directly parallels the independent host→lesion logic used in M5,
#   while adapting it to the micro/macro pathology available in GSE294385.
#
# ANALYSIS DOMAIN
#   Primary cohort = 12 liver sections containing BOTH micro and macro lesions
#                    from 10 patients.
#
# FOR EACH SECTION, BUILD TWO INDEPENDENT AXES
#   Micro axis:
#     host = Layer2 "Non-neoplastic liver"
#     lesion = micro tumor + micro stroma
#
#   Macro axis:
#     host = Layer2 "Non-neoplastic liver"
#     lesion = macro tumor + macro stroma
#
# VISIUM GRAPH
#   Exact hex-grid adjacency from array_row / array_col:
#     (0, ±2), (±1, ±1)
#
# SIGNED BOUNDARY DISTANCE
#   Host boundary ring   = -1
#   deeper host          = -2, -3, ...
#   Lesion boundary ring = +1
#   deeper lesion        = +2, +3, ...
#
#   No SE is used to define the boundary or the distance.
#   Multiple disconnected foci are allowed; no artificial FocusID is created.
#
# SECTION-LEVEL SPATIAL METRICS (same interpretation as M5)
#   1) rho_side:
#      Spearman(raw signed shell distance, shell-level SE abundance)
#      >0 = lesion-side preference
#      <0 = host-side preference
#
#   2) rho_interface:
#      Spearman(abs(raw signed shell distance), shell-level SE abundance)
#      <0 = interface enrichment
#      >0 = abundance increases away from interface
#
# INFERENCE
#   - metrics computed per section first
#   - multiple sections from the same patient are averaged equally
#   - patient is the biological n
#   - primary focus remains prespecified SE5 / SE7
#   - All-9 remains background; no new SE selection
#
# OUTPUT
#   ./SE_metastasis/results/02_MicroMacro/GSE294385/
#     M6_6_spatial_organization/
#
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

set.seed(20260902)

# ------------------------------------------------------------------------------
# 0. Paths and fixed settings
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

STD_ROOT <- file.path(
  BASE, "data", "standardized", "02_MicroMacro",
  "GSE294385_CRC_MicroMacro_Visium"
)

SPOT_META_FILE <- file.path(
  STD_ROOT, "metadata",
  "M6_1_spot_metadata_after_qc.tsv.gz"
)

HIERARCHY_FILE <- file.path(
  STD_ROOT, "metadata",
  "M6_2_sample_hierarchy.tsv"
)

COORD_FILE <- file.path(
  STD_ROOT, "metadata",
  "M6_3_spatial_coordinates.tsv.gz"
)

M64_OBJ_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_4_SE_recovery_landscape", "objects"
)

OUT_DIR <- file.path(
  BASE, "results", "02_MicroMacro", "GSE294385",
  "M6_6_spatial_organization"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
PLOT_DIR   <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(TABLE_DIR, PLOT_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

for (f in c(SPOT_META_FILE, HIERARCHY_FILE, COORD_FILE)) {
  if (!file.exists(f)) stop("Missing input: ", f)
}

SE_LEVELS <- paste0("SE", 1:9)
FOCAL_SE <- c("SE5", "SE7")

HOST_LAYER2 <- "Non-neoplastic liver"

MICRO_LABELS <- c(
  "Liver micrometastasis tumor",
  "Liver micrometastasis stroma"
)

MACRO_LABELS <- c(
  "Liver macrometastasis tumor",
  "Liver macrometastasis stroma"
)

# Minimal spatial eligibility.
MIN_BOUNDARY_HOST_SPOTS <- 3L
MIN_BOUNDARY_LESION_SPOTS <- 3L
MIN_SPOTS_PER_SHELL <- 3L
MIN_HOST_SHELLS_FOR_METRIC <- 2L
MIN_LESION_SHELLS_FOR_METRIC <- 2L

# Display only; raw distances remain primary for metrics.
DISPLAY_CAP <- 4L

# ------------------------------------------------------------------------------
# 1. Load frozen metadata
# ------------------------------------------------------------------------------

spot_meta <- fread(SPOT_META_FILE, showProgress = FALSE)
hier <- fread(HIERARCHY_FILE, showProgress = FALSE)
coords <- fread(COORD_FILE, showProgress = FALSE)

required_spot <- c(
  "CompositeBarcode", "SampleID",
  "Layer1", "Layer2", "Layer3"
)

required_hier <- c(
  "SampleID", "PatientID",
  "Organ", "SectionMicroMacroClass"
)

required_coord <- c(
  "CompositeBarcode", "SampleID",
  "array_row", "array_col"
)

for (x in list(
  list(dt=spot_meta, req=required_spot, nm="M6.1 spot metadata"),
  list(dt=hier, req=required_hier, nm="M6.2 hierarchy"),
  list(dt=coords, req=required_coord, nm="M6.3 coordinates")
)) {
  miss <- setdiff(x$req, names(x$dt))
  if (length(miss)) {
    stop(
      x$nm, " missing columns: ",
      paste(miss, collapse=", ")
    )
  }
}

paired_hier <- hier[
  Organ == "Liver" &
    SectionMicroMacroClass == "Micro+Macro"
]

paired_samples <- paired_hier$SampleID

if (length(paired_samples) != 12L) {
  warning(
    "Expected 12 paired liver Micro+Macro sections; found ",
    length(paired_samples)
  )
}

if (uniqueN(paired_hier$PatientID) != 10L) {
  warning(
    "Expected 10 patients; found ",
    uniqueN(paired_hier$PatientID)
  )
}

# ------------------------------------------------------------------------------
# 2. Hex graph helpers
# ------------------------------------------------------------------------------

build_hex_graph <- function(dt) {

  n <- nrow(dt)

  if (!n) stop("Empty coordinate table.")

  rr <- as.integer(dt$array_row)
  cc <- as.integer(dt$array_col)

  if (anyNA(rr) || anyNA(cc)) {
    stop("array_row / array_col contain NA.")
  }

  key <- paste(rr, cc, sep = "_")

  if (anyDuplicated(key)) {
    stop("Duplicate array_row/array_col coordinate detected.")
  }

  # Only 3 forward offsets are needed to generate each undirected edge once.
  offsets <- matrix(
    c(
       0,  2,
       1,  1,
       1, -1
    ),
    ncol = 2,
    byrow = TRUE
  )

  e1 <- integer(0)
  e2 <- integer(0)

  for (k in seq_len(nrow(offsets))) {

    target_key <- paste(
      rr + offsets[k, 1],
      cc + offsets[k, 2],
      sep = "_"
    )

    j <- match(target_key, key)
    i <- which(!is.na(j))

    if (length(i)) {
      e1 <- c(e1, i)
      e2 <- c(e2, j[i])
    }
  }

  # Adjacency list for multi-source BFS.
  from <- c(e1, e2)
  to   <- c(e2, e1)

  sp <- split(to, from)

  adj <- vector("list", n)

  if (length(sp)) {
    idx <- as.integer(names(sp))
    adj[idx] <- sp
  }

  list(
    n = n,
    e1 = e1,
    e2 = e2,
    adj = adj
  )
}

multi_source_bfs <- function(adj, allowed, seeds) {

  n <- length(adj)

  allowed <- as.logical(allowed)
  seeds <- unique(as.integer(seeds))

  seeds <- seeds[
    seeds >= 1L &
      seeds <= n &
      allowed[seeds]
  ]

  dist <- rep(NA_integer_, n)

  if (!length(seeds)) return(dist)

  queue <- integer(sum(allowed))
  head <- 1L
  tail <- length(seeds)

  queue[seq_len(tail)] <- seeds
  dist[seeds] <- 0L

  while (head <= tail) {

    v <- queue[[head]]
    head <- head + 1L

    nb <- adj[[v]]

    if (!length(nb)) next

    nb <- nb[
      allowed[nb] &
        is.na(dist[nb])
    ]

    if (!length(nb)) next

    dist[nb] <- dist[[v]] + 1L

    k <- length(nb)

    queue[
      (tail + 1L):(tail + k)
    ] <- nb

    tail <- tail + k
  }

  dist
}

find_cross_boundary <- function(
  e1, e2,
  host_mask,
  lesion_mask
) {

  h1_l2 <- host_mask[e1] & lesion_mask[e2]
  l1_h2 <- lesion_mask[e1] & host_mask[e2]

  host_boundary <- unique(
    c(
      e1[h1_l2],
      e2[l1_h2]
    )
  )

  lesion_boundary <- unique(
    c(
      e2[h1_l2],
      e1[l1_h2]
    )
  )

  list(
    host = host_boundary,
    lesion = lesion_boundary,
    n_cross_edges = sum(h1_l2 | l1_h2)
  )
}

weighted_mean_safe <- function(x, w) {

  ok <- is.finite(x) & is.finite(w) & w >= 0

  if (!any(ok)) return(NA_real_)

  if (sum(w[ok]) <= 0) {
    return(mean(x[ok]))
  }

  sum(x[ok] * w[ok]) / sum(w[ok])
}

safe_cor <- function(x, y) {

  ok <- is.finite(x) & is.finite(y)

  x <- x[ok]
  y <- y[ok]

  if (
    length(x) < 4L ||
    length(unique(x)) < 3L ||
    length(unique(y)) < 2L
  ) {
    return(NA_real_)
  }

  suppressWarnings(
    cor(
      x,
      y,
      method = "spearman"
    )
  )
}

safe_wilcox <- function(x) {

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
# 3. Build independent micro and macro spatial axes and project SEs
# ------------------------------------------------------------------------------

axis_audit_rows <- list()
shell_rows <- list()
section_metric_rows <- list()

for (ii in seq_len(nrow(paired_hier))) {

  sid <- paired_hier$SampleID[[ii]]
  pid <- as.character(paired_hier$PatientID[[ii]])

  message(
    "[", ii, "/", nrow(paired_hier),
    "] ", sid, " | Patient ", pid
  )

  md <- merge(
    spot_meta[
      SampleID == sid,
      .(
        CompositeBarcode,
        Layer1,
        Layer2,
        Layer3
      )
    ],
    coords[
      SampleID == sid,
      .(
        CompositeBarcode,
        array_row,
        array_col
      )
    ],
    by = "CompositeBarcode",
    all = FALSE,
    sort = FALSE
  )

  if (!nrow(md)) {
    stop("No merged metadata for ", sid)
  }

  if (anyDuplicated(md$CompositeBarcode)) {
    stop("Duplicate CompositeBarcode after merge for ", sid)
  }

  # Keep deterministic order.
  setorder(md, array_row, array_col, CompositeBarcode)

  graph <- build_hex_graph(md)

  se_file <- file.path(
    M64_OBJ_DIR,
    paste0(sid, "_SE_deconvolution.rds")
  )

  if (!file.exists(se_file)) {
    stop("Missing M6.4 SE object: ", se_file)
  }

  seobj <- readRDS(se_file)

  if (
    is.null(seobj$SEonly) ||
    is.null(seobj$inferred_ncells)
  ) {
    stop("M6.4 object missing SEonly/inferred_ncells for ", sid)
  }

  se_mat <- as.matrix(seobj$SEonly)

  if (!all(SE_LEVELS %in% colnames(se_mat))) {
    stop("SE1-SE9 missing from M6.4 object for ", sid)
  }

  idx_se <- match(
    md$CompositeBarcode,
    rownames(se_mat)
  )

  if (anyNA(idx_se)) {
    stop("Failed to align M6.4 SE values for ", sid)
  }

  se_mat <- se_mat[
    idx_se,
    SE_LEVELS,
    drop = FALSE
  ]

  nc <- seobj$inferred_ncells[
    md$CompositeBarcode
  ]

  if (anyNA(nc)) {
    stop("Failed to align InferNCells weights for ", sid)
  }

  for (scale in c("Micro", "Macro")) {

    lesion_labels <- if (scale == "Micro") {
      MICRO_LABELS
    } else {
      MACRO_LABELS
    }

    host_mask <- (
      md$Layer1 == "Liver" &
        md$Layer2 == HOST_LAYER2
    )

    lesion_mask <- md$Layer3 %in% lesion_labels

    bd <- find_cross_boundary(
      graph$e1,
      graph$e2,
      host_mask,
      lesion_mask
    )

    host_dist0 <- multi_source_bfs(
      graph$adj,
      allowed = host_mask,
      seeds = bd$host
    )

    lesion_dist0 <- multi_source_bfs(
      graph$adj,
      allowed = lesion_mask,
      seeds = bd$lesion
    )

    # Boundary rings are ±1, not 0.
    signed_dist <- rep(
      NA_integer_,
      nrow(md)
    )

    signed_dist[
      host_mask &
        !is.na(host_dist0)
    ] <- -(
      host_dist0[
        host_mask &
          !is.na(host_dist0)
      ] + 1L
    )

    signed_dist[
      lesion_mask &
        !is.na(lesion_dist0)
    ] <- (
      lesion_dist0[
        lesion_mask &
          !is.na(lesion_dist0)
      ] + 1L
    )

    usable <- !is.na(signed_dist)

    n_host_shells <- uniqueN(
      signed_dist[
        usable &
          signed_dist < 0
      ]
    )

    n_lesion_shells <- uniqueN(
      signed_dist[
        usable &
          signed_dist > 0
      ]
    )

    eligible <- (
      length(bd$host) >= MIN_BOUNDARY_HOST_SPOTS &&
        length(bd$lesion) >= MIN_BOUNDARY_LESION_SPOTS &&
        n_host_shells >= MIN_HOST_SHELLS_FOR_METRIC &&
        n_lesion_shells >= MIN_LESION_SHELLS_FOR_METRIC
    )

    axis_audit_rows[[
      paste(sid, scale, sep = "||")
    ]] <- data.table(
      SampleID = sid,
      PatientID = pid,
      LesionScale = scale,
      nHostSpots = sum(host_mask),
      nLesionSpots = sum(lesion_mask),
      nCrossBoundaryEdges = bd$n_cross_edges,
      nBoundaryHostSpots = length(bd$host),
      nBoundaryLesionSpots = length(bd$lesion),
      nAxisUsableHostSpots = sum(
        usable &
          signed_dist < 0
      ),
      nAxisUsableLesionSpots = sum(
        usable &
          signed_dist > 0
      ),
      nHostShells = n_host_shells,
      nLesionShells = n_lesion_shells,
      SpatialEligible = eligible
    )

    if (!eligible) next

    # -------------------------------------------------------------------------
    # Shell-level SE summary
    # -------------------------------------------------------------------------

    raw_shells <- sort(
      unique(
        signed_dist[usable]
      )
    )

    sample_shell_dt <- list()

    for (sh in raw_shells) {

      idx <- which(
        usable &
          signed_dist == sh
      )

      if (length(idx) < MIN_SPOTS_PER_SHELL) {
        next
      }

      display_shell <- max(
        -DISPLAY_CAP,
        min(DISPLAY_CAP, sh)
      )

      row <- data.table(
        SampleID = sid,
        PatientID = pid,
        LesionScale = scale,
        SignedShell = sh,
        DisplayShell = display_shell,
        Side = ifelse(
          sh < 0,
          "Host",
          "Lesion"
        ),
        nSpots = length(idx),
        SumInferredNCells = sum(
          nc[idx],
          na.rm = TRUE
        )
      )

      # Lesion compartment composition is descriptive only.
      row[, FractionTumor := if (sh > 0) {
        mean(
          grepl(" tumor$", md$Layer3[idx])
        )
      } else {
        NA_real_
      }]

      row[, FractionStroma := if (sh > 0) {
        mean(
          grepl(" stroma$", md$Layer3[idx])
        )
      } else {
        NA_real_
      }]

      for (se in SE_LEVELS) {
        row[
          ,
          (se) := weighted_mean_safe(
            se_mat[idx, se],
            nc[idx]
          )
        ]
      }

      sample_shell_dt[[
        as.character(sh)
      ]] <- row
    }

    shell_dt <- rbindlist(
      sample_shell_dt,
      use.names = TRUE,
      fill = TRUE
    )

    if (!nrow(shell_dt)) next

    shell_rows[[
      paste(sid, scale, sep = "||")
    ]] <- shell_dt

    # -------------------------------------------------------------------------
    # Section-level spatial metrics
    # -------------------------------------------------------------------------

    for (se in SE_LEVELS) {

      rho_side <- safe_cor(
        shell_dt$SignedShell,
        shell_dt[[se]]
      )

      rho_interface <- safe_cor(
        abs(shell_dt$SignedShell),
        shell_dt[[se]]
      )

      section_metric_rows[[
        paste(
          sid,
          scale,
          se,
          sep = "||"
        )
      ]] <- data.table(
        SampleID = sid,
        PatientID = pid,
        LesionScale = scale,
        SE = se,
        nShells = nrow(shell_dt),
        nHostShellsUsed = sum(
          shell_dt$SignedShell < 0
        ),
        nLesionShellsUsed = sum(
          shell_dt$SignedShell > 0
        ),
        rho_side = rho_side,
        rho_interface = rho_interface
      )
    }
  }

  rm(seobj, se_mat, nc, md, graph)
  gc()
}

axis_audit <- rbindlist(
  axis_audit_rows,
  use.names = TRUE,
  fill = TRUE
)

shell_profiles <- rbindlist(
  shell_rows,
  use.names = TRUE,
  fill = TRUE
)

section_metrics <- rbindlist(
  section_metric_rows,
  use.names = TRUE,
  fill = TRUE
)

# ------------------------------------------------------------------------------
# 4. Patient-level shell profiles for cross-patient visualization
# ------------------------------------------------------------------------------

patient_shell <- shell_profiles[
  ,
  lapply(
    .SD,
    mean,
    na.rm = TRUE
  ),
  by = .(
    PatientID,
    LesionScale,
    DisplayShell
  ),
  .SDcols = SE_LEVELS
]

profile_summary <- melt(
  patient_shell,
  id.vars = c(
    "PatientID",
    "LesionScale",
    "DisplayShell"
  ),
  measure.vars = SE_LEVELS,
  variable.name = "SE",
  value.name = "Abundance"
)[
  ,
  .(
    nPatients = .N,
    Median = median(
      Abundance,
      na.rm = TRUE
    ),
    Q1 = quantile(
      Abundance,
      0.25,
      na.rm = TRUE,
      names = FALSE
    ),
    Q3 = quantile(
      Abundance,
      0.75,
      na.rm = TRUE,
      names = FALSE
    )
  ),
  by = .(
    LesionScale,
    DisplayShell,
    SE
  )
]

# ------------------------------------------------------------------------------
# 5. Patient-level spatial metrics
# ------------------------------------------------------------------------------

patient_metrics <- section_metrics[
  ,
  .(
    nSections = uniqueN(SampleID),
    rho_side = mean(
      rho_side,
      na.rm = TRUE
    ),
    rho_interface = mean(
      rho_interface,
      na.rm = TRUE
    )
  ),
  by = .(
    PatientID,
    LesionScale,
    SE
  )
]

# Replace NaN generated by all-NA means.
for (nm in c("rho_side", "rho_interface")) {
  patient_metrics[
    !is.finite(get(nm)),
    (nm) := NA_real_
  ]
}

# ------------------------------------------------------------------------------
# 6. Micro-vs-macro patient-level paired spatial changes
# ------------------------------------------------------------------------------

metric_long <- melt(
  patient_metrics,
  id.vars = c(
    "PatientID",
    "LesionScale",
    "SE",
    "nSections"
  ),
  measure.vars = c(
    "rho_side",
    "rho_interface"
  ),
  variable.name = "SpatialMetric",
  value.name = "MetricValue"
)

paired_metric <- dcast(
  metric_long,
  PatientID + SE + SpatialMetric ~ LesionScale,
  value.var = "MetricValue"
)

paired_metric[
  ,
  Delta_MacroMinusMicro :=
    Macro - Micro
]

# All-9 background.
all9_rows <- list()

for (metric in c(
  "rho_side",
  "rho_interface"
)) {

  for (se in SE_LEVELS) {

    x <- paired_metric[
      SE == se &
        SpatialMetric == metric
    ]

    d <- x$Delta_MacroMinusMicro
    d <- d[is.finite(d)]

    w <- safe_wilcox(d)

    all9_rows[[
      paste(metric, se, sep = "||")
    ]] <- data.table(
      SpatialMetric = metric,
      SE = se,
      nPatients = length(d),
      MedianMicro = median(
        x$Micro,
        na.rm = TRUE
      ),
      MedianMacro = median(
        x$Macro,
        na.rm = TRUE
      ),
      MedianDelta_MacroMinusMicro = median(
        d,
        na.rm = TRUE
      ),
      PositiveDeltaPatients = sum(d > 0),
      NegativeDeltaPatients = sum(d < 0),
      WilcoxonStatistic = w$statistic,
      WilcoxonP_descriptive = w$p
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
  BH_FDR_within_metric :=
    p.adjust(
      WilcoxonP_descriptive,
      method = "BH"
    ),
  by = SpatialMetric
]

# Prespecified SE5 / SE7 spatial tests.
focal_tests <- all9_summary[
  SE %in% FOCAL_SE
]

focal_tests[
  ,
  BH_FDR_SE5_SE7_x2metrics :=
    p.adjust(
      WilcoxonP_descriptive,
      method = "BH"
    )
]

# ------------------------------------------------------------------------------
# 7. Save tables
# ------------------------------------------------------------------------------

fwrite(
  axis_audit,
  file.path(
    TABLE_DIR,
    "M6_6_axis_eligibility.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  shell_profiles,
  file.path(
    TABLE_DIR,
    "M6_6_section_shell_SE_profiles.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  section_metrics,
  file.path(
    TABLE_DIR,
    "M6_6_section_spatial_metrics.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  patient_metrics,
  file.path(
    TABLE_DIR,
    "M6_6_patient_spatial_metrics.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  all9_summary,
  file.path(
    TABLE_DIR,
    "M6_6_All9_spatial_background.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

fwrite(
  focal_tests,
  file.path(
    TABLE_DIR,
    "M6_6_SE5_SE7_spatial_tests.tsv"
  ),
  sep = "\t",
  quote = FALSE
)

# ------------------------------------------------------------------------------
# 8. Plot 1 — SE5 / SE7 host↔lesion boundary profiles
# ------------------------------------------------------------------------------

pdat <- profile_summary[
  SE %in% FOCAL_SE
]

pdat[
  ,
  LesionScale := factor(
    LesionScale,
    levels = c(
      "Micro",
      "Macro"
    )
  )
]

pdat[
  ,
  SE := factor(
    SE,
    levels = FOCAL_SE
  )
]

p_profile <- ggplot(
  pdat,
  aes(
    x = DisplayShell,
    y = Median,
    linetype = LesionScale,
    group = LesionScale
  )
) +
  geom_ribbon(
    aes(
      ymin = Q1,
      ymax = Q3,
      fill = LesionScale
    ),
    alpha = 0.16,
    linewidth = 0
  ) +
  geom_line(
    linewidth = 0.9
  ) +
  geom_point(
    size = 1.8
  ) +
  facet_wrap(
    ~SE,
    scales = "free_y"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = 2
  ) +
  scale_x_continuous(
    breaks = -DISPLAY_CAP:DISPLAY_CAP,
    labels = c(
      paste0("≤-", DISPLAY_CAP),
      as.character(
        (-DISPLAY_CAP + 1L):-1L
      ),
      "0",
      as.character(
        1L:(DISPLAY_CAP - 1L)
      ),
      paste0("≥+", DISPLAY_CAP)
    )
  ) +
  labs(
    x = "Pathology-defined signed boundary shell\nHost side ←   interface   → lesion side",
    y = "Median patient SE-only composition",
    title = "SE5 and SE7 organization across pathology-defined host–lesion boundaries",
    subtitle = "Lines show patient-level medians; ribbons show interquartile ranges."
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_SE5_SE7_boundary_profiles.png"
  ),
  p_profile,
  width = 9.6,
  height = 4.8,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_SE5_SE7_boundary_profiles.pdf"
  ),
  p_profile,
  width = 9.6,
  height = 4.8
)

# ------------------------------------------------------------------------------
# 9. Plot 2 — All-9 median spatial metrics
# ------------------------------------------------------------------------------

all9_plot <- melt(
  patient_metrics,
  id.vars = c(
    "PatientID",
    "LesionScale",
    "SE"
  ),
  measure.vars = c(
    "rho_side",
    "rho_interface"
  ),
  variable.name = "SpatialMetric",
  value.name = "rho"
)[
  ,
  .(
    MedianRho = median(
      rho,
      na.rm = TRUE
    )
  ),
  by = .(
    LesionScale,
    SpatialMetric,
    SE
  )
]

all9_plot[
  ,
  SE := factor(
    SE,
    levels = SE_LEVELS
  )
]

all9_plot[
  ,
  LesionScale := factor(
    LesionScale,
    levels = c(
      "Micro",
      "Macro"
    )
  )
]

all9_plot[
  ,
  SpatialMetric := factor(
    SpatialMetric,
    levels = c(
      "rho_side",
      "rho_interface"
    ),
    labels = c(
      "Host→lesion polarization (rho_side)",
      "Interface organization (rho_interface)"
    )
  )
]

p_all9 <- ggplot(
  all9_plot,
  aes(
    x = SE,
    y = interaction(
      SpatialMetric,
      LesionScale,
      sep = " | "
    ),
    fill = MedianRho
  )
) +
  geom_tile() +
  scale_fill_gradient2(
    midpoint = 0,
    name = "Median rho"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "All-9 SE spatial organization background across lesion scale"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_All9_spatial_metrics_heatmap.png"
  ),
  p_all9,
  width = 9.0,
  height = 4.8,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_All9_spatial_metrics_heatmap.pdf"
  ),
  p_all9,
  width = 9.0,
  height = 4.8
)

# ------------------------------------------------------------------------------
# 10. Plot 3 — paired patient SE5 / SE7 spatial metrics
# ------------------------------------------------------------------------------

pair_plot <- metric_long[
  SE %in% FOCAL_SE
]

pair_plot[
  ,
  LesionScale := factor(
    LesionScale,
    levels = c(
      "Micro",
      "Macro"
    )
  )
]

pair_plot[
  ,
  SE := factor(
    SE,
    levels = FOCAL_SE
  )
]

pair_plot[
  ,
  SpatialMetric := factor(
    SpatialMetric,
    levels = c(
      "rho_side",
      "rho_interface"
    ),
    labels = c(
      "Host→lesion polarization",
      "Interface organization"
    )
  )
]

p_pair <- ggplot(
  pair_plot,
  aes(
    x = LesionScale,
    y = MetricValue,
    group = PatientID
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = 2
  ) +
  geom_line(
    alpha = 0.60
  ) +
  geom_point(
    size = 2.0
  ) +
  facet_grid(
    SpatialMetric ~ SE,
    scales = "free_y"
  ) +
  labs(
    x = NULL,
    y = "Patient-level spatial rho",
    title = "Patient-level SE5 and SE7 spatial organization: micro vs macro"
  ) +
  theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank()
  )

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_SE5_SE7_patient_spatial_pairs.png"
  ),
  p_pair,
  width = 8.5,
  height = 7.4,
  dpi = 320
)

ggsave(
  file.path(
    PLOT_DIR,
    "M6_6_SE5_SE7_patient_spatial_pairs.pdf"
  ),
  p_pair,
  width = 8.5,
  height = 7.4
)

# ------------------------------------------------------------------------------
# 11. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "M6_6_spatial_organization_report.txt"
)

n_micro_eligible <- axis_audit[
  LesionScale == "Micro" &
    SpatialEligible == TRUE,
  .N
]

n_macro_eligible <- axis_audit[
  LesionScale == "Macro" &
    SpatialEligible == TRUE,
  .N
]

paired_metric_patients <- paired_metric[
  SE == "SE5" &
    SpatialMetric == "rho_side" &
    is.finite(Micro) &
    is.finite(Macro),
  uniqueN(PatientID)
]

sink(report_file)

cat("============================================================\n")
cat("M6.6 GSE294385 pathology-defined host↔lesion spatial organization\n")
cat("============================================================\n\n")

cat("[DESIGN]\n")
cat("Spatial axis is defined independently from SE values.\n")
cat("Host: Layer2 = '", HOST_LAYER2, "'.\n", sep="")
cat("Micro lesion: micro tumor + micro stroma.\n")
cat("Macro lesion: macro tumor + macro stroma.\n")
cat("Visium adjacency: exact hex-grid graph from array_row/array_col.\n")
cat("Signed shell: host boundary=-1; lesion boundary=+1; increasing absolute value=deeper from interface.\n")
cat("No FocusID or connected-component lesion label is invented.\n\n")

cat("[COHORT]\n")
cat("Paired liver Micro+Macro sections: ", nrow(paired_hier), "\n", sep="")
cat("Patients represented: ", uniqueN(paired_hier$PatientID), "\n", sep="")
cat("Micro axes eligible: ", n_micro_eligible, "/", nrow(paired_hier), "\n", sep="")
cat("Macro axes eligible: ", n_macro_eligible, "/", nrow(paired_hier), "\n", sep="")
cat("Patients with paired micro+macro spatial metrics: ", paired_metric_patients, "\n\n", sep="")

cat("[SECTION ELIGIBILITY]\n")
print(axis_audit)
cat("\n")

cat("[PRESPECIFIED SE5 / SE7 MICRO-vs-MACRO SPATIAL TESTS]\n")
print(
  focal_tests[
    ,
    .(
      SpatialMetric,
      SE,
      nPatients,
      MedianMicro,
      MedianMacro,
      MedianDelta_MacroMinusMicro,
      PositiveDeltaPatients,
      NegativeDeltaPatients,
      WilcoxonP_descriptive,
      BH_FDR_SE5_SE7_x2metrics
    )
  ]
)
cat("\n")

cat("[ALL-9 BACKGROUND]\n")
cat("All-9 metrics are descriptive background only and are not used to select new SEs.\n\n")
print(all9_summary)
cat("\n")

cat("[METRIC INTERPRETATION]\n")
cat("rho_side > 0: lesion-side preference; rho_side < 0: host-side preference.\n")
cat("rho_interface < 0: interface enrichment; rho_interface > 0: abundance increases away from interface.\n")
cat("Micro-vs-macro tests evaluate change in these spatial organizations with lesion scale.\n\n")

cat("[INTERPRETATION BOUNDARY]\n")
cat("- M6.6 evaluates lesion-scale-dependent spatial organization, not a directly observed temporal trajectory.\n")
cat("- Section metrics are computed first; patients with multiple sections are averaged equally.\n")
cat("- Spots and shells are not treated as independent biological replicates.\n")
cat("- The pathology-defined axis is independent from SE5/SE7 and therefore avoids circular boundary definition.\n")
cat("- Focus-level lesion segmentation is still not introduced.\n\n")

cat("[OUTPUTS]\n")
cat("tables/M6_6_axis_eligibility.tsv\n")
cat("tables/M6_6_section_shell_SE_profiles.tsv\n")
cat("tables/M6_6_section_spatial_metrics.tsv\n")
cat("tables/M6_6_patient_spatial_metrics.tsv\n")
cat("tables/M6_6_All9_spatial_background.tsv\n")
cat("tables/M6_6_SE5_SE7_spatial_tests.tsv\n")
cat("plots/M6_6_SE5_SE7_boundary_profiles.png/pdf\n")
cat("plots/M6_6_All9_spatial_metrics_heatmap.png/pdf\n")
cat("plots/M6_6_SE5_SE7_patient_spatial_pairs.png/pdf\n")

sink()

message("M6.6 completed.")
message("Results: ", OUT_DIR)
message("Report:  ", report_file)
