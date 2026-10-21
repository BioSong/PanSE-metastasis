# ==============================================================================
# M7_5B_PDAC_CosMx_CAF_validation_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.5B CosMx single-cell validation of SE5-associated CAF organization
# VERSION: v1.0
# DATE: 2026-09-10
#
# Logic:
#   1) Keep the authors' broad cell annotation (Annotation_main).
#   2) Quantify CAF localization across author-defined regions:
#        Tumor bed -> Juxtalesional -> Distant.
#   3) Within author-annotated CAF cells only, calculate myCAF/iCAF/apCAF GSVA
#      scores using the author-derived Table S9 signatures frozen in M7.4B.
#   4) Compare Primary vs LiM descriptively at patient level.
#
# Boundaries:
#   - CosMx is validation, not a new discovery cohort.
#   - No broad cell re-annotation.
#   - No LuM/PerM inference.
#   - Pt-5 and Pt-8 are the only paired Primary+LiM patients.
#   - Pt-13 contributes Primary context only.
# ==============================================================================

VERSION <- "M7_5B_PDAC_CosMx_CAF_validation_v1.0"
cat("Running ", VERSION, "\n", sep = "")
options(stringsAsFactors = FALSE)

cosmx_dir <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025/CosMx"
results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"

signature_file <- file.path(
  results_root,
  "M7_4B_TME_spatial_anchoring",
  "M7_4B_signature_definitions.tsv"
)

out_dir <- file.path(
  results_root,
  "M7_5B_CosMx_CAF_validation"
)
plot_dir <- file.path(out_dir, "plots")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

REGION_LEVELS <- c("Tumor bed", "Juxtalesional", "Distant")
CAF_STATES <- c("myCAF", "iCAF", "apCAF")
MIN_CELLS_PER_FOV <- 20L
MIN_CAF_PER_FOV <- 5L

required_pkgs <- c("GSVA", "ggplot2")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_pkgs) > 0L) {
  stop(
    "Missing package(s): ",
    paste(missing_pkgs, collapse = ", "),
    "\nGSVA can be installed in conda with:\n",
    "conda install -c bioconda bioconductor-gsva"
  )
}

suppressPackageStartupMessages(library(ggplot2))

safe_write <- function(x, path) {
  x <- as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)
  chr <- names(x)[vapply(x, is.character, logical(1))]
  for (cc in chr) {
    x[[cc]] <- gsub("[\t\r\n]+", " ", x[[cc]], perl = TRUE)
  }
  write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = "NA"
  )
}

read_gz_csv <- function(path, nrows = -1L) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  read.csv(
    con,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    nrows = nrows
  )
}

site_from_tissue <- function(x) {
  out <- rep(NA_character_, length(x))
  out[x == "Pri"] <- "Primary"
  out[grepl("^LiM", x)] <- "LiM"
  out
}

split_genes <- function(x) {
  z <- trimws(unlist(strsplit(as.character(x), ";", fixed = TRUE)))
  unique(z[nzchar(z)])
}

aggregate_equal_weight <- function(df, value_cols, group_cols, n_name) {
  if (nrow(df) == 0L) return(data.frame())

  key <- interaction(
    df[group_cols],
    drop = TRUE,
    lex.order = TRUE
  )

  groups <- split(seq_len(nrow(df)), key)

  rows <- lapply(groups, function(ii) {
    d <- df[ii, , drop = FALSE]
    out <- as.list(d[1, group_cols, drop = FALSE])

    for (cc in value_cols) {
      z <- d[[cc]]
      z <- z[is.finite(z)]
      out[[cc]] <- if (length(z) > 0L) mean(z) else NA_real_
    }

    out[[n_name]] <- nrow(d)
    as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
  })

  do.call(rbind, rows)
}

make_region_contrasts <- function(df, value_cols) {
  contrast_def <- data.frame(
    Contrast = c("Juxta_minus_TumorBed", "Juxta_minus_Distant"),
    RegionA = c("Juxtalesional", "Juxtalesional"),
    RegionB = c("Tumor bed", "Distant"),
    stringsAsFactors = FALSE
  )

  key <- interaction(
    df$PatientID,
    df$Site,
    drop = TRUE,
    lex.order = TRUE
  )

  groups <- split(seq_len(nrow(df)), key)
  rows <- list()
  k <- 1L

  for (ii in groups) {
    d <- df[ii, , drop = FALSE]

    for (metric in value_cols) {
      for (j in seq_len(nrow(contrast_def))) {
        a <- d[[metric]][d$Region == contrast_def$RegionA[j]]
        b <- d[[metric]][d$Region == contrast_def$RegionB[j]]

        a <- a[is.finite(a)]
        b <- b[is.finite(b)]

        rows[[k]] <- data.frame(
          PatientID = d$PatientID[1],
          Site = d$Site[1],
          Metric = metric,
          Contrast = contrast_def$Contrast[j],
          RegionA = contrast_def$RegionA[j],
          RegionB = contrast_def$RegionB[j],
          Delta = if (length(a) == 1L && length(b) == 1L) {
            a - b
          } else {
            NA_real_
          },
          stringsAsFactors = FALSE,
          check.names = FALSE
        )
        k <- k + 1L
      }
    }
  }

  do.call(rbind, rows)
}

make_paired_table <- function(contrast_df) {
  d <- contrast_df[
    contrast_df$PatientID %in% c("Pt-5", "Pt-8") &
      contrast_df$Site %in% c("Primary", "LiM"),
    ,
    drop = FALSE
  ]

  if (nrow(d) == 0L) return(data.frame())

  key <- interaction(
    d$PatientID,
    d$Metric,
    d$Contrast,
    drop = TRUE,
    lex.order = TRUE
  )

  groups <- split(seq_len(nrow(d)), key)

  rows <- lapply(groups, function(ii) {
    z <- d[ii, , drop = FALSE]

    pri <- z$Delta[z$Site == "Primary"]
    lim <- z$Delta[z$Site == "LiM"]

    pri <- pri[is.finite(pri)]
    lim <- lim[is.finite(lim)]

    data.frame(
      PatientID = z$PatientID[1],
      Metric = z$Metric[1],
      Contrast = z$Contrast[1],
      Primary = if (length(pri) == 1L) pri else NA_real_,
      LiM = if (length(lim) == 1L) lim else NA_real_,
      LiM_minus_Primary = if (length(pri) == 1L && length(lim) == 1L) {
        lim - pri
      } else {
        NA_real_
      },
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })

  do.call(rbind, rows)
}

preview_sct_ids <- function(path, n = 30L) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)

  header <- readLines(con, n = 1L, warn = FALSE)
  lines <- readLines(con, n = n, warn = FALSE)

  if (length(header) != 1L || length(lines) == 0L) {
    stop("Could not read SCT preview.")
  }

  ids <- sub(",.*$", "", lines)
  ids <- sub('^"', "", ids)
  ids <- sub('"$', "", ids)

  ids
}

find_metadata_key <- function(meta, ids) {
  score <- vapply(
    meta,
    function(x) sum(ids %in% as.character(x)),
    integer(1)
  )

  best <- which.max(score)

  audit <- data.frame(
    Column = names(meta),
    PreviewMatches = as.integer(score),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  if (score[best] < min(5L, length(ids))) {
    stop("Could not identify SCT-to-metadata key column.")
  }

  list(Index = best, Name = names(meta)[best], Score = score[best], Audit = audit)
}

extract_sct_rows <- function(path, selected_ids, out_csv, chunk_n = 1500L) {
  selected_ids <- unique(as.character(selected_ids))

  in_con <- gzfile(path, open = "rt")
  on.exit(close(in_con), add = TRUE)

  out_con <- file(out_csv, open = "wt")
  on.exit(close(out_con), add = TRUE)

  header <- readLines(in_con, n = 1L, warn = FALSE)
  if (length(header) != 1L) stop("Could not read SCT header.")
  writeLines(header, out_con)

  n_seen <- 0L
  n_kept <- 0L

  repeat {
    lines <- readLines(in_con, n = chunk_n, warn = FALSE)
    if (length(lines) == 0L) break

    ids <- sub(",.*$", "", lines)
    ids <- sub('^"', "", ids)
    ids <- sub('"$', "", ids)

    keep <- match(ids, selected_ids, nomatch = 0L) > 0L

    if (any(keep)) {
      writeLines(lines[keep], out_con)
      n_kept <- n_kept + sum(keep)
    }

    n_seen <- n_seen + length(lines)
  }

  c(NRowsSeen = n_seen, NRowsKept = n_kept)
}

run_gsva_compat <- function(expr_mat, gene_sets) {
  exports <- getNamespaceExports("GSVA")

  if ("gsvaParam" %in% exports) {
    param <- GSVA::gsvaParam(
      exprData = expr_mat,
      geneSets = gene_sets,
      kcdf = "Gaussian",
      minSize = 1L,
      maxSize = Inf
    )

    return(
      as.matrix(
        GSVA::gsva(
          param,
          verbose = FALSE
        )
      )
    )
  }

  as.matrix(
    GSVA::gsva(
      expr = expr_mat,
      gset.idx.list = gene_sets,
      method = "gsva",
      kcdf = "Gaussian",
      min.sz = 1L,
      max.sz = Inf,
      verbose = FALSE
    )
  )
}

# ------------------------------------------------------------------------------
# 1. Load author integrated metadata
# ------------------------------------------------------------------------------

meta_file <- file.path(cosmx_dir, "GSE277782_Meta.data_CoxMx.csv.gz")
sct_file <- file.path(cosmx_dir, "GSE277782_CosMx_SCT_data.csv.gz")

for (f in c(meta_file, sct_file, signature_file)) {
  if (!file.exists(f)) stop("Missing input file: ", f)
}

meta <- read_gz_csv(meta_file)

required_meta <- c(
  "cell_ID", "fov", "Pt", "Tissue",
  "Sample_name", "Type", "Annotation_main"
)

missing_meta <- setdiff(required_meta, names(meta))

if (length(missing_meta) > 0L) {
  stop(
    "Integrated metadata missing columns: ",
    paste(missing_meta, collapse = ", ")
  )
}

meta$PatientID <- as.character(meta$Pt)
meta$Site <- site_from_tissue(meta$Tissue)
meta$SampleID <- as.character(meta$Sample_name)
meta$FOVID <- as.character(meta$fov)
meta$Region <- as.character(meta$Type)
meta$Annotation_main <- as.character(meta$Annotation_main)

if (anyNA(meta$Site)) {
  stop(
    "Unresolved Tissue labels: ",
    paste(unique(meta$Tissue[is.na(meta$Site)]), collapse = "; ")
  )
}

unexpected_region <- setdiff(unique(meta$Region), REGION_LEVELS)

if (length(unexpected_region) > 0L) {
  stop(
    "Unexpected region labels: ",
    paste(unexpected_region, collapse = "; ")
  )
}

cat(
  "CosMx metadata: ",
  nrow(meta),
  " cells | ",
  length(unique(meta$FOVID)),
  " FOVs | ",
  length(unique(meta$SampleID)),
  " samples\n",
  sep = ""
)

# ------------------------------------------------------------------------------
# 2. Broad CAF localization
# ------------------------------------------------------------------------------

fov_key <- interaction(
  meta$PatientID,
  meta$Site,
  meta$SampleID,
  meta$FOVID,
  meta$Region,
  drop = TRUE,
  lex.order = TRUE
)

fov_groups <- split(seq_len(nrow(meta)), fov_key)

fov_caf <- do.call(
  rbind,
  lapply(fov_groups, function(ii) {
    d <- meta[ii, , drop = FALSE]
    n_cells <- nrow(d)
    n_caf <- sum(d$Annotation_main == "CAF", na.rm = TRUE)

    data.frame(
      PatientID = d$PatientID[1],
      Site = d$Site[1],
      SampleID = d$SampleID[1],
      FOVID = d$FOVID[1],
      Region = d$Region[1],
      NCells = n_cells,
      NCAF = n_caf,
      CAFFraction = n_caf / n_cells,
      Eligible = n_cells >= MIN_CELLS_PER_FOV,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })
)

fov_caf_use <- fov_caf[fov_caf$Eligible, , drop = FALSE]

sample_region_caf <- aggregate_equal_weight(
  fov_caf_use,
  value_cols = "CAFFraction",
  group_cols = c("PatientID", "Site", "SampleID", "Region"),
  n_name = "NFOV"
)

patient_region_caf <- aggregate_equal_weight(
  sample_region_caf,
  value_cols = "CAFFraction",
  group_cols = c("PatientID", "Site", "Region"),
  n_name = "NSamples"
)

caf_contrasts <- make_region_contrasts(
  patient_region_caf,
  value_cols = "CAFFraction"
)

caf_paired <- make_paired_table(caf_contrasts)

# ------------------------------------------------------------------------------
# 3. Recover exact CAF cells from integrated SCT matrix
# ------------------------------------------------------------------------------

ids_preview <- preview_sct_ids(sct_file, n = 30L)
key_info <- find_metadata_key(meta, ids_preview)

meta$IntegratedCellKey <- as.character(meta[[key_info$Index]])

if (anyNA(meta$IntegratedCellKey) || anyDuplicated(meta$IntegratedCellKey)) {
  stop("Selected SCT metadata key contains NA or duplicated values.")
}

safe_write(
  key_info$Audit,
  file.path(out_dir, "M7_5B_SCT_metadata_key_audit.tsv")
)

caf_meta <- meta[
  meta$Annotation_main == "CAF",
  ,
  drop = FALSE
]

cat("Author-annotated CAF cells: ", nrow(caf_meta), "\n", sep = "")

tmp_csv <- tempfile(pattern = "M7_5B_CAF_", fileext = ".csv")

extract_info <- extract_sct_rows(
  sct_file,
  caf_meta$IntegratedCellKey,
  tmp_csv
)

caf_sct <- read.csv(
  tmp_csv,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

unlink(tmp_csv)

sct_id <- as.character(caf_sct[[1]])
match_idx <- match(sct_id, caf_meta$IntegratedCellKey)

if (anyNA(match_idx)) {
  stop("Extracted CAF SCT rows failed to match integrated metadata.")
}

caf_meta <- caf_meta[match_idx, , drop = FALSE]

if (!all(caf_meta$IntegratedCellKey == sct_id)) {
  stop("CAF SCT and metadata order mismatch.")
}

cat(
  "CAF SCT rows recovered: ",
  nrow(caf_sct),
  "/",
  nrow(meta[meta$Annotation_main == "CAF", , drop = FALSE]),
  "\n",
  sep = ""
)

# ------------------------------------------------------------------------------
# 4. Table S9 CAF states and GSVA
# ------------------------------------------------------------------------------

sig <- read.delim(
  signature_file,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!all(c("Signature", "Genes") %in% names(sig))) {
  stop("M7.4B signature definition file lacks Signature/Genes columns.")
}

gene_sets <- setNames(
  lapply(CAF_STATES, function(state) {
    split_genes(
      sig$Genes[
        sig$Signature == state
      ]
    )
  }),
  CAF_STATES
)

expr_df <- caf_sct[, -1, drop = FALSE]

for (cc in names(expr_df)) {
  if (!is.numeric(expr_df[[cc]])) {
    expr_df[[cc]] <- suppressWarnings(as.numeric(expr_df[[cc]]))
  }
}

if (any(!vapply(expr_df, is.numeric, logical(1)))) {
  stop("Non-numeric gene columns remain in SCT matrix.")
}

if (anyDuplicated(names(expr_df))) {
  stop("Duplicated gene columns in SCT matrix.")
}

expr <- t(as.matrix(expr_df))
storage.mode(expr) <- "double"
colnames(expr) <- sct_id

gene_sets_use <- lapply(
  gene_sets,
  function(g) intersect(g, rownames(expr))
)

gene_audit <- data.frame(
  State = CAF_STATES,
  NGenesDefined = vapply(gene_sets, length, integer(1)),
  NGenesAvailable = vapply(gene_sets_use, length, integer(1)),
  AvailableGenes = vapply(
    gene_sets_use,
    paste,
    collapse = ";",
    FUN.VALUE = character(1)
  ),
  MissingGenes = vapply(
    CAF_STATES,
    function(state) {
      paste(
        setdiff(gene_sets[[state]], gene_sets_use[[state]]),
        collapse = ";"
      )
    },
    character(1)
  ),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

safe_write(
  gene_audit,
  file.path(out_dir, "M7_5B_CAF_state_gene_overlap.tsv")
)

if (any(gene_audit$NGenesAvailable < 2L)) {
  stop("At least one CAF-state signature has fewer than 2 available CosMx genes.")
}

cat("Running GSVA on CAF cells...\n")

gsva_score <- run_gsva_compat(
  expr,
  gene_sets_use
)

gsva_score <- gsva_score[
  CAF_STATES,
  ,
  drop = FALSE
]

if (ncol(gsva_score) != nrow(caf_meta)) {
  stop("GSVA output and CAF metadata dimensions disagree.")
}

caf_state <- caf_meta[
  ,
  c(
    "IntegratedCellKey",
    "cell_ID",
    "FOVID",
    "PatientID",
    "Site",
    "SampleID",
    "Region"
  ),
  drop = FALSE
]

for (state in CAF_STATES) {
  caf_state[[state]] <- as.numeric(
    gsva_score[state, , drop = TRUE]
  )
}

state_mat <- as.matrix(
  caf_state[, CAF_STATES, drop = FALSE]
)

caf_state$AssignedCAFState <- CAF_STATES[
  max.col(state_mat, ties.method = "first")
]

# ------------------------------------------------------------------------------
# 5. CAF-state spatial summaries
# ------------------------------------------------------------------------------

state_key <- interaction(
  caf_state$PatientID,
  caf_state$Site,
  caf_state$SampleID,
  caf_state$FOVID,
  caf_state$Region,
  drop = TRUE,
  lex.order = TRUE
)

state_groups <- split(seq_len(nrow(caf_state)), state_key)

fov_state <- do.call(
  rbind,
  lapply(state_groups, function(ii) {
    d <- caf_state[ii, , drop = FALSE]
    n_caf <- nrow(d)

    data.frame(
      PatientID = d$PatientID[1],
      Site = d$Site[1],
      SampleID = d$SampleID[1],
      FOVID = d$FOVID[1],
      Region = d$Region[1],
      NCAF = n_caf,
      myCAF = mean(d$myCAF, na.rm = TRUE),
      iCAF = mean(d$iCAF, na.rm = TRUE),
      apCAF = mean(d$apCAF, na.rm = TRUE),
      myCAF_Fraction = mean(d$AssignedCAFState == "myCAF"),
      iCAF_Fraction = mean(d$AssignedCAFState == "iCAF"),
      apCAF_Fraction = mean(d$AssignedCAFState == "apCAF"),
      Eligible = n_caf >= MIN_CAF_PER_FOV,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })
)

fov_state_use <- fov_state[fov_state$Eligible, , drop = FALSE]

state_metrics <- c(
  "myCAF",
  "iCAF",
  "apCAF",
  "myCAF_Fraction",
  "iCAF_Fraction",
  "apCAF_Fraction"
)

sample_region_state <- aggregate_equal_weight(
  fov_state_use,
  value_cols = state_metrics,
  group_cols = c("PatientID", "Site", "SampleID", "Region"),
  n_name = "NFOV"
)

patient_region_state <- aggregate_equal_weight(
  sample_region_state,
  value_cols = state_metrics,
  group_cols = c("PatientID", "Site", "Region"),
  n_name = "NSamples"
)

state_contrasts <- make_region_contrasts(
  patient_region_state,
  value_cols = state_metrics
)

state_paired <- make_paired_table(state_contrasts)

# ------------------------------------------------------------------------------
# 6. Save tables
# ------------------------------------------------------------------------------

safe_write(
  fov_caf,
  file.path(out_dir, "M7_5B_FOV_CAF_fraction.tsv")
)

safe_write(
  patient_region_caf,
  file.path(out_dir, "M7_5B_patient_site_region_CAF_fraction.tsv")
)

safe_write(
  caf_contrasts,
  file.path(out_dir, "M7_5B_CAF_region_contrasts.tsv")
)

safe_write(
  caf_paired,
  file.path(out_dir, "M7_5B_CAF_paired_Primary_LiM.tsv")
)

safe_write(
  caf_state,
  file.path(out_dir, "M7_5B_CAF_cell_state_scores.tsv")
)

safe_write(
  fov_state,
  file.path(out_dir, "M7_5B_FOV_CAF_state_scores.tsv")
)

safe_write(
  patient_region_state,
  file.path(out_dir, "M7_5B_patient_site_region_CAF_state_scores.tsv")
)

safe_write(
  state_contrasts,
  file.path(out_dir, "M7_5B_CAF_state_region_contrasts.tsv")
)

safe_write(
  state_paired,
  file.path(out_dir, "M7_5B_CAF_state_paired_Primary_LiM.tsv")
)

# ------------------------------------------------------------------------------
# 7. Plots
# ------------------------------------------------------------------------------

patient_region_caf$Region <- factor(
  patient_region_caf$Region,
  levels = REGION_LEVELS
)

p1 <- ggplot(
  patient_region_caf,
  aes(
    x = Region,
    y = CAFFraction,
    group = PatientID
  )
) +
  geom_line(alpha = 0.5, linewidth = 0.6) +
  geom_point(size = 2) +
  facet_wrap(~Site) +
  labs(
    x = "Author-defined CosMx region",
    y = "CAF fraction",
    title = "CosMx validation of CAF spatial localization",
    subtitle = "Patient-site level; multiple same-site samples are equal-weight averaged"
  ) +
  theme_bw(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

ggsave(
  file.path(plot_dir, "M7_5B_A_CAF_spatial_profile.pdf"),
  p1,
  width = 7.5,
  height = 4.5
)

state_plot <- patient_region_state[
  ,
  c(
    "PatientID",
    "Site",
    "Region",
    "myCAF",
    "iCAF",
    "apCAF"
  ),
  drop = FALSE
]

state_long <- reshape(
  state_plot,
  varying = CAF_STATES,
  v.names = "GSVA",
  timevar = "CAFState",
  times = CAF_STATES,
  direction = "long"
)

rownames(state_long) <- NULL
state_long$Region <- factor(
  state_long$Region,
  levels = REGION_LEVELS
)

p2 <- ggplot(
  state_long,
  aes(
    x = Region,
    y = GSVA,
    group = PatientID
  )
) +
  geom_line(alpha = 0.5, linewidth = 0.55) +
  geom_point(size = 1.8) +
  facet_grid(CAFState ~ Site, scales = "free_y") +
  labs(
    x = "Author-defined CosMx region",
    y = "CAF-state GSVA score",
    title = "CAF-state refinement within author-annotated CAF cells",
    subtitle = "Continuous GSVA scores are the primary readout"
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1)
  )

ggsave(
  file.path(plot_dir, "M7_5B_B_CAF_state_spatial_profile.pdf"),
  p2,
  width = 8,
  height = 7
)

paired_plot <- state_paired[
  state_paired$Metric %in% CAF_STATES,
  ,
  drop = FALSE
]

p3 <- ggplot(
  paired_plot,
  aes(
    x = Metric,
    y = LiM_minus_Primary,
    shape = PatientID
  )
) +
  geom_hline(yintercept = 0, linewidth = 0.35) +
  geom_point(size = 2.5) +
  facet_wrap(~Contrast, scales = "free_y") +
  labs(
    x = "CAF state",
    y = "LiM - Primary change in spatial contrast",
    title = "Paired CosMx CAF-state validation",
    subtitle = "Pt-5 and Pt-8 only; descriptive patient-level effect sizes"
  ) +
  theme_bw(base_size = 10)

ggsave(
  file.path(plot_dir, "M7_5B_C_paired_CAF_state_contrasts.pdf"),
  p3,
  width = 7,
  height = 4.2
)

# ------------------------------------------------------------------------------
# 8. Report
# ------------------------------------------------------------------------------

caf_site_summary <- aggregate(
  CAFFraction ~ Site + Region,
  data = patient_region_caf,
  FUN = median,
  na.rm = TRUE
)

state_site_summary <- aggregate(
  cbind(myCAF, iCAF, apCAF) ~ Site + Region,
  data = patient_region_state,
  FUN = median,
  na.rm = TRUE
)

report <- c(
  paste0("SCRIPT VERSION: ", VERSION),
  "",
  "M7.5B CosMx validation of SE5-associated CAF organization",
  "=========================================================",
  "",
  "[COHORT]",
  paste0("Cells: ", nrow(meta)),
  paste0("FOVs: ", length(unique(meta$FOVID))),
  paste0("Samples: ", length(unique(meta$SampleID))),
  paste0("Patients: ", paste(sort(unique(meta$PatientID)), collapse = ", ")),
  paste0("Author-annotated CAF cells: ", nrow(caf_meta)),
  "Paired Primary+LiM patients: Pt-5 and Pt-8.",
  "Pt-13 contributes Primary context only.",
  "",
  "[AUTHOR ANNOTATION]",
  "Broad cell identity: Annotation_main.",
  "Spatial region: Type = Tumor bed / Juxtalesional / Distant.",
  "No broad cell re-annotation was performed.",
  "",
  "[CAF-STATE REFINEMENT]",
  "Only author-annotated CAF cells were scored.",
  "myCAF/iCAF/apCAF gene sets come from the author-derived Table S9 definitions",
  "already frozen in M7.4B.",
  "Continuous GSVA scores are primary; highest-score assignment is secondary.",
  "",
  "[SCT MAPPING]",
  paste0(
    "Metadata key column: ",
    if (nzchar(key_info$Name)) key_info$Name else "<unnamed first column>"
  ),
  paste0(
    "CAF SCT rows recovered: ",
    as.integer(extract_info["NRowsKept"]),
    "/",
    nrow(caf_meta)
  ),
  "",
  "[CAF-STATE GENE OVERLAP]",
  paste(capture.output(print(gene_audit)), collapse = "\n"),
  "",
  "[CAF FRACTION BY SITE/REGION: PATIENT-LEVEL MEDIANS]",
  paste(capture.output(print(caf_site_summary)), collapse = "\n"),
  "",
  "[CAF FRACTION PAIRED PRIMARY-LiM]",
  paste(capture.output(print(caf_paired)), collapse = "\n"),
  "",
  "[CAF-STATE GSVA BY SITE/REGION: PATIENT-LEVEL MEDIANS]",
  paste(capture.output(print(state_site_summary)), collapse = "\n"),
  "",
  "[CAF-STATE PAIRED PRIMARY-LiM]",
  paste(capture.output(print(state_paired)), collapse = "\n"),
  "",
  "[INTERPRETATION RULES]",
  "1. Treat CosMx as high-resolution validation of the Visium SE5-CAF result.",
  "2. Broad CAF localization is interpreted before CAF-state refinement.",
  "3. myCAF/iCAF/apCAF are states within CAF, not parallel broad cell types.",
  "4. With only Pt-5 and Pt-8 paired, emphasize direction and effect size rather",
  "   than significance testing.",
  "5. CosMx cannot validate the PerM-specific iCAF enrichment from M7.4B."
)

writeLines(
  report,
  file.path(out_dir, "M7_5B_report.txt")
)

writeLines(
  capture.output(sessionInfo()),
  file.path(out_dir, "M7_5B_sessionInfo.txt")
)

cat("\nCompleted: ", VERSION, "\n", sep = "")
cat("Output directory: ", out_dir, "\n", sep = "")
