#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.3.1 — GSE272362 cohort manifest + published-CC / RCTD audit
#
# Script:
#   M5_2_3_1_GSE272362_manifest_CC_RCTD_audit.R
#
# INPUT
#   ./SE_metastasis/data/standardized/01_panCancer_LM/spatial/
#     GSE272362/PDAC_Updated.rds
#
# PURPOSE
#   Freeze the GSE272362 analysis objects before SpatialEcoTyper replication:
#
#   1) Build a 30-section manifest and patient-level PT/HM pairing table.
#   2) Explicitly separate PT / HM / LNM / NP.
#   3) Audit the author's compositional-cluster metadata.
#      IMPORTANT: the public author ISCHIA script used K=12 and stored:
#          pdac$cc_12 <- pdac$CompositionCluster_CC
#      Therefore "cc_12" is the published-composition solution to prioritize.
#      The current object-level CompositionCluster_CC may reflect a later
#      exploratory K solution and must NOT be assumed to equal the published CC.
#   4) Audit rctd_fullfinal and confirm Hepatocyte / Tumor Epithelial signals.
#   5) Generate descriptive HM coordinate maps for:
#          Hepatocytes
#          Tumor Epithelial cells
#          cc_12 (if present)
#
# IMPORTANT
#   - No SpatialEcoTyper inference is performed here.
#   - No tumor/liver boundary is defined here.
#   - No spot-level inferential statistics are performed.
# ==============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(ggplot2)
})

set.seed(20260831)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

INPUT_FILE <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362", "PDAC_Updated.rds"
)

STD_MANIFEST_DIR <- file.path(
  BASE, "data", "standardized", "01_panCancer_LM",
  "spatial", "GSE272362", "manifest"
)

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "GSE272362",
  "M5_2_3_1_manifest_CC_RCTD_audit"
)

TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

for (d in c(
  STD_MANIFEST_DIR,
  TABLE_DIR,
  PLOT_DIR,
  REPORT_DIR
)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

if (!file.exists(INPUT_FILE)) {
  stop("Input file not found: ", INPUT_FILE)
}

# ------------------------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------------------------

safe_unique1 <- function(x) {
  x <- unique(as.character(x[!is.na(x)]))
  if (length(x) == 0) return(NA_character_)
  if (length(x) == 1) return(x)
  paste(x, collapse = " | ")
}

top_values <- function(x, n = 20L) {
  xx <- as.character(x)
  xx[is.na(xx)] <- "<NA>"
  tt <- sort(table(xx), decreasing = TRUE)
  if (!length(tt)) return("")
  k <- min(n, length(tt))
  paste(
    paste0(names(tt)[seq_len(k)], " (n=", as.integer(tt[seq_len(k)]), ")"),
    collapse = " | "
  )
}

classify_section <- function(image_name) {
  if (grepl("^IU_PDA_HM", image_name)) return("HM")
  if (grepl("^IU_PDA_LNM", image_name)) return("LNM")
  if (grepl("^IU_PDA_NP", image_name)) return("NP")
  if (grepl("^IU_PDA_T", image_name)) return("PT")
  "Other"
}

site_from_type <- function(type) {
  if (type == "HM") return("Liver")
  if (type == "LNM") return("Lymph_node")
  if (type %in% c("PT", "NP")) return("Pancreas")
  NA_character_
}

get_layer <- function(obj, assay, layer = "data") {
  SeuratObject::LayerData(
    object = obj,
    assay = assay,
    layer = layer
  )
}

get_image_coords <- function(obj, image_name) {

  crd <- GetTissueCoordinates(obj[[image_name]])
  dt <- as.data.table(crd, keep.rownames = "Barcode")

  # Standardize coordinate column names robustly.
  coord_candidates_x <- intersect(
    c("x", "imagecol", "col", "pxl_col_in_fullres"),
    tolower(names(dt))
  )
  coord_candidates_y <- intersect(
    c("y", "imagerow", "row", "pxl_row_in_fullres"),
    tolower(names(dt))
  )

  nm_lower <- setNames(names(dt), tolower(names(dt)))

  if (length(coord_candidates_x) > 0 && length(coord_candidates_y) > 0) {
    xcol <- nm_lower[coord_candidates_x[1]]
    ycol <- nm_lower[coord_candidates_y[1]]
  } else {
    numeric_cols <- names(dt)[vapply(dt, is.numeric, logical(1))]
    if (length(numeric_cols) < 2) {
      stop("Could not identify two numeric spatial coordinate columns for ", image_name)
    }
    xcol <- numeric_cols[1]
    ycol <- numeric_cols[2]
  }

  out <- dt[, .(
    Barcode,
    X = as.numeric(get(xcol)),
    Y = as.numeric(get(ycol))
  )]

  out
}

# ------------------------------------------------------------------------------
# 2. Load object
# ------------------------------------------------------------------------------

message("Reading: ", INPUT_FILE)
t0 <- Sys.time()
obj <- readRDS(INPUT_FILE)
message(
  "Loaded in ",
  sprintf(
    "%.2f",
    as.numeric(difftime(Sys.time(), t0, units = "mins"))
  ),
  " min."
)

md <- obj[[]]
images <- Images(obj)

if (length(images) != 30) {
  warning("Expected 30 spatial images; observed ", length(images))
}

# ------------------------------------------------------------------------------
# 3. Build section manifest
# ------------------------------------------------------------------------------

manifest_list <- list()

for (im in images) {

  cells <- intersect(
    Cells(obj[[im]]),
    rownames(md)
  )

  if (length(cells) == 0) {
    warning("No metadata cells found for image: ", im)
    next
  }

  z <- md[cells, , drop = FALSE]

  patient <- if ("patient" %in% names(z)) {
    safe_unique1(z$patient)
  } else {
    NA_character_
  }

  sample_id2 <- if ("Sample_ID2" %in% names(z)) {
    safe_unique1(z$Sample_ID2)
  } else {
    NA_character_
  }

  slide_name <- if ("SlideName" %in% names(z)) {
    safe_unique1(z$SlideName)
  } else {
    NA_character_
  }

  orig_ident <- if ("orig.ident" %in% names(z)) {
    safe_unique1(z$orig.ident)
  } else {
    im
  }

  sample_type <- classify_section(im)

  manifest_list[[im]] <- data.table(
    Dataset = "GSE272362",
    ImageName = im,
    OrigIdent = orig_ident,
    Sample_ID2 = sample_id2,
    SlideName = slide_name,
    PatientID = patient,
    DiseaseStatus = sample_type,
    TissueSite = site_from_type(sample_type),
    nSpots = length(cells)
  )
}

manifest <- rbindlist(
  manifest_list,
  use.names = TRUE,
  fill = TRUE
)

manifest[
  ,
  PatientHasPT := PatientID %in%
    manifest[DiseaseStatus == "PT", unique(PatientID)]
]

manifest[
  ,
  PatientHasHM := PatientID %in%
    manifest[DiseaseStatus == "HM", unique(PatientID)]
]

manifest[
  ,
  Paired_PT_HM := PatientHasPT & PatientHasHM
]

manifest[
  ,
  SectionWithinPatientStatus := seq_len(.N),
  by = .(PatientID, DiseaseStatus)
]

manifest[
  ,
  nSectionsWithinPatientStatus := .N,
  by = .(PatientID, DiseaseStatus)
]

status_order <- c("PT", "HM", "LNM", "NP", "Other")

manifest[
  ,
  StatusOrder := match(DiseaseStatus, status_order)
]

manifest[
  ,
  PatientNumber := suppressWarnings(
    as.integer(sub("^PT_", "", PatientID))
  )
]

setorder(
  manifest,
  PatientNumber,
  StatusOrder,
  SectionWithinPatientStatus
)

# Standardized manifest
manifest_file <- file.path(
  STD_MANIFEST_DIR,
  "GSE272362_spatial_manifest.tsv"
)

fwrite(
  manifest,
  manifest_file,
  sep = "\t"
)

# Results copy
fwrite(
  manifest,
  file.path(
    TABLE_DIR,
    "GSE272362_spatial_manifest.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 4. Patient-level pairing table
# ------------------------------------------------------------------------------

patient_summary <- manifest[
  ,
  .(
    nPT = sum(DiseaseStatus == "PT"),
    nHM = sum(DiseaseStatus == "HM"),
    nLNM = sum(DiseaseStatus == "LNM"),
    nNP = sum(DiseaseStatus == "NP"),
    PT_sections = paste(
      ImageName[DiseaseStatus == "PT"],
      collapse = " | "
    ),
    HM_sections = paste(
      ImageName[DiseaseStatus == "HM"],
      collapse = " | "
    ),
    LNM_sections = paste(
      ImageName[DiseaseStatus == "LNM"],
      collapse = " | "
    ),
    NP_sections = paste(
      ImageName[DiseaseStatus == "NP"],
      collapse = " | "
    )
  ),
  by = PatientID
]

patient_summary[
  ,
  Paired_PT_HM := nPT > 0 & nHM > 0
]

patient_summary[
  ,
  MultipleHMSections := nHM > 1
]

patient_summary[
  ,
  PatientNumber := suppressWarnings(
    as.integer(sub("^PT_", "", PatientID))
  )
]

setorder(patient_summary, PatientNumber)

fwrite(
  patient_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_patient_pairing_summary.tsv"
  ),
  sep = "\t"
)

paired_patients <- patient_summary[
  Paired_PT_HM == TRUE
]

fwrite(
  paired_patients,
  file.path(
    TABLE_DIR,
    "GSE272362_paired_PT_HM_patients.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 5. Audit CC / ISCHIA metadata
# ------------------------------------------------------------------------------

cc_pattern <- paste(
  c(
    "^CompositionCluster_CC$",
    "^cc_[0-9]+$",
    "^CC_[0-9]+$",
    "ischia",
    "composition"
  ),
  collapse = "|"
)

cc_cols <- names(md)[
  grepl(
    cc_pattern,
    names(md),
    ignore.case = TRUE
  )
]

cc_audit <- if (length(cc_cols) > 0) {

  rbindlist(
    lapply(cc_cols, function(nm) {
      data.table(
        Column = nm,
        Class = paste(class(md[[nm]]), collapse = ";"),
        nUnique = uniqueN(md[[nm]], na.rm = FALSE),
        TopValues = top_values(md[[nm]], 25L)
      )
    }),
    use.names = TRUE,
    fill = TRUE
  )

} else {

  data.table(
    Column = character(),
    Class = character(),
    nUnique = integer(),
    TopValues = character()
  )
}

fwrite(
  cc_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_CC_metadata_audit.tsv"
  ),
  sep = "\t"
)

# Published author code used K=12 and stored cc_12.
published_cc_available <- "cc_12" %in% names(md)

# Compare current CompositionCluster_CC with stored k-specific solutions.
comparison_rows <- list()

if ("CompositionCluster_CC" %in% names(md)) {

  current <- as.character(md$CompositionCluster_CC)

  k_cols <- names(md)[
    grepl("^cc_[0-9]+$", names(md))
  ]

  for (nm in k_cols) {

    other <- as.character(md[[nm]])

    comparison_rows[[nm]] <- data.table(
      ComparedWith = nm,
      nUnique_CurrentCompositionCluster = uniqueN(current),
      nUnique_Compared = uniqueN(other),
      ExactLabelAgreementFraction = mean(
        current == other,
        na.rm = TRUE
      )
    )

    xt <- as.data.table(
      table(
        CurrentCompositionCluster = current,
        ComparedSolution = other,
        useNA = "ifany"
      )
    )

    xt <- xt[N > 0]
    xt[, ComparedWith := nm]

    fwrite(
      xt,
      file.path(
        TABLE_DIR,
        paste0(
          "GSE272362_CompositionCluster_vs_",
          nm,
          "_crosstab.tsv"
        )
      ),
      sep = "\t"
    )
  }
}

cc_comparison <- if (length(comparison_rows) > 0) {
  rbindlist(
    comparison_rows,
    use.names = TRUE,
    fill = TRUE
  )
} else {
  data.table()
}

fwrite(
  cc_comparison,
  file.path(
    TABLE_DIR,
    "GSE272362_current_CompositionCluster_comparison.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 6. Candidate pathology / boundary metadata already embedded in object
# ------------------------------------------------------------------------------

path_pattern <- paste(
  c(
    "path", "histo", "annot",
    "invas", "border", "interface",
    "margin", "region", "zone",
    "stroma", "tissue"
  ),
  collapse = "|"
)

path_cols <- names(md)[
  grepl(
    path_pattern,
    names(md),
    ignore.case = TRUE
  )
]

path_meta_audit <- if (length(path_cols) > 0) {

  rbindlist(
    lapply(path_cols, function(nm) {
      data.table(
        Column = nm,
        Class = paste(class(md[[nm]]), collapse = ";"),
        nUnique = uniqueN(md[[nm]], na.rm = FALSE),
        TopValues = top_values(md[[nm]], 20L)
      )
    }),
    fill = TRUE
  )

} else {
  data.table()
}

fwrite(
  path_meta_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_pathology_boundary_metadata_audit.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 7. RCTD assay audit
# ------------------------------------------------------------------------------

rctd_assays <- intersect(
  c(
    "rctd_full",
    "rctd_multi1",
    "rctd_full_all",
    "rctd_fullfinal"
  ),
  Assays(obj)
)

rctd_audit <- rbindlist(
  lapply(rctd_assays, function(a) {

    features <- rownames(obj[[a]])

    data.table(
      Assay = a,
      nFeatures = length(features),
      Features = paste(features, collapse = " | "),
      HasHepatocytes = "Hepatocytes" %in% features,
      HasTumorEpithelial = "Tumor Epithelial cells" %in% features
    )
  }),
  fill = TRUE
)

fwrite(
  rctd_audit,
  file.path(
    TABLE_DIR,
    "GSE272362_RCTD_assay_audit.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 8. rctd_fullfinal section-level summary
# ------------------------------------------------------------------------------

rctd_section_summary <- data.table()
hm_map_dt <- data.table()

if ("rctd_fullfinal" %in% Assays(obj)) {

  rctd_mat <- get_layer(
    obj,
    assay = "rctd_fullfinal",
    layer = "data"
  )

  needed_features <- intersect(
    c(
      "Hepatocytes",
      "Tumor Epithelial cells",
      "Normal Epithelial cells",
      "iCAF",
      "myCAF",
      "C1Q-TAM",
      "FCN1-TAM",
      "SPP1-TAM"
    ),
    rownames(rctd_mat)
  )

  section_rows <- list()
  hm_rows <- list()

  for (im in images) {

    cells <- intersect(
      Cells(obj[[im]]),
      colnames(rctd_mat)
    )

    if (length(cells) == 0) next

    vals <- lapply(
      needed_features,
      function(f) {
        x <- as.numeric(rctd_mat[f, cells])
        c(
          Mean = mean(x, na.rm = TRUE),
          Median = median(x, na.rm = TRUE),
          Q10 = as.numeric(quantile(x, 0.10, na.rm = TRUE)),
          Q90 = as.numeric(quantile(x, 0.90, na.rm = TRUE))
        )
      }
    )

    names(vals) <- needed_features

    tmp <- rbindlist(
      lapply(names(vals), function(f) {
        data.table(
          ImageName = im,
          DiseaseStatus = classify_section(im),
          Feature = f,
          Mean = vals[[f]]["Mean"],
          Median = vals[[f]]["Median"],
          Q10 = vals[[f]]["Q10"],
          Q90 = vals[[f]]["Q90"]
        )
      })
    )

    section_rows[[im]] <- tmp

    # HM coordinate maps for the two key independent localization signals.
    if (
      classify_section(im) == "HM" &&
      all(
        c("Hepatocytes", "Tumor Epithelial cells") %in%
          rownames(rctd_mat)
      )
    ) {

      coords <- get_image_coords(obj, im)
      common <- intersect(coords$Barcode, cells)

      if (length(common) > 0) {

        z <- coords[Barcode %in% common]

        z[, Hepatocytes := as.numeric(
          rctd_mat["Hepatocytes", Barcode]
        )]

        z[, TumorEpithelial := as.numeric(
          rctd_mat["Tumor Epithelial cells", Barcode]
        )]

        z[, ImageName := im]

        pat <- manifest[
          ImageName == im,
          PatientID
        ][1]

        z[, PatientID := pat]

        hm_rows[[im]] <- z
      }
    }
  }

  rctd_section_summary <- rbindlist(
    section_rows,
    use.names = TRUE,
    fill = TRUE
  )

  hm_map_dt <- rbindlist(
    hm_rows,
    use.names = TRUE,
    fill = TRUE
  )
}

fwrite(
  rctd_section_summary,
  file.path(
    TABLE_DIR,
    "GSE272362_RCTD_fullfinal_section_summary.tsv"
  ),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 9. HM coordinate maps: Hepatocytes / Tumor Epithelial
# ------------------------------------------------------------------------------

if (nrow(hm_map_dt) > 0) {

  map_long <- melt(
    hm_map_dt,
    id.vars = c(
      "Barcode",
      "X",
      "Y",
      "ImageName",
      "PatientID"
    ),
    measure.vars = c(
      "Hepatocytes",
      "TumorEpithelial"
    ),
    variable.name = "Signal",
    value.name = "Weight"
  )

  map_long[
    ,
    Signal := fifelse(
      Signal == "TumorEpithelial",
      "Tumor Epithelial cells",
      "Hepatocytes"
    )
  ]

  p_rctd <- ggplot(
    map_long,
    aes(
      x = X,
      y = Y,
      color = Weight
    )
  ) +
    geom_point(
      size = 0.35,
      alpha = 0.9
    ) +
    facet_grid(
      Signal ~ ImageName,
      scales = "free"
    ) +
    scale_color_viridis_c(
      option = "C",
      name = "RCTD\nweight"
    ) +
    labs(
      x = NULL,
      y = NULL,
      title = "GSE272362 hepatic metastases: independent RCTD localization signals",
      subtitle = "Hepatocytes mark host-liver-rich regions; Tumor Epithelial cells mark metastatic-lesion-rich regions."
    ) +
    theme_void(base_size = 8) +
    theme(
      strip.text.x = element_text(
        angle = 45,
        hjust = 0,
        size = 7
      ),
      strip.text.y = element_text(size = 8),
      legend.position = "right"
    )

  ggsave(
    file.path(
      PLOT_DIR,
      "GSE272362_HM_RCTD_Hepatocyte_TumorEpithelial_maps.png"
    ),
    p_rctd,
    width = 18,
    height = 6.5,
    dpi = 300
  )
}

# ------------------------------------------------------------------------------
# 10. Published cc_12 spatial map in HM sections, if available
# ------------------------------------------------------------------------------

cc12_spatial <- data.table()

if (published_cc_available) {

  cc_rows <- list()

  for (im in manifest[DiseaseStatus == "HM", ImageName]) {

    cells <- intersect(
      Cells(obj[[im]]),
      rownames(md)
    )

    if (length(cells) == 0) next

    coords <- get_image_coords(obj, im)
    common <- intersect(coords$Barcode, cells)

    z <- coords[Barcode %in% common]

    z[
      ,
      cc_12 := as.character(
        md[Barcode, "cc_12"]
      )
    ]

    z[, ImageName := im]

    cc_rows[[im]] <- z
  }

  cc12_spatial <- rbindlist(
    cc_rows,
    use.names = TRUE,
    fill = TRUE
  )

  fwrite(
    cc12_spatial,
    file.path(
      TABLE_DIR,
      "GSE272362_HM_cc12_spatial_coordinates.tsv.gz"
    ),
    sep = "\t"
  )

  if (nrow(cc12_spatial) > 0) {

    p_cc12 <- ggplot(
      cc12_spatial,
      aes(
        x = X,
        y = Y,
        color = cc_12
      )
    ) +
      geom_point(
        size = 0.35,
        alpha = 0.9
      ) +
      facet_wrap(
        ~ImageName,
        scales = "free",
        ncol = 4
      ) +
      labs(
        x = NULL,
        y = NULL,
        color = "Published\nCC (K=12)",
        title = "GSE272362 hepatic metastases: author K=12 compositional clusters",
        subtitle = "Uses stored cc_12 when available; CompositionCluster_CC is not assumed to be the published solution."
      ) +
      theme_void(base_size = 8) +
      theme(
        strip.text = element_text(size = 7),
        legend.position = "right"
      )

    ggsave(
      file.path(
        PLOT_DIR,
        "GSE272362_HM_author_cc12_maps.png"
      ),
      p_cc12,
      width = 12,
      height = 9,
      dpi = 300
    )
  }
}

# ------------------------------------------------------------------------------
# 11. Report
# ------------------------------------------------------------------------------

report_file <- file.path(
  REPORT_DIR,
  "GSE272362_M5_2_3_1_manifest_CC_RCTD_audit_report.txt"
)

sink(report_file)

cat("GSE272362 M5.2.3.1 — MANIFEST + AUTHOR CC / RCTD AUDIT\n")
cat("========================================================\n\n")

cat("SECTION COUNTS\n")
print(
  manifest[
    ,
    .(
      nSections = .N,
      nSpots = sum(nSpots)
    ),
    by = DiseaseStatus
  ]
)
cat("\n")

cat("PATIENT PAIRING SUMMARY\n")
print(patient_summary)
cat("\n")

cat("PAIRED PT-HM PATIENTS\n")
print(paired_patients)
cat("\n")

cat("IMPORTANT REPLICATE RULE\n")
cat(
  "If one patient has >1 HM section, those HM sections are NOT independent patients.\n",
  "They should be combined within patient or modeled as nested sections in later analyses.\n\n",
  sep = ""
)

cat("AUTHOR CC / ISCHIA METADATA\n")
print(cc_audit)
cat("\n")

cat("PUBLISHED CC STATUS\n")
cat("Public author ISCHIA code uses K=12 and stores pdac$cc_12.\n")
cat("cc_12 present in current PDAC_Updated.rds: ", published_cc_available, "\n\n", sep = "")

cat("CURRENT CompositionCluster_CC COMPARISON\n")
print(cc_comparison)
cat("\n")

cat("INTERPRETATION\n")
cat(
  "Do NOT assume current CompositionCluster_CC equals the published ecotype solution.\n",
  "Use cc_12 as the author-published compositional-cluster annotation if present.\n",
  "Other k-specific solutions can be retained only as technical history/sensitivity.\n\n",
  sep = ""
)

cat("PATHOLOGY / BOUNDARY-LIKE METADATA ALREADY EMBEDDED\n")
print(path_meta_audit)
cat("\n")

cat("RCTD ASSAY AUDIT\n")
print(rctd_audit)
cat("\n")

cat("NEXT DECISION FOR M5.2.3\n")
cat(
  "Primary independent boundary framework should be built from RCTD-based host-liver\n",
  "(Hepatocytes) and metastatic-lesion (Tumor Epithelial cells) localization.\n",
  "The author K=12 compositional clusters, especially the published invasive-border\n",
  "ecotype, should be used as an auxiliary/orthogonal validation layer rather than\n",
  "as the primary boundary definition.\n",
  sep = ""
)

sink()

message("M5.2.3.1 complete.")
message("Manifest: ", manifest_file)
message("Report: ", report_file)
message(
  "Paired patients: ",
  file.path(
    TABLE_DIR,
    "GSE272362_paired_PT_HM_patients.tsv"
  )
)
message(
  "CC audit: ",
  file.path(
    TABLE_DIR,
    "GSE272362_CC_metadata_audit.tsv"
  )
)
