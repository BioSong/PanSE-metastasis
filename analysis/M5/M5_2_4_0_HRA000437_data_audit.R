#!/usr/bin/env Rscript

# ==============================================================================
# M5.2.4.0 — HRA000437 raw archive audit
#
# Script:
#   M5_2_4_0_HRA000437_data_audit.R
#
# PURPOSE
#   Audit the 12 downloaded HRA000437 spatial archives BEFORE extraction and
#   object construction.
#
# EXPECTED DESIGN
#   4 HCC patients, each with:
#     N = Adjacent
#     L = Leading Edge
#     T = Primary Tumor
#
#   Expected sample set:
#     HCC-1N / HCC-1L / HCC-1T
#     HCC-2N / HCC-2L / HCC-2T
#     HCC-3N / HCC-3L / HCC-3T
#     HCC-4N / HCC-4L / HCC-4T
#
# ANALYSIS ROLE
#   HRA000437 is NOT used as another broad discovery dataset.
#   It will be a focused contextual test of the GSE272362 result:
#
#     SE5: liver -> transition -> invasive-border progressive enrichment
#     SE7: transition-associated remodeling without consistent further
#          invasive-border gain
#
#   Therefore the HRA analysis will later focus on the paired:
#
#     Adjacent (N) -> Leading Edge (L) -> Primary Tumor (T)
#
#   All-9 SEs will remain as background.
#
# INPUT
#   ./SE_metastasis/data/source/01_panCancer_LM/spatial/HRA000437
#
# OUTPUT
#   ./SE_metastasis/results/01_panCancer_LM/
#     M5_liver_associated_common_SE/M5_2_spatial/HRA000437/
#     M5_2_4_0_data_audit/
#
# IMPORTANT
#   This script does NOT extract the archives.
#   It only inspects archive contents and writes a manifest.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

cat("\n============================================================\n")
cat("Running M5.2.4.0 — HRA000437 raw archive audit\n")
cat("============================================================\n\n")

# ==============================================================================
# 0. Paths
# ==============================================================================

BASE <- "./SE_metastasis"

SOURCE_DIR <- file.path(
  BASE,
  "data", "source", "01_panCancer_LM",
  "spatial", "HRA000437"
)

STANDARDIZED_DIR <- file.path(
  BASE,
  "data", "standardized", "01_panCancer_LM",
  "spatial", "HRA000437"
)

OUT_DIR <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_2_spatial", "HRA000437",
  "M5_2_4_0_data_audit"
)

TABLE_DIR  <- file.path(OUT_DIR, "tables")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(STANDARDIZED_DIR, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(SOURCE_DIR)) {
  stop("Source directory not found: ", SOURCE_DIR)
}

# ==============================================================================
# 1. Discover archives
# ==============================================================================

archives <- list.files(
  SOURCE_DIR,
  pattern = "\\.tar\\.gz$",
  full.names = TRUE
)

if (!length(archives)) {
  stop("No .tar.gz archives found in: ", SOURCE_DIR)
}

archive_dt <- data.table(
  ArchivePath = archives,
  ArchiveFile = basename(archives)
)

archive_dt[
  ,
  SampleID := sub("\\.tar\\.gz$", "", ArchiveFile)
]

# Parse HCC-1N etc.
archive_dt[
  ,
  PatientID := sub(
    "^(HCC-[0-9]+)[NLT]$",
    "\\1",
    SampleID
  )
]

archive_dt[
  ,
  RegionCode := sub(
    "^HCC-[0-9]+([NLT])$",
    "\\1",
    SampleID
  )
]

archive_dt[
  ,
  Region := fifelse(
    RegionCode == "N",
    "Adjacent",
    fifelse(
      RegionCode == "L",
      "LeadingEdge",
      fifelse(
        RegionCode == "T",
        "PrimaryTumor",
        NA_character_
      )
    )
  )
]

archive_dt[
  ,
  RegionOrder := match(
    RegionCode,
    c("N", "L", "T")
  )
]

archive_dt[
  ,
  FileSizeMB := round(
    file.info(ArchivePath)$size / 1024^2,
    2
  )
]

setorder(
  archive_dt,
  PatientID,
  RegionOrder
)

# ==============================================================================
# 2. Inspect archive contents without extraction
# ==============================================================================

content_list <- vector("list", nrow(archive_dt))

for (i in seq_len(nrow(archive_dt))) {

  f <- archive_dt$ArchivePath[i]
  sid <- archive_dt$SampleID[i]

  message(
    "[",
    i,
    "/",
    nrow(archive_dt),
    "] Inspecting ",
    sid
  )

  members <- tryCatch(
    utils::untar(
      f,
      list = TRUE
    ),
    error = function(e) {
      warning(
        "Could not inspect ",
        sid,
        ": ",
        conditionMessage(e)
      )
      character()
    }
  )

  if (!length(members)) {
    content_list[[i]] <- data.table(
      SampleID = sid,
      ArchiveMember = NA_character_
    )
  } else {
    content_list[[i]] <- data.table(
      SampleID = sid,
      ArchiveMember = members
    )
  }
}

contents <- rbindlist(
  content_list,
  use.names = TRUE,
  fill = TRUE
)

# ==============================================================================
# 3. Detect expected Visium / expression / image components
# ==============================================================================

detect_flag <- function(x, pattern) {
  any(
    grepl(
      pattern,
      x,
      ignore.case = TRUE
    ),
    na.rm = TRUE
  )
}

component_audit <- contents[
  ,
  .(
    nArchiveMembers = sum(!is.na(ArchiveMember)),

    HasMatrixMtx = detect_flag(
      ArchiveMember,
      "matrix\\.mtx(\\.gz)?$"
    ),

    HasBarcodes = detect_flag(
      ArchiveMember,
      "barcodes\\.tsv(\\.gz)?$"
    ),

    HasFeatures = detect_flag(
      ArchiveMember,
      "(features|genes)\\.tsv(\\.gz)?$"
    ),

    HasH5Expression = detect_flag(
      ArchiveMember,
      "filtered_feature_bc_matrix\\.h5$|raw_feature_bc_matrix\\.h5$"
    ),

    HasPositions = detect_flag(
      ArchiveMember,
      "tissue_positions|positions"
    ),

    HasScaleFactors = detect_flag(
      ArchiveMember,
      "scalefactors.*\\.json"
    ),

    HasLowresImage = detect_flag(
      ArchiveMember,
      "lowres.*\\.(png|jpg|jpeg)$"
    ),

    HasHiresImage = detect_flag(
      ArchiveMember,
      "hires.*\\.(png|jpg|jpeg)$"
    ),

    HasAnyImage = detect_flag(
      ArchiveMember,
      "\\.(png|jpg|jpeg|tif|tiff)$"
    )
  ),
  by = SampleID
]

manifest <- merge(
  archive_dt,
  component_audit,
  by = "SampleID",
  all.x = TRUE
)

setorder(
  manifest,
  PatientID,
  RegionOrder
)

# ==============================================================================
# 4. Check paired design completeness
# ==============================================================================

design_audit <- archive_dt[
  ,
  .(
    nRegions = uniqueN(RegionCode),
    HasN = any(RegionCode == "N"),
    HasL = any(RegionCode == "L"),
    HasT = any(RegionCode == "T"),
    CompleteNLT = all(
      c("N", "L", "T") %in% RegionCode
    )
  ),
  by = PatientID
]

# ==============================================================================
# 5. Write tables
# ==============================================================================

fwrite(
  manifest,
  file.path(
    TABLE_DIR,
    "HRA000437_archive_manifest.tsv"
  ),
  sep = "\t"
)

fwrite(
  contents,
  file.path(
    TABLE_DIR,
    "HRA000437_archive_contents.tsv"
  ),
  sep = "\t"
)

fwrite(
  design_audit,
  file.path(
    TABLE_DIR,
    "HRA000437_paired_design_audit.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "HRA000437_M5_2_4_0_data_audit_report.txt"
)

sink(report_file)

cat("HRA000437 M5.2.4.0 — RAW ARCHIVE AUDIT\n")
cat("========================================\n\n")

cat("SOURCE DIRECTORY\n")
cat(SOURCE_DIR, "\n\n")

cat("STANDARDIZED DESTINATION\n")
cat(STANDARDIZED_DIR, "\n\n")

cat("BIOLOGICAL DESIGN\n")
cat(
  "Focused paired liver-tumour spatial continuum:\n",
  "  N = Adjacent liver\n",
  "  L = Leading Edge\n",
  "  T = Primary Tumor\n\n",
  sep = ""
)

cat("ARCHIVE MANIFEST\n")
print(manifest)
cat("\n")

cat("PAIRED DESIGN AUDIT\n")
print(design_audit)
cat("\n")

cat("NEXT STEP\n")
cat(
  "If all four HCC patients contain complete N/L/T triplets and the archives\n",
  "contain usable spatial-expression components, proceed to standardized\n",
  "extraction/object construction. Do not yet run SE analysis in this step.\n",
  sep = ""
)

sink()

message("")
message("M5.2.4.0 complete.")
message("Main report:")
message("  ", report_file)
message("")
message("Priority tables:")
message(
  "  ",
  file.path(
    TABLE_DIR,
    "HRA000437_archive_manifest.tsv"
  )
)
message(
  "  ",
  file.path(
    TABLE_DIR,
    "HRA000437_paired_design_audit.tsv"
  )
)
