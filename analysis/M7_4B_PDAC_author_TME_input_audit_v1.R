# ==============================================================================
# M7_4B_PDAC_author_TME_input_audit_v1.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7.4B pre-analysis audit of author Figure 4 TME resources
#
# PURPOSE
#   Before testing SE5 CAF/myCAF-TGFb anchoring across metastatic sites, inspect
#   the exact structure of the authors' released Figure 4 RData inputs:
#
#     Figure 4C_input.Rdata  -> myCAF score
#     Figure 4E_input.Rdata  -> apCAF score
#     Figure 4G_input.Rdata  -> TAMs-4 Angio score
#     Figure 4J_input.Rdata  -> TGFB1 association/correlation input
#     Figure 4K_input.Rdata  -> CXCL12 association/correlation input
#
#   The public Figure 4 code shows these objects are already processed analysis
#   inputs.  This audit asks whether they retain enough Sample / Patient / Site /
#   Region information for an SE-centered, cross-site analysis.
#
# IMPORTANT
#   This script performs NO SE/TME biological comparison.
#   It only audits author-released resources so that M7.4B does not silently
#   assume metadata fields or invent a site-specific analysis unsupported by
#   the released objects.
#
# VERSION: v1.0
# DATE: 2026-09-09
#
# VERSIONING RULE
#   Only script filenames carry _v1/_v2...
#   Output filenames remain unversioned unless the analysis itself changes.
# ==============================================================================

VERSION <- "M7_4B_PDAC_author_TME_input_audit_v1.0"
cat("Running ", VERSION, "\n", sep = "")

options(stringsAsFactors = FALSE)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"
figure4_dir <- file.path(
  source_root,
  "author_code",
  "Figure 4"
)

results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"

out_dir <- file.path(
  results_root,
  "M7_4B_author_TME_input_audit"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

expected_files <- data.frame(
  Panel = c(
    "4C",
    "4E",
    "4G",
    "4J",
    "4K"
  ),
  Filename = c(
    "Figure 4C_input.Rdata",
    "Figure 4E_input.Rdata",
    "Figure 4G_input.Rdata",
    "Figure 4J_input.Rdata",
    "Figure 4K_input.Rdata"
  ),
  BiologicalRole = c(
    "myCAF score",
    "apCAF score",
    "TAMs-4 Angio score",
    "TGFB1 association input",
    "CXCL12 association input"
  ),
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------------------
# 1. Package
# ------------------------------------------------------------------------------

if (!requireNamespace(
  "data.table",
  quietly = TRUE
)) {
  stop(
    "Missing required package: data.table"
  )
}

suppressPackageStartupMessages({
  library(data.table)
})

# ------------------------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------------------------

safe_write_tsv <- function(
  x,
  path
) {
  dt <- copy(
    as.data.table(
      x
    )
  )

  chr_cols <- names(
    dt
  )[
    vapply(
      dt,
      is.character,
      logical(1)
    )
  ]

  for (cc in chr_cols) {
    set(
      dt,
      j = cc,
      value = gsub(
        "[\t\r\n]+",
        " ",
        dt[[cc]],
        perl = TRUE
      )
    )
  }

  fwrite(
    dt,
    path,
    sep = "\t",
    quote = FALSE,
    na = "NA"
  )
}

compact_values <- function(
  x,
  max_n = 30L
) {
  y <- unique(
    as.character(
      x
    )
  )

  y <- y[
    !is.na(
      y
    )
  ]

  y <- sort(
    y
  )

  if (length(
    y
  ) == 0L) {
    return(
      ""
    )
  }

  if (length(
    y
  ) <= max_n) {
    return(
      paste(
        y,
        collapse = ";"
      )
    )
  }

  paste0(
    paste(
      y[
        seq_len(
          max_n
        )
      ],
      collapse = ";"
    ),
    ";...[",
    length(
      y
    ),
    " unique]"
  )
}

candidate_metadata_columns <- function(
  nms
) {
  patterns <- c(
    "sample",
    "patient",
    "^pt$",
    "patient_full",
    "tissue",
    "site",
    "organ",
    "region",
    "pair",
    "lineage",
    "treated",
    "treatment",
    "group",
    "type",
    "value",
    "score"
  )

  hit <- unique(
    unlist(
      lapply(
        patterns,
        function(
          p
        ) {
          grep(
            p,
            nms,
            ignore.case = TRUE,
            value = TRUE
          )
        }
      )
    )
  )

  hit
}

has_name_like <- function(
  nms,
  patterns
) {
  any(
    vapply(
      patterns,
      function(
        p
      ) {
        any(
          grepl(
            p,
            nms,
            ignore.case = TRUE
          )
        )
      },
      logical(
        1
      )
    )
  )
}

# ------------------------------------------------------------------------------
# 3. Locate the five author RData files
# ------------------------------------------------------------------------------

if (!dir.exists(
  figure4_dir
)) {
  stop(
    "Figure 4 author-code directory not found: ",
    figure4_dir
  )
}

file_audit <- as.data.table(
  expected_files
)

file_audit[
  ,
  Path := file.path(
    figure4_dir,
    Filename
  )
]

file_audit[
  ,
  Exists := file.exists(
    Path
  )
]

if (any(
  !file_audit$Exists
)) {
  stop(
    "Missing expected Figure 4 RData file(s): ",
    paste(
      file_audit[
        Exists == FALSE,
        Path
      ],
      collapse = "; "
    )
  )
}

# ------------------------------------------------------------------------------
# 4. Inspect each RData in an isolated environment
# ------------------------------------------------------------------------------

object_summary_list <- list()
column_profile_list <- list()
metadata_values_list <- list()
preview_list <- list()
panel_capability_list <- list()

object_idx <- 1L
column_idx <- 1L
metadata_idx <- 1L
preview_idx <- 1L
capability_idx <- 1L

for (i in seq_len(
  nrow(
    file_audit
  )
)) {
  panel <- file_audit$Panel[i]
  biological_role <- file_audit$BiologicalRole[i]
  rdata_file <- file_audit$Path[i]

  cat(
    "\n[",
    i,
    "/",
    nrow(
      file_audit
    ),
    "] Panel ",
    panel,
    " | ",
    biological_role,
    "\n",
    sep = ""
  )

  e <- new.env(
    parent = emptyenv()
  )

  loaded_names <- load(
    rdata_file,
    envir = e
  )

  if (length(
    loaded_names
  ) == 0L) {
    stop(
      "No object loaded from: ",
      rdata_file
    )
  }

  panel_has_data_frame <- FALSE
  panel_has_patient <- FALSE
  panel_has_sample <- FALSE
  panel_has_site <- FALSE
  panel_has_region <- FALSE
  panel_has_value <- FALSE

  for (object_name in loaded_names) {
    obj <- get(
      object_name,
      envir = e,
      inherits = FALSE
    )

    object_class <- paste(
      class(
        obj
      ),
      collapse = ";"
    )

    is_tabular <- is.data.frame(
      obj
    ) ||
      data.table::is.data.table(
        obj
      )

    n_row <- if (
      is_tabular
    ) {
      nrow(
        obj
      )
    } else {
      NA_integer_
    }

    n_col <- if (
      is_tabular
    ) {
      ncol(
        obj
      )
    } else {
      NA_integer_
    }

    object_summary_list[[object_idx]] <- data.table(
      Panel = panel,
      BiologicalRole = biological_role,
      File = basename(
        rdata_file
      ),
      ObjectName = object_name,
      Class = object_class,
      IsTabular = is_tabular,
      NRow = n_row,
      NCol = n_col
    )

    object_idx <- object_idx + 1L

    if (!is_tabular) {
      next
    }

    panel_has_data_frame <- TRUE

    dt <- as.data.table(
      obj
    )

    nms <- names(
      dt
    )

    panel_has_patient <- panel_has_patient ||
      has_name_like(
        nms,
        c(
          "patient",
          "^pt$"
        )
      )

    panel_has_sample <- panel_has_sample ||
      has_name_like(
        nms,
        c(
          "sample"
        )
      )

    panel_has_site <- panel_has_site ||
      has_name_like(
        nms,
        c(
          "site",
          "tissue",
          "organ"
        )
      )

    panel_has_region <- panel_has_region ||
      has_name_like(
        nms,
        c(
          "region",
          "pair"
        )
      )

    panel_has_value <- panel_has_value ||
      has_name_like(
        nms,
        c(
          "^value$",
          "score"
        )
      )

    # Column profile.
    for (cc in nms) {
      v <- dt[[cc]]

      column_profile_list[[column_idx]] <- data.table(
        Panel = panel,
        BiologicalRole = biological_role,
        ObjectName = object_name,
        Column = cc,
        Class = paste(
          class(
            v
          ),
          collapse = ";"
        ),
        N = length(
          v
        ),
        NMissing = sum(
          is.na(
            v
          )
        ),
        NUnique = uniqueN(
          v,
          na.rm = TRUE
        )
      )

      column_idx <- column_idx + 1L
    }

    # Values for likely metadata columns.
    metadata_cols <- candidate_metadata_columns(
      nms
    )

    for (cc in metadata_cols) {
      metadata_values_list[[metadata_idx]] <- data.table(
        Panel = panel,
        BiologicalRole = biological_role,
        ObjectName = object_name,
        Column = cc,
        NUnique = uniqueN(
          dt[[cc]],
          na.rm = TRUE
        ),
        Values = compact_values(
          dt[[cc]],
          max_n = 40L
        )
      )

      metadata_idx <- metadata_idx + 1L
    }

    # First 12 rows for exact inspection.
    pv <- copy(
      head(
        dt,
        12L
      )
    )

    pv[
      ,
      `:=`(
        AuditPanel = panel,
        AuditBiologicalRole = biological_role,
        AuditObjectName = object_name,
        AuditRow = seq_len(
          .N
        )
      )
    ]

    setcolorder(
      pv,
      c(
        "AuditPanel",
        "AuditBiologicalRole",
        "AuditObjectName",
        "AuditRow",
        setdiff(
          names(
            pv
          ),
          c(
            "AuditPanel",
            "AuditBiologicalRole",
            "AuditObjectName",
            "AuditRow"
          )
        )
      )
    )

    preview_list[[preview_idx]] <- pv
    preview_idx <- preview_idx + 1L
  }

  panel_capability_list[[capability_idx]] <- data.table(
    Panel = panel,
    BiologicalRole = biological_role,
    HasTabularObject = panel_has_data_frame,
    HasPatientLikeField = panel_has_patient,
    HasSampleLikeField = panel_has_sample,
    HasSiteOrTissueLikeField = panel_has_site,
    HasRegionOrPairLikeField = panel_has_region,
    HasValueOrScoreLikeField = panel_has_value,
    CanPotentiallySupportPatientLevel = (
      panel_has_data_frame &&
        panel_has_patient
    ),
    CanPotentiallySupportSiteLevel = (
      panel_has_data_frame &&
        panel_has_site
    ),
    CanPotentiallySupportPatientBySite = (
      panel_has_data_frame &&
        panel_has_patient &&
        panel_has_site
    )
  )

  capability_idx <- capability_idx + 1L
}

object_summary <- rbindlist(
  object_summary_list,
  fill = TRUE,
  use.names = TRUE
)

column_profile <- rbindlist(
  column_profile_list,
  fill = TRUE,
  use.names = TRUE
)

metadata_values <- rbindlist(
  metadata_values_list,
  fill = TRUE,
  use.names = TRUE
)

preview_all <- rbindlist(
  preview_list,
  fill = TRUE,
  use.names = TRUE
)

panel_capability <- rbindlist(
  panel_capability_list,
  fill = TRUE,
  use.names = TRUE
)

# ------------------------------------------------------------------------------
# 5. Targeted Figure-4 interpretation audit
# ------------------------------------------------------------------------------

# These expectations come directly from the released Figure 4 plotting code.
expected_regions <- data.table(
  Panel = c(
    "4C",
    "4E",
    "4G",
    "4J",
    "4K"
  ),
  ExpectedPlotVariable = c(
    "Region",
    "Region",
    "Region",
    "Pair",
    "Pair"
  ),
  ExpectedBiology = c(
    "myCAF",
    "apCAF",
    "TAMs-4 Angio",
    "TGFB1",
    "CXCL12"
  )
)

target_column_audit <- merge(
  expected_regions,
  panel_capability,
  by = "Panel",
  all.x = TRUE,
  all.y = FALSE
)

# ------------------------------------------------------------------------------
# 6. Save audit tables
# ------------------------------------------------------------------------------

safe_write_tsv(
  file_audit,
  file.path(
    out_dir,
    "M7_4B_author_Figure4_file_audit.tsv"
  )
)

safe_write_tsv(
  object_summary,
  file.path(
    out_dir,
    "M7_4B_author_Figure4_object_summary.tsv"
  )
)

safe_write_tsv(
  column_profile,
  file.path(
    out_dir,
    "M7_4B_author_Figure4_column_profile.tsv"
  )
)

safe_write_tsv(
  metadata_values,
  file.path(
    out_dir,
    "M7_4B_author_Figure4_metadata_values.tsv"
  )
)

safe_write_tsv(
  preview_all,
  file.path(
    out_dir,
    "M7_4B_author_Figure4_preview.tsv"
  )
)

safe_write_tsv(
  panel_capability,
  file.path(
    out_dir,
    "M7_4B_author_Figure4_capability.tsv"
  )
)

safe_write_tsv(
  target_column_audit,
  file.path(
    out_dir,
    "M7_4B_author_Figure4_target_audit.tsv"
  )
)

# ------------------------------------------------------------------------------
# 7. Human-readable report
# ------------------------------------------------------------------------------

report_lines <- c(
  paste0(
    "SCRIPT VERSION: ",
    VERSION
  ),
  "",
  "M7.4B author Figure 4 TME input audit",
  "=====================================",
  "",
  "[PURPOSE]",
  "Determine whether the released Figure 4 analysis inputs retain enough",
  "patient/sample/site metadata to support an SE-centered cross-site biological",
  "anchoring analysis of SE5 / SE7.",
  "",
  "[AUTHOR PANELS AUDITED]",
  "4C: myCAF score",
  "4E: apCAF score",
  "4G: TAMs-4 Angio score",
  "4J: TGFB1 association input",
  "4K: CXCL12 association input",
  "",
  "[FILE AUDIT]",
  paste(
    capture.output(
      print(
        file_audit
      )
    ),
    collapse = "\n"
  ),
  "",
  "[OBJECT SUMMARY]",
  paste(
    capture.output(
      print(
        object_summary
      )
    ),
    collapse = "\n"
  ),
  "",
  "[PANEL CAPABILITY]",
  paste(
    capture.output(
      print(
        panel_capability
      )
    ),
    collapse = "\n"
  ),
  "",
  "[LIKELY METADATA VALUES]",
  paste(
    capture.output(
      print(
        metadata_values
      )
    ),
    collapse = "\n"
  ),
  "",
  "[DECISION RULE]",
  "A. If myCAF/TGFb inputs retain Patient + Site information, M7.4B can first",
  "   test whether SE5 remodeling/spatial contrasts track those author-derived",
  "   stromal features at the patient-site level.",
  "",
  "B. If only Region + Value remain, the released Figure 4 inputs cannot support",
  "   the required cross-site patient-level anchoring. In that case, use the",
  "   public Visium expression matrices and frozen M7.3A regions to reconstruct",
  "   only the targeted myCAF/TGFb features needed for SE5.",
  "",
  "C. Do not broaden into a new all-cell/all-program screen. M7.4B remains a",
  "   targeted biological explanation of the already-prioritized SE5/SE7.",
  "",
  "[NEXT]",
  "Review the capability/metadata tables before writing the formal M7.4B",
  "biological-analysis script."
)

writeLines(
  report_lines,
  file.path(
    out_dir,
    "M7_4B_author_TME_input_audit_report.txt"
  )
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    out_dir,
    "M7_4B_author_TME_input_audit_sessionInfo.txt"
  )
)

cat(
  "\nCompleted: ",
  VERSION,
  "\n",
  sep = ""
)

cat(
  "Output directory: ",
  out_dir,
  "\n",
  sep = ""
)
