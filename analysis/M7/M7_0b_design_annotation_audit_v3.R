# ==============================================================================
# M7_0b_design_annotation_audit_v4.R
# Project: Role of spatial ecotypes in metastatic progression
# Module: M7 multi-organ PDAC design audit
#
# PURPOSE
#   Extend M7.0 metadata audit WITHOUT performing any SE analysis.
#   This script focuses on three questions:
#     1) Which same-organ repeated samples are explicitly supported as distinct loci?
#     2) Can peritoneal subsite (omentum / diaphragm / abdominal wall) be mapped?
#     3) What author-provided spatial / pathology / lineage annotations are actually
#        available in local Figure 1-5 scripts and RData objects, and can they be
#        traced back to sample / spot level?
#
# VERSION: v4.0
# DATE: 2026-09-08
#
# INPUTS
#   ./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025/
#       author_code/
#       41586_2025_8927_MOESM3_ESM.xlsx
#
#   ./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025/
#       M7_0_sample_manifest.tsv
#       M7_0_patient_manifest.tsv
#
# OUTPUTS
#   ./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025/
#       M7_0b_sample_design_annotation.tsv
#       M7_0b_same_organ_distinct_locus_pairs.tsv
#       M7_0b_peritoneal_subsite_candidates.tsv
#
#   ./SE_metastasis/reports/03_MultiOrgan/PDAC_Nature2025/
#       M7_0b_design_annotation_report.txt
#       M7_0b_supplement_keyword_hits.tsv
#       M7_0b_code_metadata_term_hits.tsv
#       M7_0b_code_external_inputs.tsv
#       M7_0b_rdata_object_inventory.tsv
#       M7_0b_rdata_metadata_fields.tsv
#       M7_0b_spot_level_annotation_candidates.tsv
#
# IMPORTANT RULES
#   - No SE analysis.
#   - No inference of peritoneal subsite unless the source explicitly maps it.
#   - "Different loci" is assigned only where the paper-level statement and
#     sample-level duplicated organ mapping uniquely agree.
#   - A/B/C/D/E suffixes are NOT interpreted biologically.
#   - A technical within-organ index may be assigned for bookkeeping only.
# ==============================================================================

VERSION <- "M7_0b_design_annotation_audit_v4.0"
cat("Running", VERSION, "\n")

# Self-parse sanity check: this executes before data access on the user's R.
.script_arg <- commandArgs(trailingOnly = FALSE)
.file_arg <- grep("^--file=", .script_arg, value = TRUE)
if (length(.file_arg) == 1L) {
  .this_file <- sub("^--file=", "", .file_arg)
  tryCatch(
    parse(file = .this_file),
    error = function(e) stop("Self-parse failed: ", conditionMessage(e))
  )
}

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required.")
  }
})
library(data.table)

# ------------------------------------------------------------------------------
# 0. Paths
# ------------------------------------------------------------------------------

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"
author_dir  <- file.path(source_root, "author_code")

std_dir <- "./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025"
rep_dir <- "./SE_metastasis/reports/03_MultiOrgan/PDAC_Nature2025"

sample_manifest_file  <- file.path(std_dir, "M7_0_sample_manifest.tsv")
patient_manifest_file <- file.path(std_dir, "M7_0_patient_manifest.tsv")

dir.create(std_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(file.exists(sample_manifest_file))
stopifnot(file.exists(patient_manifest_file))
stopifnot(dir.exists(author_dir))

# ------------------------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------------------------

norm_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  trimws(x)
}

norm_key <- function(x) {
  toupper(gsub("[^A-Z0-9]", "", norm_text(x)))
}

clean_colnames <- function(x) {
  x <- norm_text(x)
  x[x == ""] <- paste0("V", seq_len(sum(x == "")))
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  make.unique(x)
}

safe_write_tsv <- function(x, path) {
  dt <- copy(as.data.table(x))
  chr_cols <- names(dt)[vapply(dt, is.character, logical(1))]
  for (cc in chr_cols) {
    set(
      dt,
      j = cc,
      value = gsub("[\\t\\r\\n]+", " ", dt[[cc]], perl = TRUE)
    )
  }
  fwrite(dt, path, sep = "\t", quote = FALSE, na = "NA")
}

collapse_unique <- function(x, max_n = 12L) {
  x <- unique(norm_text(x))
  x <- x[x != ""]
  if (length(x) == 0) return(NA_character_)
  x <- x[seq_len(min(length(x), max_n))]
  paste(x, collapse = " | ")
}

find_first_col <- function(nms, patterns) {
  low <- tolower(nms)
  for (p in patterns) {
    hit <- which(grepl(p, low, perl = TRUE))
    if (length(hit) > 0) return(nms[hit[1]])
  }
  NA_character_
}

extract_patient <- function(x) {
  x <- norm_text(x)
  m <- regexec("(?i)Pt[-_ ]*([0-9]+)", x, perl = TRUE)
  z <- regmatches(x, m)
  out <- rep(NA_character_, length(x))
  ok <- lengths(z) >= 2
  out[ok] <- paste0("Pt-", vapply(z[ok], `[`, character(1), 2))
  out
}

extract_sample_label <- function(x) {
  x <- norm_text(x)
  # Match Pt-1A, Pt-13E, Pt3_Pri2, etc.
  pat <- "(?i)(Pt[-_ ]*[0-9]+[A-E]|Pt[0-9]+_Pri[23]|Pt-[0-9]+_Pri[23])"
  m <- regexec(pat, x, perl = TRUE)
  z <- regmatches(x, m)
  out <- rep(NA_character_, length(x))
  ok <- lengths(z) >= 2
  out[ok] <- vapply(z[ok], `[`, character(1), 2)
  out
}

classify_site_text <- function(x) {
  y <- toupper(norm_text(x))
  out <- rep(NA_character_, length(y))

  out[grepl("PRIMARY|(^|[^A-Z])PRI([^A-Z]|$)", y, perl = TRUE)] <- "Primary"
  out[grepl("LIVER[ _-]*MET|(^|[^A-Z])LIM([^A-Z]|$)", y, perl = TRUE)] <- "LiM"
  out[grepl("LUNG[ _-]*MET|(^|[^A-Z])LUM([^A-Z]|$)", y, perl = TRUE)] <- "LuM"
  out[grepl("PERITONE|(^|[^A-Z])PERM([^A-Z]|$)|OMENTUM|DIAPHRAGM|ABDOMINAL[ _-]*WALL",
            y, perl = TRUE)] <- "PerM"
  out
}

classify_peritoneal_subsite <- function(x) {
  y <- toupper(norm_text(x))
  out <- rep(NA_character_, length(y))
  out[grepl("OMENT", y)] <- "Omentum"
  out[grepl("DIAPHRAG", y)] <- "Diaphragm"
  out[grepl("ABDOMINAL[ _-]*WALL", y, perl = TRUE)] <- "Abdominal_wall"
  out
}

is_metadata_field <- function(nm) {
  grepl(
    "patient|pt_id|sample|site|tissue|organ|region|compartment|lineage|treated|treatment|orig.ident|barcode|spot|cell|cluster|caf|tumou?r|normal|juxta|peri",
    tolower(nm),
    perl = TRUE
  )
}

# ------------------------------------------------------------------------------
# 2. Read frozen M7.0 manifests
# ------------------------------------------------------------------------------

sample_manifest <- fread(sample_manifest_file, na.strings = c("NA", ""))
patient_manifest <- fread(patient_manifest_file, na.strings = c("NA", ""))

required_sample_cols <- c(
  "GSM", "SampleLabel", "PatientID", "Site", "MetastaticOrgan",
  "AnalysisCohort", "IsHumanStudySample", "IsPDX"
)
stopifnot(all(required_sample_cols %in% names(sample_manifest)))

# Keep only human samples for design audit.
human <- sample_manifest[IsHumanStudySample == TRUE & IsPDX == FALSE]

# ------------------------------------------------------------------------------
# 3. Same-organ repeated samples -> distinct-locus support
# ------------------------------------------------------------------------------

same_site_groups <- human[
  Site %chin% c("LiM", "LuM", "PerM"),
  .(
    nSamplesAtSite = .N,
    SampleLabels = paste(sort(SampleLabel), collapse = ";"),
    GSMs = paste(sort(GSM), collapse = ";")
  ),
  by = .(PatientID, Site)
][nSamplesAtSite > 1]

# Paper states that six patients had two samples from different loci within
# either liver or peritoneal metastases. If and only if the local manifest
# identifies exactly six duplicated metastatic-site patient groups, and all
# duplicated sites are LiM/PerM with exactly two samples, the mapping is unique.
paper_distinct_locus_design_supported <- (
  nrow(same_site_groups) == 6L &&
  all(same_site_groups$nSamplesAtSite == 2L) &&
  all(same_site_groups$Site %chin% c("LiM", "PerM")) &&
  uniqueN(same_site_groups$PatientID) == 6L
)

same_site_groups[, DistinctLociSupported := paper_distinct_locus_design_supported]
same_site_groups[, Evidence := ifelse(
  DistinctLociSupported,
  paste0(
    "Publication states six patients had two samples from different loci ",
    "within liver or peritoneal metastases; M7.0 manifest uniquely identifies ",
    "exactly six such duplicated patient-site groups."
  ),
  "Not uniquely resolved; manual review required."
)]

safe_write_tsv(
  same_site_groups,
  file.path(std_dir, "M7_0b_same_organ_distinct_locus_pairs.tsv")
)

# Enrich sample-level design annotation without overwriting M7.0.
sample_design <- copy(sample_manifest)
sample_design[, SameOrganMultiSample := FALSE]
sample_design[, DistinctLocusSupported := FALSE]
sample_design[, TechnicalLocusIndexWithinSite := NA_integer_]
sample_design[, LocusEvidence := NA_character_]
sample_design[, PeritonealSubsite := NA_character_]
sample_design[, PeritonealSubsiteEvidence := NA_character_]

for (i in seq_len(nrow(same_site_groups))) {
  pid <- same_site_groups$PatientID[i]
  ste <- same_site_groups$Site[i]
  idx <- which(sample_design$PatientID == pid & sample_design$Site == ste)

  # Technical index only; sorted by sample label, not biological chronology.
  ord <- order(sample_design$SampleLabel[idx])
  idx <- idx[ord]

  sample_design[idx, SameOrganMultiSample := TRUE]
  sample_design[idx, TechnicalLocusIndexWithinSite := seq_along(idx)]
  sample_design[idx, DistinctLocusSupported := same_site_groups$DistinctLociSupported[i]]
  sample_design[idx, LocusEvidence := same_site_groups$Evidence[i]]
}

# ------------------------------------------------------------------------------
# 4. Supplementary workbook deep keyword audit
# ------------------------------------------------------------------------------

xlsx_candidates <- list.files(
  source_root,
  pattern = "\\.xlsx$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

pref <- grep(
  "MOESM3_ESM\\.xlsx$|Supplementary.*Tables.*\\.xlsx$",
  xlsx_candidates,
  ignore.case = TRUE,
  value = TRUE
)

xlsx_file <- if (length(pref) > 0) {
  pref[1]
} else if (length(xlsx_candidates) > 0) {
  xlsx_candidates[1]
} else {
  NA_character_
}

supp_hits <- data.table(
  Workbook = character(),
  Sheet = character(),
  Row = integer(),
  Keywords = character(),
  RowText = character()
)
peritoneal_candidates <- data.table(
  Source = character(),
  Row = integer(),
  SampleLabelCandidate = character(),
  PatientIDCandidate = character(),
  PeritonealSubsite = character(),
  EvidenceText = character()
)

if (!is.na(xlsx_file)) {
  if (requireNamespace("readxl", quietly = TRUE)) {
    sheets <- readxl::excel_sheets(xlsx_file)

    keywords <- c(
      "omentum", "diaphragm", "abdominal wall",
      "liver metastasis", "lung metastasis", "peritoneal metastasis",
      "different loci", "locus", "lesion", "biopsy",
      "juxta", "peri", "tumor bed", "tumour bed", "distant normal",
      "classical", "basal", "intermediate"
    )

    for (sh in sheets) {
      raw <- tryCatch(
        as.data.table(readxl::read_excel(
          xlsx_file,
          sheet = sh,
          col_names = FALSE,
          .name_repair = "minimal"
        )),
        error = function(e) NULL
      )
      if (is.null(raw) || nrow(raw) == 0) next

      for (r in seq_len(nrow(raw))) {
        vals <- norm_text(unlist(raw[r], use.names = FALSE))
        row_text <- paste(vals[vals != ""], collapse = " | ")
        if (row_text == "") next

        low <- tolower(row_text)
        hit_kw <- keywords[vapply(
          keywords,
          function(k) grepl(tolower(k), low, fixed = TRUE),
          logical(1)
        )]

        if (length(hit_kw) > 0) {
          supp_hits <- rbind(
            supp_hits,
            data.table(
              Workbook = basename(xlsx_file),
              Sheet = sh,
              Row = r,
              Keywords = paste(hit_kw, collapse = ";"),
              RowText = row_text
            ),
            fill = TRUE
          )
        }

        subsite <- classify_peritoneal_subsite(row_text)
        if (!is.na(subsite)) {
          sample_guess <- extract_sample_label(row_text)
          patient_guess <- extract_patient(row_text)

          peritoneal_candidates <- rbind(
            peritoneal_candidates,
            data.table(
              Source = paste0("Supplement:", sh),
              Row = r,
              SampleLabelCandidate = sample_guess,
              PatientIDCandidate = patient_guess,
              PeritonealSubsite = subsite,
              EvidenceText = row_text
            ),
            fill = TRUE
          )
        }
      }
    }
  } else {
    warning("Package 'readxl' not installed; supplementary workbook audit skipped.")
  }
}

safe_write_tsv(
  supp_hits,
  file.path(rep_dir, "M7_0b_supplement_keyword_hits.tsv")
)

safe_write_tsv(
  peritoneal_candidates,
  file.path(std_dir, "M7_0b_peritoneal_subsite_candidates.tsv")
)

# Apply only explicit sample-level peritoneal subsite mappings.
if (nrow(peritoneal_candidates) > 0) {
  valid_subsite <- peritoneal_candidates[
    !is.na(SampleLabelCandidate) & SampleLabelCandidate != ""
  ]

  if (nrow(valid_subsite) > 0) {
    valid_subsite[, SampleKey := norm_key(SampleLabelCandidate)]

    for (sk in unique(valid_subsite$SampleKey)) {
      tmp <- valid_subsite[SampleKey == sk]
      subs <- unique(na.omit(tmp$PeritonealSubsite))

      if (length(subs) == 1L) {
        hit <- which(norm_key(sample_design$SampleLabel) == sk)
        if (length(hit) == 1L && sample_design$Site[hit] == "PerM") {
          sample_design[hit, PeritonealSubsite := subs]
          sample_design[hit, PeritonealSubsiteEvidence := paste(
            unique(tmp$Source),
            collapse = ";"
          )]
        }
      }
    }
  }
}

# ------------------------------------------------------------------------------
# 5. Scan author R scripts for metadata / spatial annotation terms
# ------------------------------------------------------------------------------

r_files <- list.files(
  author_dir,
  pattern = "\\.[Rr]$",
  recursive = TRUE,
  full.names = TRUE
)

code_hits <- data.table(
  File = character(),
  Line = integer(),
  Terms = character(),
  Code = character()
)
external_inputs <- data.table(
  Script = character(),
  Line = integer(),
  Function = character(),
  ReferencedPath = character(),
  ExistsLocally = logical()
)

metadata_terms <- c(
  "Site", "Tissue", "Region", "Pt_id", "Patient", "Sample",
  "Treated", "Lineage", "orig.ident",
  "juxta", "peri", "tumor bed", "tumour bed", "distant normal",
  "myCAF", "apCAF", "CAF", "plasma",
  "SpatialDimPlot", "SpatialFeaturePlot"
)

for (rf in r_files) {
  lines <- readLines(rf, warn = FALSE)
  rel <- sub(
    paste0("^", gsub("\\\\", "/", normalizePath(author_dir, mustWork = FALSE)), "/?"),
    "",
    gsub("\\\\", "/", normalizePath(rf, mustWork = FALSE))
  )

  for (ln in seq_along(lines)) {
    z <- lines[ln]
    hit_terms <- metadata_terms[vapply(
      metadata_terms,
      function(term) grepl(term, z, ignore.case = TRUE, fixed = TRUE),
      logical(1)
    )]

    if (length(hit_terms) > 0) {
      code_hits <- rbind(
        code_hits,
        data.table(
          File = rel,
          Line = ln,
          Terms = paste(hit_terms, collapse = ";"),
          Code = trimws(z)
        ),
        fill = TRUE
      )
    }
  }

  # Track external data object references used by author scripts.
  for (ln in seq_along(lines)) {
    z <- lines[ln]

    patterns <- list(
      load = 'load\\(["\']([^"\']+)["\']',
      readRDS = 'readRDS\\(["\']([^"\']+)["\']',
      fread = 'fread\\(["\']([^"\']+)["\']',
      read_csv = 'read\\.csv\\(["\']([^"\']+)["\']',
      read_table = 'read\\.table\\(["\']([^"\']+)["\']'
    )

    for (fun in names(patterns)) {
      m <- regexec(patterns[[fun]], z, perl = TRUE)
      hit <- regmatches(z, m)[[1]]
      if (length(hit) >= 2) {
        ref <- hit[2]

        # Try several local interpretations.
        candidates <- c(
          file.path(author_dir, ref),
          file.path(dirname(rf), ref),
          file.path(source_root, ref)
        )
        exists_local <- any(file.exists(candidates))

        external_inputs <- rbind(
          external_inputs,
          data.table(
            Script = rel,
            Line = ln,
            Function = fun,
            ReferencedPath = ref,
            ExistsLocally = exists_local
          ),
          fill = TRUE
        )
      }
    }
  }
}

safe_write_tsv(
  code_hits,
  file.path(rep_dir, "M7_0b_code_metadata_term_hits.tsv")
)

safe_write_tsv(
  unique(external_inputs),
  file.path(rep_dir, "M7_0b_code_external_inputs.tsv")
)

# ------------------------------------------------------------------------------
# 6. RData object inventory + metadata field audit
# ------------------------------------------------------------------------------

rdata_files <- list.files(
  author_dir,
  pattern = "\\.(rdata|rda)$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

rdata_inventory <- data.table(
  File = character(),
  Object = character(),
  Class = character(),
  Dim1 = integer(),
  Dim2 = integer(),
  Note = character()
)
rdata_fields <- data.table(
  File = character(),
  Object = character(),
  ObjectClass = character(),
  OriginType = character(),
  Field = character(),
  nRows = integer(),
  nUnique = integer(),
  Examples = character()
)
spot_candidates <- data.table()

inspect_df_metadata <- function(dt, source_file, object_name, object_class, origin_type) {
  out_fields <- data.table()
  out_spots <- data.table()

  if (nrow(dt) == 0 || ncol(dt) == 0) {
    return(list(fields = out_fields, spots = out_spots))
  }

  nms <- names(dt)
  meta_cols <- nms[vapply(nms, is_metadata_field, logical(1))]

  for (cc in meta_cols) {
    val <- dt[[cc]]
    out_fields <- rbind(
      out_fields,
      data.table(
        File = source_file,
        Object = object_name,
        ObjectClass = object_class,
        OriginType = origin_type,
        Field = cc,
        nRows = nrow(dt),
        nUnique = uniqueN(val, na.rm = TRUE),
        Examples = collapse_unique(val)
      ),
      fill = TRUE
    )
  }

  # Candidate spot/cell-level table if row count is substantial and metadata
  # contain at least one sample/patient/site/region-like field.
  key_cols <- nms[grepl(
    "patient|pt_id|sample|site|tissue|region|orig.ident|barcode|spot",
    tolower(nms),
    perl = TRUE
  )]

  if (nrow(dt) >= 50 && length(key_cols) > 0) {
    keep_cols <- unique(c(
      key_cols,
      nms[grepl("lineage|treated|treatment|compartment|cluster",
                tolower(nms), perl = TRUE)]
    ))

    tmp <- dt[, ..keep_cols]
    tmp[, SourceFile := source_file]
    tmp[, SourceObject := object_name]
    tmp[, OriginType := origin_type]

    # Keep a preview only; this audit should not explode output size.
    out_spots <- head(tmp, 5000)
  }

  list(fields = out_fields, spots = out_spots)
}

for (rf in rdata_files) {
  rel <- sub(
    paste0("^", gsub("\\\\", "/", normalizePath(author_dir, mustWork = FALSE)), "/?"),
    "",
    gsub("\\\\", "/", normalizePath(rf, mustWork = FALSE))
  )

  env <- new.env(parent = globalenv())

  load_warnings <- character()

  objs <- tryCatch(
    withCallingHandlers(
      load(rf, envir = env),
      warning = function(w) {
        load_warnings <<- c(load_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      rdata_inventory <<- rbind(
        rdata_inventory,
        data.table(
          File = rel,
          Object = NA_character_,
          Class = "LOAD_ERROR",
          Dim1 = NA_integer_,
          Dim2 = NA_integer_,
          Note = conditionMessage(e)
        ),
        fill = TRUE
      )
      character()
    }
  )

  if (length(load_warnings) > 0) {
    rdata_inventory <- rbind(
      rdata_inventory,
      data.table(
        File = rel,
        Object = NA_character_,
        Class = "LOAD_WARNING",
        Dim1 = NA_integer_,
        Dim2 = NA_integer_,
        Note = paste(unique(load_warnings), collapse = " | ")
      ),
      fill = TRUE
    )
  }

  for (nm in objs) {
    x <- env[[nm]]
    cls <- paste(class(x), collapse = ";")
    d <- dim(x)

    rdata_inventory <- rbind(
      rdata_inventory,
      data.table(
        File = rel,
        Object = nm,
        Class = cls,
        Dim1 = if (length(d) >= 1) d[1] else length(x),
        Dim2 = if (length(d) >= 2) d[2] else NA_integer_,
        Note = NA_character_
      ),
      fill = TRUE
    )

    # data.frame / data.table
    if (is.data.frame(x) || data.table::is.data.table(x)) {
      ans <- inspect_df_metadata(
        as.data.table(x),
        rel,
        nm,
        cls,
        "data.frame"
      )
      rdata_fields <- rbind(rdata_fields, ans$fields, fill = TRUE)
      spot_candidates <- rbind(spot_candidates, ans$spots, fill = TRUE)
    }

    # Matrix: inspect column / row names only as inventory, not biological metadata.
    if (is.matrix(x)) {
      if (!is.null(colnames(x))) {
        rdata_fields <- rbind(
          rdata_fields,
          data.table(
            File = rel,
            Object = nm,
            ObjectClass = cls,
            OriginType = "matrix_colnames",
            Field = "colnames",
            nRows = nrow(x),
            nUnique = length(unique(colnames(x))),
            Examples = collapse_unique(colnames(x))
          ),
          fill = TRUE
        )
      }
    }

    # Seurat / S4-like objects, only when metadata slot can be accessed safely.
    if (isS4(x)) {
      sn <- tryCatch(methods::slotNames(x), error = function(e) character())

      if ("meta.data" %in% sn) {
        md <- tryCatch(
          as.data.table(methods::slot(x, "meta.data"), keep.rownames = "RowName"),
          error = function(e) NULL
        )

        if (!is.null(md)) {
          ans <- inspect_df_metadata(
            md,
            rel,
            nm,
            cls,
            "S4_meta.data"
          )
          rdata_fields <- rbind(rdata_fields, ans$fields, fill = TRUE)
          spot_candidates <- rbind(spot_candidates, ans$spots, fill = TRUE)
        }
      }
    }
  }
}

safe_write_tsv(
  rdata_inventory,
  file.path(rep_dir, "M7_0b_rdata_object_inventory.tsv")
)

safe_write_tsv(
  rdata_fields,
  file.path(rep_dir, "M7_0b_rdata_metadata_fields.tsv")
)

safe_write_tsv(
  spot_candidates,
  file.path(rep_dir, "M7_0b_spot_level_annotation_candidates.tsv")
)

# ------------------------------------------------------------------------------
# 7. Save enriched design table
# ------------------------------------------------------------------------------

safe_write_tsv(
  sample_design,
  file.path(std_dir, "M7_0b_sample_design_annotation.tsv")
)

# ------------------------------------------------------------------------------
# 8. Summary report
# ------------------------------------------------------------------------------

n_subsite_resolved <- sample_design[
  Site == "PerM" & !is.na(PeritonealSubsite),
  .N
]

n_perM <- sample_design[Site == "PerM", .N]

n_rdata_region_fields <- rdata_fields[
  grepl("region|compartment", Field, ignore.case = TRUE),
  .N
]

n_rdata_site_fields <- rdata_fields[
  grepl("site|tissue|organ|sample|patient|pt_id", Field, ignore.case = TRUE),
  .N
]

missing_external <- if (nrow(external_inputs) > 0) {
  unique(external_inputs[ExistsLocally == FALSE, ReferencedPath])
} else {
  character()
}

local_rdata_references <- if (nrow(external_inputs) > 0) {
  unique(external_inputs[
    ExistsLocally == TRUE &
      grepl("\\.(rdata|rda)$", ReferencedPath, ignore.case = TRUE),
    ReferencedPath
  ])
} else {
  character()
}

report <- c(
  paste0("VERSION: ", VERSION),
  "",
  "M7.0b PDAC Nature 2025 design annotation audit",
  "================================================",
  "",
  "[1. SAME-ORGAN DISTINCT LOCI]",
  paste0("Duplicated metastatic patient-site groups in M7.0 manifest: ", nrow(same_site_groups)),
  paste0("Unique patients represented: ", uniqueN(same_site_groups$PatientID)),
  paste0("Paper-level 'different loci' statement uniquely matches local design: ",
         paper_distinct_locus_design_supported),
  "",
  if (nrow(same_site_groups) > 0) paste(capture.output(print(same_site_groups)), collapse = "\n") else "None",
  "",
  "[2. PERITONEAL SUBSITE]",
  paste0("PerM samples total: ", n_perM),
  paste0("PerM samples with explicit sample-level subsite resolved: ", n_subsite_resolved),
  paste0("Supplement keyword-hit rows: ", nrow(supp_hits)),
  paste0("Peritoneal subsite candidate rows: ", nrow(peritoneal_candidates)),
  "",
  "[3. AUTHOR CODE / RDATA ANNOTATION AVAILABILITY]",
  paste0("R scripts scanned: ", length(r_files)),
  paste0("Local RData/Rda files detected: ", length(rdata_files)),
  paste0("Locally available RData inputs explicitly referenced by scripts: ",
         length(local_rdata_references)),
  paste0("RData files scanned: ", length(rdata_files)),
  paste0("RData metadata-field records: ", nrow(rdata_fields)),
  paste0("Region/compartment-like metadata field records: ", n_rdata_region_fields),
  paste0("Site/tissue/sample/patient-like metadata field records: ", n_rdata_site_fields),
  paste0("Spot/cell-level annotation preview rows: ", nrow(spot_candidates)),
  "",
  "",
  "[RDATA SCAN DIAGNOSTIC]",
  if (length(local_rdata_references) > 0 && length(rdata_files) == 0) {
    paste0(
      "ERROR: ", length(local_rdata_references),
      " locally referenced RData files exist but RData scanner detected 0 files."
    )
  } else {
    "RData extension scan is internally consistent."
  },
  "",
  "[4. EXTERNAL AUTHOR OBJECTS REFERENCED BY CODE BUT NOT FOUND LOCALLY]",
  if (length(missing_external) > 0) {
    paste(missing_external, collapse = "\n")
  } else {
    "None detected."
  },
  "",
  "[INTERPRETATION RULES]",
  "1. Distinct-locus support is design-level evidence only; no lesion chronology is inferred.",
  "2. TechnicalLocusIndexWithinSite is bookkeeping only and has no biological meaning.",
  "3. Peritoneal subsite remains NA unless an explicit source maps the sample to omentum, diaphragm or abdominal wall.",
  "4. Presence of Region fields in Figure-level RData does not automatically mean a complete global spot-level annotation is available.",
  "5. Missing PDAC_combined.Rdata / PDAC_Pt.Rdata or similar author objects should be recorded as unavailable rather than reconstructed from assumptions.",
  "",
  "[NEXT DECISION]",
  "A. If sample-level PerM subsite mapping is recovered, retain it as a sensitivity/stratification field.",
  "B. If global or sample-traceable spot-level Region metadata are present, they can be reused for homologous spatial-context analysis.",
  "C. If only Figure-level summaries are available, rebuild spatial contexts from the GEO Visium data rather than reverse-engineering figure summaries."
)

writeLines(report, file.path(rep_dir, "M7_0b_design_annotation_report.txt"))

cat("\nCompleted:", VERSION, "\n")
cat("Main report:",
    file.path(rep_dir, "M7_0b_design_annotation_report.txt"), "\n")
cat("Enriched sample table:",
    file.path(std_dir, "M7_0b_sample_design_annotation.tsv"), "\n")
