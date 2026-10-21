# ==============================================================================
# M7_0_PDAC_multi_organ_manifest_audit_v3.R
# Project: Role of spatial ecotypes in metastatic progression
# Purpose:
#   Build a source-grounded PDAC Nature 2025 multi-organ sample/patient manifest
#   BEFORE any Spatial EcoTyper preprocessing or biological analysis.
#
# VERSION: v3.0
# Date: 2026-09-08
#
# Input root expected:
#   ./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025/
#     ├── author_code/
#     ├── GSE274557_RAW/
#     ├── 41586_2025_8927_MOESM3_ESM.xlsx   (or another supplementary xlsx)
#     └── ...
#
# Main outputs:
#   ./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025/
#     M7_0_sample_manifest.tsv
#     M7_0_patient_manifest.tsv
#     M7_0_local_file_index.tsv
#     M7_0_metadata_evidence_candidates.tsv
#
#   ./SE_metastasis/reports/03_MultiOrgan/PDAC_Nature2025/
#     M7_0_manifest_audit_report.txt
#     M7_0_supplement_sheet_audit.tsv
#     M7_0_rdata_object_audit.tsv
#     M7_0_unresolved_samples.tsv
#     M7_0_metadata_conflicts.tsv
#
# Rules:
#   - No biological analysis.
#   - No SE recovery.
#   - Missing metadata remain NA.
#   - Do not infer organ/site from A/B/C sample suffixes.
#   - Explicit labels Pri/Pri2/Pri3/LiM/LuM/PerM are allowed as source evidence.
#   - Human cohort checks are compared with the paper:
#       total human tissues = 55
#       Primary = 19, LiM = 16, LuM = 6, PerM = 14
#       core Visium analysis = 49 (13 primary + all 36 metastases)
#       additional primary multi-region samples = 6
#       12/13 patients have >=2 metastatic organs
#       5 patients have all 3 metastatic organs
#       6 patients have duplicated loci within liver or peritoneum
# ==============================================================================

VERSION <- "M7_0_PDAC_multi_organ_manifest_audit_v3.0"
cat("Running", VERSION, "\n")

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
raw_dir     <- file.path(source_root, "GSE274557_RAW")
author_dir  <- file.path(source_root, "author_code")

std_dir <- "./SE_metastasis/data/standardized/03_MultiOrgan/PDAC_Nature2025"
rep_dir <- "./SE_metastasis/reports/03_MultiOrgan/PDAC_Nature2025"

dir.create(std_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(rep_dir, recursive = TRUE, showWarnings = FALSE)

if (!dir.exists(source_root)) {
  stop("Source root not found: ", source_root)
}
if (!dir.exists(raw_dir)) {
  stop("GSE274557_RAW directory not found: ", raw_dir)
}
if (!dir.exists(author_dir)) {
  warning("author_code directory not found: ", author_dir)
}

# ------------------------------------------------------------------------------
# 1. Helpers
# ------------------------------------------------------------------------------

norm_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  x <- trimws(x)
  x
}

norm_key <- function(x) {
  x <- norm_text(x)
  toupper(gsub("[^A-Z0-9]", "", x))
}

clean_colnames <- function(x) {
  x <- norm_text(x)
  x[x == ""] <- paste0("V", which(x == ""))
  x <- gsub("[\r\n\t]+", " ", x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("^_+|_+$", "", x)
  make.unique(x)
}

safe_write_tsv <- function(x, path) {
  data.table::fwrite(as.data.table(x), path, sep = "\t", quote = FALSE, na = "NA")
}

first_matching_col <- function(nms, patterns) {
  if (length(nms) == 0) return(NA_character_)
  low <- tolower(nms)
  for (p in patterns) {
    hit <- which(grepl(p, low, perl = TRUE))
    if (length(hit) > 0) return(nms[hit[1]])
  }
  NA_character_
}

guess_patient_from_label <- function(x) {
  x <- norm_text(x)
  m <- regexec("(?i)Pt[-_ ]*([0-9]+)", x, perl = TRUE)
  z <- regmatches(x, m)
  out <- rep(NA_character_, length(x))
  ok <- lengths(z) >= 2
  out[ok] <- paste0("Pt-", vapply(z[ok], `[`, character(1), 2))
  out
}

site_from_explicit_text <- function(x) {
  # Only explicit biological labels are used. A/B/C are NOT interpreted.
  y <- toupper(norm_text(x))
  out <- rep(NA_character_, length(y))

  out[grepl("(^|[^A-Z])PRI([0-9]*)([^A-Z]|$)|PRIMARY", y, perl = TRUE)] <- "Primary"
  out[grepl("LIM|LIVER[ _-]*MET|(^|[^A-Z])LIVER([^A-Z]|$)", y, perl = TRUE)] <- "LiM"
  out[grepl("LUM|LUNG[ _-]*MET|(^|[^A-Z])LUNG([^A-Z]|$)", y, perl = TRUE)] <- "LuM"
  out[grepl("PERM|PERITONE|OMENTUM|DIAPHRAGM|ABDOMINAL[ _-]*WALL", y, perl = TRUE)] <- "PerM"

  out
}

organ_from_site <- function(site) {
  out <- rep(NA_character_, length(site))
  out[site == "Primary"] <- "Pancreas"
  out[site == "LiM"]     <- "Liver"
  out[site == "LuM"]     <- "Lung"
  out[site == "PerM"]    <- "Peritoneum"
  out
}

# ------------------------------------------------------------------------------
# 2. Local GEO file index
# ------------------------------------------------------------------------------

all_local_files <- list.files(
  source_root,
  recursive = TRUE,
  full.names = TRUE,
  include.dirs = FALSE
)

local_index <- data.table(
  FilePath = all_local_files,
  FileName = basename(all_local_files)
)
local_index[, FileSizeBytes := file.info(FilePath)$size]
local_index[, FileExt := tolower(tools::file_ext(FileName))]
root_norm <- normalizePath(source_root, winslash = "/", mustWork = FALSE)
file_norm <- normalizePath(local_index$FilePath, winslash = "/", mustWork = FALSE)
local_index[, RelativePath := ifelse(
  startsWith(file_norm, paste0(root_norm, "/")),
  substring(file_norm, nchar(root_norm) + 2L),
  file_norm
)]
safe_write_tsv(local_index, file.path(std_dir, "M7_0_local_file_index.tsv"))

h5_files <- list.files(
  raw_dir,
  pattern = "_filtered_feature_bc_matrix\\.h5$",
  full.names = TRUE,
  recursive = FALSE
)

if (length(h5_files) == 0) {
  stop("No *_filtered_feature_bc_matrix.h5 files found under: ", raw_dir)
}

geo <- data.table(
  H5Path = h5_files,
  H5File = basename(h5_files)
)

geo[, GSM := sub("_.*$", "", H5File)]
geo[, SampleLabel := sub("^[^_]+_", "", H5File)]
geo[, SampleLabel := sub("_filtered_feature_bc_matrix\\.h5$", "", SampleLabel)]
geo[, SampleKey := norm_key(SampleLabel)]
geo[, PatientID := guess_patient_from_label(SampleLabel)]
geo[, IsPDX := grepl("PDX", SampleLabel, ignore.case = TRUE)]

# Companion files
geo[, SpatialArchive := file.path(
  raw_dir,
  paste0(GSM, "_", SampleLabel, "_spatial.tar.gz")
)]
geo[, HasSpatialArchive := file.exists(SpatialArchive)]

# Images are not named perfectly consistently, so check by GSM prefix.
image_files <- list.files(raw_dir, pattern = "\\.(jpg|jpeg|tif|tiff)\\.gz$", full.names = TRUE, ignore.case = TRUE)
image_dt <- data.table(ImagePath = image_files, ImageFile = basename(image_files))
image_dt[, GSM := sub("_.*$", "", ImageFile)]
img_count <- image_dt[, .(nImageFiles = .N), by = GSM]
geo <- merge(geo, img_count, by = "GSM", all.x = TRUE, sort = FALSE)
geo[is.na(nImageFiles), nImageFiles := 0L]
geo[, HasImage := nImageFiles > 0]

# Explicit labels in filename: Pri2/Pri3 or PDX.
geo[, Site_filename_explicit := site_from_explicit_text(SampleLabel)]

# Primary multi-region samples explicitly identified by "Pri2"/"Pri3".
geo[, IsAdditionalPrimaryExplicit := grepl("(?i)Pri[23]", SampleLabel, perl = TRUE)]

# Paper treatment grouping.
geo[, TreatmentGroup := fifelse(
  PatientID %chin% paste0("Pt-", 1:5), "Treatment-naive",
  fifelse(PatientID %chin% paste0("Pt-", 6:13), "Chemotherapy-exposed", NA_character_)
)]

# ------------------------------------------------------------------------------
# 3. Supplementary workbook audit
# ------------------------------------------------------------------------------

xlsx_candidates <- list.files(
  source_root,
  pattern = "\\.xlsx$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

# Prefer the Nature supplementary workbook shown in the user's directory.
pref <- grep("MOESM3_ESM\\.xlsx$|Supplementary.*Tables.*\\.xlsx$", xlsx_candidates,
             ignore.case = TRUE, value = TRUE)
xlsx_file <- if (length(pref) > 0) pref[1] else if (length(xlsx_candidates) > 0) xlsx_candidates[1] else NA_character_

sheet_audit <- data.table()
supp_candidate_rows <- data.table()

read_excel_raw <- NULL
get_sheet_names <- NULL

if (!is.na(xlsx_file)) {
  if (requireNamespace("readxl", quietly = TRUE)) {
    get_sheet_names <- function(path) readxl::excel_sheets(path)
    read_excel_raw <- function(path, sheet) {
      as.data.table(readxl::read_excel(path, sheet = sheet, col_names = FALSE))
    }
  } else if (requireNamespace("openxlsx", quietly = TRUE)) {
    get_sheet_names <- function(path) openxlsx::getSheetNames(path)
    read_excel_raw <- function(path, sheet) {
      as.data.table(openxlsx::read.xlsx(path, sheet = sheet, colNames = FALSE, skipEmptyRows = FALSE))
    }
  } else {
    warning("Supplementary xlsx found, but neither readxl nor openxlsx is installed. Workbook audit skipped.")
  }
}

detect_header_row <- function(raw_dt, max_scan = 25) {
  if (nrow(raw_dt) == 0) return(1L)
  nr <- min(max_scan, nrow(raw_dt))
  scores <- numeric(nr)
  for (i in seq_len(nr)) {
    vals <- tolower(paste(norm_text(unlist(raw_dt[i])), collapse = " | "))
    keys <- c("patient", "sample", "tissue", "site", "organ",
              "treatment", "metasta", "visium", "specimen")
    scores[i] <- sum(vapply(
      keys,
      function(k) grepl(k, vals, perl = TRUE),
      logical(1)
    ))
  }
  which.max(scores)
}

if (!is.null(read_excel_raw) && !is.na(xlsx_file)) {
  sheets <- get_sheet_names(xlsx_file)

  for (sh in sheets) {
    raw <- tryCatch(read_excel_raw(xlsx_file, sh), error = function(e) NULL)
    if (is.null(raw) || nrow(raw) == 0) next

    hrow <- detect_header_row(raw)
    header <- clean_colnames(unlist(raw[hrow]))
    dat <- copy(raw[(hrow + 1L):nrow(raw)])
    setnames(dat, header[seq_len(ncol(dat))])

    # Drop completely empty rows.
    if (nrow(dat) > 0) {
      keep <- apply(as.data.frame(dat), 1, function(z) any(norm_text(z) != ""))
      dat <- dat[keep]
    }

    nms <- names(dat)
    pcol <- first_matching_col(nms, c("^patient", "patient_id", "^pt$", "case"))
    scol <- first_matching_col(nms, c("^sample", "sample_id", "specimen", "biopsy", "section"))
    tcol <- first_matching_col(nms, c("tissue", "site", "organ", "origin", "lesion"))
    trcol <- first_matching_col(nms, c("treatment", "therapy", "chemo"))

    samplelike <- 0L
    sitelike <- 0L
    if (!is.na(scol)) samplelike <- sum(grepl("(?i)Pt[-_ ]*[0-9]+", norm_text(dat[[scol]]), perl = TRUE))
    if (!is.na(tcol)) sitelike <- sum(!is.na(site_from_explicit_text(dat[[tcol]])))

    sheet_audit <- rbind(
      sheet_audit,
      data.table(
        Workbook = basename(xlsx_file),
        Sheet = sh,
        HeaderRowGuess = hrow,
        nRows = nrow(dat),
        nCols = ncol(dat),
        PatientCol = pcol,
        SampleCol = scol,
        TissueSiteCol = tcol,
        TreatmentCol = trcol,
        nSampleLikeValues = samplelike,
        nExplicitSiteValues = sitelike
      ),
      fill = TRUE
    )

    # Build candidate evidence rows only when at least sample/patient plus site info is present.
    if ((!is.na(scol) || !is.na(pcol)) && !is.na(tcol)) {
      tmp <- data.table(
        EvidenceSource = paste0("Supplement:", sh),
        EvidenceFile = basename(xlsx_file),
        RawPatient = if (!is.na(pcol)) norm_text(dat[[pcol]]) else NA_character_,
        RawSample  = if (!is.na(scol)) norm_text(dat[[scol]]) else NA_character_,
        RawSite    = norm_text(dat[[tcol]]),
        RawTreatment = if (!is.na(trcol)) norm_text(dat[[trcol]]) else NA_character_
      )
      tmp[, PatientID := guess_patient_from_label(
        fifelse(!is.na(RawPatient) & RawPatient != "", RawPatient, RawSample)
      )]
      tmp[, SampleKey := norm_key(RawSample)]
      tmp[, Site := site_from_explicit_text(RawSite)]
      tmp <- tmp[!is.na(Site) | !is.na(PatientID) | SampleKey != ""]
      supp_candidate_rows <- rbind(supp_candidate_rows, tmp, fill = TRUE)
    }

    # Save preview of every sheet for manual traceability.
    preview_path <- file.path(
      rep_dir,
      paste0("M7_0_supp_preview_", gsub("[^A-Za-z0-9]+", "_", sh), ".tsv")
    )
    safe_write_tsv(head(dat, 100), preview_path)
  }
}

safe_write_tsv(sheet_audit, file.path(rep_dir, "M7_0_supplement_sheet_audit.tsv"))

# ------------------------------------------------------------------------------
# 4. Audit author RData/Rdata files and extract candidate sample-site evidence
# ------------------------------------------------------------------------------

rdata_files <- character()
if (dir.exists(author_dir)) {
  rdata_files <- list.files(
    author_dir,
    pattern = "\\.(RData|rdata|RDATA)$",
    recursive = TRUE,
    full.names = TRUE
  )
}

rdata_audit <- data.table()
rdata_candidate_rows <- data.table()

extract_candidate_from_df <- function(obj, source_name, object_name) {
  dt <- as.data.table(obj)
  if (nrow(dt) == 0 || ncol(dt) == 0) return(data.table())

  nms <- names(dt)
  pcol <- first_matching_col(nms, c("^patient", "patient_id", "^pt$", "case"))
  scol <- first_matching_col(nms, c("^sample", "sample_id", "specimen", "biopsy", "section", "orig.ident"))
  tcol <- first_matching_col(nms, c("tissue", "site", "organ", "origin", "lesion", "group"))

  if (is.na(tcol)) return(data.table())

  # If sample column is missing, inspect character columns for Pt-* values.
  if (is.na(scol)) {
    char_cols <- nms[vapply(dt, function(z) is.character(z) || is.factor(z), logical(1))]
    if (length(char_cols) > 0) {
      score <- vapply(char_cols, function(cc) {
        sum(grepl("(?i)Pt[-_ ]*[0-9]+", norm_text(dt[[cc]]), perl = TRUE))
      }, numeric(1))
      if (max(score, na.rm = TRUE) > 0) scol <- char_cols[which.max(score)]
    }
  }

  if (is.na(scol) && is.na(pcol)) return(data.table())

  out <- data.table(
    EvidenceSource = paste0("RData:", object_name),
    EvidenceFile = source_name,
    RawPatient = if (!is.na(pcol)) norm_text(dt[[pcol]]) else NA_character_,
    RawSample = if (!is.na(scol)) norm_text(dt[[scol]]) else NA_character_,
    RawSite = norm_text(dt[[tcol]]),
    RawTreatment = NA_character_
  )
  out[, PatientID := guess_patient_from_label(
    fifelse(!is.na(RawPatient) & RawPatient != "", RawPatient, RawSample)
  )]
  out[, SampleKey := norm_key(RawSample)]
  out[, Site := site_from_explicit_text(RawSite)]
  out <- out[!is.na(Site)]
  out
}

for (rf in rdata_files) {
  env <- new.env(parent = emptyenv())
  objs <- tryCatch(load(rf, envir = env), error = function(e) character())

  for (nm in objs) {
    x <- env[[nm]]
    cls <- paste(class(x), collapse = ";")
    dims <- dim(x)
    nr <- if (length(dims) >= 1) dims[1] else length(x)
    nc <- if (length(dims) >= 2) dims[2] else NA_integer_

    rdata_audit <- rbind(
      rdata_audit,
      data.table(
        File = sub(paste0("^", gsub("\\\\", "/", normalizePath(author_dir, mustWork = FALSE)), "/?"),
                   "", gsub("\\\\", "/", normalizePath(rf, mustWork = FALSE))),
        Object = nm,
        Class = cls,
        nRow_or_Length = nr,
        nCol = nc
      ),
      fill = TRUE
    )

    if (is.data.frame(x) || data.table::is.data.table(x)) {
      cand <- tryCatch(
        extract_candidate_from_df(x, basename(rf), nm),
        error = function(e) data.table()
      )
      rdata_candidate_rows <- rbind(rdata_candidate_rows, cand, fill = TRUE)
    }
  }
}

safe_write_tsv(rdata_audit, file.path(rep_dir, "M7_0_rdata_object_audit.tsv"))

# ------------------------------------------------------------------------------
# 5. Combine metadata evidence
# ------------------------------------------------------------------------------

evidence <- rbind(
  supp_candidate_rows,
  rdata_candidate_rows,
  fill = TRUE
)

# Add explicit filename evidence (only explicit Pri/LiM/LuM/PerM text).
file_evidence <- geo[!is.na(Site_filename_explicit), .(
  EvidenceSource = "Filename_explicit_label",
  EvidenceFile = H5File,
  RawPatient = PatientID,
  RawSample = SampleLabel,
  RawSite = Site_filename_explicit,
  RawTreatment = TreatmentGroup,
  PatientID = PatientID,
  SampleKey = SampleKey,
  Site = Site_filename_explicit
)]
evidence <- rbind(evidence, file_evidence, fill = TRUE)

# Remove empty evidence and de-duplicate.
evidence <- unique(evidence[
  (!is.na(PatientID) | SampleKey != "") & !is.na(Site)
])

safe_write_tsv(evidence, file.path(std_dir, "M7_0_metadata_evidence_candidates.tsv"))

# ------------------------------------------------------------------------------
# 6. Resolve sample site using source evidence
# ------------------------------------------------------------------------------

sample_manifest <- copy(geo)

# For each GEO sample, find candidate evidence by normalized sample key.
candidate_by_sample <- evidence[
  SampleKey != "",
  .(
    CandidateSites = paste(sort(unique(na.omit(Site))), collapse = ";"),
    nCandidateSites = uniqueN(na.omit(Site)),
    SiteEvidenceSources = paste(sort(unique(EvidenceSource[!is.na(Site)])), collapse = ";")
  ),
  by = SampleKey
]

sample_manifest <- merge(
  sample_manifest,
  candidate_by_sample,
  by = "SampleKey",
  all.x = TRUE,
  sort = FALSE
)

sample_manifest[, Site := fifelse(
  !is.na(nCandidateSites) & nCandidateSites == 1L,
  CandidateSites,
  NA_character_
)]

# If no resolved evidence but filename contains explicit Pri/Pri2/Pri3/LiM/LuM/PerM, use it.
sample_manifest[is.na(Site) & !is.na(Site_filename_explicit),
                `:=`(Site = Site_filename_explicit,
                     SiteEvidenceSources = "Filename_explicit_label")]

sample_manifest[, MetastaticOrgan := organ_from_site(Site)]

# Core-vs-additional classification:
# The six Pri2/Pri3 human samples are explicitly additional primary regions.
sample_manifest[, AnalysisCohort := fifelse(
  IsPDX, "PDX_validation",
  fifelse(IsAdditionalPrimaryExplicit, "Additional_primary_multiregion", "Core49_candidate")
)]

# For human samples, only after Site is resolved.
sample_manifest[, DiseaseStatus := fifelse(
  Site == "Primary", "Primary",
  fifelse(Site %chin% c("LiM", "LuM", "PerM"), "Metastasis", NA_character_)
)]

# Distinguish sample from lesion. Do not claim distinct lesion without explicit source.
sample_manifest[, LesionID := NA_character_]
sample_manifest[, DistinctLesionConfirmed := NA]

# Human-only flag.
sample_manifest[, IsHumanStudySample := !IsPDX]

# Evidence conflict flag.
sample_manifest[, SiteConflict := !is.na(nCandidateSites) & nCandidateSites > 1L]

# Local file availability.
sample_manifest[, H5Exists := file.exists(H5Path)]

# Arrange columns.
setcolorder(sample_manifest, c(
  "GSM", "SampleLabel", "PatientID", "Site", "DiseaseStatus", "MetastaticOrgan",
  "AnalysisCohort", "TreatmentGroup", "IsHumanStudySample", "IsPDX",
  "LesionID", "DistinctLesionConfirmed",
  "SiteEvidenceSources", "CandidateSites", "nCandidateSites", "SiteConflict",
  "H5File", "H5Exists", "HasSpatialArchive", "nImageFiles", "HasImage",
  "H5Path", "SpatialArchive", "SampleKey",
  "Site_filename_explicit", "IsAdditionalPrimaryExplicit"
))

safe_write_tsv(sample_manifest, file.path(std_dir, "M7_0_sample_manifest.tsv"))

# ------------------------------------------------------------------------------
# 7. Patient-level design manifest
# ------------------------------------------------------------------------------

human <- sample_manifest[IsHumanStudySample == TRUE]

patient_manifest <- human[, .(
  TreatmentGroup = unique(na.omit(TreatmentGroup))[1],
  nSamples = .N,
  nPrimary = sum(Site == "Primary", na.rm = TRUE),
  nLiM = sum(Site == "LiM", na.rm = TRUE),
  nLuM = sum(Site == "LuM", na.rm = TRUE),
  nPerM = sum(Site == "PerM", na.rm = TRUE),
  nUnresolvedSite = sum(is.na(Site)),
  HasPrimary = any(Site == "Primary", na.rm = TRUE),
  HasLiM = any(Site == "LiM", na.rm = TRUE),
  HasLuM = any(Site == "LuM", na.rm = TRUE),
  HasPerM = any(Site == "PerM", na.rm = TRUE),
  nMetastaticOrgans = sum(c(
    any(Site == "LiM", na.rm = TRUE),
    any(Site == "LuM", na.rm = TRUE),
    any(Site == "PerM", na.rm = TRUE)
  )),
  HasSameOrganMultiSample = any(c(
    sum(Site == "LiM", na.rm = TRUE) > 1,
    sum(Site == "LuM", na.rm = TRUE) > 1,
    sum(Site == "PerM", na.rm = TRUE) > 1
  )),
  nCore49Candidate = sum(AnalysisCohort == "Core49_candidate"),
  nAdditionalPrimary = sum(AnalysisCohort == "Additional_primary_multiregion")
), by = PatientID]

patient_manifest[, HasAll3MetSites := HasLiM & HasLuM & HasPerM]
patient_manifest[, HasPrimaryPlus2MetOrgans := HasPrimary & nMetastaticOrgans >= 2]
patient_manifest[, HasPrimaryPlusAll3MetSites := HasPrimary & HasAll3MetSites]

patient_manifest[, PatientOrder := suppressWarnings(as.integer(sub("Pt-", "", PatientID)))]
setorder(patient_manifest, PatientOrder, na.last = TRUE)
patient_manifest[, PatientOrder := NULL]
safe_write_tsv(patient_manifest, file.path(std_dir, "M7_0_patient_manifest.tsv"))

# ------------------------------------------------------------------------------
# 8. Conflicts / unresolved
# ------------------------------------------------------------------------------

conflicts <- sample_manifest[SiteConflict == TRUE]
unresolved <- sample_manifest[IsHumanStudySample == TRUE & is.na(Site)]

safe_write_tsv(conflicts, file.path(rep_dir, "M7_0_metadata_conflicts.tsv"))
safe_write_tsv(unresolved, file.path(rep_dir, "M7_0_unresolved_samples.tsv"))

# ------------------------------------------------------------------------------
# 9. Paper-consistency checks
# ------------------------------------------------------------------------------

check_lines <- character()

add_check <- function(label, observed, expected) {
  ok <- identical(as.integer(observed), as.integer(expected))
  line <- sprintf(
    "%-45s observed=%s expected=%s [%s]",
    label, observed, expected, ifelse(ok, "PASS", "CHECK")
  )
  check_lines <<- c(check_lines, line)
}

add_check("GEO H5 files total", nrow(sample_manifest), 57)
add_check("Human study samples total", sum(sample_manifest$IsHumanStudySample), 55)
add_check("PDX samples total", sum(sample_manifest$IsPDX), 2)
add_check("Additional primary multiregion samples", sum(sample_manifest$IsAdditionalPrimaryExplicit & !sample_manifest$IsPDX), 6)

if (nrow(unresolved) == 0) {
  add_check("Primary samples total", sum(human$Site == "Primary"), 19)
  add_check("LiM samples total", sum(human$Site == "LiM"), 16)
  add_check("LuM samples total", sum(human$Site == "LuM"), 6)
  add_check("PerM samples total", sum(human$Site == "PerM"), 14)
  add_check("Patients total", uniqueN(human$PatientID), 13)
  add_check("Patients with >=2 metastatic organs",
            sum(patient_manifest$nMetastaticOrgans >= 2), 12)
  add_check("Patients with all 3 metastatic organs",
            sum(patient_manifest$HasAll3MetSites), 5)
  add_check("Patients with same-organ multiple samples",
            sum(patient_manifest$HasSameOrganMultiSample), 6)
} else {
  check_lines <- c(
    check_lines,
    paste0("Site-dependent paper checks deferred: ", nrow(unresolved),
           " human samples remain unresolved.")
  )
}

# Core49 should be 49 if all six additional Pri samples are correctly identified.
add_check("Core49_candidate human samples",
          sum(human$AnalysisCohort == "Core49_candidate"), 49)

# ------------------------------------------------------------------------------
# 10. Report
# ------------------------------------------------------------------------------

report_path <- file.path(rep_dir, "M7_0_manifest_audit_report.txt")

report_lines <- c(
  paste0("VERSION: ", VERSION),
  "",
  "M7.0 PDAC Nature 2025 multi-organ resource/design audit",
  "=======================================================",
  "",
  paste0("Source root: ", source_root),
  paste0("GEO raw/processed folder: ", raw_dir),
  paste0("Author code folder: ", author_dir),
  paste0("Supplement workbook: ", ifelse(is.na(xlsx_file), "NOT FOUND", xlsx_file)),
  "",
  "[PAPER-CONSISTENCY CHECKS]",
  check_lines,
  "",
  "[LOCAL DATA AVAILABILITY]",
  paste0("H5 matrices: ", nrow(sample_manifest)),
  paste0("H5 with spatial archive: ", sum(sample_manifest$HasSpatialArchive), "/", nrow(sample_manifest)),
  paste0("H5 with >=1 image file: ", sum(sample_manifest$HasImage), "/", nrow(sample_manifest)),
  "",
  "[HUMAN COHORT]",
  paste0("Human samples: ", sum(sample_manifest$IsHumanStudySample)),
  paste0("Patients represented: ", uniqueN(human$PatientID)),
  paste0("Unresolved human sample sites: ", nrow(unresolved)),
  paste0("Site conflicts: ", nrow(conflicts)),
  "",
  "[PATIENT DESIGN SUMMARY]"
)

if (nrow(patient_manifest) > 0) {
  report_lines <- c(report_lines, capture.output(print(patient_manifest)))
}

report_lines <- c(
  report_lines,
  "",
  "[KEY DESIGN COUNTS]"
)

if (nrow(patient_manifest) > 0) {
  report_lines <- c(
    report_lines,
    paste0("Patients with Primary + >=2 metastatic organs: ",
           sum(patient_manifest$HasPrimaryPlus2MetOrgans, na.rm = TRUE)),
    paste0("Patients with Primary + LiM + LuM + PerM: ",
           sum(patient_manifest$HasPrimaryPlusAll3MetSites, na.rm = TRUE)),
    paste0("Patients with same-organ multiple samples: ",
           sum(patient_manifest$HasSameOrganMultiSample, na.rm = TRUE))
  )
}

report_lines <- c(
  report_lines,
  "",
  "[IMPORTANT INTERPRETATION RULES]",
  "1. A/B/C suffixes are NOT interpreted as organ/site.",
  "2. Missing organ/site fields remain NA unless explicitly supported by supplementary metadata, author objects, or explicit Pri/LiM/LuM/PerM labels.",
  "3. Multiple samples in one organ are flagged as multi-sample, but are NOT automatically declared distinct metastatic lesions unless source metadata confirms this.",
  "4. The six Pri2/Pri3 samples are treated as additional primary multi-region samples, based on their explicit filenames and the paper's description of six additional primary regions from four patients.",
  "5. No SE analysis or biological hypothesis testing is performed in M7.0.",
  "",
  "[NEXT STEP]",
  "If all paper-consistency checks pass and no human sites remain unresolved, freeze this manifest before Spatial EcoTyper preprocessing.",
  "If unresolved/conflicts remain, inspect M7_0_supplement_sheet_audit.tsv, M7_0_rdata_object_audit.tsv, and M7_0_metadata_evidence_candidates.tsv before any manual correction."
)

writeLines(report_lines, report_path)
cat("\nCompleted:", VERSION, "\n")
cat("Sample manifest:", file.path(std_dir, "M7_0_sample_manifest.tsv"), "\n")
cat("Patient manifest:", file.path(std_dir, "M7_0_patient_manifest.tsv"), "\n")
cat("Audit report:", report_path, "\n")
cat("Unresolved human sample sites:", nrow(unresolved), "\n")
cat("Metadata conflicts:", nrow(conflicts), "\n")
