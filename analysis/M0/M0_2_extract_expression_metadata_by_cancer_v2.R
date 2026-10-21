#!/usr/bin/env Rscript

# =============================================================================
# M0_2_extract_expression_metadata_by_cancer.R
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
# Module : M0.2 - Expression extraction + metadata harmonization
#
# PURPOSE
#   A. Build harmonized cell / sample / patient metadata and cohort indexes.
#   B. Extract the author-processed H5AD /X matrix by CancerType.
#
# DESIGN
#   - Source H5AD remains unchanged.
#   - /X is exported AS-IS and is deliberately called "author_processed".
#     Its exact normalization method is NOT asserted in this script.
#   - H5AD is CSR: cells x genes.
#   - Each exported R matrix is dgCMatrix: genes x cells.
#   - Expression is physically split by CancerType for faster downstream work.
#   - Study_accession remains a provenance/batch variable; expression is NOT
#     duplicated again by study.
#   - /raw/X is NOT exported at this stage.
#   - The extraction is restartable: completed cancer files are skipped unless
#     OVERWRITE = TRUE.
#   - v2: explicitly namespaces data.table::fifelse(), so library(data.table)
#     does not need to be attached.
#
# INPUTS
#   ./SE_metastasis/data/source/01_panCancer_LM/scPLM/scPLM.h5ad
#   ./SE_metastasis/data/source/01_panCancer_LM/scPLM/scPLM.metadata.txt
#   ./SE_metastasis/paper/PanCancer_Liver_Metastasis_Supplementary/
#       Supplementary_Table1.xlsx
#
# REQUIRED PACKAGES
#   install.packages(c("data.table", "readxl", "Matrix"))
#   if (!requireNamespace("BiocManager", quietly = TRUE))
#       install.packages("BiocManager")
#   BiocManager::install("rhdf5")
#
# IMPORTANT
#   This script does NOT create a Seurat object and does NOT run Spatial EcoTyper.
# =============================================================================


# -----------------------------------------------------------------------------
# 0. USER SETTINGS
# -----------------------------------------------------------------------------

project_dir <- "./SE_metastasis"

# FALSE is recommended for faster saving/loading of very large sparse matrices.
# Set to "gzip" only if disk space is more important than speed.
RDS_COMPRESS <- FALSE

# Restart behavior.
OVERWRITE <- FALSE

# Maximum non-zero values read from HDF5 in one contiguous slab.
# 5e6 corresponds to roughly tens of MB per temporary data/index pair.
MAX_NNZ_PER_READ <- 5e6

# Maximum number of consecutive cells per HDF5 read chunk.
MAX_CELLS_PER_READ <- 5000L

# Export order. Main metastatic cancer types first, liver-reference groups later.
CANCER_ORDER <- c(
  "CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET",
  "HCC", "ICC", "Normal"
)

# Optional: use a subset for a test run, e.g. c("CRC").
# Leave NULL to export all detected cancer types.
CANCER_TYPES_TO_EXPORT <- NULL


# -----------------------------------------------------------------------------
# 1. PATHS
# -----------------------------------------------------------------------------

h5ad_path <- file.path(
  project_dir,
  "data", "source", "01_panCancer_LM", "scPLM", "scPLM.h5ad"
)

metadata_path <- file.path(
  project_dir,
  "data", "source", "01_panCancer_LM", "scPLM", "scPLM.metadata.txt"
)

supp_path <- file.path(
  project_dir,
  "paper", "PanCancer_Liver_Metastasis_Supplementary",
  "Supplementary_Table1.xlsx"
)

standardized_root <- file.path(
  project_dir, "data", "standardized", "01_panCancer_LM", "scRNA"
)
by_cancer_root <- file.path(standardized_root, "by_cancer")

meta_root <- file.path(
  project_dir, "metadata", "harmonized", "01_panCancer_LM"
)
review_root <- file.path(
  project_dir, "metadata", "review", "01_panCancer_LM"
)

report_dir <- file.path(project_dir, "reports")
log_dir <- file.path(project_dir, "logs")

dirs <- c(
  standardized_root, by_cancer_root,
  meta_root, review_root,
  report_dir, log_dir
)
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

report_file <- file.path(report_dir, "M0_2_expression_metadata_report.txt")
log_file <- file.path(log_dir, "M0_2_extract_expression_metadata.log")

cell_master_file <- file.path(meta_root, "cell_metadata_master.tsv.gz")
sample_master_file <- file.path(meta_root, "sample_metadata_master.tsv")
patient_master_file <- file.path(meta_root, "patient_metadata_master.tsv")
cancer_index_file <- file.path(meta_root, "cancer_index.tsv")
study_index_file <- file.path(meta_root, "study_index.tsv")
paired_index_file <- file.path(meta_root, "paired_PT_HM_index.tsv")
gene_annotation_file <- file.path(meta_root, "gene_annotation_X.tsv")
expression_manifest_file <- file.path(meta_root, "expression_X_manifest.tsv")
review_file <- file.path(review_root, "M0_2_metadata_review.tsv")


# -----------------------------------------------------------------------------
# 2. PACKAGE + FILE CHECKS
# -----------------------------------------------------------------------------

required_pkgs <- c("rhdf5", "data.table", "readxl", "Matrix")
missing_pkgs <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
]

if (length(missing_pkgs) > 0) {
  stop(
    "Missing R packages: ", paste(missing_pkgs, collapse = ", "),
    "\nInstall them before rerunning this script."
  )
}

required_files <- c(
  scPLM_h5ad = h5ad_path,
  scPLM_metadata = metadata_path,
  Supplementary_Table1 = supp_path
)
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "Input file(s) not found:\n",
    paste(names(missing_files), missing_files, sep = " -> ", collapse = "\n"),
    "\nCurrent working directory: ", getwd()
  )
}


# -----------------------------------------------------------------------------
# 3. LOGGING HELPERS
# -----------------------------------------------------------------------------

if (file.exists(log_file) && OVERWRITE) file.remove(log_file)

log_msg <- function(...) {
  txt <- paste0(...)
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  line <- paste0("[", stamp, "] ", txt)
  message(line)
  cat(line, "\n", file = log_file, append = TRUE)
}

write_report_lines <- function(lines) {
  writeLines(lines, report_file, useBytes = TRUE)
}

collapse_unique <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  ux <- unique(x)
  if (length(ux) == 0) return(NA_character_)
  paste(sort(ux), collapse = ";")
}

single_or_unresolved <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & nzchar(x)]
  ux <- unique(x)
  if (length(ux) == 0) return(NA_character_)
  if (length(ux) == 1) return(ux)
  "unresolved"
}

na_empty <- function(x) {
  x <- as.character(x)
  x[trimws(x) == ""] <- NA_character_
  x
}

safe_file_size <- function(path) {
  if (!file.exists(path)) return(NA_real_)
  as.numeric(file.info(path)$size)
}

fmt_gb <- function(bytes) {
  if (is.na(bytes)) return(NA_character_)
  sprintf("%.3f GB", bytes / 1024^3)
}


# -----------------------------------------------------------------------------
# 4. READ SOURCE METADATA + VERIFY H5AD CELL IDS
# -----------------------------------------------------------------------------

log_msg("Reading scPLM.metadata.txt ...")

src <- data.table::fread(
  metadata_path,
  data.table = TRUE,
  check.names = FALSE,
  showProgress = TRUE
)

required_source_fields <- c(
  "V1",
  "10.Sample_accession",
  "09.Study_accession",
  "08.Patient_tissues",
  "07.Patient_stages",
  "06.Patient_ID",
  "05.Cell_stages",
  "00.Cancer_types",
  "01.Major_cell_types",
  "02.Minor_cell_types",
  "03.Minor_cell_subtypes",
  "04.Minor_cell_subtypes_ID"
)

missing_source_fields <- setdiff(required_source_fields, names(src))
if (length(missing_source_fields) > 0) {
  stop(
    "Required source metadata fields are missing:\n",
    paste(missing_source_fields, collapse = "\n")
  )
}

log_msg("Reading H5AD /obs/_index for exact CellID verification ...")
h5_cell_ids <- as.character(rhdf5::h5read(h5ad_path, "/obs/_index"))

if (nrow(src) != length(h5_cell_ids)) {
  stop(
    "Cell-count mismatch: metadata has ", nrow(src),
    " rows but H5AD /obs/_index has ", length(h5_cell_ids), " cells."
  )
}

if (!identical(as.character(src$V1), h5_cell_ids)) {
  stop(
    "CellID/order mismatch: scPLM.metadata.txt V1 is not identical to ",
    "H5AD /obs/_index. Extraction stopped to prevent matrix/metadata misalignment."
  )
}

log_msg("Cell IDs verified: metadata V1 == H5AD /obs/_index in identical order.")


# -----------------------------------------------------------------------------
# 5. BUILD HARMONIZED CELL METADATA
# -----------------------------------------------------------------------------

log_msg("Building harmonized cell-level metadata ...")

# Explicit cancer -> primary-organ mapping.
# This is used only where the cancer diagnosis itself makes the primary origin
# unambiguous. Normal samples are intentionally left NA.
primary_origin_map <- c(
  UVM   = "Eye",
  TNBC  = "Mammary",
  LUAD  = "Lung",
  HCC   = "Liver",
  ICC   = "Liver",
  PDAC  = "Pancreas",
  PNET  = "Pancreas",
  CRC   = "Intestine",
  SINET = "Intestine",
  GC    = "Stomach"
)

cell <- data.table::data.table(
  CellID = as.character(src[["V1"]]),
  SampleAccession = na_empty(src[["10.Sample_accession"]]),
  Dataset = na_empty(src[["09.Study_accession"]]),
  PatientID = na_empty(src[["06.Patient_ID"]]),
  SampleID = na_empty(src[["07.Patient_stages"]]),
  CancerType = na_empty(src[["00.Cancer_types"]]),
  DiseaseStatus = na_empty(src[["05.Cell_stages"]]),
  TissueSite = na_empty(src[["08.Patient_tissues"]]),
  MajorCellType = na_empty(src[["01.Major_cell_types"]]),
  MinorCellType = na_empty(src[["02.Minor_cell_types"]]),
  CellSubtype = na_empty(src[["03.Minor_cell_subtypes"]]),
  CellSubtypeID = na_empty(src[["04.Minor_cell_subtypes_ID"]])
)

# Preserve selected QC/source fields when available.
qc_fields <- intersect(
  c(
    "nCount_RNA", "nFeature_RNA", "percent.mt", "nGene", "nUMI",
    "nCount_SCT", "nFeature_SCT"
  ),
  names(src)
)

for (nm in qc_fields) {
  cell[[nm]] <- src[[nm]]
}

cell[, PrimaryOrigin := unname(primary_origin_map[CancerType])]
cell[CancerType == "Normal", PrimaryOrigin := NA_character_]

cell[, PrimaryOrigin_annotation_source :=
       data.table::fifelse(
         is.na(PrimaryOrigin),
         NA_character_,
         "explicit_CancerType_mapping"
       )]
cell[, PrimaryOrigin_annotation_confidence :=
       data.table::fifelse(
         is.na(PrimaryOrigin),
         "unresolved",
         "confirmed"
       )]

# Metastatic organ is assigned only when HM is explicitly located in liver.
cell[
  DiseaseStatus == "HM" & TissueSite == "Liver",
  MetastaticOrgan := "Liver"
]
cell[
  DiseaseStatus == "HM" & (is.na(TissueSite) | TissueSite != "Liver"),
  MetastaticOrgan := "unresolved"
]
cell[
  DiseaseStatus != "HM",
  MetastaticOrgan := "Not_applicable"
]

cell[, MetastaticOrgan_annotation_source :=
       data.table::fifelse(
         DiseaseStatus == "HM" & TissueSite == "Liver",
         "05.Cell_stages + 08.Patient_tissues",
         data.table::fifelse(DiseaseStatus == "HM", "unresolved", "Not_applicable")
       )]
cell[, MetastaticOrgan_annotation_confidence :=
       data.table::fifelse(
         DiseaseStatus == "HM" & TissueSite == "Liver",
         "confirmed",
         data.table::fifelse(DiseaseStatus == "HM", "unresolved", "Not_applicable")
       )]

# Determine patient-level PT-HM pairing directly from the observed sample states.
patient_pair <- cell[
  !is.na(PatientID),
  .(
    has_PT = any(DiseaseStatus == "PT", na.rm = TRUE),
    has_HM = any(DiseaseStatus == "HM", na.rm = TRUE)
  ),
  by = PatientID
]
patient_pair[, PairedStatus :=
               data.table::fifelse(has_PT & has_HM, "Paired_PT_HM", "Unpaired_PT_HM")]

cell <- patient_pair[cell, on = "PatientID"]
cell[, c("has_PT", "has_HM") := NULL]

# Cohort flags from the Batch-1 analysis plan.
main_metastatic_cancers <- c(
  "CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET"
)

cell[, CohortA_MainDiscovery :=
       CancerType %in% main_metastatic_cancers &
       DiseaseStatus %in% c("PT", "HM")]

cell[, CohortB_PairedPTHM :=
       CohortA_MainDiscovery &
       PairedStatus == "Paired_PT_HM"]

cell[, CohortC_LiverReference :=
       (
         CancerType %in% c("HCC", "ICC") &
         DiseaseStatus %in% c("PT", "PN") &
         TissueSite == "Liver"
       ) |
       (
         CancerType == "Normal" &
         DiseaseStatus == "NN" &
         TissueSite == "Liver"
       )]

# Keep original H5AD row position for reproducible matrix extraction.
cell[, H5AD_row_1based := .I]

# Reorder key fields first.
key_cell_cols <- c(
  "CellID", "H5AD_row_1based",
  "Dataset", "PatientID", "SampleID", "SampleAccession",
  "CancerType", "PrimaryOrigin", "TissueSite", "DiseaseStatus",
  "MetastaticOrgan", "PairedStatus",
  "MajorCellType", "MinorCellType", "CellSubtype", "CellSubtypeID",
  "CohortA_MainDiscovery", "CohortB_PairedPTHM", "CohortC_LiverReference",
  "PrimaryOrigin_annotation_source",
  "PrimaryOrigin_annotation_confidence",
  "MetastaticOrgan_annotation_source",
  "MetastaticOrgan_annotation_confidence"
)
data.table::setcolorder(
  cell,
  c(key_cell_cols, setdiff(names(cell), key_cell_cols))
)


# -----------------------------------------------------------------------------
# 6. READ + STANDARDIZE SUPPLEMENTARY TABLE 1
# -----------------------------------------------------------------------------

log_msg("Reading Supplementary_Table1.xlsx with the actual header row ...")

supp <- readxl::read_excel(
  supp_path,
  sheet = 1,
  skip = 1,
  .name_repair = "unique"
)
supp <- data.table::as.data.table(supp)

expected_supp <- c(
  "Project", "Sample", "SampleID", "Cancer Type",
  "Stage...5", "Tissue", "Stage...7", "Grade", "TNM"
)

missing_supp <- setdiff(expected_supp, names(supp))
if (length(missing_supp) > 0) {
  stop(
    "Supplementary Table 1 fields differ from the audited structure. Missing:\n",
    paste(missing_supp, collapse = "\n")
  )
}

data.table::setnames(
  supp,
  old = expected_supp,
  new = c(
    "Supp_Project", "Supp_Sample", "SampleID", "Supp_CancerType",
    "Supp_Stage_1", "Supp_Tissue", "Supp_Stage_2", "Supp_Grade", "Supp_TNM"
  )
)

for (nm in names(supp)) {
  if (is.character(supp[[nm]])) supp[[nm]] <- na_empty(supp[[nm]])
}

if (anyDuplicated(supp$SampleID)) {
  dup <- unique(supp$SampleID[duplicated(supp$SampleID)])
  stop(
    "Supplementary Table 1 has duplicated SampleID values:\n",
    paste(dup, collapse = "\n")
  )
}


# -----------------------------------------------------------------------------
# 7. BUILD SAMPLE METADATA + REVIEW TABLE
# -----------------------------------------------------------------------------

log_msg("Building sample-level metadata ...")

sample_core <- cell[
  ,
  .(
    Dataset = single_or_unresolved(Dataset),
    PatientID = single_or_unresolved(PatientID),
    SampleAccession = collapse_unique(SampleAccession),
    CancerType = single_or_unresolved(CancerType),
    PrimaryOrigin = single_or_unresolved(PrimaryOrigin),
    TissueSite = single_or_unresolved(TissueSite),
    DiseaseStatus = single_or_unresolved(DiseaseStatus),
    MetastaticOrgan = single_or_unresolved(MetastaticOrgan),
    PairedStatus = single_or_unresolved(PairedStatus),
    CohortA_MainDiscovery = all(CohortA_MainDiscovery),
    CohortB_PairedPTHM = all(CohortB_PairedPTHM),
    CohortC_LiverReference = all(CohortC_LiverReference),
    nCells = .N,
    nMajorCellTypes = data.table::uniqueN(MajorCellType),
    nCellSubtypes = data.table::uniqueN(CellSubtype)
  ),
  by = SampleID
]

sample <- merge(
  sample_core,
  supp,
  by = "SampleID",
  all.x = TRUE,
  sort = FALSE
)

# Project-level standard fields that are not explicitly available remain NA.
sample[, LesionScale := NA_character_]
sample[, Treatment := NA_character_]
sample[, Response := NA_character_]
sample[, Platform := "10x Genomics scRNA-seq"]
sample[, DataType := "scRNA-seq"]
sample[, OriginalPublication := "Tong_et_al_Research_2026_10.34133/research.1208"]
sample[, UsedForDiscoveryOrValidation :=
         data.table::fifelse(
           CohortA_MainDiscovery,
           "Discovery",
           data.table::fifelse(CohortC_LiverReference, "Liver_reference", "Supporting")
         )]

# Explicit provenance/confidence for the Supplementary Table join.
sample[, SupplementaryMatch :=
         data.table::fifelse(!is.na(Supp_CancerType), "matched_by_SampleID", "unmatched")]
sample[, SupplementaryMatch_confidence :=
         data.table::fifelse(!is.na(Supp_CancerType), "confirmed", "unresolved")]

# Review issues: unmatched supplementary records and explicit conflicts only.
review_list <- list()

unmatched <- sample[is.na(Supp_CancerType)]
if (nrow(unmatched) > 0) {
  review_list[[length(review_list) + 1L]] <- unmatched[
    ,
    .(
      issue_type = "Supplementary_unmatched",
      SampleID,
      Dataset,
      PatientID,
      CancerType,
      DiseaseStatus,
      source_value = NA_character_,
      comparison_value = NA_character_,
      annotation_confidence = "unresolved",
      manual_review_required = TRUE
    )
  ]
}

cancer_conflict <- sample[
  !is.na(Supp_CancerType) &
  CancerType != Supp_CancerType
]
if (nrow(cancer_conflict) > 0) {
  review_list[[length(review_list) + 1L]] <- cancer_conflict[
    ,
    .(
      issue_type = "CancerType_conflict",
      SampleID,
      Dataset,
      PatientID,
      CancerType,
      DiseaseStatus,
      source_value = CancerType,
      comparison_value = Supp_CancerType,
      annotation_confidence = "unresolved",
      manual_review_required = TRUE
    )
  ]
}

# Compare DiseaseStatus with explicit SampleID suffix only as a consistency check.
sample[, SampleID_status_suffix :=
         sub("^.*-", "", SampleID)]
sample[grepl("^PT(_[0-9]+)?$", SampleID_status_suffix), SampleID_status_suffix := "PT"]

status_conflict <- sample[
  SampleID_status_suffix %in% c("PT", "HM", "PN", "NN") &
  DiseaseStatus != SampleID_status_suffix
]
if (nrow(status_conflict) > 0) {
  review_list[[length(review_list) + 1L]] <- status_conflict[
    ,
    .(
      issue_type = "DiseaseStatus_vs_SampleID_conflict",
      SampleID,
      Dataset,
      PatientID,
      CancerType,
      DiseaseStatus,
      source_value = DiseaseStatus,
      comparison_value = SampleID_status_suffix,
      annotation_confidence = "unresolved",
      manual_review_required = TRUE
    )
  ]
}

if (length(review_list) == 0) {
  review <- data.table::data.table(
    issue_type = character(),
    SampleID = character(),
    Dataset = character(),
    PatientID = character(),
    CancerType = character(),
    DiseaseStatus = character(),
    source_value = character(),
    comparison_value = character(),
    annotation_confidence = character(),
    manual_review_required = logical()
  )
} else {
  review <- data.table::rbindlist(review_list, fill = TRUE)
}

sample[, SampleID_status_suffix := NULL]


# -----------------------------------------------------------------------------
# 8. BUILD PATIENT + COHORT INDEX TABLES
# -----------------------------------------------------------------------------

log_msg("Building patient and cohort index tables ...")

patient <- sample[
  !is.na(PatientID),
  .(
    CancerType = single_or_unresolved(CancerType),
    PrimaryOrigin = single_or_unresolved(PrimaryOrigin),
    Datasets = collapse_unique(Dataset),
    nSamples = .N,
    nCells = sum(nCells),
    nPT = sum(DiseaseStatus == "PT", na.rm = TRUE),
    nHM = sum(DiseaseStatus == "HM", na.rm = TRUE),
    nPN = sum(DiseaseStatus == "PN", na.rm = TRUE),
    nNN = sum(DiseaseStatus == "NN", na.rm = TRUE),
    PairedStatus = single_or_unresolved(PairedStatus),
    CohortA_MainDiscovery = any(CohortA_MainDiscovery),
    CohortB_PairedPTHM = any(CohortB_PairedPTHM),
    CohortC_LiverReference = any(CohortC_LiverReference)
  ),
  by = PatientID
]

cancer_index <- sample[
  ,
  .(
    nSamples = .N,
    nPatients = data.table::uniqueN(PatientID),
    nCells = sum(nCells),
    nPT_samples = sum(DiseaseStatus == "PT", na.rm = TRUE),
    nHM_samples = sum(DiseaseStatus == "HM", na.rm = TRUE),
    nPN_samples = sum(DiseaseStatus == "PN", na.rm = TRUE),
    nNN_samples = sum(DiseaseStatus == "NN", na.rm = TRUE),
    Datasets = collapse_unique(Dataset)
  ),
  by = CancerType
]

study_index <- sample[
  ,
  .(
    nSamples = .N,
    nPatients = data.table::uniqueN(PatientID),
    nCells = sum(nCells),
    SampleIDs = collapse_unique(SampleID)
  ),
  by = .(Dataset, CancerType, DiseaseStatus)
]

paired_patients <- patient[PairedStatus == "Paired_PT_HM", PatientID]

paired_index <- sample[
  PatientID %in% paired_patients,
  .(
    CancerType = single_or_unresolved(CancerType),
    PT_SampleIDs = collapse_unique(SampleID[DiseaseStatus == "PT"]),
    HM_SampleIDs = collapse_unique(SampleID[DiseaseStatus == "HM"]),
    nPT_samples = sum(DiseaseStatus == "PT"),
    nHM_samples = sum(DiseaseStatus == "HM"),
    PT_cells = sum(nCells[DiseaseStatus == "PT"]),
    HM_cells = sum(nCells[DiseaseStatus == "HM"])
  ),
  by = PatientID
]


# -----------------------------------------------------------------------------
# 9. GENE ANNOTATION FOR /X
# -----------------------------------------------------------------------------

log_msg("Reading /var/_index for the /X gene axis ...")

gene_ids <- as.character(rhdf5::h5read(h5ad_path, "/var/_index"))

if (anyDuplicated(gene_ids)) {
  stop("/var/_index contains duplicated gene identifiers; extraction stopped.")
}

gene_annotation <- data.table::data.table(
  H5AD_gene_1based = seq_along(gene_ids),
  GeneSymbol = gene_ids,
  SourceAxis = "/var/_index",
  ExpressionLayer = "/X"
)


# -----------------------------------------------------------------------------
# 10. WRITE MASTER METADATA BEFORE LARGE MATRIX EXTRACTION
# -----------------------------------------------------------------------------

log_msg("Writing master metadata and indexes ...")

data.table::fwrite(
  cell,
  cell_master_file,
  sep = "\t",
  na = "NA",
  quote = FALSE,
  compress = "gzip"
)
data.table::fwrite(sample, sample_master_file, sep = "\t", na = "NA", quote = FALSE)
data.table::fwrite(patient, patient_master_file, sep = "\t", na = "NA", quote = FALSE)
data.table::fwrite(cancer_index, cancer_index_file, sep = "\t", na = "NA", quote = FALSE)
data.table::fwrite(study_index, study_index_file, sep = "\t", na = "NA", quote = FALSE)
data.table::fwrite(paired_index, paired_index_file, sep = "\t", na = "NA", quote = FALSE)
data.table::fwrite(gene_annotation, gene_annotation_file, sep = "\t", na = "NA", quote = FALSE)
data.table::fwrite(review, review_file, sep = "\t", na = "NA", quote = FALSE)

log_msg(
  "Metadata written. Samples=", nrow(sample),
  "; patients=", nrow(patient),
  "; paired PT-HM patients=", nrow(paired_index),
  "; review issues=", nrow(review), "."
)


# -----------------------------------------------------------------------------
# 11. CSR EXTRACTION HELPERS
# -----------------------------------------------------------------------------

# H5AD /X is CSR with cells as rows and genes as columns.
# The transpose of a CSR matrix can be represented directly as CSC using:
#   CSC@x = CSR data
#   CSC@i = CSR column indices
#   CSC@p = CSR row pointers
# Therefore, for selected cells, we can construct genes x cells dgCMatrix
# without creating a large triplet matrix or explicitly transposing.

log_msg("Reading /X/indptr (small vector; used to locate cell rows on disk) ...")
x_indptr <- as.numeric(rhdf5::h5read(h5ad_path, "/X/indptr"))

if (length(x_indptr) != nrow(cell) + 1L) {
  stop(
    "/X/indptr length is inconsistent with metadata cell count. ",
    "Expected ", nrow(cell) + 1L, ", found ", length(x_indptr), "."
  )
}

row_nnz <- diff(x_indptr)

make_chunks <- function(rows, row_nnz,
                        max_nnz = 5e6,
                        max_cells = 5000L) {
  rows <- sort(as.integer(rows))
  if (length(rows) == 0) return(list())

  chunks <- list()
  start_pos <- 1L
  current_nnz <- 0
  current_cells <- 0L

  for (k in seq_along(rows)) {
    r <- rows[k]
    this_nnz <- row_nnz[r]

    new_run <- (
      k > start_pos &&
      rows[k] != rows[k - 1L] + 1L
    )

    would_exceed <- (
      current_cells > 0L &&
      (
        current_nnz + this_nnz > max_nnz ||
        current_cells + 1L > max_cells
      )
    )

    if (new_run || would_exceed) {
      chunks[[length(chunks) + 1L]] <- rows[start_pos:(k - 1L)]
      start_pos <- k
      current_nnz <- 0
      current_cells <- 0L
    }

    current_nnz <- current_nnz + this_nnz
    current_cells <- current_cells + 1L
  }

  chunks[[length(chunks) + 1L]] <- rows[start_pos:length(rows)]
  chunks
}


extract_X_cancer <- function(
    cancer_type,
    rows,
    cell_ids,
    gene_ids,
    x_indptr,
    row_nnz,
    h5file,
    max_nnz_per_read,
    max_cells_per_read
) {
  rows <- sort(as.integer(rows))
  n_cells <- length(rows)
  n_genes <- length(gene_ids)

  if (n_cells == 0) {
    stop("No cells found for cancer type: ", cancer_type)
  }

  selected_nnz <- row_nnz[rows]
  total_nnz <- sum(selected_nnz)

  if (total_nnz > .Machine$integer.max) {
    stop(
      "This cancer subset has ", total_nnz,
      " non-zero values, exceeding dgCMatrix integer pointer capacity."
    )
  }

  log_msg(
    cancer_type, ": cells=", format(n_cells, big.mark = ","),
    "; genes=", format(n_genes, big.mark = ","),
    "; nnz=", format(total_nnz, big.mark = ",")
  )

  # Preallocate final CSC slots directly.
  x_out <- numeric(total_nnz)
  i_out <- integer(total_nnz)

  p_num <- c(0, cumsum(selected_nnz))
  p_out <- as.integer(p_num)

  chunks <- make_chunks(
    rows,
    row_nnz,
    max_nnz = max_nnz_per_read,
    max_cells = max_cells_per_read
  )

  write_pos <- 1
  n_chunks <- length(chunks)

  for (cc in seq_along(chunks)) {
    rr <- chunks[[cc]]
    r_start <- rr[1]
    r_end <- rr[length(rr)]

    # Because rr is consecutive within each chunk:
    # HDF5 offsets are zero-based, end is exclusive.
    h5_start0 <- x_indptr[r_start]
    h5_end0 <- x_indptr[r_end + 1L]
    n_read <- h5_end0 - h5_start0

    if (n_read > 0) {
      vals <- rhdf5::h5read(
        h5file,
        "/X/data",
        start = h5_start0 + 1,
        count = n_read
      )
      inds <- rhdf5::h5read(
        h5file,
        "/X/indices",
        start = h5_start0 + 1,
        count = n_read
      )

      pos <- write_pos:(write_pos + n_read - 1)
      x_out[pos] <- as.numeric(vals)
      i_out[pos] <- as.integer(inds)
      write_pos <- write_pos + n_read

      rm(vals, inds)
    }

    if (
      cc == 1L ||
      cc == n_chunks ||
      cc %% 10L == 0L
    ) {
      log_msg(
        cancer_type, ": read chunk ", cc, "/", n_chunks,
        " (cells ", r_start, "-", r_end, ")"
      )
    }
  }

  if (write_pos - 1 != total_nnz) {
    stop(
      cancer_type,
      ": internal extraction count mismatch. Expected nnz=",
      total_nnz,
      ", written=", write_pos - 1, "."
    )
  }

  mat <- methods::new(
    "dgCMatrix",
    i = i_out,
    p = p_out,
    x = x_out,
    Dim = as.integer(c(n_genes, n_cells)),
    Dimnames = list(
      gene_ids,
      cell_ids[rows]
    )
  )

  methods::validObject(mat)

  # Basic alignment checks.
  if (!identical(colnames(mat), cell_ids[rows])) {
    stop(cancer_type, ": matrix column names do not match selected CellIDs.")
  }
  if (!identical(rownames(mat), gene_ids)) {
    stop(cancer_type, ": matrix row names do not match /var/_index.")
  }

  mat
}


# -----------------------------------------------------------------------------
# 12. EXPORT /X BY CANCER TYPE
# -----------------------------------------------------------------------------

detected_cancers <- sort(unique(cell$CancerType))
detected_cancers <- detected_cancers[!is.na(detected_cancers)]

export_cancers <- unique(c(
  CANCER_ORDER[CANCER_ORDER %in% detected_cancers],
  setdiff(detected_cancers, CANCER_ORDER)
))

if (!is.null(CANCER_TYPES_TO_EXPORT)) {
  unknown <- setdiff(CANCER_TYPES_TO_EXPORT, detected_cancers)
  if (length(unknown) > 0) {
    stop(
      "Requested CANCER_TYPES_TO_EXPORT not found in metadata: ",
      paste(unknown, collapse = ", ")
    )
  }
  export_cancers <- CANCER_TYPES_TO_EXPORT
}

log_msg(
  "Cancer types to export: ",
  paste(export_cancers, collapse = ", ")
)

manifest_rows <- list()

for (cancer in export_cancers) {

  cancer_dir <- file.path(by_cancer_root, cancer)
  dir.create(cancer_dir, recursive = TRUE, showWarnings = FALSE)

  expr_file <- file.path(
    cancer_dir,
    paste0(cancer, "_expression_X_genes_by_cells.rds")
  )
  cancer_cell_file <- file.path(
    cancer_dir,
    paste0(cancer, "_cell_metadata.tsv.gz")
  )
  cancer_sample_file <- file.path(
    cancer_dir,
    paste0(cancer, "_sample_metadata.tsv")
  )

  rows <- which(cell$CancerType == cancer)

  already_done <- (
    file.exists(expr_file) &&
    file.exists(cancer_cell_file) &&
    file.exists(cancer_sample_file)
  )

  if (already_done && !OVERWRITE) {
    log_msg(cancer, ": output files already exist; skipping (OVERWRITE=FALSE).")

    # Read dimensions without loading the matrix is not possible from RDS,
    # so use metadata + CSR row nnz for the manifest.
    manifest_rows[[length(manifest_rows) + 1L]] <- data.table::data.table(
      CancerType = cancer,
      ExpressionFile = expr_file,
      CellMetadataFile = cancer_cell_file,
      SampleMetadataFile = cancer_sample_file,
      SourceFile = h5ad_path,
      SourceLayer = "/X",
      ExpressionStatus = "author_processed",
      Normalization = "to_be_confirmed",
      Orientation = "genes_x_cells",
      MatrixClass = "dgCMatrix",
      nGenes = length(gene_ids),
      nCells = length(rows),
      nnz = sum(row_nnz[rows]),
      FileSizeBytes = safe_file_size(expr_file),
      FileSizeGB = fmt_gb(safe_file_size(expr_file)),
      Status = "existing_skipped"
    )
    next
  }

  log_msg("Starting extraction: ", cancer)

  mat <- extract_X_cancer(
    cancer_type = cancer,
    rows = rows,
    cell_ids = cell$CellID,
    gene_ids = gene_ids,
    x_indptr = x_indptr,
    row_nnz = row_nnz,
    h5file = h5ad_path,
    max_nnz_per_read = MAX_NNZ_PER_READ,
    max_cells_per_read = MAX_CELLS_PER_READ
  )

  # Save uncompressed by default for faster downstream loading.
  saveRDS(
    mat,
    file = expr_file,
    compress = RDS_COMPRESS
  )

  # Cell metadata must remain in the exact matrix-column order.
  cancer_cell <- cell[rows]
  stopifnot(identical(colnames(mat), cancer_cell$CellID))

  cancer_sample <- sample[CancerType == cancer]

  data.table::fwrite(
    cancer_cell,
    cancer_cell_file,
    sep = "\t",
    na = "NA",
    quote = FALSE,
    compress = "gzip"
  )
  data.table::fwrite(
    cancer_sample,
    cancer_sample_file,
    sep = "\t",
    na = "NA",
    quote = FALSE
  )

  fsize <- safe_file_size(expr_file)

  manifest_rows[[length(manifest_rows) + 1L]] <- data.table::data.table(
    CancerType = cancer,
    ExpressionFile = expr_file,
    CellMetadataFile = cancer_cell_file,
    SampleMetadataFile = cancer_sample_file,
    SourceFile = h5ad_path,
    SourceLayer = "/X",
    ExpressionStatus = "author_processed",
    Normalization = "to_be_confirmed",
    Orientation = "genes_x_cells",
    MatrixClass = "dgCMatrix",
    nGenes = nrow(mat),
    nCells = ncol(mat),
    nnz = length(mat@x),
    FileSizeBytes = fsize,
    FileSizeGB = fmt_gb(fsize),
    Status = "created"
  )

  log_msg(
    cancer, ": saved ", expr_file,
    " (", fmt_gb(fsize), ")."
  )

  rm(mat, cancer_cell, cancer_sample)
  invisible(gc(verbose = FALSE))
}

manifest <- data.table::rbindlist(manifest_rows, fill = TRUE)
data.table::fwrite(
  manifest,
  expression_manifest_file,
  sep = "\t",
  na = "NA",
  quote = FALSE
)


# -----------------------------------------------------------------------------
# 13. FINAL CONSISTENCY CHECKS + REPORT
# -----------------------------------------------------------------------------

log_msg("Running final consistency checks ...")

n_cells_manifest <- sum(manifest$nCells[manifest$Status %in% c("created", "existing_skipped")])

report <- c(
  "M0.2 EXPRESSION + METADATA EXTRACTION REPORT",
  paste0("Time: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  "SOURCE",
  paste0("H5AD: ", normalizePath(h5ad_path)),
  paste0("External metadata: ", normalizePath(metadata_path)),
  paste0("Supplementary Table 1: ", normalizePath(supp_path)),
  "",
  "SOURCE VERIFICATION",
  paste0("Cells: ", format(nrow(cell), big.mark = ",")),
  paste0("Genes in /X: ", format(length(gene_ids), big.mark = ",")),
  "CellID key: scPLM.metadata.txt V1",
  "CellID verification: exact same values and order as H5AD /obs/_index",
  "",
  "EXPRESSION POLICY",
  "Source layer: /X",
  "Expression status: author_processed",
  "Normalization label: to_be_confirmed",
  "Exported orientation: genes x cells",
  "Exported class: dgCMatrix",
  "/raw/X exported: NO",
  "",
  "METADATA",
  paste0("Samples: ", nrow(sample)),
  paste0("Patients: ", nrow(patient)),
  paste0("Paired PT-HM patients: ", nrow(paired_index)),
  paste0("Metadata review issues: ", nrow(review)),
  "",
  "COHORT COUNTS",
  paste(capture.output(print(cancer_index)), collapse = "\n"),
  "",
  "EXPRESSION EXPORT",
  paste(capture.output(print(manifest)), collapse = "\n"),
  "",
  paste0(
    "Sum of exported cancer-level cells represented in manifest: ",
    format(n_cells_manifest, big.mark = ",")
  ),
  "",
  "OUTPUTS",
  paste0("cell_metadata_master: ", cell_master_file),
  paste0("sample_metadata_master: ", sample_master_file),
  paste0("patient_metadata_master: ", patient_master_file),
  paste0("cancer_index: ", cancer_index_file),
  paste0("study_index: ", study_index_file),
  paste0("paired_PT_HM_index: ", paired_index_file),
  paste0("gene_annotation_X: ", gene_annotation_file),
  paste0("expression_X_manifest: ", expression_manifest_file),
  paste0("metadata_review: ", review_file),
  paste0("by_cancer root: ", by_cancer_root),
  "",
  "NOTE",
  "This script does not claim the exact normalization identity of /X.",
  "That determination can be revisited before Spatial EcoTyper input preparation.",
  "No source file was modified."
)

write_report_lines(report)

log_msg("M0.2 completed.")
log_msg("Report: ", report_file)
log_msg("Expression manifest: ", expression_manifest_file)

cat("\nDone.\n")
cat("Main report: ", report_file, "\n", sep = "")
cat("Expression manifest: ", expression_manifest_file, "\n", sep = "")
