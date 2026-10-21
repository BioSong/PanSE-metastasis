# ==============================================================================
# M7_4B_PDAC_author_sample_mapping_audit_v1.R
# VERSION: v1.0
# Goal: map Figure 4 generic Sample IDs to Patient/Site using Figure 3A
# ST_percentage_data as a sample dictionary.
# ==============================================================================

VERSION <- "M7_4B_PDAC_author_sample_mapping_audit_v1.0"
cat("Running ", VERSION, "\n", sep = "")
options(stringsAsFactors = FALSE)

source_root <- "./SE_metastasis/data/source/03_MultiOrgan/PDAC_Nature2025"
figure3_dir <- file.path(source_root, "author_code", "Figure 3")
figure4_dir <- file.path(source_root, "author_code", "Figure 4")
results_root <- "./SE_metastasis/results/03_MultiOrgan/PDAC_Nature2025"
out_dir <- file.path(results_root, "M7_4B_author_TME_input_audit")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("data.table", quietly = TRUE)) stop("Missing data.table")
suppressPackageStartupMessages(library(data.table))

safe_write_tsv <- function(x, path) {
  dt <- copy(as.data.table(x))
  cc <- names(dt)[vapply(dt, is.character, logical(1))]
  for (z in cc) {
    set(dt, j = z, value = gsub("[\t\r\n]+", " ", dt[[z]], perl = TRUE))
  }
  fwrite(dt, path, sep = "\t", quote = FALSE, na = "NA")
}

site_from_tissue <- function(x) {
  y <- trimws(as.character(x))
  out <- rep(NA_character_, length(y))
  out[y %in% c("Pri", "Primary")] <- "Primary"
  out[y %in% c("LiM", "Liver")] <- "LiM"
  out[y %in% c("LuM", "Lung")] <- "LuM"
  out[y %in% c("PerM", "Peritoneal")] <- "PerM"
  out
}

patient_id_from_author <- function(x) {
  y <- as.character(x)
  digits <- gsub("[^0-9]", "", y)
  out <- rep(NA_character_, length(y))
  ok <- nzchar(digits)
  out[ok] <- paste0("Pt-", as.integer(digits[ok]))
  out
}

# ---- Figure 3A dictionary -----------------------------------------------------

fig3_file <- file.path(figure3_dir, "Figure 3A_input.Rdata")
if (!file.exists(fig3_file)) stop("Missing: ", fig3_file)

e3 <- new.env(parent = emptyenv())
load(fig3_file, envir = e3)
if (!exists("ST_percentage_data", envir = e3, inherits = FALSE)) {
  stop("ST_percentage_data not found in Figure 3A input.")
}

st <- as.data.table(get("ST_percentage_data", envir = e3, inherits = FALSE))

req <- c("Sample", "Lineage", "Tissue")
miss <- setdiff(req, names(st))
if (length(miss) > 0L) stop("Missing columns: ", paste(miss, collapse = ", "))

patient_candidates <- c("Patient", "Patient_full", "Pt")
patient_col <- patient_candidates[patient_candidates %in% names(st)][1]
if (is.na(patient_col)) stop("No Patient/Patient_full/Pt field in ST_percentage_data.")

st[
  ,
  `:=`(
    Sample = as.character(Sample),
    Tissue = as.character(Tissue),
    PatientRaw = as.character(get(patient_col)),
    Site = site_from_tissue(Tissue),
    PatientID = patient_id_from_author(get(patient_col))
  )
]

dict_audit <- st[
  ,
  .(
    NRows = .N,
    NLineages = uniqueN(Lineage),
    NTissue = uniqueN(Tissue),
    NPatient = uniqueN(PatientRaw),
    NSite = uniqueN(Site),
    NPatientID = uniqueN(PatientID),
    Tissue = paste(sort(unique(Tissue)), collapse = ";"),
    PatientRaw = paste(sort(unique(PatientRaw)), collapse = ";"),
    Site = paste(sort(unique(Site)), collapse = ";"),
    PatientID = paste(sort(unique(PatientID)), collapse = ";")
  ),
  by = Sample
]

ambiguous <- dict_audit[
  NTissue != 1L | NPatient != 1L | NSite != 1L | NPatientID != 1L |
    is.na(Site) | is.na(PatientID)
]

if (nrow(ambiguous) > 0L) {
  safe_write_tsv(
    ambiguous,
    file.path(out_dir, "M7_4B_author_sample_dictionary_ambiguous.tsv")
  )
  stop("Ambiguous Figure 3A sample dictionary. See audit file.")
}

sample_dictionary <- st[
  ,
  .(
    Tissue = unique(Tissue),
    PatientRaw = unique(PatientRaw),
    Site = unique(Site),
    PatientID = unique(PatientID)
  ),
  by = Sample
]

if (anyDuplicated(sample_dictionary$Sample)) stop("Sample dictionary is not unique.")

# ---- Figure 4 mapping ---------------------------------------------------------

specs <- data.table(
  Panel = c("4C", "4E", "4G", "4J", "4K"),
  Filename = c(
    "Figure 4C_input.Rdata",
    "Figure 4E_input.Rdata",
    "Figure 4G_input.Rdata",
    "Figure 4J_input.Rdata",
    "Figure 4K_input.Rdata"
  ),
  ObjectName = c(
    "figure4_c_input",
    "figure4_e_input",
    "figure4_g_input",
    "figure4_j_input",
    "figure4_k_input"
  )
)

audit_list <- list()
mapped_list <- list()

for (i in seq_len(nrow(specs))) {
  panel <- specs$Panel[i]
  f <- file.path(figure4_dir, specs$Filename[i])
  obj_name <- specs$ObjectName[i]

  if (!file.exists(f)) stop("Missing Figure 4 file: ", f)

  e <- new.env(parent = emptyenv())
  load(f, envir = e)
  if (!exists(obj_name, envir = e, inherits = FALSE)) {
    stop("Object ", obj_name, " not found in ", f)
  }

  dt <- as.data.table(get(obj_name, envir = e, inherits = FALSE))
  if (!"Sample" %in% names(dt)) stop("Sample column absent from panel ", panel)
  dt[, Sample := as.character(Sample)]

  mapped <- merge(
    dt,
    sample_dictionary,
    by = "Sample",
    all.x = TRUE,
    all.y = FALSE,
    sort = FALSE
  )

  unmatched <- unique(mapped[is.na(PatientID) | is.na(Site), Sample])

  audit_list[[panel]] <- data.table(
    Panel = panel,
    NRows = nrow(dt),
    NFigure4Samples = uniqueN(dt$Sample),
    NMatchedSamples = uniqueN(mapped[!is.na(PatientID) & !is.na(Site), Sample]),
    NUnmatchedSamples = length(unmatched),
    AllMapped = length(unmatched) == 0L,
    NPrimary = uniqueN(mapped[Site == "Primary", Sample]),
    NLiM = uniqueN(mapped[Site == "LiM", Sample]),
    NLuM = uniqueN(mapped[Site == "LuM", Sample]),
    NPerM = uniqueN(mapped[Site == "PerM", Sample]),
    UnmatchedSamples = paste(unmatched, collapse = ";")
  )

  mapped[, AuditPanel := panel]
  mapped_list[[panel]] <- mapped
}

panel_audit <- rbindlist(audit_list, fill = TRUE, use.names = TRUE)
mapped_all <- rbindlist(mapped_list, fill = TRUE, use.names = TRUE)

safe_write_tsv(
  sample_dictionary,
  file.path(out_dir, "M7_4B_author_Sample_to_PatientSite_dictionary.tsv")
)
safe_write_tsv(
  dict_audit,
  file.path(out_dir, "M7_4B_author_sample_dictionary_audit.tsv")
)
safe_write_tsv(
  panel_audit,
  file.path(out_dir, "M7_4B_author_Figure4_sample_mapping_audit.tsv")
)
safe_write_tsv(
  mapped_all,
  file.path(out_dir, "M7_4B_author_Figure4_inputs_with_PatientSite.tsv")
)

overall_pass <- all(panel_audit$AllMapped)

report <- c(
  paste0("SCRIPT VERSION: ", VERSION),
  "",
  "M7.4B author Figure 4 Sample mapping audit",
  "===========================================",
  "",
  paste0("Figure 3A source: ", fig3_file),
  "Object used as dictionary: ST_percentage_data",
  paste0("Patient field used: ", patient_col),
  paste0("Unique Sample IDs in dictionary: ", nrow(sample_dictionary)),
  "",
  "[PANEL MAPPING]",
  paste(capture.output(print(panel_audit)), collapse = "\n"),
  "",
  "[DECISION]",
  if (overall_pass) {
    paste(
      "PASS: all Figure 4 Sample IDs map uniquely to Patient + Site through",
      "Figure 3A ST_percentage_data. The Figure 4 inputs can therefore support",
      "patient-site SE-centered anchoring without reconstructing myCAF/TGFb",
      "from raw Visium solely for metadata recovery."
    )
  } else {
    paste(
      "FAIL: one or more Figure 4 Sample IDs do not map uniquely. Do not use",
      "the author Figure 4 inputs for patient-site SE anchoring until resolved."
    )
  },
  "",
  "Figure 3A is used only as a Sample-ID dictionary, not as the M7.4B biological variable."
)

writeLines(
  report,
  file.path(out_dir, "M7_4B_author_sample_mapping_audit_report.txt")
)

cat("\nCompleted: ", VERSION, "\n", sep = "")
cat("Overall mapping PASS: ", overall_pass, "\n", sep = "")
cat("Output directory: ", out_dir, "\n", sep = "")
