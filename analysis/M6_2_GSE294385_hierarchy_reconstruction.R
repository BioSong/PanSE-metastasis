#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, width = 220)

source_dir <- "./SE_metastasis/data/source/02_MicroMacro/GSE294385"
std_root <- "./SE_metastasis/data/standardized/02_MicroMacro/GSE294385_CRC_MicroMacro_Visium"
metadata_dir <- file.path(std_root, "metadata")
reports_dir  <- file.path(std_root, "reports")

dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)

mmc2_path <- file.path(source_dir, "mmc2.xlsx")
m61_path  <- file.path(metadata_dir, "M6_1_sample_manifest.tsv")

out_sample <- file.path(metadata_dir, "M6_2_sample_hierarchy.tsv")
out_focus  <- file.path(metadata_dir, "M6_2_focus_metadata.tsv")
out_report <- file.path(reports_dir, "M6_2_hierarchy_report.txt")

write_tsv <- function(x, path) {
  utils::write.table(x, file=path, sep="\t", quote=FALSE,
                     row.names=FALSE, col.names=TRUE, na="NA")
}
trim_chr <- function(x) {
  x <- trimws(as.character(x))
  x[x == ""] <- NA_character_
  x
}

normalize_sample_id <- function(x) {
  x <- trim_chr(x)
  hit <- !is.na(x) & grepl("^IX[0-9]+$", x)
  x[hit] <- sub("^IX([0-9]+)$", "IX_\\1", x[hit])
  x
}
fill_down <- function(x) {
  x <- trim_chr(x)
  last <- NA_character_
  for (i in seq_along(x)) {
    if (!is.na(x[[i]])) last <- x[[i]]
    else if (!is.na(last)) x[[i]] <- last
  }
  x
}
safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
normalize_patient <- function(x) {
  x <- trim_chr(x)
  y <- suppressWarnings(as.numeric(x))
  out <- x
  ok <- !is.na(y)
  out[ok] <- as.character(as.integer(y[ok]))
  out
}
normalize_organ <- function(x) {
  x <- as.character(x)
  y <- rep(NA_character_, length(x))
  y[grepl("liver", x, ignore.case=TRUE)] <- "Liver"
  y[grepl("lung", x, ignore.case=TRUE)] <- "Lung"
  y[grepl("colon", x, ignore.case=TRUE)] <- "Colon"
  y
}
collapse_unique <- function(x) {
  x <- sort(unique(trim_chr(x)))
  x <- x[!is.na(x)]
  if (!length(x)) return(NA_character_)
  paste(x, collapse=";")
}

if (!file.exists(mmc2_path)) stop("Missing: ", mmc2_path)
if (!file.exists(m61_path)) stop("Missing: ", m61_path)
if (!requireNamespace("readxl", quietly=TRUE)) stop("Package 'readxl' is required.")

m61 <- utils::read.delim(m61_path, stringsAsFactors=FALSE, check.names=FALSE)
m61$SampleID <- normalize_sample_id(m61$SampleID)
known_samples <- m61$SampleID

# ---- Tab 1: PatientID / SampleID / sample type ----
tab1 <- readxl::read_excel(mmc2_path, sheet="Tab 1", col_names=FALSE, .name_repair="minimal")
tab1 <- as.data.frame(tab1, check.names=FALSE)
if (ncol(tab1) < 3L) stop("Tab 1 has fewer than 3 columns.")

t1_pid <- fill_down(tab1[[1]])
t1_sid <- normalize_sample_id(tab1[[2]])
t1_type <- trim_chr(tab1[[3]])
keep <- !is.na(t1_sid) & t1_sid %in% known_samples

tab1_map <- unique(base::data.frame(
  PatientID_Tab1 = normalize_patient(t1_pid[keep]),
  SampleID = t1_sid[keep],
  SampleType_TableS1 = t1_type[keep],
  stringsAsFactors=FALSE
))

# ---- Tabs 4/6: micro-focus metadata ----
read_focus_sheet <- function(sheet) {
  x <- readxl::read_excel(mmc2_path, sheet=sheet, skip=1, .name_repair="minimal")
  x <- as.data.frame(x, check.names=FALSE)
  if (ncol(x) != 8L) stop(sheet, " expected 8 columns, found ", ncol(x))
  names(x) <- c("PatientID","SampleID","n_foci_reported","FocusLabel",
                "Location","Subtype","MicroTumorSize_mm","Distance_M_to_m_mm")
  x$SourceSheet <- sheet
  x$SourceExcelRow <- seq_len(nrow(x)) + 2L
  x$PatientID <- normalize_patient(fill_down(x$PatientID))
  x$SampleID <- normalize_sample_id(fill_down(x$SampleID))
  x$FocusLabel <- trim_chr(x$FocusLabel)
  x$Location <- trim_chr(x$Location)
  x$Subtype <- trim_chr(x$Subtype)
  x$n_foci_reported <- safe_num(x$n_foci_reported)
  x$MicroTumorSize_mm <- safe_num(x$MicroTumorSize_mm)
  x$Distance_M_to_m_mm <- safe_num(x$Distance_M_to_m_mm)
  x
}

focus <- rbind(read_focus_sheet("Tab 4"), read_focus_sheet("Tab 6"))
focus <- focus[!is.na(focus$SampleID) & focus$SampleID %in% known_samples, , drop=FALSE]
focus$Organ <- normalize_organ(m61$Layer1_observed[match(focus$SampleID, m61$SampleID)])

focus$FocusLabelUniqueWithinSample <- NA
for (sid in unique(focus$SampleID)) {
  idx <- which(focus$SampleID == sid)
  labs <- focus$FocusLabel[idx]
  for (j in idx) {
    lab <- focus$FocusLabel[[j]]
    focus$FocusLabelUniqueWithinSample[[j]] <-
      if (is.na(lab)) NA else sum(labs == lab, na.rm=TRUE) == 1L
  }
}

size_available <- sum(!is.na(focus$MicroTumorSize_mm))

focus_keep <- c(
  "PatientID","SampleID","Organ","FocusLabel","FocusLabelUniqueWithinSample",
  "n_foci_reported","Location","Subtype","Distance_M_to_m_mm",
  "SourceSheet","SourceExcelRow"
)
if (size_available > 0L) {
  focus_keep <- append(focus_keep, "MicroTumorSize_mm", after=match("Subtype", focus_keep))
}
focus_out <- focus[, focus_keep, drop=FALSE]
write_tsv(focus_out, out_focus)

# ---- Tabs 5/7: macro counts, auxiliary only ----
read_macro_sheet <- function(sheet) {
  x <- readxl::read_excel(mmc2_path, sheet=sheet, skip=1, .name_repair="minimal")
  x <- as.data.frame(x, check.names=FALSE)
  if (ncol(x) != 3L) stop(sheet, " expected 3 columns, found ", ncol(x))
  names(x) <- c("PatientID","SampleID","NumberMacrometFoci")
  x$PatientID <- normalize_patient(fill_down(x$PatientID))
  x$SampleID <- normalize_sample_id(fill_down(x$SampleID))
  x$NumberMacrometFoci <- safe_num(x$NumberMacrometFoci)
  x
}
macro <- rbind(read_macro_sheet("Tab 5"), read_macro_sheet("Tab 7"))
macro <- macro[!is.na(macro$SampleID) & macro$SampleID %in% known_samples, , drop=FALSE]

# ---- Resolve PatientID from all explicit sources ----
focus_ps <- unique(focus[, c("PatientID","SampleID")])
names(focus_ps)[1] <- "PatientID_Focus"
macro_ps <- unique(macro[, c("PatientID","SampleID")])
names(macro_ps)[1] <- "PatientID_Macro"

sh <- m61
sh$PatientID_Tab1 <- NA_character_
sh$PatientID_Focus <- NA_character_
sh$PatientID_Macro <- NA_character_
sh$SampleType_TableS1 <- NA_character_

for (i in seq_len(nrow(sh))) {
  sid <- sh$SampleID[[i]]
  t1 <- tab1_map[tab1_map$SampleID == sid, , drop=FALSE]
  fp <- focus_ps[focus_ps$SampleID == sid, , drop=FALSE]
  mp <- macro_ps[macro_ps$SampleID == sid, , drop=FALSE]
  if (nrow(t1)) {
    sh$PatientID_Tab1[[i]] <- collapse_unique(t1$PatientID_Tab1)
    sh$SampleType_TableS1[[i]] <- collapse_unique(t1$SampleType_TableS1)
  }
  if (nrow(fp)) sh$PatientID_Focus[[i]] <- collapse_unique(fp$PatientID_Focus)
  if (nrow(mp)) sh$PatientID_Macro[[i]] <- collapse_unique(mp$PatientID_Macro)
}

sh$PatientID <- NA_character_
sh$PatientID_conflict <- FALSE
for (i in seq_len(nrow(sh))) {
  vals <- c(sh$PatientID_Tab1[[i]], sh$PatientID_Focus[[i]], sh$PatientID_Macro[[i]])
  vals <- sort(unique(trim_chr(vals)))
  vals <- vals[!is.na(vals)]
  if (length(vals) == 1L) sh$PatientID[[i]] <- vals[[1]]
  if (length(vals) > 1L) {
    sh$PatientID[[i]] <- paste(vals, collapse=";")
    sh$PatientID_conflict[[i]] <- TRUE
  }
}

# ---- Pathology-derived section class ----
sh$Organ <- normalize_organ(sh$Layer1_observed)
l3 <- ifelse(is.na(sh$Layer3_observed), "", sh$Layer3_observed)

sh$HasMicroTumor <- grepl("micrometastasis tumor", l3, ignore.case=TRUE)
sh$HasMicroStroma <- grepl("micrometastasis stroma", l3, ignore.case=TRUE)
sh$HasMacroTumor <- grepl("macrometastasis tumor", l3, ignore.case=TRUE)
sh$HasMacroStroma <- grepl("macrometastasis stroma", l3, ignore.case=TRUE)

sh$SectionMicroMacroClass <- "Other"
sh$SectionMicroMacroClass[sh$HasMicroTumor & sh$HasMacroTumor] <- "Micro+Macro"
sh$SectionMicroMacroClass[sh$HasMicroTumor & !sh$HasMacroTumor] <- "Micro-only"
sh$SectionMicroMacroClass[!sh$HasMicroTumor & sh$HasMacroTumor] <- "Macro-only"

# ---- Focus coverage ----
sh$n_focus_table_rows <- 0L
sh$n_distinct_focus_labels <- 0L
sh$n_macro_foci_reported <- NA_real_

for (i in seq_len(nrow(sh))) {
  sid <- sh$SampleID[[i]]
  ff <- focus[focus$SampleID == sid, , drop=FALSE]
  mm <- macro[macro$SampleID == sid, , drop=FALSE]

  sh$n_focus_table_rows[[i]] <- nrow(ff)
  sh$n_distinct_focus_labels[[i]] <- length(unique(ff$FocusLabel[!is.na(ff$FocusLabel)]))

  mc <- unique(mm$NumberMacrometFoci[!is.na(mm$NumberMacrometFoci)])
  if (length(mc) == 1L) sh$n_macro_foci_reported[[i]] <- mc[[1]]
}

keep_cols <- c(
  "GSM","SampleID","PatientID","PatientID_conflict","SampleType_TableS1",
  "Organ","n_spots_raw","n_spots_after_qc","n_removed_by_qc",
  "HasMicroTumor","HasMicroStroma","HasMacroTumor","HasMacroStroma",
  "SectionMicroMacroClass","n_focus_table_rows","n_distinct_focus_labels",
  "n_macro_foci_reported","Layer1_observed","Layer2_observed","Layer3_observed"
)
sh <- sh[, keep_cols, drop=FALSE]
write_tsv(sh, out_sample)

# ---- Report ----
liver <- sh[sh$Organ == "Liver", , drop=FALSE]
liver_both <- liver[liver$SectionMicroMacroClass == "Micro+Macro", , drop=FALSE]
liver_micro <- liver[liver$HasMicroTumor, , drop=FALSE]

organ_tab <- table(sh$Organ, useNA="ifany")
class_tab <- table(sh$SectionMicroMacroClass)
n_patient_mapped <- sum(!is.na(sh$PatientID))
n_conflict <- sum(sh$PatientID_conflict)
n_liver_both_patients <- length(unique(liver_both$PatientID[!is.na(liver_both$PatientID)]))
micro_no_focus <- liver_micro$SampleID[liver_micro$n_focus_table_rows == 0L]
focus_nonunique <- sum(!is.na(focus$FocusLabelUniqueWithinSample) & !focus$FocusLabelUniqueWithinSample)

con <- file(out_report, open="wt")
sink(con)

cat("============================================================\n")
cat("M6.2 GSE294385 patient / sample / focus hierarchy reconstruction\n")
cat("============================================================\n\n")

cat("[PATIENT / SAMPLE MAPPING]\n")
cat("IX IDs normalized: IX56688 -> IX_56688 (same for IX56689/IX56690).\n")
cat("Visium samples: ", nrow(sh), "\n", sep="")
cat("Tab 1 rows matched to known Visium SampleID after ID normalization: ", nrow(tab1_map), "\n", sep="")
cat("Samples with resolved PatientID: ", n_patient_mapped, "/", nrow(sh), "\n", sep="")
cat("PatientID conflicts across explicit sources: ", n_conflict, "\n\n", sep="")

cat("[ORGAN]\n"); print(organ_tab); cat("\n")
cat("[SECTION MICRO/MACRO CLASS]\n"); print(class_tab); cat("\n")

cat("[LIVER PRIMARY ANALYSIS STRUCTURE]\n")
cat("Liver sections: ", nrow(liver), "\n", sep="")
cat("Liver Micro+Macro sections: ", nrow(liver_both), "\n", sep="")
cat("Resolved patients represented by liver Micro+Macro sections: ",
    n_liver_both_patients, "\n", sep="")
cat("Liver Micro-only sections: ", sum(liver$SectionMicroMacroClass=="Micro-only"), "\n", sep="")
cat("Liver Macro-only sections: ", sum(liver$SectionMicroMacroClass=="Macro-only"), "\n", sep="")
cat("Liver sections containing micro tumor: ", nrow(liver_micro), "\n", sep="")
cat("Micro-bearing liver sections with explicit focus records: ",
    sum(liver_micro$n_focus_table_rows > 0L), "/", nrow(liver_micro), "\n", sep="")
if (length(micro_no_focus)) cat("Without focus records: ", paste(micro_no_focus, collapse=", "), "\n", sep="")
cat("\n")

cat("[EXPLICIT MICRO-FOCUS METADATA]\n")
cat("Matched focus rows: ", nrow(focus), "\n", sep="")
cat("Liver focus rows: ", sum(focus$Organ=="Liver"), "\n", sep="")
cat("Lung focus rows: ", sum(focus$Organ=="Lung"), "\n", sep="")
cat("Distinct Visium sections with focus records: ", length(unique(focus$SampleID)), "\n", sep="")
cat("Missing FocusLabel: ", sum(is.na(focus$FocusLabel)), "\n", sep="")
cat("Non-unique FocusLabel within section: ", focus_nonunique, "\n", sep="")
cat("MicroTumorSize_mm nonmissing among matched rows: ", size_available, "\n", sep="")
cat("Distance_M_to_m_mm nonmissing: ", sum(!is.na(focus$Distance_M_to_m_mm)), "\n\n", sep="")

cat("[MACRO FOCUS COUNTS]\n")
cat("Matched rows in Tabs 5/7: ", nrow(macro), "\n", sep="")
cat("Macro focus count is auxiliary and not required for inclusion.\n\n")

cat("[FREEZE BOUNDARY]\n")
cat("- Section-level organ and micro/macro labels are directly supported by Layer1/Layer3.\n")
cat("- PatientID uses only explicit Table S1 evidence.\n")
cat("- Focus records are explicit metadata records, but Layer3 does not assign each spot to a specific FocusLabel.\n")
cat("- Section/region-level analysis is valid now; focus-level SE analysis needs an additional validated spatial mapping step.\n")
cat("- No connected-component lesion segmentation is introduced here.\n")

sink()
close(con)

cat("M6.2 completed.\n")
cat("Report: ", out_report, "\n", sep="")
