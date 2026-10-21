#!/usr/bin/env Rscript

# ==============================================================================
# M5-Bio.2.2B v3 — Finalize T12 recurrent spatial MPs
#
# PURPOSE
# -------
# Freeze the threshold-sensitivity decision at T12 (12/12/4) and convert the
# audit output into the formal MP result set used by all downstream M5 analyses.
#
# IMPORTANT
# ---------
# - No NMF is rerun.
# - No robust filtering is rerun.
# - No MP clustering is rerun.
# - No biological annotation is used.
# - No SE5/SE7 information is used.
# - The only operation is to extract the PREVIOUSLY COMPUTED T12 solution,
#   rename IDs deterministically, and produce clean final tables/QC figures.
#
# FINAL ID POLICY
# ---------------
# PT_T12_MP01 -> PT_MP01
# ...
# HM_T12_MP01 -> HM_MP01
#
# The algorithmic order is preserved; MPs are NOT reordered by biology.
#
# INPUT
# -----
# ./SE_metastasis/results/01_panCancer_LM/
#   M5_liver_associated_common_SE/M5_3_biological_anchoring/
#
#   M5_Bio_2_2A_GSE272362_MP_threshold_audit_v1/
#     tables/all_threshold_MP_summary.tsv
#     tables/all_threshold_MP_membership.tsv
#     tables/all_threshold_MP_top50_genes.tsv
#     tables/threshold_summary_10_to_15.tsv
#
#   M5_Bio_2_2_GSE272362_recurrent_spatial_MP_v1/
#     tables/PT_HM_program_filter_audit.tsv
#     tables/PT_HM_selected_program_top50.tsv
#
# OUTPUT
# ------
# .../M5_Bio_2_2B_GSE272362_final_T12_MP_v1/
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

set.seed(20260911)

# ==============================================================================
# 0. Paths
# ==============================================================================

BASE <- "./SE_metastasis"

ROOT <- file.path(
  BASE,
  "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE",
  "M5_3_biological_anchoring"
)

AUDIT_ROOT <- file.path(
  ROOT,
  "M5_Bio_2_2A_GSE272362_MP_threshold_audit_v1"
)

MP22_ROOT <- file.path(
  ROOT,
  "M5_Bio_2_2_GSE272362_recurrent_spatial_MP_v1"
)

OUT_ROOT <- file.path(
  ROOT,
  "M5_Bio_2_2B_GSE272362_final_T12_MP_v1"
)

TABLE_DIR <- file.path(OUT_ROOT, "tables")
FIGURE_DIR <- file.path(OUT_ROOT, "figures")
RDS_DIR <- file.path(OUT_ROOT, "rds")
REPORT_DIR <- file.path(OUT_ROOT, "reports")

for (d in c(TABLE_DIR, FIGURE_DIR, RDS_DIR, REPORT_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

T12 <- 12L
EXPECTED_PT_MPS <- 5L
EXPECTED_HM_MPS <- 4L
EXPECTED_SELECTED_PER_STATUS <- 78L

# ==============================================================================
# 1. Read inputs
# ==============================================================================

files <- list(
  summary = file.path(
    AUDIT_ROOT, "tables",
    "all_threshold_MP_summary.tsv"
  ),
  membership = file.path(
    AUDIT_ROOT, "tables",
    "all_threshold_MP_membership.tsv"
  ),
  genes = file.path(
    AUDIT_ROOT, "tables",
    "all_threshold_MP_top50_genes.tsv"
  ),
  threshold_summary = file.path(
    AUDIT_ROOT, "tables",
    "threshold_summary_10_to_15.tsv"
  ),
  filter_audit = file.path(
    MP22_ROOT, "tables",
    "PT_HM_program_filter_audit.tsv"
  ),
  selected_top50 = file.path(
    MP22_ROOT, "tables",
    "PT_HM_selected_program_top50.tsv"
  )
)

missing_files <- unlist(files)[
  !file.exists(unlist(files))
]

if (length(missing_files) > 0L) {
  stop(
    "Missing input files:\n",
    paste(missing_files, collapse = "\n")
  )
}

mp_summary_all <- fread(files$summary)
mp_membership_all <- fread(files$membership)
mp_genes_all <- fread(files$genes)
threshold_summary <- fread(files$threshold_summary)
filter_audit <- fread(files$filter_audit)
selected_top50 <- fread(files$selected_top50)

# ==============================================================================
# 1B. Ordering helper
# ==============================================================================

# data.table::setorder()/setorderv() only accept existing column names.
# Use a temporary explicit status-order column instead of an expression.
order_by_status <- function(dt, extra_cols = character()) {
  if (!"DiseaseStatus" %in% names(dt)) {
    stop("DiseaseStatus column is required for status ordering.")
  }

  tmp_col <- ".StatusOrder_tmp"

  if (tmp_col %in% names(dt)) {
    stop("Temporary ordering column already exists: ", tmp_col)
  }

  dt[
    ,
    (tmp_col) := match(
      DiseaseStatus,
      c("PT", "HM")
    )
  ]

  data.table::setorderv(
    dt,
    c(
      tmp_col,
      extra_cols
    )
  )

  dt[
    ,
    (tmp_col) := NULL
  ]

  invisible(dt)
}


# ==============================================================================
# 2. Extract T12 solution
# ==============================================================================

mp_summary <- mp_summary_all[
  Threshold == T12
]

mp_membership <- mp_membership_all[
  Threshold == T12
]

mp_genes <- mp_genes_all[
  Threshold == T12
]

if (nrow(mp_summary) == 0L ||
    nrow(mp_membership) == 0L ||
    nrow(mp_genes) == 0L) {
  stop("T12 result is absent from audit outputs.")
}

if (sum(mp_summary$DiseaseStatus == "PT") != EXPECTED_PT_MPS) {
  stop(
    "Expected ",
    EXPECTED_PT_MPS,
    " PT MPs at T12; observed ",
    sum(mp_summary$DiseaseStatus == "PT"),
    "."
  )
}

if (sum(mp_summary$DiseaseStatus == "HM") != EXPECTED_HM_MPS) {
  stop(
    "Expected ",
    EXPECTED_HM_MPS,
    " HM MPs at T12; observed ",
    sum(mp_summary$DiseaseStatus == "HM"),
    "."
  )
}

# ==============================================================================
# 3. Deterministic ID map
# ==============================================================================

old_ids <- mp_summary[
  order(
    match(DiseaseStatus, c("PT", "HM")),
    MP_ID
  ),
  .(
    Old_MP_ID = MP_ID,
    DiseaseStatus
  )
]

old_ids[
  ,
  MPIndex := seq_len(.N),
  by = DiseaseStatus
]

old_ids[
  ,
  Final_MP_ID := sprintf(
    "%s_MP%02d",
    DiseaseStatus,
    MPIndex
  )
]

id_map <- old_ids[
  ,
  .(
    Old_MP_ID,
    Final_MP_ID,
    DiseaseStatus,
    MPIndex
  )
]

if (anyDuplicated(id_map$Final_MP_ID)) {
  stop("Final MP IDs are not unique.")
}

fwrite(
  id_map,
  file.path(
    TABLE_DIR,
    "T12_final_MP_ID_map.tsv"
  ),
  sep = "\t"
)

# Helper to apply mapping.
apply_id_map <- function(dt) {
  out <- merge(
    dt,
    id_map[
      ,
      .(
        MP_ID = Old_MP_ID,
        Final_MP_ID
      )
    ],
    by = "MP_ID",
    all.x = TRUE,
    sort = FALSE
  )

  if (anyNA(out$Final_MP_ID)) {
    stop("Failed to map at least one T12 MP ID.")
  }

  out
}

# ==============================================================================
# 4. Final summary
# ==============================================================================

summary2 <- apply_id_map(mp_summary)

summary2[
  ,
  `:=`(
    Threshold = NULL,
    MP_ID = NULL
  )
]

setnames(
  summary2,
  "Final_MP_ID",
  "MP_ID"
)

setcolorder(
  summary2,
  c(
    "MP_ID",
    "DiseaseStatus",
    "FounderProgram",
    "nPrograms",
    "nSections",
    "nPatients",
    "SectionIndependent4plus",
    "PatientIndependent3plus",
    "MedianMemberConsensusOverlap",
    "MinMemberConsensusOverlap",
    "MaxMemberConsensusOverlap"
  )
)

order_by_status(
  summary2,
  extra_cols = "MP_ID"
)

fwrite(
  summary2,
  file.path(
    TABLE_DIR,
    "T12_final_MP_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 5. Final membership
# ==============================================================================

membership2 <- apply_id_map(mp_membership)

membership2[
  ,
  `:=`(
    Threshold = NULL,
    MP_ID = NULL
  )
]

setnames(
  membership2,
  "Final_MP_ID",
  "MP_ID"
)

setcolorder(
  membership2,
  c(
    "MP_ID",
    "DiseaseStatus",
    "Program",
    "ImageName",
    "PatientID",
    "MemberConsensusOverlap"
  )
)

order_by_status(
  membership2,
  extra_cols = c(
    "MP_ID",
    "ImageName",
    "Program"
  )
)

fwrite(
  membership2,
  file.path(
    TABLE_DIR,
    "T12_final_MP_membership.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 6. Final consensus top-50 genes
# ==============================================================================

genes2 <- apply_id_map(mp_genes)

genes2[
  ,
  `:=`(
    Threshold = NULL,
    MP_ID = NULL
  )
]

setnames(
  genes2,
  "Final_MP_ID",
  "MP_ID"
)

setcolorder(
  genes2,
  c(
    "MP_ID",
    "DiseaseStatus",
    "GeneRank",
    "Gene",
    "Frequency",
    "MaxNMFLoading"
  )
)

order_by_status(
  genes2,
  extra_cols = c(
    "MP_ID",
    "GeneRank"
  )
)

gene_count_check <- genes2[
  ,
  .(
    nGenes = .N,
    nUniqueGenes = uniqueN(Gene)
  ),
  by = .(
    DiseaseStatus,
    MP_ID
  )
]

if (any(gene_count_check$nGenes != 50L) ||
    any(gene_count_check$nUniqueGenes != 50L)) {
  stop("At least one final MP does not have exactly 50 unique genes.")
}

fwrite(
  genes2,
  file.path(
    TABLE_DIR,
    "T12_final_MP_top50_genes.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 7. Formal assignment table for ALL robust-selected programs
# ==============================================================================

selected_meta <- filter_audit[
  SelectedFinal == TRUE,
  .(
    Program,
    ImageName,
    PatientID,
    DiseaseStatus,
    BestIntraOverlap,
    BestInterSectionOverlap,
    BestOtherPatientOverlap,
    IndependentPatientSupport10
  )
]

selected_count_check <- selected_meta[
  ,
  .N,
  by = DiseaseStatus
]

if (any(
  selected_count_check$N != EXPECTED_SELECTED_PER_STATUS
)) {
  warning(
    "Expected 78 robust-selected programs per status; observed: ",
    paste(
      selected_count_check$DiseaseStatus,
      selected_count_check$N,
      sep = "=",
      collapse = ", "
    )
  )
}

assignment <- merge(
  selected_meta,
  membership2[
    ,
    .(
      Program,
      MP_ID,
      MemberConsensusOverlap
    )
  ],
  by = "Program",
  all.x = TRUE,
  sort = FALSE
)

assignment[
  ,
  AssignmentStatus := ifelse(
    is.na(MP_ID),
    "Unclustered_robust_program",
    "Assigned_to_T12_MP"
  )
]

setcolorder(
  assignment,
  c(
    "DiseaseStatus",
    "Program",
    "ImageName",
    "PatientID",
    "AssignmentStatus",
    "MP_ID",
    "MemberConsensusOverlap",
    "BestIntraOverlap",
    "BestInterSectionOverlap",
    "BestOtherPatientOverlap",
    "IndependentPatientSupport10"
  )
)

order_by_status(
  assignment,
  extra_cols = c(
    "AssignmentStatus",
    "MP_ID",
    "ImageName",
    "Program"
  )
)

fwrite(
  assignment,
  file.path(
    TABLE_DIR,
    "T12_final_robust_program_assignment.tsv"
  ),
  sep = "\t"
)

unclustered <- assignment[
  AssignmentStatus == "Unclustered_robust_program"
]

fwrite(
  unclustered,
  file.path(
    TABLE_DIR,
    "T12_final_unclustered_robust_programs.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 8. Section- and patient-level MP recurrence matrices
# ==============================================================================

section_presence_long <- unique(
  membership2[
    ,
    .(
      DiseaseStatus,
      ImageName,
      PatientID,
      MP_ID,
      Present = 1L
    )
  ]
)

section_presence <- dcast(
  section_presence_long,
  DiseaseStatus + ImageName + PatientID ~ MP_ID,
  value.var = "Present",
  fill = 0L
)

order_by_status(
  section_presence,
  extra_cols = "ImageName"
)

fwrite(
  section_presence,
  file.path(
    TABLE_DIR,
    "T12_final_MP_section_presence.tsv"
  ),
  sep = "\t"
)

patient_presence_long <- unique(
  membership2[
    ,
    .(
      DiseaseStatus,
      PatientID,
      MP_ID,
      Present = 1L
    )
  ]
)

patient_presence <- dcast(
  patient_presence_long,
  DiseaseStatus + PatientID ~ MP_ID,
  value.var = "Present",
  fill = 0L
)

order_by_status(
  patient_presence,
  extra_cols = "PatientID"
)

fwrite(
  patient_presence,
  file.path(
    TABLE_DIR,
    "T12_final_MP_patient_presence.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 9. T12-level QC summary
# ==============================================================================

# Explicit casts below are intentional. data.table requires each grouped output
# column to have the same type across groups. PT has 5 MPs and HM has 4 MPs;
# median(integer_vector) can therefore return integer for one group and double
# for the other, which otherwise triggers a type mismatch.

threshold12 <- threshold_summary[
  Threshold == T12
]

final_qc <- summary2[
  ,
  .(
    nMPs = as.integer(.N),
    nProgramsAssigned = as.integer(sum(nPrograms)),
    MedianProgramsPerMP = as.numeric(median(nPrograms)),
    MedianSectionsPerMP = as.numeric(median(nSections)),
    MinSectionsPerMP = as.integer(min(nSections)),
    MedianPatientsPerMP = as.numeric(median(nPatients)),
    MinPatientsPerMP = as.integer(min(nPatients)),
    AllMPsSection4plus = as.logical(all(SectionIndependent4plus)),
    AllMPsPatient3plus = as.logical(all(PatientIndependent3plus))
  ),
  by = DiseaseStatus
]

final_qc <- merge(
  final_qc,
  threshold12[
    ,
    .(
      DiseaseStatus,
      nSelectedPrograms,
      FractionSelectedProgramsClustered
    )
  ],
  by = "DiseaseStatus",
  all.x = TRUE
)

order_by_status(
  final_qc
)

fwrite(
  final_qc,
  file.path(
    TABLE_DIR,
    "T12_final_MP_QC_summary.tsv"
  ),
  sep = "\t"
)

# ==============================================================================
# 10. Figures
# ==============================================================================

plot_dt <- melt(
  summary2[
    ,
    .(
      MP_ID,
      DiseaseStatus,
      nPrograms,
      nSections,
      nPatients
    )
  ],
  id.vars = c(
    "MP_ID",
    "DiseaseStatus"
  ),
  variable.name = "Metric",
  value.name = "Count"
)

plot_dt[
  ,
  Metric := factor(
    Metric,
    levels = c(
      "nPrograms",
      "nSections",
      "nPatients"
    ),
    labels = c(
      "Programs",
      "Sections",
      "Patients"
    )
  )
]

plot_dt[
  ,
  MP_ID := factor(
    MP_ID,
    levels = summary2$MP_ID
  )
]

p1 <- ggplot(
  plot_dt,
  aes(
    x = MP_ID,
    y = Count,
    shape = Metric,
    group = Metric
  )
) +
  geom_point(
    position = position_dodge(
      width = 0.45
    ),
    size = 2.5
  ) +
  facet_grid(
    . ~ DiseaseStatus,
    scales = "free_x",
    space = "free_x"
  ) +
  labs(
    x = NULL,
    y = "Count",
    shape = NULL,
    title = "Final T12 recurrent spatial MP support"
  ) +
  theme_bw(
    base_size = 11
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "bottom"
  )

ggsave(
  file.path(
    FIGURE_DIR,
    "T12_final_MP_recurrence_support.pdf"
  ),
  p1,
  width = 9,
  height = 4.8
)

# MP x section presence heatmap.
presence_long <- melt(
  section_presence,
  id.vars = c(
    "DiseaseStatus",
    "ImageName",
    "PatientID"
  ),
  variable.name = "MP_ID",
  value.name = "Present"
)

presence_long <- presence_long[
  Present == 1L
]

p2 <- ggplot(
  presence_long,
  aes(
    x = ImageName,
    y = MP_ID
  )
) +
  geom_tile() +
  facet_grid(
    DiseaseStatus ~ .,
    scales = "free",
    space = "free"
  ) +
  labs(
    x = "Spatial section",
    y = "Final MP",
    title = "Section-level recurrence of final T12 MPs"
  ) +
  theme_bw(
    base_size = 10
  ) +
  theme(
    axis.text.x = element_text(
      angle = 60,
      hjust = 1,
      vjust = 1
    )
  )

ggsave(
  file.path(
    FIGURE_DIR,
    "T12_final_MP_section_presence.pdf"
  ),
  p2,
  width = 10,
  height = 5.8
)

# ==============================================================================
# 11. Save core RDS
# ==============================================================================

saveRDS(
  list(
    threshold = T12,
    ID_map = id_map,
    MP_summary = summary2,
    MP_membership = membership2,
    MP_top50_genes = genes2,
    robust_program_assignment = assignment,
    section_presence = section_presence,
    patient_presence = patient_presence,
    QC_summary = final_qc
  ),
  file.path(
    RDS_DIR,
    "M5_Bio_2_2B_final_T12_MP_core_results.rds"
  )
)

# ==============================================================================
# 12. Report
# ==============================================================================

report_file <- file.path(
  REPORT_DIR,
  "M5_Bio_2_2B_final_T12_MP_report.txt"
)

sink(report_file)

cat(
  "M5-Bio.2.2B v3 — FINAL T12 RECURRENT SPATIAL MPs\n"
)
cat(
  "=================================================\n\n"
)

cat(
  "FINALIZED THRESHOLD\n"
)
cat(
  "Robust filtering: frozen from M5-Bio.2.2 (35 / 10 / 10).\n"
)
cat(
  "MP clustering: T12 = 12 / 12 / 4.\n"
)
cat(
  "The threshold was frozen before scRNA annotation, SE5/SE7 integration,\n"
)
cat(
  "or biological interpretation.\n\n"
)

cat(
  "ID POLICY\n"
)
print(id_map)
cat("\n")

cat(
  "FINAL MP SUMMARY\n"
)
print(summary2)
cat("\n")

cat(
  "STATUS-LEVEL QC\n"
)
print(final_qc)
cat("\n")

cat(
  "UNCLUSTERED ROBUST PROGRAMS\n"
)
print(
  unclustered[
    ,
    .N,
    by = DiseaseStatus
  ]
)
cat("\n")

cat(
  "BIOLOGICAL INTERPRETATION BOUNDARY\n"
)
cat(
  "These are final recurrent spatial MP definitions only.\n"
)
cat(
  "No cellular identity, functional annotation, SE5/SE7 association,\n"
)
cat(
  "or PT-HM biological correspondence is assigned in this step.\n"
)

sink()

if (requireNamespace("sessioninfo", quietly = TRUE)) {
  writeLines(
    capture.output(
      sessioninfo::session_info()
    ),
    file.path(
      REPORT_DIR,
      "session_info.txt"
    )
  )
} else {
  writeLines(
    capture.output(
      sessionInfo()
    ),
    file.path(
      REPORT_DIR,
      "session_info.txt"
    )
  )
}

message(
  "\n[DONE] Final T12 MP result set created."
)
message(
  "Report: ",
  report_file
)
message(
  "Final summary: ",
  file.path(
    TABLE_DIR,
    "T12_final_MP_summary.tsv"
  )
)
