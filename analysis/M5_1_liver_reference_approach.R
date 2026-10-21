#!/usr/bin/env Rscript

# ==============================================================================
# M5.1 — common SE remodeling 是否朝肝脏生态状态靠近？
# Project: Pan-cancer spatial ecotype rewiring during metastatic progression
#
# 核心问题：
#   M4 已冻结 SE7 recurrent gain、SE5 recurrent loss。
#   M5.1 不再筛选 common SE，而是判断：
#   1) PT -> HM 是否使 SE7 / SE5 更接近独立的肝脏生态参照；
#   2) 这种“靠近”是否同时支持 M4 的共同方向：
#        SE7: gain (+)
#        SE5: loss (-)
#
# 重要边界：
#   - Full-8 为主；Core-6 仅敏感性分析。
#   - HCC-primary、ICC-primary、HCC-adjacent/PN、ICC-adjacent/PN、
#     healthy liver 分开分析，不合并成单一 liver reference。
#   - 所有 9 个 SE 保留作背景，不重新做 M4 式筛选。
#   - patient 为生物学重复；癌种 centroid 与 reference centroid 均为 patient-equal mean CLR。
#   - 本脚本不做 whole-composition convergence，不生成 composite score。
#
# 主要定义：
#   PT_gap = |PT_CLR - Ref_CLR|
#   HM_gap = |HM_CLR - Ref_CLR|
#   GapReduction = PT_gap - HM_gap
#     > 0 : HM 比 PT 更接近该 reference
#     < 0 : HM 比 PT 更远离该 reference
#
# 对 SE7 / SE5 进一步定义 JointSupport：
#   SE7: reference 位于 PT 的更高方向 + HM 实际增加 + HM 更接近 reference
#   SE5: reference 位于 PT 的更低方向 + HM 实际降低 + HM 更接近 reference
#
# 这一区分很重要：
#   “HM 更接近 reference”本身并不一定支持 M4 的 SE7↑ / SE5↓。
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

# ------------------------------------------------------------------------------
# 0. 路径
# ------------------------------------------------------------------------------

BASE <- "./SE_metastasis"

M3_INPUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M3_host_organ_convergence", "M3_1_input"
)

PT_HM_FILE <- file.path(M3_INPUT_DIR, "M3_1_patient_full8_CLR.tsv")
REF_FILE   <- file.path(M3_INPUT_DIR, "M3_1_liver_reference_patient_CLR.tsv")
REF_MANIFEST_FILE <- file.path(M3_INPUT_DIR, "M3_1_liver_reference_manifest.tsv")

OUT_DIR <- file.path(
  BASE, "results", "01_panCancer_LM",
  "M5_liver_associated_common_SE", "M5_1_liver_reference_approach"
)
TABLE_DIR <- file.path(OUT_DIR, "tables")
PLOT_DIR  <- file.path(OUT_DIR, "plots")
REPORT_DIR <- file.path(OUT_DIR, "reports")

dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(REPORT_DIR, recursive = TRUE, showWarnings = FALSE)

for (f in c(PT_HM_FILE, REF_FILE)) {
  if (!file.exists(f)) stop("缺少输入文件：", f)
}

# ------------------------------------------------------------------------------
# 1. 固定分析对象
# ------------------------------------------------------------------------------

FULL8 <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC", "PNET", "SINET")
CORE6 <- c("CRC", "PDAC", "GC", "UVM", "LUAD", "TNBC")
SE_LEVELS <- paste0("SE", 1:9)

FOCUS_SE <- c("SE7", "SE5")
EXPECTED_SIGN <- c(SE7 = 1L, SE5 = -1L)
M4_PATTERN <- c(
  SE7 = "M4 recurrent gain",
  SE5 = "M4 recurrent loss"
)

# ------------------------------------------------------------------------------
# 2. 工具函数
# ------------------------------------------------------------------------------

pick_col <- function(dt, candidates, required = FALSE, label = NULL) {
  hit <- candidates[candidates %in% names(dt)]
  if (length(hit) > 0) return(hit[1])
  if (required) {
    stop(
      "无法识别字段", if (!is.null(label)) paste0(" [", label, "]") else "",
      "。候选字段：", paste(candidates, collapse = ", "),
      "\n当前字段：", paste(names(dt), collapse = ", ")
    )
  }
  NA_character_
}

standardize_status <- function(x) {
  z <- toupper(trimws(as.character(x)))
  z[z %in% c("PRIMARY", "PRIMARY_TUMOR", "PRIMARY TUMOR", "TUMOR", "T")] <- "PT"
  z[z %in% c("LIVER_METASTASIS", "LIVER METASTASIS", "LM", "METASTASIS", "MET")] <- "HM"
  z[z %in% c("ADJACENT", "ADJ", "PARA", "PARATUMOR", "PARA-TUMOR",
             "NON-TUMOR", "NON_TUMOR", "NORMAL_ADJACENT", "NONTUMOR")] <- "PN"
  z
}

first_nonmissing <- function(x) {
  x <- x[!is.na(x) & nzchar(as.character(x))]
  if (length(x) == 0) return(NA)
  x[1]
}

assert_se_cols <- function(dt, object_name) {
  missing_se <- setdiff(SE_LEVELS, names(dt))
  if (length(missing_se) > 0) {
    stop(
      object_name, " 缺少 CLR 字段：", paste(missing_se, collapse = ", "),
      "\n当前字段：", paste(names(dt), collapse = ", ")
    )
  }
  invisible(TRUE)
}

make_reference_group <- function(dt) {
  cancer_col <- pick_col(
    dt, c("CancerType", "Cancer", "cancer_type"),
    required = TRUE, label = "CancerType"
  )
  status_col <- pick_col(
    dt, c("DiseaseStatus", "Status", "disease_status"),
    required = FALSE
  )
  tissue_col <- pick_col(
    dt, c("TissueSite", "Tissue", "Organ", "tissue_site"),
    required = FALSE
  )
  pre_group_col <- pick_col(
    dt, c("ReferenceGroup", "Reference", "ReferenceLabel", "RefGroup"),
    required = FALSE
  )

  cancer <- toupper(trimws(as.character(dt[[cancer_col]])))
  status <- if (!is.na(status_col)) standardize_status(dt[[status_col]]) else rep(NA_character_, nrow(dt))
  tissue <- if (!is.na(tissue_col)) toupper(trimws(as.character(dt[[tissue_col]]))) else rep(NA_character_, nrow(dt))

  g <- rep(NA_character_, nrow(dt))

  # 如果已有 reference group，先尝试规范化
  if (!is.na(pre_group_col)) {
    raw <- toupper(gsub("[^A-Z0-9]+", "_", trimws(as.character(dt[[pre_group_col]]))))
    g[grepl("^HCC.*(PRIMARY|PT|TUMOU?R)$|^HCC_PRIMARY$", raw)] <- "HCC_primary"
    g[grepl("^ICC.*(PRIMARY|PT|TUMOU?R)$|^ICC_PRIMARY$", raw)] <- "ICC_primary"
    g[grepl("^HCC.*(PN|ADJ|ADJACENT|NON)", raw)] <- "HCC_adjacent"
    g[grepl("^ICC.*(PN|ADJ|ADJACENT|NON)", raw)] <- "ICC_adjacent"
    g[grepl("HEALTHY.*LIVER|NORMAL.*LIVER|LIVER.*HEALTHY|LIVER.*NORMAL", raw)] <- "Healthy_liver"
  }

  # 用 CancerType / DiseaseStatus / TissueSite 补齐
  g[is.na(g) & cancer == "HCC" & status == "PT"] <- "HCC_primary"
  g[is.na(g) & cancer == "ICC" & status == "PT"] <- "ICC_primary"
  g[is.na(g) & cancer == "HCC" & status == "PN"] <- "HCC_adjacent"
  g[is.na(g) & cancer == "ICC" & status == "PN"] <- "ICC_adjacent"

  # healthy liver：必须是 Normal + Liver，不把其他 Normal 组织混入
  g[is.na(g) & cancer == "NORMAL" & tissue == "LIVER"] <- "Healthy_liver"

  # 若 frozen reference 文件中 healthy liver 已只有 Normal 行但缺 TissueSite，
  # 仅在无法识别且 CancerType=Normal 时保留为候选并明确报警。
  unresolved_normal <- which(is.na(g) & cancer == "NORMAL")
  if (length(unresolved_normal) > 0) {
    warning(
      "存在 CancerType=Normal 但无法确认 TissueSite=Liver 的 reference 行；",
      "这些行不会自动纳入 Healthy_liver。请检查 reference manifest。"
    )
  }

  g
}

add_reference_class <- function(x) {
  fifelse(
    x %in% c("HCC_primary", "ICC_primary"),
    "Liver_tumor_reference",
    fifelse(
      x %in% c("HCC_adjacent", "ICC_adjacent", "Healthy_liver"),
      "Non_tumor_liver_reference",
      NA_character_
    )
  )
}

safe_binom_p <- function(k, n) {
  if (is.na(n) || n <= 0) return(NA_real_)
  binom.test(k, n, p = 0.5, alternative = "two.sided")$p.value
}

# ------------------------------------------------------------------------------
# 3. 读取并审计输入
# ------------------------------------------------------------------------------

pt_hm <- fread(PT_HM_FILE)
ref <- fread(REF_FILE)
ref_manifest <- if (file.exists(REF_MANIFEST_FILE)) fread(REF_MANIFEST_FILE) else NULL

assert_se_cols(pt_hm, "M3_1_patient_full8_CLR.tsv")
assert_se_cols(ref, "M3_1_liver_reference_patient_CLR.tsv")

pt_cancer_col <- pick_col(
  pt_hm, c("CancerType", "Cancer", "cancer_type"),
  required = TRUE, label = "CancerType"
)
pt_status_col <- pick_col(
  pt_hm, c("DiseaseStatus", "Status", "disease_status"),
  required = TRUE, label = "DiseaseStatus"
)
pt_patient_col <- pick_col(
  pt_hm, c("PatientID", "Patient", "patient_id"),
  required = TRUE, label = "PatientID"
)

setnames(pt_hm, c(pt_cancer_col, pt_status_col, pt_patient_col),
         c("CancerType", "DiseaseStatus", "PatientID"))
pt_hm[, CancerType := toupper(trimws(as.character(CancerType)))]
pt_hm[, DiseaseStatus := standardize_status(DiseaseStatus)]

pt_hm <- pt_hm[
  CancerType %in% FULL8 & DiseaseStatus %in% c("PT", "HM")
]

if (nrow(pt_hm) == 0) stop("Full-8 PT/HM 输入为空，请检查字段内容。")

# 若 reference 文件缺 TissueSite 等辅助字段，尝试从 manifest 按 PatientID 补齐
ref_patient_col <- pick_col(
  ref, c("PatientID", "Patient", "patient_id"),
  required = TRUE, label = "reference PatientID"
)
if (ref_patient_col != "PatientID") setnames(ref, ref_patient_col, "PatientID")

if (!is.null(ref_manifest)) {
  man_patient_col <- pick_col(
    ref_manifest, c("PatientID", "Patient", "patient_id"),
    required = FALSE
  )

  if (!is.na(man_patient_col)) {
    if (man_patient_col != "PatientID") setnames(ref_manifest, man_patient_col, "PatientID")

    useful_cols <- intersect(
      c("PatientID", "CancerType", "Cancer", "cancer_type",
        "DiseaseStatus", "Status", "disease_status",
        "TissueSite", "Tissue", "Organ", "tissue_site",
        "ReferenceGroup", "Reference", "ReferenceLabel", "RefGroup"),
      names(ref_manifest)
    )

    if (length(useful_cols) > 1) {
      man_small <- ref_manifest[, lapply(.SD, first_nonmissing),
                                by = PatientID, .SDcols = setdiff(useful_cols, "PatientID")]

      # 只补 reference 文件中不存在的字段，避免覆盖 frozen CLR 文件现有信息
      cols_to_add <- setdiff(names(man_small), c("PatientID", names(ref)))
      if (length(cols_to_add) > 0) {
        ref <- merge(
          ref,
          man_small[, c("PatientID", cols_to_add), with = FALSE],
          by = "PatientID",
          all.x = TRUE,
          sort = FALSE
        )
      }
    }
  }
}

ref[, ReferenceGroup := make_reference_group(ref)]
ref[, ReferenceClass := add_reference_class(ReferenceGroup)]

wanted_refs <- c(
  "HCC_primary", "ICC_primary",
  "HCC_adjacent", "ICC_adjacent",
  "Healthy_liver"
)

unresolved <- ref[is.na(ReferenceGroup)]
if (nrow(unresolved) > 0) {
  fwrite(
    unresolved,
    file.path(TABLE_DIR, "M5_1_unresolved_reference_rows.tsv"),
    sep = "\t"
  )
}

ref <- ref[ReferenceGroup %in% wanted_refs]
if (nrow(ref) == 0) {
  stop(
    "未能从 M3_1_liver_reference_patient_CLR.tsv 识别任何预期 reference group。\n",
    "请查看输出中的 unresolved reference rows，或手动检查字段。"
  )
}

# 输入审计
pt_counts <- unique(pt_hm[, .(CancerType, DiseaseStatus, PatientID)])[
  , .(nPatients = uniqueN(PatientID)), by = .(CancerType, DiseaseStatus)
][order(match(CancerType, FULL8), DiseaseStatus)]

ref_counts <- unique(ref[, .(ReferenceGroup, ReferenceClass, PatientID)])[
  , .(nPatients = uniqueN(PatientID)),
  by = .(ReferenceClass, ReferenceGroup)
][order(match(ReferenceGroup, wanted_refs))]

fwrite(pt_counts, file.path(TABLE_DIR, "M5_1_PT_HM_patient_counts.tsv"), sep = "\t")
fwrite(ref_counts, file.path(TABLE_DIR, "M5_1_liver_reference_patient_counts.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# 4. 计算 patient-equal cancer/status CLR centroids
# ------------------------------------------------------------------------------

pt_long <- melt(
  pt_hm,
  id.vars = c("CancerType", "DiseaseStatus", "PatientID"),
  measure.vars = SE_LEVELS,
  variable.name = "SE",
  value.name = "CLR"
)
pt_long[, SE := factor(SE, levels = SE_LEVELS)]

cancer_centroids <- pt_long[
  , .(
    CentroidCLR = mean(CLR, na.rm = TRUE),
    nPatients = uniqueN(PatientID)
  ),
  by = .(CancerType, DiseaseStatus, SE)
]

# 宽表：每个 CancerType × SE 同时具有 PT / HM
cancer_wide <- dcast(
  cancer_centroids,
  CancerType + SE ~ DiseaseStatus,
  value.var = c("CentroidCLR", "nPatients")
)

required_centroid_cols <- c(
  "CentroidCLR_PT", "CentroidCLR_HM",
  "nPatients_PT", "nPatients_HM"
)
missing_centroid_cols <- setdiff(required_centroid_cols, names(cancer_wide))
if (length(missing_centroid_cols) > 0) {
  stop(
    "无法形成完整 PT/HM centroid 表，缺少：",
    paste(missing_centroid_cols, collapse = ", ")
  )
}

setnames(
  cancer_wide,
  c("CentroidCLR_PT", "CentroidCLR_HM", "nPatients_PT", "nPatients_HM"),
  c("PT_CLR", "HM_CLR", "nPT", "nHM")
)
cancer_wide[, DeltaCLR := HM_CLR - PT_CLR]
cancer_wide[, SE := as.character(SE)]
cancer_wide[, CancerOrder := match(CancerType, FULL8)]

fwrite(
  cancer_wide[order(CancerOrder, match(SE, SE_LEVELS))],
  file.path(TABLE_DIR, "M5_1_cancer_status_SE_centroids.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 5. 计算五类 liver reference 的 patient-equal CLR centroids
# ------------------------------------------------------------------------------

ref_long <- melt(
  ref,
  id.vars = c("PatientID", "ReferenceGroup", "ReferenceClass"),
  measure.vars = SE_LEVELS,
  variable.name = "SE",
  value.name = "CLR"
)
ref_long[, SE := factor(SE, levels = SE_LEVELS)]

ref_centroids <- ref_long[
  , .(
    Ref_CLR = mean(CLR, na.rm = TRUE),
    nRefPatients = uniqueN(PatientID),
    Ref_SD = sd(CLR, na.rm = TRUE)
  ),
  by = .(ReferenceClass, ReferenceGroup, SE)
]
ref_centroids[, SE := as.character(SE)]
ref_centroids[, ReferenceOrder := match(ReferenceGroup, wanted_refs)]

fwrite(
  ref_centroids[order(ReferenceOrder, match(SE, SE_LEVELS))],
  file.path(TABLE_DIR, "M5_1_liver_reference_SE_centroids.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 6. 核心：PT -> HM 是否向 reference 靠近？
# ------------------------------------------------------------------------------

approach <- merge(
  cancer_wide[
    , .(CancerType, CancerOrder, SE, PT_CLR, HM_CLR, DeltaCLR, nPT, nHM)
  ],
  ref_centroids[
    , .(ReferenceClass, ReferenceGroup, ReferenceOrder, SE, Ref_CLR, nRefPatients, Ref_SD)
  ],
  by = "SE",
  allow.cartesian = TRUE
)

approach[, PT_to_Ref_Gap := abs(PT_CLR - Ref_CLR)]
approach[, HM_to_Ref_Gap := abs(HM_CLR - Ref_CLR)]
approach[, GapReduction := PT_to_Ref_Gap - HM_to_Ref_Gap]
approach[, TowardReference := GapReduction > 0]
approach[, AwayFromReference := GapReduction < 0]
approach[, SameDistance := isTRUE(all.equal(GapReduction, 0))]

# reference 位于 PT 的哪一侧
approach[, RefMinusPT := Ref_CLR - PT_CLR]
approach[, ReferenceRelativeToPT := fifelse(
  RefMinusPT > 0, "Higher_than_PT",
  fifelse(RefMinusPT < 0, "Lower_than_PT", "Same_as_PT")
)]

# 实际 PT -> HM 的方向
approach[, ObservedDirection := fifelse(
  DeltaCLR > 0, "Increase",
  fifelse(DeltaCLR < 0, "Decrease", "No_change")
)]

# 是否越过 reference（越过本身不等于不支持；只要最终 gap 更小，仍算 toward）
approach[, OvershotReference := (PT_CLR - Ref_CLR) * (HM_CLR - Ref_CLR) < 0]

# M4 的已知 focus pattern
approach[, FocusSE := SE %in% FOCUS_SE]
approach[, M4Pattern := fifelse(
  SE == "SE7", M4_PATTERN[["SE7"]],
  fifelse(SE == "SE5", M4_PATTERN[["SE5"]], "Background SE")
)]

approach[, ExpectedSign := fifelse(
  SE == "SE7", 1L,
  fifelse(SE == "SE5", -1L, NA_integer_)
)]

# 对 SE7 / SE5：
# reference 是否位于 M4 common direction 上？
approach[, RefInExpectedM4Direction := fifelse(
  is.na(ExpectedSign), NA,
  sign(RefMinusPT) == ExpectedSign
)]

# 实际 HM 是否沿 M4 common direction 变化？
approach[, ObservedInExpectedM4Direction := fifelse(
  is.na(ExpectedSign), NA,
  sign(DeltaCLR) == ExpectedSign
)]

# 真正支持“SE7↑ / SE5↓ 是向该肝脏 reference 靠近”的联合条件
approach[, JointSupportM4AndLiver := fifelse(
  is.na(ExpectedSign), NA,
  RefInExpectedM4Direction &
    ObservedInExpectedM4Direction &
    TowardReference
)]

# 已知 provenance / replication context，仅标记，不剔除
approach[, OriginContext := fifelse(
  CancerType %in% c("PNET", "SINET"),
  "Singleton origin",
  fifelse(
    CancerType %in% c("LUAD", "TNBC"),
    "Study/status confounding flagged",
    "Core origin"
  )
)]

fwrite(
  approach[
    order(
      match(SE, SE_LEVELS),
      ReferenceOrder,
      CancerOrder
    )
  ],
  file.path(TABLE_DIR, "M5_1_reference_approach_by_cancer_SE.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 7. Full-8 / Core-6 汇总
# ------------------------------------------------------------------------------

make_summary <- function(dt, cancers, cohort_name) {
  x <- dt[CancerType %in% cancers]

  out <- x[
    , .(
      nCancerOrigins = .N,
      nToward = sum(TowardReference, na.rm = TRUE),
      nAway = sum(AwayFromReference, na.rm = TRUE),
      PropToward = mean(TowardReference, na.rm = TRUE),
      MedianGapReduction = median(GapReduction, na.rm = TRUE),
      MeanGapReduction = mean(GapReduction, na.rm = TRUE),
      MedianPTGap = median(PT_to_Ref_Gap, na.rm = TRUE),
      MedianHMGap = median(HM_to_Ref_Gap, na.rm = TRUE)
    ),
    by = .(ReferenceClass, ReferenceGroup, ReferenceOrder, SE)
  ]
  out[, ExactBinomP_descriptive := mapply(safe_binom_p, nToward, nCancerOrigins)]
  out[, BH_FDR_allSE_refs := p.adjust(ExactBinomP_descriptive, method = "BH")]
  out[, Cohort := cohort_name]
  out[]
}

summary_full8 <- make_summary(approach, FULL8, "Full-8")
summary_core6 <- make_summary(approach, CORE6, "Core-6")
summary_all <- rbind(summary_full8, summary_core6, fill = TRUE)

fwrite(
  summary_all[
    order(
      match(Cohort, c("Full-8", "Core-6")),
      ReferenceOrder,
      match(SE, SE_LEVELS)
    )
  ],
  file.path(TABLE_DIR, "M5_1_allSE_reference_approach_summary.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 8. SE7 / SE5 的 hypothesis-focused 汇总
# ------------------------------------------------------------------------------

make_focus_summary <- function(dt, cancers, cohort_name) {
  x <- dt[CancerType %in% cancers & SE %in% FOCUS_SE]

  out <- x[
    , .(
      nCancerOrigins = .N,

      # 纯几何：HM 是否比 PT 更接近 reference
      nTowardReference = sum(TowardReference, na.rm = TRUE),
      PropTowardReference = mean(TowardReference, na.rm = TRUE),
      MedianGapReduction = median(GapReduction, na.rm = TRUE),

      # reference 本身是否位于 M4 common direction
      nRefInExpectedDirection = sum(RefInExpectedM4Direction, na.rm = TRUE),
      PropRefInExpectedDirection = mean(RefInExpectedM4Direction, na.rm = TRUE),

      # HM 实际是否沿 M4 common direction
      nObservedInExpectedDirection = sum(ObservedInExpectedM4Direction, na.rm = TRUE),
      PropObservedInExpectedDirection = mean(ObservedInExpectedM4Direction, na.rm = TRUE),

      # 最关键：M4 common direction + liver approach 同时成立
      nJointSupport = sum(JointSupportM4AndLiver, na.rm = TRUE),
      PropJointSupport = mean(JointSupportM4AndLiver, na.rm = TRUE)
    ),
    by = .(
      ReferenceClass, ReferenceGroup, ReferenceOrder,
      SE, M4Pattern
    )
  ]

  out[, ExactBinomP_Toward_descriptive :=
        mapply(safe_binom_p, nTowardReference, nCancerOrigins)]
  out[, ExactBinomP_Joint_descriptive :=
        mapply(safe_binom_p, nJointSupport, nCancerOrigins)]

  out[, Cohort := cohort_name]
  out[]
}

focus_full8 <- make_focus_summary(approach, FULL8, "Full-8")
focus_core6 <- make_focus_summary(approach, CORE6, "Core-6")
focus_summary <- rbind(focus_full8, focus_core6, fill = TRUE)

# 对 focus 10 个组合（2 SE × 5 refs）分别在每个 cohort 内做 BH，仅作辅助
focus_summary[
  , FDR_Toward_focus := p.adjust(ExactBinomP_Toward_descriptive, method = "BH"),
  by = Cohort
]
focus_summary[
  , FDR_Joint_focus := p.adjust(ExactBinomP_Joint_descriptive, method = "BH"),
  by = Cohort
]

fwrite(
  focus_summary[
    order(
      match(Cohort, c("Full-8", "Core-6")),
      match(SE, FOCUS_SE),
      ReferenceOrder
    )
  ],
  file.path(TABLE_DIR, "M5_1_SE5_SE7_reference_support_summary.tsv"),
  sep = "\t"
)

# 癌种级 focus 表，便于逐个检查“哪些癌种支持”
focus_by_cancer <- approach[
  SE %in% FOCUS_SE,
  .(
    CancerType, OriginContext,
    SE, M4Pattern,
    ReferenceClass, ReferenceGroup,
    PT_CLR, HM_CLR, Ref_CLR,
    DeltaCLR,
    PT_to_Ref_Gap, HM_to_Ref_Gap, GapReduction,
    TowardReference,
    RefInExpectedM4Direction,
    ObservedInExpectedM4Direction,
    JointSupportM4AndLiver,
    OvershotReference
  )
]

fwrite(
  focus_by_cancer[
    order(
      match(SE, FOCUS_SE),
      match(ReferenceGroup, wanted_refs),
      match(CancerType, FULL8)
    )
  ],
  file.path(TABLE_DIR, "M5_1_SE5_SE7_by_cancer_reference.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 9. 两类 reference 的一致性，仅描述，不合并 centroid
# ------------------------------------------------------------------------------

# 注意：这里绝不把不同 reference 的 CLR 混成一个 centroid。
# 只统计在同一个 cancer × SE 上，不同独立 reference 是否给出相同支持。

cross_ref <- focus_by_cancer[
  , .(
    TumorRefsToward = sum(
      ReferenceClass == "Liver_tumor_reference" & TowardReference,
      na.rm = TRUE
    ),
    TumorRefsJointSupport = sum(
      ReferenceClass == "Liver_tumor_reference" & JointSupportM4AndLiver,
      na.rm = TRUE
    ),
    NonTumorRefsToward = sum(
      ReferenceClass == "Non_tumor_liver_reference" & TowardReference,
      na.rm = TRUE
    ),
    NonTumorRefsJointSupport = sum(
      ReferenceClass == "Non_tumor_liver_reference" & JointSupportM4AndLiver,
      na.rm = TRUE
    )
  ),
  by = .(CancerType, OriginContext, SE, M4Pattern)
]

fwrite(
  cross_ref[
    order(match(SE, FOCUS_SE), match(CancerType, FULL8))
  ],
  file.path(TABLE_DIR, "M5_1_SE5_SE7_cross_reference_consistency.tsv"),
  sep = "\t"
)

# ------------------------------------------------------------------------------
# 10. 作图
# ------------------------------------------------------------------------------

theme_m5 <- theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )

# 10.1 五类 liver reference 的 9-SE CLR profile
p_ref <- ggplot(
  ref_centroids,
  aes(
    x = factor(SE, levels = SE_LEVELS),
    y = Ref_CLR,
    group = ReferenceGroup,
    linetype = ReferenceClass,
    shape = ReferenceGroup
  )
) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.1) +
  labs(
    x = NULL,
    y = "Patient-equal reference CLR centroid",
    title = "M5.1 liver-reference SE profiles",
    subtitle = "Reference groups are shown separately; no pooled liver centroid is used.",
    linetype = "Reference class",
    shape = "Reference group"
  ) +
  theme_m5

ggsave(
  file.path(PLOT_DIR, "M5_1_liver_reference_SE_profiles.png"),
  p_ref, width = 9.0, height = 5.5, dpi = 320
)
ggsave(
  file.path(PLOT_DIR, "M5_1_liver_reference_SE_profiles.pdf"),
  p_ref, width = 9.0, height = 5.5
)

# 10.2 所有 9 SE：Full-8 中“向 reference 靠近”的癌种比例
plot_all <- summary_full8
plot_all[, Label := paste0(nToward, "/", nCancerOrigins)]

p_all <- ggplot(
  plot_all,
  aes(
    x = factor(SE, levels = SE_LEVELS),
    y = factor(ReferenceGroup, levels = rev(wanted_refs)),
    fill = PropToward
  )
) +
  geom_tile() +
  geom_text(aes(label = Label), size = 3.2) +
  scale_fill_gradient2(
    midpoint = 0.5, limits = c(0, 1),
    name = "Proportion\nmoving toward\nreference"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "PT→HM approach toward liver references across all SEs",
    subtitle = "Full-8; numbers indicate cancer origins moving toward reference / total."
  ) +
  theme_m5 +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

ggsave(
  file.path(PLOT_DIR, "M5_1_allSE_reference_approach_map.png"),
  p_all, width = 9.0, height = 5.3, dpi = 320
)
ggsave(
  file.path(PLOT_DIR, "M5_1_allSE_reference_approach_map.pdf"),
  p_all, width = 9.0, height = 5.3
)

# 10.3 SE7 / SE5：每个 cancer origin 的 gap reduction
plot_focus <- copy(approach[SE %in% FOCUS_SE])
plot_focus[, CancerType := factor(CancerType, levels = FULL8)]
plot_focus[, ReferenceGroup := factor(ReferenceGroup, levels = wanted_refs)]
plot_focus[, SE := factor(SE, levels = FOCUS_SE)]

p_gap <- ggplot(
  plot_focus,
  aes(
    x = CancerType,
    y = ReferenceGroup,
    fill = GapReduction
  )
) +
  geom_tile() +
  facet_wrap(~SE, ncol = 1) +
  scale_fill_gradient2(
    midpoint = 0,
    name = "Gap reduction\n(+ = closer)"
  ) +
  labs(
    x = NULL,
    y = NULL,
    title = "SE7 and SE5: PT→HM change in distance to liver references",
    subtitle = "Positive values indicate that HM is closer to the reference than PT."
  ) +
  theme_m5 +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))

ggsave(
  file.path(PLOT_DIR, "M5_1_SE5_SE7_gap_reduction_map.png"),
  p_gap, width = 8.7, height = 7.0, dpi = 320
)
ggsave(
  file.path(PLOT_DIR, "M5_1_SE5_SE7_gap_reduction_map.pdf"),
  p_gap, width = 8.7, height = 7.0
)

# 10.4 SE7 / SE5：最关键的 joint support
plot_focus[, SupportClass := fifelse(
  JointSupportM4AndLiver,
  "Supports M4 common direction + liver approach",
  fifelse(
    TowardReference,
    "Toward liver reference, but not M4 common direction",
    "Does not move toward liver reference"
  )
)]

support_levels <- c(
  "Supports M4 common direction + liver approach",
  "Toward liver reference, but not M4 common direction",
  "Does not move toward liver reference"
)
plot_focus[, SupportClass := factor(SupportClass, levels = support_levels)]

p_joint <- ggplot(
  plot_focus,
  aes(
    x = CancerType,
    y = ReferenceGroup,
    fill = SupportClass
  )
) +
  geom_tile() +
  facet_wrap(~SE, ncol = 1) +
  labs(
    x = NULL,
    y = NULL,
    title = "SE7 and SE5: support for liver-associated common remodeling",
    subtitle = "Joint support requires both the M4 common direction and movement toward the liver reference.",
    fill = NULL
  ) +
  theme_m5 +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    legend.position = "bottom"
  )

ggsave(
  file.path(PLOT_DIR, "M5_1_SE5_SE7_joint_support_map.png"),
  p_joint, width = 9.8, height = 7.2, dpi = 320
)
ggsave(
  file.path(PLOT_DIR, "M5_1_SE5_SE7_joint_support_map.pdf"),
  p_joint, width = 9.8, height = 7.2
)

# ------------------------------------------------------------------------------
# 11. 自动报告
# ------------------------------------------------------------------------------

report_file <- file.path(REPORT_DIR, "M5_1_liver_reference_approach_report.txt")

sink(report_file)
cat("M5.1 — LIVER-REFERENCE APPROACH ANALYSIS\n")
cat("========================================\n\n")

cat("BIOLOGICAL QUESTION\n")
cat("Do the M4 common SE remodeling patterns (SE7 gain and SE5 loss)\n")
cat("move PT→HM toward independently frozen liver ecological references?\n\n")

cat("INPUTS\n")
cat("PT/HM CLR: ", PT_HM_FILE, "\n", sep = "")
cat("Liver reference CLR: ", REF_FILE, "\n", sep = "")
cat("Reference manifest: ", REF_MANIFEST_FILE, "\n\n", sep = "")

cat("FULL-8\n")
cat(paste(FULL8, collapse = ", "), "\n\n")

cat("CORE-6 SENSITIVITY\n")
cat(paste(CORE6, collapse = ", "), "\n\n")

cat("REFERENCE COUNTS\n")
print(ref_counts)
cat("\n")

cat("FOCUS DEFINITIONS\n")
cat("SE7: M4 recurrent gain; expected sign = +1\n")
cat("SE5: M4 recurrent loss; expected sign = -1\n")
cat("GapReduction = |PT - Ref| - |HM - Ref|\n")
cat("GapReduction > 0 means HM is closer to the reference.\n")
cat("JointSupport requires:\n")
cat("  (1) reference lies in the M4 common direction from PT;\n")
cat("  (2) observed PT→HM follows the M4 common direction;\n")
cat("  (3) HM is closer to the reference than PT.\n\n")

cat("FULL-8 FOCUS SUMMARY\n")
print(
  focus_summary[
    Cohort == "Full-8",
    .(
      SE, ReferenceClass, ReferenceGroup,
      nCancerOrigins,
      nTowardReference, PropTowardReference,
      nRefInExpectedDirection,
      nObservedInExpectedDirection,
      nJointSupport, PropJointSupport,
      MedianGapReduction,
      ExactBinomP_Toward_descriptive,
      ExactBinomP_Joint_descriptive
    )
  ][order(match(SE, FOCUS_SE), match(ReferenceGroup, wanted_refs))]
)
cat("\n")

cat("CORE-6 SENSITIVITY SUMMARY\n")
print(
  focus_summary[
    Cohort == "Core-6",
    .(
      SE, ReferenceClass, ReferenceGroup,
      nCancerOrigins,
      nTowardReference, PropTowardReference,
      nRefInExpectedDirection,
      nObservedInExpectedDirection,
      nJointSupport, PropJointSupport,
      MedianGapReduction
    )
  ][order(match(SE, FOCUS_SE), match(ReferenceGroup, wanted_refs))]
)
cat("\n")

cat("INTERPRETATION BOUNDARIES\n")
cat("- HCC and ICC are separate liver-tumor references, not a pooled liver centroid.\n")
cat("- HCC/ICC adjacent and healthy liver are non-tumor liver contexts and remain separate.\n")
cat("- Healthy liver has only two patients and should be interpreted as supportive/descriptive.\n")
cat("- Exact binomial P values are descriptive because the number of cancer origins is small.\n")
cat("- LUAD/TNBC retain known study/status confounding flags.\n")
cat("- PNET/SINET are singleton origins; Core-6 is the sensitivity analysis.\n")
cat("- A common metastatic change that does not move toward liver references remains\n")
cat("  common metastatic remodeling, but is not attributable to liver ecology in M5.1.\n")

sink()

message("M5.1 complete.")
message("Key report: ", report_file)
message("Key table: ",
        file.path(TABLE_DIR, "M5_1_SE5_SE7_reference_support_summary.tsv"))
message("Key plot: ",
        file.path(PLOT_DIR, "M5_1_SE5_SE7_joint_support_map.png"))
